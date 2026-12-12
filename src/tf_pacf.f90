! Fortran translation of TrendFollowingSystems by Artur Sepp and Vladimir Lucic, MIT License.
! Partial autocorrelation estimators of statsmodels.tsa.stattools, used by the process and
! autocorrelation exhibits (path_engine_run.py, autocorr_analysis_run.py): pacf with all of its
! methods - Yule-Walker (adjusted / mle), OLS (efficient / inefficient, optionally adjusted),
! Levinson-Durbin (adjusted / biased autocovariances) and Burg - plus acovf, acf, yule_walker,
! levinson_durbin, levinson_durbin_pacf, the normal confidence band and the sample pacf of the
! columns of a panel of paths (qis estimate_acf_from_paths with is_pacf).
module tf_pacf
use qis_kinds, only: dp, nan, is_nan, qis_error
use qis_linalg, only: solve, lstsq
use qis_stats, only: norm_ppf
implicit none
private
public :: acovf, acf, yule_walker, pacf_yw, pacf_ols, pacf_burg, levinson_durbin, &
   levinson_durbin_pacf, pacf, pacf_confint, estimate_pacf_from_paths, default_nlags

contains

integer function default_nlags(nobs) result(nl)
! pacf's default number of lags min(int(10 log10(nobs)), nobs // 2 - 1), at least 1
integer, intent(in) :: nobs
nl = max(min(int(10.0_dp*log10(real(nobs, dp))), nobs/2 - 1), 1)
end function default_nlags

function acovf(x, adjusted, demean, nlag) result(acv)
! statsmodels acovf: autocovariances acv(0:nlag) (default all lags 0..n-1) of x with the mean
! removed (demean, default true), divided by n (adjusted false, default) or by n - k
real(dp), intent(in) :: x(:)
logical, intent(in), optional :: adjusted, demean
integer, intent(in), optional :: nlag
real(dp), allocatable :: acv(:)
real(dp) :: xo(size(x))
integer :: n, k, nl
logical :: adj, dm
n = size(x)
adj = .false.; if (present(adjusted)) adj = adjusted
dm = .true.; if (present(demean)) dm = demean
nl = n - 1; if (present(nlag)) nl = min(nlag, n - 1)
xo = x
if (dm) xo = x - sum(x)/n
allocate (acv(0:nl))
do k = 0, nl
   acv(k) = dot_product(xo(1:n - k), xo(1 + k:n))
   if (adj) then
      acv(k) = acv(k)/(n - k)
   else
      acv(k) = acv(k)/n
   end if
end do
end function acovf

function acf(x, nlags, adjusted) result(r)
! statsmodels acf (fft or direct, missing='none'): acovf(0:nlags) / acovf(0); nlags default
! min(int(10 log10(n)), n - 1)
real(dp), intent(in) :: x(:)
integer, intent(in), optional :: nlags
logical, intent(in), optional :: adjusted
real(dp), allocatable :: r(:)
real(dp), allocatable :: acv(:)
integer :: nl
nl = min(int(10.0_dp*log10(real(size(x), dp))), size(x) - 1)
if (present(nlags)) nl = nlags
acv = acovf(x, adjusted=adjusted, nlag=nl)      ! lower bound 1: acv(1) is lag 0
r = acv/acv(1)
end function acf

subroutine yule_walker(x, order, rho, sigma, method, demean)
! statsmodels.regression.linear_model.yule_walker: AR(order) coefficients rho from the
! Yule-Walker equations, with r_k = sum x_t x_{t+k} / (n - k) (method 'adjusted', default) or
! / n ('mle'); sigma = sqrt(r_0 - r' rho) (NaN when not positive)
real(dp), intent(in) :: x(:)
integer, intent(in) :: order
real(dp), allocatable, intent(out) :: rho(:)
real(dp), intent(out) :: sigma
character(len=*), intent(in), optional :: method
logical, intent(in), optional :: demean
real(dp) :: xo(size(x)), r(0:order), toep(order, order), b(order, 1), x1(order, 1), s2
integer :: n, k, i, j
logical :: adj, dm
adj = .true.
if (present(method)) then
   select case (method)
   case ('adjusted')
      adj = .true.
   case ('mle')
      adj = .false.
   case default
      call qis_error("yule_walker: method must be 'adjusted' or 'mle'")
   end select
end if
dm = .true.; if (present(demean)) dm = demean
n = size(x)
xo = x
if (dm) xo = x - sum(x)/n
r(0) = sum(xo**2)/n
do k = 1, order
   r(k) = dot_product(xo(1:n - k), xo(1 + k:n))
   if (adj) then
      r(k) = r(k)/(n - k)
   else
      r(k) = r(k)/n
   end if
end do
do j = 1, order
   do i = 1, order
      toep(i, j) = r(abs(i - j))
   end do
end do
b(:, 1) = r(1:order)
x1 = solve(toep, b)
rho = x1(:, 1)
s2 = r(0) - sum(r(1:order)*rho)
if (.not. is_nan(s2) .and. s2 > 0.0_dp) then
   sigma = sqrt(s2)
else
   sigma = nan()
end if
end subroutine yule_walker

function pacf_yw(x, nlags, method) result(p)
! pacf_yw: p(0) = 1 and p(k) the last Yule-Walker coefficient of the AR(k) fit, k = 1..nlags;
! nlags default max(min(int(10 log10(n)), n - 1), 1)
real(dp), intent(in) :: x(:)
integer, intent(in), optional :: nlags
character(len=*), intent(in), optional :: method
real(dp), allocatable :: p(:)
real(dp), allocatable :: rho(:)
real(dp) :: sigma
integer :: nl, k
nl = max(min(int(10.0_dp*log10(real(size(x), dp))), size(x) - 1), 1)
if (present(nlags)) nl = nlags
allocate (p(0:nl))
p(0) = 1.0_dp
do k = 1, nl
   call yule_walker(x, k, rho, sigma, method)
   p(k) = rho(k)
end do
end function pacf_yw

function pacf_ols(x, nlags, efficient, adjusted) result(p)
! pacf_ols: p(k) the coefficient of lag k in the OLS regression of x_t on a constant and lags
! 1..k using all rows t > k (efficient, default), or of the demeaned x on lags 1..k without a
! constant over the common rows t > nlags (inefficient); adjusted scales p(k) by n / (n - k)
real(dp), intent(in) :: x(:)
integer, intent(in), optional :: nlags
logical, intent(in), optional :: efficient, adjusted
real(dp), allocatable :: p(:)
real(dp), allocatable :: xl(:, :), beta(:), xd(:)
integer :: n, nl, k, i, j
logical :: eff, adj
n = size(x)
nl = max(min(int(10.0_dp*log10(real(n, dp))), n/2), 1)
if (present(nlags)) nl = nlags
if (nl > n/2) call qis_error('pacf_ols: nlags must be smaller than nobs // 2')
eff = .true.; if (present(efficient)) eff = efficient
adj = .false.; if (present(adjusted)) adj = adjusted
allocate (p(0:nl))
p(0) = 1.0_dp
if (eff) then
   do k = 1, nl
      allocate (xl(n - k, k + 1))
      xl(:, 1) = 1.0_dp
      do j = 1, k
         do i = 1, n - k
            xl(i, j + 1) = x(k + i - j)
         end do
      end do
      beta = lstsq(xl, x(k + 1:n))
      p(k) = beta(k + 1)
      deallocate (xl)
   end do
else
   xd = x - sum(x)/n
   do k = 1, nl
      allocate (xl(n - nl, k))
      do j = 1, k
         do i = 1, n - nl
            xl(i, j) = xd(nl + i - j)
         end do
      end do
      beta = lstsq(xl, xd(nl + 1:n))
      p(k) = beta(k)
      deallocate (xl)
   end do
end if
if (adj) then
   do k = 0, nl
      p(k) = p(k)*real(n, dp)/real(n - k, dp)
   end do
end if
end function pacf_ols

subroutine pacf_burg(x, p, sigma2, nlags, demean)
! pacf_burg: Burg's lattice estimates p(0:nlags) (p(0) = 1) and the residual variances
! sigma2(0:nlags); nlags default min(int(10 log10(n)), n - 1)
real(dp), intent(in) :: x(:)
real(dp), allocatable, intent(out) :: p(:), sigma2(:)
integer, intent(in), optional :: nlags
logical, intent(in), optional :: demean
real(dp), allocatable :: xo(:), u(:), v(:), lu(:), lv(:), d(:)
integer :: n, np_, i, k
logical :: dm
n = size(x)
dm = .true.; if (present(demean)) dm = demean
np_ = min(int(10.0_dp*log10(real(n, dp))), n - 1)
if (present(nlags)) np_ = nlags
np_ = max(np_, 1)
if (np_ > n - 1) call qis_error('pacf_burg: nlags must be smaller than nobs - 1')
xo = x
if (dm) xo = x - sum(x)/n
allocate (d(0:np_), p(0:np_), sigma2(0:np_))
d = 0.0_dp
p = 0.0_dp
d(0) = 2.0_dp*dot_product(xo, xo)
u = xo(n:1:-1)
v = xo(n:1:-1)
! 1-based u(1:n) holds the 0-based u[0:n]
d(1) = dot_product(u(1:n - 1), u(1:n - 1)) + dot_product(v(2:n), v(2:n))
p(1) = 2.0_dp/d(1)*dot_product(v(2:n), u(1:n - 1))
allocate (lu(n), lv(n))
do i = 1, np_ - 1
   lu = u
   lv = v
   u(2:n) = lu(1:n - 1) - p(i)*lv(2:n)
   v(2:n) = lv(2:n) - p(i)*lu(1:n - 1)
   d(i + 1) = (1.0_dp - p(i)**2)*d(i) - v(i + 1)**2 - u(n)**2
   p(i + 1) = 2.0_dp/d(i + 1)*dot_product(v(i + 2:n), u(i + 1:n - 1))
end do
do k = 0, np_
   sigma2(k) = (1.0_dp - p(k)**2)*d(k)/(2.0_dp*(n - k))
end do
p(0) = 1.0_dp
end subroutine pacf_burg

subroutine levinson_durbin(s, nlags, pacf_out, arcoefs, sigma_v, sig, isacov)
! levinson_durbin: Durbin-Levinson recursion on the autocovariances s(0:) (isacov, default
! true here; false computes the biased acovf of the series s first). Returns the partial
! autocorrelations pacf_out(0:nlags) (lag 0 = 1), the AR(nlags) coefficients, the final
! innovation variance and the variances sig(0:nlags)
real(dp), intent(in) :: s(0:)
integer, intent(in) :: nlags
real(dp), allocatable, intent(out) :: pacf_out(:), arcoefs(:)
real(dp), intent(out) :: sigma_v
real(dp), allocatable, intent(out), optional :: sig(:)
logical, intent(in), optional :: isacov
real(dp), allocatable :: sxx(:), phi(:, :), sg(:)
integer :: k, j
logical :: isa
isa = .true.; if (present(isacov)) isa = isacov
if (isa) then
   sxx = s(0:nlags)
else
   sxx = acovf(s, nlag=nlags)
end if
allocate (phi(0:nlags, 0:nlags), sg(0:nlags))
phi = 0.0_dp
sg = 0.0_dp
phi(1, 1) = sxx(2)/sxx(1)                  ! sxx is 1-based here: sxx(1) = s(0)
sg(1) = sxx(1) - phi(1, 1)*sxx(2)
do k = 2, nlags
   phi(k, k) = sxx(k + 1)
   do j = 1, k - 1
      phi(k, k) = phi(k, k) - phi(j, k - 1)*sxx(k - j + 1)
   end do
   phi(k, k) = phi(k, k)/sg(k - 1)
   do j = 1, k - 1
      phi(j, k) = phi(j, k - 1) - phi(k, k)*phi(k - j, k - 1)
   end do
   sg(k) = sg(k - 1)*(1.0_dp - phi(k, k)**2)
end do
sigma_v = sg(nlags)
arcoefs = phi(1:nlags, nlags)
allocate (pacf_out(0:nlags))
do k = 0, nlags
   pacf_out(k) = phi(k, k)
end do
pacf_out(0) = 1.0_dp
if (present(sig)) sig = sg
end subroutine levinson_durbin

subroutine levinson_durbin_pacf(pacf_in, arcoefs, acf_out, nlags)
! levinson_durbin_pacf: AR coefficients and autocorrelations acf_out(0:n) implied by the
! partial autocorrelations pacf_in(0:n) (pacf_in(0) must be 1), optionally the first nlags
real(dp), intent(in) :: pacf_in(0:)
real(dp), allocatable, intent(out) :: arcoefs(:), acf_out(:)
integer, intent(in), optional :: nlags
real(dp), allocatable :: pc(:), nu(:), prev(:)
integer :: n, i
if (pacf_in(0) /= 1.0_dp) call qis_error('levinson_durbin_pacf: pacf(0) must be 1')
n = ubound(pacf_in, 1)
if (present(nlags)) then
   if (nlags > n) call qis_error('levinson_durbin_pacf: need at least nlags values of the pacf')
   n = nlags
end if
pc = pacf_in(1:n)
allocate (acf_out(0:n), nu(n))
acf_out = 0.0_dp
acf_out(1) = pc(1)
nu(1) = 1.0_dp - pc(1)**2
do i = 2, n
   nu(i) = nu(i - 1)*(1.0_dp - pc(i)**2)
end do
arcoefs = pc
do i = 1, n - 1
   ! 0-based: prev = arcoefs[:i]; arcoefs[:i] = prev - arcoefs[i] * prev[::-1]
   prev = arcoefs(1:i)
   arcoefs(1:i) = prev - arcoefs(i + 1)*prev(i:1:-1)
   acf_out(i + 1) = arcoefs(i + 1)*nu(i) + dot_product(prev, acf_out(i:1:-1))
end do
acf_out(0) = 1.0_dp
end subroutine levinson_durbin_pacf

function pacf(x, nlags, method) result(p)
! statsmodels.tsa.stattools.pacf(x, nlags, method): p(0:nlags) with the default method
! 'ywadjusted'; nlags must not exceed nobs // 2 (default min(int(10 log10 n), n // 2 - 1))
real(dp), intent(in) :: x(:)
integer, intent(in), optional :: nlags
character(len=*), intent(in), optional :: method
real(dp), allocatable :: p(:)
real(dp), allocatable :: acv(:), arc(:), s2(:)
character(len=:), allocatable :: m
integer :: nl, nobs
real(dp) :: sv
nobs = size(x)
nl = min(int(10.0_dp*log10(real(nobs, dp))), nobs/2 - 1)
if (present(nlags)) nl = nlags
nl = max(nl, 1)
if (nl > nobs/2) call qis_error('pacf: can only compute partial correlations for lags up to '// &
   '50% of the sample size')
m = 'ywadjusted'; if (present(method)) m = method
select case (m)
case ('ols')
   p = pacf_ols(x, nl, efficient=.true., adjusted=.false.)
case ('ols-inefficient')
   p = pacf_ols(x, nl, efficient=.false., adjusted=.false.)
case ('ols-adjusted')
   p = pacf_ols(x, nl, efficient=.true., adjusted=.true.)
case ('yw', 'ywa', 'ywadjusted', 'yw_adjusted')
   p = pacf_yw(x, nl, method='adjusted')
case ('ywm', 'ywmle', 'yw_mle')
   p = pacf_yw(x, nl, method='mle')
case ('ld', 'lda', 'ldadjusted', 'ld_adjusted')
   acv = acovf(x, adjusted=.true.)
   call levinson_durbin(acv, nl, p, arc, sv)
case ('burg')
   call pacf_burg(x, p, s2, nl, demean=.true.)
case ('ldb', 'ldbiased', 'ld_biased')
   acv = acovf(x, adjusted=.false.)
   call levinson_durbin(acv, nl, p, arc, sv)
case default
   call qis_error('pacf: unknown method '//m)
end select
end function pacf

function pacf_confint(p, nobs, alpha) result(ci)
! pacf(..., alpha) confidence band ci(0:nlags, 2): p -/+ norm.ppf(1 - alpha/2)/sqrt(nobs), with
! the lag-0 interval collapsed to p(0)
real(dp), intent(in) :: p(0:)
integer, intent(in) :: nobs
real(dp), intent(in) :: alpha
real(dp), allocatable :: ci(:, :)
real(dp) :: half
allocate (ci(0:ubound(p, 1), 2))
half = norm_ppf(1.0_dp - alpha/2.0_dp)*sqrt(1.0_dp/nobs)
ci(:, 1) = p - half
ci(:, 2) = p + half
ci(0, :) = p(0)
end function pacf_confint

subroutine estimate_pacf_from_paths(paths, pacfs, m_pacf, std_pacf, nlags, method)
! partial autocorrelations of each path (column) at lags 0..nlags (default 10), the finite values
! of a column only, NaN unless more than 2 nlags remain; with their mean and std (ddof 0) per lag
real(dp), intent(in) :: paths(:, :)
real(dp), allocatable, intent(out) :: pacfs(:, :), m_pacf(:), std_pacf(:)
integer, intent(in), optional :: nlags
character(len=*), intent(in), optional :: method
real(dp), allocatable :: data(:)
integer :: nl, j, k, cnt
nl = 10; if (present(nlags)) nl = nlags
allocate (pacfs(0:nl, size(paths, 2)), m_pacf(0:nl), std_pacf(0:nl))
do j = 1, size(paths, 2)
   data = pack(paths(:, j), .not. is_nan(paths(:, j)))
   if (size(data) > 2*nl) then
      pacfs(:, j) = pacf(data, nl, method)
   else
      pacfs(:, j) = nan()
   end if
end do
do k = 0, nl
   cnt = count(.not. is_nan(pacfs(k, :)))
   if (cnt > 0) then
      m_pacf(k) = sum(pacfs(k, :), mask=.not. is_nan(pacfs(k, :)))/cnt
   else
      m_pacf(k) = nan()
   end if
   if (cnt > 0) then
      std_pacf(k) = sqrt(sum((pacfs(k, :) - m_pacf(k))**2, mask=.not. is_nan(pacfs(k, :)))/cnt)
   else
      std_pacf(k) = nan()
   end if
end do
end subroutine estimate_pacf_from_paths

end module tf_pacf
