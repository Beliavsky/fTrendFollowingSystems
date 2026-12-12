! Fortran translation of TrendFollowingSystems by Artur Sepp and Vladimir Lucic, MIT License.
! Estimation of the arfima(1,d,0) model with a mean, x_t = mu + y_t, (1 - phi L)(1 - L)^d y_t =
! sigma eps_t, behind papers/tf_systems/replication/estimate_arfima.py. The Python delegates the
! fit to an external R script (Estimate_ARFIMA.R) and reports for phi(1), d.f and the fitted
! mean the columns Estimate, Std. Error, Th. Std. Err., z-value and Pr(>|z|); this module
! computes the same table itself.
! Exact maximum likelihood ('mle', default): the autocovariances of the model are the
! arfima(0,d,0) autocovariances (Hosking) convolved with the ar(1) kernel phi^|j|/(1-phi^2);
! the Durbin-Levinson recursion gives the innovations of x and of a constant, so the mean (GLS)
! and sigma^2 are profiled out in closed form and Nelder-Mead maximises the profile likelihood
! over (phi, d). Std. Error comes from the numerical Hessian of the log likelihood in
! (phi, d, mu); Th. Std. Err. from the asymptotic information matrix of (phi, d),
! [[1/(1-phi^2), -log(1-phi)/phi], [-log(1-phi)/phi, pi^2/6]] / n, and the GLS variance
! sigma^2 / (1' R^-1 1) of the mean.
! Whittle ('whittle'): the frequency-domain approximation on the periodogram (FFT) of the
! demeaned series, fast for long samples; the mean is the sample mean.
module tf_arfima_fit
use qis_kinds, only: dp, pi, nan, is_nan, is_finite, qis_error
use qis_linalg, only: inverse
use qis_stats, only: norm_cdf
use tf_fft, only: fft_convolve, fft_inplace, next_pow2
implicit none
private
public :: arfima_fit_t, arfima_autocovariance, arfima_loglik, profile_loglik, fit_arfima, &
   nelder_mead, obj_fn, &
   whittle_objective

type :: arfima_fit_t
   ! rows: 1 phi(1), 2 d.f, 3 Fitted mean; columns: 1 Estimate, 2 Std. Error, 3 Th. Std. Err.,
   ! 4 z-value, 5 Pr(>|z|)
   character(len=12) :: params(3) = [character(len=12) :: 'phi(1)', 'd.f', 'Fitted mean']
   character(len=16) :: columns(5) = [character(len=16) :: 'Estimate', 'Std. Error', &
      'Th. Std. Err.', 'z-value', 'Pr(>|z|)']
   real(dp) :: table(3, 5) = 0.0_dp
   real(dp) :: sigma2 = 0.0_dp      ! innovation variance
   real(dp) :: loglik = 0.0_dp      ! maximised log likelihood (exact or Whittle)
   integer :: n_obs = 0, n_eval = 0
   character(len=8) :: method = 'mle'
end type arfima_fit_t

abstract interface
   real(dp) function obj_fn(x)
      import :: dp
      real(dp), intent(in) :: x(:)
   end function obj_fn
end interface

! data of the current fit, read by the objective functions
real(dp), allocatable, save :: fit_x(:)
logical, save :: fit_has_ar = .true.

contains

function arfima_autocovariance(phi, d, n) result(g)
! autocovariances g(1:n) at lags 0..n-1 of the arfima(1,d,0) process with unit innovation
! variance: g_u(h) = Gamma(1-2d)/Gamma(1-d)^2 * prod_{k<=h} (k-1+d)/(k-d) convolved with
! c_j = phi^|j|/(1-phi^2), the kernel truncated where |phi|^j < 1e-17
real(dp), intent(in) :: phi, d
integer, intent(in) :: n
real(dp) :: g(n)
real(dp), allocatable :: gu(:), a(:), c(:), conv(:)
integer :: jmax, m, h, j
if (.not. abs(phi) < 1.0_dp) call qis_error('arfima_autocovariance: |phi| must be < 1')
if (.not. abs(d) < 0.5_dp) call qis_error('arfima_autocovariance: |d| must be < 0.5')
if (abs(phi) < 1.0e-300_dp) then
   jmax = 0
else
   jmax = min(int(log(1.0e-17_dp)/log(abs(phi))) + 1, 200000)
end if
m = n + jmax
allocate (gu(0:m))
gu(0) = exp(log_gamma(1.0_dp - 2.0_dp*d) - 2.0_dp*log_gamma(1.0_dp - d))
do h = 1, m
   gu(h) = gu(h - 1)*(h - 1.0_dp + d)/(h - d)
end do
if (jmax == 0) then
   g = gu(0:n - 1)
   return
end if
! a holds g_u at lags -jmax .. n-1+jmax, c the kernel at j = -jmax .. jmax
allocate (a(n + 2*jmax), c(2*jmax + 1))
do j = 1, n + 2*jmax
   a(j) = gu(abs(j - 1 - jmax))
end do
c(jmax + 1) = 1.0_dp
do j = 1, jmax
   c(jmax + 1 + j) = phi**j
   c(jmax + 1 - j) = c(jmax + 1 + j)
end do
c = c/(1.0_dp - phi**2)
if (real(n, dp)*(2*jmax + 1) < 2.0e7_dp) then
   do h = 0, n - 1
      g(h + 1) = dot_product(c, a(h + 2*jmax + 1:h + 1:-1))
   end do
else
   conv = fft_convolve(a, c)
   g = conv(2*jmax + 1:2*jmax + n)
end if
end function arfima_autocovariance

subroutine durbin_levinson_filter(g, x, ex, e1, v)
! innovations of the series x and of the constant one under the autocovariances g(1:n) (lags
! 0..n-1): ex_t = x_t - E[x_t | x_1..x_{t-1}], e1_t likewise for ones, with variances v_t
real(dp), intent(in) :: g(:), x(:)
real(dp), intent(out) :: ex(:), e1(:), v(:)
real(dp), allocatable :: ph(:), prev(:)
integer :: n, t, j
real(dp) :: px, p1, kappa
n = size(x)
allocate (ph(n), prev(n))
ph = 0.0_dp
v(1) = g(1)
ex(1) = x(1)
e1(1) = 1.0_dp
do t = 2, n
   ! ph(1:t-2) holds phi_{t-2, j}; update to phi_{t-1, j}, j = 1..t-1
   kappa = g(t)
   do j = 1, t - 2
      kappa = kappa - ph(j)*g(t - j)
   end do
   kappa = kappa/v(t - 1)
   prev(1:t - 2) = ph(1:t - 2)
   do j = 1, t - 2
      ph(j) = prev(j) - kappa*prev(t - 1 - j)
   end do
   ph(t - 1) = kappa
   v(t) = v(t - 1)*(1.0_dp - kappa*kappa)
   px = 0.0_dp
   p1 = 0.0_dp
   do j = 1, t - 1
      px = px + ph(j)*x(t - j)
      p1 = p1 + ph(j)
   end do
   ex(t) = x(t) - px
   ! predictor of the constant: sum_j phi_{t-1,j} * 1 applied to the constant's innovations is
   ! the same linear map, so e1_t = 1 - sum_j phi_{t-1,j}
   e1(t) = 1.0_dp - p1
end do
end subroutine durbin_levinson_filter

subroutine profile_loglik(x, phi, d, loglik, mu, sigma2, info_mu)
! exact gaussian log likelihood with the mean (GLS) and sigma^2 profiled out
real(dp), intent(in) :: x(:), phi, d
real(dp), intent(out) :: loglik, mu, sigma2, info_mu
real(dp) :: g(size(x)), ex(size(x)), e1(size(x)), v(size(x)), s
integer :: n
n = size(x)
g = arfima_autocovariance(phi, d, n)
call durbin_levinson_filter(g, x, ex, e1, v)
if (any(v <= 0.0_dp)) then
   loglik = -huge(1.0_dp)
   mu = nan(); sigma2 = nan(); info_mu = nan()
   return
end if
info_mu = sum(e1**2/v)
mu = sum(e1*ex/v)/info_mu
s = sum((ex - mu*e1)**2/v)
sigma2 = s/n
loglik = -0.5_dp*n*(log(2.0_dp*pi) + 1.0_dp + log(sigma2)) - 0.5_dp*sum(log(v))
end subroutine profile_loglik

real(dp) function arfima_loglik(x, phi, d, mu, sigma2) result(ll)
! exact gaussian log likelihood of x at (phi, d, mu); sigma2 absent is profiled out
real(dp), intent(in) :: x(:), phi, d, mu
real(dp), intent(in), optional :: sigma2
real(dp) :: g(size(x)), ex(size(x)), e1(size(x)), v(size(x)), s, s2
integer :: n
n = size(x)
g = arfima_autocovariance(phi, d, n)
call durbin_levinson_filter(g, x - mu, ex, e1, v)
s = sum(ex**2/v)
if (present(sigma2)) then
   s2 = sigma2
   ll = -0.5_dp*n*log(2.0_dp*pi*s2) - 0.5_dp*sum(log(v)) - 0.5_dp*s/s2
else
   s2 = s/n
   ll = -0.5_dp*n*(log(2.0_dp*pi) + 1.0_dp + log(s2)) - 0.5_dp*sum(log(v))
end if
end function arfima_loglik

subroutine to_params(z, phi, d)
! unconstrained (z1, z2) -> phi in (-1, 1), d in (-0.5, 0.5)
real(dp), intent(in) :: z(:)
real(dp), intent(out) :: phi, d
d = 0.4999_dp*tanh(z(1))
if (size(z) > 1) then
   phi = 0.9999_dp*tanh(z(2))
else
   phi = 0.0_dp
end if
end subroutine to_params

real(dp) function neg_profile_mle(z) result(f)
real(dp), intent(in) :: z(:)
real(dp) :: phi, d, ll, mu, s2, im
call to_params(z, phi, d)
call profile_loglik(fit_x, phi, d, ll, mu, s2, im)
f = -ll
if (.not. is_finite(f)) f = huge(1.0_dp)
end function neg_profile_mle

real(dp) function whittle_objective(phi, d, x) result(q)
! profile Whittle objective log(mean_j I_j/g_j) + mean_j log g_j over the Fourier frequencies
! lambda_j = 2 pi j / n, j = 1..floor((n-1)/2), with g = |1-e^{i l}|^{-2d} / |1-phi e^{i l}|^2
real(dp), intent(in) :: phi, d, x(:)
complex(dp), allocatable :: f(:)
real(dp) :: lam, gj, ij, s1, s2
integer :: n, j, m
n = size(x)
m = (n - 1)/2
allocate (f(0:n - 1))
f = cmplx(x - sum(x)/n, 0.0_dp, dp)
call dft(f)
s1 = 0.0_dp
s2 = 0.0_dp
do j = 1, m
   lam = 2.0_dp*pi*j/n
   ij = abs(f(j))**2/(2.0_dp*pi*n)
   gj = (2.0_dp - 2.0_dp*cos(lam))**(-d)/(1.0_dp - 2.0_dp*phi*cos(lam) + phi*phi)
   s1 = s1 + ij/gj
   s2 = s2 + log(gj)
end do
q = log(s1/m) + s2/m
end function whittle_objective

subroutine dft(f)
! discrete Fourier transform of f(0:n-1) for any n: radix-2 FFT when n is a power of two, else
! Bluestein's chirp-z algorithm on power-of-two FFTs
complex(dp), intent(inout) :: f(0:)
complex(dp), allocatable :: a(:), b(:), w(:)
integer :: n, m, k
real(dp) :: ang
n = size(f)
if (iand(n, n - 1) == 0) then
   call fft_inplace(f)
   return
end if
m = next_pow2(2*n - 1)
allocate (a(0:m - 1), b(0:m - 1), w(0:n - 1))
do k = 0, n - 1
   ang = pi*mod(int(k, 8)*int(k, 8), int(2*n, 8))/n
   w(k) = cmplx(cos(ang), -sin(ang), dp)
end do
a = (0.0_dp, 0.0_dp)
b = (0.0_dp, 0.0_dp)
a(0:n - 1) = f*w
b(0) = conjg(w(0))
do k = 1, n - 1
   b(k) = conjg(w(k))
   b(m - k) = conjg(w(k))
end do
call fft_inplace(a)
call fft_inplace(b)
a = a*b
call fft_inplace(a, inverse=.true.)
f = a(0:n - 1)*w
end subroutine dft

real(dp) function neg_whittle(z) result(f)
real(dp), intent(in) :: z(:)
real(dp) :: phi, d
call to_params(z, phi, d)
f = whittle_objective(phi, d, fit_x)
if (.not. is_finite(f)) f = huge(1.0_dp)
end function neg_whittle

subroutine nelder_mead(f, x, fx, step, ftol, xtol, max_eval, n_eval)
! Nelder-Mead simplex minimisation of f from x (standard reflection 1, expansion 2, contraction
! 0.5, shrink 0.5), stopping when the simplex spread in f and x is below ftol and xtol
procedure(obj_fn) :: f
real(dp), intent(inout) :: x(:)
real(dp), intent(out) :: fx
real(dp), intent(in), optional :: step, ftol, xtol
integer, intent(in), optional :: max_eval
integer, intent(out), optional :: n_eval
real(dp) :: s(size(x), size(x) + 1), fs(size(x) + 1), xc(size(x)), xr(size(x)), xe(size(x)), &
   xk(size(x)), fr, fe, fk, st, ft, xt
integer :: n, i, ne, me, best, worst, k
n = size(x)
st = 0.1_dp; if (present(step)) st = step
ft = 1.0e-10_dp; if (present(ftol)) ft = ftol
xt = 1.0e-8_dp; if (present(xtol)) xt = xtol
me = 400*n; if (present(max_eval)) me = max_eval
s(:, 1) = x
do i = 1, n
   s(:, i + 1) = x
   s(i, i + 1) = x(i) + st
end do
do i = 1, n + 1
   fs(i) = f(s(:, i))
end do
ne = n + 1
do
   call sort_simplex(s, fs)
   if (abs(fs(n + 1) - fs(1)) <= ft*(abs(fs(1)) + 1.0e-30_dp) .and. &
      maxval(abs(s(:, 2:) - spread(s(:, 1), 2, n))) <= xt) exit
   if (ne >= me) exit
   best = 1
   worst = n + 1
   xc = sum(s(:, 1:n), dim=2)/n
   xr = xc + (xc - s(:, worst))
   fr = f(xr); ne = ne + 1
   if (fr < fs(best)) then
      xe = xc + 2.0_dp*(xc - s(:, worst))
      fe = f(xe); ne = ne + 1
      if (fe < fr) then
         s(:, worst) = xe; fs(worst) = fe
      else
         s(:, worst) = xr; fs(worst) = fr
      end if
   else if (fr < fs(n)) then
      s(:, worst) = xr; fs(worst) = fr
   else
      if (fr < fs(worst)) then
         xk = xc + 0.5_dp*(xr - xc)          ! outside contraction
      else
         xk = xc + 0.5_dp*(s(:, worst) - xc) ! inside contraction
      end if
      fk = f(xk); ne = ne + 1
      if (fk < min(fr, fs(worst))) then
         s(:, worst) = xk; fs(worst) = fk
      else
         do k = 2, n + 1
            s(:, k) = s(:, 1) + 0.5_dp*(s(:, k) - s(:, 1))
            fs(k) = f(s(:, k)); ne = ne + 1
         end do
      end if
   end if
end do
x = s(:, 1)
fx = fs(1)
if (present(n_eval)) n_eval = ne
end subroutine nelder_mead

subroutine sort_simplex(s, fs)
real(dp), intent(inout) :: s(:, :), fs(:)
integer :: i, j
real(dp) :: tf, tv(size(s, 1))
do i = 2, size(fs)
   tf = fs(i); tv = s(:, i)
   j = i - 1
   do while (j >= 1)
      if (fs(j) <= tf) exit
      fs(j + 1) = fs(j); s(:, j + 1) = s(:, j)
      j = j - 1
   end do
   fs(j + 1) = tf; s(:, j + 1) = tv
end do
end subroutine sort_simplex

function fit_arfima(x, method, include_ar, d0, phi0) result(r)
! fit arfima(1,d,0) with a mean to the finite values of x (include_ar = .false. fits
! arfima(0,d,0)); method 'mle' (default) or 'whittle'; d0, phi0 are optional starting values
! (by default the best point of a coarse grid)
real(dp), intent(in) :: x(:)
character(len=*), intent(in), optional :: method
logical, intent(in), optional :: include_ar
real(dp), intent(in), optional :: d0, phi0
type(arfima_fit_t) :: r
real(dp), allocatable :: z(:)
real(dp) :: phi, d, fx, ll, mu, s2, im, best, fv, h(3), hess(3, 3), cov(3, 3), th(2, 2), &
   thinv(2, 2), p3(3), pp(3), pm(3), mp(3), mm(3)
real(dp) :: dg(5) = [-0.3_dp, -0.1_dp, 0.0_dp, 0.1_dp, 0.3_dp], pg(5) = [-0.5_dp, -0.2_dp, &
   0.0_dp, 0.2_dp, 0.5_dp]
integer :: ne, i, j, k, l, npar
logical :: ok
character(len=:), allocatable :: m
m = 'mle'; if (present(method)) m = method
fit_has_ar = .true.; if (present(include_ar)) fit_has_ar = include_ar
fit_x = pack(x, .not. is_nan(x))
r%n_obs = size(fit_x)
r%method = m
if (r%n_obs < 20) call qis_error('fit_arfima: need at least 20 observations')
npar = merge(2, 1, fit_has_ar)
allocate (z(npar))
! starting point: coarse grid (Whittle objective, cheap) unless given
if (present(d0) .or. present(phi0)) then
   z = 0.0_dp
   if (present(d0)) z(1) = atanh(d0/0.4999_dp)
   if (fit_has_ar .and. present(phi0)) z(2) = atanh(phi0/0.9999_dp)
else
   best = huge(1.0_dp)
   do i = 1, size(dg)
      do j = 1, merge(size(pg), 1, fit_has_ar)
         if (fit_has_ar) then
            fv = whittle_objective(pg(j), dg(i), fit_x)
         else
            fv = whittle_objective(0.0_dp, dg(i), fit_x)
         end if
         if (fv < best) then
            best = fv
            z(1) = atanh(dg(i)/0.4999_dp)
            if (fit_has_ar) z(2) = atanh(pg(j)/0.9999_dp)
         end if
      end do
   end do
end if
select case (m)
case ('mle')
   call nelder_mead(neg_profile_mle, z, fx, step=0.2_dp, ftol=1.0e-12_dp, xtol=1.0e-7_dp, &
      n_eval=ne)
   call to_params(z, phi, d)
   call profile_loglik(fit_x, phi, d, ll, mu, s2, im)
case ('whittle')
   call nelder_mead(neg_whittle, z, fx, step=0.2_dp, ftol=1.0e-13_dp, xtol=1.0e-8_dp, n_eval=ne)
   call to_params(z, phi, d)
   mu = sum(fit_x)/r%n_obs
   ! Whittle sigma^2 = 2 pi mean(I_j / g_j) = 2 pi exp(Q - mean log g)
   s2 = whittle_sigma2(phi, d, fit_x)
   ll = -0.5_dp*r%n_obs*fx
   im = nan()
case default
   call qis_error("fit_arfima: method must be 'mle' or 'whittle'")
end select
r%n_eval = ne
r%sigma2 = s2
r%loglik = ll
r%table = nan()
r%table(1, 1) = phi
r%table(2, 1) = d
r%table(3, 1) = mu
! observed standard errors: numerical Hessian of the exact log likelihood in (phi, d, mu)
p3 = [phi, d, mu]
h = [1.0e-4_dp, 1.0e-4_dp, 1.0e-4_dp*max(sqrt(s2), 1.0e-12_dp)]
hess = 0.0_dp
do k = 1, 3
   do l = k, 3
      if ((k == 1 .or. l == 1) .and. .not. fit_has_ar) cycle
      pp = p3; pp(k) = pp(k) + h(k); pp(l) = pp(l) + h(l)
      pm = p3; pm(k) = pm(k) + h(k); pm(l) = pm(l) - h(l)
      mp = p3; mp(k) = mp(k) - h(k); mp(l) = mp(l) + h(l)
      mm = p3; mm(k) = mm(k) - h(k); mm(l) = mm(l) - h(l)
      hess(k, l) = (ll_at(pp) - ll_at(pm) - ll_at(mp) + ll_at(mm))/(4.0_dp*h(k)*h(l))
      hess(l, k) = hess(k, l)
   end do
end do
if (fit_has_ar) then
   cov = inverse(-hess, ok)
   if (ok) then
      do k = 1, 3
         if (cov(k, k) > 0.0_dp) r%table(k, 2) = sqrt(cov(k, k))
      end do
   end if
else
   cov(1:2, 1:2) = inverse(-hess(2:3, 2:3), ok)
   if (ok) then
      if (cov(1, 1) > 0.0_dp) r%table(2, 2) = sqrt(cov(1, 1))
      if (cov(2, 2) > 0.0_dp) r%table(3, 2) = sqrt(cov(2, 2))
   end if
end if
! theoretical standard errors: asymptotic information of (phi, d); GLS variance of the mean
if (fit_has_ar) then
   th(1, 1) = 1.0_dp/(1.0_dp - phi*phi)
   if (abs(phi) > 1.0e-12_dp) then
      th(1, 2) = -log(1.0_dp - phi)/phi
   else
      th(1, 2) = 1.0_dp
   end if
   th(2, 1) = th(1, 2)
   th(2, 2) = pi*pi/6.0_dp
   thinv = inverse(th, ok)
   if (ok) then
      if (thinv(1, 1) > 0.0_dp) r%table(1, 3) = sqrt(thinv(1, 1)/r%n_obs)
      if (thinv(2, 2) > 0.0_dp) r%table(2, 3) = sqrt(thinv(2, 2)/r%n_obs)
   end if
else
   r%table(2, 3) = sqrt(6.0_dp/(pi*pi*r%n_obs))
end if
if (is_nan(im)) then
   call profile_loglik(fit_x, phi, d, fv, mp(1), mp(2), im)
end if
r%table(3, 3) = sqrt(s2/im)
do k = 1, 3
   r%table(k, 4) = r%table(k, 1)/r%table(k, 2)
   r%table(k, 5) = 2.0_dp*(1.0_dp - norm_cdf(abs(r%table(k, 4))))
end do
if (.not. fit_has_ar) r%table(1, :) = nan()
contains
   real(dp) function ll_at(q) result(v)
   real(dp), intent(in) :: q(3)
   if (abs(q(1)) >= 1.0_dp .or. abs(q(2)) >= 0.5_dp) then
      v = nan()
   else
      v = arfima_loglik(fit_x, q(1), q(2), q(3))
   end if
   end function ll_at
end function fit_arfima

real(dp) function whittle_sigma2(phi, d, x) result(s2)
! Whittle estimate of the innovation variance 2 pi mean_j I_j / g_j
real(dp), intent(in) :: phi, d, x(:)
complex(dp), allocatable :: f(:)
real(dp) :: lam, gj, s1
integer :: n, j, m
n = size(x)
m = (n - 1)/2
allocate (f(0:n - 1))
f = cmplx(x - sum(x)/n, 0.0_dp, dp)
call dft(f)
s1 = 0.0_dp
do j = 1, m
   lam = 2.0_dp*pi*j/n
   gj = (2.0_dp - 2.0_dp*cos(lam))**(-d)/(1.0_dp - 2.0_dp*phi*cos(lam) + phi*phi)
   s1 = s1 + abs(f(j))**2/(2.0_dp*pi*n)/gj
end do
s2 = 2.0_dp*pi*s1/m
end function whittle_sigma2

end module tf_arfima_fit
