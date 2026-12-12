! Fortran translation of TrendFollowingSystems by Artur Sepp and Vladimir Lucic, MIT License.
! trendfollowing/analytics/autocorrelation.py: population autocorrelation functions of white
! noise, ar-1 and arfima processes, the filtered sum psi_nu, and the normalised ma weights.
! reference: Sepp, A. and Lucic, V., The Science and Practice of Trend-Following Systems,
! https://ssrn.com/abstract=3167787
module tf_autocorrelation
use qis_kinds, only: dp, qis_error
use tf_special, only: hyp2f1, lfilter_ar1
implicit none
private
public :: population_acf, compute_psi_nu, power_autocorr, ma_weights, isclose

contains

elemental logical function isclose(a, b)
! np.isclose(a, b) with its defaults rtol = 1e-5, atol = 1e-8
real(dp), intent(in) :: a, b
isclose = abs(a - b) <= 1.0e-8_dp + 1.0e-5_dp*abs(b)
end function isclose

function population_acf(n_lags, phi, d) result(rho)
! population autocorrelation rho(m), m = 0..n_lags (stored rho(0:n_lags)), rho(0) = 1
! white noise: rho(m) = delta_{m=0}; ar-1: rho(m) = phi^m
! arfima(0,d,0): rho(m) = prod_{k=1..m} (k-1+d)/(k-d) (hosking 1981)
! arfima(1,d,0): sowell (1992) closed form via hyp2f1, normalised by gamma(0)
integer, intent(in), optional :: n_lags
real(dp), intent(in), optional :: phi, d
real(dp), allocatable :: rho(:)
real(dp), allocatable :: gammas(:)
real(dp) :: p, dd, c0, ratio1, ratio0, enumerator
integer :: n, m, h
n = 250; if (present(n_lags)) n = n_lags
p = 0.0_dp; if (present(phi)) p = phi
dd = 0.0_dp; if (present(d)) dd = d
if (.not. abs(p) < 1.0_dp) call qis_error('population_acf: phi must satisfy |phi| < 1')
if (.not. abs(dd) < 0.5_dp) call qis_error('population_acf: d must satisfy |d| < 0.5')
allocate (rho(0:n))
if (isclose(dd, 0.0_dp)) then
   if (isclose(p, 0.0_dp)) then
      rho = 0.0_dp
      rho(0) = 1.0_dp
   else
      do m = 0, n
         rho(m) = p**m
      end do
   end if
else if (isclose(p, 0.0_dp)) then
   ! stable recursion rho(m) = rho(m-1) * (m-1+d) / (m-d)
   rho(0) = 1.0_dp
   do m = 1, n
      rho(m) = rho(m - 1)*(m - 1.0_dp + dd)/(m - dd)
   end do
else
   ! sowell (1992) autocovariance of arfima(1,d,0) with unit innovation variance; the
   ! gamma-function ratio is computed by the recursion ratio0(h) = ratio0(h-1)*(h-1+d)/(h-d)
   c0 = gamma(1.0_dp - 2.0_dp*dd)/gamma(1.0_dp - dd)**2
   ratio1 = 1.0_dp/((1.0_dp - p)*hyp2f1(1.0_dp, 1.0_dp + dd, 1.0_dp - dd, p))
   allocate (gammas(0:n))
   ratio0 = 1.0_dp
   do h = 0, n
      if (h > 0) ratio0 = ratio0*(h - 1.0_dp + dd)/(h - dd)
      enumerator = hyp2f1(1.0_dp, dd + h, 1.0_dp - dd + h, p) + &
         hyp2f1(1.0_dp, dd - h, 1.0_dp - dd - h, p) - 1.0_dp
      gammas(h) = c0*ratio1*ratio0*enumerator
   end do
   rho = gammas/gammas(0)
end if
end function population_acf

real(dp) function compute_psi_nu(rho, nu) result(psi)
! psi_nu = sum_{m>=1} nu^m rho(m) = phi_nu - 1, truncated at the last lag of rho(0:)
real(dp), intent(in) :: rho(0:), nu
real(dp) :: nm
integer :: m
if (.not. (0.0_dp < nu .and. nu < 1.0_dp)) call qis_error('compute_psi_nu: nu must be in (0, 1)')
if (.not. isclose(rho(0), 1.0_dp)) call qis_error('compute_psi_nu: rho(0) must equal 1')
psi = 0.0_dp
nm = 1.0_dp
do m = 1, ubound(rho, 1)
   nm = nm*nu
   psi = psi + nm*rho(m)
end do
end function compute_psi_nu

function power_autocorr(delta, phi, n) result(acf)
! ar-1 branch (delta = 0) returns autocorrelation powers phi^h, h = 0..n-1, with lag 0 equal to
! one; arfima branches return the autocovariance gamma(h) with lag 0 set to zero, the
! convention used by expected_pnl_arfima. acf(1:n) holds lags 0..n-1
real(dp), intent(in) :: delta
real(dp), intent(in), optional :: phi
integer, intent(in), optional :: n
real(dp), allocatable :: acf(:)
real(dp) :: p, sigma0, ratio, ratio1, ratio0, enumerator, k
integer :: nn, h
p = 0.0_dp; if (present(phi)) p = phi
nn = 100; if (present(n)) nn = n
if (.not. abs(p) < 1.0_dp) call qis_error('power_autocorr: phi must satisfy |phi| < 1')
if (.not. abs(delta) < 0.5_dp) call qis_error('power_autocorr: delta must satisfy |delta| < 0.5')
if (nn < 1) call qis_error('power_autocorr: n must be at least 1')
allocate (acf(nn))
if (delta == 0.0_dp) then
   ! np.cumprod(phi * ones(n)) / phi = 1, phi, phi^2, ... (nan for phi = 0 as in numpy)
   do h = 1, nn
      acf(h) = p**h/p
   end do
else
   sigma0 = gamma(1.0_dp - 2.0_dp*delta)/gamma(1.0_dp - delta)**2
   ratio = gamma(1.0_dp - delta)/gamma(delta)
   if (isclose(p, 0.0_dp)) then
      do h = 1, nn
         k = real(h - 1, dp)
         acf(h) = ratio*exp(log_gamma(k + delta) - log_gamma(1.0_dp + k - delta))
      end do
      acf(1) = 0.0_dp
   else
      ratio1 = 1.0_dp/((1.0_dp - p)*hyp2f1(1.0_dp, 1.0_dp + delta, 1.0_dp - delta, p))
      do h = 1, nn
         k = real(h - 1, dp)
         ratio0 = ratio*exp(log_gamma(k + delta) - log_gamma(1.0_dp + k - delta))
         enumerator = hyp2f1(1.0_dp, k + delta, 1.0_dp - delta + k, p) + &
            hyp2f1(1.0_dp, delta - k, 1.0_dp - delta - k, p) - 1.0_dp
         acf(h) = ratio0*ratio1*enumerator
      end do
      acf(1) = 0.0_dp
   end if
   acf = sigma0*acf
end if
end function power_autocorr

function ma_weights(phi, d, n_lags) result(psi)
! normalised moving-average weights of the arfima(1,d,0) process, sum psi^2 = 1
! fractional weights pi_j = Gamma(j+d)/(Gamma(j+1)Gamma(d)) by the recursion
! pi_j = pi_{j-1}*(j-1+d)/j with pi_0 = 1; the ar part applies 1/(1 - phi*L)
real(dp), intent(in), optional :: phi, d
integer, intent(in), optional :: n_lags
real(dp), allocatable :: psi(:)
real(dp), allocatable :: pw(:)
real(dp) :: p, dd
integer :: n, j
p = 0.0_dp; if (present(phi)) p = phi
dd = 0.0_dp; if (present(d)) dd = d
n = 8000; if (present(n_lags)) n = n_lags
if (.not. abs(p) < 1.0_dp) call qis_error('ma_weights: phi must satisfy |phi| < 1')
if (.not. abs(dd) < 0.5_dp) call qis_error('ma_weights: d must satisfy |d| < 0.5')
allocate (pw(n))
pw(1) = 1.0_dp
do j = 1, n - 1
   pw(j + 1) = pw(j)*(j - 1.0_dp + dd)/j
end do
psi = lfilter_ar1(pw, p)
psi = psi/sqrt(sum(psi**2))
end function ma_weights

end module tf_autocorrelation
