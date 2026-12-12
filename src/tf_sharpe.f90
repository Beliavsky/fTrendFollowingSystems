! Fortran translation of TrendFollowingSystems by Artur Sepp and Vladimir Lucic, MIT License.
! trendfollowing/analytics/sharpe.py: analytical sharpe ratio of the european tf system.
! daily strategy return f_t = (l*sigma_target/sqrt(af)) * S_{t-1} * z_t with the signal
! S_{t-1} a filter of {z_{t-1}, z_{t-2}, ...}; E[f] and Var[f] follow under jointly gaussian z
! with mean mu, variance theta and acf rho(m) from the isserlis theorem, and the annualised
! sharpe sr = sqrt(af) E[f]/sqrt(Var[f]) is independent of sigma_target and of the loading l.
! kurtosis extension: Var[f] gains kappa*K_sig with K_sig = sum_{s>=1} psi_s^2 b_{s-1}^2.
! reference: Sepp, A. and Lucic, V., The Science and Practice of Trend-Following Systems,
! https://ssrn.com/abstract=3167787
module tf_sharpe
use qis_kinds, only: dp, nan, is_nan, qis_error
use tf_filters, only: span_to_nu, compute_ewm_long_short_weights
use tf_autocorrelation, only: population_acf, compute_psi_nu
use tf_special, only: lfilter_ar1
implicit none
private
public :: signal_moments_t, compute_signal_moments, compute_daily_moments, &
   compute_annualised_sharpe, compute_kurtosis_loading, kurtosis_loading_ar1, &
   sharpe_white_noise, sharpe_white_noise_approx, sharpe_ar1, sharpe_ar1_approx, sharpe_arfima, &
   expected_annual_return, compute_realized_sharpe

type :: signal_moments_t
   ! moments of the signal S_{t-1} relative to z: E[S] = mu*s_mean, Var[S] = theta*s_var,
   ! Cov(z_t, S_{t-1}) = theta*s_cov
   real(dp) :: s_mean, s_var, s_cov
end type signal_moments_t

interface compute_realized_sharpe
   module procedure compute_realized_sharpe_1d, compute_realized_sharpe_2d
end interface compute_realized_sharpe

contains

function compute_signal_moments(rho, long_span, short_span) result(sm)
! moments of the variance-preserving (long-short) ewma signal under the population acf rho(0:)
! single filter with loading l: E[S] = l*mu, Var[S] = theta*l^2*(1-nu)(1+2*psi)/(1+nu),
! Cov = theta*l*(1-nu)*psi/nu; long-short: S = l1*L1 - l2*L2 with the cross term
! Cov(L1,L2) = theta*(1-nu1)(1-nu2)(1+psi1+psi2)/(1-nu1*nu2)
real(dp), intent(in) :: rho(0:)
real(dp), intent(in), optional :: long_span, short_span
type(signal_moments_t) :: sm
real(dp) :: ls, l1, l2, nu1, nu2, psi1, psi2, v1, v2, c1, c2, cross
ls = 250.0_dp; if (present(long_span)) ls = long_span
call compute_ewm_long_short_weights(l1, l2, ls, short_span)
nu1 = span_to_nu(ls)
psi1 = compute_psi_nu(rho, nu1)
v1 = (1.0_dp - nu1)*(1.0_dp + 2.0_dp*psi1)/(1.0_dp + nu1)
c1 = (1.0_dp - nu1)*psi1/nu1
if (.not. present(short_span)) then
   sm%s_mean = l1
   sm%s_var = l1**2*v1
   sm%s_cov = l1*c1
else
   nu2 = span_to_nu(short_span)
   psi2 = compute_psi_nu(rho, nu2)
   v2 = (1.0_dp - nu2)*(1.0_dp + 2.0_dp*psi2)/(1.0_dp + nu2)
   c2 = (1.0_dp - nu2)*psi2/nu2
   cross = (1.0_dp - nu1)*(1.0_dp - nu2)*(1.0_dp + psi1 + psi2)/(1.0_dp - nu1*nu2)
   sm%s_mean = l1 - l2
   sm%s_var = l1**2*v1 + l2**2*v2 - 2.0_dp*l1*l2*cross
   sm%s_cov = l1*c1 - l2*c2
end if
end function compute_signal_moments

subroutine compute_daily_moments(mean_f, var_f, rho, long_span, short_span, mean, variance)
! daily mean and variance of f_t / c with c = l*sigma_target/sqrt(af), via the isserlis
! product-variance formula: E[f/c] = theta*s_cov + mu^2*s_mean,
! Var[f/c] = theta*(theta*(s_var + s_cov^2) + mu^2*(s_var + s_mean^2 + 2*s_mean*s_cov))
real(dp), intent(out) :: mean_f, var_f
real(dp), intent(in) :: rho(0:)
real(dp), intent(in), optional :: long_span, short_span, mean, variance
type(signal_moments_t) :: sm
real(dp) :: mu, theta
mu = 0.0_dp; if (present(mean)) mu = mean
theta = 1.0_dp; if (present(variance)) theta = variance
if (theta <= 0.0_dp) call qis_error('compute_daily_moments: variance must be positive')
sm = compute_signal_moments(rho, long_span, short_span)
mean_f = theta*sm%s_cov + mu**2*sm%s_mean
var_f = theta*(theta*(sm%s_var + sm%s_cov**2) + &
   mu**2*(sm%s_var + sm%s_mean**2 + 2.0_dp*sm%s_mean*sm%s_cov))
end subroutine compute_daily_moments

real(dp) function compute_annualised_sharpe(rho, long_span, short_span, sr_underlying, variance, &
   kappa, ma_weights, af) result(sr)
! annualised sharpe of the european tf system sr = sqrt(af)*E[f]/sqrt(Var[f]); for kappa /= 0
! the variance gains variance^2*kappa*K_sig with the loading of compute_kurtosis_loading
real(dp), intent(in) :: rho(0:)
real(dp), intent(in), optional :: long_span, short_span, sr_underlying, variance, kappa, af
real(dp), intent(in), optional :: ma_weights(:)
real(dp) :: sru, theta, kap, a, mean, mean_f, var_f
sru = 0.0_dp; if (present(sr_underlying)) sru = sr_underlying
theta = 1.0_dp; if (present(variance)) theta = variance
kap = 0.0_dp; if (present(kappa)) kap = kappa
a = 260.0_dp; if (present(af)) a = af
mean = sru*sqrt(theta)/sqrt(a)
call compute_daily_moments(mean_f, var_f, rho, long_span, short_span, mean, theta)
if (kap /= 0.0_dp) then
   if (.not. present(ma_weights)) call qis_error( &
      'compute_annualised_sharpe: ma_weights is required for the kurtosis term')
   var_f = var_f + theta**2*kap*compute_kurtosis_loading(ma_weights, long_span, short_span)
end if
sr = sqrt(a)*mean_f/sqrt(var_f)
end function compute_annualised_sharpe

real(dp) function compute_kurtosis_loading(ma_weights, long_span, short_span) result(k_sig)
! kurtosis loading of the signal K_sig = sum_{s>=1} psi_s^2 b_{s-1}^2 with
! b_u = l1*c1_u - l2*c2_u, c_u = (1-nu) sum_{m<=u} nu^m psi_{u-m}; ma_weights are the
! normalised moving-average weights psi of the returns (sum psi^2 = 1)
real(dp), intent(in) :: ma_weights(:)
real(dp), intent(in), optional :: long_span, short_span
real(dp) :: ls, l1, l2, nu1, nu2, nrm
real(dp) :: b(size(ma_weights))
integer :: n
n = size(ma_weights)
if (n < 2) call qis_error('compute_kurtosis_loading: ma_weights must have at least two weights')
nrm = sum(ma_weights**2)
if (abs(nrm - 1.0_dp) > 1.0e-3_dp) &
   call qis_error('compute_kurtosis_loading: ma_weights must satisfy sum psi^2 = 1')
ls = 250.0_dp; if (present(long_span)) ls = long_span
call compute_ewm_long_short_weights(l1, l2, ls, short_span)
nu1 = span_to_nu(ls)
b = l1*(1.0_dp - nu1)*lfilter_ar1(ma_weights, nu1)
if (present(short_span)) then
   nu2 = span_to_nu(short_span)
   b = b - l2*(1.0_dp - nu2)*lfilter_ar1(ma_weights, nu2)
end if
k_sig = sum(ma_weights(2:)**2*b(:n - 1)**2)
end function compute_kurtosis_loading

real(dp) function kurtosis_loading_ar1(phi, long_span) result(k)
! closed form of the unit-mass kurtosis loading K_nu for the ar-1 process (paper eq sr_ar1_k)
! K_nu = (1-nu)^2 (1-phi^2)^2/(phi-nu)^2 * (phi^4/(1-phi^4) - 2 nu phi^3/(1-nu phi^3) +
! nu^2 phi^2/(1-nu^2 phi^2))
real(dp), intent(in) :: phi
real(dp), intent(in), optional :: long_span
real(dp) :: nu, bracket, ls
if (.not. abs(phi) < 1.0_dp) call qis_error('kurtosis_loading_ar1: phi must satisfy |phi| < 1')
ls = 250.0_dp; if (present(long_span)) ls = long_span
nu = span_to_nu(ls)
bracket = phi**4/(1.0_dp - phi**4) - 2.0_dp*nu*phi**3/(1.0_dp - nu*phi**3) + &
   nu**2*phi**2/(1.0_dp - nu**2*phi**2)
k = (1.0_dp - nu)**2*(1.0_dp - phi**2)**2/(phi - nu)**2*bracket
end function kurtosis_loading_ar1

real(dp) function sharpe_white_noise(long_span, short_span, sr_underlying, af) result(sr)
! exact tf sharpe under white noise with drift, from the generic formula with rho = delta_{m=0}
! single filter: sr = sr_z^2*sqrt(span/af) / sqrt(1 + (sr_z^2/af)*(span+1))
real(dp), intent(in), optional :: long_span, short_span, sr_underlying, af
real(dp) :: sru
sru = 0.5_dp; if (present(sr_underlying)) sru = sr_underlying
sr = compute_annualised_sharpe(population_acf(n_lags=1), long_span, short_span, sru, af=af)
end function sharpe_white_noise

real(dp) function sharpe_white_noise_approx(long_span, sr_underlying, af) result(sr)
! leading-order tf sharpe under white noise: sr ~= sr_z^2 * sqrt(span/af)
real(dp), intent(in), optional :: long_span, sr_underlying, af
real(dp) :: ls, sru, a
ls = 250.0_dp; if (present(long_span)) ls = long_span
sru = 0.5_dp; if (present(sr_underlying)) sru = sr_underlying
a = 260.0_dp; if (present(af)) a = af
sr = sru**2*sqrt(ls/a)
end function sharpe_white_noise_approx

real(dp) function sharpe_ar1(phi, long_span, short_span, sr_underlying, af, n_lags) result(sr)
! exact tf sharpe under ar-1 with coefficient phi, psi_nu = nu*phi/(1-nu*phi)
real(dp), intent(in) :: phi
real(dp), intent(in), optional :: long_span, short_span, sr_underlying, af
integer, intent(in), optional :: n_lags
integer :: nl
nl = 1000; if (present(n_lags)) nl = n_lags
sr = compute_annualised_sharpe(population_acf(n_lags=nl, phi=phi), long_span, short_span, &
   sr_underlying, af=af)
end function sharpe_ar1

real(dp) function sharpe_ar1_approx(phi, long_span, af) result(sr)
! leading-order tf sharpe under zero-drift ar-1: sr ~= 2*phi*sqrt(af)*sqrt(span)/(span+1)
real(dp), intent(in) :: phi
real(dp), intent(in), optional :: long_span, af
real(dp) :: ls, a
ls = 250.0_dp; if (present(long_span)) ls = long_span
a = 260.0_dp; if (present(af)) a = af
sr = 2.0_dp*phi*sqrt(a)*sqrt(ls)/(ls + 1.0_dp)
end function sharpe_ar1_approx

real(dp) function sharpe_arfima(d, phi, long_span, short_span, sr_underlying, af, n_lags) result(sr)
! exact tf sharpe under arfima(1,d,0) using the sowell acf, truncated at n_lags
real(dp), intent(in) :: d
real(dp), intent(in), optional :: phi, long_span, short_span, sr_underlying, af
integer, intent(in), optional :: n_lags
integer :: nl
real(dp) :: p
nl = 2000; if (present(n_lags)) nl = n_lags
p = 0.0_dp; if (present(phi)) p = phi
sr = compute_annualised_sharpe(population_acf(n_lags=nl, phi=p, d=d), long_span, short_span, &
   sr_underlying, af=af)
end function sharpe_arfima

real(dp) function expected_annual_return(rho, long_span, short_span, sr_underlying, vol_target, &
   af) result(f)
! expected annual return af*c*E[f/c] with c = sigma_target/sqrt(af) (loadings inside the
! signal moments); cross-checks F_1y = c_1y*(phi_nu - 1) + (l*sigma_target/sqrt(af))*sr_z^2
real(dp), intent(in) :: rho(0:)
real(dp), intent(in), optional :: long_span, short_span, sr_underlying, vol_target, af
real(dp) :: sru, vt, a, mean_f, var_f
sru = 0.0_dp; if (present(sr_underlying)) sru = sr_underlying
vt = 0.15_dp; if (present(vol_target)) vt = vol_target
a = 260.0_dp; if (present(af)) a = af
call compute_daily_moments(mean_f, var_f, rho, long_span, short_span, sru/sqrt(a), 1.0_dp)
f = a*(vt/sqrt(a))*mean_f
end function expected_annual_return

real(dp) function compute_realized_sharpe_1d(returns, af, ddof) result(sr)
! realized Sharpe SR = sqrt(af) * mean / std(ddof) of periodic simple excess returns (numpy
! array branch: NaN propagates)
real(dp), intent(in) :: returns(:)
real(dp), intent(in), optional :: af
integer, intent(in), optional :: ddof
real(dp) :: a, m
integer :: dd, n
a = 260.0_dp; if (present(af)) a = af
dd = 1; if (present(ddof)) dd = ddof
n = size(returns)
m = sum(returns)/n
sr = sqrt(a)*m/sqrt(sum((returns - m)**2)/(n - dd))
end function compute_realized_sharpe_1d

function compute_realized_sharpe_2d(returns, af, ddof) result(sr)
! DataFrame branch: per column, NaN skipped (pandas mean / std)
real(dp), intent(in) :: returns(:, :)
real(dp), intent(in), optional :: af
integer, intent(in), optional :: ddof
real(dp) :: sr(size(returns, 2))
real(dp) :: a, m
integer :: dd, n, j
a = 260.0_dp; if (present(af)) a = af
dd = 1; if (present(ddof)) dd = ddof
do j = 1, size(returns, 2)
   n = count(.not. is_nan(returns(:, j)))
   if (n <= dd) then
      sr(j) = nan()
      cycle
   end if
   m = sum(returns(:, j), mask=.not. is_nan(returns(:, j)))/n
   sr(j) = sqrt(a)*m/sqrt(sum((returns(:, j) - m)**2, mask=.not. is_nan(returns(:, j)))/(n - dd))
end do
end function compute_realized_sharpe_2d

end module tf_sharpe
