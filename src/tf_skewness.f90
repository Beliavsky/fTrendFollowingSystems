! Fortran translation of TrendFollowingSystems by Artur Sepp and Vladimir Lucic, MIT License.
! trendfollowing/analytics/skewness.py: closed-form skewness of aggregated european tf returns
! under white noise. With f_t = S_{t-1} z_t, S a unit-variance linear signal and z iid N(0,1),
! E[f_t^2 f_{t-h}] = 2 w_h R_S(h), so E[F_T^3] = 6 sum_h (T-h) w_h R_S(h) and Var[F_T] = T.
! The ewma filter gives skew(T) = 6 nu [T(1-nu^2) - 1 + nu^{2T}] / ((1-nu^2)^{3/2} T^{3/2}),
! with the master curve skew ~ 6 nu u(x), x = (1-nu^2) T, u(x) = (x-1+exp(-x))/x^{3/2},
! peaking at x* = 2.1491.
! reference: Sepp, A. and Lucic, V., The Science and Practice of Trend-Following Systems,
! https://ssrn.com/abstract=3167787
module tf_skewness
use qis_kinds, only: dp, qis_error
use tf_filters, only: span_to_nu
use tf_special, only: brentq
implicit none
private
public :: aggregated_third_moment_white_noise, skewness_white_noise, skewness_master_curve, &
   skewness_peak_horizon

contains

real(dp) function aggregated_third_moment_white_noise(signal_weights, signal_acf, horizon) result(m3)
! E[F_T^3] = 6 sum_{h=1}^{T-1} (T-h) w_h R_S(h) for a generic unit-variance linear signal;
! signal_weights are w_1, w_2, ... and signal_acf is R_S(1), R_S(2), ...
real(dp), intent(in) :: signal_weights(:), signal_acf(:)
integer, intent(in) :: horizon
integer :: n_lags, h
if (horizon < 1) call qis_error('aggregated_third_moment_white_noise: horizon must be at least 1')
if (size(signal_weights) /= size(signal_acf)) call qis_error( &
   'aggregated_third_moment_white_noise: signal_weights and signal_acf must have equal length')
n_lags = min(horizon - 1, size(signal_weights))
m3 = 0.0_dp
do h = 1, n_lags
   m3 = m3 + (horizon - h)*signal_weights(h)*signal_acf(h)
end do
m3 = 6.0_dp*m3
end function aggregated_third_moment_white_noise

elemental real(dp) function skewness_white_noise(horizon, span) result(skew)
! skew(T) = 6 nu [T(1-nu^2) - 1 + nu^{2T}] / ((1-nu^2)^{3/2} T^{3/2}) of the T-period return of
! the single-filter european system: zero at T = 1, positive for T >= 2
real(dp), intent(in) :: horizon, span
real(dp) :: nu, one_m_nu2
nu = 1.0_dp - 2.0_dp/(span + 1.0_dp)
one_m_nu2 = 1.0_dp - nu*nu
skew = 6.0_dp*nu*(horizon*one_m_nu2 - 1.0_dp + nu**(2.0_dp*horizon))/ &
   (one_m_nu2**1.5_dp*horizon**1.5_dp)
end function skewness_white_noise

elemental real(dp) function skewness_master_curve(x) result(u)
! large-span master curve u(x) = (x - 1 + exp(-x)) / x^{3/2}
real(dp), intent(in) :: x
u = (x - 1.0_dp + exp(-x))/x**1.5_dp
end function skewness_master_curve

real(dp) function skewness_peak_horizon(span) result(t_star)
! horizon of the maximal skewness in the large-span limit, T* = x*/(1-nu^2) with x* the root of
! 2x(1-exp(-x)) = 3(x-1+exp(-x)) on [1, 4]; T* is about 0.54 span
real(dp), intent(in) :: span
real(dp) :: nu, x_star
nu = span_to_nu(span)
x_star = brentq(peak_eq, 1.0_dp, 4.0_dp)
t_star = x_star/(1.0_dp - nu*nu)
end function skewness_peak_horizon

real(dp) function peak_eq(x)
real(dp), intent(in) :: x
peak_eq = 2.0_dp*x*(1.0_dp - exp(-x)) - 3.0_dp*(x - 1.0_dp + exp(-x))
end function peak_eq

end module tf_skewness
