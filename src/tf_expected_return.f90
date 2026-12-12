! Fortran translation of TrendFollowingSystems by Artur Sepp and Vladimir Lucic, MIT License.
! trendfollowing/analytics/expected_return.py: expected annual return and turnover of the
! european tf system per return process (paper corollaries).
! reference: Sepp, A. and Lucic, V., The Science and Practice of Trend-Following Systems,
! https://ssrn.com/abstract=3167787
module tf_expected_return
use qis_kinds, only: dp, pi
use tf_filters, only: span_to_nu, compute_ewm_long_short_weights
use tf_autocorrelation, only: power_autocorr
implicit none
private
public :: expected_pnl_white_noise, expected_pnl_ar1, expected_pnl_ma1, expected_pnl_arfima, &
   expected_turnover

contains

subroutine defaults(vol_target, mean, annualization_factor, vt, mu, af)
real(dp), intent(in), optional :: vol_target, mean, annualization_factor
real(dp), intent(out) :: vt, mu, af
vt = 0.15_dp; if (present(vol_target)) vt = vol_target
mu = 0.0_dp; if (present(mean)) mu = mean
af = 260.0_dp; if (present(annualization_factor)) af = annualization_factor
end subroutine defaults

real(dp) function expected_pnl_white_noise(long_span, short_span, mean, vol_target, &
   annualization_factor) result(pnl)
! expected annual return under white noise (drift channel only):
! F = sigma_target/sqrt(a) * (w_l - w_s) * mu^2; the autocorrelation channel is zero
real(dp), intent(in) :: long_span
real(dp), intent(in), optional :: short_span, mean, vol_target, annualization_factor
real(dp) :: wl, ws, vt, mu, af
call defaults(vol_target, mean, annualization_factor, vt, mu, af)
call compute_ewm_long_short_weights(wl, ws, long_span, short_span)
if (present(short_span)) then
   pnl = (wl - ws)*mu**2
else
   pnl = wl*mu**2
end if
pnl = vt*pnl/sqrt(af)
end function expected_pnl_white_noise

real(dp) function expected_pnl_ar1(phi, long_span, short_span, vol_target, mean, &
   annualization_factor) result(pnl)
! expected annual return under ar-1 (paper corollary): per leg sqrt(a)*sigma_target * w *
! phi*(1-nu)/(1-nu*phi); the drift channel adds the white-noise term when mean > 0
real(dp), intent(in) :: phi, long_span
real(dp), intent(in), optional :: short_span, vol_target, mean, annualization_factor
real(dp) :: wl, ws, vt, mu, af, ln, sn
call defaults(vol_target, mean, annualization_factor, vt, mu, af)
call compute_ewm_long_short_weights(wl, ws, long_span, short_span)
ln = span_to_nu(long_span)
if (present(short_span)) then
   sn = span_to_nu(short_span)
   pnl = wl*phi*(1.0_dp - ln)/(1.0_dp - ln*phi) - ws*phi*(1.0_dp - sn)/(1.0_dp - sn*phi)
else
   pnl = wl*phi*(1.0_dp - ln)/(1.0_dp - ln*phi)
end if
pnl = sqrt(af)*vt*pnl
if (mu > 0.0_dp) pnl = pnl + expected_pnl_white_noise(long_span, short_span, mu, vt, af)
end function expected_pnl_ar1

real(dp) function expected_pnl_ma1(phi, long_span, short_span, vol_target, mean, &
   annualization_factor) result(pnl)
! expected annual return under ma-1: rho(1) = phi/(1+phi^2) is the only non-zero
! autocorrelation, so the channel per leg is w * phi*(1-nu)/(1+phi^2)
real(dp), intent(in) :: phi, long_span
real(dp), intent(in), optional :: short_span, vol_target, mean, annualization_factor
real(dp) :: wl, ws, vt, mu, af, ln, sn
call defaults(vol_target, mean, annualization_factor, vt, mu, af)
call compute_ewm_long_short_weights(wl, ws, long_span, short_span)
ln = span_to_nu(long_span)
if (present(short_span)) then
   sn = span_to_nu(short_span)
   pnl = wl*phi*(1.0_dp - ln)/(1.0_dp + phi*phi) - ws*phi*(1.0_dp - sn)/(1.0_dp + phi*phi)
else
   pnl = wl*phi*(1.0_dp - ln)/(1.0_dp + phi*phi)
end if
pnl = sqrt(af)*vt*pnl
if (mu > 0.0_dp) pnl = pnl + expected_pnl_white_noise(long_span, short_span, mu, vt, af)
end function expected_pnl_ma1

real(dp) function expected_pnl_arfima(delta, long_span, short_span, phi, vol_target, mean, &
   annualization_factor) result(pnl)
! expected annual return under arfima(1,delta,0): the autocorrelation channel evaluates
! h * sum_m nu^m gamma(m) on the sowell autocovariances of power_autocorr (150 lags) per
! filter leg, h = (1-nu)/nu; the drift channel adds the white-noise term when mean > 0
real(dp), intent(in) :: delta, long_span
real(dp), intent(in), optional :: short_span, phi, vol_target, mean, annualization_factor
real(dp), allocatable :: pk(:)
real(dp) :: wl, ws, vt, mu, af, p
call defaults(vol_target, mean, annualization_factor, vt, mu, af)
p = 0.0_dp; if (present(phi)) p = phi
pk = power_autocorr(delta=delta, phi=p, n=150)
call compute_ewm_long_short_weights(wl, ws, long_span, short_span)
if (present(short_span)) then
   pnl = wl*nu_filter(long_span) - ws*nu_filter(short_span)
else
   pnl = wl*nu_filter(long_span)
end if
pnl = (sqrt(af)*vt)*pnl
if (mu > 0.0_dp) pnl = pnl + expected_pnl_white_noise(long_span, short_span, mu, vt, af)
contains
   real(dp) function nu_filter(span) result(s)
   real(dp), intent(in) :: span
   real(dp) :: nu, nu_m
   integer :: k
   nu = span_to_nu(span)
   s = 0.0_dp
   nu_m = 1.0_dp
   do k = 1, size(pk)
      s = s + nu_m*pk(k)
      nu_m = nu_m*nu
   end do
   s = (1.0_dp - nu)/nu*s
   end function nu_filter
end function expected_pnl_arfima

real(dp) function expected_turnover(long_span, short_span, annualization_factor, vol_target) &
   result(turnover)
! expected annualised turnover under serial independence: U = 2*a*sigma_target*sqrt(zeta/pi)
! with zeta = 1 - nu for the single filter and the q-normalised raw-filter difference variance
! for the long-short filter (paper eq tur_ls)
real(dp), intent(in) :: long_span
real(dp), intent(in), optional :: short_span, annualization_factor, vol_target
real(dp) :: af, vt, nl, ns, coeff, d_norm, q, zeta
af = 260.0_dp; if (present(annualization_factor)) af = annualization_factor
vt = 0.15_dp; if (present(vol_target)) vt = vol_target
nl = span_to_nu(long_span)
coeff = 2.0_dp*af*vt*sqrt(1.0_dp/pi)
if (.not. present(short_span)) then
   turnover = coeff*sqrt(1.0_dp - nl)
else
   ns = span_to_nu(short_span)
   d_norm = 1.0_dp/(1.0_dp - nl**2) + 1.0_dp/(1.0_dp - ns**2) - 2.0_dp/(1.0_dp - nl*ns)
   q = d_norm**(-0.5_dp)
   zeta = 0.5_dp*q**2*((1.0_dp - nl)/(1.0_dp + nl) + (1.0_dp - ns)/(1.0_dp + ns) - &
      2.0_dp*(1.0_dp - nl)*(1.0_dp - ns)/(1.0_dp - nl*ns))
   turnover = coeff*sqrt(zeta)
end if
end function expected_turnover

end module tf_expected_return
