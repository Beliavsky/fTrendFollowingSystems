! Fortran translation of TrendFollowingSystems by Artur Sepp and Vladimir Lucic, MIT License.
! trendfollowing/analytics/filters.py: ewma filter parameters, the span-to-nu mapping and the
! variance-preserving long-short loadings.
! reference: Sepp, A. and Lucic, V., The Science and Practice of Trend-Following Systems,
! https://ssrn.com/abstract=3167787
module tf_filters
use qis_kinds, only: dp, qis_error
implicit none
private
public :: span_to_nu, compute_ewm_long_short_weights

contains

real(dp) function span_to_nu(span) result(nu)
! ewma smoothing parameter from span: nu = 1 - 2/(span+1)
real(dp), intent(in) :: span
if (span <= 0.0_dp) call qis_error('span_to_nu: span must be positive')
nu = 1.0_dp - 2.0_dp/(span + 1.0_dp)
end function span_to_nu

subroutine compute_ewm_long_short_weights(weight_long, weight_short, long_span, short_span)
! variance-preserving loadings of the (long-short) ewma filter
! single filter (short_span absent): w_l = sqrt((1+nu)/(1-nu)), w_s = 0; long-short: the
! raw-filter difference is normalised by q = D^{-1/2} with D = 1/(1-nu_l^2) + 1/(1-nu_s^2)
! - 2/(1-nu_l*nu_s), then each leg carries its unit-variance loading
real(dp), intent(out) :: weight_long, weight_short
real(dp), intent(in), optional :: long_span, short_span
real(dp) :: ll, sl, ll2, sl2, covar, ls
ls = 63.0_dp
if (present(long_span)) ls = long_span
ll = span_to_nu(ls)
if (present(short_span)) then
   sl = span_to_nu(short_span)
   sl2 = sl*sl
   ll2 = ll*ll
   covar = sqrt(1.0_dp/(1.0_dp - ll2) + 1.0_dp/(1.0_dp - sl2) - 2.0_dp/(1.0_dp - ll*sl))
   weight_long = 1.0_dp/(sqrt(1.0_dp - ll2)*covar)*sqrt((1.0_dp + ll)/(1.0_dp - ll))
   weight_short = 1.0_dp/(sqrt(1.0_dp - sl2)*covar)*sqrt((1.0_dp + sl)/(1.0_dp - sl))
else
   weight_long = sqrt((1.0_dp + ll)/(1.0_dp - ll))
   weight_short = 0.0_dp
end if
end subroutine compute_ewm_long_short_weights

end module tf_filters
