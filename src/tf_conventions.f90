! Fortran translation of TrendFollowingSystems by Artur Sepp and Vladimir Lucic, MIT License.
! trendfollowing/conventions.py: shared return conventions of the trend-following papers.
! Daily statistics annualise with AF_DAILY = 260 trading days (not the 252 qis infers from the
! calendar), quarterly and monthly statistics with 4 and 12; Sharpe ratios are arithmetic.
module tf_conventions
use qis_kinds, only: dp
use tf_utils, only: to_returns_np, nanstd_col
implicit none
private
public :: AF_DAILY, PPY_QUARTERLY, PPY_MONTHLY, compute_daily_annualised_vol

real(dp), parameter :: AF_DAILY = 260.0_dp      ! trading days per year, the paper convention
real(dp), parameter :: PPY_QUARTERLY = 4.0_dp
real(dp), parameter :: PPY_MONTHLY = 12.0_dp

contains

function compute_daily_annualised_vol(navs) result(vol)
! annualised volatility of daily arithmetic returns under the paper convention (one value per
! column of navs): std(ddof=1) of the simple returns times sqrt(AF_DAILY)
real(dp), intent(in) :: navs(:, :)
real(dp) :: vol(size(navs, 2))
vol = nanstd_col(to_returns_np(navs, is_log_returns=.false.))*sqrt(AF_DAILY)
end function compute_daily_annualised_vol

end module tf_conventions
