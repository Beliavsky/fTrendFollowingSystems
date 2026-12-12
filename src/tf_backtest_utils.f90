! Fortran translation of TrendFollowingSystems by Artur Sepp and Vladimir Lucic, MIT License.
! trendfollowing/systems/backtest_utils.py: shared utilities of the tf system backtests -
! volatility-normalized returns, volatility-target weights, pnl with volume-based costs, the
! causal portfolio variance, path statistics and the container for backtest outputs.
! Arrays are (dates x instruments); NaN marks a missing value as in numpy.
! reference: Sepp, A. and Lucic, V., The Science and Practice of Trend-Following Systems,
! https://ssrn.com/abstract=3167787
module tf_backtest_utils
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
use qis_ewm, only: ewm_recursion
use qis_ewm_covar_risk, only: compute_portfolio_var_np
use tf_utils, only: nansum_rows
implicit none
private
public :: backtest_outputs_t, compute_pnl, compute_vol, compute_vol_norm_returns, &
   compute_vol_target_weight, compute_causal_portfolio_var, compute_portfolio_var_zero_seed, &
   compute_path_stats, apply_portfolio_vol_target, resolve_volume_costs, np_clip, np_maximum, &
   np_minimum

type :: backtest_outputs_t
   ! BacktestOutputs: portfolio navs (cumprod of 1 + summed instrument pnl), turnover and costs,
   ! instrument pnl, and the weights and signals behind them (rows are the dates)
   character(len=:), allocatable :: name
   real(dp), allocatable :: portfolio_pnl(:), portfolio_pnl_net(:), portfolio_turnover(:), &
      portfolio_vol_turnover(:), portfolio_cost(:)
   real(dp), allocatable :: instrument_pnl(:, :), instrument_pnl_net(:, :), weights(:, :), &
      signals(:, :)
end type backtest_outputs_t

contains

elemental real(dp) function np_clip(x, lo, hi) result(y)
! np.clip(x, lo, hi): NaN stays NaN
real(dp), intent(in) :: x, lo, hi
if (is_nan(x)) then
   y = x
else
   y = min(max(x, lo), hi)
end if
end function np_clip

elemental real(dp) function np_maximum(a, b) result(y)
! np.maximum: NaN if either argument is NaN
real(dp), intent(in) :: a, b
if (is_nan(a) .or. is_nan(b)) then
   y = nan()
else
   y = max(a, b)
end if
end function np_maximum

elemental real(dp) function np_minimum(a, b) result(y)
! np.minimum: NaN if either argument is NaN
real(dp), intent(in) :: a, b
if (is_nan(a) .or. is_nan(b)) then
   y = nan()
else
   y = min(a, b)
end if
end function np_minimum

function compute_pnl(weights, returns, volume_costs, vols, name) result(out)
! p&l of weights held from the close of t-1 to t: instrument_pnl_t = w_{t-1} r_t (NaN first
! row), turnover |w_t - w_{t-1}|, vol turnover = turnover * vol_t, costs = turnover * cost_t;
! portfolio series are NaN-skipping row sums and the navs compound arithmetically
real(dp), intent(in) :: weights(:, :), returns(:, :), volume_costs(:, :), vols(:, :)
character(len=*), intent(in), optional :: name
type(backtest_outputs_t) :: out
real(dp), allocatable :: awc(:, :), vawc(:, :), costs(:, :)
integer :: nt, n, t
nt = size(weights, 1)
n = size(weights, 2)
if (any(shape(returns) /= [nt, n]) .or. any(shape(volume_costs) /= [nt, n]) .or. &
   any(shape(vols) /= [nt, n])) call qis_error('compute_pnl: arrays must have the same shape')
allocate (out%instrument_pnl(nt, n), awc(nt, n))
out%instrument_pnl(1, :) = nan()
awc(1, :) = nan()
out%instrument_pnl(2:, :) = weights(:nt - 1, :)*returns(2:, :)
awc(2:, :) = abs(weights(2:, :) - weights(:nt - 1, :))
vawc = awc*vols
costs = awc*volume_costs
out%instrument_pnl_net = out%instrument_pnl - costs
out%portfolio_pnl = nansum_rows(out%instrument_pnl)
out%portfolio_pnl_net = nansum_rows(out%instrument_pnl_net)
out%portfolio_turnover = nansum_rows(awc)
out%portfolio_vol_turnover = nansum_rows(vawc)
out%portfolio_cost = nansum_rows(costs)
do t = 1, nt
   if (t == 1) then
      out%portfolio_pnl(t) = 1.0_dp + out%portfolio_pnl(t)
      out%portfolio_pnl_net(t) = 1.0_dp + out%portfolio_pnl_net(t)
   else
      out%portfolio_pnl(t) = out%portfolio_pnl(t - 1)*(1.0_dp + out%portfolio_pnl(t))
      out%portfolio_pnl_net(t) = out%portfolio_pnl_net(t - 1)*(1.0_dp + out%portfolio_pnl_net(t))
   end if
end do
out%weights = weights
if (present(name)) then
   out%name = name
else
   out%name = 'European'
end if
end function compute_pnl

function compute_vol(returns, vol_span, is_lag1) result(vols)
! daily EWMA volatility seeded with the first finite squared return of each column (zero if
! none); missing observations follow the qis forward-fill rule; is_lag1 (default) shifts the
! estimate down one row, repeating the first estimate at row one
real(dp), intent(in) :: returns(:, :)
real(dp), intent(in), optional :: vol_span
logical, intent(in), optional :: is_lag1
real(dp) :: vols(size(returns, 1), size(returns, 2))
real(dp) :: sq(size(returns, 1), size(returns, 2)), init(size(returns, 2)), vs, lam
integer :: i, j, nt
logical :: lag1
vs = 31.0_dp; if (present(vol_span)) vs = vol_span
lag1 = .true.; if (present(is_lag1)) lag1 = is_lag1
lam = 1.0_dp - 2.0_dp/(vs + 1.0_dp)
nt = size(returns, 1)
sq = returns**2
init = 0.0_dp
do j = 1, size(returns, 2)
   do i = 1, nt
      if (is_finite(sq(i, j))) then
         init(j) = sq(i, j)
         exit
      end if
   end do
end do
vols = ewm_recursion(sq, init, ewm_lambda=lam)
if (lag1 .and. nt > 1) then
   vols(2:, :) = vols(:nt - 1, :)
end if
vols = sqrt(vols)
end function compute_vol

function compute_vol_norm_returns(returns, vol_span) result(vnr)
! return_t / ewma_vol_{t-1}
real(dp), intent(in) :: returns(:, :)
real(dp), intent(in), optional :: vol_span
real(dp) :: vnr(size(returns, 1), size(returns, 2))
vnr = returns/compute_vol(returns, vol_span, is_lag1=.true.)
end function compute_vol_norm_returns

subroutine compute_vol_target_weight(weights, vols, returns, vol_span, vol_target, &
   annualization_factor)
! weights = vol_target / vol_t with the annualised (unlagged) ewma vol_t
real(dp), allocatable, intent(out) :: weights(:, :), vols(:, :)
real(dp), intent(in) :: returns(:, :)
real(dp), intent(in), optional :: vol_span, vol_target, annualization_factor
real(dp) :: vs, vt, af
vs = 33.0_dp; if (present(vol_span)) vs = vol_span
vt = 0.15_dp; if (present(vol_target)) vt = vol_target
af = 260.0_dp; if (present(annualization_factor)) af = annualization_factor
vols = sqrt(af)*compute_vol(returns, vs, is_lag1=.false.)
weights = vt/vols
end subroutine compute_vol_target_weight

function compute_portfolio_var_zero_seed(returns, weights, span) result(pv)
! the compatibility kernel for qis versions without covar0: zero-seeded ewm covariance with a
! non-finite entry deflated, w_t' S_t w_t with non-finite weights set to zero
real(dp), intent(in) :: returns(:, :), weights(:, :), span
real(dp) :: pv(size(returns, 1))
real(dp) :: last(size(returns, 2), size(returns, 2)), c(size(returns, 2), size(returns, 2)), &
   w(size(returns, 2)), lam
integer :: i, j
lam = 1.0_dp - 2.0_dp/(span + 1.0_dp)
last = 0.0_dp
do i = 1, size(returns, 1)
   do j = 1, size(returns, 2)
      c(:, j) = (1.0_dp - lam)*returns(i, :)*returns(i, j) + lam*last(:, j)
   end do
   where (.not. is_finite(c)) c = lam*last
   last = c
   w = merge(weights(i, :), 0.0_dp, is_finite(weights(i, :)))
   pv(i) = dot_product(w, matmul(c, w))
end do
end function compute_portfolio_var_zero_seed

function compute_causal_portfolio_var(returns, weights, span) result(pv)
! current-weight portfolio variance, explicitly zero-seeded (qis compute_portfolio_var_np with
! covar0 = 0), keeping the same-row covariance/weight pairing and missing-data decay
real(dp), intent(in) :: returns(:, :), weights(:, :), span
real(dp) :: pv(size(returns, 1))
real(dp) :: covar0(size(returns, 2), size(returns, 2))
covar0 = 0.0_dp
pv = compute_portfolio_var_np(returns, weights, span=span, covar0=covar0)
end function compute_causal_portfolio_var

subroutine apply_portfolio_vol_target(weights, returns, portfolio_covar_span, &
   portfolio_target_vol, annualization_factor)
! portfolio-level volatility targeting shared by the three systems: leverage_t =
! target_vol * sqrt(1/(af * var_t)) where var_t > 0 and zero otherwise, applied to every column
real(dp), intent(inout) :: weights(:, :)
real(dp), intent(in) :: returns(:, :), portfolio_covar_span, portfolio_target_vol, &
   annualization_factor
real(dp) :: pv(size(returns, 1)), recip(size(returns, 1)), leverage(size(returns, 1))
integer :: j
pv = compute_causal_portfolio_var(returns, weights, portfolio_covar_span)
recip = 0.0_dp
where (pv > 0.0_dp) recip = 1.0_dp/(annualization_factor*pv)
leverage = portfolio_target_vol*sqrt(recip)
do j = 1, size(weights, 2)
   weights(:, j) = weights(:, j)*leverage
end do
end subroutine apply_portfolio_vol_target

function resolve_volume_costs(nt, n, volume_cost, volume_costs) result(costs)
! volume costs as a (dates x instruments) array: a flat cost (default 0.0020) or a panel
real(dp), intent(in), optional :: volume_cost, volume_costs(:, :)
integer, intent(in) :: nt, n
real(dp) :: costs(nt, n)
if (present(volume_costs)) then
   if (any(shape(volume_costs) /= [nt, n])) &
      call qis_error('volume_costs must have the shape of the prices')
   costs = volume_costs
else if (present(volume_cost)) then
   costs = volume_cost
else
   costs = 0.0020_dp
end if
end function resolve_volume_costs

subroutine compute_path_stats(pnl_paths, total_pnl, pnl_an, vol_an, sharpe, annualization_factor)
! cumulative pnl of each path (NaN as zero), annualised pnl per non-NaN year, annualised vol of
! the paths with NaN skipped (qis np_nanstd, ddof 1) and their ratio
real(dp), intent(in) :: pnl_paths(:, :)
real(dp), allocatable, intent(out) :: total_pnl(:), pnl_an(:), vol_an(:), sharpe(:)
real(dp), intent(in), optional :: annualization_factor
real(dp) :: af, m
integer :: j, n
af = 260.0_dp; if (present(annualization_factor)) af = annualization_factor
n = size(pnl_paths, 2)
allocate (total_pnl(n), pnl_an(n), vol_an(n), sharpe(n))
do j = 1, n
   total_pnl(j) = sum(pnl_paths(:, j), mask=.not. is_nan(pnl_paths(:, j)))
   pnl_an(j) = total_pnl(j)/(count(.not. is_nan(pnl_paths(:, j)))/af)
   if (count(.not. is_nan(pnl_paths(:, j))) > 1) then
      m = sum(pnl_paths(:, j), mask=.not. is_nan(pnl_paths(:, j)))/count(.not. is_nan(pnl_paths(:, j)))
      vol_an(j) = sqrt(af)*sqrt(sum((pnl_paths(:, j) - m)**2, mask=.not. is_nan(pnl_paths(:, j)))/ &
         (count(.not. is_nan(pnl_paths(:, j))) - 1))
   else
      vol_an(j) = nan()
   end if
end do
sharpe = pnl_an/vol_an
end subroutine compute_path_stats

end module tf_backtest_utils
