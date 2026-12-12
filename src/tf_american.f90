! Fortran translation of TrendFollowingSystems by Artur Sepp and Vladimir Lucic, MIT License.
! trendfollowing/systems/american.py: the american trend-following system - binary positions
! from the crossover of two price ewma filters with an atr entry buffer and atr trailing
! stop-losses, in the tradition of the turtle systems, with position size fixed at inception.
! reference: Sepp, A. and Lucic, V., The Science and Practice of Trend-Following Systems,
! https://ssrn.com/abstract=3167787
module tf_american
use qis_kinds, only: dp, is_finite, qis_error
use qis_ewm, only: ewm_recursion
use tf_utils, only: to_returns_np, rolling_mean_abs_diff, first_finite_values
use tf_backtest_utils, only: backtest_outputs_t, compute_pnl, compute_vol, &
   apply_portfolio_vol_target, resolve_volume_costs, np_maximum, np_minimum
implicit none
private
public :: run_american_on_instrument, run_american_system

contains

subroutine run_american_on_instrument(weights, stop_losses, price, long_ewma, short_ewma, &
   true_range, risk_multiplier, stop_loss_atr_multiplier, signal_atr_multiplier, &
   weight_abs_limit, warmup_period)
! state machine of one instrument. After warmup_period finite prices, with atr = true_range of
! the previous row and size = min(risk_multiplier * price / atr, weight_abs_limit):
! flat -> long when short_ewma > long_ewma + q*atr (stop at price - p*atr), short when
! short_ewma < long_ewma - q*atr; a long closes when price < stop and the fast filter is not
! above the band, otherwise the stop trails up (shorts symmetric). Weights are zero before
! warmup and on rows with a missing price
real(dp), intent(out) :: weights(:), stop_losses(:)
real(dp), intent(in) :: price(:), long_ewma(:), short_ewma(:), true_range(:)
real(dp), intent(in), optional :: risk_multiplier, stop_loss_atr_multiplier, &
   signal_atr_multiplier, weight_abs_limit
integer, intent(in), optional :: warmup_period
real(dp) :: rm, slm, sgm, wal, current_weight, stop_loss, tr1, relative_size
integer :: wp, t, t_after_nonan
logical :: above, below
rm = 0.01_dp; if (present(risk_multiplier)) rm = risk_multiplier
slm = 10.0_dp; if (present(stop_loss_atr_multiplier)) slm = stop_loss_atr_multiplier
sgm = 5.0_dp; if (present(signal_atr_multiplier)) sgm = signal_atr_multiplier
wal = 5.0_dp; if (present(weight_abs_limit)) wal = weight_abs_limit
wp = 250; if (present(warmup_period)) wp = warmup_period
if (wp <= 1) call qis_error('run_american_on_instrument: warmup_period must be > 1')
current_weight = 0.0_dp
weights = 0.0_dp
stop_losses = 0.0_dp
stop_loss = 0.0_dp
t_after_nonan = 0
do t = 1, size(price)
   if (.not. is_finite(price(t))) cycle
   t_after_nonan = t_after_nonan + 1
   if (t_after_nonan <= wp) cycle
   tr1 = true_range(t - 1)
   if (tr1 > 0.0_dp) then
      relative_size = rm*price(t)/tr1
   else
      relative_size = 0.0_dp
   end if
   above = short_ewma(t) > long_ewma(t) + sgm*tr1
   below = short_ewma(t) < long_ewma(t) - sgm*tr1
   if (current_weight == 0.0_dp) then
      if (above) then                                   ! open long
         current_weight = np_minimum(relative_size, wal)
         stop_loss = price(t) - slm*tr1
      else if (below) then                              ! open short
         current_weight = -np_minimum(relative_size, wal)
         stop_loss = price(t) + slm*tr1
      end if
   else if (current_weight > 0.0_dp) then
      if (price(t) < stop_loss .and. .not. above) then  ! close long
         current_weight = 0.0_dp
         stop_loss = 0.0_dp
      else                                              ! trail the stop up
         stop_loss = np_maximum(price(t) - slm*tr1, stop_loss)
      end if
   else if (current_weight < 0.0_dp) then
      if (price(t) > stop_loss .and. .not. below) then  ! close short
         current_weight = 0.0_dp
         stop_loss = 0.0_dp
      else                                              ! trail the stop down
         stop_loss = np_minimum(price(t) + slm*tr1, stop_loss)
      end if
   end if
   weights(t) = current_weight
   stop_losses(t) = stop_loss
end do
end subroutine run_american_on_instrument

function run_american_system(prices, long_span, short_span, vol_span, risk_multiplier, &
   weight_abs_limit, stop_loss_atr_multiplier, signal_atr_multiplier, annualization_factor, &
   portfolio_covar_span, portfolio_target_vol, warmup_period, volume_cost, volume_costs) result(out)
! backtest of the american system on a price panel: simple returns, annualised ewma vols, the
! atr proxy (rolling mean of |price change| over vol_span rows with vol_span/2 required), price
! ewmas seeded with the first price, the per-instrument state machine, optional portfolio-level
! volatility targeting and gross / net pnl with turnover and costs. Python defaults: long 250,
! short 20, vol span 33, risk multiplier 0.01, weight limit 10, stop / signal atr multipliers 5,
! af 260, portfolio target vol 0.15, warmup 250, flat cost 0.0020
real(dp), intent(in) :: prices(:, :)
real(dp), intent(in), optional :: long_span, short_span, vol_span, risk_multiplier, &
   weight_abs_limit, stop_loss_atr_multiplier, signal_atr_multiplier, annualization_factor, &
   portfolio_covar_span, portfolio_target_vol, volume_cost, volume_costs(:, :)
integer, intent(in), optional :: warmup_period
type(backtest_outputs_t) :: out
real(dp), allocatable :: returns(:, :), vols(:, :), true_range(:, :), long_ewma(:, :), &
   short_ewma(:, :), weights(:, :), stop_loss(:)
real(dp) :: ls, ss, vs, rm, wal, slm, sgm, af, ptv
integer :: wp, j, nt
ls = 250.0_dp; if (present(long_span)) ls = long_span
ss = 20.0_dp; if (present(short_span)) ss = short_span
vs = 33.0_dp; if (present(vol_span)) vs = vol_span
rm = 0.01_dp; if (present(risk_multiplier)) rm = risk_multiplier
wal = 10.0_dp; if (present(weight_abs_limit)) wal = weight_abs_limit
slm = 5.0_dp; if (present(stop_loss_atr_multiplier)) slm = stop_loss_atr_multiplier
sgm = 5.0_dp; if (present(signal_atr_multiplier)) sgm = signal_atr_multiplier
af = 260.0_dp; if (present(annualization_factor)) af = annualization_factor
ptv = 0.15_dp; if (present(portfolio_target_vol)) ptv = portfolio_target_vol
wp = 250; if (present(warmup_period)) wp = warmup_period
nt = size(prices, 1)
returns = to_returns_np(prices)
vols = sqrt(af)*compute_vol(returns, vs, is_lag1=.false.)
true_range = rolling_mean_abs_diff(prices, nint(vs), nint(vs)/2)
long_ewma = ewm_recursion(prices, first_finite_values(prices), span=ls)
short_ewma = ewm_recursion(prices, first_finite_values(prices), span=ss)
allocate (weights(nt, size(prices, 2)), stop_loss(nt))
do j = 1, size(prices, 2)
   call run_american_on_instrument(weights(:, j), stop_loss, prices(:, j), long_ewma(:, j), &
      short_ewma(:, j), true_range(:, j), rm, slm, sgm, wal, wp)
end do
if (present(portfolio_covar_span)) &
   call apply_portfolio_vol_target(weights, returns, portfolio_covar_span, ptv, af)
out = compute_pnl(weights, returns, &
   resolve_volume_costs(nt, size(prices, 2), volume_cost, volume_costs), vols, name='American')
end function run_american_system

end module tf_american
