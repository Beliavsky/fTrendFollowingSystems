! Fortran translation of TrendFollowingSystems by Artur Sepp and Vladimir Lucic, MIT License.
! trendfollowing/systems/european.py: the european trend-following system - continuous
! positions from a variance-preserving ewma filter (single or long-short) of
! volatility-normalized returns, volatility-targeted sizing per instrument and optional
! portfolio-level volatility targeting. It is the system behind the paper's closed forms.
! reference: Sepp, A. and Lucic, V., The Science and Practice of Trend-Following Systems,
! https://ssrn.com/abstract=3167787
module tf_european
use qis_kinds, only: dp, nan, is_nan
use qis_ewm, only: compute_ewm_long_short, set_warmup_nans
use tf_utils, only: to_returns_np
use tf_backtest_utils, only: backtest_outputs_t, compute_pnl, compute_vol_norm_returns, &
   compute_vol_target_weight, apply_portfolio_vol_target, resolve_volume_costs, np_clip
implicit none
private
public :: compute_tf_signal, compute_tf_signal_weight, compute_tf_strat_pnl, run_european_tf_system

contains

function compute_tf_signal(returns, long_span, short_span, vol_span, vol_norm_returns) result(signal)
! ewma signal of volatility-normalized returns: the single filter for short_span absent and the
! long-short raw-filter difference otherwise; NaN where the normalized return is NaN
real(dp), intent(in) :: returns(:, :)
real(dp), intent(in), optional :: long_span, short_span, vol_span
real(dp), intent(in), optional :: vol_norm_returns(:, :)
real(dp) :: signal(size(returns, 1), size(returns, 2))
real(dp) :: vnr(size(returns, 1), size(returns, 2)), ls, vs
ls = 33.0_dp; if (present(long_span)) ls = long_span
vs = 33.0_dp; if (present(vol_span)) vs = vol_span
if (present(vol_norm_returns)) then
   vnr = vol_norm_returns
else
   vnr = compute_vol_norm_returns(returns, vs)
end if
if (present(short_span)) then
   signal = compute_ewm_long_short(vnr, [0.0_dp], [ls], [short_span])
else
   signal = compute_ewm_long_short(vnr, [0.0_dp], [ls])
end if
where (is_nan(vnr)) signal = nan()
end function compute_tf_signal

subroutine compute_tf_signal_weight(weights, signal, vols, returns, long_span, short_span, &
   vol_span, vol_target, annualization_factor, signal_cap)
! signal and per-instrument weights of the european system: weight_t = (vol_target/vol_t) *
! signal_t, with an optional cap on the signal (absent = None)
real(dp), allocatable, intent(out) :: weights(:, :), signal(:, :), vols(:, :)
real(dp), intent(in) :: returns(:, :)
real(dp), intent(in), optional :: long_span, short_span, vol_span, vol_target, &
   annualization_factor, signal_cap
real(dp), allocatable :: vtw(:, :)
real(dp) :: ls, vs, vt, af
ls = 31.0_dp; if (present(long_span)) ls = long_span
vs = 33.0_dp; if (present(vol_span)) vs = vol_span
vt = 0.30_dp; if (present(vol_target)) vt = vol_target
af = 260.0_dp; if (present(annualization_factor)) af = annualization_factor
allocate (signal(size(returns, 1), size(returns, 2)))
signal = compute_tf_signal(returns, ls, short_span, vs)
if (present(signal_cap)) signal = np_clip(signal, -signal_cap, signal_cap)
call compute_vol_target_weight(vtw, vols, returns, vs, vt, af)
weights = vtw*signal
end subroutine compute_tf_signal_weight

subroutine compute_tf_strat_pnl(pnl, weights, vols, returns, long_span, short_span, vol_span, &
   vol_target, annualization_factor)
! pnl of weight = (vol_target / vol_t) * signal_t held over the next period (NaN first row)
real(dp), allocatable, intent(out) :: pnl(:, :), weights(:, :), vols(:, :)
real(dp), intent(in) :: returns(:, :)
real(dp), intent(in), optional :: long_span, short_span, vol_span, vol_target, annualization_factor
real(dp), allocatable :: signals(:, :)
real(dp) :: vt
integer :: nt
vt = 0.15_dp; if (present(vol_target)) vt = vol_target
call compute_tf_signal_weight(weights, signals, vols, returns, long_span, short_span, vol_span, &
   vt, annualization_factor)
nt = size(returns, 1)
allocate (pnl(nt, size(returns, 2)))
pnl(1, :) = nan()
pnl(2:, :) = weights(:nt - 1, :)*returns(2:, :)
end subroutine compute_tf_strat_pnl

function run_european_tf_system(prices, long_span, short_span, vol_span, vol_target, &
   portfolio_covar_span, portfolio_target_vol, annualization_factor, volume_cost, volume_costs, &
   warmup_period, signal_cap, weight_cap, no_signal_cap, no_weight_cap, no_warmup) result(out)
! backtest of the european system on a price panel (dates x instruments): log returns, signal
! and volatility-target weights, optional weight cap, optional portfolio-level volatility
! targeting (portfolio_covar_span present), the warmup mask, and gross / net pnl with turnover
! and costs. Python defaults: long 31, short None, vol span 33, vol target 0.3, portfolio target
! vol 0.15, af 260, flat cost 0.0020, warmup 250, signal cap 3, weight cap 5; the no_* flags
! stand for passing None to the corresponding argument
real(dp), intent(in) :: prices(:, :)
real(dp), intent(in), optional :: long_span, short_span, vol_span, vol_target, &
   portfolio_covar_span, portfolio_target_vol, annualization_factor, volume_cost, &
   volume_costs(:, :), signal_cap, weight_cap
integer, intent(in), optional :: warmup_period
logical, intent(in), optional :: no_signal_cap, no_weight_cap, no_warmup
type(backtest_outputs_t) :: out
real(dp), allocatable :: returns(:, :), weights(:, :), signals(:, :), vols(:, :)
real(dp) :: ls, vs, vt, ptv, af, sc, wc
integer :: wp
logical :: use_sc, use_wc, use_wp
ls = 31.0_dp; if (present(long_span)) ls = long_span
vs = 33.0_dp; if (present(vol_span)) vs = vol_span
vt = 0.3_dp; if (present(vol_target)) vt = vol_target
ptv = 0.15_dp; if (present(portfolio_target_vol)) ptv = portfolio_target_vol
af = 260.0_dp; if (present(annualization_factor)) af = annualization_factor
sc = 3.0_dp; if (present(signal_cap)) sc = signal_cap
wc = 5.0_dp; if (present(weight_cap)) wc = weight_cap
wp = 250; if (present(warmup_period)) wp = warmup_period
use_sc = .true.; if (present(no_signal_cap)) use_sc = .not. no_signal_cap
use_wc = .true.; if (present(no_weight_cap)) use_wc = .not. no_weight_cap
use_wp = .true.; if (present(no_warmup)) use_wp = .not. no_warmup
returns = to_returns_np(prices, is_log_returns=.true., is_first_zero=.false.)
! the signal weights use their own annualization default (260), as in the Python call
if (use_sc) then
   call compute_tf_signal_weight(weights, signals, vols, returns, ls, short_span, vs, vt, &
      signal_cap=sc)
else
   call compute_tf_signal_weight(weights, signals, vols, returns, ls, short_span, vs, vt)
end if
if (use_wc) weights = np_clip(weights, -wc, wc)
if (present(portfolio_covar_span)) &
   call apply_portfolio_vol_target(weights, returns, portfolio_covar_span, ptv, af)
if (use_wp) weights = set_warmup_nans(weights, wp)
out = compute_pnl(weights, returns, &
   resolve_volume_costs(size(prices, 1), size(prices, 2), volume_cost, volume_costs), vols, &
   name='European')
out%signals = signals
end function run_european_tf_system

end module tf_european
