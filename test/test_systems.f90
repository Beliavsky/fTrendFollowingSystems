! backtest utilities and the european, american and tsmom systems against trendfollowing.systems
program test_systems
use qis_kinds, only: dp, nan, is_nan
use qis_timeseries, only: tseries
use tf_testing
use tf_utils, only: to_returns_np
use tf_backtest_utils
use tf_european
use tf_american, only: run_american_system
use tf_tsmom, only: run_tsmom_system
implicit none
type(tseries) :: prices, costs
real(dp), allocatable :: r(:, :), vtw(:, :), vv(:, :), sig(:, :), w0(:, :), tp(:), pa(:), va(:), &
   sa(:), pnl(:, :), wgt(:, :), vls(:, :)

prices = load_prices()
costs = load_costs()
r = to_returns_np(prices%x, is_log_returns=.true., is_first_zero=.false.)
call check('returns_log', r, ref('returns_log'), 1.0e-14_dp)
call check('vol_lag', compute_vol(r, 33.0_dp, is_lag1=.true.), ref('vol_lag'))
call check('vol_nolag', compute_vol(r, 20.0_dp, is_lag1=.false.), ref('vol_nolag'))
call check('vol_norm_returns', compute_vol_norm_returns(r, 33.0_dp), ref('vol_norm_returns'))
call compute_vol_target_weight(vtw, vv, r, 33.0_dp, 0.1_dp)
call check('vol_target_weight', vtw, ref('vol_target_weight'))
sig = compute_tf_signal(r, long_span=63.0_dp, vol_span=33.0_dp)
call check('tf_signal_single', sig, ref('tf_signal_single'))
call check('tf_signal_ls', compute_tf_signal(r, long_span=250.0_dp, short_span=20.0_dp, &
   vol_span=33.0_dp), ref('tf_signal_ls'))
w0 = merge(sig, 0.0_dp, .not. is_nan(sig))*0.1_dp
call check('pvar', compute_causal_portfolio_var(r, w0, 60.0_dp), reshape(ref('pvar'), [size(r, 1)]))
call check('pvar_zero_seed', compute_portfolio_var_zero_seed(r, sig*0.1_dp, 60.0_dp), &
   reshape(ref('pvar_zero_seed'), [size(r, 1)]))
call compute_path_stats(r, tp, pa, va, sa)
call check('path_stats', reshape([tp, pa, va, sa], [size(tp), 4]), ref('path_stats'))
call compute_tf_strat_pnl(pnl, wgt, vls, r, long_span=100.0_dp, short_span=20.0_dp, vol_span=33.0_dp)
call check('strat_pnl', pnl, ref('strat_pnl'))

call compare('eu1', run_european_tf_system(prices%x))
call compare('eu2', run_european_tf_system(prices%x, long_span=250.0_dp, short_span=20.0_dp, &
   vol_span=33.0_dp, vol_target=0.05_dp, portfolio_covar_span=100.0_dp, volume_costs=costs%x))
call compare('eu3', run_european_tf_system(prices%x, long_span=63.0_dp, no_signal_cap=.true., &
   no_weight_cap=.true., no_warmup=.true., volume_cost=0.001_dp))
call compare('am1', run_american_system(prices%x), signals=.false.)
call compare('am2', run_american_system(prices%x, long_span=100.0_dp, short_span=10.0_dp, &
   risk_multiplier=0.0004_dp, stop_loss_atr_multiplier=3.0_dp, signal_atr_multiplier=1.0_dp, &
   portfolio_covar_span=60.0_dp, volume_costs=costs%x, warmup_period=100), signals=.false.)
call compare('ts1', run_tsmom_system(prices%x), signals=.false.)
call compare('ts2', run_tsmom_system(prices%x, num_ra_returns=22, num_periods=12, vol_span=31.0_dp, &
   vol_target=0.05_dp, portfolio_covar_span=250.0_dp, volume_costs=costs%x), signals=.false.)
call compare('ts3', run_tsmom_system(prices%x, num_ra_returns=1, num_periods=5, no_warmup=.true.), &
   signals=.false.)
call report('test_systems')

contains

subroutine compare(prefix, o, signals)
character(len=*), intent(in) :: prefix
type(backtest_outputs_t), intent(in) :: o
logical, intent(in), optional :: signals
real(dp), parameter :: tol = 1.0e-9_dp
call check(prefix//'_pnl', o%portfolio_pnl, col(prefix//'_pnl'), tol)
call check(prefix//'_pnl_net', o%portfolio_pnl_net, col(prefix//'_pnl_net'), tol)
call check(prefix//'_turnover', o%portfolio_turnover, col(prefix//'_turnover'), tol)
call check(prefix//'_vol_turnover', o%portfolio_vol_turnover, col(prefix//'_vol_turnover'), tol)
call check(prefix//'_cost', o%portfolio_cost, col(prefix//'_cost'), tol)
call check(prefix//'_inst_pnl_net', o%instrument_pnl_net, ref(prefix//'_inst_pnl_net'), tol)
call check(prefix//'_weights', o%weights, ref(prefix//'_weights'), tol)
if (present(signals)) then
   if (.not. signals) return
end if
call check(prefix//'_signals', o%signals, ref(prefix//'_signals'), tol)
end subroutine compare

function col(name) result(v)
character(len=*), intent(in) :: name
real(dp), allocatable :: v(:)
real(dp), allocatable :: m(:, :)
m = ref(name)
v = m(:, 1)
end function col

end program test_systems
