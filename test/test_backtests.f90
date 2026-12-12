! portfolio backtest grids and the covariance-span cross-section against trendfollowing.backtests
! (regime Sharpe tables of fqis against those of qis)
program test_backtests
use qis_kinds, only: dp
use qis_timeseries, only: tseries
use tf_testing
use tf_backtests
implicit none
type(tseries) :: prices, bench, costs, c
type(grid_result_t) :: g
real(dp), parameter :: tol = 1.0e-8_dp

prices = load_prices()
bench = load_benchmarks()
costs = load_costs()
g = backtest_span_grid(prices, costs%x, bench, long_spans=[50.0_dp, 100.0_dp, 250.0_dp], &
   short_spans=[10.0_dp, 20.0_dp, 75.0_dp])
call compare('grid_eu', g)
g = backtest_span_grid(prices, costs%x, bench, tf_strategy=TF_AMERICAN, &
   long_spans=[100.0_dp, 250.0_dp], short_spans=[20.0_dp, 50.0_dp])
call compare('grid_am', g)
g = backtest_american_atr_multiplies_grid(prices, costs%x, bench, &
   stop_loss_atr_multipliers=[2.0_dp, 5.0_dp], signal_atr_multipliers=[1.0_dp, 3.0_dp, 5.0_dp])
call compare('grid_atr', g)
g = backtest_tsmom_grid(prices, costs%x, bench, num_ra_returnss=[5, 22], num_periodss=[3, 12])
call compare('grid_ts', g)
c = cross_backtest_portfolio_covar_span(prices, portfolio_covar_spans=[0.0_dp, 60.0_dp, 260.0_dp])
call check('cross_eu', c%x, ref('cross_eu'), tol)
c = cross_backtest_portfolio_covar_span(prices, portfolio_covar_spans=[0.0_dp, 90.0_dp], &
   tf_strategy=TF_TSMOM)
call check('cross_ts', c%x, ref('cross_ts'), tol)
call report('test_backtests')

contains

subroutine compare(prefix, g)
character(len=*), intent(in) :: prefix
type(grid_result_t), intent(in) :: g
call check(prefix//'_net', g%net_sharpes, ref(prefix//'_net'), tol)
call check(prefix//'_bear', g%bear_sharpes, ref(prefix//'_bear'), tol)
call check(prefix//'_costs', g%costs, ref(prefix//'_costs'), tol)
end subroutine compare

end program test_backtests
