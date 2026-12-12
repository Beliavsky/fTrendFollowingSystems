! run_local/backtests_run.py: the joint backtest of the three systems against the benchmarks
! (multi-asset factsheet), a single european backtest plot, and the european span grid and the
! tsmom lookback grid as heatmaps, on the synthetic panel of data/
program backtest_grids
use qis_kinds, only: dp
use qis_timeseries, only: tseries, read_csv, write_csv
use tf_backtests
use tf_european, only: run_european_tf_system
use tf_backtest_utils, only: backtest_outputs_t
implicit none
type(tseries) :: prices, bench, costs, navs
type(grid_result_t) :: g
type(backtest_outputs_t) :: o
integer :: i
prices = read_csv('data/prices.csv')
bench = read_csv('data/benchmarks.csv')
costs = read_csv('data/volume_costs.csv')
navs = joint_backtest(prices, costs%x, bench, factsheet_file='example_joint_backtest.svg')
call write_csv(navs, 'example_joint_navs.csv')
write (*, '(a)') 'wrote example_joint_backtest.svg and example_joint_navs.csv'
o = run_european_tf_system(prices%x, long_span=250.0_dp, short_span=20.0_dp, vol_span=33.0_dp, &
   vol_target=0.05_dp, portfolio_covar_span=250.0_dp, volume_costs=costs%x)
call plot_backtest('example_european', prices%dates, o)
g = backtest_span_grid(prices, costs%x, bench)
call plot_grid_backtest('example_span_grid', g)
write (*, '(/, a)') 'European net Sharpe by long (rows) and short (columns) span'
write (*, '(12x, 8a10)') (trim(g%col_labels(i)), i=1, size(g%col_labels))
do i = 1, size(g%row_labels)
   write (*, '(a12, 8f10.2)') trim(g%row_labels(i)), g%net_sharpes(i, :)
end do
g = backtest_tsmom_grid(prices, costs%x, bench)
call plot_grid_backtest('example_tsmom_grid', g)
write (*, '(/, a)') 'TSMOM net Sharpe by lookback periods (rows) and period length (columns)'
do i = 1, size(g%row_labels)
   write (*, '(a14, 8f8.2)') trim(g%row_labels(i)), g%net_sharpes(i, :)
end do
end program backtest_grids
