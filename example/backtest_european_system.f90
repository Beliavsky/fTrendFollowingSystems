! examples/backtest_european_system.py: the european LS(250,20) system with portfolio-level
! volatility targeting on the synthetic panel of data/ (the Python uses its own four synthetic
! contracts), net of the volume costs; prints the performance summary and writes the nav plot
program backtest_european_system
use qis_kinds, only: dp
use qis_timeseries, only: tseries, read_csv
use qis_plots, only: plot_prices
use tf_european, only: run_european_tf_system
use tf_backtest_utils, only: backtest_outputs_t
use tf_sharpe, only: compute_realized_sharpe
implicit none
real(dp), parameter :: af = 260.0_dp
type(tseries) :: prices, costs
type(backtest_outputs_t) :: o
real(dp), allocatable :: nav(:), r(:), peak(:)
integer :: i0, i, n
prices = read_csv('data/prices.csv')
costs = read_csv('data/volume_costs.csv')
o = run_european_tf_system(prices%x, long_span=250.0_dp, short_span=20.0_dp, vol_span=33.0_dp, &
   portfolio_covar_span=63.0_dp, portfolio_target_vol=0.15_dp, volume_costs=costs%x, &
   warmup_period=250)
! start at the first active day after the warmup
i0 = 1
do while (i0 < size(o%portfolio_pnl_net))
   if (o%portfolio_pnl_net(i0) /= o%portfolio_pnl_net(1)) exit
   i0 = i0 + 1
end do
nav = o%portfolio_pnl_net(i0:)
n = size(nav)
r = nav(2:)/nav(:n - 1) - 1.0_dp
allocate (peak(n))
peak(1) = nav(1)
do i = 2, n
   peak(i) = max(peak(i - 1), nav(i))
end do
write (*, '(a)') 'Synthetic European LS(250,20), net of costs'
write (*, '(a12, f8.3)') 'sharpe', compute_realized_sharpe(r, af=af, ddof=1)
write (*, '(a12, f8.3)') 'an_vol', sqrt(af)*sqrt(sum((r - sum(r)/size(r))**2)/(size(r) - 1))
write (*, '(a12, f8.3)') 'an_return', af*sum(r)/size(r)
write (*, '(a12, f8.3)') 'max_dd', minval(nav/peak - 1.0_dp)
call plot_prices('example_european_backtest.svg', prices%dates(i0:), reshape(nav, [n, 1]), &
   ['European LS(250,20) net'], title='Synthetic European LS(250,20), net of costs', af=af)
write (*, '(a)') 'wrote example_european_backtest.svg'
end program backtest_european_system
