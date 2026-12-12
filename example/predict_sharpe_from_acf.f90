! examples/predict_sharpe_from_acf.py: predict the realized Sharpe ratio of the single-filter
! european system from the sample autocorrelations and drift of volatility-normalized returns,
! and compare with the realized gross backtest, per instrument of the synthetic panel
program predict_sharpe_from_acf
use qis_kinds, only: dp, is_nan
use qis_timeseries, only: tseries, read_csv
use qis_ewm, only: compute_ewm
use tf_european, only: run_european_tf_system
use tf_backtest_utils, only: backtest_outputs_t
use tf_sharpe, only: compute_annualised_sharpe, compute_realized_sharpe
implicit none
real(dp), parameter :: af = 260.0_dp, vol_span = 33.0_dp, span = 63.0_dp
integer, parameter :: warmup = 250, n_lags = 780
type(tseries) :: prices
type(backtest_outputs_t) :: o
real(dp), allocatable :: p(:), r(:), vol(:), z(:), rho(:), sr(:), s(:)
real(dp) :: mu_an, predicted, realized
integer :: j, m, n
prices = read_csv('data/prices.csv')
write (*, '(a8, 2a11)') 'ticker', 'predicted', 'realized'
do j = 1, size(prices%names)
   p = pack(prices%x(:, j), .not. is_nan(prices%x(:, j)))
   n = size(p)
   allocate (r(n))
   r(2:) = p(2:)/p(:n - 1) - 1.0_dp
   r(1) = r(2)                          ! pct_change leaves the first row missing
   vol = sqrt(compute_ewm(r**2, span=vol_span))
   z = r(warmup + 2:)/vol(warmup + 1:n - 1)
   allocate (rho(0:n_lags - 1))
   rho(0) = 1.0_dp
   do m = 1, n_lags - 1
      rho(m) = corr(z(m + 1:), z(:size(z) - m))
   end do
   mu_an = sqrt(af)*(sum(z)/size(z))/sqrt(sum((z - sum(z)/size(z))**2)/(size(z) - 1))
   predicted = compute_annualised_sharpe(rho, span, sr_underlying=mu_an, af=af)
   o = run_european_tf_system(reshape(p, [n, 1]), long_span=span, vol_span=vol_span, &
      volume_cost=0.0_dp, warmup_period=warmup)
   sr = o%portfolio_pnl(2:)/o%portfolio_pnl(:n - 1) - 1.0_dp
   s = pack(sr, sr /= 0.0_dp)           ! drop the flat warmup segment
   realized = compute_realized_sharpe(s, af=af, ddof=1)
   write (*, '(a8, 2f11.3)') trim(prices%names(j)), predicted, realized
   deallocate (rho, r)
end do
contains
real(dp) function corr(a, b)
! Series.autocorr: Pearson correlation of the overlapping values
real(dp), intent(in) :: a(:), b(:)
real(dp) :: ma, mb
ma = sum(a)/size(a)
mb = sum(b)/size(b)
corr = sum((a - ma)*(b - mb))/sqrt(sum((a - ma)**2)*sum((b - mb)**2))
end function corr
end program predict_sharpe_from_acf
