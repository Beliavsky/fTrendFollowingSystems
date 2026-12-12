! the process exhibits: pacf of simulated ar(1) and arfima paths (path_engine_run.py) and the
! arfima(1,d,0) estimates of the volatility-normalized returns of each instrument
! (estimate_arfima.py, whose R fit is replaced by the exact MLE of tf_arfima_fit)
program pacf_arfima
use qis_kinds, only: dp, is_nan
use qis_timeseries, only: tseries, read_csv
use tf_path_engine, only: set_seed, simulate_ar_p_paths, simulate_arfima_paths
use tf_pacf, only: pacf, pacf_confint, estimate_pacf_from_paths
use tf_arfima_fit, only: arfima_fit_t, fit_arfima
use tf_utils, only: to_returns_np
use tf_backtest_utils, only: compute_vol_norm_returns
implicit none
real(dp), allocatable :: paths(:, :), pacfs(:, :), mp(:), sp(:), p(:), ci(:, :), r(:, :), z(:, :), &
   zj(:)
type(tseries) :: prices
type(arfima_fit_t) :: f, fw
integer :: k, j
call set_seed(1)
paths = simulate_ar_p_paths([0.3_dp], n_path=200, m_times=1000)
call estimate_pacf_from_paths(paths, pacfs, mp, sp, nlags=5)
write (*, '(a)') 'pacf of 200 AR(1) paths, phi = 0.3, 1000 steps: mean and std across paths'
write (*, '(i4, 2f9.4)') (k, mp(k), sp(k), k=0, 5)
paths = simulate_arfima_paths([0.0_dp], d=0.2_dp, n_path=1, m_times=5000)
p = pacf(paths(:, 1), 10, 'burg')
ci = pacf_confint(p, size(paths, 1), 0.05_dp)
write (*, '(/, a)') 'Burg pacf of one ARFIMA(0,0.2,0) path (5000 steps) with the 95% band'
write (*, '(i4, 3f9.4)') (k - 1, p(k), ci(k, 1), ci(k, 2), k=1, size(p))
prices = read_csv('data/prices.csv')
r = to_returns_np(prices%x, is_log_returns=.true.)
z = compute_vol_norm_returns(r, 33.0_dp)
write (*, '(/, a)') 'ARFIMA(1,d,0) fits of the vol-normalized returns (exact MLE; Whittle d to compare)'
write (*, '(a6, 3a10, a12, a10)') 'asset', 'phi', 'd', 'se(d)', 'mean (an.)', 'd whittle'
do j = 1, size(prices%names)
   zj = pack(z(300:, j), .not. is_nan(z(300:, j)))
   f = fit_arfima(zj)
   fw = fit_arfima(zj, method='whittle')
   write (*, '(a6, 3f10.4, f12.4, f10.4)') trim(prices%names(j)), f%table(1, 1), f%table(2, 1), &
      f%table(2, 2), sqrt(260.0_dp)*f%table(3, 1), fw%table(2, 1)
end do
end program pacf_arfima
