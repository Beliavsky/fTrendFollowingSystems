! closed-form analytics against trendfollowing.analytics (python/ref_all.py)
program test_analytics
use qis_kinds, only: dp, nan
use qis_timeseries, only: tseries
use tf_testing
use tf_filters, only: span_to_nu, compute_ewm_long_short_weights
use tf_autocorrelation, only: population_acf, compute_psi_nu, power_autocorr, ma_weights
use tf_expected_return
use tf_sharpe
use tf_skewness
use tf_sharpe_test
use tf_conventions, only: compute_daily_annualised_vol
use tf_utils, only: to_returns_np
use tf_special, only: hyp2f1
implicit none
real(dp), allocatable :: e(:, :), a(:, :), rho(:), mw(:), rr(:, :), wh(:), rs(:), x(:, :)
real(dp) :: spans(4) = [5.0_dp, 20.0_dp, 63.0_dp, 250.0_dp], wl, ws
real(dp) :: lss(3) = [250.0_dp, 250.0_dp, 63.0_dp], sss(3) = [0.0_dp, 20.0_dp, 10.0_dp]
type(signal_moments_t) :: sm
type(sharpe_diff_test_result) :: r(4)
type(tseries) :: prices
integer :: i, k

call check('span_to_nu', [(span_to_nu(spans(i)), i=1, 4)], [ref1('span_to_nu')])
allocate (a(5, 2))
call compute_ewm_long_short_weights(a(1, 1), a(1, 2), 63.0_dp)
call compute_ewm_long_short_weights(a(2, 1), a(2, 2), 250.0_dp)
call compute_ewm_long_short_weights(a(3, 1), a(3, 2), 250.0_dp, 20.0_dp)
call compute_ewm_long_short_weights(a(4, 1), a(4, 2), 100.0_dp, 10.0_dp)
call compute_ewm_long_short_weights(a(5, 1), a(5, 2), 500.0_dp, 50.0_dp)
call check('ls_weights', a, ref('ls_weights'))

call check('acf_wn', population_acf(n_lags=10), ref1('acf_wn'))
call check('acf_ar1', population_acf(n_lags=50, phi=0.3_dp), ref1('acf_ar1'))
call check('acf_d', population_acf(n_lags=300, d=0.2_dp), ref1('acf_d'))
call check('acf_dneg', population_acf(n_lags=300, d=-0.15_dp), ref1('acf_dneg'))
call check('acf_ar1d', population_acf(n_lags=400, phi=0.4_dp, d=0.15_dp), ref1('acf_ar1d'), 1.0e-11_dp)
call check('acf_ar1d_neg', population_acf(n_lags=400, phi=-0.3_dp, d=0.1_dp), ref1('acf_ar1d_neg'), 1.0e-11_dp)
call check('acf_ar1d_hi', population_acf(n_lags=200, phi=0.9_dp, d=0.25_dp), ref1('acf_ar1d_hi'), 1.0e-10_dp)
rho = population_acf(n_lags=50, phi=-0.6_dp, d=-0.1_dp)
call check('acf_exact_neg', rho([2, 21, 50, 51]), ref1('acf_exact_neg'), 1.0e-12_dp)
call check_true('acf_scipy_neg_inaccurate', abs(ref1_at('acf_scipy_neg', 3) - rho(50)) > 1.0e-3_dp)
rho = population_acf(n_lags=400, phi=0.4_dp, d=0.15_dp)
call check('psi_nu', [(compute_psi_nu(rho, span_to_nu(spans(i))), i=1, 4)], ref1('psi_nu'), 1.0e-11_dp)
call check('power_ar1', power_autocorr(0.0_dp, phi=0.5_dp, n=20), ref1('power_ar1'))
call check('power_d', power_autocorr(0.2_dp, n=150), ref1('power_d'))
call check('power_ar1d', power_autocorr(0.15_dp, phi=0.3_dp, n=150), ref1('power_ar1d'), 1.0e-11_dp)
call check('power_ar1d_neg', power_autocorr(-0.1_dp, phi=-0.4_dp, n=150), ref1('power_ar1d_neg'), 1.0e-11_dp)
call check('ma_weights', ma_weights(phi=0.3_dp, d=0.1_dp, n_lags=500), ref1('ma_weights'))
call check_scalar('hyp2f1(1,0.5;1.5;0.25)', hyp2f1(1.0_dp, 0.5_dp, 1.5_dp, 0.25_dp), &
   atanh(0.5_dp)/0.5_dp)

! expected pnl and turnover
deallocate (a)
allocate (a(3, 10))
do k = 1, 3
   if (sss(k) > 0.0_dp) then
      a(k, :) = [expected_pnl_white_noise(lss(k), sss(k), mean=0.05_dp), &
         expected_pnl_ar1(0.05_dp, lss(k), sss(k)), expected_pnl_ar1(0.05_dp, lss(k), sss(k), mean=0.02_dp), &
         expected_pnl_ma1(0.1_dp, lss(k), sss(k)), expected_pnl_ma1(-0.1_dp, lss(k), sss(k), mean=0.03_dp), &
         expected_pnl_arfima(0.1_dp, lss(k), sss(k)), expected_pnl_arfima(0.1_dp, lss(k), sss(k), phi=0.2_dp), &
         expected_pnl_arfima(-0.1_dp, lss(k), sss(k), phi=0.1_dp, mean=0.02_dp), &
         expected_turnover(lss(k), sss(k)), expected_turnover(lss(k), sss(k), vol_target=0.1_dp)]
   else
      a(k, :) = [expected_pnl_white_noise(lss(k), mean=0.05_dp), &
         expected_pnl_ar1(0.05_dp, lss(k)), expected_pnl_ar1(0.05_dp, lss(k), mean=0.02_dp), &
         expected_pnl_ma1(0.1_dp, lss(k)), expected_pnl_ma1(-0.1_dp, lss(k), mean=0.03_dp), &
         expected_pnl_arfima(0.1_dp, lss(k)), expected_pnl_arfima(0.1_dp, lss(k), phi=0.2_dp), &
         expected_pnl_arfima(-0.1_dp, lss(k), phi=0.1_dp, mean=0.02_dp), &
         expected_turnover(lss(k)), expected_turnover(lss(k), vol_target=0.1_dp)]
   end if
end do
call check('expected_pnl', a, ref('expected_pnl'), 1.0e-11_dp)

! signal moments and sharpe
rho = population_acf(n_lags=1000, phi=0.1_dp, d=0.1_dp)
deallocate (a)
allocate (a(3, 7))
do k = 1, 3
   if (sss(k) > 0.0_dp) then
      sm = compute_signal_moments(rho, lss(k), sss(k))
      call compute_daily_moments(a(k, 4), a(k, 5), rho, lss(k), sss(k), mean=0.02_dp, variance=1.1_dp)
      a(k, 6) = compute_annualised_sharpe(rho, lss(k), sss(k), sr_underlying=0.4_dp, variance=0.9_dp)
      a(k, 7) = expected_annual_return(rho, lss(k), sss(k), sr_underlying=0.3_dp, vol_target=0.1_dp)
   else
      sm = compute_signal_moments(rho, lss(k))
      call compute_daily_moments(a(k, 4), a(k, 5), rho, lss(k), mean=0.02_dp, variance=1.1_dp)
      a(k, 6) = compute_annualised_sharpe(rho, lss(k), sr_underlying=0.4_dp, variance=0.9_dp)
      a(k, 7) = expected_annual_return(rho, lss(k), sr_underlying=0.3_dp, vol_target=0.1_dp)
   end if
   a(k, 1:3) = [sm%s_mean, sm%s_var, sm%s_cov]
end do
call check('signal_moments', a, ref('signal_moments'), 1.0e-11_dp)
mw = ma_weights(phi=0.2_dp, d=0.05_dp, n_lags=3000)
rho = population_acf(n_lags=1000, phi=0.2_dp, d=0.05_dp)
call check('kurtosis', [compute_kurtosis_loading(mw, 250.0_dp), compute_kurtosis_loading(mw, 250.0_dp, 20.0_dp), &
   kurtosis_loading_ar1(0.3_dp, 100.0_dp), compute_annualised_sharpe(rho, 250.0_dp, 20.0_dp, &
   sr_underlying=0.3_dp, kappa=3.0_dp, ma_weights=mw)], ref1('kurtosis'), 1.0e-11_dp)
call check('sharpe_closed', [sharpe_white_noise(250.0_dp, sr_underlying=0.5_dp), &
   sharpe_white_noise(250.0_dp, 20.0_dp, sr_underlying=0.4_dp), sharpe_white_noise_approx(250.0_dp, 0.5_dp), &
   sharpe_ar1(0.05_dp, 250.0_dp), sharpe_ar1(0.03_dp, 250.0_dp, 20.0_dp, sr_underlying=0.3_dp), &
   sharpe_ar1_approx(0.05_dp, 250.0_dp), sharpe_arfima(0.1_dp, long_span=250.0_dp), &
   sharpe_arfima(0.1_dp, phi=0.1_dp, long_span=100.0_dp, short_span=10.0_dp)], ref1('sharpe_closed'), 1.0e-11_dp)

! realized sharpe on log returns of the synthetic panel
prices = load_prices()
x = to_returns_np(prices%x, is_log_returns=.true.)
rr = x(2:, 1:3)
call check('realized_sharpe', [compute_realized_sharpe(rr(:, 1)), compute_realized_sharpe(rr(:, 2), ddof=0), &
   compute_realized_sharpe(log_diff(prices%x), af=252.0_dp)], ref1('realized_sharpe'))

! skewness
call check('skewness', [skewness_white_noise([1.0_dp, 2.0_dp, 5.0_dp, 20.0_dp, 100.0_dp], 63.0_dp), &
   skewness_master_curve([0.5_dp, 2.1491_dp, 10.0_dp]), skewness_peak_horizon(63.0_dp), &
   skewness_peak_horizon(250.0_dp)], ref1('skewness'), 1.0e-11_dp)
allocate (wh(200), rs(200))
do i = 1, 200
   wh(i) = sqrt(1.0_dp - span_to_nu(63.0_dp)**2)*span_to_nu(63.0_dp)**(i - 1)
   rs(i) = span_to_nu(63.0_dp)**i
end do
call check('third_moment', [aggregated_third_moment_white_noise(wh, rs, 1), &
   aggregated_third_moment_white_noise(wh, rs, 30), aggregated_third_moment_white_noise(wh, rs, 500)], &
   ref1('third_moment'))

! sharpe difference test (qis path and the legacy path)
e = ref('sdt_returns')
r(1) = sharpe_difference_test(e(:, 1), e(:, 2))
r(2) = sharpe_difference_test(e(:, 1), e(:, 2), n_lags=2, af=12.0_dp)
r(3) = sharpe_difference_test_legacy(e(:, 1), e(:, 2))
r(4) = sharpe_difference_test_legacy(e(:, 1), e(:, 2), n_lags=3)
deallocate (a)
allocate (a(4, 8))
do k = 1, 4
   a(k, :) = [r(k)%sr1_an, r(k)%sr2_an, r(k)%diff_an, r(k)%se_an, r(k)%t_stat, r(k)%p_value, &
      real(r(k)%n_obs, dp), real(r(k)%n_lags, dp)]
end do
call check('sharpe_difference_test', a, ref('sdt'), 1.0e-9_dp)

call check('daily_vol', compute_daily_annualised_vol(prices%x), ref1('daily_vol'))
call report('test_analytics')

contains

function ref1(name) result(v)
character(len=*), intent(in) :: name
real(dp), allocatable :: v(:)
real(dp), allocatable :: m(:, :)
m = ref(name)
v = reshape(m, [size(m)])
end function ref1

real(dp) function ref1_at(name, i) result(v)
character(len=*), intent(in) :: name
integer, intent(in) :: i
real(dp), allocatable :: m(:)
m = ref1(name)
v = m(i)
end function ref1_at

function log_diff(p) result(d)
real(dp), intent(in) :: p(:, :)
real(dp) :: d(size(p, 1), size(p, 2))
d(1, :) = nan()
d(2:, :) = log(p(2:, :)) - log(p(:size(p, 1) - 1, :))
end function log_diff

end program test_analytics
