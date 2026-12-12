! Fortran translation of TrendFollowingSystems by Artur Sepp and Vladimir Lucic, MIT License.
! trendfollowing/systems/tsmom.py: the time series momentum (tsmom) system - the normalized sum
! of signs of volatility-normalized period returns over a lookback of periods, generalizing
! moskowitz-ooi-pedersen momentum, with volatility-targeted sizing.
! The pandas steps are reproduced on integer row maps: blocks of num_ra_returns rows counted
! back from the last row (qis df_resample_at_int_index, incomplete first block dropped), a
! rolling mean over num_periods blocks, and forward filling from the block rows to every row.
! reference: Sepp, A. and Lucic, V., The Science and Practice of Trend-Following Systems,
! https://ssrn.com/abstract=3167787
module tf_tsmom
use qis_kinds, only: dp, nan, is_nan, qis_error
use qis_ewm, only: set_warmup_nans
use tf_utils, only: to_returns_np, rolling_mean, ffill_row_map, take_rows_ffill
use tf_backtest_utils, only: backtest_outputs_t, compute_pnl, compute_vol_norm_returns, &
   compute_vol_target_weight, apply_portfolio_vol_target, resolve_volume_costs
implicit none
private
public :: resample_at_int_index_nanmean, compute_tsmom_signal_weight, run_tsmom_system

contains

subroutine resample_at_int_index_nanmean(df, sampled, sampled_rows, sample_size)
! df_resample_at_int_index(df, func=np.nanmean, sample_size): the first T mod sample_size rows
! are dropped, then each block of sample_size rows gives the NaN-skipping mean (NaN if the block
! is all NaN), labelled by its last row; sample_size = 1 returns df unchanged
real(dp), intent(in) :: df(:, :)
real(dp), allocatable, intent(out) :: sampled(:, :)
integer, allocatable, intent(out) :: sampled_rows(:)
integer, intent(in) :: sample_size
integer :: t, t0, nb, b, lo, hi, j, i, cnt
if (sample_size <= 0) call qis_error('sample_size must be a positive integer')
t = size(df, 1)
if (sample_size == 1) then
   sampled = df
   sampled_rows = [(i, i=1, t)]
   return
end if
t0 = mod(t, sample_size)
nb = (t - t0)/sample_size
allocate (sampled(nb, size(df, 2)), sampled_rows(nb))
do b = 1, nb
   lo = t0 + (b - 1)*sample_size + 1
   hi = lo + sample_size - 1
   sampled_rows(b) = hi
   do j = 1, size(df, 2)
      cnt = count(.not. is_nan(df(lo:hi, j)))
      if (cnt > 0) then
         sampled(b, j) = sum(df(lo:hi, j), mask=.not. is_nan(df(lo:hi, j)))/cnt
      else
         sampled(b, j) = nan()
      end if
   end do
end do
end subroutine resample_at_int_index_nanmean

subroutine compute_tsmom_signal_weight(weights, signals, vols, returns, num_ra_returns, &
   num_periods, vol_span, vol_target, annualization_factor)
! tsmom signal and weights: sqrt(L) * mean sign of the vol-normalized returns over blocks of L
! rows, then sqrt(K) * rolling mean over K blocks; weights = (vol_target / vol_t) * signal on
! the block rows, forward filled (with the signals and vols) to every row of returns
real(dp), allocatable, intent(out) :: weights(:, :), signals(:, :), vols(:, :)
real(dp), intent(in) :: returns(:, :)
integer, intent(in), optional :: num_ra_returns, num_periods
real(dp), intent(in), optional :: vol_span, vol_target, annualization_factor
real(dp), allocatable :: vnr(:, :), sgn(:, :), s(:, :), vtw(:, :), vols_d(:, :), w_s(:, :)
integer, allocatable :: rows(:), map(:)
integer :: l, k, nt
real(dp) :: vs, vt, af
l = 22; if (present(num_ra_returns)) l = num_ra_returns
k = 12; if (present(num_periods)) k = num_periods
vs = 33.0_dp; if (present(vol_span)) vs = vol_span
vt = 0.15_dp; if (present(vol_target)) vt = vol_target
af = 260.0_dp; if (present(annualization_factor)) af = annualization_factor
nt = size(returns, 1)
vnr = compute_vol_norm_returns(returns, vs)
sgn = merge(sign(1.0_dp, vnr), 0.0_dp, vnr /= 0.0_dp)        ! np.sign (0 at zero)
where (is_nan(vnr)) sgn = nan()
call resample_at_int_index_nanmean(sgn, s, rows, l)
s = sqrt(real(l, dp))*s
s = sqrt(real(k, dp))*rolling_mean(s, k)
call compute_vol_target_weight(vtw, vols_d, returns, vs, vt, af)
w_s = vtw(rows, :)*s
map = ffill_row_map(rows, nt)
weights = take_rows_ffill(w_s, map)
signals = take_rows_ffill(s, map)
vols = take_rows_ffill(vols_d(rows, :), map)
end subroutine compute_tsmom_signal_weight

function run_tsmom_system(prices, num_ra_returns, num_periods, vol_span, vol_target, &
   portfolio_covar_span, portfolio_target_vol, annualization_factor, volume_cost, volume_costs, &
   warmup_period, no_warmup) result(out)
! backtest of the tsmom system on a price panel with optional portfolio-level volatility
! targeting, warmup masking and volume-based costs. Python defaults: L = 10, K = 10, vol span 33,
! vol target 0.00435, portfolio target vol 0.15, af 260, flat cost 0.0020, warmup 250
real(dp), intent(in) :: prices(:, :)
integer, intent(in), optional :: num_ra_returns, num_periods, warmup_period
real(dp), intent(in), optional :: vol_span, vol_target, portfolio_covar_span, &
   portfolio_target_vol, annualization_factor, volume_cost, volume_costs(:, :)
logical, intent(in), optional :: no_warmup
type(backtest_outputs_t) :: out
real(dp), allocatable :: returns(:, :), weights(:, :), signals(:, :), vols(:, :)
integer :: l, k, wp
real(dp) :: vs, vt, ptv, af
logical :: use_wp
l = 10; if (present(num_ra_returns)) l = num_ra_returns
k = 10; if (present(num_periods)) k = num_periods
vs = 33.0_dp; if (present(vol_span)) vs = vol_span
vt = 0.00435_dp; if (present(vol_target)) vt = vol_target
ptv = 0.15_dp; if (present(portfolio_target_vol)) ptv = portfolio_target_vol
af = 260.0_dp; if (present(annualization_factor)) af = annualization_factor
wp = 250; if (present(warmup_period)) wp = warmup_period
use_wp = .true.; if (present(no_warmup)) use_wp = .not. no_warmup
returns = to_returns_np(prices, is_first_zero=.false.)
call compute_tsmom_signal_weight(weights, signals, vols, returns, l, k, vs, vt, af)
if (present(portfolio_covar_span)) &
   call apply_portfolio_vol_target(weights, returns, portfolio_covar_span, ptv, af)
if (use_wp) weights = set_warmup_nans(weights, wp)
out = compute_pnl(weights, returns, &
   resolve_volume_costs(size(prices, 1), size(prices, 2), volume_cost, volume_costs), vols, &
   name='TSMOM')
out%signals = signals
end function run_tsmom_system

end module tf_tsmom
