! Fortran translation of TrendFollowingSystems by Artur Sepp and Vladimir Lucic, MIT License.
! trendfollowing/backtests.py: portfolio-level backtests of the three tf systems on a futures
! universe - the joint run against benchmarks, the span and atr-multiplier grids, the tsmom
! lookback grid and the portfolio volatility-targeting cross-section - with the regime
! performance tables and factsheets of qis (fqis).
! Prices are tseries panels (dates x instruments); the benchmark prices are taken on the dates of
! the system prices (forward filled), where the Python joins them on the union of dates.
! reference: Sepp, A. and Lucic, V., The Science and Practice of Trend-Following Systems,
! https://ssrn.com/abstract=3167787
module tf_backtests
use qis_kinds, only: dp, nan, is_nan, qis_error
use qis_timeseries, only: tseries, ts_new, reindex_ffill
use qis_perf_stats, only: perf_params_t, perf_params, perf_table_t, PS_SHARPE_ARITH
use qis_regime_classifier, only: compute_bnb_regimes_pa_perf_table, SC_ARITHMETIC
use qis_factsheets, only: generate_multi_asset_factsheet
use qis_plots, only: plot_heatmap, plot_time_series, plot_prices, plot_rolling_drawdowns
use tf_utils, only: int_to_str, real_to_str, linspace
use tf_backtest_utils, only: backtest_outputs_t
use tf_european, only: run_european_tf_system
use tf_american, only: run_american_system
use tf_tsmom, only: run_tsmom_system
implicit none
private
public :: TF_EUROPEAN, TF_AMERICAN, TF_TSMOM, grid_result_t, perf_params_tf, &
   regime_sharpe_table, joint_backtest, backtest_span_grid, backtest_american_atr_multiplies_grid, &
   cross_backtest_portfolio_covar_span, backtest_tsmom_grid, plot_backtest, plot_grid_backtest

! TFstrategy
integer, parameter :: TF_EUROPEAN = 1, TF_AMERICAN = 2, TF_TSMOM = 3

real(dp), parameter :: REGIME_Q(4) = [0.0_dp, 0.16_dp, 0.84_dp, 1.0_dp]   ! one-sigma 16/84 cut

type :: grid_result_t
   ! net Sharpe, bear-regime Sharpe and annualised costs per (row parameter, column parameter);
   ! NaN where the combination is not run (long span <= short span)
   real(dp), allocatable :: net_sharpes(:, :), bear_sharpes(:, :), costs(:, :)
   character(len=32), allocatable :: row_labels(:), col_labels(:)
end type grid_result_t

contains

function perf_params_tf() result(p)
! PERF_PARAMS of backtests.py: regressions at 'W-WED', vol and drawdowns on business days
type(perf_params_t) :: p
p = perf_params(freq_reg='W-WED', freq_vol='B', freq_drawdown='B')
end function perf_params_tf

function benchmark_on(prices, benchmark_prices, column) result(b)
! the benchmark column on the dates of prices (last value on or before each date)
type(tseries), intent(in) :: prices, benchmark_prices
integer, intent(in), optional :: column
real(dp) :: b(size(prices%dates))
real(dp) :: y(size(prices%dates), 1)
integer :: j
j = 1; if (present(column)) j = column
y = reindex_ffill(benchmark_prices%dates, benchmark_prices%x(:, j:j), prices%dates)
b = y(:, 1)
end function benchmark_on

subroutine regime_sharpe_table(dates, benchmark, benchmark_name, navs, names, sharpe, bear_sharpe)
! qis.compute_bnb_regimes_pa_perf_table on [benchmark, navs] with the quarterly 16/84 benchmark
! returns regimes and PERF_PARAMS: arithmetic Sharpe and bear-regime Sharpe of each nav column
integer, intent(in) :: dates(:)
real(dp), intent(in) :: benchmark(:), navs(:, :)
character(len=*), intent(in) :: benchmark_name, names(:)
real(dp), intent(out) :: sharpe(:), bear_sharpe(:)
type(tseries) :: p
type(perf_table_t) :: t
real(dp), allocatable :: ravg(:, :), rpa(:, :), rsh(:, :)
character(len=64), allocatable :: nm(:)
allocate (nm(size(names) + 1))
nm(1) = benchmark_name
nm(2:) = names
p = ts_new(dates, reshape([benchmark, reshape(navs, [size(navs)])], &
   [size(dates), size(names) + 1]), nm)
call compute_bnb_regimes_pa_perf_table(p, benchmark_name, ravg, rpa, rsh, t, freq='QE', &
   q=REGIME_Q, perf_params=perf_params_tf(), sharpe_convention=SC_ARITHMETIC)
sharpe = t%values(2:, PS_SHARPE_ARITH)
bear_sharpe = rsh(2:, 1)
end subroutine regime_sharpe_table

function joint_backtest(prices, volume_costs, benchmark_prices, factsheet_file, start_date, &
   end_date) result(navs)
! run the european ls(250,20), the american and the tsmom systems on common prices with
! volume-based costs; returns the panel [benchmarks, European gross / net, American gross / net,
! TSMOM gross / net] on the price dates and writes the multi-asset factsheet against the first
! benchmark when factsheet_file is given (start_date / end_date: the time period)
type(tseries), intent(in) :: prices, benchmark_prices
real(dp), intent(in) :: volume_costs(:, :)
character(len=*), intent(in), optional :: factsheet_file
integer, intent(in), optional :: start_date, end_date
type(tseries) :: navs
type(backtest_outputs_t) :: e, a, t
integer :: nb, nt, j
character(len=64), allocatable :: nm(:)
e = run_european_tf_system(prices%x, long_span=250.0_dp, short_span=20.0_dp, vol_span=33.0_dp, &
   vol_target=0.0035_dp, portfolio_target_vol=0.15_dp, volume_costs=volume_costs)
a = run_american_system(prices%x, risk_multiplier=0.0004_dp, vol_span=33.0_dp, &
   portfolio_target_vol=0.15_dp, volume_costs=volume_costs)
t = run_tsmom_system(prices%x, num_ra_returns=5, num_periods=10, vol_span=33.0_dp, &
   vol_target=0.0035_dp, portfolio_target_vol=0.15_dp, volume_costs=volume_costs)
nb = size(benchmark_prices%names)
nt = size(prices%dates)
allocate (nm(nb + 6))
nm(1:nb) = benchmark_prices%names
nm(nb + 1:) = [character(len=64) :: 'European gross', 'European net', 'American gross', &
   'American net', 'TSMOM gross', 'TSMOM net']
navs%dates = prices%dates
allocate (navs%x(nt, nb + 6))
do j = 1, nb
   navs%x(:, j) = benchmark_on(prices, benchmark_prices, j)
end do
navs%x(:, nb + 1) = e%portfolio_pnl
navs%x(:, nb + 2) = e%portfolio_pnl_net
navs%x(:, nb + 3) = a%portfolio_pnl
navs%x(:, nb + 4) = a%portfolio_pnl_net
navs%x(:, nb + 5) = t%portfolio_pnl
navs%x(:, nb + 6) = t%portfolio_pnl_net
navs%names = nm
if (present(factsheet_file)) call generate_multi_asset_factsheet(navs, file=factsheet_file, &
   benchmark=trim(nm(1)), start_date=start_date, end_date=end_date)
end function joint_backtest

function backtest_span_grid(prices, volume_costs, benchmark_prices, tf_strategy, long_spans, &
   short_spans, vol_span, vol_target, risk_multiplier, portfolio_covar_span, portfolio_target_vol, &
   annualization_factor, no_portfolio_vol_target) result(g)
! net Sharpe, bear Sharpe and annualised costs of one system (TF_EUROPEAN default or
! TF_AMERICAN) across the grid of long (rows) and short (columns) filter spans, run where
! long > short. Defaults as Python: long (30 50 75 100 175 250 375 500), short (5 10 20 30 40 50
! 75 100), vol span 33, vol target 0.05, risk multiplier 0.0004, portfolio covar span 100
! (no_portfolio_vol_target for None), target vol 0.15, af 260
type(tseries), intent(in) :: prices, benchmark_prices
real(dp), intent(in) :: volume_costs(:, :)
integer, intent(in), optional :: tf_strategy
real(dp), intent(in), optional :: long_spans(:), short_spans(:), vol_span, vol_target, &
   risk_multiplier, portfolio_covar_span, portfolio_target_vol, annualization_factor
logical, intent(in), optional :: no_portfolio_vol_target
type(grid_result_t) :: g
real(dp), allocatable :: ls(:), ss(:), navs(:, :), cst(:, :), sh(:), bs(:)
character(len=64), allocatable :: nm(:)
type(backtest_outputs_t) :: o
real(dp) :: vs, vt, rm, pcs, ptv, af
integer :: strat, i, j, k, nt
logical :: use_pvt
integer, allocatable :: cols(:)
strat = TF_EUROPEAN; if (present(tf_strategy)) strat = tf_strategy
ls = [30.0_dp, 50.0_dp, 75.0_dp, 100.0_dp, 175.0_dp, 250.0_dp, 375.0_dp, 500.0_dp]
if (present(long_spans)) ls = long_spans
ss = [5.0_dp, 10.0_dp, 20.0_dp, 30.0_dp, 40.0_dp, 50.0_dp, 75.0_dp, 100.0_dp]
if (present(short_spans)) ss = short_spans
vs = 33.0_dp; if (present(vol_span)) vs = vol_span
vt = 0.05_dp; if (present(vol_target)) vt = vol_target
rm = 0.0004_dp; if (present(risk_multiplier)) rm = risk_multiplier
pcs = 100.0_dp; if (present(portfolio_covar_span)) pcs = portfolio_covar_span
ptv = 0.15_dp; if (present(portfolio_target_vol)) ptv = portfolio_target_vol
af = 260.0_dp; if (present(annualization_factor)) af = annualization_factor
use_pvt = .true.; if (present(no_portfolio_vol_target)) use_pvt = .not. no_portfolio_vol_target
nt = size(prices%dates)
allocate (g%net_sharpes(size(ls), size(ss)), g%bear_sharpes(size(ls), size(ss)), &
   g%costs(size(ls), size(ss)), g%row_labels(size(ls)), g%col_labels(size(ss)))
g%net_sharpes = nan(); g%bear_sharpes = nan(); g%costs = nan()
do j = 1, size(ss)
   g%col_labels(j) = 'short='//int_to_str(nint(ss(j)))
end do
do i = 1, size(ls)
   g%row_labels(i) = 'long='//int_to_str(nint(ls(i)))
   cols = pack([(j, j=1, size(ss))], ls(i) > ss)
   if (size(cols) == 0) cycle
   allocate (navs(nt, size(cols)), cst(nt, size(cols)), nm(size(cols)), sh(size(cols)), &
      bs(size(cols)))
   do k = 1, size(cols)
      j = cols(k)
      select case (strat)
      case (TF_EUROPEAN)
         if (use_pvt) then
            o = run_european_tf_system(prices%x, long_span=ls(i), short_span=ss(j), &
               vol_span=vs, vol_target=vt, portfolio_covar_span=pcs, &
               portfolio_target_vol=ptv, annualization_factor=af, volume_costs=volume_costs)
         else
            o = run_european_tf_system(prices%x, long_span=ls(i), short_span=ss(j), &
               vol_span=vs, vol_target=vt, portfolio_target_vol=ptv, annualization_factor=af, &
               volume_costs=volume_costs)
         end if
      case (TF_AMERICAN)
         o = run_american_system(prices%x, long_span=ls(i), short_span=ss(j), vol_span=vs, &
            stop_loss_atr_multiplier=5.0_dp, signal_atr_multiplier=5.0_dp, &
            annualization_factor=af, risk_multiplier=rm, volume_costs=volume_costs)
      case default
         call qis_error('backtest_span_grid: tf_strategy must be TF_EUROPEAN or TF_AMERICAN')
      end select
      navs(:, k) = o%portfolio_pnl_net
      cst(:, k) = o%portfolio_cost
      nm(k) = g%col_labels(j)
   end do
   call regime_sharpe_table(prices%dates, benchmark_on(prices, benchmark_prices), &
      trim(benchmark_prices%names(1)), navs, nm, sh, bs)
   do k = 1, size(cols)
      g%net_sharpes(i, cols(k)) = sh(k)
      g%bear_sharpes(i, cols(k)) = bs(k)
      g%costs(i, cols(k)) = af*sum(cst(:, k), mask=.not. is_nan(cst(:, k)))/ &
         count(.not. is_nan(cst(:, k)))
   end do
   deallocate (navs, cst, nm, sh, bs)
end do
end function backtest_span_grid

function backtest_american_atr_multiplies_grid(prices, volume_costs, benchmark_prices, &
   stop_loss_atr_multipliers, signal_atr_multipliers, long_span, short_span, vol_span, &
   risk_multiplier, annualization_factor) result(g)
! performance of the american system across the grid of stop-loss (rows) and signal (columns)
! atr multipliers; defaults linspace(0.5, 7.5, 8) for both, long 250, short 50, vol span 33,
! risk multiplier 0.0004, af 260
type(tseries), intent(in) :: prices, benchmark_prices
real(dp), intent(in) :: volume_costs(:, :)
real(dp), intent(in), optional :: stop_loss_atr_multipliers(:), signal_atr_multipliers(:), &
   long_span, short_span, vol_span, risk_multiplier, annualization_factor
type(grid_result_t) :: g
real(dp), allocatable :: slm(:), sgm(:), navs(:, :), cst(:, :), sh(:), bs(:)
type(backtest_outputs_t) :: o
real(dp) :: ls, ss, vs, rm, af
integer :: i, j, nt
slm = linspace(0.5_dp, 7.5_dp, 8); if (present(stop_loss_atr_multipliers)) slm = stop_loss_atr_multipliers
sgm = linspace(0.5_dp, 7.5_dp, 8); if (present(signal_atr_multipliers)) sgm = signal_atr_multipliers
ls = 250.0_dp; if (present(long_span)) ls = long_span
ss = 50.0_dp; if (present(short_span)) ss = short_span
vs = 33.0_dp; if (present(vol_span)) vs = vol_span
rm = 0.0004_dp; if (present(risk_multiplier)) rm = risk_multiplier
af = 260.0_dp; if (present(annualization_factor)) af = annualization_factor
nt = size(prices%dates)
allocate (g%net_sharpes(size(slm), size(sgm)), g%bear_sharpes(size(slm), size(sgm)), &
   g%costs(size(slm), size(sgm)), g%row_labels(size(slm)), g%col_labels(size(sgm)), &
   navs(nt, size(sgm)), cst(nt, size(sgm)), sh(size(sgm)), bs(size(sgm)))
do j = 1, size(sgm)
   g%col_labels(j) = 'signal q='//real_to_str(sgm(j), '(f0.2)')
end do
do i = 1, size(slm)
   g%row_labels(i) = 'stop-loss p='//real_to_str(slm(i), '(f0.2)')
   do j = 1, size(sgm)
      o = run_american_system(prices%x, long_span=ls, short_span=ss, vol_span=vs, &
         stop_loss_atr_multiplier=slm(i), signal_atr_multiplier=sgm(j), &
         annualization_factor=af, risk_multiplier=rm, volume_costs=volume_costs)
      navs(:, j) = o%portfolio_pnl_net
      cst(:, j) = o%portfolio_cost
   end do
   call regime_sharpe_table(prices%dates, benchmark_on(prices, benchmark_prices), &
      trim(benchmark_prices%names(1)), navs, g%col_labels, sh, bs)
   g%net_sharpes(i, :) = sh
   g%bear_sharpes(i, :) = bs
   do j = 1, size(sgm)
      g%costs(i, j) = af*sum(cst(:, j), mask=.not. is_nan(cst(:, j)))/count(.not. is_nan(cst(:, j)))
   end do
end do
end function backtest_american_atr_multiplies_grid

function cross_backtest_portfolio_covar_span(prices, portfolio_covar_spans, tf_strategy, &
   long_span, short_span, vol_span, vol_target, risk_multiplier, portfolio_target_vol, &
   annualization_factor, volume_cost) result(pnls)
! net navs of one system across the spans of the portfolio-level volatility targeting; a span
! <= 0 stands for None ('No vol target'). Defaults: spans (None 30 60 90 130 260 520), european,
! long 250, short 20, vol span 33 (the european run uses the covar span as vol span when set),
! vol target 0.05, risk multiplier 0.0004, target vol 0.15, af 260, flat cost 0.0010
type(tseries), intent(in) :: prices
real(dp), intent(in), optional :: portfolio_covar_spans(:), long_span, short_span, vol_span, &
   vol_target, risk_multiplier, portfolio_target_vol, annualization_factor, volume_cost
integer, intent(in), optional :: tf_strategy
type(tseries) :: pnls
real(dp), allocatable :: spans(:)
type(backtest_outputs_t) :: o
real(dp) :: ls, ss, vs, vt, rm, ptv, af, vc
integer :: strat, k
spans = [0.0_dp, 30.0_dp, 60.0_dp, 90.0_dp, 130.0_dp, 260.0_dp, 520.0_dp]
if (present(portfolio_covar_spans)) spans = portfolio_covar_spans
strat = TF_EUROPEAN; if (present(tf_strategy)) strat = tf_strategy
ls = 250.0_dp; if (present(long_span)) ls = long_span
ss = 20.0_dp; if (present(short_span)) ss = short_span
vs = 33.0_dp; if (present(vol_span)) vs = vol_span
vt = 0.05_dp; if (present(vol_target)) vt = vol_target
rm = 0.0004_dp; if (present(risk_multiplier)) rm = risk_multiplier
ptv = 0.15_dp; if (present(portfolio_target_vol)) ptv = portfolio_target_vol
af = 260.0_dp; if (present(annualization_factor)) af = annualization_factor
vc = 0.0010_dp; if (present(volume_cost)) vc = volume_cost
pnls%dates = prices%dates
allocate (pnls%x(size(prices%dates), size(spans)), pnls%names(size(spans)))
do k = 1, size(spans)
   select case (strat)
   case (TF_EUROPEAN)
      if (spans(k) > 0.0_dp) then
         o = run_european_tf_system(prices%x, long_span=ls, short_span=ss, vol_span=spans(k), &
            vol_target=vt, portfolio_covar_span=spans(k), portfolio_target_vol=ptv, &
            annualization_factor=af, volume_cost=vc)
      else
         o = run_european_tf_system(prices%x, long_span=ls, short_span=ss, vol_span=vs, &
            vol_target=vt, portfolio_target_vol=ptv, annualization_factor=af, volume_cost=vc)
      end if
   case (TF_AMERICAN)
      if (spans(k) > 0.0_dp) then
         o = run_american_system(prices%x, long_span=ls, short_span=ss, &
            portfolio_covar_span=spans(k), risk_multiplier=rm, volume_cost=vc)
      else
         o = run_american_system(prices%x, long_span=ls, short_span=ss, risk_multiplier=rm, &
            volume_cost=vc)
      end if
   case (TF_TSMOM)
      if (spans(k) > 0.0_dp) then
         o = run_tsmom_system(prices%x, portfolio_covar_span=spans(k), volume_cost=vc)
      else
         o = run_tsmom_system(prices%x, volume_cost=vc)
      end if
   case default
      call qis_error('cross_backtest_portfolio_covar_span: unknown tf_strategy')
   end select
   pnls%x(:, k) = o%portfolio_pnl_net
   if (spans(k) > 0.0_dp) then
      pnls%names(k) = 'span = '//int_to_str(nint(spans(k)))
   else
      pnls%names(k) = 'No vol target'
   end if
end do
end function cross_backtest_portfolio_covar_span

function backtest_tsmom_grid(prices, volume_costs, benchmark_prices, num_ra_returnss, &
   num_periodss, vol_span, vol_target, portfolio_covar_span, portfolio_target_vol, &
   annualization_factor) result(g)
! performance of the tsmom system across the grid of lookback periods (rows, M) and period
! lengths (columns, L); defaults linspace(3, 27, 8) as integers for both, vol span 33, vol target
! 0.004, no portfolio vol target, target vol 0.15, af 260
type(tseries), intent(in) :: prices, benchmark_prices
real(dp), intent(in) :: volume_costs(:, :)
integer, intent(in), optional :: num_ra_returnss(:), num_periodss(:)
real(dp), intent(in), optional :: vol_span, vol_target, portfolio_covar_span, &
   portfolio_target_vol, annualization_factor
type(grid_result_t) :: g
integer, allocatable :: lr(:), mp(:)
real(dp), allocatable :: navs(:, :), cst(:, :), sh(:), bs(:)
type(backtest_outputs_t) :: o
real(dp) :: vs, vt, ptv, af
integer :: i, j, nt
lr = int(linspace(3.0_dp, 27.0_dp, 8)); if (present(num_ra_returnss)) lr = num_ra_returnss
mp = int(linspace(3.0_dp, 27.0_dp, 8)); if (present(num_periodss)) mp = num_periodss
vs = 33.0_dp; if (present(vol_span)) vs = vol_span
vt = 0.004_dp; if (present(vol_target)) vt = vol_target
ptv = 0.15_dp; if (present(portfolio_target_vol)) ptv = portfolio_target_vol
af = 260.0_dp; if (present(annualization_factor)) af = annualization_factor
nt = size(prices%dates)
allocate (g%net_sharpes(size(mp), size(lr)), g%bear_sharpes(size(mp), size(lr)), &
   g%costs(size(mp), size(lr)), g%row_labels(size(mp)), g%col_labels(size(lr)), &
   navs(nt, size(lr)), cst(nt, size(lr)), sh(size(lr)), bs(size(lr)))
do j = 1, size(lr)
   g%col_labels(j) = 'L returns='//int_to_str(lr(j))
end do
do i = 1, size(mp)
   g%row_labels(i) = 'M periods='//int_to_str(mp(i))
   do j = 1, size(lr)
      if (present(portfolio_covar_span)) then
         o = run_tsmom_system(prices%x, num_ra_returns=lr(j), num_periods=mp(i), vol_span=vs, &
            vol_target=vt, portfolio_covar_span=portfolio_covar_span, &
            portfolio_target_vol=ptv, volume_costs=volume_costs, annualization_factor=af)
      else
         o = run_tsmom_system(prices%x, num_ra_returns=lr(j), num_periods=mp(i), vol_span=vs, &
            vol_target=vt, portfolio_target_vol=ptv, volume_costs=volume_costs, &
            annualization_factor=af)
      end if
      navs(:, j) = o%portfolio_pnl_net
      cst(:, j) = o%portfolio_cost
   end do
   call regime_sharpe_table(prices%dates, benchmark_on(prices, benchmark_prices), &
      trim(benchmark_prices%names(1)), navs, g%col_labels, sh, bs)
   g%net_sharpes(i, :) = sh
   g%bear_sharpes(i, :) = bs
   do j = 1, size(lr)
      g%costs(i, j) = af*sum(cst(:, j), mask=.not. is_nan(cst(:, j)))/count(.not. is_nan(cst(:, j)))
   end do
end do
end function backtest_tsmom_grid

subroutine plot_backtest(file_prefix, dates, o)
! the pnl / net pnl navs with drawdowns, and the rolling 250-day sums of turnover and costs, as
! SVG files file_prefix//'_navs.svg', '_drawdowns.svg', '_turnover.svg', '_costs.svg'
character(len=*), intent(in) :: file_prefix
integer, intent(in) :: dates(:)
type(backtest_outputs_t), intent(in) :: o
real(dp) :: navs(size(dates), 2)
character(len=16) :: names(2)
names = [character(len=16) :: o%name, 'net']
navs(:, 1) = o%portfolio_pnl
navs(:, 2) = o%portfolio_pnl_net
call plot_prices(file_prefix//'_navs.svg', dates, navs, names, title=o%name//' backtest', &
   af=260.0_dp)
call plot_rolling_drawdowns(file_prefix//'_drawdowns.svg', dates, navs, names, &
   title='running drawdowns')
call plot_time_series(file_prefix//'_turnover.svg', dates, rolling_sum(o%portfolio_turnover, 250), &
   [character(len=16) :: o%name], title='annual turnover', fmt='(f0.1)')
call plot_time_series(file_prefix//'_costs.svg', dates, rolling_sum(o%portfolio_cost, 250), &
   [character(len=16) :: o%name], title='annual costs', fmt='(f0.4)')
end subroutine plot_backtest

function rolling_sum(x, window) result(s)
! Series.rolling(window).sum() as a one-column panel
real(dp), intent(in) :: x(:)
integer, intent(in) :: window
real(dp) :: s(size(x), 1)
integer :: i
do i = 1, size(x)
   if (i < window .or. any(is_nan(x(max(1, i - window + 1):i)))) then
      s(i, 1) = nan()
   else
      s(i, 1) = sum(x(i - window + 1:i))
   end if
end do
end function rolling_sum

subroutine plot_grid_backtest(file_prefix, g)
! heatmaps of a grid backtest: net Sharpe, bear Sharpe and costs
character(len=*), intent(in) :: file_prefix
type(grid_result_t), intent(in) :: g
call plot_heatmap(file_prefix//'_net_sharpe.svg', g%net_sharpes, g%row_labels, g%col_labels, &
   title='Net Sharpe', fmt='(f0.2)')
call plot_heatmap(file_prefix//'_bear_sharpe.svg', g%bear_sharpes, g%row_labels, g%col_labels, &
   title='Bear Sharpe', fmt='(f0.2)')
call plot_heatmap(file_prefix//'_costs.svg', g%costs, g%row_labels, g%col_labels, &
   title='Annual costs', fmt='(f0.4)')
end subroutine plot_grid_backtest

end module tf_backtests
