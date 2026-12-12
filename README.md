# fTrendFollowingSystems

Fortran translation of [TrendFollowingSystems](https://github.com/ArturSepp/TrendFollowingSystems)
(Python package `trendfollowing`, by Artur Sepp and Vladimir Lucic). The reference is Sepp, A. and
Lucic, V., *The Science and Practice of Trend-Following Systems*, https://ssrn.com/abstract=3167787.

The package covers:

- the closed-form analytics: filter loadings, population ACFs, expected return, turnover, Sharpe
  ratio with the kurtosis extension, and the skewness of aggregated returns
- the European, American and TSMOM systems, with portfolio-level volatility targeting and costs
- the return processes: white noise, AR(p), MA(q) and ARFIMA by FFT fractional differencing
- the portfolio backtest grids, with regime Sharpe tables and factsheets
- partial autocorrelations, with every `statsmodels` method
- ARFIMA(1,d,0) estimation by exact maximum likelihood, plus a fast Whittle option

The Python package hands portfolio analytics and reporting to qis. This package does the same with
[fQuantInvestStrats](https://github.com/Beliavsky/fQuantInvestStrats) (`fqis`), the Fortran
translation of qis, and lists it in `fpm.toml` as a path dependency (`../fQuantInvestStrats`).

## Build and test

```
fpm build --flag "-O2"
fpm test --flag "-O2"
fpm run --example quickstart
```

Tests and examples read `data/`, so run them from the repository root.

## Modules

| Fortran module | Python source |
|---|---|
| `tf_conventions` | `conventions.py` (AF_DAILY = 260, daily annualised vol) |
| `tf_filters` | `analytics/filters.py` |
| `tf_autocorrelation` | `analytics/autocorrelation.py` |
| `tf_expected_return` | `analytics/expected_return.py` |
| `tf_sharpe` | `analytics/sharpe.py` |
| `tf_skewness` | `analytics/skewness.py` |
| `tf_sharpe_test` | `analytics/sharpe_test.py` (qis path and legacy HAC path) |
| `tf_backtest_utils` | `systems/backtest_utils.py` (`backtest_outputs_t` = `BacktestOutputs`) |
| `tf_european`, `tf_american`, `tf_tsmom` | `systems/european.py`, `american.py`, `tsmom.py` |
| `tf_backtests` | `backtests.py` (joint backtest, span / ATR / TSMOM grids, covariance-span cross-section, plots) |
| `tf_arfima`, `tf_path_engine` | `processes/arfima.py`, `processes/path_engine.py` |
| `tf_pacf` | `statsmodels.tsa.stattools` `pacf` (all methods), `acf`, `acovf`, `yule_walker`, `levinson_durbin`, `levinson_durbin_pacf`, `pacf_burg`, and qis `estimate_acf_from_paths` |
| `tf_arfima_fit` | `papers/.../estimate_arfima.py`: the Python calls an R script; this module estimates the model itself |
| `tf_special` | scipy `hyp2f1` (power series for \|z\| < 1), `lfilter([1], [1, -a])`, `brentq` |
| `tf_fft` | radix-2 FFT and linear convolution (replaces `scipy.fft`) |
| `tf_random` | MT19937 reproducing `numpy.random.RandomState` normals (copied from fstochvolmodels) |
| `tf_utils` | the pandas helpers: ffill, `to_returns`, rolling means, reindex-ffill row maps |

Python `None` arguments map to absent optional arguments. Where the Python default is not
`None`, a flag stands in for passing `None`:

- `no_signal_cap`, `no_weight_cap`, `no_warmup` in the system runners
- a covariance span `<= 0` in `cross_backtest_portfolio_covar_span`

## Validation

`python/make_data.py` writes a synthetic futures panel to `data/`: 8 instruments, 2005–2016, with
late starts and missing days, plus benchmarks and volume costs. The paper's futures data are
licensed and not distributed.

`python/ref_all.py` runs the original Python package (with qis and statsmodels) on that panel and
writes the reference values to `data/ref/`. The Fortran tests compare against them. Most agree to
1e-12 or better relative error, and all checks pass under `-fcheck=all`:

| test | checks |
|---|---|
| `test_analytics` | 27 (closed forms, skewness, Sharpe difference test) |
| `test_systems` | 70 (vols, signals, portfolio variance, 3 European, 2 American and 3 TSMOM backtests: navs, turnover, costs, weights, signals) |
| `test_processes` | 10 (seeded white-noise, AR, MA and ARFIMA paths match numba / numpy draws exactly; FFT) |
| `test_pacf` | 18 (all 8 pacf methods, confidence band, acf, Yule-Walker, Levinson-Durbin, Burg) |
| `test_arfima_fit` | 15 (autocovariances, exact likelihood, MLE, parameter recovery, Whittle) |
| `test_backtests` | 14 (span, ATR and TSMOM grids: net Sharpe, bear Sharpe, costs; covariance-span navs) |

There is no Python reference for the ARFIMA estimator, because the Python fits it in R. Its test
uses three independent checks instead:

- the likelihood, GLS mean and σ² match a brute-force Python Toeplitz computation
  (`scipy.linalg.solve_toeplitz`)
- the estimates match a scipy Nelder–Mead optimum of that likelihood to 1e-8
- the autocovariances match a numerical integral of the spectral density

## ARFIMA estimation

`fit_arfima(x, method='mle'|'whittle', include_ar=.true.)` returns the table of the R script, with
rows `phi(1)`, `d.f`, `Fitted mean` and columns `Estimate`, `Std. Error`, `Th. Std. Err.`,
`z-value`, `Pr(>|z|)`. It works as follows:

- **Autocovariances:** the Hosking ARFIMA(0,d,0) autocovariances convolved with the AR(1) kernel
  φ^|j|/(1−φ²).
- **Likelihood:** the Durbin–Levinson recursion gives the innovations of the series and of a
  constant. That profiles out the mean (GLS) and σ², leaving a 2-parameter Nelder–Mead problem.
- **Std. Error:** the numerical Hessian of the exact log likelihood in (φ, d, μ).
- **Th. Std. Err.:** the asymptotic information matrix of (φ, d), and σ²/(1′R⁻¹1) for the mean.

Exact MLE costs O(n²) per evaluation, about 0.2 s at n = 3000. The Whittle option uses the
periodogram (Bluestein FFT for any n) and is much faster on long series.

## Notes on the Python package found while translating

- **Inaccurate ACF for φ < 0:** `population_acf` (and `sharpe_arfima`, which uses it) evaluates
  the Sowell autocovariance with `scipy.special.hyp2f1`. For φ < 0, scipy loses accuracy in
  `hyp2f1(1, d−h, 1−d−h, φ)` at long lags. With φ = −0.6, d = −0.1, the Python ACF is 8–10 times
  too large at lags 49–50. Exact rational arithmetic confirms the error. The Fortran power series
  agrees with the exact values (`acf_exact_neg` in `test_analytics`).
- **Sowell constant only right as a ratio:** the `c0 * ratio1` constant in that Sowell form gives
  correct autocorrelations but not the autocovariance scale (for d = 0 it gives γ(0) = 1, not
  1/(1−φ²)). The package only uses the ratio, so its results are unaffected.
- **MA(q) dispatch fails:** `generate_paths(ProcessType.MA_Q, ...)` passes `drift=` to
  `simulate_ma_q_paths`, which has no such argument, so that branch raises a `TypeError`. The
  Fortran `generate_paths` passes the mean.
- **`ma_model` length:** `__ma_model` returns `n_points − q` values for MA order q > 0. The
  Fortran translation reproduces this.
- **Fixed annualization in the signal weights:** `run_european_tf_system` does not pass
  `annualization_factor` to `compute_tf_signal_weight`, so the per-instrument weights always use
  260. The translation keeps this.

## Differences from the Python

- **Benchmark dates:** the backtest grids take the benchmark on the dates of the system prices
  (forward filled). The Python joins them on the union of dates.
- **Correlation plot not ported:** `plot_returns_corr_matrix_time_series` in `joint_backtest` is
  not translated. The factsheet is written with fqis `generate_multi_asset_factsheet` (SVG).
- **Stable noise:** alpha-stable noise (`noise_alpha /= 2`) uses Chambers–Mallows–Stuck. It has the
  same distribution as scipy's `levy_stable` draws, but not the same draws.
- **Not translated:** the matplotlib figure scripts of `run_local/` and `papers/.../replication/`.
  Their computations are covered by the modules and examples above.

## Examples (`example/`)

- `quickstart`, `analytic_sharpe_vs_span`, `backtest_european_system`,
  `predict_sharpe_from_acf`: the four Python examples. The backtest examples use the synthetic
  panel in place of `universe.generate_synthetic_data`.
- `pacf_arfima`: PACF of simulated AR(1) and ARFIMA paths, and ARFIMA(1,d,0) fits of each
  instrument's volatility-normalized returns.
- `backtest_grids`: the joint backtest with factsheet, a European backtest plot, and heatmaps of
  the span and TSMOM grids (`run_local/backtests_run.py`).
