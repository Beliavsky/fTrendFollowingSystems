"""Reference values from the Python trendfollowing package (with qis and statsmodels) for the
Fortran tests. Each output goes to data/ref/<name>.txt as 'nrows ncols' followed by the rows
(1-d arrays are columns, scalars 1 x 1, NaN written as nan).

Run from the repository root:  python python/ref_all.py
The Python sources are taken from the local checkouts below.
"""
import os
import sys
import warnings

import numpy as np
import pandas as pd

warnings.filterwarnings('ignore')
sys.path.insert(0, r'c:\python3\code\public_domain\github\QuantInvestStrats\src')
sys.path.insert(0, r'c:\python3\code\public_domain\github\TrendFollowingSystems\src')

import qis  # noqa: E402
from statsmodels.tsa.stattools import pacf, acf, acovf, levinson_durbin, levinson_durbin_pacf  # noqa
from statsmodels.tsa.stattools import pacf_burg  # noqa: E402
from statsmodels.regression.linear_model import yule_walker  # noqa: E402

import trendfollowing.analytics.filters as fl  # noqa: E402
import trendfollowing.analytics.autocorrelation as ac  # noqa: E402
import trendfollowing.analytics.expected_return as er  # noqa: E402
import trendfollowing.analytics.sharpe as sh  # noqa: E402
import trendfollowing.analytics.skewness as sk  # noqa: E402
import trendfollowing.analytics.sharpe_test as st  # noqa: E402
import trendfollowing.conventions as cv  # noqa: E402
import trendfollowing.systems.backtest_utils as bu  # noqa: E402
import trendfollowing.systems.european as eu  # noqa: E402
import trendfollowing.systems.american as am  # noqa: E402
import trendfollowing.systems.tsmom as ts  # noqa: E402
import trendfollowing.processes.path_engine as pe  # noqa: E402
import trendfollowing.processes.arfima as arf  # noqa: E402
import trendfollowing.backtests as bt  # noqa: E402

here = os.path.dirname(os.path.abspath(__file__))
data = os.path.join(here, '..', 'data')
out = os.path.join(data, 'ref')
os.makedirs(out, exist_ok=True)


def w(name, a):
    a = np.asarray(a, dtype=float)
    if a.ndim == 0:
        a = a.reshape(1, 1)
    elif a.ndim == 1:
        a = a.reshape(-1, 1)
    with open(os.path.join(out, f'{name}.txt'), 'w') as f:
        f.write(f'{a.shape[0]} {a.shape[1]}\n')
        for row in a:
            f.write(' '.join('nan' if np.isnan(v) else ('inf' if v > 0 else '-inf')
                             if np.isinf(v) else '%.17g' % v for v in row) + '\n')


prices = pd.read_csv(os.path.join(data, 'prices.csv'), index_col=0, parse_dates=True)
bench = pd.read_csv(os.path.join(data, 'benchmarks.csv'), index_col=0, parse_dates=True)
costs = pd.read_csv(os.path.join(data, 'volume_costs.csv'), index_col=0, parse_dates=True)

# ------------------------------------------------------------------ analytics
spans = [5.0, 20.0, 63.0, 250.0]
w('span_to_nu', [fl.span_to_nu(s) for s in spans])
wts = []
for ls, ss in [(63, None), (250, None), (250, 20), (100, 10), (500, 50)]:
    wts.append(fl.compute_ewm_long_short_weights(ls, ss))
w('ls_weights', wts)

w('acf_wn', ac.population_acf(n_lags=10))
w('acf_ar1', ac.population_acf(n_lags=50, phi=0.3))
w('acf_d', ac.population_acf(n_lags=300, d=0.2))
w('acf_dneg', ac.population_acf(n_lags=300, d=-0.15))
w('acf_ar1d', ac.population_acf(n_lags=400, phi=0.4, d=0.15))
w('acf_ar1d_neg', ac.population_acf(n_lags=400, phi=-0.3, d=0.1))
w('acf_ar1d_hi', ac.population_acf(n_lags=200, phi=0.9, d=0.25))
w('psi_nu', [ac.compute_psi_nu(ac.population_acf(n_lags=400, phi=0.4, d=0.15), fl.span_to_nu(s))
             for s in spans])
w('power_ar1', ac.power_autocorr(delta=0.0, phi=0.5, n=20))
w('power_d', ac.power_autocorr(delta=0.2, n=150))
w('power_ar1d', ac.power_autocorr(delta=0.15, phi=0.3, n=150))
w('power_ar1d_neg', ac.power_autocorr(delta=-0.1, phi=-0.4, n=150))
w('ma_weights', ac.ma_weights(phi=0.3, d=0.1, n_lags=500))

rows = []
for ls, ss in [(250.0, None), (250.0, 20.0), (63.0, 10.0)]:
    rows.append([er.expected_pnl_white_noise(ls, ss, mean=0.05),
                 er.expected_pnl_ar1(0.05, ls, ss), er.expected_pnl_ar1(0.05, ls, ss, mean=0.02),
                 er.expected_pnl_ma1(0.1, ls, ss), er.expected_pnl_ma1(-0.1, ls, ss, mean=0.03),
                 er.expected_pnl_arfima(0.1, ls, ss), er.expected_pnl_arfima(0.1, ls, ss, phi=0.2),
                 er.expected_pnl_arfima(-0.1, ls, ss, phi=0.1, mean=0.02),
                 er.expected_turnover(ls, ss), er.expected_turnover(ls, ss, vol_target=0.1)])
w('expected_pnl', rows)

rho = ac.population_acf(n_lags=1000, phi=0.1, d=0.1)
rows = []
for ls, ss in [(250.0, None), (250.0, 20.0), (63.0, 10.0)]:
    m = sh.compute_signal_moments(rho, ls, ss)
    mf, vf = sh.compute_daily_moments(rho, ls, ss, mean=0.02, variance=1.1)
    rows.append([m.s_mean, m.s_var, m.s_cov, mf, vf,
                 sh.compute_annualised_sharpe(rho, ls, ss, sr_underlying=0.4, variance=0.9),
                 sh.expected_annual_return(rho, ls, ss, sr_underlying=0.3, vol_target=0.1)])
w('signal_moments', rows)
mw = ac.ma_weights(phi=0.2, d=0.05, n_lags=3000)
rho2 = ac.population_acf(n_lags=1000, phi=0.2, d=0.05)
w('kurtosis', [sh.compute_kurtosis_loading(mw, 250.0), sh.compute_kurtosis_loading(mw, 250.0, 20.0),
               sh.kurtosis_loading_ar1(0.3, 100.0),
               sh.compute_annualised_sharpe(rho2, 250.0, 20.0, sr_underlying=0.3, kappa=3.0,
                                            ma_weights=mw)])
w('sharpe_closed', [sh.sharpe_white_noise(250.0, sr_underlying=0.5),
                    sh.sharpe_white_noise(250.0, 20.0, sr_underlying=0.4),
                    sh.sharpe_white_noise_approx(250.0, 0.5),
                    sh.sharpe_ar1(0.05, 250.0), sh.sharpe_ar1(0.03, 250.0, 20.0, sr_underlying=0.3),
                    sh.sharpe_ar1_approx(0.05, 250.0),
                    sh.sharpe_arfima(0.1, long_span=250.0), sh.sharpe_arfima(0.1, phi=0.1, long_span=100.0,
                                                                            short_span=10.0)])
rr = np.log(prices).diff().iloc[1:, :3].to_numpy()
w('realized_sharpe', [sh.compute_realized_sharpe(rr[:, 0]), sh.compute_realized_sharpe(rr[:, 1], ddof=0),
                      *sh.compute_realized_sharpe(pd.DataFrame(np.log(prices).diff().to_numpy()), af=252.0)])
w('skewness', [*sk.skewness_white_noise(np.array([1.0, 2.0, 5.0, 20.0, 100.0]), 63.0),
               *sk.skewness_master_curve(np.array([0.5, 2.1491, 10.0])),
               sk.skewness_peak_horizon(63.0), sk.skewness_peak_horizon(250.0)])
nu = fl.span_to_nu(63.0)
wh = np.sqrt(1 - nu * nu) * nu ** np.arange(0, 200)
rs = nu ** np.arange(1, 201)
w('third_moment', [sk.aggregated_third_moment_white_noise(wh, rs, 1),
                   sk.aggregated_third_moment_white_noise(wh, rs, 30),
                   sk.aggregated_third_moment_white_noise(wh, rs, 500)])

# sharpe difference test on monthly returns of two instruments
mr = qis.to_returns(prices[['ES1', 'NK1']], freq='ME', is_log_returns=False).dropna()
w('sdt_returns', mr.to_numpy())
r1 = st.sharpe_difference_test(mr['ES1'], mr['NK1'])
r2 = st.sharpe_difference_test(mr['ES1'], mr['NK1'], n_lags=2, af=12.0)
saved = qis.sharpe_difference_test
qis.sharpe_difference_test = None
r3 = st.sharpe_difference_test(mr['ES1'], mr['NK1'])
r4 = st.sharpe_difference_test(mr['ES1'], mr['NK1'], n_lags=3)
qis.sharpe_difference_test = saved
w('sdt', [list(r[:8]) for r in (r1, r2, r3, r4)])

w('daily_vol', cv.compute_daily_annualised_vol(prices).to_numpy())

# ------------------------------------------------------------------ backtest utils
r_log = qis.to_returns(prices, is_log_returns=True, is_first_zero=False).to_numpy()
w('returns_log', r_log)
w('vol_lag', bu.compute_vol(r_log, vol_span=33.0, is_lag1=True))
w('vol_nolag', bu.compute_vol(r_log, vol_span=20.0, is_lag1=False))
w('vol_norm_returns', bu.compute_vol_norm_returns(r_log, vol_span=33.0))
vtw, vv = bu.compute_vol_target_weight(r_log, vol_span=33, vol_target=0.1)
w('vol_target_weight', vtw)
wsig = eu.compute_tf_signal(r_log, long_span=63.0, short_span=None, vol_span=33.0)
w('tf_signal_single', wsig)
w('tf_signal_ls', eu.compute_tf_signal(r_log, long_span=250.0, short_span=20, vol_span=33.0))
w('pvar', bu._compute_causal_portfolio_var(r_log, np.nan_to_num(wsig, nan=0.0) * 0.1, 60.0))
w('pvar_zero_seed', bu._compute_portfolio_var_zero_seed(r_log, wsig * 0.1, 60.0))
tp, pa, va, sa = bu.compute_path_stats(r_log)
w('path_stats', np.column_stack([tp, pa, va, sa]))
pnl, wgt, vls = eu.compute_tf_strat_pnl(r_log, long_span=100.0, short_span=20.0, vol_span=33)
w('strat_pnl', pnl)


def dump(prefix, o, signals=True):
    w(f'{prefix}_pnl', o.portfolio_pnl.to_numpy())
    w(f'{prefix}_pnl_net', o.portfolio_pnl_net.to_numpy())
    w(f'{prefix}_turnover', o.portfolio_turnover.to_numpy())
    w(f'{prefix}_vol_turnover', o.portfolio_vol_turnover.to_numpy())
    w(f'{prefix}_cost', o.portfolio_cost.to_numpy())
    w(f'{prefix}_inst_pnl_net', o.instrument_pnl_net.to_numpy())
    w(f'{prefix}_weights', o.weights.to_numpy())
    if signals and o.signals is not None:
        w(f'{prefix}_signals', o.signals.to_numpy())


# ------------------------------------------------------------------ systems
dump('eu1', eu.run_european_tf_system(prices))
dump('eu2', eu.run_european_tf_system(prices, long_span=250, short_span=20, vol_span=33,
                                      vol_target=0.05, portfolio_covar_span=100,
                                      volume_costs=costs))
dump('eu3', eu.run_european_tf_system(prices, long_span=63, signal_cap=None, weight_cap=None,
                                      warmup_period=None, volume_costs=0.001))
dump('am1', am.run_american_system(prices))
dump('am2', am.run_american_system(prices, long_span=100, short_span=10, risk_multiplier=0.0004,
                                   stop_loss_atr_multiplier=3.0, signal_atr_multiplier=1.0,
                                   portfolio_covar_span=60.0, volume_costs=costs, warmup_period=100))
dump('ts1', ts.run_tsmom_system(prices))
dump('ts2', ts.run_tsmom_system(prices, num_ra_returns=22, num_periods=12, vol_span=31,
                                vol_target=0.05, portfolio_covar_span=250, volume_costs=costs))
dump('ts3', ts.run_tsmom_system(prices, num_ra_returns=1, num_periods=5, warmup_period=None))

# ------------------------------------------------------------------ processes
pe.set_seed(7)
w('paths_wn', pe.simulate_white_noise_paths(n_path=3, m_times=50, mean=0.1, noise_std=2.0, dt=0.5))
pe.set_seed(8)
w('paths_ar', pe.simulate_ar_p_paths(phi=np.array([0.5, -0.2]), n_path=4, m_times=60, mean=0.05,
                                     noise_std=1.5))
pe.set_seed(9)
w('paths_ma', pe.simulate_ma_q_paths(phi=np.array([0.4, 0.1, -0.3]), x0=np.array([1.0, 2.0, 3.0]),
                                     n_path=2, m_times=40))
pe.set_seed(10)
w('paths_gen_ar', pe.generate_paths(process_type=pe.ProcessType.AR_P, phi=np.array([0.3]),
                                    n_path=3, m_times=30))
np.random.seed(11)
w('paths_arfima', pe.simulate_arfima_paths(ar_params=[0.2], d=0.2, n_path=2, m_times=300,
                                           mean=0.01, noise_std=1.2))
np.random.seed(12)
w('arfima_ma', arf.arfima(ar_params=[0.3, -0.1], d=-0.2, ma_params=[0.5, 0.2], n_points=200,
                          warmup=100))
x = np.sin(np.arange(37) * 0.7) + 0.1 * np.arange(37)
w('frac_diff_x', x)
w('frac_diff', arf._arfima__frac_diff(x, 0.3) if hasattr(arf, '_arfima__frac_diff')
  else getattr(arf, '__frac_diff')(x, 0.3))

# ------------------------------------------------------------------ pacf
y = np.log(prices['CL1']).diff().dropna().to_numpy()[:1500]
w('pacf_x', y)
for m in ['ywadjusted', 'ywmle', 'ols', 'ols-inefficient', 'ols-adjusted', 'ldadjusted', 'ldbiased',
          'burg']:
    w(f'pacf_{m}', pacf(y, nlags=15, method=m))
w('pacf_default', pacf(y))
pv, ci = pacf(y, nlags=10, alpha=0.05)
w('pacf_ci', ci)
w('acf_x', acf(y, nlags=20))
w('acovf_adj', acovf(y, adjusted=True)[:30])
rho_yw, sig_yw = yule_walker(y, order=4, method='mle', result_object=False)
w('yule_walker', np.append(rho_yw, sig_yw))
ld = levinson_durbin(acovf(y, adjusted=False)[:9], nlags=8, isacov=True)
w('ld_arcoefs', np.append(ld[1], ld[0]))
pb = pacf_burg(y, nlags=8)
w('burg_sigma2', pb.sigma2)
ldp = levinson_durbin_pacf(np.array([1.0, 0.5, -0.2, 0.1, 0.05]))
w('ldp_arcoefs', ldp[0])
w('ldp_acf', ldp[1])
paths = pe.generate_paths(process_type=pe.ProcessType.WHITE_NOISE, n_path=5, m_times=200)
pe.set_seed(13)
paths = pe.simulate_ar_p_paths(phi=np.array([0.4]), n_path=5, m_times=300)
w('pacf_paths', paths)
acfs, m_acf, std_acf = qis.estimate_acf_from_paths(paths=paths, nlags=10, is_pacf=True)
w('pacf_paths_out', np.column_stack([acfs.to_numpy(), m_acf.to_numpy(), std_acf.to_numpy()]))

# ------------------------------------------------------------------ arfima likelihood (python)
from scipy.linalg import solve_toeplitz  # noqa: E402
from scipy.optimize import minimize  # noqa: E402
from scipy.special import gamma as sg  # noqa: E402


def gamma_spectral(phi, d, h):
    """autocovariance at lag h of arfima(1,d,0) with unit innovation variance by integrating the
    spectral density: (1/pi) int_0^pi (4 sin^2(l/2))^-d cos(h l) / (1 - 2 phi cos l + phi^2) dl,
    the l^-2d endpoint singularity handled by quad's algebraic weight"""
    from scipy.integrate import quad

    def g(lam):
        r = (2.0 * np.sin(lam / 2.0) / lam) ** 2 if lam > 0 else 1.0
        return r ** (-d) * np.cos(h * lam) / (1.0 - 2.0 * phi * np.cos(lam) + phi * phi) / np.pi
    return quad(g, 0.0, np.pi, weight='alg', wvar=(-2.0 * d, 0.0), limit=500,
                epsabs=1e-15, epsrel=1e-13)[0]


def hyp2f1_series(a, b, c, z):
    """plain power series of 2F1 for |z| < 1 (scipy.special.hyp2f1 loses accuracy for
    hyp2f1(1, d-h, 1-d-h, phi) with phi < 0 and long lags h)"""
    s, t, k = 1.0, 1.0, 0
    while True:
        t *= (a + k) * (b + k) / ((c + k) * (k + 1)) * z
        s += t
        k += 1
        if abs(t) < 1e-18 * abs(s) and abs((a + k) * (b + k) / ((c + k) * (k + 1)) * z) < 1:
            return s


def acvf(phi, d, n):
    """gamma(0) from the spectral integral times the trendfollowing population acf, evaluated with
    the power-series hyp2f1"""
    saved = ac.hyp2f1
    ac.hyp2f1 = hyp2f1_series
    try:
        return gamma_spectral(phi, d, 0) * ac.population_acf(n_lags=n - 1, phi=phi, d=d)
    finally:
        ac.hyp2f1 = saved


def acvf_exact(phi, d, lags):
    """autocorrelations of arfima(1,d,0) at the given lags in exact rational arithmetic (the Sowell
    ratio form of population_acf with 2F1 summed as fractions)"""
    from fractions import Fraction as Fr
    d, phi = Fr(d).limit_denominator(10 ** 6), Fr(phi).limit_denominator(10 ** 6)

    def hyp(b, c, terms=700):
        s = t = Fr(1)
        for k in range(terms):
            t = t * (1 + k) * (b + k) / ((c + k) * (k + 1)) * phi
            s += t
        return s

    def unscaled(h):
        r = Fr(1)
        for k in range(1, h + 1):
            r = r * (k - 1 + d) / (k - d)
        return r * (hyp(d + h, 1 - d + h) + hyp(d - h, 1 - d - h) - 1)
    g0 = unscaled(0)
    return [float(unscaled(h) / g0) for h in lags]


def loglik(x, phi, d):
    n = len(x)
    g = acvf(phi, d, n)
    ones = np.ones(n)
    gi1 = solve_toeplitz(g, ones)
    gix = solve_toeplitz(g, x)
    mu = gi1 @ x / (gi1 @ ones)
    e = x - mu
    s = e @ solve_toeplitz(g, e)
    from numpy.linalg import slogdet
    from scipy.linalg import toeplitz
    logdet = slogdet(toeplitz(g))[1]
    s2 = s / n
    return -0.5 * n * (np.log(2 * np.pi) + 1 + np.log(s2)) - 0.5 * logdet, mu, s2, gix


np.random.seed(21)
xs = 0.3 + pe.simulate_arfima_paths(ar_params=[0.3], d=0.2, n_path=1, m_times=600)[:, 0]
w('arfima_fit_x', xs)
grid = [(0.3, 0.2), (0.0, 0.1), (-0.4, -0.2), (0.7, 0.05)]
w('arfima_loglik', [[p, d, *loglik(xs, p, d)[:3]] for p, d in grid])
w('arfima_acvf', np.column_stack([acvf(0.3, 0.2, 50), acvf(-0.6, -0.1, 50), acvf(0.0, 0.3, 50)]))
w('acf_exact_neg', acvf_exact(-0.6, -0.1, [1, 20, 49, 50]))
w('acf_scipy_neg', ac.population_acf(n_lags=50, phi=-0.6, d=-0.1)[[1, 20, 49, 50]])
w('arfima_acvf_spectral', [[gamma_spectral(p, d, h) for p, d in [(0.3, 0.2), (-0.6, -0.1), (0.0, 0.3)]]
                           for h in (0, 1, 5, 20)])
res = minimize(lambda z: -loglik(xs, 0.9999 * np.tanh(z[1]), 0.4999 * np.tanh(z[0]))[0],
               x0=[0.2, 0.2], method='Nelder-Mead', options={'xatol': 1e-9, 'fatol': 1e-12,
                                                             'maxiter': 4000})
p_hat, d_hat = 0.9999 * np.tanh(res.x[1]), 0.4999 * np.tanh(res.x[0])
ll_hat, mu_hat, s2_hat, _ = loglik(xs, p_hat, d_hat)
w('arfima_mle', [p_hat, d_hat, mu_hat, s2_hat, ll_hat])

# ------------------------------------------------------------------ backtest grids
g = bt.backtest_span_grid(prices, costs, bench, long_spans=(50, 100, 250), short_spans=(10, 20, 75))
w('grid_eu_net', g[0].to_numpy())
w('grid_eu_bear', g[1].to_numpy())
w('grid_eu_costs', g[2].to_numpy())
g = bt.backtest_span_grid(prices, costs, bench, tf_strategy=bt.TFstrategy.AMERICAN,
                          long_spans=(100, 250), short_spans=(20, 50))
w('grid_am_net', g[0].to_numpy())
w('grid_am_bear', g[1].to_numpy())
w('grid_am_costs', g[2].to_numpy())
g = bt.backtest_american_atr_multiplies_grid(prices, costs, bench,
                                             stop_loss_atr_multipliers=[2.0, 5.0],
                                             signal_atr_multipliers=[1.0, 3.0, 5.0])
w('grid_atr_net', g[0].to_numpy())
w('grid_atr_bear', g[1].to_numpy())
w('grid_atr_costs', g[2].to_numpy())
g = bt.backtest_tsmom_grid(prices, costs, bench, num_ra_returnss=[5, 22], num_periodss=[3, 12])
w('grid_ts_net', g[0].to_numpy())
w('grid_ts_bear', g[1].to_numpy())
w('grid_ts_costs', g[2].to_numpy())
c = bt.cross_backtest_portfolio_covar_span(prices, portfolio_covar_spans=(None, 60, 260))
w('cross_eu', c.to_numpy())
c = bt.cross_backtest_portfolio_covar_span(prices, portfolio_covar_spans=(None, 90),
                                           tf_strategy=bt.TFstrategy.TSMOM)
w('cross_ts', c.to_numpy())
print('reference files written to', os.path.abspath(out))
