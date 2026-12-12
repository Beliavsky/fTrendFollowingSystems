"""Synthetic futures panel for the tests and examples of the Fortran translation.

The futures data of the paper are licensed and not part of TrendFollowingSystems, so this
script writes a reproducible stand-in to data/:
  prices.csv        8 instruments, business days 2005-01-03 .. 2016-12-30, log-price paths
                    built from AR(1) / ARFIMA-like daily returns with drifts and different
                    volatilities; two instruments start late and one has missing days
  benchmarks.csv    an equity-like and a bond-like benchmark on the same dates
  volume_costs.csv  per-instrument costs per unit of turnover, varying slowly over time
Values are written with 17 significant digits so Python and Fortran read identical numbers.
"""
import os
import numpy as np
import pandas as pd

here = os.path.dirname(os.path.abspath(__file__))
out = os.path.join(here, '..', 'data')
os.makedirs(out, exist_ok=True)

rng = np.random.default_rng(20261212)
dates = pd.bdate_range('2005-01-03', '2016-12-30')
nt = len(dates)

# common factor (equity-like) and a bond-like factor
f_eq = rng.standard_normal(nt)
f_bd = rng.standard_normal(nt)


def frac_noise(d, n, rng):
    """approximate fractionally integrated noise by a truncated MA(inf) expansion"""
    m = 2000
    w = np.ones(m)
    for j in range(1, m):
        w[j] = w[j - 1] * (j - 1 + d) / j
    e = rng.standard_normal(n + m)
    x = np.convolve(e, w, mode='full')[m:m + n]
    return x / np.std(x)


specs = [  # name, annual vol, annual drift, ar1 phi, frac d, equity beta, bond beta
    ('ES1', 0.18, 0.06, -0.03, 0.00, 1.0, 0.0),
    ('TY1', 0.06, 0.02, 0.02, 0.05, -0.2, 1.0),
    ('CL1', 0.35, 0.00, 0.05, 0.08, 0.3, 0.0),
    ('GC1', 0.16, 0.03, 0.03, 0.06, 0.0, 0.2),
    ('EC1', 0.09, -0.01, 0.04, 0.04, 0.1, 0.1),
    ('NK1', 0.22, 0.04, 0.00, 0.03, 0.8, 0.0),
    ('C 1', 0.25, 0.00, 0.06, 0.10, 0.0, 0.0),
    ('ED1', 0.02, 0.005, 0.10, 0.12, -0.1, 0.6),
]
af = 260.0
prices = {}
for name, vol, drift, phi, d, beq, bbd in specs:
    idio = frac_noise(d, nt, rng) if d > 0 else rng.standard_normal(nt)
    z = np.zeros(nt)
    for t in range(nt):  # ar(1) on the idiosyncratic part
        z[t] = (phi * z[t - 1] if t > 0 else 0.0) + idio[t]
    z = z / np.std(z)
    raw = beq * f_eq + bbd * f_bd + z
    r = drift / af + vol / np.sqrt(af) * raw / np.std(raw)
    prices[name] = 100.0 * np.exp(np.cumsum(r))

prices = pd.DataFrame(prices, index=dates)
prices.iloc[:400, 6] = np.nan       # 'C 1' starts late
prices.iloc[:900, 7] = np.nan       # 'ED1' starts later
gaps = rng.choice(np.arange(1000, nt), size=25, replace=False)
prices.iloc[gaps, 3] = np.nan       # missing days in 'GC1'
prices.index.name = 'date'

bench = pd.DataFrame({
    'Equity': 100.0 * np.exp(np.cumsum(0.07 / af + 0.16 / np.sqrt(af) * f_eq)),
    'Bonds': 100.0 * np.exp(np.cumsum(0.03 / af + 0.05 / np.sqrt(af) * f_bd)),
}, index=dates)
bench.index.name = 'date'

base = np.array([0.0005, 0.0002, 0.0010, 0.0006, 0.0003, 0.0008, 0.0012, 0.0001])
season = 1.0 + 0.3 * np.sin(np.arange(nt)[:, None] * 2.0 * np.pi / 750.0 + np.arange(8)[None, :])
costs = pd.DataFrame(base[None, :] * season, index=dates, columns=prices.columns)
costs.index.name = 'date'

for df, name in [(prices, 'prices'), (bench, 'benchmarks'), (costs, 'volume_costs')]:
    df.to_csv(os.path.join(out, f'{name}.csv'), float_format='%.17g', date_format='%Y-%m-%d')
print(prices.shape, bench.shape, costs.shape)
