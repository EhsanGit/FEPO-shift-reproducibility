"""
Trend test used by all FEPO shift scripts, so that every trend in the manuscript is computed in the same way.
- theil_mk(t, y): Theil-Sen slope (Sen 1968) with its 95 % confidence interval, and the Mann-Kendall p-value after
  trend-free prewhitening (Yue et al. 2002): the series is detrended with the Theil-Sen slope, the lag-one
  autocorrelation r1 of the residuals is removed if it is significant (|r1| > 1.96 / sqrt(n)), the trend is added
  back and the Kendall test is applied to the result. Returns slope, lo, hi (per unit of t), p and r1.
- bh(p): Benjamini-Hochberg (1995) q-values of a family of p-values (NaN kept).
"""
from __future__ import annotations

import numpy as np
from scipy import stats


def theil_mk(t, y):
    t, y = np.asarray(t, float), np.asarray(y, float)
    ok = np.isfinite(t) & np.isfinite(y)
    t, y = t[ok], y[ok]
    o = np.argsort(t); t, y = t[o], y[o]
    n = len(y)
    if n < 5 or np.nanstd(y) == 0:
        return np.nan if n < 5 else 0.0, np.nan, np.nan, np.nan if n < 5 else 1.0, np.nan
    slope, _, lo, hi = stats.theilslopes(y, t)
    e = y - slope * t
    r1 = np.corrcoef(e[:-1], e[1:])[0, 1] if np.std(e) > 0 else 0.0
    if np.isfinite(r1) and abs(r1) > 1.96 / np.sqrt(n):
        y2, t2 = e[1:] - r1 * e[:-1] + slope * t[1:], t[1:]
    else:
        y2, t2 = y, t
    p = stats.kendalltau(t2, y2).pvalue
    return slope, lo, hi, (1.0 if not np.isfinite(p) else p), r1


def bh(p):
    p = np.asarray(p, float)
    q = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    if ok.sum():
        q[ok] = stats.false_discovery_control(p[ok], method="bh")
    return q
