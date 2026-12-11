#!/usr/bin/env python3
"""Theil-Sen trend (m per decade) and prewhitened Mann-Kendall p (trendtest.theil_mk) of the density-weighted mean
elevation per species (April-October, diag_yearly.csv of fepo_diagnostics.py), with the Pettitt change point (first year
after the change and p, as in fepo_shift_multiyear.py), for Table 1 of the manuscript.
Output: <diag>/elevation_trend.csv.
Usage: python fepo_elevation_trend.py --diag /data/planet4health/fepo_diagnostics_thr1"""
import os
import sys
import argparse
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from trendtest import theil_mk  # noqa: E402


def pettitt(x):
    """Pettitt (1979) change point: index of the last value before the change and the approximate p-value."""
    x = np.asarray(x, float); n = len(x)
    s = np.sign(x[:, None] - x[None, :])
    u = np.array([s[:k + 1, k + 1:].sum() for k in range(n - 1)])
    k = int(np.argmax(np.abs(u)))
    return k, min(1.0, 2.0 * np.exp(-6.0 * abs(u[k]) ** 2 / (n ** 3 + n ** 2)))


p = argparse.ArgumentParser(description=__doc__); p.add_argument("--diag", required=True); a = p.parse_args()
t = pd.read_csv(os.path.join(a.diag, "diag_yearly.csv"))
rows = []
for sp, g in t[t.species.isin(["sp_00", "sp_01", "sp_02"])].groupby("species"):
    g = g.sort_values("year")
    s, lo, hi, pv, r1 = theil_mk(g.year.values, g.elev_weighted_m.values)
    k, pcp = pettitt(g.elev_weighted_m.values)
    rows.append({"species": sp, "years": len(g), "mean_m": g.elev_weighted_m.mean(), "slope_m_per_decade": s * 10,
                 "lo": lo * 10, "hi": hi * 10, "p_mann_kendall": pv, "r1": r1,
                 "change_point_year": int(g.year.values[k + 1]), "p_pettitt": pcp})
    print(f"{sp}: elevation {g.elev_weighted_m.mean():.0f} m, trend {s * 10:+.1f} m per decade, Mann-Kendall p {pv:.2f}, years {len(g)}, "
          f"Pettitt {g.year.values[k + 1]} p {pcp:.2f}")
pd.DataFrame(rows).to_csv(os.path.join(a.diag, "elevation_trend.csv"), index=False)
