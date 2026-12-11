#!/usr/bin/env python3
"""
FEPO multi-year spatio-temporal shift (Iberian Peninsula, Planet4Health)
- Uses the metrics of fepo_spatiotemporal_shift_revised.py unchanged (density weighted centroid, northern front as a
  density weighted latitude quantile above the threshold, occupied area), for every yearly FEPO_<year>.nc in --indir.
- Yearly values per species: mean over the sampled days of the whole year and of the activity season (April-October).
- Per species and metric: Theil-Sen slope (per decade; for latitudes also in km per decade), Mann-Kendall test
  (Kendall's tau against the year) and the Pettitt change point, i.e. the most likely year from which the series
  shifted, with its p-value.
- Metrics of each year are cached in <outdir>/yearly/, so adding a year only computes that year.

Example:
python fepo_shift_multiyear.py \
  --indir /data/planet4health/fepo_output \
  --outdir /data/planet4health/fepo_shift_multiyear \
  --years 1999 2022 \
  --species sp_00 sp_01 sp_02 sp_03 \
  --thr 0.1 --front_q 0.95 --temporal_mode monthly_mid --mid_day 15 \
  --region_shp <hydrobasins_ip>/iberian_peninsula_hydrobasins.shp \
  --cache_mask <hydrobasins_ip>/roi_mask_iberia.nc
"""

from __future__ import annotations

import os
import sys
import argparse
import logging

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fepo_spatiotemporal_shift_revised as two_year  # noqa: E402  (same metrics as the two-year comparison)
from trendtest import theil_mk  # noqa: E402  (Theil-Sen and prewhitened Mann-Kendall)

log = logging.getLogger("fepo_shift_multiyear")
SPECIES = {"sp_00": "P. papatasi", "sp_01": "P. perniciosus", "sp_02": "P. sergenti", "sp_03": "P. tobbi"}
KM_PER_DEG_LAT = 111.2


def pettitt(x: np.ndarray) -> tuple[int, float]:
    """Pettitt (1979) change point: index of the last value before the change and the approximate p-value."""
    x = np.asarray(x, float); n = len(x)
    s = np.sign(x[:, None] - x[None, :])
    u = np.array([s[:k + 1, k + 1:].sum() for k in range(n - 1)])
    k = int(np.argmax(np.abs(u))); kmax = abs(u[k])
    p = min(1.0, 2.0 * np.exp(-6.0 * kmax ** 2 / (n ** 3 + n ** 2)))
    return k, p


def yearly_metrics(path: str, year: int, args, roi_mask) -> pd.DataFrame:
    """One row per species and season with the mean of the daily (or mid-month) metrics of that year."""
    cache = os.path.join(args.outdir, "yearly", f"metrics_{year}.csv")
    if os.path.exists(cache) and not args.overwrite:
        return pd.read_csv(cache)
    res = two_year.compute_metrics_for_file(
        path, args.species, thr=args.thr, front_q=args.front_q, chunks_time=31, time_name="date",
        temporal_mode=args.temporal_mode, mid_day=args.mid_day, region_shp=args.region_shp,
        roi_mask=roi_mask, cache_mask_path=args.cache_mask)
    rows = []
    for sp, m in res.items():
        df = m.to_dataframe().reset_index()
        df = df[df["mass"] > 0]
        for season, months in (("year", range(1, 13)), ("apr_oct", range(4, 11))):
            d = df[pd.to_datetime(df["date"]).dt.month.isin(months)]
            row = {"year": year, "species": sp, "season": season, "n_days": len(d)}
            for c in [c for c in df.columns if c not in ("date", "spatial_ref", "lat", "lon", "quantile")]:
                row[c] = float(d[c].mean()) if len(d) else np.nan
            rows.append(row)
    out = pd.DataFrame(rows)
    os.makedirs(os.path.dirname(cache), exist_ok=True)
    out.to_csv(cache, index=False)
    return out


def trends(all_years: pd.DataFrame) -> pd.DataFrame:
    metrics = [c for c in all_years.columns if c not in ("year", "species", "season", "n_days", "mass")]
    rows = []
    for (sp, season), g in all_years.groupby(["species", "season"]):
        g = g.sort_values("year")
        for m in metrics:
            d = g[["year", m]].dropna()
            if len(d) < 5:
                continue
            slope, lo, hi, p_mk, r1 = theil_mk(d["year"], d[m])
            tau = stats.kendalltau(d["year"], d[m]).statistic
            k, p_cp = pettitt(d[m].values)
            row = {"species": sp, "name": SPECIES.get(sp, sp), "season": season, "metric": m,
                   "years": f"{int(d.year.min())}-{int(d.year.max())}", "n": len(d),
                   "slope_per_decade": slope * 10, "slope_lo": lo * 10, "slope_hi": hi * 10,
                   "kendall_tau": tau, "p_mann_kendall": p_mk,
                   "change_point_year": int(d.year.values[k + 1]), "p_pettitt": p_cp,
                   "mean_before": d[m].values[:k + 1].mean(), "mean_after": d[m].values[k + 1:].mean()}
            if m.startswith("lat_"):
                row["km_per_decade"] = slope * 10 * KM_PER_DEG_LAT
            rows.append(row)
    cols = ["species", "name", "season", "metric", "years", "n", "slope_per_decade", "slope_lo", "slope_hi", "kendall_tau",
            "p_mann_kendall", "change_point_year", "p_pettitt", "mean_before", "mean_after", "km_per_decade"]
    return pd.DataFrame(rows, columns=cols)   # empty with these columns when there are fewer than 5 years


def plot(all_years: pd.DataFrame, tr: pd.DataFrame, outdir: str, season: str):
    metrics = [c for c in all_years.columns if c.startswith(("lat_centroid", "lat_front", "occupied_area", "lon_centroid"))]
    species = sorted(all_years.species.unique())
    fig, axes = plt.subplots(len(metrics), len(species), figsize=(3.6 * len(species), 2.6 * len(metrics)), sharex=True, squeeze=False)
    for j, sp in enumerate(species):
        g = all_years[(all_years.species == sp) & (all_years.season == season)].sort_values("year")
        for i, m in enumerate(metrics):
            ax = axes[i, j]
            ax.plot(g.year, g[m], "o-", ms=3, lw=1, color="0.25")
            t = tr[(tr.species == sp) & (tr.season == season) & (tr.metric == m)]
            if len(t):
                t = t.iloc[0]
                yy = g[m].median() + (g.year - g.year.median()) * t.slope_per_decade / 10
                ax.plot(g.year, yy, "-", color="tab:red", lw=1.2,
                        label=f"{t.slope_per_decade:+.3g}/decade (p={t.p_mann_kendall:.2f})")
                if t.p_pettitt < 0.05:
                    ax.axvline(t.change_point_year - 0.5, color="tab:blue", ls="--", lw=1,
                               label=f"change {t.change_point_year} (p={t.p_pettitt:.2f})")
                ax.legend(fontsize=6, loc="best")
            if i == 0: ax.set_title(SPECIES.get(sp, sp), fontsize=9, style="italic")
            if j == 0: ax.set_ylabel(m.replace("_", " "), fontsize=8)
            ax.tick_params(labelsize=7)
    fig.suptitle(f"FEPO Iberian Peninsula, yearly means ({'April-October' if season == 'apr_oct' else 'whole year'})", fontsize=10)
    fig.tight_layout()
    f = os.path.join(outdir, f"shift_multiyear_{season}.png"); fig.savefig(f, dpi=200); plt.close(fig)
    log.info(f"plot: {f}")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--indir", required=True, help="Folder with FEPO_<year>.nc")
    p.add_argument("--outdir", required=True)
    p.add_argument("--years", type=int, nargs=2, default=[1999, 2022])
    p.add_argument("--species", nargs="+", default=list(SPECIES))
    p.add_argument("--thr", type=float, default=0.1)
    p.add_argument("--front_q", type=float, default=0.95)
    p.add_argument("--temporal_mode", default="monthly_mid", help="daily | monthly_mid (as in the two-year script)")
    p.add_argument("--mid_day", type=int, default=15)
    p.add_argument("--region_shp", default=None)
    p.add_argument("--cache_mask", default=None, help="mask file; used alone if --region_shp is not given")
    p.add_argument("--overwrite", action="store_true", help="Recompute the yearly metrics")
    args = p.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    os.makedirs(args.outdir, exist_ok=True)

    years = [y for y in range(args.years[0], args.years[1] + 1) if os.path.exists(os.path.join(args.indir, f"FEPO_{y}.nc"))]
    missing = sorted(set(range(args.years[0], args.years[1] + 1)) - set(years))
    log.info(f"years found: {years[0] if years else '-'}..{years[-1] if years else '-'} ({len(years)}), missing: {missing}")
    roi = None
    if args.cache_mask and os.path.exists(args.cache_mask) and args.region_shp is None:
        import xarray as xr                                   # mask on the FEPO grid (data/static/roi_mask_iberia.nc)
        roi = xr.open_dataarray(args.cache_mask).load().astype(bool)
        log.info(f"ROI mask: {args.cache_mask}")
    tables = [yearly_metrics(os.path.join(args.indir, f"FEPO_{y}.nc"), y, args, roi) for y in years]
    all_years = pd.concat(tables, ignore_index=True)
    all_years.to_csv(os.path.join(args.outdir, "metrics_yearly.csv"), index=False)
    tr = trends(all_years)
    tr.to_csv(os.path.join(args.outdir, "trends.csv"), index=False)
    for season in ("year", "apr_oct"):
        plot(all_years, tr, args.outdir, season)
    with pd.option_context("display.width", 200, "display.max_columns", 20):
        cols = ["name", "season", "metric", "years", "slope_per_decade", "km_per_decade", "p_mann_kendall", "change_point_year", "p_pettitt"]
        print(tr[[c for c in cols if c in tr.columns]].round(4).to_string(index=False))


if __name__ == "__main__":
    main()
