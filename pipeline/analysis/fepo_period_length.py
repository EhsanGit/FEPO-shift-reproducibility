#!/usr/bin/env python3
"""
Sensitivity of the early-to-late change to the length of the two periods.
For n = 3, 5, 7 and 10 years, the early period is the first n and the late period the last n years of the series
(1999-2022). Per species and cell of the range, the change is the difference of the mean April-October log density of
the two periods (as fepo_hotspot_clusters.py). For each n the output gives
- the median absolute change and the median standard error of the difference of two n-year means, from the
  interannual standard deviation of each cell (SE = sd * sqrt(2 / n)), and the median ratio of the two,
- the share of cells with a significant difference (Welch t-test, p < 0.05),
- the agreement with the reference length (7 years): Pearson r of the change maps, the share of cells with the same
  sign, and r and sign agreement of the latitudinal profiles (bands of 0.5 deg with at least 50 cells).
Output in --outdir: period_length.csv.
Usage: python fepo_period_length.py --diag /data/planet4health/fepo_diagnostics_thr1 \
    --outdir /data/planet4health/fepo_period_length
"""
import os, glob, argparse
import numpy as np, pandas as pd, xarray as xr
from scipy import stats

SP = {"sp_00": "P. papatasi", "sp_01": "P. perniciosus", "sp_02": "P. sergenti"}
p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("--diag", required=True); p.add_argument("--outdir", required=True)
p.add_argument("--lengths", type=int, nargs="+", default=[3, 5, 7, 10]); p.add_argument("--ref", type=int, default=7)
p.add_argument("--band", type=float, default=0.5)
a = p.parse_args(); os.makedirs(a.outdir, exist_ok=True)
files = sorted(glob.glob(os.path.join(a.diag, "yearly", "diag_*.nc")))
years = np.array([int(os.path.basename(f)[5:9]) for f in files])
ref = xr.open_dataset(files[0]); lat = ref.lat.values
lat2 = np.broadcast_to(lat[:, None], (lat.size, ref.lon.size))
bands = np.arange(np.floor(lat.min() / a.band) * a.band, lat.max() + a.band, a.band)
rows = []
for sp, name in SP.items():
    D = np.stack([xr.open_dataset(f)[f"{sp}_mean_apr_oct"].values for f in files])   # (year, lat, lon)
    with np.errstate(invalid="ignore"):
        rng = np.nanmax(np.where(np.isnan(D), -np.inf, D), 0) > 0                     # range of the species
    X, L = D[:, rng], lat2[rng]
    sd = np.nanstd(X, 0, ddof=1)
    res = {}
    for n in a.lengths:
        e, l = years < years.min() + n, years > years.max() - n
        ch = np.nanmean(X[l], 0) - np.nanmean(X[e], 0)
        pv = stats.ttest_ind(X[l], X[e], axis=0, equal_var=False).pvalue
        prof = np.array([np.nanmean(ch[(L >= b) & (L < b + a.band)]) if ((L >= b) & (L < b + a.band)).sum() >= 50 else np.nan
                         for b in bands])
        se = sd * np.sqrt(2.0 / n)
        res[n] = (ch, prof)
        rows.append({"species": name, "years": n, "early": f"{years.min()}-{years.min() + n - 1}",
                     "late": f"{years.max() - n + 1}-{years.max()}", "median_abs_change": np.nanmedian(np.abs(ch)),
                     "median_se": np.nanmedian(se), "median_ratio": np.nanmedian(np.abs(ch) / se),
                     "share_p05": np.nanmean(pv < 0.05)})
    c0, p0 = res[a.ref]
    for r in rows:
        if r["species"] != name:
            continue
        cn, pn = res[r["years"]]
        ok, okp = np.isfinite(c0) & np.isfinite(cn), np.isfinite(p0) & np.isfinite(pn)
        r.update({"map_r": np.corrcoef(c0[ok], cn[ok])[0, 1], "map_same_sign": np.mean(np.sign(c0[ok]) == np.sign(cn[ok])),
                  "profile_r": np.corrcoef(p0[okp], pn[okp])[0, 1],
                  "profile_same_sign": np.mean(np.sign(p0[okp]) == np.sign(pn[okp]))})
out = pd.DataFrame(rows)
out.to_csv(os.path.join(a.outdir, "period_length.csv"), index=False)
print(out.round(3).to_string(index=False))
