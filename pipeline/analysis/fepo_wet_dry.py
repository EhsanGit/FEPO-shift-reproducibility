#!/usr/bin/env python3
"""
Wet and dry years and the sensitivity of the trends to single years.
1. Per year with FEPO output: April-October precipitation sum, soil water of layer 2 (5-15 cm) and mean temperature,
   averaged over the land cells of the peninsula (clim_<year>.nc of fepo_climate_drivers.py), and the mean April-October
   log density per species over the peninsula and three latitude zones (south of 38 N, 38-40.5 N, north of 40.5 N).
   The years in the wettest and driest third of the soil water are the wet and dry years; the output gives the mean
   density anomaly of each zone in wet and dry years.
2. Leave-one-year-out (jackknife) Theil-Sen trends of the northern front and the centroid (metrics_yearly.csv,
   April-October): range of the slopes and of the prewhitened Mann-Kendall p-values, and the year whose removal changes
   the slope most.
Output in --outdir: wet_dry_years.csv, wet_dry_density.csv (only with --clim), jackknife_trends.csv.
Usage: python fepo_wet_dry.py --clim /data/planet4health/fepo_climate_drivers/yearly \
    --diag /data/planet4health/fepo_diagnostics_thr1 --metrics /data/planet4health/fepo_shift_multiyear_thr1/metrics_yearly.csv \
    --outdir /data/planet4health/fepo_wet_dry
"""
import os, sys, glob, argparse
import numpy as np, pandas as pd, xarray as xr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from trendtest import theil_mk  # noqa: E402
from fepo_climate_drivers import UNSCALE  # noqa: E402

SP = {"sp_00": "P. papatasi", "sp_01": "P. perniciosus", "sp_02": "P. sergenti"}
p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("--clim", default=None, help="clim_<year>.nc of fepo_climate_drivers.py; without it only part 2"); p.add_argument("--diag", required=True); p.add_argument("--metrics", required=True)
p.add_argument("--outdir", required=True)
a = p.parse_args(); os.makedirs(a.outdir, exist_ok=True)
if a.clim:
    cy = {int(os.path.basename(f)[5:9]): f for f in glob.glob(os.path.join(a.clim, "clim_*.nc"))}
    dy = {int(os.path.basename(f)[5:9]): f for f in glob.glob(os.path.join(a.diag, "yearly", "diag_*.nc"))}
    years = sorted(set(cy) & set(dy))
    d0 = xr.open_dataset(dy[years[0]])
    land = d0["sp_01_mean_apr_oct"].notnull()
    lat2 = xr.broadcast(land.lat, land.lon)[0]
    zones = {"peninsula": land, "south": land & (lat2 < 38), "centre": land & (lat2 >= 38) & (lat2 < 40.5), "north": land & (lat2 >= 40.5)}
    rows = []
    for y in years:
        C = xr.open_dataset(cy[y]); D = xr.open_dataset(dy[y])
        r = {"year": y, "pre_mm": float(C["pre"].where(land.values).mean()) * UNSCALE["pre"],
             "swc2_mm": float(C["SWC_L02"].where(land.values).mean()) * UNSCALE["SWC_L02"],
             "tavg_C": float(C["tavg"].where(land.values).mean()) * UNSCALE["tavg"] - 40.0}
        for sp in SP:
            v = D[f"{sp}_mean_apr_oct"]
            for z, m in zones.items():
                r[f"{sp}_{z}"] = float(v.where(m.values & (v > 0)).mean())
        rows.append(r)
    Y = pd.DataFrame(rows)
    q1, q2 = Y.swc2_mm.quantile([1 / 3, 2 / 3])
    Y["class"] = np.where(Y.swc2_mm >= q2, "wet", np.where(Y.swc2_mm <= q1, "dry", "normal"))
    for v in ["pre_mm", "swc2_mm", "tavg_C"]:
        Y[v + "_anom"] = Y[v] - Y[v].mean()
    Y.to_csv(os.path.join(a.outdir, "wet_dry_years.csv"), index=False)
    out = []
    for sp, name in SP.items():
        for z in zones:
            c = f"{sp}_{z}"; an = Y[c] - Y[c].mean()
            out.append({"species": sp, "name": name, "zone": z, "wet": an[Y["class"] == "wet"].mean(),
                        "dry": an[Y["class"] == "dry"].mean(), "r_swc2": np.corrcoef(Y[c], Y.swc2_mm)[0, 1],
                        "r_tavg": np.corrcoef(Y[c], Y.tavg_C)[0, 1]})
    W = pd.DataFrame(out); W.to_csv(os.path.join(a.outdir, "wet_dry_density.csv"), index=False)
M = pd.read_csv(a.metrics); M = M[M.season == "apr_oct"]
jk = []
for sp in SP:
    g = M[M.species == sp].sort_values("year")
    for met in ["lat_front_q95", "lat_centroid"]:
        x, v = g.year.values, g[met].values
        s0, _, _, p0, _ = theil_mk(x, v)
        sl, pv = [], []
        for i in range(len(x)):
            s, _, _, pp, _ = theil_mk(np.delete(x, i), np.delete(v, i)); sl.append(s); pv.append(pp)
        sl, pv = np.array(sl) * 10 * 111.2, np.array(pv); k = int(np.argmax(np.abs(sl - s0 * 1112)))
        jk.append({"species": sp, "metric": met, "slope_all": s0 * 1112, "p_all": p0, "slope_min": sl.min(),
                   "slope_max": sl.max(), "p_max": pv.max(), "n_p05": int((pv < 0.05).sum()), "n": len(x),
                   "most_influential_year": int(x[k]), "slope_without_it": sl[k]})
J = pd.DataFrame(jk); J.to_csv(os.path.join(a.outdir, "jackknife_trends.csv"), index=False)
pd.set_option("display.width", 220)
if a.clim:
    print(Y[["year", "pre_mm", "swc2_mm", "tavg_C", "class"]].round(1).to_string(index=False))
    print(W.round(3).to_string(index=False))
print(J.round(3).to_string(index=False))
