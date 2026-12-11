#!/usr/bin/env python3
"""
Sensitivity of the results to the density threshold and to the definition of the hotspots (appendix of the manuscript).
1. Threshold: trends of the northern front and of the occupied area for each threshold (trends.csv of
   fepo_shift_multiyear.py in <multiyear>_thr<thr>); the centroid does not depend on the threshold.
2. Hotspots: for each definition (folder <hot>/top<top>_p<persist> with the output of fepo_hotspot_clusters.py and
   fepo_cluster_shift.py, and the main definition in --main_clusters): number of clusters, clusters whose centroid moved
   significantly north or south (p < 0.05), the trend of the northernmost cluster and the mean centroid trend of the
   south-eastern clusters (east of 3.5 W and south of 38.5 N).
Outputs in <outdir>: sensitivity_threshold.csv, sensitivity_hotspots.csv.
Usage:
python fepo_sensitivity.py --multiyear /data/planet4health/fepo_shift_multiyear --thresholds 0.5 1 2 \
  --hot /data/planet4health/fepo_sensitivity --main_clusters /data/planet4health/fepo_hotspot_clusters \
  --outdir /data/planet4health/fepo_sensitivity
"""
import os
import glob
import argparse
import pandas as pd

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("--multiyear", required=True); p.add_argument("--thresholds", nargs="+", default=["0.5", "1", "2"])
p.add_argument("--hot", required=True); p.add_argument("--main_clusters", required=True); p.add_argument("--outdir", required=True)
a = p.parse_args()
os.makedirs(a.outdir, exist_ok=True)
pd.set_option("display.width", 220)
SP = {"sp_00": "P. papatasi", "sp_01": "P. perniciosus", "sp_02": "P. sergenti"}

rows = []
for thr in a.thresholds:
    f = f"{a.multiyear}_thr{thr}/trends.csv"
    if not os.path.exists(f):
        print("missing", f); continue
    t = pd.read_csv(f); t = t[(t.season == "apr_oct") & t.species.isin(SP)]
    for sp, g in t.groupby("species"):
        fr = g[g.metric == "lat_front_q95"].iloc[0]; ar = g[g.metric.str.startswith("occupied_area")].iloc[0]
        rows.append({"threshold": float(thr), "species": sp, "years": fr.n, "front_km_decade": fr.km_per_decade,
                     "front_p": fr.p_mann_kendall, "area_pct_decade": ar.slope_per_decade / ar.mean_before * 100,
                     "area_p": ar.p_mann_kendall, "area_mean_km2": (ar.mean_before + ar.mean_after) / 2})
T = pd.DataFrame(rows); T.to_csv(os.path.join(a.outdir, "sensitivity_threshold.csv"), index=False)
print("threshold:"); print(T.round(3).to_string(index=False))

variants = [("top0.1_p0.5", a.main_clusters)] + [(os.path.basename(d), d) for d in sorted(glob.glob(os.path.join(a.hot, "top*_p*")))]
rows = []
for name, d in variants:
    f = os.path.join(d, "cluster_shift_trends.csv")
    if not os.path.exists(f):
        print("missing", f); continue
    s = pd.read_csv(f); s = s[s.period == "all"]
    top, per = name[3:].split("_p")
    for sp, g in s.groupby("species"):
        n = g.loc[g.zone_lat.idxmax()]
        se = g[(g.zone_lon > -3.5) & (g.zone_lat < 38.5)]
        rows.append({"top": float(top), "persist": float(per), "species": sp, "clusters": len(g),
                     "north_p05": int(((g.lat_c_p < 0.05) & (g.lat_c_trend > 0)).sum()),
                     "south_p05": int(((g.lat_c_p < 0.05) & (g.lat_c_trend < 0)).sum()),
                     "northernmost_lat": n.zone_lat, "northernmost_km_decade": n.lat_c_trend, "northernmost_p": n.lat_c_p,
                     "se_clusters": len(se), "se_mean_km_decade": se.lat_c_trend.mean() if len(se) else float("nan")})
H = pd.DataFrame(rows); H.to_csv(os.path.join(a.outdir, "sensitivity_hotspots.csv"), index=False)
print("\nhotspot definition:"); print(H.round(3).to_string(index=False))
