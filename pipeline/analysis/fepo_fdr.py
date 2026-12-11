#!/usr/bin/env python3
"""
Benjamini-Hochberg correction (trendtest.bh) of the trend tests of the manuscript, one family per table or figure:
- table1: centroid latitude, northern front, occupied area and elevation of the three species (12 tests);
- cluster_density: trend of the mean density of every hotspot cluster (Fig. of the clusters);
- cluster_centroid and cluster_front: trend of the latitude of the centroid and of the front of the hotspots per cluster
  (all years).
Inputs: trends.csv of fepo_shift_multiyear.py, elevation_trend.csv of fepo_elevation_trend.py, clusters_<sp>.csv and
cluster_shift_trends.csv of fepo_hotspot_clusters.py and fepo_cluster_shift.py.
Output: <outdir>/fdr.csv with p, q and whether q < 0.05; a summary per family is printed.
Usage:
python fepo_fdr.py --trends /data/planet4health/fepo_shift_multiyear_thr1/trends.csv \
  --diag /data/planet4health/fepo_diagnostics_thr1 --clusters /data/planet4health/fepo_hotspot_clusters \
  --outdir /data/planet4health/fepo_hotspot_clusters
"""
import os
import sys
import argparse
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from trendtest import bh  # noqa: E402

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("--trends", required=True); p.add_argument("--diag", required=True)
p.add_argument("--clusters", required=True); p.add_argument("--outdir", required=True)
a = p.parse_args()
SP = ["sp_00", "sp_01", "sp_02"]
rows = []
t = pd.read_csv(a.trends)
t = t[(t.season == "apr_oct") & t.species.isin(SP)]
for m in ("lat_centroid", "lat_front_q95"):
    for r in t[t.metric == m].itertuples():
        rows.append(("table1", r.species, m, r.km_per_decade, r.p_mann_kendall))
for r in t[t.metric.str.startswith("occupied_area")].itertuples():
    rows.append(("table1", r.species, "occupied_area", r.slope_per_decade / r.mean_before * 100, r.p_mann_kendall))
for r in pd.read_csv(os.path.join(a.diag, "elevation_trend.csv")).itertuples():
    rows.append(("table1", r.species, "elevation", r.slope_m_per_decade, r.p_mann_kendall))
for sp in SP:
    c = pd.read_csv(os.path.join(a.clusters, f"clusters_{sp}.csv")).drop_duplicates("cluster")
    for r in c.itertuples():
        rows.append(("cluster_density", sp, f"cluster {r.cluster}", r.density_trend_per_decade, r.p))
s = pd.read_csv(os.path.join(a.clusters, "cluster_shift_trends.csv"))
for r in s[s.period == "all"].itertuples():
    rows.append(("cluster_centroid", r.species, f"cluster {r.cluster}", r.lat_c_trend, r.lat_c_p))
    rows.append(("cluster_front", r.species, f"cluster {r.cluster}", r.front_q95_trend, r.front_q95_p))
F = pd.DataFrame(rows, columns=["family", "species", "test", "slope_per_decade", "p"])
F["q"] = F.groupby("family").p.transform(lambda x: pd.Series(bh(x.values), index=x.index))
F["sig_p"], F["sig_q"] = F.p < 0.05, F.q < 0.05
F.to_csv(os.path.join(a.outdir, "fdr.csv"), index=False)
pd.set_option("display.width", 200)
print(F.groupby("family").agg(tests=("p", "size"), p_below_005=("sig_p", "sum"), q_below_005=("sig_q", "sum")).to_string())
print("\nsignificant at p < 0.05:")
print(F[F.sig_p].round(4).to_string(index=False))
