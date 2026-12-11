#!/usr/bin/env python3
"""
Centroid and northern front per hotspot cluster (output of fepo_hotspot_clusters.py), so that each cluster can move.
The persistent clusters (clusters.nc) are fixed areas; here every cluster gets a zone: its cells plus all cells within
--buffer cells (default 20, about 35 km), each cell assigned to the nearest cluster. In every year the hotspots of that
year (top --top share of the cells inside the range of the species) inside the zone give per cluster:
- the density weighted centroid (lat, lon), the northern front (95th percentile of the latitude of the hotspot cells) and
  the hotspot area;
- Theil-Sen trends (km per decade for centroid and front, km2 per decade for the area) with Mann-Kendall p, for all years
  and for the years from --recent on (e.g. 2010) once enough of them exist.
Outputs: <outdir>/cluster_shift_<sp>.csv (per cluster and year), cluster_shift_trends.csv and the figure
fig_cluster_shift (map of the zones with the yearly centroids, coloured by year, and the front trends).
Example:
python fepo_cluster_shift.py --diag /data/planet4health/fepo_diagnostics_thr1 --clusters /data/planet4health/fepo_hotspot_clusters \
  --figdir ../../figures --recent 2010
"""
from __future__ import annotations
import os
import glob
import argparse
import numpy as np
import pandas as pd
import xarray as xr
from scipy import ndimage, stats
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figures"))
import style as st  # noqa: E402
from trendtest import theil_mk  # noqa: E402

SPECIES = {"sp_00": "P. papatasi", "sp_01": "P. perniciosus", "sp_02": "P. sergenti"}
EXTENT = [-10, 4.5, 35.8, 44.2]
KM = 111.2


FRONT = {True: "#b2182b", False: "#f2b2a0"}           # dark: p < 0.05
CENTRE = {True: "#2166ac", False: "#a6c8e4"}


def trend(x, y):
    """Theil-Sen slope per decade and prewhitened Mann-Kendall p (trendtest.theil_mk)."""
    s, _, _, p, _ = theil_mk(x, y)
    return s * 10, p


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--diag", required=True); p.add_argument("--clusters", required=True); p.add_argument("--figdir", required=True)
    p.add_argument("--species", nargs="+", default=list(SPECIES)); p.add_argument("--top", type=float, default=0.10)
    p.add_argument("--buffer", type=int, default=20); p.add_argument("--recent", type=int, default=2010)
    a = p.parse_args()
    files = sorted(glob.glob(os.path.join(a.diag, "yearly", "diag_*.nc")))
    years = np.array([int(os.path.basename(f)[5:9]) for f in files])
    C = xr.open_dataset(os.path.join(a.clusters, "clusters.nc")); lat, lon = C.lat.values, C.lon.values
    lat2 = np.broadcast_to(lat[:, None], (lat.size, lon.size)); lon2 = np.broadcast_to(lon[None, :], (lat.size, lon.size))
    cell_km2 = (KM * 0.015625) ** 2 * np.cos(np.deg2rad(lat2))
    trows, tracks = [], {}
    for sp in a.species:
        L = C[f"{sp}_cluster"].values
        dist, (ii, jj) = ndimage.distance_transform_edt(L == 0, return_indices=True)
        Z = np.where(dist <= a.buffer, L[ii, jj], 0)                     # zone of every cluster (nearest cluster)
        D = np.stack([xr.open_dataset(f)[f"{sp}_mean_apr_oct"].values for f in files])
        rng = np.nanmax(D, 0) > 0
        rows = []
        for i, y in enumerate(years):
            d = np.where(rng, D[i], np.nan); H = d >= np.nanquantile(d, 1 - a.top)
            for k in range(1, Z.max() + 1):
                m = H & (Z == k)
                if m.sum() < 5:
                    rows.append({"cluster": k, "year": y}); continue
                w = d[m]
                rows.append({"cluster": k, "year": y, "lat_c": (w * lat2[m]).sum() / w.sum(), "lon_c": (w * lon2[m]).sum() / w.sum(),
                             "front_q95": np.quantile(lat2[m], 0.95), "hot_area_km2": cell_km2[m].sum(),
                             "zone_lat": lat2[Z == k].mean()})
        t = pd.DataFrame(rows); t.to_csv(os.path.join(a.clusters, f"cluster_shift_{sp}.csv"), index=False); tracks[sp] = (t, Z)
        for k, g in t.groupby("cluster"):
            for per, sel in (("all", g.year >= 0), (f"from_{a.recent}", g.year >= a.recent)):
                h = g[sel]; x = h.year.values.astype(float)
                r = {"species": sp, "cluster": k, "period": per, "n_years": int(h.lat_c.notna().sum()),
                     "zone_lat": round(float(g.zone_lat.mean()), 2), "zone_lon": round(float(g.lon_c.mean()), 2)}
                for col, f in (("lat_c", KM), ("front_q95", KM), ("hot_area_km2", 1)):
                    s, pv = trend(x, h[col].values); r[f"{col}_trend"] = s * f; r[f"{col}_p"] = pv
                trows.append(r)
    T = pd.DataFrame(trows); T.to_csv(os.path.join(a.clusters, "cluster_shift_trends.csv"), index=False)
    pd.set_option("display.width", 220)
    print(T[T.period == "all"].drop(columns="period").round(3).to_string(index=False))

    st.apply()
    ns = len(a.species)
    fig = plt.figure(figsize=(st.FULL, 2.0 * ns + 0.95))
    gs = fig.add_gridspec(ns, 2, width_ratios=[1.25, 1], wspace=0.25, hspace=0.3, left=0.08, right=0.98, top=0.97, bottom=0.18)
    yrs_all = sorted(set(years))
    cy, ny = st.discrete(np.arange(min(yrs_all) - 0.5, max(yrs_all) + 1.5, 1), "viridis")
    maps, bars = [], []
    for r, sp in enumerate(a.species):
        t, Z = tracks[sp]
        ax = fig.add_subplot(gs[r, 0], projection=st.PC); maps.append(ax)
        zz = np.where(Z > 0, 1.0, np.nan)
        ax.pcolormesh(lon, lat, zz, cmap=matplotlib.colors.ListedColormap(["#c9c9c9"]), transform=st.PC, rasterized=True, zorder=1)
        sc = ax.scatter(t.lon_c, t.lat_c, c=t.year, cmap=cy, norm=ny, s=6, lw=0, transform=st.PC, zorder=23)
        for k, g in t.groupby("cluster"):
            if g.lon_c.notna().any():
                ax.text(g.lon_c.mean() + 0.18, g.lat_c.mean() + 0.12, str(k), fontsize=st.CLUSTER_FONT, weight="bold", transform=st.PC, zorder=25)
        st.map_ax(ax, bottom=r == ns - 1); st.row_label(ax, SPECIES[sp])
        ax2 = fig.add_subplot(gs[r, 1]); bars.append(ax2)
        tt = T[(T.species == sp) & (T.period == "all")]
        yy = np.arange(len(tt))
        # the northern front is the measure of movement (upper bar), the centroid supports it (lower bar)
        ax2.barh(yy - 0.2, tt.front_q95_trend, 0.38, color=[FRONT[q < 0.05] for q in tt.front_q95_p])
        ax2.barh(yy + 0.2, tt.lat_c_trend, 0.38, color=[CENTRE[q < 0.05] for q in tt.lat_c_p])
        st.cluster_ticks(ax2, list(tt.cluster)); ax2.invert_yaxis()
        ax2.axvline(0, color=st.INK, lw=0.5)
    lo = min(T[T.period == "all"][["lat_c_trend", "front_q95_trend"]].min().min(), 0)
    hi = max(T[T.period == "all"][["lat_c_trend", "front_q95_trend"]].max().max(), 0)
    xl = (min(-16, np.floor(lo) - 0.5), max(11, np.ceil(hi) + 0.5))   # same x range for all species
    for b in bars:
        b.set_xlim(*xl); b.set_xticks(np.arange(np.ceil(xl[0] / 5) * 5, xl[1], 5))
    cb = st.colorbar(fig, sc, maps, "Year of the hotspot centroid", pad=0.05, fraction=0.03, shrink=0.95, aspect=30,
                ticks=[y for y in yrs_all if y % 4 == 3 or y == yrs_all[-1]])
    for b, m in zip(bars, maps):
        st.align_to(b, m)
        mp, bp = m.get_position(), b.get_position()      # bars close to the maps, up to the right margin
        b.set_position([mp.x1 + 0.025, bp.y0, 0.93 - (mp.x1 + 0.025), bp.height])
    fig.canvas.draw()                                  # colourbar exactly as wide as the map column
    mb = maps[-1].get_position(); cp = cb.ax.get_position()
    cb.ax.set_position([mb.x0, cp.y0, mb.width, cp.height])
    st.label_like_colorbar(fig, cb, bars, "Northward move (km decade$^{-1}$)")
    from matplotlib.patches import Patch                 # legend between the tick labels of the last bar panel and its title
    fig.canvas.draw()
    tb = bars[-1].get_tightbbox(fig.canvas.get_renderer()).transformed(fig.transFigure.inverted())
    x = (bars[-1].get_position().x0 + bars[-1].get_position().x1) / 2
    fig.legend(handles=[Patch(color=FRONT[True], label="Northern front"), Patch(color=CENTRE[True], label="Centroid")],
               loc="upper center", bbox_to_anchor=(x, tb.y0 - 0.004), ncol=2, handlelength=1.2,
               title="dark: p < 0.05, light: p ≥ 0.05", title_fontsize=st.FONT_SMALL)
    st.panel_labels(np.array([maps, bars]).T.ravel(), corner="lower left")
    st.save(fig, a.figdir, "fig_cluster_shift")


if __name__ == "__main__":
    main()
