#!/usr/bin/env python3
"""
Hotspot clusters and latitudinal profiles of the FEPO densities (Iberian Peninsula), as an alternative to the centroid
of the whole population, which inside the fixed FEPO range of a species is close to the centre of that range.
Input: the yearly April-October mean density <sp>_mean_apr_oct of fepo_diagnostics.py (<diag>/yearly/diag_<year>.nc).
Per species:
- hotspot of a year: cells in the top --top share (default 10 %) of the cells with a density above 0 in that year
  (relative, so it does not saturate like an absolute threshold);
- persistent hotspots: cells that are hotspots in at least --persist of the years (default 50 %); they are grouped into
  clusters of connected cells (8 neighbours) with at least --min_cells cells, ordered from north to south;
- per cluster and year: mean density and density weighted centroid over the cluster cells, and the trend of the mean
  density (Theil-Sen per decade, Mann-Kendall p);
- per year: centroid of all hotspot cells of that year and the share of the hotspot cells north of 42 N;
- latitudinal profile: mean density in bands of --band degrees per year, its change from the early to the late period
  and the Theil-Sen trend per band; a northward shift shows as a gain in the northern and a loss in the southern bands.
Outputs in --outdir: clusters_<sp>.csv (per cluster and year), hotspots_yearly.csv, lat_profile.csv, clusters.nc
(cluster labels and hotspot frequency) and the figure fig_hotspot_clusters (png and pdf); the latitudinal profile is drawn in fepo_climate_drivers.py.
Example:
python fepo_hotspot_clusters.py --diag /data/planet4health/fepo_diagnostics_thr1 --outdir /data/planet4health/fepo_hotspot_clusters \
  --figdir ../../figures --early 1999 2005 --late 2016 2022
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
COLOURS = {"sp_00": "#b2182b", "sp_01": "#2166ac", "sp_02": "#1b7837"}
EXTENT = [-10, 4.5, 35.8, 44.2]
KM = 111.2


def trend(x, y):
    """Theil-Sen slope per decade and prewhitened Mann-Kendall p (trendtest.theil_mk)."""
    s, _, _, p, _ = theil_mk(x, y)
    return s * 10, p


def label(ys):
    return str(ys[0]) if len(ys) == 1 else f"{ys[0]}-{ys[-1]}" if ys[-1] - ys[0] + 1 == len(ys) else ", ".join(map(str, ys))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--diag", required=True); p.add_argument("--outdir", required=True); p.add_argument("--figdir", required=True)
    p.add_argument("--species", nargs="+", default=list(SPECIES))
    p.add_argument("--top", type=float, default=0.10); p.add_argument("--persist", type=float, default=0.5)
    p.add_argument("--min_cells", type=int, default=100); p.add_argument("--band", type=float, default=0.5)
    p.add_argument("--early", type=int, nargs=2, default=[1999, 2005]); p.add_argument("--late", type=int, nargs=2, default=[2016, 2022])
    a = p.parse_args()
    os.makedirs(a.outdir, exist_ok=True); os.makedirs(a.figdir, exist_ok=True)
    files = sorted(glob.glob(os.path.join(a.diag, "yearly", "diag_*.nc")))
    years = np.array([int(os.path.basename(f)[5:9]) for f in files])
    ye = [y for y in years if a.early[0] <= y <= a.early[1]]; yl = [y for y in years if a.late[0] <= y <= a.late[1]]
    ref = xr.open_dataset(files[0]); lat, lon = ref.lat.values, ref.lon.values
    lat2 = np.broadcast_to(lat[:, None], (lat.size, lon.size)); lon2 = np.broadcast_to(lon[None, :], (lat.size, lon.size))
    bands = np.arange(np.floor(lat.min() / a.band) * a.band, lat.max() + a.band, a.band)
    out_nc, hy_rows, prof_rows, clus = {}, [], [], {}
    for sp in a.species:
        D = np.stack([xr.open_dataset(f)[f"{sp}_mean_apr_oct"].values for f in files])   # (year, lat, lon)
        rng = np.nanmax(D, 0) > 0                                                          # FEPO range of the species
        H = np.zeros(D.shape, bool)
        for i in range(len(years)):
            d = np.where(rng, D[i], np.nan)
            H[i] = d >= np.nanquantile(d, 1 - a.top)
            w = np.where(H[i], d, 0)
            hy_rows.append({"species": sp, "year": years[i], "hot_lat": (w * lat2).sum() / w.sum(), "hot_lon": (w * lon2).sum() / w.sum(),
                            "hot_share_north_42": H[i][lat2 >= 42].sum() / H[i].sum(),
                            "hot_lat_q95": np.quantile(lat2[H[i]], 0.95), "hot_threshold": np.nanquantile(d, 1 - a.top)})
        freq = H.mean(0)
        lab, n = ndimage.label(freq >= a.persist, structure=np.ones((3, 3)))
        size = ndimage.sum(np.ones_like(lab), lab, index=np.arange(1, n + 1))
        keep = [k + 1 for k in range(n) if size[k] >= a.min_cells]
        keep.sort(key=lambda k: -lat2[lab == k].mean())                                   # north to south
        L = np.zeros_like(lab)
        rows = []
        for j, k in enumerate(keep, 1):
            m = lab == k; L[m] = j
            for i, y in enumerate(years):
                w = D[i][m]
                rows.append({"cluster": j, "year": y, "cells": int(m.sum()), "area_km2": float(m.sum() * (KM * 0.015625) ** 2 * np.cos(np.deg2rad(lat2[m].mean()))),
                             "lat_c": float((w * lat2[m]).sum() / w.sum()), "lon_c": float((w * lon2[m]).sum() / w.sum()),
                             "mean_density": float(w.mean())})
        c = pd.DataFrame(rows)
        if len(c):
            tr = c.groupby("cluster").apply(lambda g: pd.Series(dict(zip(["density_trend_per_decade", "p"], trend(g.year.values.astype(float), g.mean_density.values))) |
                                                                {"lat_shift_km_per_decade": trend(g.year.values.astype(float), g.lat_c.values)[0] * KM}), include_groups=False)
            c = c.merge(tr, on="cluster")
        c.to_csv(os.path.join(a.outdir, f"clusters_{sp}.csv"), index=False); clus[sp] = c
        out_nc[f"{sp}_hotspot_freq"] = (("lat", "lon"), np.where(rng, freq, np.nan).astype("float32"))
        out_nc[f"{sp}_cluster"] = (("lat", "lon"), L.astype("int16"))
        out_nc[f"{sp}_change"] = (("lat", "lon"), (np.nanmean(D[np.isin(years, yl)], 0) - np.nanmean(D[np.isin(years, ye)], 0)).astype("float32"))
        for b in bands[:-1]:
            m = rng & (lat2 >= b) & (lat2 < b + a.band)
            if m.sum() < 50:
                continue
            v = np.array([D[i][m].mean() for i in range(len(years))])
            s, pv = trend(years.astype(float), v)
            prof_rows.append({"species": sp, "lat_band": b + a.band / 2, "cells": int(m.sum()), "early": v[np.isin(years, ye)].mean(),
                              "late": v[np.isin(years, yl)].mean(), "trend_per_decade": s, "p": pv})
    xr.Dataset(out_nc, coords={"lat": lat, "lon": lon}).to_netcdf(os.path.join(a.outdir, "clusters.nc"))
    hy = pd.DataFrame(hy_rows); hy.to_csv(os.path.join(a.outdir, "hotspots_yearly.csv"), index=False)
    pr = pd.DataFrame(prof_rows); pr["change"] = pr.late - pr.early; pr.to_csv(os.path.join(a.outdir, "lat_profile.csv"), index=False)
    ds = xr.open_dataset(os.path.join(a.outdir, "clusters.nc"))

    # figure 1: hotspot frequency with clusters, density change with clusters, trend of the cluster mean density
    sp = a.species
    st.apply()
    fig = plt.figure(figsize=(st.FULL, 1.75 * len(sp) + 0.8))
    gs = fig.add_gridspec(len(sp), 3, width_ratios=[1, 1, 0.8], wspace=0.08, hspace=0.32, left=0.08, right=0.99, top=0.97, bottom=0.17)
    cf, nf = st.discrete(st.LEVELS["freq"], "cividis")
    cc, nc = st.discrete(np.arange(-0.4, 0.4 + 0.1, 0.1), "RdBu_r", extend="both")
    maps0, maps1, bars = [], [], []
    for r, s in enumerate(sp):
        cl = ds[f"{s}_cluster"].values
        c = clus[s]
        ax = fig.add_subplot(gs[r, 0], projection=st.PC); maps0.append(ax)
        f = ds[f"{s}_hotspot_freq"]
        im0 = ax.pcolormesh(lon, lat, f.where(f > 0), cmap=cf, norm=nf, transform=st.PC, rasterized=True, zorder=1)
        sm = ndimage.gaussian_filter((cl > 0).astype(float), 2)    # smoothed outline of the clusters
        ax.contour(lon, lat, sm, levels=[0.5], colors="k", linewidths=0.45, transform=st.PC, zorder=22)
        for j, g in c.groupby("cluster"):
            ax.text(g.lon_c.mean(), g.lat_c.mean(), str(j), fontsize=st.CLUSTER_FONT, weight="bold", ha="center", va="center",
                    transform=st.PC, zorder=25, bbox=dict(facecolor="white", edgecolor="none", alpha=0.7, pad=0.6))
        st.map_ax(ax, bottom=r == len(sp) - 1); st.row_label(ax, SPECIES[s])
        ax = fig.add_subplot(gs[r, 1], projection=st.PC); maps1.append(ax)
        ch = ds[f"{s}_change"]
        im1 = ax.pcolormesh(lon, lat, ch.where(np.isfinite(f)), cmap=cc, norm=nc, transform=st.PC, rasterized=True, zorder=1)
        ax.contour(lon, lat, sm, levels=[0.5], colors="k", linewidths=0.45, transform=st.PC, zorder=22)
        st.map_ax(ax, left=False, bottom=r == len(sp) - 1)
        ax = fig.add_subplot(gs[r, 2]); bars.append(ax)
        if len(c):
            tt = c.drop_duplicates("cluster").set_index("cluster")
            yy = np.arange(len(tt))
            ax.barh(yy, tt.density_trend_per_decade, 0.7, color=[COLOURS[s] if p_ < 0.05 else "0.8" for p_ in tt.p])
            st.cluster_ticks(ax, list(tt.index))
            ax.invert_yaxis(); ax.set_xlim(-0.33, 0.23); ax.set_xticks(np.round(np.arange(-0.3, 0.21, 0.1), 1)); ax.axvline(0, color=st.INK, lw=0.5)
    cb0 = st.colorbar(fig, im0, maps0, f"Share of years in the top {a.top:.0%}", pad=0.05, fraction=0.035, shrink=0.95, aspect=25)
    st.colorbar(fig, im1, maps1, f"Change of {st.DT_BOLD}, {st.years_text(ye)} to {st.years_text(yl)}", pad=0.05, fraction=0.035,
                shrink=0.95, aspect=25, ticks=np.arange(-0.4, 0.5, 0.2))
    for b, m in zip(bars, maps0):
        st.align_to(b, m)
    st.label_like_colorbar(fig, cb0, bars, f"Trend of {st.DT_BOLD} per decade")
    st.panel_labels(np.array([maps0, maps1, bars]).T.ravel(), corner="lower left")
    st.save(fig, a.figdir, "fig_hotspot_clusters")

    # the latitudinal profile (lat_profile.csv) is drawn with the climate profiles in fepo_climate_drivers.py (fig_profiles)
    print(pr.round(3).to_string(index=False))
    print(hy.groupby("species")[["hot_lat", "hot_share_north_42"]].agg(["first", "last"]).round(3))
    for s in sp:
        c = clus[s]
        if len(c):
            print(s); print(c.drop_duplicates("cluster")[["cluster", "cells", "area_km2", "density_trend_per_decade", "p", "lat_shift_km_per_decade"]].round(3).to_string(index=False))
            print(c.groupby("cluster")[["lat_c", "lon_c"]].mean().round(2).to_string())
    for s in sp:
        h = hy[hy.species == s]
        print(s, "hotspot centroid lat trend km/decade %.1f p %.3f; share north 42 trend %.4f p %.3f" % (
            trend(h.year.values.astype(float), h.hot_lat.values)[0] * KM, trend(h.year.values.astype(float), h.hot_lat.values)[1],
            *trend(h.year.values.astype(float), h.hot_share_north_42.values)))


if __name__ == "__main__":
    main()
