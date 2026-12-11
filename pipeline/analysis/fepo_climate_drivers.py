#!/usr/bin/env python3
"""
Which climate variables go with the change of the FEPO densities (Iberian Peninsula)?
In FEPO only the meteorological and soil water predictors change with time (terrain, soil and land cover are static), so
every change of the predicted densities comes from them; this script asks which of them it follows.
1. Per year (cached in <outdir>/yearly/clim_<year>.nc): April-October mean of tavg, tmin, tmax, SWC_L01, SWC_L02 and the
   April-October sum of pre, from the FEPO input files (ProcessedData), on the grid of the FEPO output (nearest cell).
2. Spatial test: per cell the change from the early to the late period of the density and of each variable; standardised
   multiple regression of the density change on the climate changes (cells inside the range, every --step-th cell), and
   correlations of the latitudinal profiles (0.5 degree bands) of the changes.
3. Temporal test: per 0.5 degree band and year the mean density against the band means of the variables, after removing
   the band means (anomalies), pooled over the bands: correlation, standardised regression and partial correlations
   (pr_<x>|<z>: density and x after removing the linear effect of z, e.g. soil water without the precipitation).
Outputs in <outdir>: drivers_spatial.csv, drivers_temporal.csv, drivers_profile.csv, and the figure fig_profiles (change
and trend of the density per latitude band from lat_profile.csv in --clusters, and the changes of temperature,
precipitation and soil water of layer 2).
Example:
python fepo_climate_drivers.py --diag /data/planet4health/fepo_diagnostics_thr1 --outdir /data/planet4health/fepo_climate_drivers \
  --figdir ../../figures --early 1999 2005 --late 2016 2022
"""
from __future__ import annotations
import os
import glob
import argparse
import numpy as np
import pandas as pd
import xarray as xr
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figures"))
import style as st  # noqa: E402

SPECIES = {"sp_00": "P. papatasi", "sp_01": "P. perniciosus", "sp_02": "P. sergenti"}
COLOURS = {"sp_00": "#b2182b", "sp_01": "#2166ac", "sp_02": "#1b7837"}
P = os.environ.get("FEPO_INPUT", "/gpfs1/data/climos/FEPO/ProcessedData")   # FEPO input fields (not public), --fepo_input
VARS = {"tavg": "Meteorology/tavg.nc", "tmin": "Meteorology/tmin.nc", "tmax": "Meteorology/tmax.nc", "pre": "Meteorology/pre.nc",
        "SWC_L01": "Hydrology/SWC_L01.nc", "SWC_L02": "Hydrology/SWC_L02.nc"}


# The FEPO input files are rescaled to 0-1 (FEPO normalisation, see the history attribute of each file):
# temperatures (x + 40) / 90, precipitation x / 200 mm, SWC_L01 x / 40 mm, SWC_L02 x / 70 mm. Changes are converted
# back to physical units with these factors (linear, so correlations are unaffected); the April-October sum of the
# scaled daily precipitation times 200 gives mm.
UNSCALE = {"tavg": 90.0, "tmin": 90.0, "tmax": 90.0, "pre": 200.0, "SWC_L01": 40.0, "SWC_L02": 70.0}


def climate_year(y, lat, lon):
    out = {}
    for v, f in VARS.items():
        d = xr.open_dataset(os.path.join(P, f))
        da = d[[k for k in d.data_vars if d[k].ndim == 3][0]]
        la = slice(lat.min() - 0.02, lat.max() + 0.02) if da.lat[0] < da.lat[-1] else slice(lat.max() + 0.02, lat.min() - 0.02)
        x = da.sel(time=slice(f"{y}-04-01", f"{y}-10-31"), lat=la, lon=slice(lon.min() - 0.02, lon.max() + 0.02)).load()
        x = x.sum("time") if v == "pre" else x.mean("time")
        out[v] = (("lat", "lon"), x.sortby("lat").sel(lat=lat, lon=lon, method="nearest").values.astype("float32"))
    return xr.Dataset(out, coords={"lat": lat, "lon": lon})


def zscore(a):
    return (a - np.nanmean(a, 0)) / np.nanstd(a, 0)


def regress(y, X):
    ok = np.isfinite(y) & np.isfinite(X).all(1)
    yz, Xz = zscore(y[ok]), zscore(X[ok])
    b = np.linalg.lstsq(np.c_[np.ones(ok.sum()), Xz], yz, rcond=None)[0][1:]
    r2 = 1 - ((yz - np.c_[np.ones(ok.sum()), Xz] @ np.r_[0, b]) ** 2).sum() / (yz ** 2).sum()
    return b, r2, ok.sum()


def partial_r(y, x, Z):
    """Correlation of y and x after removing the linear effect of the columns of Z from both (partial correlation)."""
    ok = np.isfinite(y) & np.isfinite(x) & np.isfinite(Z).all(1)
    A = np.c_[np.ones(ok.sum()), Z[ok]]
    ry = y[ok] - A @ np.linalg.lstsq(A, y[ok], rcond=None)[0]
    rx = x[ok] - A @ np.linalg.lstsq(A, x[ok], rcond=None)[0]
    return np.corrcoef(ry, rx)[0, 1]


PARTIAL = {"SWC_L02|pre": ("SWC_L02", ["pre"]), "SWC_L02|pre,tavg": ("SWC_L02", ["pre", "tavg"]),
           "SWC_L01|pre,tavg": ("SWC_L01", ["pre", "tavg"]), "pre|SWC_L02,tavg": ("pre", ["SWC_L02", "tavg"]),
           "tavg|pre,SWC_L02": ("tavg", ["pre", "SWC_L02"])}


def main():
    global P
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--diag", required=True); p.add_argument("--outdir", required=True); p.add_argument("--figdir", required=True)
    p.add_argument("--early", type=int, nargs=2, default=[1999, 2005]); p.add_argument("--late", type=int, nargs=2, default=[2016, 2022])
    p.add_argument("--clusters", default="/data/planet4health/fepo_hotspot_clusters")
    p.add_argument("--step", type=int, default=4); p.add_argument("--band", type=float, default=0.5)
    p.add_argument("--fepo_input", default=P, help="folder with Meteorology/ and Hydrology/ of the FEPO input")
    a = p.parse_args()
    P = a.fepo_input
    yd = os.path.join(a.outdir, "yearly"); os.makedirs(yd, exist_ok=True)
    files = sorted(glob.glob(os.path.join(a.diag, "yearly", "diag_*.nc")))
    years = np.array([int(os.path.basename(f)[5:9]) for f in files])
    ref = xr.open_dataset(files[0]); lat, lon = ref.lat.values, ref.lon.values
    clim = {}
    for y in years:
        f = os.path.join(yd, f"clim_{y}.nc")
        if not os.path.exists(f):
            climate_year(int(y), lat, lon).to_netcdf(f + ".part"); os.replace(f + ".part", f); print(y, "climate done", flush=True)
        clim[y] = xr.open_dataset(f)
    vars_ = list(VARS)
    early, late = np.isin(years, range(a.early[0], a.early[1] + 1)), np.isin(years, range(a.late[0], a.late[1] + 1))
    Cv = {v: np.stack([clim[y][v].values for y in years]) for v in vars_}
    dC = {v: np.nanmean(Cv[v][late], 0) - np.nanmean(Cv[v][early], 0) for v in vars_}
    lat2 = np.broadcast_to(lat[:, None], (lat.size, lon.size))
    bands = np.arange(np.floor(lat.min() / a.band) * a.band, lat.max(), a.band)
    srows, trows, prows = [], [], []
    for sp in SPECIES:
        D = np.stack([xr.open_dataset(f)[f"{sp}_mean_apr_oct"].values for f in files]); rng = np.nanmax(D, 0) > 0
        dD = np.nanmean(D[late], 0) - np.nanmean(D[early], 0)
        sel = np.zeros_like(rng); sel[::a.step, ::a.step] = True; sel &= rng
        y = dD[sel]; X = np.column_stack([dC[v][sel] for v in vars_])
        b, r2, n = regress(y, X)
        r = {"species": sp, "n_cells": n, "R2": r2} | {f"beta_{v}": bb for v, bb in zip(vars_, b)} | \
            {f"r_{v}": np.corrcoef(y[np.isfinite(X).all(1)], X[np.isfinite(X).all(1), i])[0, 1] for i, v in enumerate(vars_)}
        srows.append(r)
        # latitudinal profiles of the changes
        for bb in bands:
            m = rng & (lat2 >= bb) & (lat2 < bb + a.band)
            if m.sum() < 50:
                continue
            prows.append({"species": sp, "lat_band": bb + a.band / 2, "d_density": np.nanmean(dD[m])} | {f"d_{v}": np.nanmean(dC[v][m]) for v in vars_})
            for i, yr in enumerate(years):
                trows.append({"species": sp, "lat_band": bb + a.band / 2, "year": yr, "density": np.nanmean(D[i][m])} |
                             {v: np.nanmean(Cv[v][i][m]) for v in vars_})
    S = pd.DataFrame(srows); Pr = pd.DataFrame(prows); Tm = pd.DataFrame(trows)
    tres = []
    for sp, g in Tm.groupby("species"):
        g = g.copy(); cols = ["density"] + vars_
        g[cols] = g[cols] - g.groupby("lat_band")[cols].transform("mean")          # anomalies per band
        b, r2, n = regress(g.density.values, g[vars_].values)
        tres.append({"species": sp, "n": n, "R2": r2} | {f"beta_{v}": bb for v, bb in zip(vars_, b)} |
                    {f"r_{v}": g.density.corr(g[v]) for v in vars_} |
                    {f"pr_{k}": partial_r(g.density.values, g[x].values, g[z].values) for k, (x, z) in PARTIAL.items()})
    T = pd.DataFrame(tres)
    prof_r = Pr.groupby("species").apply(lambda g: pd.Series({f"r_profile_{v}": g.d_density.corr(g[f"d_{v}"]) for v in vars_}), include_groups=False)
    S.to_csv(os.path.join(a.outdir, "drivers_spatial.csv"), index=False); T.to_csv(os.path.join(a.outdir, "drivers_temporal.csv"), index=False)
    Pr.to_csv(os.path.join(a.outdir, "drivers_profile.csv"), index=False)
    pd.set_option("display.width", 250)
    print("spatial (cell changes, early to late):"); print(S.round(3).to_string(index=False))
    print("temporal (yearly band anomalies):"); print(T.round(3).to_string(index=False))
    print("correlation of the latitudinal profiles of the changes:"); print(prof_r.round(2).to_string())
    print("profile of the climate changes (all cells of the species range, mean over species):")
    print((Pr.groupby("lat_band")[[f"d_{v}" for v in vars_]].mean() * [UNSCALE[v] for v in vars_]).round(2).to_string())

    # latitudinal profiles: density change and trend (lat_profile.csv of fepo_hotspot_clusters.py) and climate changes
    st.apply()
    lp = pd.read_csv(os.path.join(a.clusters, "lat_profile.csv"))
    fig, axes = plt.subplots(1, 5, figsize=(st.FULL, 2.6), sharey=True)
    for sp in SPECIES:
        g = lp[lp.species == sp]
        axes[0].plot(g.change, g.lat_band, "o-", ms=2.6, lw=0.9, color=COLOURS[sp], label=SPECIES[sp])
        axes[1].plot(g.trend_per_decade, g.lat_band, "o-", ms=2.6, lw=0.9, color=COLOURS[sp])
        sig = g[g.p < 0.05]
        axes[1].plot(sig.trend_per_decade, sig.lat_band, "o", ms=5.5, mfc="none", mew=0.7, color=COLOURS[sp])
    g = Pr.groupby("lat_band").mean(numeric_only=True).reset_index()
    for ax, v, lab in ((axes[2], "tavg", "Change of mean\ntemperature (K)"), (axes[3], "pre", "Change of\nprecipitation (mm)"),
                       (axes[4], "SWC_L02", "Change of soil water,\nlayer 2 (mm)")):
        ax.plot(g[f"d_{v}"] * UNSCALE[v], g.lat_band, "o-", ms=2.6, lw=0.9, color=st.INK2); ax.set_xlabel(lab)
    axes[0].set_xlabel(f"Change of mean {st.DT}\n{st.years_text(years[early])} to {st.years_text(years[late])}")
    axes[1].set_xlabel(f"Trend of mean {st.DT}\nper decade")
    axes[0].set_ylabel("Latitude band (°N)")
    for ax in axes:
        ax.axvline(0, color=st.INK, lw=0.5)
    st.panel_labels(axes, inside=False, x=0.0, y=1.04)
    fig.tight_layout(w_pad=0.6, rect=(0, 0.07, 1, 1))
    h, l = axes[0].get_legend_handles_labels()                 # legend below the panels, not over the lines
    fig.legend(h, l, loc="lower center", ncol=3, prop={"style": "italic", "size": st.FONT_SMALL}, bbox_to_anchor=(0.5, 0.0))
    st.save(fig, a.figdir, "fig_profiles")


if __name__ == "__main__":
    main()
