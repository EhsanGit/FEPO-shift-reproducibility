#!/usr/bin/env python3
"""
FEPO diagnostics per year for the Iberian Peninsula (Planet4Health), beyond the shift metrics of fepo_shift_multiyear.py.
From every daily FEPO_<year>.nc (clipped to the peninsula) and every species it computes, on the FEPO grid:
- mid15: density on the 15th of each month (phenology maps, 12 per year);
- hot_freq: fraction of the days of April-October with a density at or above the threshold (hotspot frequency);
- hot_int: mean density over those days (hotspot intensity, conditional mean);
- p_pres: mean probability of presence over April-October, P = 1 - exp(-d) with d = exp(y) - 1, where y is the FEPO
  output ln(1 + sandflies per trap per night) (PreFEPO training-AS.R): the probability of at least one sandfly per trap
  night if the count were Poisson distributed with mean d. Note: the CLIMOS comparison with Predictia applied
  1 - exp(-y) to the log value itself (the conversion used in
  the comparison of FEPO with the presence-absence model of Predictia, CLIMOS 2026);
- season_start, season_end: first and last day of the year with a density at or above the threshold;
- active_days: number of days at or above the threshold;
- gap_days: days between season_start and season_end below the threshold (absences inside the season);
and, per species and year, the means over the peninsula plus the density weighted mean elevation, its 95th percentile
over the cells above the threshold, and the share of the April-October density north of 42 N.
Maps are written to <outdir>/yearly/diag_<year>.nc, the yearly values to <outdir>/yearly/diag_<year>.csv; existing years
are read from the cache, so adding a year only computes that year. All years are collected in <outdir>/diag_yearly.csv.
Example:
python fepo_diagnostics.py --indir /data/planet4health/fepo_output --outdir /data/planet4health/fepo_diagnostics \
  --years 1999 2022 --species sp_00 sp_01 sp_02 --thr 0.1 \
  --elevation /data/climos/mhm_input/climos/morph/dem_2024.nc
"""
from __future__ import annotations
import os
import argparse
import numpy as np
import pandas as pd
import xarray as xr

SPECIES = {"sp_00": "P. papatasi", "sp_01": "P. perniciosus", "sp_02": "P. sergenti", "sp_03": "P. tobbi"}
SEASON = range(4, 11)        # April-October
NORTH_LAT = 42.0


def load_elevation(path: str, like: xr.Dataset) -> np.ndarray | None:
    if not path or not os.path.exists(path):
        return None
    e = xr.open_dataset(path)
    v = [k for k in e.data_vars if e[k].ndim >= 2][0]   # elevation in m (mHM DEM, 1/512 deg), value of the nearest point
    da = e[v].squeeze(drop=True)
    la = [c for c in da.dims if c.lower().startswith("lat")][0]; lo = [c for c in da.dims if c.lower().startswith("lon")][0]
    da = da.rename({la: "lat", lo: "lon"}).sortby("lat")
    return da.sel(lat=like.lat, lon=like.lon, method="nearest", tolerance=0.005).values.astype("float32")


def wquantile(x: np.ndarray, w: np.ndarray, q: float) -> float:
    o = np.argsort(x); x, w = x[o], w[o]; c = np.cumsum(w)
    return float(x[np.searchsorted(c, q * c[-1])]) if c[-1] > 0 else np.nan


def one_year(path: str, year: int, species: list[str], thr: float, elev: np.ndarray | None):
    ds = xr.open_dataset(path)
    t = pd.to_datetime(ds.date.values); doy = t.dayofyear.values
    mid = np.array([np.nonzero((t.month == m) & (t.day == 15))[0][0] for m in range(1, 13)])
    sea = np.asarray(t.month.isin(SEASON))
    lat2 = np.broadcast_to(ds.lat.values[:, None], (ds.sizes["lat"], ds.sizes["lon"]))
    out, rows = {}, []
    for v in species:
        a = ds[v].values                                    # (date, lat, lon), NaN outside the peninsula
        valid = np.isfinite(a).all(0)
        s = a[sea]
        above = s >= thr
        hot_freq = np.where(valid, above.mean(0), np.nan)
        with np.errstate(invalid="ignore", divide="ignore"):
            hot_int = np.where(valid & above.any(0), np.where(above, s, 0).sum(0) / above.sum(0), np.nan)
        p_pres = np.where(valid, (1 - np.exp(-np.expm1(np.clip(s, 0, None)))).mean(0), np.nan)   # y = ln(1+d) -> d
        on = a >= thr
        anyon = on.any(0)
        first = np.where(anyon, doy[np.argmax(on, 0)], np.nan)
        last = np.where(anyon, doy[len(doy) - 1 - np.argmax(on[::-1], 0)], np.nan)
        active = np.where(valid, on.sum(0), np.nan).astype("float32")
        gap = np.where(anyon & valid, (last - first + 1) - on.sum(0), np.nan)
        mean_s = np.where(valid, s.mean(0), np.nan)
        out.update({f"{v}_mid15": (("month", "lat", "lon"), a[mid].astype("float32")),
                    f"{v}_hot_freq": (("lat", "lon"), hot_freq.astype("float32")),
                    f"{v}_hot_int": (("lat", "lon"), hot_int.astype("float32")),
                    f"{v}_p_pres": (("lat", "lon"), p_pres.astype("float32")),
                    f"{v}_season_start": (("lat", "lon"), first.astype("float32")),
                    f"{v}_season_end": (("lat", "lon"), last.astype("float32")),
                    f"{v}_active_days": (("lat", "lon"), active),
                    f"{v}_gap_days": (("lat", "lon"), gap.astype("float32")),
                    f"{v}_mean_apr_oct": (("lat", "lon"), mean_s.astype("float32"))})
        w = np.nan_to_num(mean_s); occ = valid & (mean_s >= thr)
        r = {"year": year, "species": v, "mean_density_apr_oct": np.nanmean(mean_s), "mean_p_pres_apr_oct": np.nanmean(p_pres),
             "mean_hot_freq": np.nanmean(hot_freq), "occupied_share": occ.sum() / valid.sum(),
             "mean_active_days": np.nanmean(np.where(anyon, active, np.nan)),
             "median_season_start": np.nanmedian(first), "median_season_end": np.nanmedian(last),
             "mean_gap_days": np.nanmean(gap), "share_north_42": w[lat2 >= NORTH_LAT].sum() / w.sum() if w.sum() else np.nan}
        if elev is not None:
            ok = valid & np.isfinite(elev)
            r["elev_weighted_m"] = float((w[ok] * elev[ok]).sum() / w[ok].sum()) if w[ok].sum() else np.nan
            o2 = ok & occ
            r["elev_q95_occupied_m"] = wquantile(elev[o2], w[o2], 0.95) if o2.any() else np.nan
        rows.append(r)
    m = xr.Dataset(out, coords={"month": np.arange(1, 13), "lat": ds.lat, "lon": ds.lon})
    m.attrs = {"description": f"FEPO diagnostics {year}, threshold {thr}", "source": os.path.basename(path)}
    return m, pd.DataFrame(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--indir", required=True); p.add_argument("--outdir", required=True)
    p.add_argument("--years", type=int, nargs=2, default=[1999, 2022])
    p.add_argument("--species", nargs="+", default=["sp_00", "sp_01", "sp_02"])
    p.add_argument("--thr", type=float, default=0.1); p.add_argument("--elevation", default=None)
    p.add_argument("--overwrite", action="store_true")
    a = p.parse_args()
    yd = os.path.join(a.outdir, "yearly"); os.makedirs(yd, exist_ok=True)
    elev, tabs = None, []
    for y in range(a.years[0], a.years[1] + 1):
        f = os.path.join(a.indir, f"FEPO_{y}.nc")
        if not os.path.exists(f):
            continue
        fc, fn = os.path.join(yd, f"diag_{y}.csv"), os.path.join(yd, f"diag_{y}.nc")
        if os.path.exists(fc) and os.path.exists(fn) and not a.overwrite:
            tabs.append(pd.read_csv(fc)); continue
        if elev is None and a.elevation:
            elev = load_elevation(a.elevation, xr.open_dataset(f))
        m, t = one_year(f, y, a.species, a.thr, elev)
        m.to_netcdf(fn + ".part"); os.replace(fn + ".part", fn)
        t.to_csv(fc, index=False); tabs.append(t)
        print(y, "done", flush=True)
    if tabs:
        allt = pd.concat(tabs).sort_values(["species", "year"])
        allt.to_csv(os.path.join(a.outdir, "diag_yearly.csv"), index=False)
        print(allt.to_string(index=False))


if __name__ == "__main__":
    main()
