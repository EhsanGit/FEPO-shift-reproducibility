#!/usr/bin/env python3
"""
FEPO spatio-temporal shift diagnostics
- Computes density-weighted centroid, northward front, and occupied area.
- Summarises daily -> monthly/yearly metrics for each species variable.
- Compares two years and reports shifts.
- Supports cached ROI mask, plots-only reruns, overwrite/skip-existing logic.

Example:
python fepo_spatiotemporal_shift_revised.py \
  --nc1 /data/planet4health/fepo_output/FEPO_2021.nc \
  --nc2 /data/planet4health/fepo_output/FEPO_2022.nc \
  --outdir /data/planet4health/fepo_shift_revised \
  --species sp_00 sp_01 sp_02 sp_03 \
  --thr 0.1 \
  --front_q 0.95 \
  --temporal_mode monthly_mid \
  --mid_day 15 \
  --region_shp <hydrobasins_ip>/iberian_peninsula_hydrobasins.shp \
  --cache_mask <hydrobasins_ip>/roi_mask_iberia.nc \
  --make_maps \
  --plot_midmonths \
  --plot_hotspots

Palette-testing rerun:
python fepo_spatiotemporal_shift_revised.py \
  --nc1 /data/planet4health/fepo_output/FEPO_2021.nc \
  --nc2 /data/planet4health/fepo_output/FEPO_2022.nc \
  --outdir /data/planet4health/fepo_shift_revised \
  --species sp_00 sp_01 sp_02 sp_03 \
  --thr 0.1 \
  --front_q 0.95 \
  --temporal_mode monthly_mid \
  --mid_day 15 \
  --region_shp <hydrobasins_ip>/iberian_peninsula_hydrobasins.shp \
  --cache_mask <hydrobasins_ip>/roi_mask_iberia.nc \
  --make_maps \
  --plot_midmonths \
  --plot_hotspots \
  --plots_only \
  --overwrite
"""

from __future__ import annotations

import os
import argparse
import warnings
import time
import logging

import numpy as np
import pandas as pd
import xarray as xr

import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from mpl_toolkits.axes_grid1 import make_axes_locatable

import cartopy.crs as ccrs
import cartopy.feature as cfeature


# -----------------------------
# Logging setup
# -----------------------------
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s | %(levelname)s | %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
)
log = logging.getLogger("fepo_shift")


# ============================================================
# Labels, palettes, fixed scales
# ============================================================
FEPO_VARIABLES = {
    "sp_00": "P. papatasi",
    "sp_01": "P. perniciosus",
    "sp_02": "P. sergenti",
    "sp_03": "P. tobbi",
}

LAND_FACE = "#e6e6e6"
OCEAN_FACE = "#dceef8"
LAKE_FACE = "#dceef8"

CMAP_ANNUAL = "YlGnBu"
CMAP_MONTHLY = "YlGnBu"
CMAP_HOTSPOT_FREQ = "cividis"
CMAP_HOTSPOT_INTENSITY = "YlGnBu"
CMAP_DIFF = "RdBu_r"

MONTHLY_LEVELS = np.arange(0.0, 5.0 + 0.5, 0.5)
HOTSPOT_FREQ_LEVELS = np.linspace(0.0, 1.0, 11)
DELTA_FREQ_LEVELS = np.arange(-0.2, 0.2 + 0.05, 0.05)


# -----------------------------
# Helpers
# -----------------------------
def should_make_file(path: str, overwrite: bool = False, skip_existing: bool = False) -> bool:
    if overwrite:
        return True
    if skip_existing and os.path.exists(path):
        log.info(f"Skipping existing file: {path}")
        return False
    return True


def transparent_bad_cmap(cmap_name="YlGnBu", n=10):
    base = plt.get_cmap(cmap_name, n)
    colors = base(np.arange(base.N))
    cmap = ListedColormap(colors)
    cmap.set_bad((1, 1, 1, 0))
    return cmap


def make_discrete_levels(vmin, vmax, step):
    return np.arange(vmin, vmax + step, step)


def get_discrete_norm_cmap(levels, cmap_name="YlGnBu"):
    levels = np.asarray(levels, dtype=float)
    n = len(levels) - 1
    cmap = transparent_bad_cmap(cmap_name, n=max(n, 2))
    norm = BoundaryNorm(levels, ncolors=cmap.N, clip=False)
    return cmap, norm


def reduce_tick_labels(levels, max_ticks=7):
    levels = np.asarray(levels)
    if len(levels) <= max_ticks:
        return levels
    stride = int(np.ceil(len(levels) / max_ticks))
    return levels[::stride]


def get_da_extent(da: xr.DataArray):
    lon = da["lon"].values
    lat = da["lat"].values
    return [
        float(np.nanmin(lon)),
        float(np.nanmax(lon)),
        float(np.nanmin(lat)),
        float(np.nanmax(lat)),
    ]


def infer_positive_levels(da: xr.DataArray, step: float):
    vmin = da.min(skipna=True).compute().item()
    vmax = da.max(skipna=True).compute().item()

    if not np.isfinite(vmin) or not np.isfinite(vmax):
        return np.array([0.0, step])

    vmin_plot = np.floor(vmin / step) * step
    vmax_plot = np.ceil(vmax / step) * step

    if np.isclose(vmin_plot, vmax_plot):
        vmax_plot = vmin_plot + step

    return make_discrete_levels(vmin_plot, vmax_plot, step)


def infer_symmetric_diff_levels(da: xr.DataArray, step: float = 0.05, max_abs_cap: float | None = None):
    vmax_abs = np.abs(da).max(skipna=True).compute().item()

    if not np.isfinite(vmax_abs):
        vmax_abs = step
    else:
        vmax_abs = float(np.ceil(vmax_abs / step) * step)
        vmax_abs = max(vmax_abs, step)

    if max_abs_cap is not None:
        vmax_abs = min(vmax_abs, max_abs_cap)

    return np.arange(-vmax_abs, vmax_abs + step, step)


# -----------------------------
# Map styling
# -----------------------------
def format_lon_label(x):
    x = int(round(x))
    if x < 0:
        return f"{abs(x)}°W"
    if x > 0:
        return f"{x}°E"
    return "0°"


def format_lat_label(y):
    y = int(round(y))
    if y < 0:
        return f"{abs(y)}°S"
    if y > 0:
        return f"{y}°N"
    return "0°"


def get_integer_geo_ticks(extent, nx=4, ny=4):
    xmin, xmax, ymin, ymax = extent

    xticks = np.linspace(np.floor(xmin), np.ceil(xmax), nx)
    yticks = np.linspace(np.floor(ymin), np.ceil(ymax), ny)

    xticks = np.unique(np.round(xticks).astype(int))
    yticks = np.unique(np.round(yticks).astype(int))

    return xticks, yticks


def apply_manual_geo_ticks(ax, extent, show_left=True, show_bottom=True, fontsize=8):
    xticks, yticks = get_integer_geo_ticks(extent, nx=4, ny=4)

    if show_bottom:
        ax.set_xticks(xticks, crs=ccrs.PlateCarree())
        ax.set_xticklabels([format_lon_label(x) for x in xticks], fontsize=fontsize)
    else:
        ax.set_xticks([], crs=ccrs.PlateCarree())

    if show_left:
        ax.set_yticks(yticks, crs=ccrs.PlateCarree())
        ax.set_yticklabels([format_lat_label(y) for y in yticks], fontsize=fontsize)
    else:
        ax.set_yticks([], crs=ccrs.PlateCarree())


def setup_map_ax(ax, extent=None, scale="10m"):
    ax.set_facecolor(OCEAN_FACE)

    ax.add_feature(
        cfeature.OCEAN.with_scale(scale),
        facecolor=OCEAN_FACE,
        edgecolor="none",
        zorder=0,
    )
    ax.add_feature(
        cfeature.LAND.with_scale(scale),
        facecolor=LAND_FACE,
        edgecolor="none",
        zorder=1,
    )
    ax.add_feature(
        cfeature.COASTLINE.with_scale(scale),
        linewidth=0.6,
        edgecolor="black",
        zorder=20,
    )
    ax.add_feature(
        cfeature.BORDERS.with_scale(scale),
        linewidth=0.4,
        edgecolor="dimgray",
        zorder=21,
    )

    if extent is not None:
        ax.set_extent(extent, crs=ccrs.PlateCarree())


def add_full_height_colorbar(ax, mappable, label=None, ticks=None):
    divider = make_axes_locatable(ax)
    cax = divider.append_axes("right", size="3.5%", pad=0.08, axes_class=plt.Axes)
    cb = plt.colorbar(mappable, cax=cax, ticks=ticks)
    if label is not None:
        cb.set_label(label, fontweight="bold", rotation=270, labelpad=18)
    return cb


# -----------------------------
# Shapefile masking
# -----------------------------
def build_regionmask_from_shp(shp_path: str):
    import geopandas as gpd
    import regionmask

    gdf = gpd.read_file(shp_path).to_crs("EPSG:4326")
    geom = gdf.geometry.unary_union
    reg = regionmask.Regions([geom], names=["roi"], abbrevs=["roi"])
    return reg


def apply_regionmask(ds: xr.Dataset, reg, lat_name="lat", lon_name="lon") -> xr.Dataset:
    mask = reg.mask(ds, lat_name=lat_name, lon_name=lon_name)
    inside = xr.where(mask == 0, True, False)
    return ds.where(inside)


def mask_from_shapefile_path(lat: xr.DataArray, lon: xr.DataArray, shp_path: str) -> xr.DataArray:
    import geopandas as gpd
    from matplotlib.path import Path

    gdf = gpd.read_file(shp_path).to_crs("EPSG:4326")
    geom = gdf.geometry.unary_union

    lon2d, lat2d = np.meshgrid(lon.values, lat.values)
    pts = np.column_stack([lon2d.ravel(), lat2d.ravel()])

    def poly_to_mask(poly):
        path = Path(np.asarray(poly.exterior.coords))
        return path.contains_points(pts)

    if geom.geom_type == "Polygon":
        inside = poly_to_mask(geom)
    else:
        inside = np.zeros(len(pts), dtype=bool)
        for poly in geom.geoms:
            inside |= poly_to_mask(poly)

    inside2d = inside.reshape(lat.size, lon.size)
    return xr.DataArray(
        inside2d,
        coords={"lat": lat, "lon": lon},
        dims=("lat", "lon"),
        name="roi_mask"
    )


def get_or_build_roi_mask(lat, lon, shp_path, cache_mask_path=None):
    if cache_mask_path and os.path.exists(cache_mask_path):
        log.info(f"Loading cached ROI mask: {cache_mask_path}")
        m = xr.open_dataarray(cache_mask_path).load()
        return m

    log.info(f"Building ROI mask from shapefile: {shp_path}")
    t0 = time.perf_counter()
    m = mask_from_shapefile_path(lat, lon, shp_path)
    log.info(f"ROI mask built in {time.perf_counter()-t0:.2f}s")

    if cache_mask_path:
        log.info(f"Saving ROI mask cache: {cache_mask_path}")
        m.to_netcdf(cache_mask_path)

    return m


# -----------------------------
# Core computations
# -----------------------------
def _ensure_time_datetime(ds: xr.Dataset, time_name: str = "date") -> xr.Dataset:
    if time_name not in ds.coords and time_name in ds.dims:
        ds = ds.assign_coords({time_name: ds[time_name]})

    t = ds[time_name]
    if np.issubdtype(t.dtype, np.datetime64):
        return ds

    units = t.attrs.get("units", "")
    if "since" in units and ("seconds" in units or "sec" in units):
        try:
            base = units.split("since")[1].strip()
            base = np.datetime64(base.replace(" ", "T"))
        except Exception:
            base = np.datetime64("1970-01-01T00:00:00")
        ds = ds.assign_coords({time_name: base + t.astype("timedelta64[s]")})
        return ds

    try:
        ds = ds.assign_coords({time_name: pd.to_datetime(t.values, unit="s")})
    except Exception:
        warnings.warn(f"Could not robustly decode time coordinate '{time_name}'. Leaving as-is.")
    return ds


def _grid_cell_area_km2(lat: xr.DataArray, lon: xr.DataArray) -> xr.DataArray:
    R = 6371.0
    lat_rad = np.deg2rad(lat)

    dlat = float(np.nanmedian(np.abs(np.diff(lat.values))))
    dlon = float(np.nanmedian(np.abs(np.diff(lon.values))))
    dlat_rad = np.deg2rad(dlat)
    dlon_rad = np.deg2rad(dlon)

    area_1d = (R ** 2) * dlat_rad * dlon_rad * np.cos(lat_rad)
    area_2d = area_1d.broadcast_like(
        xr.DataArray(
            np.empty((lat.size, lon.size)),
            coords={"lat": lat, "lon": lon},
            dims=("lat", "lon")
        )
    )
    area_2d.name = "cell_area_km2"
    return area_2d


def density_weighted_centroid(dens: xr.DataArray, lat: xr.DataArray, lon: xr.DataArray) -> xr.Dataset:
    w_lat = np.cos(np.deg2rad(lat))
    w_lat_2d = w_lat.broadcast_like(dens.isel({dens.dims[0]: 0}, drop=True))

    w = dens * w_lat_2d
    wsum = w.sum(dim=("lat", "lon"), skipna=True)

    lat_c = (w * lat).sum(dim=("lat", "lon"), skipna=True) / wsum
    lon_c = (w * lon).sum(dim=("lat", "lon"), skipna=True) / wsum

    return xr.Dataset({"lat_centroid": lat_c, "lon_centroid": lon_c, "mass": wsum})


def density_weighted_lat_quantile(
    dens: xr.DataArray,
    lat: xr.DataArray,
    lon: xr.DataArray,
    q: float = 0.95,
    thr: float | None = None
) -> xr.DataArray:
    if thr is not None:
        dens = dens.where(dens >= thr)

    w_lat = dens.sum(dim="lon", skipna=True)

    if (lat[1] - lat[0]) < 0:
        w_lat = w_lat.sel(lat=lat[::-1])
        lat_sorted = lat[::-1]
    else:
        lat_sorted = lat

    wsum = w_lat.sum(dim="lat", skipna=True)
    w_norm = w_lat / wsum

    cdf = w_norm.cumsum(dim="lat")
    ge = cdf >= q
    idx = ge.argmax(dim="lat")

    valid = wsum > 0
    lat_q = xr.where(valid, lat_sorted.isel(lat=idx), np.nan)
    lat_q.name = f"lat_front_q{int(q*100):02d}"
    return lat_q


def occupied_area_km2(
    dens: xr.DataArray,
    cell_area_km2: xr.DataArray,
    thr: float
) -> xr.DataArray:
    occ = xr.where(dens >= thr, cell_area_km2, 0.0)
    area = occ.sum(dim=("lat", "lon"), skipna=True)
    area.name = f"occupied_area_km2_thr{thr}"
    return area


def summarise_time_series(metrics: xr.Dataset, freq: str) -> pd.DataFrame:
    time_dim = [d for d in metrics.dims if d not in ("lat", "lon")][0]
    df = metrics.to_dataframe().reset_index()
    df[time_dim] = pd.to_datetime(df[time_dim])
    df = df.set_index(time_dim).sort_index()
    out = df.resample(freq).mean(numeric_only=True)
    out.index.name = "time"
    return out.reset_index()


# -----------------------------
# Pipeline for one NC file
# -----------------------------
def apply_temporal_sampling(
    dens: xr.DataArray,
    mode: str = "daily",
    time_name: str = "date",
    month_freq: str = "MS",
    mid_day: int = 15,
) -> xr.DataArray:
    mode = (mode or "daily").lower()

    if mode == "daily":
        return dens
    if mode == "monthly_mean":
        return dens.resample({time_name: month_freq}).mean(skipna=True)
    if mode == "monthly_max":
        return dens.resample({time_name: month_freq}).max(skipna=True)
    if mode == "monthly_mid":
        t = pd.to_datetime(dens[time_name].values)
        mask = pd.DatetimeIndex(t).day == mid_day
        return dens.sel({time_name: mask})
    if mode == "monthly_first":
        return dens.resample({time_name: month_freq}).first()
    if mode == "monthly_last":
        return dens.resample({time_name: month_freq}).last()

    raise ValueError(
        f"Unknown temporal mode '{mode}'. "
        f"Valid: daily, monthly_mean, monthly_max, monthly_mid, monthly_first, monthly_last"
    )


def compute_metrics_for_file(
    nc_path: str,
    species_vars: list[str],
    thr: float,
    front_q: float,
    chunks_time: int = 31,
    time_name: str = "date",
    temporal_mode: str = "daily",
    mid_day: int = 15,
    region_shp: str | None = None,
    roi_mask: xr.DataArray | None = None,
    cache_mask_path: str | None = None,
) -> dict[str, xr.Dataset]:
    log.info("")
    log.info(f"Opening NetCDF: {nc_path}")
    t0 = time.perf_counter()

    ds = xr.open_dataset(
        nc_path,
        decode_times=True,
        chunks="auto",
    )

    if time_name in ds.dims:
        ds = ds.chunk({time_name: chunks_time})

    log.info("Dataset opened")
    log.info(f"Dataset dims: {dict(ds.sizes)}")

    ds = _ensure_time_datetime(ds, time_name=time_name)
    log.info(f"Time decoded. time dtype={ds[time_name].dtype}, ntime={ds.sizes.get(time_name)}")

    if "lat" not in ds.coords or "lon" not in ds.coords:
        raise KeyError("Expected coordinates 'lat' and 'lon' in the dataset.")

    lat = ds["lat"]
    lon = ds["lon"]

    if roi_mask is None and region_shp is not None:
        log.info(f"Preparing ROI mask from shapefile: {region_shp}")
        tmask = time.perf_counter()
        roi_mask = get_or_build_roi_mask(lat, lon, region_shp, cache_mask_path=cache_mask_path)
        try:
            roi_mask = roi_mask.load()
        except Exception:
            pass
        log.info(f"ROI mask ready in {time.perf_counter() - tmask:.2f}s")

    if roi_mask is not None:
        roi_mask = roi_mask.sel(lat=lat, lon=lon)
        ds = ds.where(roi_mask)
        log.info("ROI mask applied to dataset")

    cell_area = _grid_cell_area_km2(lat, lon)
    log.info("Computed grid cell areas (km^2)")
    log.info(f"lat size={lat.size}, lon size={lon.size}")

    out: dict[str, xr.Dataset] = {}

    for v in species_vars:
        log.info(f"--- Species variable: {v} ---")
        t_species = time.perf_counter()

        if v not in ds.data_vars:
            warnings.warn(f"Variable '{v}' not found in {nc_path}. Skipping.")
            continue

        dens = ds[v].astype("float32")
        log.info(f"{v}: loaded dens as float32; dims={dens.dims}; shape={dens.shape}")

        dens = dens.where(dens >= 0)
        log.info(f"{v}: applied negative->NaN filter")

        before_n = dens.sizes.get(time_name, None)
        dens = apply_temporal_sampling(dens, mode=temporal_mode, time_name=time_name, mid_day=mid_day)
        after_n = dens.sizes.get(time_name, None)
        log.info(f"{v}: temporal_mode={temporal_mode} | ntime {before_n} -> {after_n}")

        t_step = time.perf_counter()
        cent = density_weighted_centroid(dens, lat=lat, lon=lon)
        log.info(f"{v}: centroid computed in {time.perf_counter() - t_step:.1f}s")

        t_step = time.perf_counter()
        front = density_weighted_lat_quantile(dens, lat=lat, lon=lon, q=front_q, thr=thr)
        log.info(f"{v}: front(q={front_q}) computed in {time.perf_counter() - t_step:.1f}s")

        t_step = time.perf_counter()
        area = occupied_area_km2(dens, cell_area_km2=cell_area, thr=thr)
        log.info(f"{v}: occupied area(thr={thr}) computed in {time.perf_counter() - t_step:.1f}s")

        metrics = xr.Dataset(
            {
                "lat_centroid": cent["lat_centroid"],
                "lon_centroid": cent["lon_centroid"],
                "mass": cent["mass"],
                f"lat_front_q{int(front_q * 100):02d}": front,
                f"occupied_area_km2_thr{thr}": area,
            }
        )

        metrics.attrs["source_file"] = os.path.basename(nc_path)
        metrics.attrs["species_var"] = v
        metrics.attrs["threshold"] = float(thr)
        metrics.attrs["front_quantile"] = float(front_q)
        metrics.attrs["temporal_mode"] = str(temporal_mode)
        metrics.attrs["mid_day"] = int(mid_day)
        if region_shp is not None:
            metrics.attrs["region_shp"] = str(region_shp)
        if cache_mask_path is not None:
            metrics.attrs["mask_cache"] = str(cache_mask_path)

        log.info(f"{v}: metrics dataset assembled; variables={list(metrics.data_vars)}")
        log.info(f"{v}: done in {time.perf_counter() - t_species:.1f}s")

        out[v] = metrics

    try:
        ds.close()
    except Exception:
        pass

    log.info(f"Finished file {nc_path} in {time.perf_counter() - t0:.1f}s")
    log.info("-" * 80)
    log.info("")
    return out


def compare_years(
    m1: dict[str, xr.Dataset],
    m2: dict[str, xr.Dataset],
    label1: str,
    label2: str,
    thr: float,
    front_q: float
) -> pd.DataFrame:
    rows = []
    front_name = f"lat_front_q{int(front_q*100):02d}"
    area_name = f"occupied_area_km2_thr{thr}"

    for v in sorted(set(m1.keys()).intersection(m2.keys())):
        time_dim = [d for d in m1[v].dims if d not in ("lat", "lon")][0]
        y1 = m1[v].mean(dim=time_dim, skipna=True)
        time_dim2 = [d for d in m2[v].dims if d not in ("lat", "lon")][0]
        y2 = m2[v].mean(dim=time_dim2, skipna=True)

        dlat_c = float(y2["lat_centroid"] - y1["lat_centroid"])
        dlon_c = float(y2["lon_centroid"] - y1["lon_centroid"])
        dfront = float(y2[front_name] - y1[front_name])
        darea = float(y2[area_name] - y1[area_name])

        rows.append({
            "species_var": v,
            f"{label1}_lat_centroid": float(y1["lat_centroid"]),
            f"{label2}_lat_centroid": float(y2["lat_centroid"]),
            "delta_lat_centroid_deg": dlat_c,
            f"{label1}_lon_centroid": float(y1["lon_centroid"]),
            f"{label2}_lon_centroid": float(y2["lon_centroid"]),
            "delta_lon_centroid_deg": dlon_c,
            f"{label1}_{front_name}": float(y1[front_name]),
            f"{label2}_{front_name}": float(y2[front_name]),
            f"delta_{front_name}_deg": dfront,
            f"{label1}_{area_name}": float(y1[area_name]),
            f"{label2}_{area_name}": float(y2[area_name]),
            f"delta_{area_name}": darea,
        })

    return pd.DataFrame(rows)


# -----------------------------
# Plotting
# -----------------------------
def plot_timeseries(df: pd.DataFrame, out_png: str, title: str | None = None):
    plt.figure(figsize=(12, 4))
    for col in df.columns:
        if col == "time":
            continue
        plt.plot(df["time"], df[col], label=col)
    if title:
        plt.title(title)
    plt.xlabel("Time")
    plt.ylabel("Value")
    plt.legend(ncol=3, fontsize=8)
    plt.tight_layout()
    plt.savefig(out_png, dpi=200)
    plt.close()


def plot_annual_mean_map(
    ds: xr.Dataset,
    varname: str,
    out_png: str,
    title: str,
    cmap_name: str = CMAP_ANNUAL,
    step: float = 0.5,
    extent=None,
    cbar_label: str = "Density of sandfly species [Log scale]",
    roi_mask: xr.DataArray | None = None,
):
    log.info(f"[MAP] Annual mean map start: {varname}")

    dens = ds[varname].mean(dim="date", skipna=True)

    if roi_mask is not None:
        roi_mask_local = roi_mask.sel(lat=dens["lat"], lon=dens["lon"])
        dens = dens.where(roi_mask_local)

    dens = dens.load()
    levels = infer_positive_levels(dens, step=step)
    cmap, norm = get_discrete_norm_cmap(levels, cmap_name=cmap_name)

    if extent is None:
        extent = get_da_extent(dens)

    fig = plt.figure(figsize=(10, 6))
    ax = plt.axes(projection=ccrs.PlateCarree())

    setup_map_ax(ax, extent=extent, scale="110m")
    apply_manual_geo_ticks(ax, extent, show_left=True, show_bottom=True, fontsize=9)

    im = dens.plot(
        ax=ax,
        transform=ccrs.PlateCarree(),
        cmap=cmap,
        norm=norm,
        add_colorbar=False,
        zorder=5,
    )

    ax.set_xlabel("")
    ax.set_ylabel("")

    ticks = reduce_tick_labels(levels, max_ticks=7)
    add_full_height_colorbar(ax, im, ticks=ticks, label=cbar_label)

    ax.set_title(title)
    plt.savefig(out_png, dpi=300)
    plt.close()

    log.info(f"[MAP] Annual mean map saved: {out_png}")


def plot_da_map(
    da: xr.DataArray,
    out_png: str,
    title: str,
    cmap_name: str,
    levels,
    extent=None,
    cbar_label: str | None = None,
    roi_mask: xr.DataArray | None = None,
):
    log.info(f"[MAP] Single map start: {title}")

    cmap, norm = get_discrete_norm_cmap(levels, cmap_name=cmap_name)

    if extent is None:
        extent = get_da_extent(da)

    fig = plt.figure(figsize=(10, 6))
    ax = plt.axes(projection=ccrs.PlateCarree())

    setup_map_ax(ax, extent=extent, scale="10m")
    apply_manual_geo_ticks(ax, extent, show_left=True, show_bottom=True, fontsize=9)

    im = da.plot(
        ax=ax,
        transform=ccrs.PlateCarree(),
        cmap=cmap,
        norm=norm,
        add_colorbar=False,
        zorder=5,
    )

    ax.set_xlabel("")
    ax.set_ylabel("")

    ticks = reduce_tick_labels(levels, max_ticks=7)
    add_full_height_colorbar(ax, im, ticks=ticks, label=cbar_label)

    ax.set_title(title)
    plt.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close()

    log.info(f"[MAP] Single map saved: {out_png}")


def plot_monthly_mid_4x3(
    ds: xr.Dataset,
    var: str,
    out_png: str,
    thr: float | None = None,
    time_name: str = "date",
    mid_day: int = 15,
    roi_mask: xr.DataArray | None = None,
    title_prefix: str = "",
):
    species_label = FEPO_VARIABLES.get(var, var)

    log.info("========================================================")
    log.info(f"[4x3] Start plotting: {title_prefix}{species_label}")
    log.info("========================================================")

    t0 = time.perf_counter()

    da = ds[var].astype("float32")
    da = da.where(da >= 0)
    log.info(f"[4x3] Data loaded and cleaned for {var}")

    t = pd.to_datetime(da[time_name].values)
    idx = pd.DatetimeIndex(t)

    da_mid = da.sel({time_name: idx.day == mid_day})
    n_mid = da_mid.sizes.get(time_name, 0)
    log.info(f"[4x3] Found {n_mid} direct mid-day slices")

    picked = []
    panel_months = []

    if n_mid >= 12:
        months_found = pd.DatetimeIndex(pd.to_datetime(da_mid[time_name].values)).month
        for m in range(1, 13):
            sel = da_mid.sel({time_name: months_found == m})
            if sel.sizes.get(time_name, 0) > 0:
                picked.append(sel.isel({time_name: 0}))
                panel_months.append(m)
    else:
        for m in range(1, 13):
            this_month = da.sel({time_name: idx.month == m})
            if this_month.sizes.get(time_name, 0) == 0:
                continue

            days = pd.DatetimeIndex(pd.to_datetime(this_month[time_name].values)).day
            nearest = int(days[np.argmin(np.abs(days - mid_day))])

            sel = this_month.sel({
                time_name: pd.DatetimeIndex(pd.to_datetime(this_month[time_name].values)).day == nearest
            })

            picked.append(sel.isel({time_name: 0}))
            panel_months.append(m)

        log.info(f"[4x3] Nearest-day fallback used for months: {panel_months}")

    if len(picked) == 0:
        log.warning(f"[4x3] No monthly slices available for {var}. Skipping figure.")
        return

    da_stack = xr.concat(picked, dim="panel")
    da_stack = da_stack.assign_coords(panel=("panel", panel_months))

    if roi_mask is not None:
        roi_mask_local = roi_mask.sel(lat=da_stack["lat"], lon=da_stack["lon"])
        da_stack = da_stack.where(roi_mask_local)
        log.info("[4x3] ROI mask applied after monthly subsetting")

    if thr is not None:
        da_stack = da_stack.where(da_stack >= thr)
        log.info(f"[4x3] Threshold applied: dens >= {thr}")

    log.info(f"[4x3] Loading reduced monthly stack into memory for {var}")
    t_load = time.perf_counter()
    da_stack = da_stack.load()
    log.info(f"[4x3] Reduced stack loaded in {time.perf_counter() - t_load:.2f}s")

    extent = get_da_extent(da_stack.isel(panel=0))

    levels = MONTHLY_LEVELS
    cmap, norm = get_discrete_norm_cmap(levels, cmap_name=CMAP_MONTHLY)
    ticks = reduce_tick_labels(levels, max_ticks=7)

    log.info(f"[4x3] Preparation finished in {time.perf_counter() - t0:.2f}s")

    fig, axes = plt.subplots(
        4, 3,
        figsize=(12, 12),
        subplot_kw={"projection": ccrs.PlateCarree()}
    )
    axes = axes.ravel()

    im = None

    for i in range(12):
        ax = axes[i]
        row, col = divmod(i, 3)

        if i >= len(panel_months):
            ax.set_axis_off()
            continue

        month = panel_months[i]
        frame = da_stack.isel(panel=i)

        setup_map_ax(ax, extent=extent, scale="10m")

        im = frame.plot(
            ax=ax,
            transform=ccrs.PlateCarree(),
            cmap=cmap,
            norm=norm,
            add_colorbar=False,
            zorder=5,
        )

        ax.set_xlabel("")
        ax.set_ylabel("")

        apply_manual_geo_ticks(
            ax,
            extent,
            show_left=(col == 0),
            show_bottom=(row == 3),
            fontsize=8,
        )

        ax.set_title(f"{title_prefix}{species_label} | m={month:02d} | d≈{mid_day}", fontsize=9)

    fig.subplots_adjust(left=0.07, right=0.88, bottom=0.07, top=0.95, wspace=0.06, hspace=0.14)
    cax = fig.add_axes([0.895, 0.08, 0.018, 0.84])
    cb = fig.colorbar(im, cax=cax, ticks=ticks)
    cb.set_label("Density of sandfly species [Log scale]", fontweight="bold", rotation=270, labelpad=18)

    plt.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close()

    log.info(f"[4x3] Figure saved: {out_png}")
    log.info(f"[4x3] Total time for {title_prefix}{species_label}: {time.perf_counter() - t0:.2f}s")
    log.info("========================================================")
    

# -----------------------------
# Hotspot maps
# -----------------------------
def hotspot_frequency(ds: xr.Dataset, var: str, thr: float, time_name="date", roi_mask=None) -> xr.DataArray:
    da = ds[var].where(ds[var] >= 0)

    if roi_mask is not None:
        roi_mask_local = roi_mask.sel(lat=da["lat"], lon=da["lon"])
        da = da.where(roi_mask_local)

    hotspot = xr.where(da >= thr, 1.0, 0.0)
    hotspot = hotspot.where(da.notnull())

    freq = hotspot.mean(dim=time_name, skipna=True)
    freq.name = f"{var}_freq_ge_{thr}"
    return freq


def debug_hotspot_support(ds, var, thr, time_name="date", roi_mask=None):
    da = ds[var].where(ds[var] >= 0)

    if roi_mask is not None:
        roi_mask_local = roi_mask.sel(lat=da["lat"], lon=da["lon"])
        da = da.where(roi_mask_local)

    hotspot = xr.where(da >= thr, 1.0, 0.0).where(da.notnull())
    freq = hotspot.mean(dim=time_name, skipna=True)
    n_valid = da.notnull().sum(dim=time_name)
    n_hot = hotspot.sum(dim=time_name, skipna=True)

    print("Cells with any valid data:", int((n_valid > 0).sum().item()))
    print("Cells with no valid data:", int((n_valid == 0).sum().item()))
    print("Cells with freq == 0 and valid data:", int(((freq == 0) & (n_valid > 0)).sum().item()))
    print("Cells with freq NaN and no valid data:", int((freq.isnull() & (n_valid == 0)).sum().item()))
    print("Bad cells (freq == 0 but n_valid == 0):", int(((freq == 0) & (n_valid == 0)).sum().item()))

    return xr.Dataset({
        "freq": freq,
        "n_valid": n_valid,
        "n_hot": n_hot,
    })
# dbg = debug_hotspot_support(ds, var="sp_01", thr=0.1, roi_mask=roi_mask)

def hotspot_intensity(
    ds: xr.Dataset,
    var: str,
    thr: float,
    time_name: str = "date",
    roi_mask=None
) -> xr.DataArray:
    da = ds[var].where(ds[var] >= 0)

    if roi_mask is not None:
        roi_mask_local = roi_mask.sel(lat=da["lat"], lon=da["lon"])
        da = da.where(roi_mask_local)

    inten = da.where(da >= thr)
    inten = inten.mean(dim=time_name, skipna=True)
    inten = inten.where(da.notnull().any(dim=time_name))

    inten.name = f"{var}_mean_cond_ge_{thr}"
    return inten


# -----------------------------
# Main
# -----------------------------
def main():
    p = argparse.ArgumentParser()
    p.add_argument("--nc1", required=True, help="First NetCDF (e.g., FEPO_2021.nc)")
    p.add_argument("--nc2", required=True, help="Second NetCDF (e.g., FEPO_2022.nc)")
    p.add_argument("--outdir", required=True, help="Output directory")
    p.add_argument("--species", nargs="+", default=["sp_00", "sp_01", "sp_02", "sp_03"])
    p.add_argument("--thr", type=float, default=0.1, help="Density threshold for occupied area / hotspot frequency")
    p.add_argument("--front_q", type=float, default=0.95, help="Quantile for northward front latitude")
    p.add_argument("--chunks_time", type=int, default=31, help="Time chunk size for dask")

    p.add_argument(
        "--temporal_mode",
        type=str,
        default="daily",
        choices=["daily", "monthly_mean", "monthly_max", "monthly_mid", "monthly_first", "monthly_last"],
        help="Temporal aggregation/sampling mode."
    )
    p.add_argument(
        "--mid_day",
        type=int,
        default=15,
        help="Day-of-month used for monthly_mid."
    )

    p.add_argument(
        "--region_shp",
        type=str,
        default=None,
        help="Optional shapefile defining spatial analysis domain."
    )
    p.add_argument(
        "--cache_mask",
        type=str,
        default=None,
        help="Optional path to cache ROI mask as NetCDF."
    )

    p.add_argument("--make_maps", action="store_true", help="Create annual-mean density maps.")
    p.add_argument("--plot_midmonths", action="store_true", help="Plot 4x3 mid-month maps.")
    p.add_argument("--plot_hotspots", action="store_true", help="Plot hotspot maps.")

    p.add_argument("--overwrite", action="store_true", help="Overwrite existing outputs.")
    p.add_argument("--skip_existing", action="store_true", help="Skip outputs that already exist.")
    p.add_argument("--plots_only", action="store_true", help="Skip metric computation and only create plots.")

    args = p.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    label1 = os.path.splitext(os.path.basename(args.nc1))[0]
    label2 = os.path.splitext(os.path.basename(args.nc2))[0]

    roi_mask = None
    if args.region_shp is not None:
        log.info("Preparing ROI mask (built once, reused everywhere)...")
        tmp = xr.open_dataset(args.nc1, decode_times=True, chunks="auto")
        tmp = _ensure_time_datetime(tmp, time_name="date")
        roi_mask = get_or_build_roi_mask(tmp["lat"], tmp["lon"], args.region_shp, cache_mask_path=args.cache_mask)
        try:
            roi_mask = roi_mask.load()
        except Exception:
            pass
        tmp.close()
        log.info("ROI mask ready.")

    m1, m2 = {}, {}

    if not args.plots_only:
        m1 = compute_metrics_for_file(
            args.nc1,
            args.species,
            thr=args.thr,
            front_q=args.front_q,
            chunks_time=args.chunks_time,
            temporal_mode=args.temporal_mode,
            mid_day=args.mid_day,
            region_shp=args.region_shp,
            roi_mask=roi_mask,
            cache_mask_path=args.cache_mask,
        )

        m2 = compute_metrics_for_file(
            args.nc2,
            args.species,
            thr=args.thr,
            front_q=args.front_q,
            chunks_time=args.chunks_time,
            temporal_mode=args.temporal_mode,
            mid_day=args.mid_day,
            region_shp=args.region_shp,
            roi_mask=roi_mask,
            cache_mask_path=args.cache_mask,
        )
    else:
        log.info("plots_only=True -> skipping metric computation")

    if not args.plots_only:
        log.info("Writing per-year metrics CSVs...")

        for v, met in m1.items():
            daily_csv = os.path.join(args.outdir, f"{label1}_{v}_daily_metrics.csv")
            monthly_csv = os.path.join(args.outdir, f"{label1}_{v}_monthly_metrics.csv")

            if should_make_file(daily_csv, overwrite=args.overwrite, skip_existing=args.skip_existing):
                log.info(f"[{label1}] Writing daily metrics for {v} ...")
                t = time.perf_counter()
                df_daily = met.compute().to_dataframe().reset_index()
                df_daily.to_csv(daily_csv, index=False)
                log.info(f"[{label1}] Daily metrics for {v} written in {time.perf_counter()-t:.1f}s")

            if should_make_file(monthly_csv, overwrite=args.overwrite, skip_existing=args.skip_existing):
                log.info(f"[{label1}] Writing monthly summary for {v} ...")
                t = time.perf_counter()
                df_month = summarise_time_series(met.compute(), freq="MS")
                df_month.to_csv(monthly_csv, index=False)
                log.info(f"[{label1}] Monthly summary for {v} written in {time.perf_counter()-t:.1f}s")

        for v, met in m2.items():
            daily_csv = os.path.join(args.outdir, f"{label2}_{v}_daily_metrics.csv")
            monthly_csv = os.path.join(args.outdir, f"{label2}_{v}_monthly_metrics.csv")

            if should_make_file(daily_csv, overwrite=args.overwrite, skip_existing=args.skip_existing):
                log.info(f"[{label2}] Writing daily metrics for {v} ...")
                t = time.perf_counter()
                df_daily = met.compute().to_dataframe().reset_index()
                df_daily.to_csv(daily_csv, index=False)
                log.info(f"[{label2}] Daily metrics for {v} written in {time.perf_counter()-t:.1f}s")

            if should_make_file(monthly_csv, overwrite=args.overwrite, skip_existing=args.skip_existing):
                log.info(f"[{label2}] Writing monthly summary for {v} ...")
                t = time.perf_counter()
                df_month = summarise_time_series(met.compute(), freq="MS")
                df_month.to_csv(monthly_csv, index=False)
                log.info(f"[{label2}] Monthly summary for {v} written in {time.perf_counter()-t:.1f}s")

        log.info("Computing year-to-year comparison table...")
        t = time.perf_counter()
        df_cmp = compare_years(m1, m2, label1=label1, label2=label2, thr=args.thr, front_q=args.front_q)
        cmp_path = os.path.join(args.outdir, f"shift_summary_{label1}_vs_{label2}.csv")

        if should_make_file(cmp_path, overwrite=args.overwrite, skip_existing=args.skip_existing):
            df_cmp.to_csv(cmp_path, index=False)
            log.info(f"Comparison CSV written in {time.perf_counter()-t:.1f}s: {cmp_path}")
    else:
        log.info("plots_only=True -> skipping metrics CSV writing and comparison table")

    if args.plot_midmonths or args.plot_hotspots or args.make_maps:
        needed_vars = [v for v in args.species]

        log.info("Opening datasets for plotting...")
        t0 = time.perf_counter()
        ds1 = xr.open_dataset(args.nc1, decode_times=True)[needed_vars]
        log.info(f"Plot dataset 1 opened in {time.perf_counter() - t0:.2f}s")

        t0 = time.perf_counter()
        ds2 = xr.open_dataset(args.nc2, decode_times=True)[needed_vars]
        log.info(f"Plot dataset 2 opened in {time.perf_counter() - t0:.2f}s")

        t0 = time.perf_counter()
        ds1 = _ensure_time_datetime(ds1, "date")
        ds2 = _ensure_time_datetime(ds2, "date")
        log.info(f"Time preparation done in {time.perf_counter() - t0:.2f}s")

        if roi_mask is not None:
            log.info("ROI mask prepared and will be applied locally inside plotting functions.")

        for v in args.species:
            if v not in ds1.data_vars or v not in ds2.data_vars:
                log.warning(f"Skipping plotting for {v} (not found in one of the files).")
                continue

            species_label = FEPO_VARIABLES.get(v, v)
            log.info(f"[PLOT] Working on {v} ({species_label})")

            if args.make_maps:
                log.info(f"[PLOT] Annual mean maps for {v}")

                out_png = os.path.join(args.outdir, f"{label1}_{v}_annual_mean.png")
                if should_make_file(out_png, overwrite=args.overwrite, skip_existing=args.skip_existing):
                    plot_annual_mean_map(
                        ds1,
                        v,
                        out_png,
                        title=f"{label1} {species_label} annual mean (ROI)" if roi_mask is not None else f"{label1} {species_label} annual mean",
                        cmap_name=CMAP_ANNUAL,
                        step=0.5,
                        roi_mask=roi_mask,
                    )

                out_png = os.path.join(args.outdir, f"{label2}_{v}_annual_mean.png")
                if should_make_file(out_png, overwrite=args.overwrite, skip_existing=args.skip_existing):
                    plot_annual_mean_map(
                        ds2,
                        v,
                        out_png,
                        title=f"{label2} {species_label} annual mean (ROI)" if roi_mask is not None else f"{label2} {species_label} annual mean",
                        cmap_name=CMAP_ANNUAL,
                        step=0.5,
                        roi_mask=roi_mask,
                    )

            if args.plot_midmonths:
                log.info(f"[PLOT] Monthly 4x3 maps for {v}")

                out_png = os.path.join(args.outdir, f"{label1}_{v}_midmonths_4x3.png")
                if should_make_file(out_png, overwrite=args.overwrite, skip_existing=args.skip_existing):
                    log.info(f"[PLOT] Calling plot_monthly_mid_4x3 for {label1} {v}")
                    plot_monthly_mid_4x3(
                        ds1,
                        v,
                        out_png,
                        thr=args.thr,
                        mid_day=args.mid_day,
                        roi_mask=roi_mask,
                        title_prefix=f"{label1} ",
                    )
                    log.info(f"[PLOT] Finished plot_monthly_mid_4x3 for {label1} {v}")

                out_png = os.path.join(args.outdir, f"{label2}_{v}_midmonths_4x3.png")
                if should_make_file(out_png, overwrite=args.overwrite, skip_existing=args.skip_existing):
                    log.info(f"[PLOT] Calling plot_monthly_mid_4x3 for {label2} {v}")
                    plot_monthly_mid_4x3(
                        ds2,
                        v,
                        out_png,
                        thr=args.thr,
                        mid_day=args.mid_day,
                        roi_mask=roi_mask,
                        title_prefix=f"{label2} ",
                    )
                    log.info(f"[PLOT] Finished plot_monthly_mid_4x3 for {label2} {v}")

            if args.plot_hotspots:
                log.info(f"[PLOT] Hotspot maps for {v}")

                f1 = hotspot_frequency(ds1, v, args.thr, roi_mask=roi_mask)
                f2 = hotspot_frequency(ds2, v, args.thr, roi_mask=roi_mask)
                inten1 = hotspot_intensity(ds1, v, args.thr, roi_mask=roi_mask)
                inten2 = hotspot_intensity(ds2, v, args.thr, roi_mask=roi_mask)
                dfreq = f2 - f1

                inten1_levels = infer_positive_levels(inten1, step=0.5)
                inten2_levels = infer_positive_levels(inten2, step=0.5)

                out_png = os.path.join(args.outdir, f"{label1}_{v}_hotspot_freq.png")
                if should_make_file(out_png, overwrite=args.overwrite, skip_existing=args.skip_existing):
                    plot_da_map(
                        f1,
                        out_png,
                        title=f"{label1} {species_label} hotspot frequency (>= {args.thr})",
                        cmap_name=CMAP_HOTSPOT_FREQ,
                        levels=HOTSPOT_FREQ_LEVELS,
                        cbar_label="Hotspot frequency [-]",
                        roi_mask=None,
                    )

                out_png = os.path.join(args.outdir, f"{label2}_{v}_hotspot_freq.png")
                if should_make_file(out_png, overwrite=args.overwrite, skip_existing=args.skip_existing):
                    plot_da_map(
                        f2,
                        out_png,
                        title=f"{label2} {species_label} hotspot frequency (>= {args.thr})",
                        cmap_name=CMAP_HOTSPOT_FREQ,
                        levels=HOTSPOT_FREQ_LEVELS,
                        cbar_label="Hotspot frequency [-]",
                        roi_mask=None,
                    )

                out_png = os.path.join(args.outdir, f"{label1}_{v}_hotspot_intensity.png")
                if should_make_file(out_png, overwrite=args.overwrite, skip_existing=args.skip_existing):
                    plot_da_map(
                        inten1,
                        out_png,
                        title=f"{label1} {species_label} hotspot intensity (conditional mean >= {args.thr})",
                        cmap_name=CMAP_HOTSPOT_INTENSITY,
                        levels=inten1_levels,
                        cbar_label="Hotspot intensity [Log scale]",
                        roi_mask=None,
                    )

                out_png = os.path.join(args.outdir, f"{label2}_{v}_hotspot_intensity.png")
                if should_make_file(out_png, overwrite=args.overwrite, skip_existing=args.skip_existing):
                    plot_da_map(
                        inten2,
                        out_png,
                        title=f"{label2} {species_label} hotspot intensity (conditional mean >= {args.thr})",
                        cmap_name=CMAP_HOTSPOT_INTENSITY,
                        levels=inten2_levels,
                        cbar_label="Hotspot intensity [Log scale]",
                        roi_mask=None,
                    )

                out_png = os.path.join(args.outdir, f"{v}_delta_hotspot_freq_{label1}_to_{label2}.png")
                if should_make_file(out_png, overwrite=args.overwrite, skip_existing=args.skip_existing):
                    plot_da_map(
                        dfreq,
                        out_png,
                        title=f"{species_label} Δ hotspot frequency ({label2} - {label1}) (>= {args.thr})",
                        cmap_name=CMAP_DIFF,
                        levels=DELTA_FREQ_LEVELS,
                        cbar_label="Δ hotspot frequency [-]",
                        roi_mask=None,
                    )

        try:
            ds1.close()
            ds2.close()
        except Exception:
            pass

    print("Done.")


if __name__ == "__main__":
    main()