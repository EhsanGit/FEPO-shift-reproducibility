"""Collect the plotting-stage data of all figures and tables into data/maps/ and data/tables/.

The figure and table scripts in scripts/ read only these files, which are part of the repository.
They are derived from the FEPO output (doi:10.5281/zenodo.24108130) by the analysis in pipeline/.
Run this script again only if the analysis is redone.

Inputs (folders of the analysis output under --src; on EVE /data/planet4health, after
pipeline/run_pipeline.py the folder work/):
    fepo_diagnostics_thr1/        yearly/diag_<year>.nc, diag_yearly.csv, elevation_trend.csv
    fepo_shift_multiyear_thr<t>/  metrics_yearly.csv, trends.csv (t = 0.5, 1, 2)
    fepo_hotspot_clusters/        clusters.nc and the cluster, hotspot, profile and FDR tables
    fepo_sensitivity/             sensitivity tables, buffer10/ and buffer40/
    fepo_period_length/           period_length.csv
    fepo_wet_dry/                 wet_dry_*.csv, jackknife_trends.csv
    fepo_climate_drivers/         drivers_*.csv, climate_trend.csv, yearly/clim_<year>.nc
The climate files need the FEPO input fields, which are not public. If a climate file is missing
under --src, the file already in data/ is kept.

Outputs:
    data/maps/change_maps.nc      change of the mean April-October log density, early to late period (Fig. 1)
    data/maps/clusters.nc         hotspot frequency, cluster labels and density change (Figs. 3, 4, D2)
    data/maps/mean_density.nc     mean April-October log density over all years, cells with output (Figs. D1, D2)
    data/maps/phenology.nc        log density of P. perniciosus on the 15th of each month, mean over the years (Fig. D4)
    data/maps/climate_change.nc   change of temperature, precipitation and soil water of the model input (Fig. D3)
    data/tables/*.csv             tables of the analysis (see data/README_data.md)
    data/inputs.txt               source of every file with its MD5 checksum
With --static (on EVE only), also the two fixed fields that pipeline/ needs besides the FEPO output:
    data/static/roi_mask_iberia.nc     Iberian Peninsula mask on the FEPO grid (HydroBASINS outline)
    data/static/elevation.nc           elevation of the mHM input DEM (1/512 deg) at the nearest point of each FEPO cell

Usage:
    python build_data.py --src /data/planet4health --static  (on EVE)
    python build_data.py --src work                          (after pipeline/run_pipeline.py)

Author: Ehsan Modiri - UFZ
Date: 2026-12-11
"""

import argparse
import glob
import hashlib
import os
import shutil
import sys
from pathlib import Path

import numpy as np
import xarray as xr

ROOT = Path(__file__).resolve().parent
SP = ['sp_00', 'sp_01', 'sp_02']
EARLY, LATE = (1999, 2005), (2016, 2022)
# FEPO input scaling (pipeline/analysis/fepo_climate_drivers.py): temperature (x + 40) / 90,
# precipitation x / 200 mm, soil water x / 40 mm (layer 1) and x / 70 mm (layer 2)
UNSCALE = {'tavg': 90.0, 'pre': 200.0, 'SWC_L01': 40.0, 'SWC_L02': 70.0}

TABLES = {  # file in data/tables/ -> file under --src
    'metrics_yearly_thr1.csv': 'fepo_shift_multiyear_thr1/metrics_yearly.csv',
    'trends_thr0.5.csv': 'fepo_shift_multiyear_thr0.5/trends.csv',
    'trends_thr1.csv': 'fepo_shift_multiyear_thr1/trends.csv',
    'trends_thr2.csv': 'fepo_shift_multiyear_thr2/trends.csv',
    'diag_yearly.csv': 'fepo_diagnostics_thr1/diag_yearly.csv',
    'elevation_trend.csv': 'fepo_diagnostics_thr1/elevation_trend.csv',
    'hotspots_yearly.csv': 'fepo_hotspot_clusters/hotspots_yearly.csv',
    'lat_profile.csv': 'fepo_hotspot_clusters/lat_profile.csv',
    'clusters_sp_00.csv': 'fepo_hotspot_clusters/clusters_sp_00.csv',
    'clusters_sp_01.csv': 'fepo_hotspot_clusters/clusters_sp_01.csv',
    'clusters_sp_02.csv': 'fepo_hotspot_clusters/clusters_sp_02.csv',
    'cluster_shift_sp_00.csv': 'fepo_hotspot_clusters/cluster_shift_sp_00.csv',
    'cluster_shift_sp_01.csv': 'fepo_hotspot_clusters/cluster_shift_sp_01.csv',
    'cluster_shift_sp_02.csv': 'fepo_hotspot_clusters/cluster_shift_sp_02.csv',
    'cluster_shift_trends.csv': 'fepo_hotspot_clusters/cluster_shift_trends.csv',
    'cluster_shift_trends_buffer10.csv': 'fepo_sensitivity/buffer10/cluster_shift_trends.csv',
    'cluster_shift_trends_buffer40.csv': 'fepo_sensitivity/buffer40/cluster_shift_trends.csv',
    'fdr.csv': 'fepo_hotspot_clusters/fdr.csv',
    'sensitivity_threshold.csv': 'fepo_sensitivity/sensitivity_threshold.csv',
    'sensitivity_hotspots.csv': 'fepo_sensitivity/sensitivity_hotspots.csv',
    'period_length.csv': 'fepo_period_length/period_length.csv',
    'jackknife_trends.csv': 'fepo_wet_dry/jackknife_trends.csv',
    'wet_dry_years.csv': 'fepo_wet_dry/wet_dry_years.csv',
    'wet_dry_density.csv': 'fepo_wet_dry/wet_dry_density.csv',
    'climate_trend.csv': 'fepo_climate_drivers/climate_trend.csv',
    'drivers_profile.csv': 'fepo_climate_drivers/drivers_profile.csv',
    'drivers_spatial.csv': 'fepo_climate_drivers/drivers_spatial.csv',
    'drivers_temporal.csv': 'fepo_climate_drivers/drivers_temporal.csv',
}


def md5(path):
    h = hashlib.md5()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def write_nc(ds, path):
    enc = {v: {'zlib': True, 'complevel': 9, 'shuffle': True} for v in ds.data_vars}
    tmp = str(path) + '.part'
    ds.to_netcdf(tmp, encoding=enc)
    os.replace(tmp, path)


def years_of(folder, prefix):
    return {int(os.path.basename(f)[len(prefix) + 1:len(prefix) + 5]): f
            for f in glob.glob(os.path.join(folder, f'{prefix}_*.nc'))}


def in_period(years, period):
    return [y for y in sorted(years) if period[0] <= y <= period[1]]


def fepo_maps(src, out):
    """Maps of Figs. 1, D1 and D4 from the yearly diagnostics (threshold 1)."""
    diag = years_of(os.path.join(src, 'fepo_diagnostics_thr1', 'yearly'), 'diag')
    if not diag:
        print('no diagnostics under', src, '- maps of Figs. 1, D1 and D4 kept')
        return []
    ys = sorted(diag)
    ye, yl = in_period(ys, EARLY), in_period(ys, LATE)
    d0 = xr.open_dataset(diag[ys[0]])
    lat, lon = d0.lat, d0.lon
    change, mean, apr_oct = {}, {}, {}
    for v in SP:
        # mean of the 15th of April-October (the dates of the shift metrics), per year
        apr_oct[v] = {y: xr.open_dataset(diag[y])[f'{v}_mid15'].sel(month=slice(4, 10)).mean('month', skipna=False).load()
                      for y in ys}
        e = xr.concat([apr_oct[v][y] for y in ye], 'year').mean('year')
        l = xr.concat([apr_oct[v][y] for y in yl], 'year').mean('year')
        change[f'{v}_change'] = (l - e).where((l > 0) | (e > 0)).astype('float32')
        change[f'{v}_change'].attrs = {'long_name': f'change of the mean log density (15th of April-October), '
                                                    f'{ye[0]}-{ye[-1]} to {yl[0]}-{yl[-1]}', 'units': '1'}
        m = xr.concat([xr.open_dataset(diag[y])[f'{v}_mean_apr_oct'] for y in ys], 'year').mean('year')
        mean[f'{v}_mean'] = m.astype('float32')
        mean[f'{v}_mean'].attrs = {'long_name': f'mean April-October log density {ys[0]}-{ys[-1]}', 'units': '1'}
    mean['land'] = d0['sp_01_mean_apr_oct'].notnull().astype('int8')
    mean['land'].attrs = {'long_name': 'cells with FEPO output (Iberian Peninsula)'}
    ph = xr.concat([xr.open_dataset(diag[y])['sp_01_mid15'] for y in ys], 'year').mean('year').astype('float32')
    ph.attrs = {'long_name': f'log density of P. perniciosus on the 15th of each month, mean {ys[0]}-{ys[-1]}', 'units': '1'}
    files = []
    for name, data, attrs in (
            ('change_maps.nc', change, {'early': f'{ye[0]}-{ye[-1]}', 'late': f'{yl[0]}-{yl[-1]}'}),
            ('mean_density.nc', mean, {'years': f'{ys[0]}-{ys[-1]}'}),
            ('phenology.nc', {'sp_01_mid15': ph}, {'years': f'{ys[0]}-{ys[-1]}'})):
        ds = xr.Dataset(data, coords={'lat': lat, 'lon': lon})
        ds.attrs = {'source': 'FEPO output doi:10.5281/zenodo.24108130, fepo_diagnostics.py (threshold 1)',
                    'log_density': 'ln(1 + sand flies per trap per night)', **attrs}
        write_nc(ds, out / name)
        files.append((out / name, os.path.join(src, 'fepo_diagnostics_thr1', 'yearly', 'diag_<year>.nc')))
    return files


def cluster_maps(src, out):
    f = os.path.join(src, 'fepo_hotspot_clusters', 'clusters.nc')
    if not os.path.exists(f):
        print('missing', f, '- clusters.nc kept')
        return []
    ds = xr.open_dataset(f).load()
    ds.attrs = {'source': 'fepo_hotspot_clusters.py (share of the highest cells 0.1, persistence 0.5)',
                'early': '1999-2005', 'late': '2016-2022'}
    write_nc(ds, out / 'clusters.nc')
    return [(out / 'clusters.nc', f)]


def climate_maps(src, out):
    """Change of the model input climate, early to late period, in physical units (Fig. D3)."""
    folder = os.path.join(src, 'fepo_climate_drivers', 'yearly')
    clim = years_of(folder, 'clim')
    diag = years_of(os.path.join(src, 'fepo_diagnostics_thr1', 'yearly'), 'diag')
    if not clim or not diag:
        print('no climate files under', src, '- climate_change.nc kept')
        return []
    ye, yl = in_period(clim, EARLY), in_period(clim, LATE)
    land = xr.open_dataset(diag[min(diag)])['sp_01_mean_apr_oct'].notnull()
    data = {}
    names = {'tavg': ('tavg_K', 'April-October mean temperature', 'K'),
             'pre': ('pre_mm', 'April-October precipitation', 'mm'),
             'SWC_L01': ('swc_l01_mm', 'April-October mean soil water, 0-5 cm', 'mm'),
             'SWC_L02': ('swc_l02_mm', 'April-October mean soil water, 5-15 cm', 'mm')}
    for v, (name, long_name, units) in names.items():
        e = xr.concat([xr.open_dataset(clim[y])[v] for y in ye], 'year').mean('year')
        l = xr.concat([xr.open_dataset(clim[y])[v] for y in yl], 'year').mean('year')
        d = ((l - e) * UNSCALE[v]).where(land.values).astype('float32')
        d.attrs = {'long_name': f'change of the {long_name}, {ye[0]}-{ye[-1]} to {yl[0]}-{yl[-1]}', 'units': units}
        data[name] = d
    ds = xr.Dataset(data)
    ds.attrs = {'source': 'FEPO input fields (EMO-1 meteorology, mHM soil water), fepo_climate_drivers.py',
                'early': f'{ye[0]}-{ye[-1]}', 'late': f'{yl[0]}-{yl[-1]}'}
    write_nc(ds, out / 'climate_change.nc')
    return [(out / 'climate_change.nc', os.path.join(folder, 'clim_<year>.nc'))]


ROI = '~/project/p4h/mhm_production/resources/hydrobasins_ip/roi_mask_iberia.nc'
DEM = '/data/climos/mhm_input/climos/morph/dem_2024.nc'


def static_files(src, out):
    """Mask and elevation on the FEPO grid, as used by fepo_shift_multiyear.py and fepo_diagnostics.py on EVE."""
    out.mkdir(parents=True, exist_ok=True)
    diag = years_of(os.path.join(src, 'fepo_diagnostics_thr1', 'yearly'), 'diag')
    like = xr.open_dataset(diag[min(diag)])
    roi = xr.open_dataarray(os.path.expanduser(ROI)).load()
    m = roi.sel(lat=like.lat, lon=like.lon).astype('int8').rename('roi_mask')
    m.attrs = {'long_name': 'Iberian Peninsula (cell centre inside the HydroBASINS outline)'}
    write_nc(m.to_dataset(), out / 'roi_mask_iberia.nc')
    e = xr.open_dataset(DEM)['Band1'].sortby('lat')
    elev = e.sel(lat=like.lat, lon=like.lon, method='nearest', tolerance=0.005)
    elev = elev.assign_coords(lat=like.lat, lon=like.lon).astype('float32').rename('elevation')
    elev.attrs = {'long_name': 'elevation of the nearest point of the mHM input DEM (1/512 deg)', 'units': 'm'}
    write_nc(elev.to_dataset(), out / 'elevation.nc')
    return [(out / 'roi_mask_iberia.nc', ROI), (out / 'elevation.nc', DEM)]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--src', required=True, help='folder with the analysis output')
    p.add_argument('--out', default=str(ROOT / 'data'))
    p.add_argument('--static', action='store_true', help='also the mask and elevation (EVE only)')
    a = p.parse_args()
    out = Path(a.out)
    maps, tables = out / 'maps', out / 'tables'
    maps.mkdir(parents=True, exist_ok=True)
    tables.mkdir(parents=True, exist_ok=True)
    done = fepo_maps(a.src, maps) + cluster_maps(a.src, maps) + climate_maps(a.src, maps)
    if a.static:
        done += static_files(a.src, out / 'static')
    for name, rel in TABLES.items():
        f = os.path.join(a.src, rel)
        if not os.path.exists(f):
            print('missing', f, f'- {name} kept')
            continue
        shutil.copyfile(f, tables / name)
        done.append((tables / name, f))
    # inputs.txt: keep the entries of files that were not rebuilt
    index = out / 'inputs.txt'
    rows = {}
    if index.exists():
        for line in index.read_text().splitlines()[1:]:
            k, *rest = line.split('\t')
            rows[k] = rest
    for path, source in done:
        rows[str(path.relative_to(out))] = [source, md5(path)]
    with open(index, 'w') as f:
        f.write('file\tsource\tmd5\n')
        for k in sorted(rows):
            f.write('\t'.join([k] + rows[k]) + '\n')
    print(f'{len(done)} files written to {out}')


if __name__ == '__main__':
    sys.exit(main())
