"""Run the whole analysis from the FEPO output (doi:10.5281/zenodo.24108130), in the order used for the manuscript.

Inputs:  data/fepo_output/FEPO_<year>.nc (download_data.py), data/static/roi_mask_iberia.nc, data/static/elevation.nc;
         with --fepo-input also the FEPO input fields (meteorology and soil water, not public)
Outputs: work/ (or --work), one folder per step with the names used on EVE:
    fepo_shift_multiyear_thr<t>/  centroid, northern front and occupied area per year, trends (t = 1, 0.5, 2)
    fepo_diagnostics_thr1/        yearly maps (mean April-October density, density on the 15th of each month, ...)
                                  and per-year values with the density-weighted mean elevation
    fepo_hotspot_clusters/        persistent hotspots, clusters, latitudinal profile, cluster movement, FDR q-values
    fepo_sensitivity/             other hotspot definitions (top<share>_p<persistence>), zones of 10 and 40 cells
                                  (buffer10, buffer40) and the summary tables
    fepo_period_length/           sensitivity to the length of the early and late periods
    fepo_wet_dry/                 leave-one-year-out trends; with --fepo-input also the wet and dry years
    fepo_climate_drivers/         only with --fepo-input: climate of the model input and its relation to the densities
    figures/                      working figures of the analysis scripts (the manuscript figures come from scripts/)
Then `python build_data.py --src work` writes the plotting-stage data into data/.

Usage:
    python pipeline/run_pipeline.py [--work work] [--fepo-input DIR] [--from STEP]

The first two steps read all daily FEPO files (about 15 GB) and take one to two hours; they need about 20 GB of
memory. Their yearly results are cached, so a rerun only computes what is missing.

Author: Ehsan Modiri - UFZ
Date: 2026-12-11
"""

import argparse
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
A = ROOT / 'pipeline' / 'analysis'
EARLY, LATE = ['1999', '2005'], ['2016', '2022']


def run(script, *args):
    cmd = [sys.executable, str(A / script)] + [str(x) for x in args]
    print('\n$', ' '.join(cmd[1:]), flush=True)
    subprocess.run(cmd, check=True, cwd=ROOT)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--fepo', default=str(ROOT / 'data' / 'fepo_output'), help='folder with FEPO_<year>.nc')
    p.add_argument('--work', default=str(ROOT / 'work'))
    p.add_argument('--fepo-input', default=None, help='FEPO input fields (Meteorology/, Hydrology/), not public')
    p.add_argument('--from', dest='start', type=int, default=1, help='first step (1-9)')
    a = p.parse_args()
    W = Path(a.work)
    W.mkdir(parents=True, exist_ok=True)
    IN, F = a.fepo, W / 'figures'
    D, C, S = W / 'fepo_diagnostics_thr1', W / 'fepo_hotspot_clusters', W / 'fepo_sensitivity'
    M1 = W / 'fepo_shift_multiyear_thr1'
    static = ROOT / 'data' / 'static'
    if not sorted(Path(IN).glob('FEPO_*.nc')):
        sys.exit(f'no FEPO_<year>.nc in {IN}; run `python download_data.py` first')

    steps = {
        1: 'shift metrics and trends for the thresholds 1, 0.5 and 2',
        2: 'yearly diagnostics (threshold 1)',
        3: 'persistent hotspots and clusters, movement per cluster',
        4: 'climate of the model input (only with --fepo-input)',
        5: 'wet and dry years, leave-one-year-out trends',
        6: 'elevation trend, period length',
        7: 'FDR q-values of all trend tests',
        8: 'sensitivity to the hotspot definition and the zone size',
        9: 'summary of the sensitivity tests',
    }
    for k in range(a.start, 10):
        print(f'\n=== step {k}: {steps[k]}', flush=True)
        if k == 1:
            for thr in ('1', '0.5', '2'):
                run('fepo_shift_multiyear.py', '--indir', IN, '--outdir', W / f'fepo_shift_multiyear_thr{thr}',
                    '--years', 1999, 2022, '--species', 'sp_00', 'sp_01', 'sp_02', 'sp_03', '--thr', thr,
                    '--front_q', 0.95, '--temporal_mode', 'monthly_mid', '--mid_day', 15,
                    '--cache_mask', static / 'roi_mask_iberia.nc')
        elif k == 2:
            run('fepo_diagnostics.py', '--indir', IN, '--outdir', D, '--years', 1999, 2022,
                '--species', 'sp_00', 'sp_01', 'sp_02', '--thr', 1, '--elevation', static / 'elevation.nc')
        elif k == 3:
            run('fepo_hotspot_clusters.py', '--diag', D, '--outdir', C, '--figdir', F, '--early', *EARLY, '--late', *LATE)
            run('fepo_cluster_shift.py', '--diag', D, '--clusters', C, '--figdir', F, '--recent', 2010)
        elif k == 4:
            if a.fepo_input is None:
                print('skipped: the FEPO input fields are not public; data/ keeps the climate files of the manuscript')
                continue
            run('fepo_climate_drivers.py', '--diag', D, '--outdir', W / 'fepo_climate_drivers', '--figdir', F,
                '--early', *EARLY, '--late', *LATE, '--clusters', C, '--fepo_input', a.fepo_input)
            run('fepo_climate_trend.py', '--clim', W / 'fepo_climate_drivers' / 'yearly', '--diag', D)
        elif k == 5:
            clim = W / 'fepo_climate_drivers' / 'yearly'
            extra = ['--clim', clim] if a.fepo_input is not None or clim.exists() else []
            run('fepo_wet_dry.py', *extra, '--diag', D, '--metrics', M1 / 'metrics_yearly.csv', '--outdir', W / 'fepo_wet_dry')
        elif k == 6:
            run('fepo_elevation_trend.py', '--diag', D)
            run('fepo_period_length.py', '--diag', D, '--outdir', W / 'fepo_period_length')
        elif k == 7:
            run('fepo_fdr.py', '--trends', M1 / 'trends.csv', '--diag', D, '--clusters', C, '--outdir', C)
        elif k == 8:
            for top, persist in (('0.05', '0.5'), ('0.2', '0.5'), ('0.1', '0.3'), ('0.1', '0.7')):
                O = S / f'top{top}_p{persist}'
                O.mkdir(parents=True, exist_ok=True)
                run('fepo_hotspot_clusters.py', '--diag', D, '--outdir', O, '--figdir', O, '--top', top,
                    '--persist', persist, '--early', *EARLY, '--late', *LATE)
                run('fepo_cluster_shift.py', '--diag', D, '--clusters', O, '--figdir', O, '--top', top, '--recent', 2010)
            for buffer in (10, 40):                   # zones of 10 and 40 cells around the main clusters
                O = S / f'buffer{buffer}'
                O.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(C / 'clusters.nc', O / 'clusters.nc')
                run('fepo_cluster_shift.py', '--diag', D, '--clusters', O, '--figdir', O, '--buffer', buffer, '--recent', 2010)
        elif k == 9:
            run('fepo_sensitivity.py', '--multiyear', W / 'fepo_shift_multiyear', '--thresholds', '0.5', '1', '2',
                '--hot', S, '--main_clusters', C, '--outdir', S)
    print(f'\nAnalysis done in {W}. Next: python build_data.py --src {W}')


if __name__ == '__main__':
    main()
