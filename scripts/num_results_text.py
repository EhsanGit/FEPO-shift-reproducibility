"""Numbers in the text of the Results (Sects. 3.1 and 3.3-3.5) and Appendix A that are not in a table or figure:
mean density over the Iberian Peninsula per period and latitude bands with a significant trend, hotspot clusters
with a robust density trend, cluster fronts and centroids with q < 0.05, the sensitivity to the size of the zone
(10, 20 and 40 cells), the climate trends and correlations of the model input, and the leave-one-year-out trends of
the fronts and centroids.

Inputs:  data/tables/diag_yearly.csv, lat_profile.csv, fdr.csv, clusters_sp_0[0-2].csv, cluster_shift_trends*.csv,
         climate_trend.csv, drivers_temporal.csv, drivers_profile.csv, jackknife_trends.csv
Outputs: output/tables/results_text_numbers.txt

Author: Ehsan Modiri - UFZ
Date: 2026-12-11
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd

from fshift.paths import SPECIES, TABLE_DIR, table

UNSCALE = {'tavg': 90.0, 'pre': 200.0, 'SWC_L02': 70.0}   # FEPO input scaling (pipeline/analysis/fepo_climate_drivers.py)
lines = []


def out(*s):
    lines.append(' '.join(map(str, s)))
    print(*s)


def main():
    pd.set_option('display.width', 200)
    fdr = table('fdr')
    zone = {sp: table(f'clusters_{sp}').groupby('cluster')[['lat_c', 'lon_c']].mean().round(2) for sp in SPECIES}

    out('== Sect. 3.1: redistribution of the densities')
    dg = table('diag_yearly')
    for sp, name in SPECIES.items():
        g = dg[dg.species == sp].set_index('year').mean_density_apr_oct
        out(f'{name}: mean April-October log density over the Iberian Peninsula {g.loc[1999:2005].mean():.2f} (1999-2005), '
            f'{g.loc[2016:2022].mean():.2f} (2016-2022)')
    lp = table('lat_profile')
    for sp, name in SPECIES.items():
        g = lp[(lp.species == sp) & (lp.p < 0.05)]
        out(f'{name}: bands with a significant trend (p < 0.05), increase:', ', '.join(f'{b:.2f}' for b in g[g.trend_per_decade > 0].lat_band),
            '| decrease:', ', '.join(f'{b:.2f}' for b in g[g.trend_per_decade < 0].lat_band))
    r = lp[(lp.species == 'sp_02')].loc[lambda g: g.lat_band.idxmax()]
    out(f'P. sergenti, northernmost band {r.lat_band:.2f}: trend {r.trend_per_decade:.2f} per decade (p {r.p:.4f})')

    out('\n== Sect. 3.3: persistent hotspots')
    for sp, name in SPECIES.items():
        out(f'{name}: {len(zone[sp])} clusters')
    d = fdr[(fdr.family == 'cluster_density') & (fdr.q < 0.05)].copy()
    d['cluster'] = d.test.str.split().str[1].astype(int)
    d['lat'] = [zone[s].loc[c, 'lat_c'] for s, c in zip(d.species, d.cluster)]
    out('clusters with a robust density trend (q < 0.05):')
    out(d[['species', 'cluster', 'lat', 'slope_per_decade', 'p', 'q']].round(4).to_string(index=False))

    T = table('cluster_shift_trends')
    T = T[T.period == 'all'].set_index(['species', 'cluster'])
    fr = fdr[fdr.family == 'cluster_front'].copy()
    ce = fdr[fdr.family == 'cluster_centroid'].copy()
    for f in (fr, ce):
        f['cluster'] = f.test.str.split().str[1].astype(int)
    fr = fr.set_index(['species', 'cluster']); ce = ce.set_index(['species', 'cluster'])
    sig = fr[fr.q < 0.05]
    out(f'\nfronts with q < 0.05: {len(sig)} of {len(fr)} clusters '
        f'({(sig.slope_per_decade > 0).sum()} northward, {(sig.slope_per_decade < 0).sum()} southward, '
        f'{(sig.slope_per_decade == 0).sum()} with a slope of zero)')
    rows = []
    for k, r in sig.iterrows():
        rows.append({'species': k[0], 'cluster': k[1], 'zone_lat': T.loc[k, 'zone_lat'],
                     'front_km_decade': r.slope_per_decade, 'front_q': r.q,
                     'centroid_km_decade': ce.loc[k, 'slope_per_decade'], 'centroid_q': ce.loc[k, 'q']})
    out(pd.DataFrame(rows).round(4).to_string(index=False))

    out('\n== Appendix A: size of the zone (front and centroid trends, km per decade)')
    for b, name in ((10, 'cluster_shift_trends_buffer10'), (20, 'cluster_shift_trends'), (40, 'cluster_shift_trends_buffer40')):
        z = table(name); z = z[z.period == 'all']
        n_north = int(((z.front_q95_p < 0.05) & (z.front_q95_trend > 0)).sum())
        n_south = int(((z.front_q95_p < 0.05) & (z.front_q95_trend < 0)).sum())
        north = z[z.species == 'sp_02'].loc[lambda g: g.zone_lat.idxmax()]
        se = z[(z.species == 'sp_01') & (z.zone_lon > -3.5) & (z.zone_lat < 38.5)].iloc[0]
        se0 = z[(z.species == 'sp_00') & (z.zone_lon > -3.5) & (z.zone_lat < 38.5)].iloc[0]
        out(f'{b} cells: northernmost P. sergenti front {north.front_q95_trend:.1f} (p {north.front_q95_p:.3f}); '
            f'south-eastern P. perniciosus front {se.front_q95_trend:.1f} (p {se.front_q95_p:.4f}); '
            f'south-eastern P. papatasi front {se0.front_q95_trend:.1f} (p {se0.front_q95_p:.3f}), centroid {se0.lat_c_trend:.1f}; '
            f'fronts with p < 0.05: {n_north} northward, {n_south} southward')

    out('\n== Sect. 3.4: climate of the model input (trend per decade, Mann-Kendall p)')
    c = table('climate_trend')
    for v, z in (('tavg', 'peninsula'), ('tmax', 'peninsula'), ('tmax', 'south (<38N)'), ('pre', 'peninsula'),
                 ('pre', 'north (>=40.5N)'), ('SWC_L01', 'peninsula'), ('SWC_L02', 'peninsula')):
        r = c[(c.variable == v) & (c.zone == z)].iloc[0]
        out(f'{v:8s} {z:16s} {r.slope_per_decade:+.2f} per decade (p {r.p_mann_kendall:.3f})')
    t = table('drivers_temporal').set_index('species')
    out('\nyearly band anomalies (pooled over the 0.5 deg bands):')
    cols = {'r_tavg': 'r temperature', 'r_SWC_L02': 'r soil water 5-15 cm', 'R2': 'R2 (all variables)', 'r_pre': 'r precipitation',
            'pr_SWC_L02|pre,tavg': 'partial r soil water | precipitation, temperature',
            'pr_pre|SWC_L02,tavg': 'partial r precipitation | soil water, temperature'}
    for col, lab in cols.items():
        out(f'{lab:52s}', ', '.join(f'{t.loc[sp, col]:.2f}' for sp in SPECIES))
    p = table('drivers_profile')
    g = p.groupby('lat_band').mean(numeric_only=True)
    south = g[g.index < 43.5]
    out(f'\nchange of temperature in the bands south of 43.5 N: {south.d_tavg.min() * UNSCALE["tavg"]:.2f} to '
        f'{south.d_tavg.max() * UNSCALE["tavg"]:.2f} K')
    pre = (g.d_pre * UNSCALE['pre']).round(1)
    out('change of precipitation per band (mm):', ', '.join(f'{b:.2f}: {v:+.1f}' for b, v in pre.items()))
    for v, lab in (('d_pre', 'precipitation'), ('d_SWC_L02', 'soil water')):
        r = [p[p.species == sp].d_density.corr(p[p.species == sp][v]) for sp in SPECIES]
        out(f'correlation of the profiles of the density change with the change of {lab}:', ', '.join(f'{x:.2f}' for x in r))

    out('\n== Sect. 3.5: leave-one-year-out trends (km per decade)')
    j = table('jackknife_trends')
    out(j[['species', 'metric', 'slope_all', 'slope_min', 'slope_max', 'n_p05', 'n']].round(2).to_string(index=False))
    (TABLE_DIR / 'results_text_numbers.txt').write_text('\n'.join(lines) + '\n')


if __name__ == '__main__':
    main()
