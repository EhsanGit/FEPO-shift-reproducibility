"""Table A2 (tab:hotdef): hotspot clusters for five definitions (share of the highest cells per year and share of
the years in which a cell must be a hotspot): number of clusters per species, centroid trend of the northernmost
cluster of P. sergenti (its latitude in brackets), and mean centroid trend of the south-eastern clusters (east of
3.5 W and south of 38.5 N) of P. papatasi and P. perniciosus, in km per decade. The first row is the main definition.

Inputs:  data/tables/sensitivity_hotspots.csv
Outputs: output/tables/tabA2_hotspot_definition.tex (rows as in the manuscript), output/tables/tabA2_hotspot_definition.csv

Author: Ehsan Modiri - UFZ
Date: 2026-12-11
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import math

from fshift.fmt import num
from fshift.paths import TABLE_DIR, table

ORDER = [(0.1, 0.5), (0.05, 0.5), (0.2, 0.5), (0.1, 0.3), (0.1, 0.7)]


def main():
    h = table('sensitivity_hotspots')
    tex = []
    for top, per in ORDER:
        g = h[(h['top'] == top) & (h.persist == per)].set_index('species')
        n = ', '.join(str(int(g.loc[s, 'clusters'])) for s in ('sp_00', 'sp_01', 'sp_02'))
        north = f"{num(g.loc['sp_02', 'northernmost_km_decade'])} ({g.loc['sp_02', 'northernmost_lat']:.1f}$^\\circ$N)"
        se = [('--' if math.isnan(g.loc[s, 'se_mean_km_decade']) else num(g.loc[s, 'se_mean_km_decade'])) for s in ('sp_00', 'sp_01')]
        tex.append(f'{top * 100:g}\\,\\% & {per} & {n} & {north} & {se[0]} & {se[1]} \\\\')
    h.to_csv(TABLE_DIR / 'tabA2_hotspot_definition.csv', index=False)
    (TABLE_DIR / 'tabA2_hotspot_definition.tex').write_text('\n'.join(tex) + '\n')
    print('\n'.join(tex))


if __name__ == '__main__':
    main()
