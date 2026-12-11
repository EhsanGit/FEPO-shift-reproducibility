"""Table 2 (tab:trends): trends of the shift metrics per decade (April-October, threshold 1): Theil-Sen slope with
the prewhitened Mann-Kendall p-value of the density-weighted centroid (km), the northern front (km), the occupied
area (% of its mean before the change point) and the density-weighted mean elevation (m); bold where the
Benjamini-Hochberg q < 0.05 (12 tests); Pettitt change points with p < 0.05 of the front (F) and the elevation (E).

Inputs:  data/tables/trends_thr1.csv, data/tables/elevation_trend.csv, data/tables/fdr.csv
Outputs: output/tables/tab02_trends.tex (rows as in the manuscript), output/tables/tab02_trends.csv

Author: Ehsan Modiri - UFZ
Date: 2026-12-11
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pandas as pd

from fshift.fmt import SPN, num, plain, pval
from fshift.paths import SPECIES, TABLE_DIR, table


def main():
    t = table('trends_thr1')
    t = t[(t.season == 'apr_oct') & t.species.isin(list(SPECIES))]
    el = table('elevation_trend').set_index('species')
    q = table('fdr')
    q = q[q.family == 'table1'].set_index(['species', 'test']).q
    rows, tex = [], []
    for sp in SPECIES:
        g = t[t.species == sp].set_index('metric')
        area = g.loc[[m for m in g.index if m.startswith('occupied_area')][0]]
        vals = {'lat_centroid': (g.loc['lat_centroid', 'km_per_decade'], g.loc['lat_centroid', 'p_mann_kendall']),
                'lat_front_q95': (g.loc['lat_front_q95', 'km_per_decade'], g.loc['lat_front_q95', 'p_mann_kendall']),
                'occupied_area': (area.slope_per_decade / area.mean_before * 100, area.p_mann_kendall),
                'elevation': (el.loc[sp, 'slope_m_per_decade'], el.loc[sp, 'p_mann_kendall'])}
        cells = []
        for m, (s, p) in vals.items():
            c = f'{num(s)} ({pval(p)})'
            cells.append(rf'\textbf{{{c}}}' if q[(sp, m)] < 0.05 else c)
        cp = []
        if g.loc['lat_front_q95', 'p_pettitt'] < 0.05:
            cp.append(f"F {int(g.loc['lat_front_q95', 'change_point_year'])} ({pval(g.loc['lat_front_q95', 'p_pettitt'])})")
        if el.loc[sp, 'p_pettitt'] < 0.05:
            cp.append(f"E {int(el.loc[sp, 'change_point_year'])} ({pval(el.loc[sp, 'p_pettitt'])})")
        tex.append(f'{SPN[sp]} & ' + ' & '.join(cells) + f" & {cp[0] if cp else '--'} \\\\")
        for extra in cp[1:]:
            tex.append(' & ' * 5 + f'{extra} \\\\')
        rows.append({'species': SPECIES[sp]} | {k: plain(c) for k, c in zip(vals, cells)} | {'change_point': '; '.join(cp)}
                    | {f'q_{k}': q[(sp, k)] for k in vals})
    out = pd.DataFrame(rows)
    out.to_csv(TABLE_DIR / 'tab02_trends.csv', index=False)
    (TABLE_DIR / 'tab02_trends.tex').write_text('\n'.join(tex) + '\n')
    print('\n'.join(tex))


if __name__ == '__main__':
    main()
