"""Table A1 (tab:thr): trends of the northern front (km per decade) and of the occupied area (% per decade) for the
density thresholds 0.5, 1 and 2 (April-October, Theil-Sen slope with the prewhitened Mann-Kendall p-value).

Inputs:  data/tables/sensitivity_threshold.csv
Outputs: output/tables/tabA1_threshold.tex (rows as in the manuscript), output/tables/tabA1_threshold.csv

Author: Ehsan Modiri - UFZ
Date: 2026-12-11
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from fshift.fmt import SPN, num, pval
from fshift.paths import SPECIES, TABLE_DIR, table

THRESHOLDS = [0.5, 1.0, 2.0]


def main():
    t = table('sensitivity_threshold')
    tex = []
    for sp in SPECIES:
        g = t[t.species == sp].set_index('threshold')
        front = ' & '.join(f'{num(g.loc[x, "front_km_decade"])} ({pval(g.loc[x, "front_p"])})' for x in THRESHOLDS)
        area = ' & '.join(f'{num(g.loc[x, "area_pct_decade"])} ({pval(g.loc[x, "area_p"])})' for x in THRESHOLDS)
        tex.append(f'{SPN[sp]} & Front (km decade$^{{-1}}$)  & {front} \\\\')
        tex.append(f' & Area (\\,\\% decade$^{{-1}}$)   & {area} \\\\')
    t.to_csv(TABLE_DIR / 'tabA1_threshold.csv', index=False)
    (TABLE_DIR / 'tabA1_threshold.tex').write_text('\n'.join(tex) + '\n')
    print('\n'.join(tex))


if __name__ == '__main__':
    main()
