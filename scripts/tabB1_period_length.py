"""Table B1 (tab:period): change of the mean April-October log density from the early to the late period for
periods of 3, 5, 7 and 10 years at both ends of 1999-2022: correlation with the change for seven years of the cell
values (r map) and of the latitudinal profile (bands of 0.5 deg, r profile); median over the cells of the absolute
change divided by its standard error from the variability between years (ratio); share of cells with a significant
difference (Welch t-test, p < 0.05).

Inputs:  data/tables/period_length.csv
Outputs: output/tables/tabB1_period_length.tex (rows as in the manuscript), output/tables/tabB1_period_length.csv

Author: Ehsan Modiri - UFZ
Date: 2026-12-11
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from fshift.fmt import SPN
from fshift.paths import SPECIES, TABLE_DIR, table


def main():
    t = table('period_length')
    tex = []
    for sp, name in SPECIES.items():
        g = t[t.species == name]
        for i, r in enumerate(g.itertuples()):
            ref = r.years == 7
            rm, rp = ('--', '--') if ref else (f'{r.map_r:.2f}', f'{r.profile_r:.2f}')
            tex.append(f"{SPN[sp] if i == 0 else ''} & {r.years} & {r.early.replace('-', '--')}, {r.late.replace('-', '--')} & "
                       f'{rm} & {rp} & {r.median_ratio:.2f} & {r.share_p05 * 100:.0f} \\\\')
    t.to_csv(TABLE_DIR / 'tabB1_period_length.csv', index=False)
    (TABLE_DIR / 'tabB1_period_length.tex').write_text('\n'.join(tex) + '\n')
    print('\n'.join(tex))


if __name__ == '__main__':
    main()
