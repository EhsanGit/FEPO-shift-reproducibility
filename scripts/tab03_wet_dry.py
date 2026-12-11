"""Table 3 (tab:wetdry): mean April-October log density in wet and dry years per latitude zone, as an anomaly from
the mean over all years, and correlation of the yearly density with the soil water at 5-15 cm and the mean
temperature of the model input (24 years). Wet and dry years are the wettest and driest third of the April-October
soil water at 5-15 cm over the Iberian Peninsula.

Inputs:  data/tables/wet_dry_density.csv, data/tables/wet_dry_years.csv
Outputs: output/tables/tab03_wet_dry.tex (rows as in the manuscript), output/tables/tab03_wet_dry.csv

Author: Ehsan Modiri - UFZ
Date: 2026-12-11
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from fshift.fmt import SPN, num
from fshift.paths import SPECIES, TABLE_DIR, table

ZONES = {'north': (r'North (${>}40.5^\circ$N)', 'North'), 'centre': (r'Centre (38--40.5$^\circ$N)', 'Centre'),
         'south': (r'South (${<}38^\circ$N)', 'South')}


def main():
    w = table('wet_dry_density')
    y = table('wet_dry_years')
    tex = []
    for sp in SPECIES:
        for i, (z, (first, other)) in enumerate(ZONES.items()):
            r = w[(w.species == sp) & (w.zone == z)].iloc[0]
            label = first if sp == 'sp_00' else other
            tex.append(f"{SPN[sp] if i == 0 else ''} & {label} & {num(r.wet, 3)} & {num(r.dry, 3)} & "
                       f"{num(r.r_swc2, 2)} & {num(r.r_tavg, 2)} \\\\")
    w[w.zone.isin(list(ZONES))].to_csv(TABLE_DIR / 'tab03_wet_dry.csv', index=False)
    (TABLE_DIR / 'tab03_wet_dry.tex').write_text('\n'.join(tex) + '\n')
    print('\n'.join(tex))
    for c in ('wet', 'dry'):
        print(f'{c} years:', ', '.join(map(str, y[y['class'] == c].year)))
    print('driest year (soil water):', int(y.loc[y.swc2_mm.idxmin(), 'year']), ' warmest year:', int(y.loc[y.tavg_C.idxmax(), 'year']))


if __name__ == '__main__':
    main()
