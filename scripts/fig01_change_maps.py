"""Fig. 1 (fig:change): change of the mean April-October log density from the early (1999-2005) to the late
period (2016-2022) per species. The mean of a year is over the 15th of April to October, the dates of the shift
metrics. Grey land is outside the modelled range of the species.

Inputs:  data/maps/change_maps.nc
Outputs: output/figures/fig_change_maps.(png|pdf)

Author: Ehsan Modiri - UFZ
Date: 2026-12-11
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from fshift import style as st
from fshift.paths import FIG_DIR, SPECIES, maps


def years(text):
    y0, y1 = map(int, text.split('-'))
    return list(range(y0, y1 + 1))


def main():
    ds = maps('change_maps')
    st.apply()
    cmap, norm = st.discrete(st.LEVELS['change'], 'RdBu_r', extend='both')
    fig, axes = st.map_axes(1, len(SPECIES))
    for c, (ax, v) in enumerate(zip(axes[0], SPECIES)):
        im = st.pcolor(ax, ds[f'{v}_change'], cmap, norm)
        st.map_ax(ax, left=c == 0)
        st.species_title(ax, v)
    st.panel_labels(axes, corner='lower left')
    st.colorbar(fig, im, axes, f'Change of mean {st.DT_BOLD}, {st.years_text(years(ds.early))} to '
                f'{st.years_text(years(ds.late))} (April–October)', ticks=st.LEVELS['change'][::2], pad=0.13)
    st.save(fig, FIG_DIR, 'fig_change_maps')


if __name__ == '__main__':
    main()
