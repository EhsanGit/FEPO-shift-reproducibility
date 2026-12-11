"""Fig. D4 (fig:pheno): log density of P. perniciosus on the 15th of each month, mean over the years 1999-2022.

Inputs:  data/maps/phenology.nc
Outputs: output/figures/fig_phenology.(png|pdf)

Author: Ehsan Modiri - UFZ
Date: 2026-12-11
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from fshift import style as st
from fshift.paths import FIG_DIR, maps

MONTHS = ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', 'Sep', 'Oct', 'Nov', 'Dec']


def main():
    m = maps('phenology')['sp_01_mid15']
    st.apply()
    cmap, norm = st.discrete(st.LEVELS['density'], 'YlGnBu', extend='max')
    fig, axes = st.map_axes(3, 4, extra_h=0.1, hspace=0.16)
    fig.set_size_inches(st.FULL, 3.35)
    fig.subplots_adjust(right=0.91, top=0.95, bottom=0.05)
    for i, ax in enumerate(axes.flat):
        mm = m.sel(month=i + 1)
        im = st.pcolor(ax, mm.where(mm > 0), cmap, norm)
        st.map_ax(ax, left=i % 4 == 0, bottom=i >= 8)
        ax.set_title(MONTHS[i], fontweight='bold', pad=2)
    st.panel_labels(axes, corner='lower left')
    st.colorbar_right(fig, im, axes, f'{st.DT_BOLD} on the 15th', ticks=st.LEVELS['density'][::2])
    st.save(fig, FIG_DIR, 'fig_phenology')


if __name__ == '__main__':
    main()
