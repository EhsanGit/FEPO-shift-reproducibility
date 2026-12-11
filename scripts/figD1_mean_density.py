"""Fig. D1 (fig:meandens): mean April-October log density per species over all years (1999-2022). Grey land is
outside the modelled range of the species.

Inputs:  data/maps/mean_density.nc
Outputs: output/figures/fig_mean_density.(png|pdf)

Author: Ehsan Modiri - UFZ
Date: 2026-12-11
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from fshift import style as st
from fshift.paths import FIG_DIR, SPECIES, maps


def main():
    ds = maps('mean_density')
    st.apply()
    cmap, norm = st.discrete(st.LEVELS['density'], 'YlGnBu', extend='max')
    fig, axes = st.map_axes(1, 3, extra_h=0.1)
    fig.subplots_adjust(right=0.9)
    for c, v in enumerate(SPECIES):
        m = ds[f'{v}_mean']
        im = st.pcolor(axes[0, c], m.where(m > 0), cmap, norm)
        st.map_ax(axes[0, c], left=c == 0); st.species_title(axes[0, c], v)
    st.panel_labels(axes, corner='lower left')
    st.colorbar_right(fig, im, axes, f'Mean {st.DT_BOLD}\nApril–October', ticks=st.LEVELS['density'][::2])
    st.save(fig, FIG_DIR, 'fig_mean_density')


if __name__ == '__main__':
    main()
