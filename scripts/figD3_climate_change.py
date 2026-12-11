"""Fig. D3 (fig:climchange): change from 1999-2005 to 2016-2022 of (a) the April-October mean temperature, (b) the
April-October precipitation and the soil water at (c) 0-5 cm and (d) 5-15 cm of the model input (EMO-1
meteorology and mHM soil water, the predictors of FEPO).

Inputs:  data/maps/climate_change.nc
Outputs: output/figures/fig_climate_change.(png|pdf)

Author: Ehsan Modiri - UFZ
Date: 2026-12-11
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np

from fshift import style as st
from fshift.paths import FIG_DIR, maps

SPECS = [('tavg_K', 'Mean temperature (K)', np.arange(-2, 2.25, 0.25), 'RdBu_r'),
         ('pre_mm', 'Precipitation (mm)', np.arange(-150, 175, 25), 'BrBG'),
         ('swc_l01_mm', 'Soil water, layer 1 (mm)', np.arange(-3, 3.5, 0.5), 'BrBG'),
         ('swc_l02_mm', 'Soil water, layer 2 (mm)', np.arange(-6, 7, 1), 'BrBG')]


def main():
    ds = maps('climate_change')
    st.apply()
    fig, axes = st.map_axes(2, 2, extra_h=0.1, wspace=0.42, hspace=0.08)
    fig.set_size_inches(st.FULL, 3.3)
    fig.subplots_adjust(right=0.9, top=0.98, bottom=0.06)
    for i, (ax, (v, lab, lev, cm)) in enumerate(zip(axes.flat, SPECS)):
        cmap, norm = st.discrete(lev, cm, extend='both')
        im = st.pcolor(ax, ds[v], cmap, norm)
        st.map_ax(ax, left=i % 2 == 0, bottom=i >= 2)
        st.colorbar_right(fig, im, [ax], lab, ticks=lev[::2], pad=0.008, width=0.012)
    st.panel_labels(axes, corner='lower left')
    st.save(fig, FIG_DIR, 'fig_climate_change')


if __name__ == '__main__':
    main()
