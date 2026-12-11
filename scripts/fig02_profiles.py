"""Fig. 2 (fig:prof): latitudinal profiles (bands of 0.5 deg). (a) Change of the mean April-October log density
from 1999-2005 to 2016-2022 and (b) its Theil-Sen trend per decade (open circles: Mann-Kendall p < 0.05), per
species; (c-e) change of the April-October mean temperature, precipitation and soil water at 5-15 cm of the model
input, mean over the ranges of the three species.

Inputs:  data/tables/lat_profile.csv, data/tables/drivers_profile.csv
Outputs: output/figures/fig_profiles.(png|pdf)

Author: Ehsan Modiri - UFZ
Date: 2026-12-11
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.pyplot as plt

from fshift import style as st
from fshift.paths import FIG_DIR, SPECIES, table

COLOURS = {'sp_00': '#b2182b', 'sp_01': '#2166ac', 'sp_02': '#1b7837'}
# FEPO input scaling (pipeline/analysis/fepo_climate_drivers.py)
UNSCALE = {'tavg': 90.0, 'pre': 200.0, 'SWC_L02': 70.0}


def main():
    lp, pr = table('lat_profile'), table('drivers_profile')
    st.apply()
    fig, axes = plt.subplots(1, 5, figsize=(st.FULL, 2.6), sharey=True)
    for sp in SPECIES:
        g = lp[lp.species == sp]
        axes[0].plot(g.change, g.lat_band, 'o-', ms=2.6, lw=0.9, color=COLOURS[sp], label=SPECIES[sp])
        axes[1].plot(g.trend_per_decade, g.lat_band, 'o-', ms=2.6, lw=0.9, color=COLOURS[sp])
        sig = g[g.p < 0.05]
        axes[1].plot(sig.trend_per_decade, sig.lat_band, 'o', ms=5.5, mfc='none', mew=0.7, color=COLOURS[sp])
    g = pr.groupby('lat_band').mean(numeric_only=True).reset_index()
    for ax, v, lab in ((axes[2], 'tavg', 'Change of mean\ntemperature (K)'), (axes[3], 'pre', 'Change of\nprecipitation (mm)'),
                       (axes[4], 'SWC_L02', 'Change of soil water,\nlayer 2 (mm)')):
        ax.plot(g[f'd_{v}'] * UNSCALE[v], g.lat_band, 'o-', ms=2.6, lw=0.9, color=st.INK2)
        ax.set_xlabel(lab)
    axes[0].set_xlabel(f'Change of mean {st.DT}\n{st.years_text(range(1999, 2006))} to {st.years_text(range(2016, 2023))}')
    axes[1].set_xlabel(f'Trend of mean {st.DT}\nper decade')
    axes[0].set_ylabel('Latitude band (°N)')
    for ax in axes:
        ax.axvline(0, color=st.INK, lw=0.5)
    st.panel_labels(axes, inside=False, x=0.0, y=1.04)
    fig.tight_layout(w_pad=0.6, rect=(0, 0.07, 1, 1))
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc='lower center', ncol=3, prop={'style': 'italic', 'size': st.FONT_SMALL}, bbox_to_anchor=(0.5, 0.0))
    st.save(fig, FIG_DIR, 'fig_profiles')


if __name__ == '__main__':
    main()
