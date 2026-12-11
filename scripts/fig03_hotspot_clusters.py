"""Fig. 3 (fig:clusters): persistent hotspots per species. Left, share of the years in which a cell is among the
10 % highest April-October densities, with the clusters (outlines and numbers); middle, change of the mean
density from 1999-2005 to 2016-2022; right, Theil-Sen trend of the cluster mean density per decade, coloured
where the Mann-Kendall p < 0.05 and grey otherwise.

Inputs:  data/maps/clusters.nc, data/tables/clusters_sp_0[0-2].csv
Outputs: output/figures/fig_hotspot_clusters.(png|pdf)

Author: Ehsan Modiri - UFZ
Date: 2026-12-11
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import matplotlib.pyplot as plt
from scipy import ndimage

from fshift import style as st
from fshift.paths import FIG_DIR, SPECIES, maps, table

COLOURS = {'sp_00': '#b2182b', 'sp_01': '#2166ac', 'sp_02': '#1b7837'}
TOP = 0.10


def main():
    ds = maps('clusters')
    lat, lon = ds.lat.values, ds.lon.values
    sp = list(SPECIES)
    st.apply()
    fig = plt.figure(figsize=(st.FULL, 1.75 * len(sp) + 0.8))
    gs = fig.add_gridspec(len(sp), 3, width_ratios=[1, 1, 0.8], wspace=0.08, hspace=0.32, left=0.08, right=0.99, top=0.97, bottom=0.17)
    cf, nf = st.discrete(st.LEVELS['freq'], 'cividis')
    cc, nc = st.discrete(np.arange(-0.4, 0.4 + 0.1, 0.1), 'RdBu_r', extend='both')
    maps0, maps1, bars = [], [], []
    for r, s in enumerate(sp):
        cl = ds[f'{s}_cluster'].values
        c = table(f'clusters_{s}')
        ax = fig.add_subplot(gs[r, 0], projection=st.PC); maps0.append(ax)
        f = ds[f'{s}_hotspot_freq']
        im0 = ax.pcolormesh(lon, lat, f.where(f > 0), cmap=cf, norm=nf, transform=st.PC, rasterized=True, zorder=1)
        sm = ndimage.gaussian_filter((cl > 0).astype(float), 2)    # smoothed outline of the clusters
        ax.contour(lon, lat, sm, levels=[0.5], colors='k', linewidths=0.45, transform=st.PC, zorder=22)
        for j, g in c.groupby('cluster'):
            ax.text(g.lon_c.mean(), g.lat_c.mean(), str(j), fontsize=st.CLUSTER_FONT, weight='bold', ha='center', va='center',
                    transform=st.PC, zorder=25, bbox=dict(facecolor='white', edgecolor='none', alpha=0.7, pad=0.6))
        st.map_ax(ax, bottom=r == len(sp) - 1); st.row_label(ax, SPECIES[s])
        ax = fig.add_subplot(gs[r, 1], projection=st.PC); maps1.append(ax)
        ch = ds[f'{s}_change']
        im1 = ax.pcolormesh(lon, lat, ch.where(np.isfinite(f)), cmap=cc, norm=nc, transform=st.PC, rasterized=True, zorder=1)
        ax.contour(lon, lat, sm, levels=[0.5], colors='k', linewidths=0.45, transform=st.PC, zorder=22)
        st.map_ax(ax, left=False, bottom=r == len(sp) - 1)
        ax = fig.add_subplot(gs[r, 2]); bars.append(ax)
        if len(c):
            tt = c.drop_duplicates('cluster').set_index('cluster')
            yy = np.arange(len(tt))
            ax.barh(yy, tt.density_trend_per_decade, 0.7, color=[COLOURS[s] if p_ < 0.05 else '0.8' for p_ in tt.p])
            st.cluster_ticks(ax, list(tt.index))
            ax.invert_yaxis(); ax.set_xlim(-0.33, 0.23); ax.set_xticks(np.round(np.arange(-0.3, 0.21, 0.1), 1)); ax.axvline(0, color=st.INK, lw=0.5)
    cb0 = st.colorbar(fig, im0, maps0, f'Share of years in the top {TOP:.0%}', pad=0.05, fraction=0.035, shrink=0.95, aspect=25)
    st.colorbar(fig, im1, maps1, f'Change of {st.DT_BOLD}, {st.years_text(range(1999, 2006))} to {st.years_text(range(2016, 2023))}',
                pad=0.05, fraction=0.035, shrink=0.95, aspect=25, ticks=np.arange(-0.4, 0.5, 0.2))
    for b, m in zip(bars, maps0):
        st.align_to(b, m)
    st.label_like_colorbar(fig, cb0, bars, f'Trend of {st.DT_BOLD} per decade')
    st.panel_labels(np.array([maps0, maps1, bars]).T.ravel(), corner='lower left')
    st.save(fig, FIG_DIR, 'fig_hotspot_clusters')


if __name__ == '__main__':
    main()
