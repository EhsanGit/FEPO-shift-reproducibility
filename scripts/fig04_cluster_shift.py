"""Fig. 4 (fig:clshift): movement of the hotspots per cluster. Left, zone of each cluster (its cells and all cells
within 20 cells, each cell to the nearest cluster) and the density-weighted centroid of its hotspots in each year;
right, Theil-Sen trend of the latitude of the northern front (upper bar) and of the centroid (lower bar) of the
hotspots per cluster, dark where the Mann-Kendall p < 0.05.

Inputs:  data/maps/clusters.nc, data/tables/cluster_shift_sp_0[0-2].csv, data/tables/cluster_shift_trends.csv
Outputs: output/figures/fig_cluster_shift.(png|pdf)

Author: Ehsan Modiri - UFZ
Date: 2026-12-11
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from scipy import ndimage

from fshift import style as st
from fshift.paths import FIG_DIR, SPECIES, maps, table

FRONT = {True: '#b2182b', False: '#f2b2a0'}           # dark: p < 0.05
CENTRE = {True: '#2166ac', False: '#a6c8e4'}
BUFFER = 20                                           # zone of a cluster, cells


def zones(L, buffer=BUFFER):
    """Zone of every cluster: its cells and all cells within buffer cells, each cell to the nearest cluster."""
    dist, (ii, jj) = ndimage.distance_transform_edt(L == 0, return_indices=True)
    return np.where(dist <= buffer, L[ii, jj], 0)


def main():
    C = maps('clusters')
    lat, lon = C.lat.values, C.lon.values
    T = table('cluster_shift_trends')
    species = list(SPECIES)
    tracks = {sp: (table(f'cluster_shift_{sp}'), zones(C[f'{sp}_cluster'].values)) for sp in species}
    years = sorted(set(tracks[species[0]][0].year))
    st.apply()
    ns = len(species)
    fig = plt.figure(figsize=(st.FULL, 2.0 * ns + 0.95))
    gs = fig.add_gridspec(ns, 2, width_ratios=[1.25, 1], wspace=0.25, hspace=0.3, left=0.08, right=0.98, top=0.97, bottom=0.18)
    cy, ny = st.discrete(np.arange(min(years) - 0.5, max(years) + 1.5, 1), 'viridis')
    axmaps, bars = [], []
    for r, sp in enumerate(species):
        t, Z = tracks[sp]
        ax = fig.add_subplot(gs[r, 0], projection=st.PC); axmaps.append(ax)
        zz = np.where(Z > 0, 1.0, np.nan)
        ax.pcolormesh(lon, lat, zz, cmap=matplotlib.colors.ListedColormap(['#c9c9c9']), transform=st.PC, rasterized=True, zorder=1)
        sc = ax.scatter(t.lon_c, t.lat_c, c=t.year, cmap=cy, norm=ny, s=6, lw=0, transform=st.PC, zorder=23)
        for k, g in t.groupby('cluster'):
            if g.lon_c.notna().any():
                ax.text(g.lon_c.mean() + 0.18, g.lat_c.mean() + 0.12, str(k), fontsize=st.CLUSTER_FONT, weight='bold', transform=st.PC, zorder=25)
        st.map_ax(ax, bottom=r == ns - 1); st.row_label(ax, SPECIES[sp])
        ax2 = fig.add_subplot(gs[r, 1]); bars.append(ax2)
        tt = T[(T.species == sp) & (T.period == 'all')]
        yy = np.arange(len(tt))
        # the northern front is the measure of movement (upper bar), the centroid supports it (lower bar)
        ax2.barh(yy - 0.2, tt.front_q95_trend, 0.38, color=[FRONT[q < 0.05] for q in tt.front_q95_p])
        ax2.barh(yy + 0.2, tt.lat_c_trend, 0.38, color=[CENTRE[q < 0.05] for q in tt.lat_c_p])
        st.cluster_ticks(ax2, list(tt.cluster)); ax2.invert_yaxis()
        ax2.axvline(0, color=st.INK, lw=0.5)
    lo = min(T[T.period == 'all'][['lat_c_trend', 'front_q95_trend']].min().min(), 0)
    hi = max(T[T.period == 'all'][['lat_c_trend', 'front_q95_trend']].max().max(), 0)
    xl = (min(-16, np.floor(lo) - 0.5), max(11, np.ceil(hi) + 0.5))   # same x range for all species
    for b in bars:
        b.set_xlim(*xl); b.set_xticks(np.arange(np.ceil(xl[0] / 5) * 5, xl[1], 5))
    cb = st.colorbar(fig, sc, axmaps, 'Year of the hotspot centroid', pad=0.05, fraction=0.03, shrink=0.95, aspect=30,
                     ticks=[y for y in years if y % 4 == 3 or y == years[-1]])
    for b, m in zip(bars, axmaps):
        st.align_to(b, m)
        mp, bp = m.get_position(), b.get_position()      # bars close to the maps, up to the right margin
        b.set_position([mp.x1 + 0.025, bp.y0, 0.93 - (mp.x1 + 0.025), bp.height])
    fig.canvas.draw()                                  # colourbar exactly as wide as the map column
    mb = axmaps[-1].get_position(); cp = cb.ax.get_position()
    cb.ax.set_position([mb.x0, cp.y0, mb.width, cp.height])
    st.label_like_colorbar(fig, cb, bars, 'Northward move (km decade$^{-1}$)')
    fig.canvas.draw()                                  # legend between the tick labels of the last bar panel and its title
    tb = bars[-1].get_tightbbox(fig.canvas.get_renderer()).transformed(fig.transFigure.inverted())
    x = (bars[-1].get_position().x0 + bars[-1].get_position().x1) / 2
    fig.legend(handles=[Patch(color=FRONT[True], label='Northern front'), Patch(color=CENTRE[True], label='Centroid')],
               loc='upper center', bbox_to_anchor=(x, tb.y0 - 0.004), ncol=2, handlelength=1.2,
               title='dark: p < 0.05, light: p ≥ 0.05', title_fontsize=st.FONT_SMALL)
    st.panel_labels(np.array([axmaps, bars]).T.ravel(), corner='lower left')
    st.save(fig, FIG_DIR, 'fig_cluster_shift')


if __name__ == '__main__':
    main()
