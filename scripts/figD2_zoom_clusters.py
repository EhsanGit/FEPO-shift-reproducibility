"""Fig. D2 (fig:zoom): hotspot clusters of P. perniciosus in the south-east of the Iberian Peninsula (clusters
whose yearly centroids lie east of 3.5 W and south of 39.5 N). Persistent cluster cells, the zone of each
cluster (20 cells, as in Fig. 4), and the yearly density-weighted centroid of the hotspots in each zone, coloured
by year, with an arrow from the mean of the first three to that of the last three years. Provincial borders and
towns from Natural Earth (downloaded by cartopy on first use).

The trap sites of the manuscript figure (FEPO training data and CLIMOS 2023-2024) are not drawn: these trap data are
not public and are not part of this repository.

Inputs:  data/maps/clusters.nc, data/maps/mean_density.nc, data/tables/cluster_shift_sp_01.csv
Outputs: output/figures/fig_zoom_clusters.(png|pdf)

Author: Ehsan Modiri - UFZ
Date: 2026-12-11
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy import ndimage
import cartopy.io.shapereader as shpreader
from shapely.geometry import box

from fshift import style as st
from fshift.paths import FIG_DIR, maps, table

SPECIES = 'sp_01'
BUFFER = 20
ZOOM_LON, ZOOM_LAT = -3.5, 39.5
ZONE = '#d6d0c4'                                   # zones of the clusters (warm grey)


def main():
    v = SPECIES
    tr = table(f'cluster_shift_{v}')
    z = tr.groupby('cluster')[['lon_c', 'lat_c']].mean()
    clusters = list(z[(z.lon_c > ZOOM_LON) & (z.lat_c < ZOOM_LAT)].index)   # cluster numbers change with new years
    print('zoom clusters', clusters)
    tr = tr[tr.cluster.isin(clusters)].dropna(subset=['lat_c', 'lon_c'])
    cl = maps('clusters')[f'{v}_cluster'].sortby('lat')
    L = cl.values
    dist, (ii, jj) = ndimage.distance_transform_edt(L == 0, return_indices=True)
    Z = np.where(dist <= BUFFER, L[ii, jj], 0)                         # zones as in Fig. 4
    sel = np.isin(Z, clusters)
    la, lo = cl.lat.values, cl.lon.values
    y0, y1 = la[sel.any(1)].min() - 0.08, la[sel.any(1)].max() + 0.08
    x0, x1 = lo[sel.any(0)].min() - 0.08, lo[sel.any(0)].max() + 0.08
    col = st.COLOURS[v]
    st.apply()
    w = st.FULL * 0.72
    fig = plt.figure(figsize=(w, w * 0.8 * (y1 - y0) / (x1 - x0) + 0.5))
    ax = fig.add_axes([0.08, 0.13, 0.78, 0.84], projection=st.PC)
    land = maps('mean_density')['land'].sortby('lat').values > 0        # zones on land only
    ax.pcolormesh(lo, la, np.where(sel & land, 1.0, np.nan), cmap=ListedColormap([ZONE]), transform=st.PC,
                  rasterized=True, zorder=1)
    ax.pcolormesh(lo, la, np.where(np.isin(L, clusters), 1.0, np.nan), cmap=ListedColormap([col]), alpha=0.45,
                  transform=st.PC, rasterized=True, zorder=2)
    prov = shpreader.natural_earth('10m', 'cultural', 'admin_1_states_provinces_lines')
    win = box(x0, y0, x1, y1)                                          # only non-empty lines in the window
    geoms = [g.intersection(win) for g in shpreader.Reader(prov).geometries() if g is not None and g.intersects(win)]
    ax.add_geometries([g for g in geoms if not g.is_empty], st.PC, facecolor='none', edgecolor='0.6', lw=0.35,
                      ls=(0, (3, 2)), zorder=3)
    places = shpreader.natural_earth('10m', 'cultural', 'populated_places')
    for r in shpreader.Reader(places).records():
        px, py = r.geometry.x, r.geometry.y
        if x0 < px < x1 and y0 < py < y1:
            ax.plot(px, py, 's', ms=3, color='0.35', alpha=0.6, transform=st.PC, zorder=4)
            ax.text(px + 0.02, py + 0.015, r.attributes['NAME'], fontsize=st.FONT_SMALL, color='0.3', alpha=0.8,
                    transform=st.PC, zorder=4)
    yrs = sorted(tr.year.unique())
    cy, ny = st.discrete(np.arange(min(yrs) - 0.5, max(yrs) + 1.5, 1), 'viridis')
    for k, g in tr.groupby('cluster'):
        g = g.sort_values('year')
        ax.plot(g.lon_c, g.lat_c, '-', color='0.45', lw=0.5, transform=st.PC, zorder=23)
        sc = ax.scatter(g.lon_c, g.lat_c, c=g.year, cmap=cy, norm=ny, s=11, lw=0.25, edgecolor=st.INK2, transform=st.PC, zorder=24)
        e, l = g.head(3)[['lon_c', 'lat_c']].mean(), g.tail(3)[['lon_c', 'lat_c']].mean()
        ax.annotate('', xy=(l.lon_c, l.lat_c), xytext=(e.lon_c, e.lat_c), xycoords=st.PC._as_mpl_transform(ax), zorder=25,
                    arrowprops=dict(arrowstyle='-|>', color='#b2182b', lw=1.2, mutation_scale=9))
        i = g.lat_c.idxmax()                                           # number just above the trajectory
        ax.text(g.lon_c[i], g.lat_c[i] + 0.05, str(k), fontsize=st.FONT + 1, weight='bold', ha='center', va='bottom',
                color=st.INK, transform=st.PC, zorder=26, bbox=dict(facecolor='white', edgecolor='none', alpha=0.7, pad=0.8))
    step = 0.5
    st.map_ax(ax, [x0, x1, y0, y1], xticks=np.arange(np.ceil(x0 / step) * step, x1, step),
              yticks=np.arange(np.ceil(y0 / step) * step, y1, step))
    ax.legend(handles=[Patch(color=col, alpha=0.45, label='Persistent hotspot cluster'),
                       Patch(color=ZONE, label=f'Zone of the cluster ({BUFFER} cells, about 35 km)'),
                       Line2D([], [], marker='o', ls='-', color='0.45', lw=0.5, mfc='#21918c', mec=st.INK2, mew=0.25, ms=3.5,
                              label='Yearly centroid of the hotspots in the zone'),
                       Line2D([], [], color='#b2182b', lw=1.2, label='First three to last three years')],
              loc='upper center', bbox_to_anchor=(0.5, -0.07), ncol=2, fontsize=st.FONT_SMALL)
    st.colorbar_right(fig, sc, [ax], 'Year', ticks=[y for y in yrs if y % 4 == 3 or y == yrs[-1]])
    st.save(fig, FIG_DIR, 'fig_zoom_clusters')


if __name__ == '__main__':
    main()
