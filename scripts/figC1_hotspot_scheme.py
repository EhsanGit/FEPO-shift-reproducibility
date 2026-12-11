"""Fig. C1 (fig:scheme): detection and movement of the hotspots on a synthetic density field (no input data).
(a) Density of one year and its hotspots (10 % highest cells); (b) share of the years in which a cell is a hotspot,
with the persistent hotspots (at least half of the years); (c) clusters of persistent hotspots (cells that touch at a
side or a corner, minimum size) and their zones (cells within a fixed distance, each cell to the nearest cluster);
(d) hotspots of the first and the last year in the zone of one cluster, with their density-weighted centroid and
northern front (95th percentile of the latitude); (e) yearly front and centroid of this cluster with the Theil-Sen
trend. The field has three blobs, one moving north, one moving south and one fixed, plus noise (seed 7).

Inputs:  none
Outputs: output/figures/fig_hotspot_scheme.(png|pdf)

Author: Ehsan Modiri - UFZ
Date: 2026-12-11
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
from scipy import ndimage
from scipy.stats import theilslopes
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap

from fshift import style as st
from fshift.paths import FIG_DIR

st.apply()
rng = np.random.default_rng(7)
NY, NX = 90, 120
YEARS = np.arange(1999, 2023)
TOP, PERSIST, MIN_CELLS, ZONE = 0.10, 0.5, 40, 12
yy, xx = np.mgrid[0:NY, 0:NX]


def blob(y0, x0, sy, sx, amp):
    return amp * np.exp(-((yy - y0) ** 2 / (2 * sy ** 2) + (xx - x0) ** 2 / (2 * sx ** 2)))


base = ndimage.gaussian_filter(rng.normal(size=(NY, NX)), 8) * 6
fields = []
for i, y in enumerate(YEARS):
    t = i / (len(YEARS) - 1)
    f = (1.2 + base + blob(30 + 14 * t, 30, 7, 9, 1.6)              # moves north (rows increase northward)
         + blob(55 - 12 * t, 85, 6, 10, 1.5)                        # moves south
         + blob(70, 40, 5, 6, 1.3)                                  # stays
         + ndimage.gaussian_filter(rng.normal(size=(NY, NX)), 2) * 0.9)
    fields.append(f)
D = np.array(fields)
hot = np.array([d >= np.quantile(d, 1 - TOP) for d in D])
share = hot.mean(0)
persistent = share >= PERSIST
lab, n = ndimage.label(persistent, structure=np.ones((3, 3)))
sizes = ndimage.sum(persistent, lab, range(1, n + 1))
keep = [i + 1 for i, s in enumerate(sizes) if s >= MIN_CELLS]
clusters = np.zeros_like(lab)
for k, c in enumerate(keep, 1):
    clusters[lab == c] = k
dist, (iy, ix) = ndimage.distance_transform_edt(clusters == 0, return_indices=True)
zone = np.where(dist <= ZONE, clusters[iy, ix], 0)
# cluster of the north-moving blob
c1 = int(np.bincount(clusters[25:45, 20:40].ravel(), minlength=len(keep) + 1)[1:].argmax() + 1)


def front_centroid(d, h, z):
    m = h & (zone == z)
    w = d[m]; lat = yy[m]
    order = np.argsort(lat); cw = np.cumsum(w[order]) / w.sum()
    return lat[order][np.searchsorted(cw, 0.95)], np.sum(w * lat) / w.sum(), np.sum(w * xx[m]) / w.sum()


fc = np.array([front_centroid(D[i], hot[i], c1) for i in range(len(YEARS))])

fig = plt.figure(figsize=(st.FULL, 4.3))
gs = fig.add_gridspec(2, 3, hspace=0.3, wspace=0.2, left=0.01, right=0.99, top=0.93, bottom=0.08)
ax = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[0, 2]),
      fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1:3])]
kw = dict(origin="lower", interpolation="nearest", aspect="auto")
yr = 10
ax[0].imshow(D[yr], cmap="YlGnBu", **kw)
ax[0].contour(hot[yr].astype(float), [0.5], colors=st.INK, linewidths=0.6)
ax[0].set_title(f"Density of one year and its hotspots\n(10 % highest cells, outlined)", fontsize=st.FONT)
im = ax[1].imshow(share, cmap="cividis", vmin=0, vmax=1, **kw)
ax[1].contour(persistent.astype(float), [0.5], colors="w", linewidths=0.7)
ax[1].set_title("Share of the years as hotspot\n(persistent if at least half, outlined)", fontsize=st.FONT)
cax = ax[1].inset_axes([1.025, 0, 0.035, 1]); cb = fig.colorbar(im, cax=cax)
cb.ax.tick_params(labelsize=st.FONT_SMALL); cb.set_ticks([0, 0.5, 1])
zc = ListedColormap(["#ffffff", "#d9d9d9", "#bdbdbd", "#a6a6a6", "#8c8c8c"][: len(keep) + 1])
ax[2].imshow(zone, cmap=zc, vmin=0, vmax=len(keep), **kw)
ax[2].imshow(np.ma.masked_where(clusters == 0, clusters), cmap=ListedColormap(["#4575b4"]), **kw)
for k in range(1, len(keep) + 1):
    cy, cx = ndimage.center_of_mass(clusters == k)
    ax[2].text(cx, cy, str(k), ha="center", va="center", fontsize=st.FONT, fontweight="bold", color="w")
ax[2].set_title("Clusters (blue) and their zones (grey),\neach cell to the nearest cluster", fontsize=st.FONT)
m = zone == c1
ys, ye = 0, len(YEARS) - 1
ax[3].imshow(np.where(m, 1.0, np.nan), cmap=ListedColormap(["#e6e6e6"]), **kw)
for i, col, lbl in [(ys, "#92c5de", str(YEARS[ys])), (ye, "#b2182b", str(YEARS[ye]))]:
    h = hot[i] & m
    ax[3].imshow(np.ma.masked_where(~h, h), cmap=ListedColormap([col]), alpha=0.75, **kw)
    ax[3].axhline(fc[i, 0], color=col, lw=1.0, ls="--")
    ax[3].plot(fc[i, 2], fc[i, 1], "o", ms=4.5, mfc=col, mec=st.INK, mew=0.5, label=lbl)
ax[3].annotate("", xy=(fc[ye, 2], fc[ye, 1]), xytext=(fc[ys, 2], fc[ys, 1]),
               arrowprops=dict(arrowstyle="->", color=st.INK, lw=0.8))
ax[3].text(0.02, 0.03, "dashed, front\ndot, centroid", transform=ax[3].transAxes, fontsize=st.FONT_SMALL, color=st.INK2)
ax[3].legend(loc="upper right", fontsize=st.FONT_SMALL, frameon=False, handletextpad=0.2)
r0, r1 = np.where(m.any(1))[0][[0, -1]]; c0, c1x = np.where(m.any(0))[0][[0, -1]]
xc, yc = (c0 + c1x) / 2, (r0 + r1) / 2; half = max(c1x - c0, (r1 - r0) / 0.75) / 2 + 2
ax[3].set_xlim(xc - half, xc + half); ax[3].set_ylim(yc - 0.75 * half, yc + 0.75 * half)
ax[3].set_title(f"Hotspots of the first and last year, zone {c1}", fontsize=st.FONT)
for j, (lab_, col) in enumerate([("Front", "#b2182b"), ("Centroid", "#2166ac")]):
    v = fc[:, j]
    ax[4].plot(YEARS, v, "o-", ms=2.5, lw=0.7, color=col, label=lab_)
    s, i0, _, _ = theilslopes(v, YEARS)
    ax[4].plot(YEARS, i0 + s * YEARS, color=col, lw=1.2, alpha=0.6)
ax[4].set_xlabel("Year", fontsize=st.FONT); ax[4].set_ylabel("Northward position (cells)", fontsize=st.FONT)
ax[4].legend(fontsize=st.FONT_SMALL, frameon=False, loc="lower right")
ax[4].tick_params(labelsize=st.FONT_SMALL)
ax[4].set_title(f"Yearly front and centroid of cluster {c1} and their Theil–Sen trends", fontsize=st.FONT)
for x in ax[:4]:
    x.set_xticks([]); x.set_yticks([])
    for sp_ in x.spines.values():
        sp_.set_visible(True); sp_.set_color(st.INK2); sp_.set_linewidth(0.6)
st.panel_labels(ax)
st.save(fig, FIG_DIR, "fig_hotspot_scheme")
print("clusters", len(keep), "zone cluster", c1, "front trend", round(theilslopes(fc[:, 0], YEARS)[0] * 10, 2),
      "centroid trend", round(theilslopes(fc[:, 1], YEARS)[0] * 10, 2), "cells per decade")
