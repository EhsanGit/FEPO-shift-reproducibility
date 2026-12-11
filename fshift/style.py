"""Common style of the FEPO shift figures: grey land on a light blue sea, black coastline, grey borders, whole-degree
tick labels (4°W, 40°N) without gridlines, discrete colour classes (BoundaryNorm) and a full-height colourbar with
a bold label. Sizes are for a journal page: full width 180 mm, base font 8 pt.

Use in a figure script:
    from fshift import style as st
    st.apply()
    fig, axes = st.map_axes(1, 3)
    im = st.pcolor(ax, da, *st.discrete(st.LEVELS["change"], "RdBu_r"))
    st.map_ax(ax)
    st.colorbar(fig, im, axes, "label [unit]")
    st.panel_labels(axes)
    st.save(fig, outdir, "fig_name")
"""
from __future__ import annotations

import os
import string
import warnings

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
import cartopy.crs as ccrs
import cartopy.feature as cfeature

warnings.filterwarnings("ignore", category=RuntimeWarning, module="shapely")   # empty geometries of cartopy features

PC = ccrs.PlateCarree()
SPECIES = {"sp_00": "P. papatasi", "sp_01": "P. perniciosus", "sp_02": "P. sergenti", "sp_03": "P. tobbi"}
COLOURS = {"sp_00": "#b2182b", "sp_01": "#2166ac", "sp_02": "#1b7837", "sp_03": "#762a83"}
EXTENT = [-9.8, 4.4, 35.9, 44.0]          # Iberian Peninsula with the Balearic Islands
XTICKS = [-8, -4, 0, 4]
YTICKS = [36, 38, 40, 42, 44]
LAND_FACE = "#e6e6e6"
OCEAN_FACE = "#dceef8"
FULL = 7.09                                # full page width, inch (180 mm)
MAP_ASPECT = 0.62                          # height/width of an Iberian map panel
FONT = 7.0                                 # labels and legends
FONT_SMALL = 6.2                           # tick labels
CLUSTER_FONT = FONT_SMALL                  # cluster numbers on maps and side panels
INK, INK2 = "#1a1a1a", "#4d4d4d"           # text and axes

LEVELS = {
    "density": np.arange(0.0, 4.0 + 0.5, 0.5),        # log density ln(1 + D), annual or monthly mean
    "change": np.arange(-0.6, 0.6 + 0.1, 0.1),        # change of the mean density
    "freq": np.linspace(0.0, 1.0, 11),                 # hotspot frequency, share of days or years
    "dfreq": np.arange(-0.2, 0.2 + 0.05, 0.05),        # change of the hotspot frequency
    "prob": np.linspace(0.0, 1.0, 11),                 # probability of presence
    "days": np.arange(0, 360 + 30, 30),                # active days per year
    "ddays": np.arange(-60, 60 + 10, 10),              # change of the active days
}


FONT_DIR = os.path.expanduser("~/.fonts")      # optional Helvetica or Arial .ttf files
DT = r"$\tilde{D}$"                            # log density ln(1 + D) in normal labels
DT_BOLD = r"$\mathbfit{\tilde{D}}$"            # in bold labels (colourbars)


def _font():
    """Helvetica as in the manuscript (.ttf files in ~/.fonts), then Arial (~/.fonts or installed), otherwise
    DejaVu Sans. The Helvetica collection of macOS (.ttc) is not used, as some glyphs fail to render from it."""
    import glob
    from matplotlib import font_manager
    for fam in ("Helvetica", "Arial"):
        files = glob.glob(os.path.join(FONT_DIR, f"{fam}*.ttf"))
        if files:
            for f in files:
                font_manager.fontManager.addfont(f)
            return fam
    if any(f.name == "Arial" and f.fname.endswith(".ttf") for f in font_manager.fontManager.ttflist):
        return "Arial"
    return "DejaVu Sans"


def apply():
    """Fonts, sizes and line widths of all figures."""
    fam = _font()
    plt.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": [fam, "Liberation Sans", "DejaVu Sans"],
        "mathtext.fontset": "custom", "mathtext.rm": fam, "mathtext.it": f"{fam}:italic", "mathtext.bf": f"{fam}:bold",
        "mathtext.bfit": f"{fam}:bold:italic", "mathtext.sf": fam, "mathtext.cal": fam,
        "font.size": FONT, "axes.titlesize": FONT, "axes.labelsize": FONT,
        "xtick.labelsize": FONT_SMALL, "ytick.labelsize": FONT_SMALL, "legend.fontsize": FONT_SMALL,
        "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
        "axes.edgecolor": INK2, "axes.linewidth": 0.5, "axes.labelcolor": INK, "text.color": INK,
        "axes.spines.top": False, "axes.spines.right": False,
        "xtick.color": INK2, "ytick.color": INK2, "xtick.labelcolor": INK, "ytick.labelcolor": INK,
        "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
        "lines.linewidth": 1.1, "lines.markersize": 3.2, "patch.linewidth": 0.5,
        "legend.frameon": False, "legend.handlelength": 1.8, "legend.borderaxespad": 0.3,
        "legend.columnspacing": 1.2, "legend.handletextpad": 0.5,
        "savefig.dpi": 300, "pdf.fonttype": 42, "ps.fonttype": 42,
    })


def discrete(levels, cmap_name, extend="neither"):
    """Discrete colour classes on the given levels; NaN is transparent."""
    levels = np.asarray(levels, dtype=float)
    n = len(levels) - 1 + (extend in ("min", "both")) + (extend in ("max", "both"))
    base = plt.get_cmap(cmap_name, n)
    cmap = ListedColormap(base(np.arange(n)))
    cmap.set_bad((1, 1, 1, 0))
    return cmap, BoundaryNorm(levels, ncolors=n, extend=extend)


def _deg(v):
    v = round(float(v), 2)
    return f"{abs(v):g}"


def lon_label(x):
    return f"{_deg(x)}°W" if x < 0 else f"{_deg(x)}°E" if x > 0 else "0°"


def lat_label(y):
    return f"{_deg(y)}°S" if y < 0 else f"{_deg(y)}°N" if y > 0 else "0°"


def map_ax(ax, extent=EXTENT, left=True, bottom=True, scale="10m", xticks=XTICKS, yticks=YTICKS):
    """Map style: sea, land, coastline and borders, whole-degree ticks on the left and bottom only."""
    ax.set_extent(extent, crs=PC)
    ax.set_facecolor(OCEAN_FACE)
    ax.add_feature(cfeature.OCEAN.with_scale(scale), facecolor=OCEAN_FACE, edgecolor="none", zorder=0)
    ax.add_feature(cfeature.LAND.with_scale(scale), facecolor=LAND_FACE, edgecolor="none", zorder=0.5)
    ax.add_feature(cfeature.COASTLINE.with_scale(scale), linewidth=0.5, edgecolor="black", zorder=20)
    ax.add_feature(cfeature.BORDERS.with_scale(scale), linewidth=0.35, edgecolor="dimgray", zorder=21)
    xt = [x for x in xticks if extent[0] <= x <= extent[1]]
    yt = [y for y in yticks if extent[2] <= y <= extent[3]]
    ax.set_xticks(xt, crs=PC); ax.set_yticks(yt, crs=PC)
    ax.set_xticklabels([lon_label(x) for x in xt] if bottom else [])
    ax.set_yticklabels([lat_label(y) for y in yt] if left else [])
    ax.tick_params(length=2.5, pad=1.5)
    for s in ax.spines.values():
        s.set_visible(True); s.set_linewidth(0.6)


def map_axes(nrows, ncols, width=FULL, extra_h=0.55, wspace=0.04, hspace=0.12):
    """Grid of Iberian map panels for a page-wide figure; extra_h (inch) leaves room for a colourbar below."""
    w = width / ncols
    fig, axes = plt.subplots(nrows, ncols, figsize=(width, nrows * w * MAP_ASPECT * (1 + hspace) + extra_h),
                             subplot_kw={"projection": PC}, squeeze=False)
    fig.subplots_adjust(left=0.06, right=0.99, top=0.97, bottom=extra_h / (nrows * w * MAP_ASPECT * (1 + hspace) + extra_h) + 0.05,
                        wspace=wspace, hspace=hspace)
    return fig, axes


def pcolor(ax, da, cmap, norm, **kw):
    return ax.pcolormesh(da.lon, da.lat, da, cmap=cmap, norm=norm, transform=PC, rasterized=True, zorder=1, **kw)


def colorbar(fig, mappable, axes, label, orientation="horizontal", ticks=None, **kw):
    """Colourbar under (or right of) a row/column of panels, label in bold."""
    axes = list(np.ravel(axes))
    opts = dict(fraction=0.045, pad=0.06, shrink=0.7, aspect=40) if orientation == "horizontal" else \
        dict(fraction=0.03, pad=0.02, shrink=0.9, aspect=25)
    opts.update(kw)
    cb = fig.colorbar(mappable, ax=axes, orientation=orientation, ticks=ticks, **opts)
    cb.set_label(label, fontweight="bold", labelpad=3 if orientation == "horizontal" else 10,
                 rotation=0 if orientation == "horizontal" else 270)
    cb.outline.set_linewidth(0.4); cb.outline.set_edgecolor(INK2); cb.ax.tick_params(length=2, width=0.4)
    return cb


def colorbar_right(fig, mappable, axes, label, ticks=None, pad=0.012, width=0.014):
    """Colourbar to the right of the panels, as high as the map boxes (after aspect), bold label."""
    fig.canvas.draw()
    boxes = [ax.get_position() for ax in np.ravel(axes)]
    x1 = max(b.x1 for b in boxes); y0 = min(b.y0 for b in boxes); y1 = max(b.y1 for b in boxes)
    cax = fig.add_axes([x1 + pad, y0, width, y1 - y0])
    cb = fig.colorbar(mappable, cax=cax, ticks=ticks)
    cb.set_label(label, fontweight="bold", rotation=270, labelpad=12 + 9 * label.count("\n"))
    cb.outline.set_linewidth(0.4); cb.outline.set_edgecolor(INK2); cb.ax.tick_params(length=2, width=0.4)
    return cb


def align_to(ax, ref):
    """Give ax the vertical extent of the drawn map box of ref (for side panels next to maps)."""
    ax.figure.canvas.draw()
    r, p = ref.get_position(), ax.get_position()
    ax.set_position([p.x0, r.y0, p.width, r.height])


def label_like_colorbar(fig, cb, axes, text):
    """Bold label under a column of side panels, on the same line and in the same font as the label of colourbar cb."""
    fig.canvas.draw()
    lab = cb.ax.xaxis.label
    bb = lab.get_window_extent().transformed(fig.transFigure.inverted())
    boxes = [ax.get_position() for ax in np.ravel(axes)]
    x = (min(b.x0 for b in boxes) + max(b.x1 for b in boxes)) / 2
    fig.text(x, (bb.y0 + bb.y1) / 2, text, ha="center", va="center", fontweight="bold",
             fontsize=lab.get_fontsize())


def cluster_ticks(ax, numbers, right=True):
    """Cluster numbers as y tick labels, bold and in the size of the numbers on the maps; on the right by default.
    Both label sets are styled, as tick_right() switches to the second one."""
    ax.set_yticks(range(len(numbers)), [str(k) for k in numbers])
    if right:
        ax.yaxis.tick_right(); ax.spines["left"].set_visible(False); ax.spines["right"].set_visible(True)
    ax.tick_params(axis="y", labelsize=CLUSTER_FONT, length=2)
    for t in ax.yaxis.get_ticklabels(which="both") + [tk.label2 for tk in ax.yaxis.get_major_ticks()]:
        t.set_fontweight("bold"); t.set_fontsize(CLUSTER_FONT)


def species_title(ax, sp, **kw):
    ax.set_title(SPECIES[sp], style="italic", fontweight="bold", **kw)


def row_label(ax, text, italic=True):
    ax.text(-0.21, 0.5, text, transform=ax.transAxes, rotation=90, va="center", ha="center",
            style="italic" if italic else "normal", fontweight="bold", fontsize=FONT + 0.5)


def panel_labels(axes, start=0, x=0.015, y=0.975, inside=True, corner="upper left"):
    """(a), (b), ... in a corner of each panel ("upper left" or "lower left"), row by row."""
    if corner == "lower left":
        y = 0.025
    for i, ax in enumerate(np.ravel(axes)):
        t = ax.text(x, y, f"({string.ascii_lowercase[start + i]})", transform=ax.transAxes, ha="left",
                    va="bottom" if corner == "lower left" else "top", fontweight="bold", fontsize=FONT + 0.5, zorder=30)
        if inside:
            t.set_bbox(dict(facecolor="white", edgecolor="none", alpha=0.75, pad=1.2))


def years_text(ys):
    """Years of a period: 1999-2005, a single year, or a compact list if years are missing."""
    ys = sorted(ys)
    if len(ys) == 1:
        return str(ys[0])
    if ys[-1] - ys[0] + 1 == len(ys):
        return f"{ys[0]}–{ys[-1]}"
    runs, s = [], ys[0]
    for p, q in zip(ys, ys[1:] + [None]):
        if q != p + 1:
            runs.append(str(s) if s == p else f"{s}–{p}"); s = q
    return ", ".join(runs)


def save(fig, outdir, name):
    outdir = str(outdir)
    os.makedirs(outdir, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(outdir, f"{name}.{ext}"), dpi=300, bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)
    print("written", os.path.join(outdir, name))
