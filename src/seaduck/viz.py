"""Static figure style and map helpers (matplotlib).

Visual identity: a pale-sea / warm-paper cartographic base, restrained
categorical hues validated for colour-vision deficiency (see notebook §00), a
single-hue-family sequential map ("mako") for importance, and a muted diverging
map ("vlag") for differences. Node symbol AREA is proportional to node weight.
(R/scatterpie made the radius proportional to weight; this is a presentational
change only.)
"""

from __future__ import annotations

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import seaborn as sns
from matplotlib.collections import LineCollection, PatchCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Patch, Wedge
from shapely.geometry import LineString, box

from . import FIGURES, geo

# ----------------------------------------------------------------------------- palette
INK = "#1E2A33"
INK_2 = "#5B6770"
OCEAN = "#E4ECF0"
LAND = "#FAF8F3"
COAST = "#AEB9BF"
BORDER = "#CDD4D8"
EDGE = "#2B3A44"

SEASON_COLORS = {"W": "#1F6FB4", "S": "#2A9D6E", "B": "#C8452F", "F": "#D98A0F"}
SPECIES_COLORS = {"BLSC": "#5650A8", "SUSC": "#14978A", "WWSC": "#C9782A"}
REGION_COLORS = {"east": "#B0456E", "west": "#5A4BB0"}
MODULE_COLORS = ["#2276C2", "#19A08E", "#C99A0E", "#D2473A", "#7A6FB0", "#8C8C8C"]
FLYWAY_STYLE = dict(color="#3B4A55", lw=0.9, ls=(0, (5, 3)), alpha=0.75)

SEQ = sns.color_palette("mako_r", as_cmap=True)      # low = pale, high = deep
DIV = sns.color_palette("vlag", as_cmap=True)


def module_colors(k: int) -> list[str]:
    return MODULE_COLORS[:k]


def set_style():
    mpl.rcParams.update({
        "font.family": ["Segoe UI", "Arial", "DejaVu Sans"],
        "font.size": 9,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.labelcolor": INK,
        "axes.edgecolor": INK_2,
        "axes.linewidth": 0.6,
        "text.color": INK,
        "xtick.color": INK_2,
        "ytick.color": INK_2,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "legend.frameon": False,
        "legend.fontsize": 8,
        "legend.title_fontsize": 8.5,
        "figure.dpi": 110,
        "savefig.dpi": 220,
        "savefig.bbox": "tight",
        "figure.facecolor": "white",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": False,
    })


def save(fig, name: str):
    FIGURES.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGURES / f"{name}.png")
    return FIGURES / f"{name}.png"


# ----------------------------------------------------------------------------- base map
def data_extent(lon, lat, pad: float = 3.5e5):
    x, y = geo.project(lon, lat)
    return (x.min() - pad, x.max() + pad, y.min() - pad, y.max() + pad)


def base_map(ax, extent, grid: bool = True, flyways: bool = False, borders: bool = True,
             labels: bool = True):
    bm = geo.basemap()
    ax.set_facecolor(OCEAN)
    bm["land"].plot(ax=ax, color=LAND, edgecolor=COAST, linewidth=0.35, zorder=1)
    if borders:
        bm["admin1"].boundary.plot(ax=ax, color=BORDER, linewidth=0.25, zorder=1.1)
        bm["countries"].boundary.plot(ax=ax, color=COAST, linewidth=0.45, zorder=1.2)
    bm["lakes"].plot(ax=ax, color=OCEAN, edgecolor=COAST, linewidth=0.25, zorder=1.3)
    if flyways:
        for xs, ys in geo.flyway_boundaries():
            ax.plot(xs, ys, zorder=1.6, **FLYWAY_STYLE)
        for name, (lo, la) in {"Pacific": (-121.5, 41.5), "Central": (-101, 39.5),
                               "Mississippi": (-89.5, 37.5), "Atlantic": (-79.5, 38.2)}.items():
            x, y = geo.project(lo, la)
            ax.text(x, y, name, fontsize=7, color=INK_2, style="italic", ha="center", zorder=1.7)
    if grid:
        w, h = extent[1] - extent[0], extent[3] - extent[2]
        for lab, xy in geo.graticule():
            ax.plot(xy[:, 0], xy[:, 1], color="white", lw=0.6, alpha=0.9, zorder=0.9)
            if not labels:
                continue
            line = LineString(xy)
            if lab.endswith("W"):   # meridians labelled along the bottom edge
                p = line.intersection(LineString([(extent[0], extent[2]), (extent[1], extent[2])]))
                if p.geom_type == "Point" and p.x > extent[0] + 0.08 * w:
                    ax.text(p.x, extent[2] + 0.012 * h, lab, fontsize=6.5, color=INK_2, ha="center",
                            va="bottom", zorder=5)
            else:                   # parallels labelled along the left edge
                p = line.intersection(LineString([(extent[0], extent[2]), (extent[0], extent[3])]))
                if p.geom_type == "Point" and p.y > extent[2] + 0.08 * h:
                    ax.text(extent[0] + 0.008 * w, p.y, lab, fontsize=6.5, color=INK_2, ha="left",
                            va="center", zorder=5)
    ax.set_xlim(extent[0], extent[1])
    ax.set_ylim(extent[2], extent[3])
    ax.set_aspect("equal")
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_xlabel(""); ax.set_ylabel("")
    for s in ax.spines.values():
        s.set_visible(True); s.set_color(COAST); s.set_linewidth(0.6)
    return ax


def scale_bar(ax, length_km: int = 1000, loc=(0.70, 0.05)):
    x0, x1 = ax.get_xlim(); y0, y1 = ax.get_ylim()
    x = x0 + loc[0] * (x1 - x0); y = y0 + loc[1] * (y1 - y0)
    L = length_km * 1000
    for i in range(4):
        ax.add_patch(plt.Rectangle((x + i * L / 4, y), L / 4, (y1 - y0) * 0.008,
                                   facecolor=INK if i % 2 == 0 else "white", edgecolor=INK, lw=0.5, zorder=6))
    ax.text(x + L / 2, y + (y1 - y0) * 0.018, f"{length_km:,} km", ha="center", va="bottom", fontsize=7, zorder=6)


# ----------------------------------------------------------------------------- marks
def draw_edges(ax, geoms, weights, color=EDGE, lw=(0.15, 2.6), alpha=(0.12, 0.7), wmax=None, zorder=2):
    w = np.asarray(weights, float)
    wmax = wmax or w.max()
    f = np.clip(w / wmax, 0, 1)
    order = np.argsort(f)
    segs = [geoms[i] for i in order]
    lws = lw[0] + (lw[1] - lw[0]) * f[order]
    rgba = [mpl.colors.to_rgba(color, alpha[0] + (alpha[1] - alpha[0]) * np.sqrt(v)) for v in f[order]]
    ax.add_collection(LineCollection(segs, linewidths=lws, colors=rgba, capstyle="round", zorder=zorder))


def radius(w, wref, rmax):
    """Area-proportional symbol radius in map units."""
    return rmax * np.sqrt(np.asarray(w, float) / wref)


def draw_pies(ax, x, y, fractions, colors, radii, zorder=4, edge="white"):
    order = np.argsort(-np.asarray(radii))  # big first, small on top
    patches, fcs = [], []
    for i in order:
        fr = np.asarray(fractions[i], float)
        if fr.sum() <= 0:
            continue
        fr = fr / fr.sum()
        start = 90.0
        for f, c in zip(fr, colors):
            if f <= 0:
                continue
            patches.append(Wedge((x[i], y[i]), radii[i], start, start + 360 * f))
            fcs.append(c)
            start += 360 * f
        # outline ring
        patches.append(Circle((x[i], y[i]), radii[i]))
        fcs.append("none")
    pc = PatchCollection(patches, facecolors=fcs, edgecolors=[edge if c != "none" else INK for c in fcs],
                         linewidths=[0.35 if c != "none" else 0.45 for c in fcs], zorder=zorder)
    ax.add_collection(pc)


def draw_nodes(ax, x, y, radii, facecolors, zorder=4, edgecolor="white", lw=0.5, alpha=0.95):
    order = np.argsort(-np.asarray(radii))
    patches = [Circle((x[i], y[i]), radii[i]) for i in order]
    fc = [facecolors[i] for i in order]
    ax.add_collection(PatchCollection(patches, facecolors=fc, edgecolors=edgecolor, linewidths=lw,
                                      alpha=alpha, zorder=zorder))


def size_legend(ax, values, wref, rmax, loc=(0.06, 0.08), title="Node weight", fmt="{:.0f}"):
    """Nested-circle size key (as in the paper's figures), anchored in axes fraction."""
    x0, x1 = ax.get_xlim(); y0, y1 = ax.get_ylim()
    cx = x0 + loc[0] * (x1 - x0)
    base = y0 + loc[1] * (y1 - y0)
    rs = radius(values, wref, rmax)
    cx = cx + rs.max()
    gap = 0.032 * (y1 - y0)            # minimum vertical spacing between labels
    lx = cx + max(rs.max() * 1.4, 0.02 * (x1 - x0))
    label_y = None
    for v, r in sorted(zip(values, rs), key=lambda t: -t[1]):
        top = base + 2 * r
        label_y = top if label_y is None else min(top, label_y - gap)
        ax.add_patch(Circle((cx, base + r), r, facecolor="none", edgecolor=INK_2, lw=0.6, zorder=6))
        ax.plot([cx, lx - 0.004 * (x1 - x0), ], [top, label_y], color=INK_2, lw=0.4, zorder=6)
        ax.text(lx, label_y, fmt.format(v), va="center", fontsize=6.5, color=INK_2, zorder=6)
    ax.text(cx - rs.max(), base + 2 * rs.max() + (y1 - y0) * 0.025, title, fontsize=7, color=INK, zorder=6,
            fontweight="bold")


def width_legend(ax, values, wmax, lw=(0.15, 2.6), title="Movements (Σ weight)", loc="upper left", **kw):
    handles = [Line2D([], [], color=EDGE, lw=lw[0] + (lw[1] - lw[0]) * min(v / wmax, 1)) for v in values]
    return ax.legend(handles, [f"{v:g}" for v in values], title=title, loc=loc, handlelength=2.2, **kw)


def category_legend(ax, labels, colors, title=None, loc="upper left", **kw):
    handles = [Patch(facecolor=c, edgecolor="white", label=l) for l, c in zip(labels, colors)]
    return ax.legend(handles=handles, title=title, loc=loc, **kw)


def panel_label(ax, s, x=0.012, y=0.985):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=11, fontweight="bold", va="top", ha="left",
            color=INK, zorder=10,
            bbox=dict(boxstyle="square,pad=0.15", facecolor="white", edgecolor="none", alpha=0.8))


def colorbar(fig, ax, cmap, norm, label, loc=(0.035, 0.42, 0.018, 0.25)):
    cax = ax.inset_axes(loc)
    cb = fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax)
    cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=6.5, length=2)
    cax.set_title(label, fontsize=7, loc="left", pad=4)
    return cb
