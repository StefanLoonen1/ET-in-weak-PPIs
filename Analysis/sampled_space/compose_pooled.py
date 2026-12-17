#!/usr/bin/env python
"""
Step 3b: docking vs MD, each pooled into one colour (publication panels).

Writes separate panels, with no panel letters, titles or
explanatory text (that goes in the caption):
  exports/a_structure.png             FMN positions of all docking poses + MD medoids, top view
                                      onto the ET site (transparent)
  exports/a_labels.svg                labels for a_structure.png, same pixel size: place on top
  exports/c_distance.{svg,pdf,png}    FMN-[4Fe-4S] distance distributions
  exports/d_orientation.{svg,pdf,png} distance vs FldA orientation
  exports/e_probe.{svg,pdf,png}       closest solvent-probe approach to the cluster (probe_depth.py)
  exports/e_probe_dock.{svg,pdf,png}  the same, with the filtered docking poses overlaid (outline)
  sampled_space_pooled_v2.png         preview of the three side by side
Inputs: geometry.csv, panels/P_fmn_top.png (+ .json anchors) from render_pymol.py --set pooled.

Sizes: MD medoids are scaled so that glyph area grows with cluster population
(fraction of the trajectory's frames): structure sphere radius 0.6 + 3.2*sqrt(w) A
(render_pymol.py), scatter area 4 + 260*w pt^2 here. Each of the 9 trajectories counts
equally.
"""
import csv
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.image as mpimg
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from compose_figure import DPI, HERE, rows

# ============================== INPUTS =====================================
EXPORTS = os.path.join(HERE, "exports")
PANEL_A = os.path.join(HERE, "panels", "P_fmn_top.png")
# label text and its left edge, as a fraction of the cropped image (empty right-hand margin);
# leader lines go to the anchors written by render_pymol.py
LABELS_A = {"MD group HDOCK closed 22": ("MD, closed start", 0.74, 0.24),
            "site": ("[4Fe-4S]", 0.74, 0.41),
            "MD group ZDOCK open 3": ("MD, open start", 0.74, 0.60)}
PREVIEW = os.path.join(HERE, "sampled_space_pooled_v2.png")
DOCK_C, MD_C = "#CC79A7", "#009E73"      # = POOL_COLORS in render_pymol.py (FldA pink / bluish green)
DOCK_PALE = "#EBC9DC"                   # = pale(DOCK_C, 0.5), docking poses rejected by the filter
PLOT_SIZE = (3.3, 2.5)                  # inches, one plot panel
A_DPI = 600                             # a_structure.png / a_labels.svg: px per inch (2400 px = 4 in)
XLABEL = "FMN – [4Fe-4S] min. distance (Å)"
PROBE_CSV = os.path.join(HERE, "probe_depth.csv")
PROBE_DOCK_CSV = os.path.join(HERE, "probe_depth_dock.csv")   # filtered docking poses (probe_depth.py dock)
STATE_C = {"open": "#56B4E9", "closed": "#E69F00"}   # IspG open / closed, as in the paper figures
PROBE_RADII_E = [1.4, 2.0, 2.6, 3.2, 3.8, 4.4, 5.0, 5.6, 6.2, 6.8]   # probe radii shown in panel e (subset of probe_depth.py RADII)
LEGEND_FS = 6.5                         # legend font size (pt); FigureS6.ipynb sets the paper style
EDGE_C = "white"                        # marker edge colour in panel d (paper figures: black)
LABEL_FS = 7                            # label size in panel a (pt)
PANEL_LEGENDS = True                    # legends inside panels c/d; FigureS6.ipynb uses one shared key instead
# ===========================================================================

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7, "axes.linewidth": 0.6,
                     "axes.edgecolor": "black", "xtick.color": "black", "ytick.color": "black",
                     "axes.labelcolor": "black", "text.color": "black",
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "svg.fonttype": "none", "pdf.fonttype": 42})


def split(R):
    dock = [r for r in R if r["kind"] == "dock"]
    return dock, [r for r in dock if r["paper_pass"] == "1"], [r for r in R if r["kind"] == "md"]


def panel_c(ax, R):
    dock, ok, md = split(R)
    w = np.array([r["weight"] for r in md])
    bins = np.arange(4, 62, 2.0)
    ax.hist([r["d"] for r in dock], bins=bins, weights=np.ones(len(dock)) / len(dock), color=DOCK_PALE)
    ax.hist([r["d"] for r in ok], bins=bins, weights=np.ones(len(ok)) / len(dock), color=DOCK_C)
    ax.hist([r["d"] for r in md], bins=bins, weights=w / w.sum(), histtype="step", lw=1.4, color=MD_C)
    ax.axvline(20, color="black", lw=0.6, ls=(0, (3, 2)))
    ax.set_xlim(4, 62)
    ax.set_xlabel(XLABEL); ax.set_ylabel("fraction of poses")
    ax.spines[["top", "right"]].set_visible(False)
    h = [Patch(color=DOCK_PALE, label=f"docking, all ({len(dock)})"),
         Patch(color=DOCK_C, label=f"docking, passed filter ({len(ok)})"),
         Line2D([], [], color=MD_C, lw=1.4, label=f"MD medoids ({len(md)})")]
    if PANEL_LEGENDS:
        ax.legend(handles=h, frameon=False, fontsize=LEGEND_FS, loc="upper right", handlelength=1.4)


def panel_d(ax, R):
    dock, ok, md = split(R)
    for r in dock:
        if r["paper_pass"] != "1":
            ax.scatter(r["d"], r["alpha"], s=6, color=DOCK_PALE, lw=0, zorder=1)
    for r in sorted(md, key=lambda r: -r["weight"]):
        ax.scatter(r["d"], r["alpha"], s=4 + 260 * r["weight"], color=MD_C,
                   edgecolor=EDGE_C, lw=0.4, zorder=2)
    for r in ok:
        ax.scatter(r["d"], r["alpha"], s=18, color=DOCK_C, edgecolor=EDGE_C, lw=0.5, zorder=3)
    for r in dock:
        if r["selected"] == "1":
            ax.scatter(r["d"], r["alpha"], s=60, facecolor="none", edgecolor="black", lw=0.9, zorder=4)
    ax.set_xlim(4, 62); ax.set_ylim(0, 180); ax.set_yticks(range(0, 181, 30))
    ax.set_xlabel(XLABEL); ax.set_ylabel("FldA orientation α (°)")
    ax.spines[["top", "right"]].set_visible(False)
    if PANEL_LEGENDS:
        ax.legend(handles=[Line2D([], [], ls="", marker="o", ms=7, mfc="none", mec="black", mew=0.9,
                                  label="MD starting pose")],
                  frameon=False, fontsize=LEGEND_FS, loc="upper left", handletextpad=0.3)


def wkde(x, w, grid, bw=0.5):
    k = np.exp(-0.5 * ((grid[:, None] - x[None]) / bw) ** 2) @ w
    return k / k.max()


def panel_e(ax, R, dock=False):
    """closest probe approach to the cluster (FldA-facing side) vs probe radius: split violins of
    the MD medoids (population-weighted, open left / closed right), tick = MD starting structure"""
    P = list(csv.DictReader(open(PROBE_CSV)))
    w = {r["file"]: r["weight"] for r in R if r["kind"] == "md"}
    grid = np.linspace(0, 25, 501)
    D = list(csv.DictReader(open(PROBE_DOCK_CSV))) if dock else []
    for p in PROBE_RADII_E:
        for st, side in (("open", -1), ("closed", 1)):
            M = [r for r in P if r["kind"] == "md" and r["cond"] == f"nhq_{st}" and float(r["probe"]) == p]
            x = np.array([float(r["d_face"]) for r in M]); ww = np.array([w[r["file"]] for r in M])
            k = wkde(x, ww / ww.sum(), grid) * 0.28
            ax.fill_betweenx(grid, p, p + side * k, where=k > 0.004, color=STATE_C[st], alpha=0.75, lw=0)
            s0 = [float(r["d_face"]) for r in P if r["kind"] == "start" and r["cond"] == st and float(r["probe"]) == p]
            ax.plot([p, p + side * 0.25], s0 * 2, color="black", lw=0.9)
            if dock:
                x = np.array([float(r["d_face"]) for r in D if r["cond"] == st and float(r["probe"]) == p])
                k = wkde(x, np.ones(len(x)) / len(x), grid) * 0.28
                k[k < 0.004] = np.nan
                ax.plot(p + side * k, grid, color=DOCK_C, lw=0.8)
    ax.set_xticks(PROBE_RADII_E)
    ax.set_xlabel("probe radius (Å)"); ax.set_ylabel("closest probe approach to [4Fe-4S],\nFldA-facing side (Å)")
    ax.set_ylim(0, None)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(handles=[Patch(color=STATE_C["open"], alpha=0.75, label="open, MD medoids"),
                       Patch(color=STATE_C["closed"], alpha=0.75, label="closed, MD medoids"),
                       Line2D([], [], color="black", lw=0.9, label="starting structure")]
              + ([Line2D([], [], color=DOCK_C, lw=0.8, label="docking poses, passed filter")] if dock else []),
              frameon=False, fontsize=LEGEND_FS, loc="upper left", handlelength=1.4)


def crop(im, pad=0.02):
    """trim fully transparent / white margins"""
    if im.shape[-1] == 4:
        keep = im[..., 3] > 0.01
    else:
        keep = im[..., :3].min(-1) < 0.97
    ys, xs = np.where(keep)
    p = int(pad * im.shape[0])
    y0, x0 = max(0, ys.min() - p), max(0, xs.min() - p)
    return im[y0:ys.max() + p, x0:xs.max() + p], (x0, y0)


def labels_a(ax, shape, off):
    """leader-line labels in the pixel frame of the cropped structure image"""
    meta = json.load(open(os.path.splitext(PANEL_A)[0] + ".json"))
    ax.set_xlim(0, shape[1]); ax.set_ylim(shape[0], 0); ax.set_axis_off()
    for key, (txt, fx, fy) in LABELS_A.items():
        x, y = meta["anchors"][key]
        ax.annotate(txt, (x - off[0], y - off[1]), (fx * shape[1], fy * shape[0]), fontsize=LABEL_FS,
                    ha="left", va="center",
                    arrowprops=dict(arrowstyle="-", lw=0.6, color="black", shrinkA=2, shrinkB=0))


def main():
    R = rows()
    os.makedirs(EXPORTS, exist_ok=True)
    im, off = crop(mpimg.imread(PANEL_A))
    plt.imsave(os.path.join(EXPORTS, "a_structure.png"), im, dpi=A_DPI)   # dpi tag: Inkscape imports at 3.9 in
    # label layer: 1 px = 1 user unit at A_DPI, so it overlays a_structure.png at the same size
    fig = plt.figure(figsize=(im.shape[1] / A_DPI, im.shape[0] / A_DPI), dpi=A_DPI)
    labels_a(fig.add_axes([0, 0, 1, 1]), im.shape, off)
    fig.savefig(os.path.join(EXPORTS, "a_labels.svg"), transparent=True)
    plt.close(fig)
    panels = [("c_distance", panel_c), ("d_orientation", panel_d)]
    if os.path.exists(PROBE_CSV):
        panels.append(("e_probe", panel_e))
    if os.path.exists(PROBE_DOCK_CSV):
        panels.append(("e_probe_dock", lambda ax, R: panel_e(ax, R, dock=True)))
    for name, fn in panels:
        fig, ax = plt.subplots(figsize=PLOT_SIZE)
        fn(ax, R)
        fig.tight_layout(pad=0.3)
        for ext in ("svg", "pdf", "png"):
            fig.savefig(os.path.join(EXPORTS, f"{name}.{ext}"), dpi=DPI, facecolor="white")   # white background
        plt.close(fig)

    fig = plt.figure(figsize=(10.2, 2.7), dpi=DPI)
    gs = fig.add_gridspec(1, 3, width_ratios=[1.25, 1, 1], wspace=0.32, left=0.01, right=0.99, top=0.97, bottom=0.17)
    a = fig.add_subplot(gs[0]); a.imshow(im); labels_a(a, im.shape, off)
    panel_c(fig.add_subplot(gs[1]), R); panel_d(fig.add_subplot(gs[2]), R)
    fig.savefig(PREVIEW, dpi=DPI, facecolor="white")
    print("wrote", EXPORTS, "and", PREVIEW)


if __name__ == "__main__":
    main()
