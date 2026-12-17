#!/usr/bin/env python
"""
Step 3: overview composites of the PyMOL panels + quantitative companion panels
(per method / per condition; not in the paper, the Fig. S6 panels come from compose_pooled.py).

Outputs (in this directory):
  sampled_space_draft_v1.png   overview (A overview docking, B docking site,
                               C-E MD per condition, F-G quantitative)
  sampled_space_quant.png      quantitative panels alone (larger)
Inputs: geometry.csv, panels/*.png (+ .json anchors) from render_pymol.py.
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

HERE = os.path.dirname(os.path.abspath(__file__))
# ============================== INPUTS =====================================
GEOMETRY_CSV = os.path.join(HERE, "geometry.csv")
PANELS = os.path.join(HERE, "panels")
OUT_MAIN = os.path.join(HERE, "sampled_space_draft_v1.png")
OUT_QUANT = os.path.join(HERE, "sampled_space_quant.png")
DOCK_COLORS = {"ZDOCK": "#0072B2", "HDOCK": "#009E73", "Chai-1": "#CC79A7", "Boltz-2": "#CC79A7"}
MD_COLORS = {"nhq_open": "#56B4E9", "nhq_closed": "#E69F00", "nsq_open": "#D55E00"}
MD_LABEL = {"nhq_open": "NHQ open", "nhq_closed": "NHQ closed", "nsq_open": "NSQ open"}
INK, MUTED = "#222222", "#777777"
DPI = int(os.environ.get("SAMPLED_DPI", 300))   # make_all.sh sets 150 for quick renders
# ===========================================================================

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7.5, "axes.linewidth": 0.6,
                     "axes.edgecolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED,
                     "axes.labelcolor": INK, "xtick.major.width": 0.6, "ytick.major.width": 0.6})


def rows():
    out = list(csv.DictReader(open(GEOMETRY_CSV)))
    for r in out:
        for k in ("com", "fmn", "fe"):
            r[k] = np.array([float(r[f"{k}_{a}"]) for a in "xyz"])
        r["weight"] = float(r["weight"])
        r["d"] = float(r["fmn_fe_min"])
        v1, v2 = r["fmn"] - r["com"], r["fe"] - r["com"]
        # FldA orientation: angle between FldA centroid->FMN and centroid->cluster
        r["alpha"] = np.degrees(np.arccos(np.clip(v1 @ v2 / np.linalg.norm(v1) / np.linalg.norm(v2), -1, 1)))
    return out


def panel_title(ax, title):
    """'a  text' -> bold lowercase panel letter (as in the paper figures) + plain title"""
    letter, _, text = title.partition("  ")
    ax.set_title(letter.lower(), loc="left", fontsize=11, fontweight="bold", color=INK, pad=3)
    ax.text(0.06, 1.0, text, transform=ax.transAxes, fontsize=7.5, color=INK, va="bottom", ha="left")


def img_panel(ax, name, title, labels=None):
    p = os.path.join(PANELS, name + ".png")
    im = mpimg.imread(p)
    # auto-crop white margins (keep 2% pad); anchors are shifted accordingly
    nonwhite = np.where(im[..., :3].min(-1) < 0.97)
    y0, y1 = nonwhite[0].min(), nonwhite[0].max(); x0, x1 = nonwhite[1].min(), nonwhite[1].max()
    pad = int(0.02 * im.shape[0])
    y0, x0 = max(0, y0 - pad), max(0, x0 - pad)
    y1, x1 = min(im.shape[0], y1 + pad), min(im.shape[1], x1 + pad)
    ax.imshow(im[y0:y1, x0:x1]); ax.set_axis_off()
    panel_title(ax, title)
    meta = json.load(open(os.path.join(PANELS, name + ".json")))
    k = meta["width"] / 1600          # label offsets are given in pixels of a 1600-px render
    for key, (x, y) in meta["anchors"].items():
        x, y = x - x0, y - y0
        if labels is None or key not in labels:
            continue
        txt, dx, dy = labels[key]
        ax.annotate(txt, (x, y), (x + dx * k, y + dy * k), fontsize=6.5, color=INK, ha="center", va="center",
                    bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=0.85),
                    arrowprops=dict(arrowstyle="-", lw=0.6, color=INK, shrinkA=0, shrinkB=2))


def counts(R):
    dock = [r for r in R if r["kind"] == "dock"]
    n = lambda f: sum(1 for r in dock if f(r))
    s = {}
    for g, st in [("ZDOCK", "open"), ("ZDOCK", "closed"), ("HDOCK", "open"), ("HDOCK", "closed")]:
        s[(g, st)] = (n(lambda r: r["group"] == g and r["state"] == st),
                      n(lambda r: r["group"] == g and r["state"] == st and r["paper_pass"] == "1"))
    s["cofold"] = n(lambda r: r["state"] == "cofold")
    md = {c: sum(1 for r in R if r["group"] == c) for c in MD_COLORS}
    return s, md


def quant(axF, axG, R):
    dock = [r for r in R if r["kind"] == "dock"]
    md = [r for r in R if r["kind"] == "md"]
    bins = np.arange(4, 62, 2.0)
    # F: FMN-[4Fe-4S] distance distributions
    d_all = [r["d"] for r in dock]
    axF.hist(d_all, bins=bins, weights=np.ones(len(d_all)) / len(d_all), color="#D0D0D0",
             label=f"docking, all ({len(d_all)} poses)")
    d_ok = [r["d"] for r in dock if r["paper_pass"] == "1"]
    axF.hist(d_ok, bins=bins, weights=np.ones(len(d_ok)) / len(d_all), color="#7F7F7F",
             label=f"docking, passed filter ({len(d_ok)})")
    for c, col in MD_COLORS.items():
        x = [r["d"] for r in md if r["group"] == c]; w = np.array([r["weight"] for r in md if r["group"] == c])
        axF.hist(x, bins=bins, weights=w / w.sum(), histtype="step", lw=1.6, color=col,
                 label=f"MD {c}")
    axF.axvline(20, color=MUTED, lw=0.6, ls=(0, (3, 2)))
    axF.text(20.5, axF.get_ylim()[1] * 0.97, "filter 20 Å", fontsize=6, color=MUTED, va="top")
    axF.set_xlabel("FMN – proximal [4Fe-4S] min. distance (Å)")
    axF.set_ylabel("fraction of poses / MD frames")
    axF.spines[["top", "right"]].set_visible(False)
    axF.legend(frameon=False, fontsize=6, loc="upper right")

    # G: distance vs orientation (frame-independent)
    for r in dock:
        if r["paper_pass"] != "1":
            axG.scatter(r["d"], r["alpha"], s=6, color="#C8C8C8", lw=0, zorder=1)
    for r in sorted(md, key=lambda r: -r["weight"]):
        axG.scatter(r["d"], r["alpha"], s=4 + 260 * r["weight"], color=MD_COLORS[r["group"]],
                    edgecolor="white", lw=0.4, alpha=0.9, zorder=2)
    for r in dock:
        if r["paper_pass"] == "1":
            axG.scatter(r["d"], r["alpha"], s=22, marker="D" if r["state"] == "closed" else "o",
                        color=DOCK_COLORS[r["group"]], edgecolor="white", lw=0.5, zorder=3)
        if r["selected"] == "1":
            axG.scatter(r["d"], r["alpha"], s=70, facecolor="none", edgecolor="black", lw=1.0, zorder=4)
    axG.set_xlim(5, 62); axG.set_ylim(0, 180)
    axG.set_xlabel("FMN – proximal [4Fe-4S] min. distance (Å)")
    axG.set_ylabel("FldA orientation α (°)\n(0° = FMN faces cluster)")
    axG.spines[["top", "right"]].set_visible(False)
    h = [Line2D([], [], ls="", marker="o", ms=4, color="#C8C8C8", label="docking, rejected"),
         Line2D([], [], ls="", marker="o", ms=4, color=DOCK_COLORS["ZDOCK"], label="ZDOCK passed (○ open, ◇ closed)"),
         Line2D([], [], ls="", marker="o", ms=4, color=DOCK_COLORS["HDOCK"], label="HDOCK passed"),
         Line2D([], [], ls="", marker="o", ms=6, mfc="none", mec="black", label="MD starting pose"),
         Line2D([], [], ls="", marker="o", ms=6, color=MUTED, label="MD medoid (area ∝ population)")]
    axG.legend(handles=h, frameon=False, fontsize=6, loc="upper right")


def main():
    R = rows()
    s, md = counts(R)
    lab_dock = {"ZDOCK open #3": ("ZDOCK open #3\n(MD start, open)", 120, 330),
                "HDOCK closed #22": ("HDOCK closed #22\n(MD start, closed)", 260, 140)}

    fig = plt.figure(figsize=(7.2, 8.6), dpi=DPI)
    gs = fig.add_gridspec(3, 6, height_ratios=[1.0, 0.62, 0.78], hspace=0.28, wspace=0.5,
                          left=0.07, right=0.99, top=0.975, bottom=0.075)
    axA = fig.add_subplot(gs[0, :3]); axB = fig.add_subplot(gs[0, 3:])
    nd = sum(v[0] for v in s.values() if isinstance(v, tuple)) + s["cofold"]
    npass = sum(v[1] for v in s.values() if isinstance(v, tuple))
    img_panel(axA, "A_dock_overview",
              f"A  Docking: all {nd} poses (bold = passed filter, {npass})", lab_dock)
    lab_b = {"ZDOCK open #3": ("ZDOCK open #3\n(MD start, open)", -330, 120),
             "HDOCK closed #22": ("HDOCK closed #22\n(MD start, closed)", -120, 330)}
    img_panel(axB, "B_dock_site", f"B  Docking: {npass} filtered poses at the ET site", lab_b)
    for i, c in enumerate(MD_COLORS):
        ax = fig.add_subplot(gs[1, 2 * i:2 * i + 2])
        img_panel(ax, f"C_md_{c}", f"{'CDE'[i]}  MD {MD_LABEL[c]}, {md[c]}")
    axF = fig.add_subplot(gs[2, :3]); axG = fig.add_subplot(gs[2, 3:])
    quant(axF, axG, R)
    panel_title(axF, "f  FMN–cluster distance")
    panel_title(axG, "g  Distance vs FldA orientation")
    # method legend for A/B
    hA = [Line2D([], [], ls="", marker="o", ms=5, color=DOCK_COLORS[k], label=l) for k, l in
          [("ZDOCK", f"ZDOCK ({s[('ZDOCK','open')][0]}+{s[('ZDOCK','closed')][0]})"),
           ("HDOCK", f"HDOCK ({s[('HDOCK','open')][0]}+{s[('HDOCK','closed')][0]})"),
           ("Chai-1", f"Chai-1 / Boltz-2 ({s['cofold']})")]]
    axA.legend(handles=hA, frameon=False, fontsize=6, loc="lower right")
    fig.text(0.01, 0.004, "Glyph: sphere = FldA centroid, stick → FMN isoalloxazine; black = MD starting pose; "
             "MD sphere size ~ cluster population, shade = replicate 1/2/3.\n"
             "Superposed on the proximal [4Fe-4S] environment (IspG CA 264–311 + Fe centroid) of the ZDOCK open "
             "receptor; both dimer sites folded onto one. [4Fe-4S]: Fe orange, S yellow.",
             fontsize=5.5, color=MUTED)
    fig.savefig(OUT_MAIN, dpi=DPI)
    print("wrote", OUT_MAIN)

    fig2, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.9), dpi=DPI)
    quant(a, b, R); fig2.tight_layout(); fig2.savefig(OUT_QUANT, dpi=DPI)
    print("wrote", OUT_QUANT)


if __name__ == "__main__":
    main()
