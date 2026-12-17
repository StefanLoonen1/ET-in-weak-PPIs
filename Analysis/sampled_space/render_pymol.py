#!/usr/bin/env python
"""
Step 2: render one PyMOL panel of the sampled FldA space.

Reads geometry.csv + ref_ispg_{open,closed}.pdb written by extract_geometry.py.
Each pose / medoid = one glyph: sphere at the FldA heavy-atom centroid and a
stick to a small sphere at the FMN isoalloxazine centroid (FldA orientation:
where its FMN points).  Docking: coloured by method; poses rejected by the
paper's filter are drawn as small pale spheres without stick; the two MD
starting poses get a black halo.  MD: coloured by condition, sphere radius
grows with sqrt(cluster population).

All coordinates are rotated in numpy into a view frame (viewer looks down -z),
so the PyMOL camera is set explicitly and screen positions are predictable;
2D positions of a few anchor points are written to <out>.json for labelling
in compose_figure.py.

Usage (run one at a time):
  ~/miniforge3/envs/sci/bin/python render_pymol.py --set dock --view dimer --out A.png
  --set : dock | md | md_<condition> | pooled      --view : dimer | site_top | site_side
"""
import argparse
import csv
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
# ============================== INPUTS =====================================
GEOMETRY_CSV = os.path.join(HERE, "geometry.csv")
REF_PDB = {"open": os.path.join(HERE, "ref_ispg_open.pdb"),
           "closed": os.path.join(HERE, "ref_ispg_closed.pdb")}

OKABE = dict(blue="#0072B2", sky="#56B4E9", vermillion="#D55E00", orange="#E69F00",
             green="#009E73", purple="#CC79A7", yellow="#F0E442", black="#000000")
DOCK_COLORS = {"ZDOCK": OKABE["blue"], "HDOCK": OKABE["green"],
               "Chai-1": OKABE["purple"], "Boltz-2": OKABE["purple"]}   # cofolding, one category
MD_COLORS = {"nhq_open": OKABE["sky"], "nhq_closed": OKABE["orange"],
             "nsq_open": OKABE["vermillion"]}
# --set pooled: one colour per method; docking = FldA pink of Fig. 1 (docking poses)
POOL_COLORS = {"dock": OKABE["purple"], "md": OKABE["green"]}
# MD starting poses (black glyph in MD panels)
MD_START = {"nhq_open": ("ZDOCK", "open", "3"), "nsq_open": ("ZDOCK", "open", "3"),
            "nhq_closed": ("HDOCK", "closed", "22")}
# IspG: paper colours (open sky, closed orange; as in the Fig. 1 PyMOL renders) with the distal subunit
# paler, or neutral grey (--ispg-color grey) when the glyphs themselves use sky/orange
ISPG_COLORS = {"open": OKABE["sky"], "closed": OKABE["orange"]}
GREY_PROX, GREY_DIST = "#D4D4D4", "#EBEBEB"   # subunit carrying the site / other subunit
DIST_PALE = 0.55                              # distal subunit = pale(state colour, DIST_PALE)
FE_COLOR, S_COLOR = "#FF7F00", "#FFE600"      # [4Fe-4S], as in the paper sessions
R_DOCK_PASS, R_DOCK_FAIL, R_FMN, R_STICK = 1.8, 1.0, 0.85, 0.32
MD_R0, MD_RK = 0.6, 3.2          # MD centroid radius = MD_R0 + MD_RK*sqrt(population fraction)
FOV = 20.0                       # PyMOL field_of_view (deg), used for the camera distance
MAX_THREADS = 8                  # keep the laptop responsive
FMN_SCALE = 0.8                  # --anchor fmn: sphere radius relative to the centroid spheres
SITE_LIFT, SITE_R_FE, SITE_R_S = 1.5, 1.3, 1.45   # --site-marker: height above the surface, sphere radii (A)
DENS_SIGMA, DENS_MASS, DENS_TRANSP = 2.5, 0.8, 0.45   # --density: Gaussian width (A), enclosed fraction, transparency
# ===========================================================================


def hex2rgb(h):
    h = h.lstrip("#")
    return [int(h[i:i + 2], 16) / 255 for i in (0, 2, 4)]


def pale(rgb, w=0.5):
    return [c + (1 - c) * w for c in rgb]


def read_rows():
    with open(GEOMETRY_CSV) as fh:
        rows = list(csv.DictReader(fh))
    for r in rows:
        r["com"] = np.array([float(r[k]) for k in ("com_x", "com_y", "com_z")])
        r["fmn"] = np.array([float(r[k]) for k in ("fmn_x", "fmn_y", "fmn_z")])
        r["weight"] = float(r["weight"])
    return rows


def read_pdb_xyz(path):
    lines = open(path).read().splitlines()
    xyz = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])]
                    for l in lines if l.startswith(("ATOM", "HETATM"))])
    return lines, xyz


def write_rotated(path, out, R, site):
    lines, xyz = read_pdb_xyz(path)
    new = (xyz - site) @ R.T
    k = 0
    with open(out, "w") as fh:
        for l in lines:
            if l.startswith(("ATOM", "HETATM")):
                l = l[:30] + "%8.3f%8.3f%8.3f" % tuple(new[k]) + l[54:]; k += 1
            fh.write(l + "\n")
    return new


def view_frame(view, rows):
    """R (rows = screen x, y, z) and the origin (proximal cluster).
    u = binding direction: proximal cluster -> population-weighted mean MD
    FldA centroid; a = dimer long axis orthogonalised to u."""
    lines, xyz = read_pdb_xyz(REF_PDB["open"])
    fe = np.array([x for l, x in zip([l for l in lines if l.startswith(("ATOM", "HETATM"))], xyz)
                   if l.startswith("HETATM") and l[21] == "A"])
    ca = np.array([x for l, x in zip([l for l in lines if l.startswith(("ATOM", "HETATM"))], xyz)
                   if l[12:16].strip() == "CA"])
    site = fe.mean(0)
    md = [r for r in rows if r["kind"] == "md"]
    w = np.array([r["weight"] for r in md])
    u = (np.array([r["com"] for r in md]) * w[:, None]).sum(0) / w.sum() - site
    u /= np.linalg.norm(u)
    X = ca - ca.mean(0)
    a = np.linalg.eigh(X.T @ X)[1][:, -1]
    a = a - u * (a @ u); a /= np.linalg.norm(a)
    if (ca.mean(0) - site) @ a > 0:      # put the dimer centre to the left of the site
        a = -a
    b = np.cross(u, a)
    if view == "site_top":
        R = np.array([a, b, u])           # FldA side towards the viewer
    else:                                 # dimer / site_side: FldA up
        R = np.array([a, u, -b])
    return R, site, ((ca - site) @ R.T)


GLYPH = "stick"   # set from --glyph: stick | cone | janus


def density_dx(xyz, weights, path):
    """Gaussian density (sigma DENS_SIGMA) of points on a 1-A grid, written as OpenDX.
    Returns (path, level), level = density enclosing DENS_MASS of the total weight."""
    w = np.ones(len(xyz)) if weights is None else np.asarray(weights, float)
    w = w / w.sum()
    h, pad = 1.0, 4 * DENS_SIGMA
    lo = xyz.min(0) - pad
    n = np.ceil((xyz.max(0) + pad - lo) / h).astype(int) + 1
    g = np.zeros(n)
    ax = [lo[i] + h * np.arange(n[i]) for i in range(3)]
    for p, wi in zip(xyz, w):
        sl = [slice(max(0, int((p[i] - pad - lo[i]) / h)), min(n[i], int((p[i] + pad - lo[i]) / h) + 1)) for i in range(3)]
        gx, gy, gz = [np.exp(-(ax[i][sl[i]] - p[i]) ** 2 / (2 * DENS_SIGMA ** 2)) for i in range(3)]
        g[sl[0], sl[1], sl[2]] += wi * gx[:, None, None] * gy[None, :, None] * gz[None, None, :]
    v = np.sort(g.ravel())[::-1]
    level = float(v[np.searchsorted(np.cumsum(v), DENS_MASS * v.sum())])
    with open(path, "w") as fh:
        fh.write(f"object 1 class gridpositions counts {n[0]} {n[1]} {n[2]}\n")
        fh.write("origin %.3f %.3f %.3f\n" % tuple(lo))
        for d in np.eye(3) * h:
            fh.write("delta %.3f %.3f %.3f\n" % tuple(d))
        fh.write(f"object 2 class gridconnections counts {n[0]} {n[1]} {n[2]}\n")
        fh.write(f"object 3 class array type double rank 0 items {g.size} data follows\n")
        flat = g.ravel()
        for i in range(0, flat.size, 3):
            fh.write(" ".join("%.6e" % x for x in flat[i:i + 3]) + "\n")
        fh.write('object "density" class field\n')
    return path, level


def glyph(com, fmn, rgb, r, stick=True):
    """FldA centroid sphere + its orientation (towards the FMN isoalloxazine).
    stick: line to a small FMN sphere (only if stick=True); cone: arrowhead from the
    sphere towards the FMN; janus: FMN-facing side of the sphere darker.
    cone/janus are drawn for every pose, also the rejected ones."""
    from pymol import cgo
    o = [cgo.COLOR, *rgb, cgo.SPHERE, *com, r]
    u = np.asarray(fmn) - np.asarray(com); u = u / np.linalg.norm(u)
    if GLYPH == "cone":
        base = np.asarray(com) + u * 0.5 * r
        tip = np.asarray(com) + u * (r + 2.2 + 0.6 * r)
        o += [cgo.CONE, *base, *tip, max(0.55, 0.75 * r), 0.0, *rgb, *rgb, 1.0, 0.0]
    elif GLYPH == "janus":
        dark = [c * 0.45 for c in rgb]
        o += [cgo.COLOR, *dark, cgo.SPHERE, *(np.asarray(com) + u * 0.42 * r), 0.66 * r]
    elif stick:
        o += [cgo.CYLINDER, *com, *fmn, R_STICK, *rgb, *rgb, cgo.SPHERE, *fmn, R_FMN]
    return o


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--set", default="dock")
    ap.add_argument("--view", default="dimer")
    ap.add_argument("--state", default="open", help="reference IspG surface: open|closed")
    ap.add_argument("--out", required=True)
    ap.add_argument("--width", type=int, default=1600)
    ap.add_argument("--height", type=int, default=1200)
    ap.add_argument("--half", type=float, default=None, help="half-height of the field of view (A)")
    ap.add_argument("--center", type=float, nargs=2, default=None, help="screen-frame x y of the view centre (A)")
    ap.add_argument("--transparency", type=float, default=0.0)
    ap.add_argument("--rep", default="surface", help="IspG representation: surface | cartoon | both")
    ap.add_argument("--ray", type=int, default=1)
    ap.add_argument("--only-pass", action="store_true", help="dock: draw only poses passing the paper filter")
    ap.add_argument("--shade-reps", action="store_true", help="md: rep1 dark / rep2 base / rep3 light")
    ap.add_argument("--draft", action="store_true", help="fast, low-quality render for iterating on layout")
    ap.add_argument("--ispg-color", default="grey", help="grey | state (open sky / closed orange)")
    ap.add_argument("--transparent", action="store_true", help="transparent background (for Inkscape)")
    ap.add_argument("--glyph", default="stick", help="orientation glyph: stick | cone | janus")
    ap.add_argument("--anchor", default="com", help="pooled: sphere at FldA centroid (com) or FMN ring (fmn)")
    ap.add_argument("--density", action="store_true", help="pooled: translucent density clouds instead of spheres")
    ap.add_argument("--site-marker", action="store_true", help="mark the buried proximal cluster on the surface")
    args = ap.parse_args()
    global GLYPH
    GLYPH = args.glyph

    import pymol
    pymol.finish_launching(["pymol", "-qc"])
    from pymol import cmd, cgo
    cmd.set("max_threads", MAX_THREADS)

    rows = read_rows()
    R, site, ca_v = view_frame(args.view, rows)
    T = lambda x: (np.asarray(x) - site) @ R.T
    tmp = os.path.splitext(args.out)[0] + "_ispg_viewframe.pdb"
    ispg_v = write_rotated(REF_PDB[args.state], tmp, R, site)

    cmd.load(tmp, "ispg")
    cmd.hide("everything")
    if args.ispg_color == "grey":
        prox, dist = hex2rgb(GREY_PROX), hex2rgb(GREY_DIST)
    else:
        prox = hex2rgb(ISPG_COLORS[args.state]); dist = pale(prox, DIST_PALE)
    cmd.set_color("c_prox", prox); cmd.set_color("c_dist", dist)
    cmd.set_color("c_fe", hex2rgb(FE_COLOR)); cmd.set_color("c_s", hex2rgb(S_COLOR))
    cmd.color("c_prox", "ispg and chain A"); cmd.color("c_dist", "ispg and chain B")
    cmd.set("surface_quality", 1)
    if args.rep in ("surface", "both"):
        cmd.show("surface", "ispg and polymer")
        cmd.set("transparency", args.transparency if args.rep == "surface" else max(args.transparency, 0.6))
    if args.rep in ("cartoon", "both"):
        cmd.show("cartoon", "ispg and polymer")
        cmd.set("cartoon_transparency", 0.0)
        cmd.set("cartoon_fancy_helices", 1); cmd.set("cartoon_loop_radius", 0.12)
        cmd.set("cartoon_oval_length", 0.8); cmd.set("cartoon_rect_length", 1.0)
    cmd.show("spheres", "ispg and resn SF4")
    cmd.color("c_fe", "ispg and resn SF4 and name FE*"); cmd.color("c_s", "ispg and resn SF4 and name S*")

    anchors = {}
    obj = []
    if args.set == "dock":
        dock = [r for r in rows if r["kind"] == "dock"]
        if args.only_pass:
            dock = [r for r in dock if r["paper_pass"] == "1"]
        for r in sorted(dock, key=lambda r: (r["paper_pass"] == "1", r["selected"] == "1")):
            rgb = hex2rgb(DOCK_COLORS[r["group"]])
            if r["paper_pass"] == "1":
                obj += glyph(T(r["com"]), T(r["fmn"]), rgb, R_DOCK_PASS)
            else:
                obj += glyph(T(r["com"]), T(r["fmn"]), pale(rgb), R_DOCK_FAIL, stick=False)
        for r in dock:
            if r["selected"] == "1":
                c = T(r["com"])
                # halo: black sphere slightly behind/larger, then the glyph
                obj += [cgo.COLOR, 0, 0, 0, cgo.SPHERE, *c, R_DOCK_PASS + 1.0]
                obj += glyph(c, T(r["fmn"]), hex2rgb(DOCK_COLORS[r["group"]]), R_DOCK_PASS + 0.35)
                anchors[f"{r['group']} {r['state']} #{r['id']}"] = c.tolist()
    elif args.set == "pooled":
        # all MD medoids (one colour, size ~ population; pooled weight = per-trajectory
        # fraction, so every trajectory counts equally), docking poses on top (one colour).
        # --anchor fmn: plain spheres at the FMN isoalloxazine instead of the FldA centroid;
        # --density: translucent clouds (Gaussian density of the anchor points) instead of spheres
        md_rgb, dock_rgb = hex2rgb(POOL_COLORS["md"]), hex2rgb(POOL_COLORS["dock"])
        md = sorted([r for r in rows if r["kind"] == "md"], key=lambda r: -r["weight"])
        dock = [r for r in rows if r["kind"] == "dock"]
        if args.only_pass:
            dock = [r for r in dock if r["paper_pass"] == "1"]
        pos = lambda r: T(r[args.anchor])
        # label anchors: MD medoids grouped by the nearer MD starting pose (FMN positions),
        # population-weighted centroid per group; the site is the view origin
        starts = {k: next(r for r in rows if r["kind"] == "dock" and (r["group"], r["state"], r["id"]) == k)
                  for k in set(MD_START.values())}
        grp = {}
        for r in md:
            k = min(starts, key=lambda k: np.linalg.norm(r["fmn"] - starts[k]["fmn"]))
            grp.setdefault(k, []).append(r)
        for k, rs in grp.items():
            w = np.array([r["weight"] for r in rs])
            anchors["MD group " + " ".join(k)] = ((np.array([pos(r) for r in rs]) * w[:, None]).sum(0) / w.sum()).tolist()
        anchors["site"] = [0.0, 0.0, 0.0]
        if args.density:
            base = os.path.splitext(args.out)[0]
            for name, rs, w, rgb in (("dens_dock", dock, None, dock_rgb),
                                     ("dens_md", md, [r["weight"] for r in md], md_rgb)):
                dx, level = density_dx(np.array([pos(r) for r in rs]), w, f"{base}_{name}.dx")
                cmd.load(dx, name)
                cmd.isosurface("iso_" + name, name, level)
                cmd.set_color("c_" + name, rgb); cmd.color("c_" + name, "iso_" + name)
                cmd.set("transparency", DENS_TRANSP, "iso_" + name)
                os.remove(dx)
        else:
            sc = 1.0 if args.anchor == "com" else FMN_SCALE
            for r in md:
                obj += glyph(pos(r), T(r["fmn"]), md_rgb, sc * (MD_R0 + MD_RK * np.sqrt(r["weight"])),
                             stick=args.anchor == "com")
            for r in sorted(dock, key=lambda r: r["paper_pass"] == "1"):
                if r["paper_pass"] == "1":
                    obj += glyph(pos(r), T(r["fmn"]), dock_rgb, sc * R_DOCK_PASS, stick=args.anchor == "com")
                else:
                    obj += glyph(pos(r), T(r["fmn"]), pale(dock_rgb), sc * R_DOCK_FAIL, stick=False)
    else:
        conds = list(MD_COLORS) if args.set == "md" else [args.set[3:]]
        md = [r for r in rows if r["kind"] == "md" and r["group"] in conds]
        for r in sorted(md, key=lambda r: -r["weight"]):
            rgb = hex2rgb(MD_COLORS[r["group"]])
            if args.shade_reps:
                rep = r["id"].split("_")[0]
                rgb = {"rep1": [c * 0.72 for c in rgb], "rep2": rgb, "rep3": pale(rgb, 0.45)}[rep]
            obj += glyph(T(r["com"]), T(r["fmn"]), rgb, MD_R0 + MD_RK * np.sqrt(r["weight"]))
        starts = {MD_START[c] for c in conds}
        for r in rows:
            if r["kind"] == "dock" and (r["group"], r["state"], r["id"]) in starts:
                c = T(r["com"])
                obj += glyph(c, T(r["fmn"]), [0.08, 0.08, 0.08], 1.4)
                anchors[f"start {r['group']} {r['state']} #{r['id']}"] = c.tolist()
    cmd.load_cgo(obj, "glyphs")
    if args.site_marker:
        # the proximal [4Fe-4S] is buried: draw a copy of it (paper colours) on the surface
        # directly above it, towards the viewer
        near = ispg_v[np.linalg.norm(ispg_v[:, :2], axis=1) < 4.0]
        lines = [l for l in open(tmp) if l.startswith(("ATOM", "HETATM"))]
        sf4 = [(l[12:16].strip(), x) for l, x in zip(lines, ispg_v) if l[17:20] == "SF4" and l[21] == "A"]
        cen = np.mean([x for _, x in sf4], 0)
        lift = np.array([0.0, 0.0, near[:, 2].max() + SITE_LIFT]) - cen
        mk = []
        for nm, x in sf4:
            fe = nm.startswith("FE")
            mk += [cgo.COLOR, *hex2rgb(FE_COLOR if fe else S_COLOR), cgo.SPHERE, *(x + lift), SITE_R_FE if fe else SITE_R_S]
        cmd.load_cgo(mk, "site_marker")

    # ---- camera: explicit, orthoscopic, viewer on +z looking down -z ------
    if args.view == "dimer":
        pts = np.vstack([ca_v[:, :2]] + [T(r["com"])[None, :2] for r in rows])
        lo, hi = pts.min(0) - 6, pts.max(0) + 6
        aspect = args.width / args.height
        half = args.half or float(max((hi[1] - lo[1]) / 2, (hi[0] - lo[0]) / 2 / aspect))
        cen = args.center or [float((lo[0] + hi[0]) / 2), float((lo[1] + hi[1]) / 2)]
    elif args.view == "site_top":
        half = args.half or 34.0
        cen = args.center or [0.0, 0.0]
    else:
        half = args.half or 30.0
        cen = args.center or [0.0, 16.0]
    zc = 0.0
    D = half / np.tan(np.radians(FOV / 2))
    cmd.set("field_of_view", FOV)
    cmd.set("orthoscopic", 1)
    cmd.set_view([1, 0, 0, 0, 1, 0, 0, 0, 1,
                  0, 0, -D,
                  cen[0], cen[1], zc,
                  D - 150, D + 150, 1])
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 0 if args.transparent else 1)
    cmd.set("ray_shadows", 0); cmd.set("depth_cue", 0); cmd.set("ray_trace_fog", 0)
    # lighting and outlines as in the Fig. 1 PyMOL renders
    cmd.set("ambient", 0.7); cmd.set("direct", 0.2); cmd.set("reflect", 0.1)
    cmd.set("specular", 0.2); cmd.set("shininess", 50)
    cmd.set("ray_trace_mode", 1); cmd.set("ray_trace_gain", 0.01); cmd.set("ray_trace_color", "black")
    cmd.set("antialias", 1 if args.draft else 2); cmd.set("cgo_sphere_quality", 1 if args.draft else 2)
    if args.draft:
        cmd.set("surface_quality", 0)
    cmd.png(args.out, width=args.width, height=args.height, ray=args.ray)

    # screen anchors (pixel coords, origin top-left) for labelling
    px = args.height / (2 * half)
    meta = dict(half=half, center=cen, width=args.width, height=args.height, px_per_A=px,
                anchors={k: [args.width / 2 + (v[0] - cen[0]) * px,
                             args.height / 2 - (v[1] - cen[1]) * px] for k, v in anchors.items()},
                site_px=[args.width / 2 - cen[0] * px, args.height / 2 + cen[1] * px])
    with open(os.path.splitext(args.out)[0] + ".json", "w") as fh:
        json.dump(meta, fh, indent=1)
    os.remove(tmp)
    print("wrote", args.out)


if __name__ == "__main__":
    main()
