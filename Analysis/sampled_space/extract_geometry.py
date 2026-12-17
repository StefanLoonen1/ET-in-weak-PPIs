#!/usr/bin/env python
"""
Step 1 of the sampled-space figure (Fig. S6): geometry of every pose and medoid.

For every docking pose and every MD cluster medoid:
  * identify IspG subunits, FldA, FMN and the two [4Fe-4S] clusters
    (chain naming differs between sources, see README.md),
  * decide which IspG subunit is "proximal" (its cluster is closest to FMN),
  * superpose the structure on a reference IspG dimer with the proximal
    subunit mapped onto reference subunit A ("site folding": both dimer sites
    are equivalent, so all poses are shown at one site),
  * store FldA centroid (heavy atoms), FMN isoalloxazine centroid and
    FMN-[4Fe-4S] distances in geometry.csv.
Also writes the reference IspG dimers (open, closed) used by render_pymol.py.

All inputs are at the top.
Reads project files only; writes only into this script's directory.
"""
import csv
import glob
import os
import re

import numpy as np

# ============================== INPUTS =====================================
OUTDIR = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(OUTDIR, "..", ".."))   # repository root
DOCK = os.path.join(ROOT, "Docking")
OUTPUTS = os.path.join(ROOT, "Outputs")



def _first(*rel):
    """first of several locations that exists: the project layout first, then the GitHub repository layout"""
    for r in rel:
        p = os.path.join(DOCK, r)
        if glob.glob(p):
            return p
    return os.path.join(DOCK, rel[0])


# Original (not HADDOCK-rewritten) docking poses.  state = IspG receptor
# conformation used for docking; 'cofold' = Chai-1/Boltz-2 (not directed).
DOCK_SETS = [
    ("ZDOCK", "open",   _first("ZDOCK_models/open/complex.*.pdb")),
    ("ZDOCK", "closed", _first("ZDOCK_models/closed/complex.*.pdb")),
    ("HDOCK", "open",   _first("HDOCK_models/open/model_*.pdb")),
    ("HDOCK", "closed", _first("HDOCK_models/closed/model_*.pdb")),
    ("Chai-1", "cofold", _first("Chai1_models/pdbs_ABC_pdb/pred.rank_*.pdb",
                                "cofolding/Chai1/pdbs_ABC_pdb/pred.rank_*.pdb")),
    ("Boltz-2", "cofold", _first(
        "Boltz2_models/output_dock_IspG_FldA/boltz_results_dock_IspG_FldA/predictions/dock_IspG_FldA/"
        "dock_IspG_FldA_model_*.pdb",
        "cofolding/Boltz2/predictions/dock_IspG_FldA_model_*.pdb")),
]
# HADDOCK3 IspG-FldA interface scores (sum over both IspG chains); these are
# the values in Docking/docking_filter.csv.  ZDOCK refined model_N == complex.N
# (same coordinates, renumbered) -- checked in README.md.
HADDOCK_SUMMARIES = {
    ("ZDOCK", "open"):   _first("ZDOCK_models/open/refined_open_models/haddock_screening/summary_ZDOCK_open.csv",
                                "summary_ZDOCK_open.csv"),
    ("ZDOCK", "closed"): _first("ZDOCK_models/closed/refined_closed_models/haddock_screening/summary_ZDOCK_closed.csv",
                                "summary_ZDOCK_closed.csv"),
    ("HDOCK", "open"):   _first("HDOCK_models/haddock3_open/summary_open_HDOCK.csv", "summary_open_HDOCK.csv"),
    ("HDOCK", "closed"): _first("HDOCK_models/haddock3_closed_v2/summary_closed_HDOCK.csv", "summary_closed_HDOCK.csv"),
}
# MD starting complexes = best HADDOCK3 interface score among filtered poses
SELECTED = {("ZDOCK", "open", "3"), ("HDOCK", "closed", "22")}
DOCKING_FILTER_CSV = os.path.join(DOCK, "docking_filter.csv")  # paper's filter table
ET_CUTOFF = 20.0   # filter: min distance FMN (any heavy atom) - Fe atom named FE4

# MD medoids: (condition, rep, medoid glob, GROMOS cluster.log)
MD_CONDS = ["nhq_open", "nhq_closed", "nsq_open"]
MD_SETS = []
for _c in MD_CONDS:
    for _r in (1, 2, 3):
        _d = os.path.join(OUTPUTS, _c, f"rep{_r}")
        MD_SETS.append((_c, _r,
                        os.path.join(_d, "rmsd_middle_top20_reps_dry", "Cluster_[0-9][0-9][0-9][0-9]_dry.pdb"),
                        os.path.join(_d, "data", "cluster.log")))
N_FRAMES_PER_TRAJ = 11112

# Reference frame = IspG of the selected ZDOCK open pose.  The closed
# reference (IspG of the selected HDOCK closed pose) is fitted onto it.
REF_OPEN = os.path.join(DOCK, "ZDOCK_models/open/complex.3.pdb")
REF_CLOSED = os.path.join(DOCK, "HDOCK_models/closed/model_22.pdb")

# Superposition atoms (CA), always with the proximal subunit mapped to
# reference subunit A:
#  'cluster' (default): CA 264-311 of the proximal subunit (the three
#            [4Fe-4S] ligand loops) + the proximal cluster Fe centroid ->
#            FldA placed relative to the cluster it would reduce.  Chosen
#            because IspG deforms strongly in MD (IspG CA RMSD vs the docking
#            receptor 5-15 A), so no global IspG frame is rigid.
#  'site'  : CA of both subunits within SITE_RADIUS of the proximal cluster
#  'core'  : CA 1-259 of both subunits (TIM barrels)
#  'all'   : CA 1-372 of both subunits (as in RMSD_fitIspg_measureFldA)
FIT_MODE = os.environ.get("SAMPLED_FIT_MODE", "cluster")
CLUSTER_FIT_RES = range(264, 312)
SUF = "" if FIT_MODE == "cluster" else f"_{FIT_MODE}"   # output suffix
SITE_RADIUS = 22.0
# residues around the [4Fe-4S] ligands Cys270/273/305, used only to assign
# each cluster to its subunit (the ligand Cys themselves are missing from the
# nsq_open dry medoids, so take whatever of this window is present)
CLUSTER_WIN = list(range(266, 278)) + list(range(301, 310))
# ===========================================================================

AA = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR "
         "TRP TYR VAL HID HIE HIP CYX CYM ASH GLH LYN C1O C2O C3O C1R C2R C3R".split())


def parse_pdb(path):
    """Segments split at chain change or residue-number decrease (ZDOCK/HDOCK
    put IspG subunit 1 and FldA both in chain A)."""
    segs, cur, prev = [], None, (None, None)
    with open(path) as fh:
        for ln in fh:
            if ln.startswith("ENDMDL"):
                break
            if not ln.startswith(("ATOM", "HETATM")):
                continue
            name, resn, ch, resi = ln[12:16].strip(), ln[17:20].strip(), ln[21], int(ln[22:26])
            xyz = (float(ln[30:38]), float(ln[38:46]), float(ln[46:54]))
            el = ln[76:78].strip().upper() if len(ln) > 77 else ""
            if el not in ("C", "N", "O", "S", "P", "H", "FE"):   # ZDOCK/HDOCK: junk columns
                el = "FE" if name.upper().startswith("FE") else re.sub(r"[^A-Za-z]", "", name)[:1].upper()
            if cur is None or ch != prev[0] or resi < prev[1]:
                cur = dict(chain=ch, atoms=[]); segs.append(cur)
            cur["atoms"].append((name, resn, resi, el, xyz))
            prev = (ch, resi)
    for s in segs:
        s["xyz"] = np.array([a[4] for a in s["atoms"]])
    return segs


def classify(path):
    """-> dict(ispg=[sub1, sub2], flda, fmn (heavy xyz), clusters=[(fe_xyz, fe_names)],
    cluster_s=[s_xyz] (inorganic S, for drawing))"""
    prot, fmn, clusters, cluster_s = [], None, [], []
    for s in parse_pdb(path):
        groups = {}
        for i, a in enumerate(s["atoms"]):
            groups.setdefault((a[1], a[2]), []).append(i)
        pidx = sorted(i for (rn, _), idx in groups.items() if rn in AA for i in idx)
        if pidx:
            at = s["atoms"]
            prot.append(dict(
                chain=s["chain"],
                ca={at[i][2]: s["xyz"][i] for i in pidx if at[i][0] == "CA"},
                heavy=s["xyz"][[i for i in pidx if at[i][3] != "H"]]))
        for (rn, _), idx in groups.items():
            if rn in AA:
                continue
            els = [s["atoms"][i][3] for i in idx]
            heavy = [i for i in idx if s["atoms"][i][3] != "H"]
            if "FE" in els:
                fe = [i for i in idx if s["atoms"][i][3] == "FE"]
                clusters.append((s["xyz"][fe], [s["atoms"][i][0].upper() for i in fe]))
                cluster_s.append(s["xyz"][[i for i in idx if s["atoms"][i][3] == "S"]])
            elif rn == "FMN" or (len(heavy) == 31 and "P" in els):
                fmn = s["xyz"][heavy]
    ispg = [p for p in prot if 360 <= len(p["ca"]) <= 380]
    flda = [p for p in prot if 160 <= len(p["ca"]) <= 190]
    assert len(ispg) == 2 and len(flda) == 1 and fmn is not None and len(clusters) == 2, \
        (path, [len(p["ca"]) for p in prot], fmn is None, len(clusters))
    # order clusters like the subunits (nearest ligand-Cys CA centroid)
    cys = [np.mean([sub["ca"][r] for r in CLUSTER_WIN if r in sub["ca"]], 0) for sub in ispg]
    owner = [int(np.argmin([np.linalg.norm(c[0].mean(0) - x) for x in cys])) for c in clusters]
    assert sorted(owner) == [0, 1], (path, owner)
    clusters = [clusters[owner.index(k)] for k in (0, 1)]
    cluster_s = [cluster_s[owner.index(k)] for k in (0, 1)]
    return dict(ispg=ispg, flda=flda[0], fmn=fmn, clusters=clusters, cluster_s=cluster_s)


def ring_centroid(xyz):
    """Isoalloxazine centroid: repeatedly prune degree<=1 atoms of the FMN
    heavy-atom graph (removes methyls, carbonyl O, ribityl-phosphate) until
    the 14-atom tricyclic core remains.  Name-independent."""
    d = np.linalg.norm(xyz[:, None] - xyz[None], axis=-1)
    adj = (d < 1.9) & (d > 0.1)
    keep = np.ones(len(xyz), bool)
    while True:
        leaf = keep & ((adj & keep[None, :]).sum(1) <= 1)
        if not leaf.any():
            break
        keep &= ~leaf
    return xyz[keep].mean(0), int(keep.sum())


def kabsch(P, Q):
    """R, t with P @ R.T + t ~ Q."""
    pc, qc = P.mean(0), Q.mean(0)
    U, S, Vt = np.linalg.svd((P - pc).T @ (Q - qc))
    D = np.diag([1, 1, np.sign(np.linalg.det(Vt.T @ U.T))])
    R = Vt.T @ D @ U.T
    return R, qc - pc @ R.T


def proximal(c):
    """Index of the subunit whose cluster is closest to FMN (any Fe)."""
    return int(np.argmin([np.min(np.linalg.norm(c["fmn"][:, None] - fe[None], axis=-1))
                          for fe, _ in c["clusters"]]))


def fit_keys(ref):
    """(subunit, resid) keys used for superposition, defined on the reference
    with subunit 0 = proximal."""
    if FIT_MODE == "cluster":
        return [(0, r) for r in CLUSTER_FIT_RES]
    if FIT_MODE == "core":
        return [(k, r) for k in (0, 1) for r in range(1, 260)]
    if FIT_MODE == "all":
        return [(k, r) for k in (0, 1) for r in range(1, 373)]
    cen = ref["clusters"][0][0].mean(0)
    return [(k, r) for k in (0, 1) for r, x in ref["ispg"][k]["ca"].items()
            if np.linalg.norm(x - cen) < SITE_RADIUS]


def superpose(c, ref, keys, prox):
    """Fit structure c (proximal subunit prox) onto ref (proximal = 0)."""
    order = [prox, 1 - prox]
    ks = [(k, r) for k, r in keys if r in c["ispg"][order[k]]["ca"] and r in ref["ispg"][k]["ca"]]
    P = [c["ispg"][order[k]]["ca"][r] for k, r in ks]
    Q = [ref["ispg"][k]["ca"][r] for k, r in ks]
    if FIT_MODE == "cluster":
        P.append(c["clusters"][prox][0].mean(0)); Q.append(ref["clusters"][0][0].mean(0))
    P, Q = np.array(P), np.array(Q)
    R, t = kabsch(P, Q)
    rmsd = float(np.sqrt((((P @ R.T + t) - Q) ** 2).sum(1).mean()))
    return R, t, rmsd, order


def write_ref_pdb(out, c, R, t, order):
    """IspG dimer (+ clusters as residue SF4) of c, transformed; chain A =
    proximal subunit, chain B = distal."""
    lines, n = [], 0
    src = parse_pdb(c["path"])
    prot_segs = [s for s in src if sum(1 for a in s["atoms"] if a[0] == "CA" and a[1] in AA) in range(360, 381)]
    for newch, k in zip("AB", order):
        s = prot_segs[k]
        for (nm, rn, ri, el, _), x in zip(s["atoms"], s["xyz"] @ R.T + t):
            if rn not in AA or el == "H":
                continue
            n += 1
            lines.append("ATOM  %5d %-4s %3s %s%4d    %8.3f%8.3f%8.3f  1.00  0.00          %2s"
                         % (n, nm if len(nm) == 4 else " " + nm, rn[:3] if rn not in ("C1O", "C2O", "C3O", "C1R", "C2R", "C3R") else "CYS",
                            newch, ri, *x, el))
        lines.append("TER")
    for newch, k in zip("AB", order):
        fe = c["clusters"][k][0] @ R.T + t
        for j, x in enumerate(fe):
            n += 1
            lines.append("HETATM%5d  FE%d SF4 %s 401    %8.3f%8.3f%8.3f  1.00  0.00          FE"
                         % (n, j + 1, newch, *x))
        for j, x in enumerate(c["cluster_s"][k] @ R.T + t):
            n += 1
            lines.append("HETATM%5d  S%d  SF4 %s 401    %8.3f%8.3f%8.3f  1.00  0.00           S"
                         % (n, j + 1, newch, *x))
    with open(out, "w") as fh:
        fh.write("\n".join(lines) + "\nEND\n")


def parse_cluster_log(path):
    """GROMOS cluster.log -> {'0001': n_frames}, {'0001': middle time (ps)}"""
    pops, mids = {}, {}
    pat = re.compile(r"^\s*(\d+)\s*\|\s*(\d+)\s+[\d.]+\s*\|\s*([\d.eE+-]+)\s")
    with open(path) as fh:
        for ln in fh:
            m = pat.match(ln)
            if m:
                k = "%04d" % int(m.group(1))
                pops[k], mids[k] = int(m.group(2)), float(m.group(3))
    return pops, mids


def medoid_time(path):
    with open(path) as fh:
        for ln in fh:
            if ln.startswith("TITLE"):
                m = re.search(r"t=\s*([\d.]+)", ln)
                return float(m.group(1)) if m else None
            if ln.startswith("ATOM"):
                return None


def load_haddock():
    sc = {}
    for key, p in HADDOCK_SUMMARIES.items():
        with open(p) as fh:
            for row in csv.DictReader(fh):
                col = "interface_sum_ispg_flda" if "interface_sum_ispg_flda" in row else "interface_sum_AC_BC"
                m = re.match(r"model_(\d+)\.pdb$", row["input_pdb"])
                if m and row.get(col):
                    sc[key + (m.group(1),)] = float(row[col])
    return sc


def describe(path, ref, keys, extra):
    c = classify(path)
    prox = proximal(c)
    R, t, rmsd, order = superpose(c, ref, keys, prox)
    tr = lambda X: X @ R.T + t
    fe_p, names_p = c["clusters"][prox]
    fe_d, _ = c["clusters"][1 - prox]
    fmn = tr(c["fmn"])
    ring, nring = ring_centroid(fmn)
    com = tr(c["flda"]["heavy"]).mean(0)
    fe_p, fe_d = tr(fe_p), tr(fe_d)
    dist = lambda A, B: float(np.min(np.linalg.norm(A[:, None] - B[None], axis=-1)))
    fe4 = [i for i, nm in enumerate(names_p) if nm.startswith("FE4")]
    # FE4-only distance, both clusters (reproduces Docking/filter_models.py)
    fe4_all = [cl[0][[i for i, nm in enumerate(cl[1]) if nm.startswith("FE4")]] for cl in c["clusters"]]
    d_fe4 = min(dist(c["fmn"], x) for x in fe4_all if len(x)) if all(len(x) for x in fe4_all) else np.nan
    row = dict(extra)
    row.update(fit_rmsd=round(rmsd, 2), prox_sub=prox,
               com_x=com[0], com_y=com[1], com_z=com[2],
               fmn_x=ring[0], fmn_y=ring[1], fmn_z=ring[2], n_ring_atoms=nring,
               fe_x=fe_p.mean(0)[0], fe_y=fe_p.mean(0)[1], fe_z=fe_p.mean(0)[2],
               fmn_fe_min=dist(fmn, fe_p), fmn_fe_distal=dist(fmn, fe_d),
               ring_fe_min=dist(ring[None], fe_p), com_fe=dist(com[None], fe_p),
               fmn_fe4_min=d_fe4)
    return row


def main():
    ref = classify(REF_OPEN); ref["path"] = REF_OPEN
    # put the reference's proximal subunit first
    p = proximal(ref)
    ref = dict(ref, ispg=[ref["ispg"][p], ref["ispg"][1 - p]],
               clusters=[ref["clusters"][p], ref["clusters"][1 - p]])
    keys = fit_keys(ref)
    print(f"FIT_MODE={FIT_MODE}: {len(keys)} CA "
          f"({sum(1 for k, _ in keys if k == 0)} proximal / {sum(1 for k, _ in keys if k == 1)} distal)")
    with open(os.path.join(OUTDIR, f"fit_residues{SUF}.txt"), "w") as fh:
        for k, r in keys:
            fh.write(f"{'AB'[k]} {r}\n")
    I, z = np.eye(3), np.zeros(3)
    write_ref_pdb(os.path.join(OUTDIR, f"ref_ispg_open{SUF}.pdb"), dict(classify(REF_OPEN), path=REF_OPEN), I, z, [p, 1 - p])
    cc = classify(REF_CLOSED); cc["path"] = REF_CLOSED
    pc = proximal(cc)
    Rc, tc, rc, oc = superpose(cc, ref, keys, pc)
    write_ref_pdb(os.path.join(OUTDIR, f"ref_ispg_closed{SUF}.pdb"), cc, Rc, tc, oc)
    print(f"closed reference fitted onto open reference: RMSD {rc:.2f} A")

    sc = load_haddock()
    rows = []
    for method, state, pat in DOCK_SETS:
        files = sorted(f for f in glob.glob(pat) if "Zone.Identifier" not in f)
        print(f"{method:8s} {state:7s} {len(files):3d} poses")
        for f in files:
            pid = re.search(r"(\d+)\.pdb$", f).group(1)
            rows.append(describe(f, ref, keys, dict(
                kind="dock", group=method, state=state, id=pid,
                file=os.path.relpath(f, ROOT), weight=1.0,
                haddock=sc.get((method, state, pid), ""),
                selected=int((method, state, pid) in SELECTED))))
    for cond, rep, pat, log in MD_SETS:
        pops, mids = parse_cluster_log(log)
        files = sorted(glob.glob(pat))
        cov = sum(pops[re.search(r"Cluster_(\d+)_dry", f).group(1)] for f in files)
        print(f"{cond:10s} rep{rep} {len(files):2d} medoids of {len(pops)} clusters, "
              f"{cov}/{N_FRAMES_PER_TRAJ} frames ({100 * cov / N_FRAMES_PER_TRAJ:.1f}%)")
        for f in files:
            cid = re.search(r"Cluster_(\d+)_dry", f).group(1)
            tt = medoid_time(f)
            if tt is not None and abs(tt - mids[cid]) > 1e-3:
                print(f"  WARNING {f}: TITLE t={tt} != cluster.log middle {mids[cid]}")
            rows.append(describe(f, ref, keys, dict(
                kind="md", group=cond, state=cond.split("_")[1], id=f"rep{rep}_c{cid}",
                file=os.path.relpath(f, ROOT), weight=pops[cid] / N_FRAMES_PER_TRAJ,
                haddock="", selected=0)))
    # paper filter flags: docking_filter.csv rows have no model id, so match on
    # (tool, HADDOCK3 interface score); pass = docked into a defined IspG
    # conformation and cofactor_dist_A < 20
    paper = {}
    with open(DOCKING_FILTER_CSV) as fh:
        for row in csv.DictReader(fh):
            tool = row["docking_tool"].split("_")[0]
            paper[(tool, row["conformation"] or "cofold", round(float(row["haddock3_score"]), 2))] = \
                int(bool(row["conformation"]) and float(row["cofactor_dist_A"]) < ET_CUTOFF)
    for r in rows:
        if r["kind"] == "dock" and r["haddock"] != "":
            r["paper_pass"] = paper.get((r["group"], r["state"], round(r["haddock"], 2)), "")
        else:
            r["paper_pass"] = 0 if r["kind"] == "dock" else ""
        r["et_pass"] = int(r["fmn_fe4_min"] < ET_CUTOFF) if r["kind"] == "dock" else ""
    out = f"geometry{SUF}.csv"
    with open(os.path.join(OUTDIR, out), "w", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0].keys())); w.writeheader()
        for r in rows:
            w.writerow({k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()})
    print(f"wrote {out}:", len(rows), "rows")


if __name__ == "__main__":
    main()
