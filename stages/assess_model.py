"""Checks a final qFit model residue by residue (run by assess_results.sh with phenix.python).

Usage, inside the structure directory:
  phenix.python assess_model.py ID

Inputs: <id>_qFit.pdb (final model), <id>.updated_refine_001.pdb (pre-qFit
model, qFit's input), composite_omit_map.mtz (the omit map qFit used; it is
computed before qFit, so it is not biased towards qFit's conformers) and
<id>_qFit.mtz (the final mFo-DFc map).

Every protein residue is listed. A residue's side chain is its heavy atoms
beyond CB. A conformer is an altloc plus the atoms without an altloc.

Side-chain fit: real-space correlation (CC) with the omit map, computed as
phenix.real_space_correlation does (model Fc map at the map's resolution,
CC of each atom within a resolution-dependent radius) and averaged over the
side-chain atoms of a conformer. A residue is judged by its worst conformer,
in the pre-qFit model (pre_cc) and in the final model (final_cc). Before and
after are compared on the same atoms: the side-chain atoms present in both
models. Atoms qFit added to a side chain that was truncated in its input are
reported separately (rebuilt_from_truncated).

Problems (issues column; these residues need attention):
  worse_than_input     qFit moved the side chain out of density that its input
                       fitted: pre_cc at least FIT_CC, final_cc below FIT_CC,
                       and an atom of the final worst conformer is more than
                       MOVE_DIST from where every pre-qFit conformer has it.
  occupancy_sum        the conformer occupancies do not add up to 1.

Notes (notes column; information, not problems):
  weak_before_qfit     the side chain did not fit the density before qFit
                       either (pre_cc below FIT_CC): disorder in the data, not
                       a qFit error. worse_than_input and weak_alt_density are
                       not raised for it.
  rebuilt_from_truncated 3 (CD,OE1,OE2)  the input side chain was truncated
                       (depositors often leave out atoms without density) and
                       qFit added these atoms; added_cc is their CC with the
                       omit map (worst conformer). With nothing beyond CB in
                       the input there is nothing to compare, so this note is
                       the only check.
  worse_in_place       final_cc fell below FIT_CC although the side chain did
                       not move more than MOVE_DIST (the change comes from
                       elsewhere, e.g. neighbours or B-factors). Not given to
                       rebuilt side chains, whose added atoms lower the CC of
                       the shared atoms next to them.
  weak_alt_density B:0.3      an alternate conformer has omit density below
                       WEAK_SIGMA at its distinct atoms (more than
                       DISTINCT_DIST from the same atom in every other
                       conformer that is not a duplicate of it).
  negative_difference A:-3.4  final mFo-DFc below NEG_SIGMA at an alternate
                       conformer's distinct atom.
                       These two look only at the atoms where alternates
                       differ. Against side-chain CC they are weaker
                       evidence than worse_than_input (which already judges
                       each residue by its worst conformer), so they are
                       notes to look at, not problems.
  duplicates A=B       two conformers within DUP_RMSD heavy-atom RMSD (over
                       the atoms they share, atoms without an altloc counted
                       as zero shift). qFit makes such copies on purpose to
                       keep conformer paths continuous; n_distinct counts
                       them once.

Structure-level attention (attention in the summary): more than HIGH_WORSE of
the side chains that fitted before qFit are worse_than_input, or more than
HIGH_MULTICONF of the residues have distinct alternate conformers.

Writes <id>_assessment.tsv (one row per residue, with a plain-language reason
for each problem) and <id>_assessment.txt (key=value summary, read by
assess_results.sh, status.sh and export_results.sh).

Geometry is plain Python; the density checks need iotbx. If the maps or iotbx
are missing they are skipped and density_checked says why.
"""
import itertools
import math
import os
import sys

DUP_RMSD = 0.5          # A, conformers this close are duplicates
DISTINCT_DIST = 0.5     # A
FIT_CC = 0.5            # side-chain CC with the omit map
MOVE_DIST = 1.0         # A, side-chain atom shift from the pre-qFit model
WEAK_SIGMA = 0.5        # omit map, alternate conformers' distinct atoms
NEG_SIGMA = -3.0        # final mFo-DFc
OCC_TOL = 0.05
HIGH_MULTICONF = 0.5    # structure: fraction of residues with distinct alternate conformers
HIGH_WORSE = 0.05       # structure: fraction of fitted side chains made worse_than_input

PROTEIN_HETATM = {"MSE"}
BACKBONE = {"N", "CA", "C", "O", "CB", "OXT"}
# Atom pairs whose names can swap without the side chain moving.
SYMMETRIC = {"ASP": [("OD1", "OD2")], "GLU": [("OE1", "OE2")], "ARG": [("NH1", "NH2")],
             "PHE": [("CD1", "CD2"), ("CE1", "CE2")], "TYR": [("CD1", "CD2"), ("CE1", "CE2")]}


def die(msg):
    print("ERROR: " + msg, file=sys.stderr)
    sys.exit(1)


# __ MODEL __
def read_residues(path):
    """Protein residues of the first model, in file order:
    (chain, resseq+icode) -> {"name", "confs": {altloc: {atom: (xyz, occ)}}}.
    Hydrogens are left out; atoms without an altloc are under " "."""
    residues = {}
    with open(path) as f:
        for line in f:
            if line.startswith("ENDMDL"):
                break
            rec = line[:6]
            name = line[17:20].strip()
            if not (rec == "ATOM  " or (rec == "HETATM" and name in PROTEIN_HETATM)):
                continue
            element = line[76:78].strip() or line[12:14].strip().lstrip("0123456789")[:1]
            if element.upper() in ("H", "D"):
                continue
            key = (line[21], line[22:27].strip())
            res = residues.setdefault(key, {"name": name, "confs": {}})
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            res["confs"].setdefault(line[16], {})[line[12:16].strip()] = (xyz, float(line[54:60]))
    return residues


def altlocs(res):
    return sorted(a for a in res["confs"] if a != " ")


def conformers(res):
    """altloc -> full conformer {atom: xyz} (its own atoms plus those without an altloc)."""
    shared = {n: v[0] for n, v in res["confs"].get(" ", {}).items()}
    alts = altlocs(res)
    if not alts:
        return {" ": shared}
    return {a: dict(shared, **{n: v[0] for n, v in res["confs"][a].items()}) for a in alts}


def side_chain(conf):
    return {n: xyz for n, xyz in conf.items() if n not in BACKBONE}


def rmsd(a, b):
    common = [n for n in a if n in b]
    if not common:
        return None
    return math.sqrt(sum(math.dist(a[n], b[n]) ** 2 for n in common) / len(common))


def max_shift(a, b, resname):
    """Largest distance between the same side-chain atom in two conformers,
    allowing for swapped names of symmetric atoms (None if no atom in common)."""
    def shift(b_):
        d = [math.dist(a[n], b_[n]) for n in a if n in b_]
        return max(d) if d else None
    swapped = dict(b)
    for x, y in SYMMETRIC.get(resname, []):
        if x in b and y in b:
            swapped[x], swapped[y] = b[y], b[x]
    values = [v for v in (shift(b), shift(swapped)) if v is not None]
    return min(values) if values else None


def n_distinct(alts, pair_rmsd):
    """Conformers when duplicates count once (greedy grouping; at least 2 when
    any pair is more than DUP_RMSD apart)."""
    reps = []
    for a in alts:
        if all(pair_rmsd.get((r, a), 0) > DUP_RMSD for r in reps):
            reps.append(a)
    if any(v > DUP_RMSD for v in pair_rmsd.values()):
        return max(2, len(reps))
    return 1


# __ MAPS __
def load_maps(id_):
    """(maps, "yes") or (None, reason). maps: omit and difference lookups
    xyz -> sigma, cc(model_path) -> per-atom CC lookup xyz -> CC, and d_min."""
    omit_mtz, final_mtz = "composite_omit_map.mtz", id_ + "_qFit.mtz"
    for f in (omit_mtz, final_mtz):
        if not os.path.isfile(f):
            return None, "no " + f
    try:
        import iotbx.mtz
        import iotbx.pdb
        from cctbx import maptbx, miller
        from scitbx.array_family import flex
    except ImportError:
        return None, "iotbx not available (run with phenix.python)"

    def array(path, label):
        arrays = [a for a in iotbx.mtz.object(path).as_miller_arrays()
                  if a.info().labels[0] == label]
        return arrays[0] if arrays else None

    omit, diff = array(omit_mtz, "2FOFCWT"), array(final_mtz, "FOFCWT")
    if omit is None:
        return None, "no 2FOFCWT in " + omit_mtz
    if diff is None:
        return None, "no FOFCWT in " + final_mtz
    d_min = omit.d_min()
    uc = omit.unit_cell()
    gridding = maptbx.crystal_gridding(uc, d_min=d_min, resolution_factor=0.25,
                                       space_group_info=omit.space_group_info())

    def sigma_map(coeffs):
        fft = miller.fft_map(crystal_gridding=gridding, fourier_coefficients=coeffs)
        fft.apply_sigma_scaling()
        return fft.real_map_unpadded()

    omit_map, diff_map = sigma_map(omit), sigma_map(diff)
    # phenix.real_space_correlation's atom radius
    radius = 1.0 if d_min < 1.0 else 1.5 if d_min < 2.0 else 2.0 if d_min < 4.0 else 2.5

    def lookup(m):
        return lambda xyz: m.eight_point_interpolation(uc.fractionalize(xyz))

    def cc(model_path):
        xrs = iotbx.pdb.input(file_name=model_path).construct_hierarchy().extract_xray_structure(
            crystal_symmetry=omit.crystal_symmetry())
        fc_map = sigma_map(xrs.structure_factors(d_min=d_min).f_calc())
        cache = {}

        def atom_cc(xyz):
            if xyz not in cache:
                sel = maptbx.grid_indices_around_sites(
                    unit_cell=uc, fft_n_real=omit_map.focus(), fft_m_real=omit_map.all(),
                    sites_cart=flex.vec3_double([xyz]), site_radii=flex.double([radius]))
                cache[xyz] = flex.linear_correlation(x=fc_map.select(sel), y=omit_map.select(sel)).coefficient()
            return cache[xyz]
        return atom_cc

    return {"omit": lookup(omit_map), "diff": lookup(diff_map), "cc": cc, "d_min": d_min}, "yes"


# __ CHECKS __
def mean_of(f, pts):
    return sum(f(p) for p in pts) / len(pts) if pts else None


def distinct_atoms(alt, confs, dups):
    """Atoms of alternate conformer alt more than DISTINCT_DIST from the same
    atom in every other conformer that is not a duplicate of it."""
    partners = [o for o in confs if o not in (alt, " ") and (alt, o) not in dups]
    if not partners:      # only duplicates of it: nothing distinct
        return []
    out = []
    for n, (xyz, _) in confs[alt].items():
        others = [confs[o][n][0] for o in partners if n in confs[o]]
        if all(math.dist(xyz, p) > DISTINCT_DIST for p in others):
            out.append(xyz)
    return out


def assess_residue(res, pre, maps, final_cc, pre_cc):
    alts = altlocs(res)
    full = conformers(res)
    r = {"n_conf": max(1, len(alts)), "occupancies": "", "occ_sum": None, "min_pair_rmsd": None,
         "pre_cc": None, "final_cc": None, "shift": None, "added": [], "added_cc": None,
         "omit_density": {}, "min_difference": {}, "issues": [], "reasons": [], "notes": []}

    # Alternate conformers: duplicates and occupancies.
    pair_rmsd, dups = {}, set()
    for a, b in itertools.combinations(alts, 2):
        v = rmsd(full[a], full[b])
        if v is None:
            continue
        pair_rmsd[(a, b)] = pair_rmsd[(b, a)] = v
        if r["min_pair_rmsd"] is None or v < r["min_pair_rmsd"]:
            r["min_pair_rmsd"] = v
        if v <= DUP_RMSD:
            dups |= {(a, b), (b, a)}
    r["n_distinct"] = n_distinct(alts, pair_rmsd) if len(alts) > 1 else 1
    if alts:
        occ = {a: max(o for _, o in res["confs"][a].values()) for a in alts}
        r["occupancies"] = ",".join("%s:%.2f" % (a, occ[a]) for a in alts)
        r["occ_sum"] = sum(occ.values())
    if any(a < b for a, b in dups):
        r["notes"].append("duplicates " + ",".join("%s=%s" % p for p in sorted(dups) if p[0] < p[1]))

    # Side-chain atoms qFit added to a side chain truncated in its input.
    final_sc = {a: side_chain(c) for a, c in full.items()}
    pre_sc = [side_chain(c) for c in conformers(pre).values()] if pre else []
    pre_names = {n for sc in pre_sc for n in sc}
    if pre:
        order = [n for sc in final_sc.values() for n in sc]
        r["added"] = sorted({n for n in order if n not in pre_names}, key=order.index)
        if r["added"]:
            r["notes"].append("rebuilt_from_truncated %d (%s)" % (len(r["added"]), ",".join(r["added"])))

    if maps:
        omit, diff = maps["omit"], maps["diff"]
        if r["added"]:
            added_v = [mean_of(final_cc, [xyz for n, xyz in sc.items() if n in r["added"]]) for sc in final_sc.values()]
            r["added_cc"] = min(v for v in added_v if v is not None)
        # Side chain against the pre-qFit model, on the same omit map and the
        # same atoms (those present in both models).
        common = {n for sc in final_sc.values() for n in sc} & pre_names
        final_sc = {a: {n: xyz for n, xyz in sc.items() if n in common} for a, sc in final_sc.items()}
        pre_sc = [{n: xyz for n, xyz in sc.items() if n in common} for sc in pre_sc]
        final_v = {a: mean_of(final_cc, list(sc.values())) for a, sc in final_sc.items() if sc}
        pre_v = [mean_of(pre_cc, list(sc.values())) for sc in pre_sc if sc]
        if final_v and pre_v:
            worst = min(final_v, key=final_v.get)
            r["final_cc"] = final_v[worst]
            r["pre_cc"] = min(pre_v)
            shifts = [s for s in (max_shift(final_sc[worst], sc, res["name"]) for sc in pre_sc) if s is not None]
            r["shift"] = min(shifts) if shifts else None
        weak_before = r["pre_cc"] is not None and r["pre_cc"] < FIT_CC
        if weak_before:
            r["notes"].append("weak_before_qfit")
        elif r["pre_cc"] is not None and r["final_cc"] < FIT_CC and r["shift"] is not None and r["shift"] <= MOVE_DIST:
            # Not for a rebuilt side chain: the added atoms lower the CC of
            # the shared atoms next to them.
            if not r["added"]:
                r["notes"].append("worse_in_place")
        elif r["pre_cc"] is not None and r["final_cc"] < FIT_CC and r["shift"] is not None:
            r["issues"].append("worse_than_input")
            r["reasons"].append("qFit moved the side chain %.1f A out of density: CC with the omit map %.2f before qFit, %.2f after"
                                % (r["shift"], r["pre_cc"], r["final_cc"]))

        # Alternate conformers: density where they differ from the others.
        if len(alts) > 1:
            for a in alts:
                pts = distinct_atoms(a, res["confs"], dups)
                if pts:
                    r["omit_density"][a] = mean_of(omit, pts)
                    r["min_difference"][a] = min(diff(p) for p in pts)
            weak = {a: v for a, v in r["omit_density"].items() if v < WEAK_SIGMA}
            if weak and not weak_before:
                r["notes"].append("weak_alt_density " + per_conf(weak, "%.1f"))
            neg = {a: v for a, v in r["min_difference"].items() if v < NEG_SIGMA}
            if neg:
                r["notes"].append("negative_difference " + per_conf(neg, "%.1f"))

    if r["occ_sum"] is not None and len(alts) > 1 and abs(r["occ_sum"] - 1) > OCC_TOL:
        r["issues"].append("occupancy_sum")
        r["reasons"].append("conformer occupancies add up to %.2f" % r["occ_sum"])
    return r


def fmt(v, f="%.2f"):
    return "" if v is None else f % v


def per_conf(d, f="%.2f"):
    return ",".join(("%s:" + f) % (a, v) for a, v in sorted(d.items()))


COLUMNS = ["chain", "residue", "resname", "issues", "reason", "notes", "n_conf", "n_distinct",
           "pre_cc", "final_cc", "shift", "added_atoms", "added_cc", "occupancies", "occ_sum", "min_pair_rmsd",
           "omit_density", "min_difference"]


def main():
    if len(sys.argv) != 2:
        die("usage: assess_model.py ID")
    id_ = sys.argv[1].lower()
    model, pre_model = id_ + "_qFit.pdb", id_ + ".updated_refine_001.pdb"
    if not os.path.isfile(model):
        die("no final model " + model)
    residues = read_residues(model)
    if not residues:
        die("no protein residues in " + model)
    pre = read_residues(pre_model) if os.path.isfile(pre_model) else {}
    no_pre = "" if pre else ("no protein residues in " if os.path.isfile(pre_model) else "no ") + pre_model
    if no_pre:
        print("WARNING: not compared with qFit's input: " + no_pre, file=sys.stderr)
    maps, density_checked = load_maps(id_)
    if not maps:
        print("WARNING: density checks skipped: " + density_checked, file=sys.stderr)

    final_cc = pre_cc = None
    if maps:
        final_cc = maps["cc"](model)
        pre_cc = maps["cc"](pre_model) if pre else None
    rows = []
    for (chain, resseq), res in residues.items():
        p = pre.get((chain, resseq))
        if p is not None and p["name"] != res["name"]:
            p = None
        rows.append((chain, resseq, res["name"], assess_residue(res, p, maps, final_cc, pre_cc)))

    with open(id_ + "_assessment.tsv", "w") as f:
        f.write("\t".join(COLUMNS) + "\n")
        for chain, resseq, name, r in rows:
            f.write("\t".join([
                chain, resseq, name, ",".join(r["issues"]), "; ".join(r["reasons"]), "; ".join(r["notes"]),
                str(r["n_conf"]), str(r["n_distinct"]), fmt(r["pre_cc"]), fmt(r["final_cc"]),
                fmt(r["shift"]), ",".join(r["added"]), fmt(r["added_cc"]), r["occupancies"], fmt(r["occ_sum"]), fmt(r["min_pair_rmsd"]),
                per_conf(r["omit_density"]), per_conf(r["min_difference"])]) + "\n")

    rs = [r for _, _, _, r in rows]
    n = len(rs)
    multi = sum(r["n_conf"] > 1 for r in rs)
    distinct = sum(r["n_distinct"] > 1 for r in rs)
    fit_before = sum(r["pre_cc"] is not None and r["pre_cc"] >= FIT_CC for r in rs)
    count = lambda issue: sum(issue in r["issues"] for r in rs)
    noted = lambda note: sum(any(x.split()[0] == note for x in r["notes"]) for r in rs)
    worse = count("worse_than_input")
    flagged = sum(bool(r["issues"]) for r in rs)
    attention = []
    if fit_before and worse / fit_before > HIGH_WORSE:
        attention.append("%.1f%% of side chains worse than input" % (100.0 * worse / fit_before))
    if distinct / n > HIGH_MULTICONF:
        attention.append("%.0f%% of residues have distinct alt confs" % (100.0 * distinct / n))
    summary = [
        ("attention", "; ".join(attention)),
        ("residues", n),
        ("flagged_residues", flagged),
        ("worse_than_input", worse),
        ("frac_worse_than_input", "%.3f" % (worse / fit_before) if fit_before else ""),
        ("occupancy_sum", count("occupancy_sum")),
        ("worse_in_place", noted("worse_in_place")),
        ("weak_before_qfit", noted("weak_before_qfit")),
        ("rebuilt_from_truncated", noted("rebuilt_from_truncated")),
        ("weak_alt_density", noted("weak_alt_density")),
        ("negative_difference", noted("negative_difference")),
        ("fit_before_qfit", fit_before),
        ("multiconf_residues", multi),
        ("frac_multiconf", "%.3f" % (multi / n)),
        ("distinct_multiconf_residues", distinct),
        ("frac_distinct_multiconf", "%.3f" % (distinct / n)),
        ("mean_conformers", "%.2f" % (sum(r["n_conf"] for r in rs) / n)),
        ("max_conformers", max(r["n_conf"] for r in rs)),
        ("duplicate_residues", noted("duplicates")),
        ("resolution", "%.2f" % maps["d_min"] if maps else ""),
        ("density_checked", density_checked),
        ("compared_with_input", no_pre or "yes"),
        ("thresholds", "fit_cc=%s move_dist=%s weak_sigma=%s distinct_dist=%s neg_sigma=%s "
                       "dup_rmsd=%s occ_tol=%s high_multiconf=%s high_worse=%s"
         % (FIT_CC, MOVE_DIST, WEAK_SIGMA, DISTINCT_DIST, NEG_SIGMA, DUP_RMSD, OCC_TOL, HIGH_MULTICONF, HIGH_WORSE)),
    ]
    with open(id_ + "_assessment.txt", "w") as f:
        for k, v in summary:
            f.write("%s=%s\n" % (k, v))
    s = dict(summary)
    parts = ["%s %s" % (k, s[k]) for k in ("worse_than_input", "occupancy_sum") if s[k]]
    print("%d residues flagged%s; alt confs in %d residues (%d distinct)"
          % (flagged, " (" + ", ".join(parts) + ")" if parts else "", multi, distinct))


if __name__ == "__main__":
    main()
