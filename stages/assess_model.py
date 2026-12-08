"""Checks the alternate conformers of a final qFit model (run by assess_results.sh with phenix.python).

Usage, inside the structure directory:
  phenix.python assess_model.py ID

Reads <id>_qFit.pdb, and for the density checks composite_omit_map.mtz (the
omit map qFit used, computed before qFit, so not biased towards its
conformers) and <id>_qFit.mtz (the final mFo-DFc map). Only protein residues
with two or more conformers (altlocs) are checked.

Duplicates: two conformers are the same if no atom they share moves more than
DUP_SHIFT between them. qFit's segment step makes such copies on purpose (to
keep each conformer path continuous), so they are not a problem; they are
counted, and n_distinct counts each group of duplicates once. Use the distinct
numbers when counting alternate conformations.

Problems (the issues column; each names the conformers it concerns):
  weak_density         a conformer has little omit density where it differs
                       from the others (mean < WEAK_SIGMA at its distinct
                       atoms: those more than DISTINCT_DIST from the same
                       atom in every other conformer that is not a duplicate
                       of it)
  no_density           every conformer of the residue is weak: the residue
                       itself is not in density (not a qFit choice)
  negative_difference  final mFo-DFc below NEG_SIGMA at a distinct atom
  occupancy_sum        the conformer occupancies do not add up to 1

Writes:
  <id>_assessment.tsv  one row per multi-conformer residue. pair_shift: for
                       the two most similar conformers, the largest atom
                       shift (A); omit_density: mean omit density at each
                       conformer's distinct atoms; min_difference: lowest
                       mFo-DFc there; issues: empty when no check fired
  <id>_assessment.txt  key=value summary, read by status.sh and
                       export_results.sh

Geometry is plain Python; the density checks need iotbx. If the maps or
iotbx are missing they are skipped and density_checked says why.
"""
import itertools
import math
import os
import sys

DUP_SHIFT = 0.5         # A
DISTINCT_DIST = 0.5     # A
WEAK_SIGMA = 0.5        # omit 2mFo-DFc, sigma units
NEG_SIGMA = -3.0        # final mFo-DFc, sigma units
OCC_TOL = 0.05
HIGH_MULTICONF = 0.5    # fraction of residues with distinct alternate conformers

PROTEIN_HETATM = {"MSE"}


def die(msg):
    print("ERROR: " + msg, file=sys.stderr)
    sys.exit(1)


# __ MODEL __
def read_residues(path):
    """Protein residues of the first model, in file order:
    key (chain, resseq+icode) -> {"name", "confs": {altloc: {atom: (xyz, occ)}}}.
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


def max_shift(a, b):
    """Largest distance between the same atom in two conformers (None if they share no atom)."""
    shifts = [math.dist(a[n][0], b[n][0]) for n in a if n in b]
    return max(shifts) if shifts else None


def n_groups(alts, same):
    """Number of conformers when duplicates (pairs in same) count once."""
    group = {a: a for a in alts}

    def root(a):
        while group[a] != a:
            a = group[a]
        return a
    for a, b in same:
        group[root(a)] = root(b)
    return len({root(a) for a in alts})


def distinct_atoms(alt, confs, same):
    """Atoms of conformer alt more than DISTINCT_DIST from the same atom in
    every other conformer, leaving out its duplicates."""
    out = []
    for n, (xyz, _) in confs[alt].items():
        others = [confs[o][n][0] for o in confs
                  if o != alt and (alt, o) not in same and (o, alt) not in same and n in confs[o]]
        if all(math.dist(xyz, p) > DISTINCT_DIST for p in others):
            out.append(xyz)
    return out


# __ MAPS __
def load_maps(id_):
    """((omit, difference), "yes"), each map a lookup xyz -> sigma, or (None, reason)."""
    omit_mtz, final_mtz = "composite_omit_map.mtz", id_ + "_qFit.mtz"
    for f in (omit_mtz, final_mtz):
        if not os.path.isfile(f):
            return None, "no " + f
    try:
        import iotbx.mtz
    except ImportError:
        return None, "iotbx not available (run with phenix.python)"

    def sigma_map(path, label):
        arrays = [a for a in iotbx.mtz.object(path).as_miller_arrays()
                  if a.info().labels[0] == label]
        if not arrays:
            return None
        fft = arrays[0].fft_map(resolution_factor=0.25)
        fft.apply_sigma_scaling()
        m, uc = fft.real_map_unpadded(), arrays[0].unit_cell()
        return lambda xyz: m.eight_point_interpolation(uc.fractionalize(xyz))

    omit = sigma_map(omit_mtz, "2FOFCWT")
    diff = sigma_map(final_mtz, "FOFCWT")
    if omit is None:
        return None, "no 2FOFCWT in " + omit_mtz
    if diff is None:
        return None, "no FOFCWT in " + final_mtz
    return (omit, diff), "yes"


# __ CHECKS __
def assess_residue(res, maps):
    alts = altlocs(res)
    confs = {a: res["confs"][a] for a in alts}
    occ = {a: max(o for _, o in confs[a].values()) for a in alts}
    row = {"n_conf": len(alts), "occupancies": ",".join("%s:%.2f" % (a, occ[a]) for a in alts),
           "occ_sum": sum(occ.values()), "pair_shift": None, "duplicates": [],
           "omit_density": {}, "min_difference": {}, "issues": []}

    same = set()
    for a, b in itertools.combinations(alts, 2):
        s = max_shift(confs[a], confs[b])
        if s is None:
            continue
        if row["pair_shift"] is None or s < row["pair_shift"]:
            row["pair_shift"] = s
        if s < DUP_SHIFT:
            row["duplicates"].append(a + "=" + b)
            same.add((a, b))
    row["n_distinct"] = n_groups(alts, same)

    if maps:
        omit, diff = maps
        for a in alts:
            pts = distinct_atoms(a, confs, same)
            if pts:
                row["omit_density"][a] = sum(omit(p) for p in pts) / len(pts)
                row["min_difference"][a] = min(diff(p) for p in pts)
        weak = [a for a, v in row["omit_density"].items() if v < WEAK_SIGMA]
        if len(weak) > 1 and len(weak) == len(row["omit_density"]):
            row["issues"].append("no_density")
        elif weak:
            row["issues"].append("weak_density")
        if any(v < NEG_SIGMA for v in row["min_difference"].values()):
            row["issues"].append("negative_difference")

    if abs(row["occ_sum"] - 1) > OCC_TOL:
        row["issues"].append("occupancy_sum")
    return row


def per_conf(d):
    return ",".join("%s:%.2f" % (a, v) for a, v in sorted(d.items()))


def main():
    if len(sys.argv) != 2:
        die("usage: assess_model.py ID")
    id_ = sys.argv[1].lower()
    model = id_ + "_qFit.pdb"
    if not os.path.isfile(model):
        die("no final model " + model)
    residues = read_residues(model)
    if not residues:
        die("no protein residues in " + model)
    maps, density_checked = load_maps(id_)
    if not maps:
        print("WARNING: density checks skipped: " + density_checked, file=sys.stderr)

    rows = [(chain, resseq, res["name"], assess_residue(res, maps))
            for (chain, resseq), res in residues.items() if len(altlocs(res)) > 1]

    with open(id_ + "_assessment.tsv", "w") as f:
        f.write("chain\tresidue\tresname\tn_conf\tn_distinct\toccupancies\tocc_sum\tpair_shift\t"
                "duplicates\tomit_density\tmin_difference\tissues\n")
        for chain, resseq, name, r in rows:
            f.write("\t".join([
                chain, resseq, name, str(r["n_conf"]), str(r["n_distinct"]), r["occupancies"],
                "%.2f" % r["occ_sum"], "" if r["pair_shift"] is None else "%.2f" % r["pair_shift"],
                ",".join(r["duplicates"]), per_conf(r["omit_density"]),
                per_conf(r["min_difference"]), ",".join(r["issues"])]) + "\n")

    n = len(residues)
    rs = [r for _, _, _, r in rows]
    distinct = sum(r["n_distinct"] > 1 for r in rs)
    n_conf = [max(1, len(altlocs(res))) for res in residues.values()]
    count = lambda issue: sum(issue in r["issues"] for r in rs)
    summary = [
        ("residues", n),
        ("multiconf_residues", len(rs)),
        ("frac_multiconf", "%.3f" % (len(rs) / n)),
        ("distinct_multiconf_residues", distinct),
        ("frac_distinct_multiconf", "%.3f" % (distinct / n)),
        ("mean_conformers", "%.2f" % (sum(n_conf) / n)),
        ("max_conformers", max(n_conf)),
        ("duplicate_residues", sum(bool(r["duplicates"]) for r in rs)),
        ("flagged_residues", sum(bool(r["issues"]) for r in rs)),
        ("weak_density", count("weak_density")),
        ("no_density", count("no_density")),
        ("negative_difference", count("negative_difference")),
        ("occupancy_sum", count("occupancy_sum")),
        ("high_multiconf", "yes" if distinct / n > HIGH_MULTICONF else "no"),
        ("density_checked", density_checked),
        ("thresholds", "dup_shift=%s distinct_dist=%s weak_sigma=%s neg_sigma=%s occ_tol=%s high_multiconf=%s"
         % (DUP_SHIFT, DISTINCT_DIST, WEAK_SIGMA, NEG_SIGMA, OCC_TOL, HIGH_MULTICONF)),
    ]
    with open(id_ + "_assessment.txt", "w") as f:
        for k, v in summary:
            f.write("%s=%s\n" % (k, v))
    print("%d of %d residues have alternate conformers (%d distinct); %d flagged"
          % (len(rs), n, distinct, dict(summary)["flagged_residues"]))


if __name__ == "__main__":
    main()
