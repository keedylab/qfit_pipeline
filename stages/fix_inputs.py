"""Fixes for known problems in deposited inputs (run by pre_qfit.sh with phenix.python).

Usage, inside the structure directory:
  phenix.python fix_inputs.py model ID
  phenix.python fix_inputs.py reflections ID [DATA_LABEL]

model        removes placeholder residues that have no chemistry (UNX: unknown
             atom or ion; UNL: unknown ligand), which Phenix cannot process.
             Writes <id>_excluded_residues.txt: residues within 5 A of them.
reflections  writes <id>.mtz with one data array and R-free flags:
             - from <id>-sf.cif if present: the data block that holds the
               deposited test set (status 'f'), observed and free rows only,
               space group from the model, exact duplicate (Friedel) rows
               dropped;
             - otherwise from the existing <id>.mtz (DATA_LABEL array).
             If the data has no test set, flags are generated with the
             phenix.reflection_file_converter defaults and a fixed seed.

Changed inputs are kept as <id>.original.pdb / <id>.original.mtz. Every fix is
appended to <id>_fixes.txt as "name<TAB>description" (the description is
written for a methods section). Exits non-zero with "ERROR: ..." when a
problem cannot be fixed safely.
"""
import os
import random
import shutil
import sys

PLACEHOLDERS = {"UNX": "unknown atom or ion", "UNL": "unknown ligand"}
EXCLUDE_RADIUS = 5.0
# phenix.reflection_file_converter --generate_r_free_flags defaults
FREE_FRACTION, FREE_MAX, FREE_SEED = 0.10, 2000, 0


def die(msg):
    print("ERROR: " + msg, file=sys.stderr)
    sys.exit(1)


def record(id_, name, text):
    with open(id_ + "_fixes.txt", "a") as f:
        f.write("%s\t%s\n" % (name, text))
    print("FIX %s: %s" % (name, text))


def keep_original(path, original):
    if not os.path.exists(original):
        shutil.copy2(path, original)


# __ MODEL __
def is_atom(line):
    return line.startswith(("ATOM  ", "HETATM"))


def resname(line):
    return line[17:20].strip()


def residue_key(line):  # chain, resseq, icode, name
    return (line[21], line[22:26].strip(), line[26].strip(), line[17:20].strip())


def fix_model(id_):
    pdb = id_ + ".pdb"
    lines = open(pdb).read().splitlines()
    removed = [l for l in lines if is_atom(l) and resname(l) in PLACEHOLDERS]
    if not removed:
        return
    serials = {l[6:11].strip() for l in removed}

    def drop(l):
        if (is_atom(l) or l.startswith(("ANISOU", "SIGATM", "SIGUIJ"))) and resname(l) in PLACEHOLDERS:
            return True
        if l.startswith("LINK") and (l[17:20].strip() in PLACEHOLDERS or l[47:50].strip() in PLACEHOLDERS):
            return True
        if l.startswith("CONECT") and serials & set(l[6:].split()):
            return True
        return False

    keep_original(pdb, id_ + ".original.pdb")
    with open(pdb, "w") as f:
        f.write("\n".join(l for l in lines if not drop(l)) + "\n")

    # Residues near the removed atoms (same asymmetric unit; symmetry copies
    # are not considered).
    xyz = lambda l: (float(l[30:38]), float(l[38:46]), float(l[46:54]))
    gone = [xyz(l) for l in removed]
    r2 = EXCLUDE_RADIUS ** 2
    near = []
    for l in lines:
        if not is_atom(l) or resname(l) in PLACEHOLDERS or resname(l) == "HOH":
            continue
        a = xyz(l)
        if any(sum((p - q) ** 2 for p, q in zip(a, g)) <= r2 for g in gone):
            k = residue_key(l)
            if k not in near:
                near.append(k)
    with open(id_ + "_excluded_residues.txt", "w") as f:
        f.write("# chain\tresseq\ticode\tresname  (within %.0f A of removed %s atoms)\n"
                % (EXCLUDE_RADIUS, "/".join(sorted(PLACEHOLDERS))))
        for k in near:
            f.write("\t".join(k) + "\n")

    for name, what in sorted(PLACEHOLDERS.items()):
        atoms = [l for l in removed if resname(l) == name]
        if atoms:
            n_res = len({residue_key(l) for l in atoms})
            record(id_, "removed_" + name,
                   "%d %s atoms (%d residues; %s, no chemical definition, which Phenix "
                   "cannot process) were removed. Residues within %.0f A of them are listed "
                   "in %s_excluded_residues.txt (%d residues in total)."
                   % (len(atoms), name, n_res, what, EXCLUDE_RADIUS, id_, len(near)))


# __ REFLECTIONS __
def cif_number(s):
    try:
        return float(s)
    except ValueError:
        return None


def arrays_from_sf_cif(path, symmetry):
    """Data (I or F, with sigmas) and free flags from one block of an sf.cif."""
    import iotbx.cif
    from cctbx import miller
    from cctbx.array_family import flex

    model = iotbx.cif.reader(file_path=path, strict=False).model()
    candidates = []
    for name, block in model.items():
        loop = block.get_loop("_refln")
        if loop is None:
            continue
        for kind, d, s in (("intensity", "_refln.intensity_meas", "_refln.intensity_sigma"),
                           ("amplitude", "_refln.F_meas_au", "_refln.F_meas_sigma_au")):
            if d in loop and s in loop:
                sig = [cif_number(x) for x in loop[s]]
                if any(x for x in sig):  # some non-zero sigma
                    status = list(loop["_refln.status"]) if "_refln.status" in loop else []
                    candidates.append((name, loop, kind, d, s, "f" in status))
                    break
    if not candidates:
        die("no block of %s has intensities or amplitudes with sigmas." % path)
    # The block with the deposited test set; else the first usable block.
    with_flags = [c for c in candidates if c[5]]
    name, loop, kind, dcol, scol, has_flags = (with_flags or candidates)[0]

    h, k, l = (list(loop["_refln.index_" + c]) for c in "hkl")
    status = list(loop["_refln.status"]) if "_refln.status" in loop else ["o"] * len(h)
    data, sigma = list(loop[dcol]), list(loop[scol])
    rows, dropped = {}, {}
    for i in range(len(h)):
        d, s = cif_number(data[i]), cif_number(sigma[i])
        if status[i] not in ("o", "f") or d is None or s is None:
            key = status[i] if status[i] not in ("o", "f") else "no value"
            dropped[key] = dropped.get(key, 0) + 1
            continue
        rows.setdefault((int(h[i]), int(k[i]), int(l[i])), []).append((d, s, status[i] == "f"))

    n_dup = 0
    indices, d_out, s_out, f_out = flex.miller_index(), flex.double(), flex.double(), flex.bool()
    for hkl, vals in rows.items():
        if any(v != vals[0] for v in vals[1:]):
            die("%s block %s lists reflection %s twice with different values." % (path, name, hkl))
        n_dup += len(vals) - 1
        indices.append(hkl); d_out.append(vals[0][0]); s_out.append(vals[0][1]); f_out.append(vals[0][2])
    ms = miller.set(symmetry, indices, anomalous_flag=False)
    asu = ms.map_to_asu()
    # Several rows for one unique reflection: accept only exact copies
    # (e.g. a Friedel mate listed with the same value); anything else is
    # unmerged or anomalous data and needs a decision by hand.
    groups = {}
    for i, idx in enumerate(asu.indices()):
        groups.setdefault(idx, []).append(i)
    keep = flex.bool(len(indices), False)
    for idx, members in groups.items():
        first = (d_out[members[0]], s_out[members[0]], f_out[members[0]])
        for m in members[1:]:
            if (d_out[m], s_out[m], f_out[m]) != first:
                die("%s block %s lists symmetry-equivalent reflections with different values "
                    "(unmerged or anomalous data); convert it by hand." % (path, name))
            n_dup += 1
        keep[members[0]] = True
    asu = asu.select(keep)
    obs = asu.array(data=d_out.select(keep), sigmas=s_out.select(keep))
    obs = obs.set_observation_type_xray_intensity() if kind == "intensity" \
        else obs.set_observation_type_xray_amplitude()
    flags = asu.array(data=f_out.select(keep)) if has_flags else None

    notes = ["used data block %s (%s%s) of %s" % (name, kind + "s",
             ", with the deposited test set" if has_flags else "", os.path.basename(path))]
    if len(model.keys()) > 1:
        notes.append("%d other data block(s) ignored" % (len(model.keys()) - 1))
    if dropped:
        notes.append("rows not observed or without values dropped (%s)"
                     % ", ".join("%s: %d" % (k_, v) for k_, v in sorted(dropped.items())))
    if n_dup:
        notes.append("%d exact duplicate rows (e.g. Friedel mates) dropped" % n_dup)
    notes.append("space group %s taken from the model"
                 % symmetry.space_group_info().symbol_and_number())
    return obs, flags, notes, "IOBS" if kind == "intensity" else "FOBS"


def arrays_from_mtz(path, label):
    import iotbx.mtz
    for a in iotbx.mtz.object(path).as_miller_arrays():
        if a.info().labels[0] == label:
            if not a.is_xray_data_array():
                die("%s in %s is not X-ray data." % (label, path))
            # Same column names as before (F(+) -> F(+),SIGF(+),F(-),SIGF(-)).
            root = label[:-3] if label.endswith("(+)") else label
            return a.map_to_asu(), None, ["used %s from %s" % (",".join(a.info().labels), path)], root
    die("no %s array in %s." % (label, path))


def fix_reflections(id_, data_label):
    import iotbx.pdb
    from cctbx.array_family import flex

    mtz, cif, pdb = id_ + ".mtz", id_ + "-sf.cif", id_ + ".pdb"
    if os.path.exists(cif):
        symmetry = iotbx.pdb.input(file_name=pdb).crystal_symmetry()
        if symmetry is None or symmetry.unit_cell() is None or symmetry.space_group_info() is None:
            die("%s has no usable CRYST1 record (space group and cell)." % pdb)
        obs, flags, notes, root = arrays_from_sf_cif(cif, symmetry)
        source = "mtz_from_sf_cif"
    elif os.path.exists(mtz) and data_label:
        obs, flags, notes, root = arrays_from_mtz(mtz, data_label)
        source = "mtz_rebuilt"
    else:
        die("cannot rebuild %s: no %s, and no data array in %s." % (mtz, cif, mtz))

    generated = flags is None or flags.data().count(True) == 0
    if generated:
        random.seed(FREE_SEED)
        flex.set_random_seed(FREE_SEED)
        flags = obs.generate_r_free_flags(fraction=FREE_FRACTION, max_free=FREE_MAX,
                                          use_lattice_symmetry=True, format="cns")
    n_free, n_all = flags.data().count(True), flags.size()

    ds = obs.as_mtz_dataset(column_root_label=root)
    ds.add_miller_array(flags.customized_copy(data=flags.data().as_int()),
                        column_root_label="R-free-flags")
    if os.path.exists(mtz):
        keep_original(mtz, id_ + ".original.mtz")
    ds.mtz_object().write(mtz)

    record(id_, source, "%s was written from the deposited data: %s. %d reflections, columns %s,%s%s."
           % (mtz, "; ".join(notes), obs.size(), ",".join(ds.mtz_object().column_labels()[3:]),
              " test set: %d reflections (%.1f%%)" % (n_free, 100.0 * n_free / n_all),
              "" if generated else " (deposited)"))
    if generated:
        record(id_, "rfree_flags_generated",
               "The deposited data contain no R-free test set, so one was generated "
               "(%d reflections, %.1f%%; phenix.reflection_file_converter defaults: fraction "
               "%.2f, at most %d, lattice symmetry, random seed %d). The deposited model was "
               "refined against these reflections, so R-free is biased low; the pre-qFit R-free "
               "gate is not applied." % (n_free, 100.0 * n_free / n_all, FREE_FRACTION, FREE_MAX,
                                         FREE_SEED))


if __name__ == "__main__":
    if len(sys.argv) < 3 or sys.argv[1] not in ("model", "reflections"):
        die("usage: fix_inputs.py model|reflections ID [DATA_LABEL]")
    what, ident = sys.argv[1], sys.argv[2].lower()
    if what == "model":
        fix_model(ident)
    else:
        fix_reflections(ident, sys.argv[3] if len(sys.argv) > 3 else "")
