#!/bin/bash
# Pipeline stage 1: inputs, ready_set, pre-qFit refinement, composite omit map.
# Usage: pre_qfit.sh CONFIG ID NPROC (run inside the structure directory)
#
# Outputs: <id>.updated_refine_001.{pdb,log}, composite_omit_map.mtz.
# Rejects the structure (exit REJECT_EXIT, before the composite omit map) if
# the refinement raised R-free by >= RFREE_MAX_INCREASE (config).

set -uo pipefail
CONFIG="$1"; ID="$2"; NPROC="$3"
# shellcheck source=/dev/null
source "${CONFIG}"
source "$(dirname "$0")/common.sh"
id=$(echo "${ID}" | tr '[:upper:]' '[:lower:]')

refined="${id}.updated_refine_001.pdb"
refine_log="${id}.updated_refine_001.log"
# Remove this stage's outputs from an earlier attempt, so they cannot be
# mistaken for new ones.
rm -f "${id}.updated.pdb" "${refined}" "${refine_log}" "${id}.updated_refine_001.mtz" \
      composite_omit_map.mtz

# __ 1. INPUTS __
# Undo the input fixes of an earlier attempt, so that every attempt starts
# from the inputs as fetched and applies the same fixes again.
if [ -f "${id}.original.pdb" ]; then mv -f "${id}.original.pdb" "${id}.pdb"; fi
if [ -f "${id}.original.mtz" ]; then
  mv -f "${id}.original.mtz" "${id}.mtz"
elif grep -q '^mtz_from_sf_cif' "${id}_fixes.txt" 2>/dev/null; then
  rm -f "${id}.mtz"
fi
rm -f "${id}_fixes.txt" "${id}_excluded_residues.txt"

# Raw inputs never change, so they are only fetched or copied once.
# (phenix.fetch_pdb keeps <id>-sf.cif even when it cannot convert it.)
if [ ! -s "${id}.pdb" ] || { [ ! -s "${id}.mtz" ] && [ ! -s "${id}-sf.cif" ]; }; then
  if [ -n "${INPUT_DIR:-}" ]; then
    src=""
    for d in "${INPUT_DIR}/${ID}" "${INPUT_DIR}/${id}"; do
      if [ -s "${d}/${id}.mtz" ] || [ -s "${d}/${id}-sf.cif" ]; then src="${d}"; break; fi
    done
    [ -n "${src}" ] || die "no ${id}.mtz or ${id}-sf.cif under ${INPUT_DIR}/${ID} or ${INPUT_DIR}/${id}."
    for f in "${id}.pdb" "${id}.mtz" "${id}-sf.cif" "${id}.fa"; do
      [ -f "${src}/${f}" ] && run cp "${src}/${f}" .
    done
  else
    run phenix.fetch_pdb "${id}" action=all convert_to_mtz=True
  fi
fi
require_files "${id}.pdb"

# __ 2. INPUT FIXES __
# Known problems of deposited inputs (README, "Input fixes"). With
# FIX_INPUTS=true they are fixed by fix_inputs.py and recorded in
# <id>_fixes.txt; otherwise the stage stops and names the problem.
fix_py="$(dirname "$0")/fix_inputs.py"
input_problem() {
  [ "${FIX_INPUTS:-true}" = true ] || die "$1 (FIX_INPUTS=true would fix this)."
  echo "Input problem: $1. Fixing it."
}
# Placeholder residues without chemistry: Phenix cannot process them.
if grep -qE '^(ATOM  |HETATM).{11}(UNX|UNL)' "${id}.pdb"; then
  input_problem "${id}.pdb has UNX/UNL atoms (unknown atom/ion or ligand)"
  run phenix.python "${fix_py}" model "${id}"
fi
# Reflections: need a data array with sigmas and a real test set.
XRAY_LABEL=""; RFREE_LABEL=""; problem=""
if [ ! -s "${id}.mtz" ]; then
  problem="no ${id}.mtz (the conversion of ${id}-sf.cif failed)"
else
  detect_labels "${id}.mtz" || die "phenix.mtz.dump failed on ${id}.mtz."
  if [ -z "${XRAY_LABEL}" ]; then
    problem="no X-ray data label (with SIG column) found in ${id}.mtz"
  elif [ -z "${RFREE_LABEL}" ]; then
    problem="no R-free flags (FREE, R-free-flags, FreeR_flag) found in ${id}.mtz"
  elif flags_constant "${id}.mtz" "${RFREE_LABEL}"; then
    problem="the R-free flags in ${id}.mtz have a single value (no test set)"
  fi
fi
if [ -n "${problem}" ]; then
  input_problem "${problem}"
  run phenix.python "${fix_py}" reflections "${id}" "${XRAY_LABEL}"
fi
if [ -s "${id}_fixes.txt" ]; then
  echo "Input fixes ($(cut -f1 "${id}_fixes.txt" | paste -sd, -)) recorded in ${id}_fixes.txt."
fi
require_files "${id}.mtz"

# __ 3. LABELS __
detect_labels "${id}.mtz" || die "phenix.mtz.dump failed on ${id}.mtz."
[ -n "${XRAY_LABEL}" ] || die "no X-ray data label (with SIG column) found in ${id}.mtz."
[ -n "${RFREE_LABEL}" ] || die "no R-free flags (FREE, R-free-flags, FreeR_flag) found in ${id}.mtz."
echo "X-ray data label: ${XRAY_LABEL}"
echo "R-free label:     ${RFREE_LABEL}"

# __ 4. READY_SET __
run phenix.ready_set "${id}.pdb"
# ready_set writes no updated file when there is nothing to change. Copy the
# input so that every later file name is the same either way.
if [ ! -s "${id}.updated.pdb" ]; then
  echo "ready_set wrote no ${id}.updated.pdb; using ${id}.pdb unchanged."
  run cp "${id}.pdb" "${id}.updated.pdb"
fi
ligand_cif=$(ls ./*.ligands.cif 2>/dev/null | head -n 1)

# __ 5. PRE-QFIT REFINEMENT __
cmd=(
  phenix.refine
  "${id}.updated.pdb"
  "${id}.mtz"
  "refinement.refine.strategy=individual_sites+individual_adp+occupancies"
  "refinement.main.nqh_flips=true"
  "refinement.main.nproc=${NPROC}"
  "hydrogens.refine=riding"
  "refinement.main.number_of_macro_cycles=${PRE_MACRO_CYCLES}"
  "refinement.input.xray_data.labels=${XRAY_LABEL}"
  "refinement.input.xray_data.r_free_flags.label=${RFREE_LABEL}"
  "data_manager.miller_array.labels.name=${XRAY_LABEL}"
  "data_manager.miller_array.labels.name=${RFREE_LABEL}"
  "refinement.output.write_def_file=false"
  "refinement.output.write_eff_file=false"
  "refinement.output.write_geo_file=false"
  "overwrite=true"
)
if [ "${OPTIMIZE_WEIGHTS}" = true ]; then
  cmd+=("refinement.target_weights.optimize_xyz_weight=true"
        "refinement.target_weights.optimize_adp_weight=true")
fi
[ -n "${ligand_cif}" ] && cmd+=("${ligand_cif}")
run "${cmd[@]}"
require_files "${refined}" "${refine_log}"
grep -E "^(Start|Final) R-work" "${refine_log}" | tail -n 2
echo "free set: $(free_percent "${refine_log}") %"

# __ 6. R-FREE GATE __
# As in RINFAIRE: remove structures whose R-free rose by >= RFREE_MAX_INCREASE during re-refinement. 
# Start and Final are on the same free set.
# Not applied to a test set generated here: the deposited model was refined
# against those reflections, so its R-free is biased low and rises during any
# re-refinement (median +0.017 on 7 such structures, vs -0.001 for deposited sets).
limit="${RFREE_MAX_INCREASE:-0.025}"
start_rfree=$(rfree_of "${refine_log}" Start)
pre_rfree=$(rfree_of "${refine_log}" Final)
[ -n "${start_rfree}" ] && [ -n "${pre_rfree}" ] || \
  die "could not read the start and final R-free from ${refine_log}."
gate_info="input model ${start_rfree}, refined ${pre_rfree}, change $(rfree_change "${start_rfree}" "${pre_rfree}"), limit +${limit}"
if grep -q '^rfree_flags_generated' "${id}_fixes.txt" 2>/dev/null; then
  echo "R-free gate: not applied (test set generated by the pipeline): ${gate_info}"
else
  echo "R-free gate: ${gate_info}"
  if rfree_rose "${start_rfree}" "${pre_rfree}" "${limit}"; then
    if [ "${PRE_RFREE_GATE:-true}" = true ]; then
      reject "pre-qFit refinement raised R-free from ${start_rfree} to ${pre_rfree} (limit +${limit}); baseline not reproduced."
    fi
    echo "WARNING: R-free rose by at least ${limit}; continuing (PRE_RFREE_GATE=${PRE_RFREE_GATE:-true})."
  fi
fi

# __ 7. COMPOSITE OMIT MAP __
run phenix.composite_omit_map "${refined}" "${id}.mtz" \
  "r_free_flags.label=${RFREE_LABEL}" "input.xray_data.labels=${XRAY_LABEL}" \
  "use_experimental_phases=False" "nproc=${NPROC}"
require_files composite_omit_map.mtz
