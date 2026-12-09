#!/bin/bash
# Copies the important files of every finished structure of a run into a clean dataset directory (the run directory keeps everything). 
# Which structures are finished comes from the status files, so no ID list is needed.
# Run it again at any time: files are overwritten with the current ones.
set -uo pipefail
REPO=$(cd "$(dirname "$0")" && pwd)
# shellcheck source=lib/state.sh
source "${REPO}/lib/state.sh"

usage() {
  cat >&2 <<EOF
Usage: $0 -r RUN_DIR -o OUT_DIR [-x]

  -r RUN_DIR  run directory
  -o OUT_DIR  dataset directory to create or update (OUT_DIR/<ID>/...)
  -x          leave out flagged structures (R-free rose by >= the limit in
              the final refinement); by default they are exported and marked
              in OUT_DIR/summary.tsv
EOF
  exit 1
}

RUN_DIR=""; OUT_DIR=""; SKIP_FLAGGED=false
while getopts "r:o:xh" opt; do
  case "${opt}" in
    r) RUN_DIR="${OPTARG}" ;;
    o) OUT_DIR="${OPTARG}" ;;
    x) SKIP_FLAGGED=true ;;
    *) usage ;;
  esac
done
[ -n "${RUN_DIR}" ] && [ -n "${OUT_DIR}" ] || usage
ids="${RUN_DIR}/run_info/ids.txt"
[ -f "${ids}" ] || { echo "Not a run directory (no run_info/ids.txt): ${RUN_DIR}" >&2; exit 1; }
RUN_DIR=$(cd "${RUN_DIR}" && pwd)
mkdir -p "${OUT_DIR}" || exit 1
OUT_DIR=$(cd "${OUT_DIR}" && pwd)
[ "${OUT_DIR}" != "${RUN_DIR}" ] || { echo "OUT_DIR must differ from RUN_DIR." >&2; exit 1; }

# How the run was made: config, versions of each launch, ID list.
mkdir -p "${OUT_DIR}/run_info"
cp "${RUN_DIR}/run_info/config.sh" "${RUN_DIR}/run_info/ids.txt" "${OUT_DIR}/run_info/"
for v in "${RUN_DIR}"/run_info/submissions/*/versions.txt; do
  [ -f "${v}" ] && cp "${v}" "${OUT_DIR}/run_info/versions_$(basename "$(dirname "${v}")").txt"
done

summary="${OUT_DIR}/summary.tsv"
printf 'id\tstate\tpre_rfree\tfinal_rfree\tchange\tfixes\tflagged_residues\tworse_than_input\tdistinct_alt_conf_residues\tattention\tmissing_files\n' > "${summary}"
n_done=0; n_flag=0; n_skip=0; n_missing=0

while IFS= read -r ID; do
  d="${RUN_DIR}/structures/${ID}"
  [ -f "${d}/status/post_qfit.done" ] || { n_skip=$((n_skip + 1)); continue; }
  id=$(echo "${ID}" | tr '[:upper:]' '[:lower:]')
  rf="${d}/${id}_rfree.txt"
  state=complete
  [ "$(marker_value "${rf}" verdict)" = flag ] && state=flagged
  if [ "${state}" = flagged ] && ${SKIP_FLAGGED}; then
    n_skip=$((n_skip + 1)); continue
  fi

  # Expected in every finished structure; a missing one is reported.
  required=(
    "${id}.pdb" "${id}.mtz"                                   # inputs
    "${id}.updated_refine_001.pdb" "${id}.updated_refine_001.mtz"
    "${id}.updated_refine_001.log"                            # pre-qFit refinement
    composite_omit_map.mtz                                    # qFit's input map
    multiconformer_model2.pdb qfit.log                        # qFit output and log
    "${id}_qFit.pdb" "${id}_qFit.mtz" "${id}_qFit.log"        # final refinement
    qFit_occupancy.params "${id}_rfree.txt"
  )
  # Only present for some structures: the input fixes (<id>.pdb and <id>.mtz
  # are then the fixed inputs). Not <id>-sf.cif: the deposited reflection
  # file, converted to <id>.mtz, which every refinement used; it can be
  # downloaded again from the PDB.
  # The assessment (assess_results.sh), if it was run.
  optional=("${id}.fa" "${id}_fixes.txt" "${id}_excluded_residues.txt"
            "${id}.original.pdb" "${id}.original.mtz"
            "${id}_assessment.tsv" "${id}_assessment.txt")

  out="${OUT_DIR}/${ID}"
  mkdir -p "${out}/logs"
  missing=()
  for f in "${required[@]}"; do
    if [ -f "${d}/${f}" ]; then cp -p "${d}/${f}" "${out}/"; else missing+=("${f}"); fi
  done
  for f in "${optional[@]}"; do
    [ -f "${d}/${f}" ] && cp -p "${d}/${f}" "${out}/"
  done
  # Ligand restraints from ready_set, needed to refine the models again.
  for f in "${d}"/*.ligands.cif; do
    [ -f "${f}" ] && cp -p "${f}" "${out}/"
  done
  # The pipeline's stage logs (commands, checks, R-free gate).
  for s in ${STAGES} assess; do
    [ -f "${d}/logs/${s}.log" ] && cp -p "${d}/logs/${s}.log" "${out}/logs/"
  done

  if [ ${#missing[@]} -gt 0 ]; then
    echo "  ${ID}: missing ${missing[*]}" >&2
    n_missing=$((n_missing + 1))
  fi
  fixes=""
  [ -f "${d}/${id}_fixes.txt" ] && fixes=$(cut -f1 "${d}/${id}_fixes.txt" | paste -sd, -)
  qa="${d}/${id}_assessment.txt"
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "${ID}" "${state}" \
    "$(marker_value "${rf}" pre_rfree)" "$(marker_value "${rf}" final_rfree)" \
    "$(marker_value "${rf}" change)" "${fixes}" \
    "$(marker_value "${qa}" flagged_residues)" "$(marker_value "${qa}" worse_than_input)" \
    "$(marker_value "${qa}" distinct_multiconf_residues)" "$(marker_value "${qa}" attention)" \
    "$(IFS=,; echo "${missing[*]:-}")" >> "${summary}"
  n_done=$((n_done + 1))
  [ "${state}" = flagged ] && n_flag=$((n_flag + 1))
done < "${ids}"

echo "Exported ${n_done} structures (${n_flag} flagged) to ${OUT_DIR}"
echo "Not exported: ${n_skip} (unfinished, rejected$(${SKIP_FLAGGED} && echo ", flagged"))"
[ ${n_missing} -eq 0 ] || echo "${n_missing} structures have missing files (see summary.tsv)."
echo "Summary: ${summary}"
