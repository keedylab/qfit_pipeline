#!/bin/bash
# Checks every finished structure's final model residue by residue
# (stages/assess_model.py): side chains qFit moved out of density that its
# input fitted, alternate conformers without density or with negative
# difference density, occupancy sums; duplicate conformers are counted. It
# only reports: models are never changed. Run it after the run, or again at any time:
# structures already assessed are skipped unless their final model is newer.
set -uo pipefail
REPO=$(cd "$(dirname "$0")" && pwd)
# shellcheck source=lib/state.sh
source "${REPO}/lib/state.sh"

usage() {
  cat >&2 <<EOF
Usage: $0 -r RUN_DIR [-j JOBS] [-f]

  -r RUN_DIR  run directory
  -j JOBS     structures to assess at the same time (default 1; each takes
              about 5-30 s and one core)
  -f          assess again structures that already have an assessment

Writes, in RUN_DIR:
  assessment_flagged.tsv  every residue that needs attention, with the reason
  assessment.tsv          one row per structure (attention: structure-level reasons)
and in each structure directory <id>_assessment.tsv (one row per residue)
and <id>_assessment.txt (summary). On a cluster, run it on a compute node
rather than the login node.
EOF
  exit 1
}

RUN_DIR=""; JOBS=1; FORCE=false
while getopts "r:j:fh" opt; do
  case "${opt}" in
    r) RUN_DIR="${OPTARG}" ;;
    j) JOBS="${OPTARG}" ;;
    f) FORCE=true ;;
    *) usage ;;
  esac
done
[ -n "${RUN_DIR}" ] || usage
[[ "${JOBS}" =~ ^[1-9][0-9]*$ ]] || usage
ids="${RUN_DIR}/run_info/ids.txt"
[ -f "${ids}" ] || { echo "Not a run directory (no run_info/ids.txt): ${RUN_DIR}" >&2; exit 1; }
RUN_DIR=$(cd "${RUN_DIR}" && pwd)
# The run's own container and binds.
# shellcheck source=/dev/null
source "${RUN_DIR}/run_info/config.sh"
if [ -n "${CONTAINER}" ]; then
  command -v apptainer >/dev/null 2>&1 || { echo "apptainer not found (CONTAINER is set in the run's config)." >&2; exit 1; }
fi

# Structures to assess: finished, and not assessed since their final model.
todo=()
while IFS= read -r ID; do
  d="${RUN_DIR}/structures/${ID}"
  id=$(echo "${ID}" | tr '[:upper:]' '[:lower:]')
  [ -f "${d}/status/post_qfit.done" ] || continue
  if ! ${FORCE} && [ "${d}/${id}_assessment.txt" -nt "${d}/${id}_qFit.pdb" ]; then
    continue
  fi
  todo+=("${ID}")
done < "${ids}"

# assess_one ID: runs assess_model.py in the structure directory; output in logs/assess.log.
assess_one() {
  local ID="$1" d id cmd
  d="${RUN_DIR}/structures/${ID}"
  id=$(echo "${ID}" | tr '[:upper:]' '[:lower:]')
  rm -f "${d}/${id}_assessment.tsv" "${d}/${id}_assessment.txt"
  cmd=(phenix.python "${REPO}/stages/assess_model.py" "${id}")
  [ -n "${CONTAINER}" ] && cmd=(apptainer exec --bind "${APPTAINER_BINDS}" "${CONTAINER}" "${cmd[@]}")
  mkdir -p "${d}/logs"
  if ( cd "${d}" && "${cmd[@]}" ) > "${d}/logs/assess.log" 2>&1 && [ -s "${d}/${id}_assessment.txt" ]; then
    echo "  ${ID}: $(tail -n 1 "${d}/logs/assess.log")"
  else
    echo "  ${ID}: FAILED: $(grep -m1 '^ERROR' "${d}/logs/assess.log" || tail -n 1 "${d}/logs/assess.log") | ${d}/logs/assess.log" >&2
    return 1
  fi
}
export -f assess_one
export RUN_DIR REPO CONTAINER APPTAINER_BINDS

echo "Assessing ${#todo[@]} structures (${JOBS} at a time)."
failed=0
if [ ${#todo[@]} -gt 0 ]; then
  printf '%s\n' "${todo[@]}" | xargs -P "${JOBS}" -I{} bash -c 'assess_one "$1"' _ {} || failed=1
fi

# One row per assessed structure, and one list of every flagged residue.
keys="attention flagged_residues worse_than_input frac_worse_than_input occupancy_sum worse_in_place weak_before_qfit rebuilt_from_truncated weak_alt_density negative_difference fit_before_qfit residues multiconf_residues distinct_multiconf_residues frac_distinct_multiconf duplicate_residues max_conformers resolution density_checked compared_with_input"
table="${RUN_DIR}/assessment.tsv"
flagged="${RUN_DIR}/assessment_flagged.tsv"
{
  printf 'id\trfree_check'; for k in ${keys}; do printf '\t%s' "${k}"; done; printf '\n'
  while IFS= read -r ID; do
    id=$(echo "${ID}" | tr '[:upper:]' '[:lower:]')
    a="${RUN_DIR}/structures/${ID}/${id}_assessment.txt"
    [ -f "${a}" ] || continue
    printf '%s\t%s' "${ID}" "$(marker_value "${RUN_DIR}/structures/${ID}/${id}_rfree.txt" verdict)"
    for k in ${keys}; do printf '\t%s' "$(marker_value "${a}" "${k}")"; done; printf '\n'
  done < "${ids}"
} > "${table}"
{
  printf 'id\tchain\tresidue\tresname\tissues\treason\n'
  while IFS= read -r ID; do
    t="${RUN_DIR}/structures/${ID}/$(echo "${ID}" | tr '[:upper:]' '[:lower:]')_assessment.tsv"
    [ -f "${t}" ] || continue
    awk -F'\t' -v id="${ID}" 'NR > 1 && $4 != "" {print id "\t" $1 "\t" $2 "\t" $3 "\t" $4 "\t" $5}' "${t}"
  done < "${ids}"
} > "${flagged}"

# Report: what needs attention, and why.
col() { awk -F'\t' -v k="$1" 'NR == 1 {for (i = 1; i <= NF; i++) if ($i == k) c = i; next} {print $1 "\t" $c}' "${table}"; }
n=$(($(wc -l < "${table}") - 1))
n_res=$(($(wc -l < "${flagged}") - 1))
n_str=$(awk -F'\t' 'NR > 1 {print $1}' "${flagged}" | sort -u | wc -l | tr -d ' ')
echo
echo "Assessed structures: ${n}"
echo "Residues that need attention: ${n_res} in ${n_str} structures (each with its reason): ${flagged}"
awk -F'\t' 'NR > 1 {split($5, a, ","); for (i in a) c[a[i]]++} END {for (k in c) printf "  %-20s %d\n", k, c[k]}' "${flagged}" | sort
att=$(paste <(col attention) <(col rfree_check | cut -f2) | awk -F'\t' '{r = $2; if ($3 == "flag") r = (r ? r "; " : "") "R-free rose in the final refinement"; if (r) print "  " $1 ": " r}')
if [ -n "${att}" ]; then
  echo "Structures that need attention:"
  echo "${att}"
fi
col density_checked | awk -F'\t' '$2 != "yes" {print "  " $1 ": density not checked (" $2 ")"}'
col compared_with_input | awk -F'\t' '$2 != "yes" {print "  " $1 ": not compared with qFit'"'"'s input (" $2 ")"}'
echo "Per structure: ${table}; per residue: structures/<ID>/<id>_assessment.tsv"
[ ${failed} -eq 0 ] || { echo "Some structures could not be assessed (FAILED above)." >&2; exit 1; }
