#!/bin/bash
# Checks the alternate conformers of every finished structure of a run
# (stages/assess_model.py): conformers without omit-map density, negative
# difference density, occupancy sums, and duplicate conformers (counted, not
# a problem: qFit makes them on purpose). It only reports:
# models are never changed. Run it after the run, or again at any time:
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
              about 10-30 s and one core)
  -f          assess again structures that already have an assessment

Writes <id>_assessment.tsv (one row per multi-conformer residue) and
<id>_assessment.txt (summary) in each structure directory, and
RUN_DIR/assessment.tsv (one row per structure).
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

# One row per assessed structure.
keys="multiconf_residues frac_multiconf distinct_multiconf_residues frac_distinct_multiconf mean_conformers max_conformers duplicate_residues flagged_residues weak_density no_density negative_difference occupancy_sum high_multiconf density_checked"
table="${RUN_DIR}/assessment.tsv"
{
  printf 'id'; for k in ${keys}; do printf '\t%s' "${k}"; done; printf '\n'
  while IFS= read -r ID; do
    a="${RUN_DIR}/structures/${ID}/$(echo "${ID}" | tr '[:upper:]' '[:lower:]')_assessment.txt"
    [ -f "${a}" ] || continue
    printf '%s' "${ID}"; for k in ${keys}; do printf '\t%s' "$(marker_value "${a}" "${k}")"; done; printf '\n'
  done < "${ids}"
} > "${table}"

n=$(($(wc -l < "${table}") - 1))
echo "Assessed structures: ${n}. Table: ${table}"
# Columns by name.
col() { awk -F'\t' -v k="$1" 'NR == 1 {for (i = 1; i <= NF; i++) if ($i == k) c = i; next} {print $1 "\t" $c}' "${table}"; }
high=$(col frac_distinct_multiconf | awk -F'\t' '$2 > 0.5 {printf "  %s: %.0f%%\n", $1, 100 * $2}')
[ -z "${high}" ] || printf 'More than half of the residues have distinct alternate conformers:\n%s\n' "${high}"
col density_checked | awk -F'\t' '$2 != "yes" {print "  " $1 ": density not checked (" $2 ")"}'
[ ${failed} -eq 0 ] || { echo "Some structures could not be assessed (FAILED above)." >&2; exit 1; }
