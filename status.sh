#!/bin/bash
# Shows where each structure of a run is: finished, running, or which stage
# failed and why. Reads only the status files, so it works at any time.
set -uo pipefail
REPO=$(cd "$(dirname "$0")" && pwd)
# shellcheck source=lib/state.sh
source "${REPO}/lib/state.sh"

usage() {
  cat >&2 <<EOF
Usage: $0 -r RUN_DIR [-l STATE | -t]

  -r RUN_DIR  run directory
  -l STATE    only print the IDs in STATE (complete, flagged, rejected,
              running, failed, interrupted, pending), one per line
  -t          print a tab-separated table for other programs (one header
              line; columns: id state stage detail pre_rfree final_rfree
              rfree_change rfree_limit fixes qa_flagged qa_attention reason
              log, empty when not applicable)

  complete  all stages done; DETAIL shows the final R-free change vs the
            pre-qFit refinement
  flagged   all stages done, but the final R-free rose by at least
            RFREE_MAX_INCREASE (config); inspect before using the model
  rejected  stopped by the pre-qFit R-free gate (PRE_RFREE_GATE); not retried

  Structures whose inputs were fixed end with "| fixes: ..." (<id>_fixes.txt).
  -l fixed lists them, whatever their state.
  Structures checked by assess_results.sh end with "| qa: ...": residues that
  need attention (listed with reasons in RUN_DIR/assessment_flagged.tsv) and
  structure-level reasons, if any.
EOF
  exit 1
}

RUN_DIR=""; LIST=""; TABLE=false
while getopts "r:l:th" opt; do
  case "${opt}" in
    r) RUN_DIR="${OPTARG}" ;;
    l) LIST="${OPTARG}" ;;
    t) TABLE=true ;;
    *) usage ;;
  esac
done
[ -n "${RUN_DIR}" ] || usage
ids="${RUN_DIR}/run_info/ids.txt"
[ -f "${ids}" ] || { echo "Not a run directory (no run_info/ids.txt): ${RUN_DIR}" >&2; exit 1; }

# One line per structure: ID, overall state, stage, detail, then the -t
# columns. (A function, not
# inline in $(...): bash 3.2 cannot parse `case` inside command substitution.)
build_rows() {
  local id d overall where detail s st rf fx qa
  local pre fin chg lim fixes qn qatt reason log
  while IFS= read -r id; do
    d="${RUN_DIR}/structures/${id}"
    overall=complete; where="-"; detail=""
    pre=""; fin=""; chg=""; lim=""; fixes=""; qn=""; qatt=""; reason=""; log=""
    rf=$(ls "${d}"/*_rfree.txt 2>/dev/null | head -n 1)
    if [ -n "${rf}" ]; then
      pre=$(marker_value "${rf}" pre_rfree); fin=$(marker_value "${rf}" final_rfree)
      chg=$(marker_value "${rf}" change); lim=$(marker_value "${rf}" limit)
      detail="R-free $(marker_value "${rf}" pre_rfree) -> $(marker_value "${rf}" final_rfree) ($(marker_value "${rf}" change), limit +$(marker_value "${rf}" limit))"
      [ "$(marker_value "${rf}" verdict)" = flag ] && overall=flagged
    fi
    for s in ${STAGES}; do
      st=$(stage_state "${d}" "${s}")
      [ "${st}" = done ] && continue
      overall="${st}"; where="${s}"
      detail=""; pre=""; fin=""; chg=""; lim=""
      case "${st}" in
        rejected)
          reason=$(marker_value "${d}/status/${s}.rejected" reason); log="${d}/logs/${s}.log"
          detail="$(marker_value "${d}/status/${s}.rejected" reason) | ${d}/logs/${s}.log" ;;
        failed)
          reason="$(marker_value "${d}/status/${s}.failed" reason); $(grep -m1 '^ERROR:' "${d}/logs/${s}.log" 2>/dev/null | cut -c1-200)"
          reason="${reason%; }"; log="${d}/logs/${s}.log"
          detail="$(marker_value "${d}/status/${s}.failed" reason); $(grep -m1 '^ERROR:' "${d}/logs/${s}.log" 2>/dev/null | cut -c1-100)"
          detail="${detail%; } | ${d}/logs/${s}.log" ;;
        running)
          reason="since $(marker_value "${d}/status/${s}.running" start) (job $(marker_value "${d}/status/${s}.running" job))"
          log="${d}/logs/${s}.log"
          detail="since $(marker_value "${d}/status/${s}.running" start) (job $(marker_value "${d}/status/${s}.running" job))" ;;
        interrupted)
          reason="job $(marker_value "${d}/status/${s}.running" job) ended without a status (killed, timed out or out of memory?)"
          log="${d}/logs/${s}.log"
          detail="job $(marker_value "${d}/status/${s}.running" job) ended without a status (killed, timed out or out of memory?) | ${d}/logs/${s}.log" ;;
      esac
      break
    done
    fx=$(ls "${d}"/*_fixes.txt 2>/dev/null | head -n 1)
    if [ -n "${fx}" ]; then
      fixes=$(cut -f1 "${fx}" | paste -sd, -)
      detail="${detail:+${detail} }| fixes: ${fixes}"
    fi
    qa=$(ls "${d}"/*_assessment.txt 2>/dev/null | head -n 1)
    if [ -n "${qa}" ]; then
      qn=$(marker_value "${qa}" flagged_residues); qatt=$(marker_value "${qa}" attention)
      detail="${detail:+${detail} }| qa: $(marker_value "${qa}" flagged_residues) residues flagged"
      [ -n "$(marker_value "${qa}" attention)" ] && detail="${detail}; $(marker_value "${qa}" attention)"
    fi
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "${id}" "${overall}" "${where}" "${detail}" \
      "${pre}" "${fin}" "${chg}" "${lim}" "${fixes}" "${qn}" "${qatt}" "${reason//$'\t'/ }" "${log}"
  done < "${ids}"
}
rows=$(build_rows)

if ${TABLE}; then
  printf 'id\tstate\tstage\tdetail\tpre_rfree\tfinal_rfree\trfree_change\trfree_limit\tfixes\tqa_flagged\tqa_attention\treason\tlog\n'
  [ -n "${rows}" ] && echo "${rows}"
  exit 0
elif [ "${LIST}" = fixed ]; then
  awk -F'\t' '$4 ~ /\| fixes: / {print $1}' <<< "${rows}"
  exit 0
elif [ -n "${LIST}" ]; then
  awk -F'\t' -v s="${LIST}" '$2 == s {print $1}' <<< "${rows}"
  exit 0
fi

{
  printf 'ID\tSTATE\tSTAGE\tDETAIL\n'
  echo "${rows}"
} | awk -F'\t' '{ printf "%-10s %-12s %-10s %s\n", $1, $2, $3, $4 }'
echo
awk -F'\t' '{ n[$2]++ } END { for (s in n) printf "%s: %d  ", s, n[s]; print "" }' <<< "${rows}"
