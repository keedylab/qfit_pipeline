#!/bin/bash
# Pipeline stage 3: final refinement with qfit_final_refine_xray.sh from the
# qFit fork (fixes for R-free flags, occupancy constraint groups, the cull loop). 
# Input: qFit's multiconformer_model2.pdb.
# Usage: post_qfit.sh CONFIG ID NPROC (run inside the structure directory)
# Outputs: <id>_qFit.{pdb,mtz,log}, <id>_rfree.txt
#
# Checks: the final refinement must use the same free set as the pre-qFit
# refinement (the fork fix for xray_data.r_free_flags.generate); a mismatch is
# an error. An R-free increase over the pre-qFit refinement is only flagged.

set -uo pipefail
CONFIG="$1"; ID="$2"; NPROC="$3"
# shellcheck source=/dev/null
source "${CONFIG}"
source "$(dirname "$0")/common.sh"
id=$(echo "${ID}" | tr '[:upper:]' '[:lower:]')

require_files "${id}.mtz" multiconformer_model2.pdb
# (and the assessment of the previous final model, if any)
rm -f "${id}_qFit.pdb" "${id}_qFit.mtz" "${id}_qFit.log" "${id}_rfree.txt" \
      "${id}_assessment.tsv" "${id}_assessment.txt"

# qfit_final_refine_xray.sh does not stop at failed steps, so its exit code
# alone is not enough: the output checks below catch what it misses.
run qfit_final_refine_xray.sh "${id}.mtz" multiconformer_model2.pdb
require_files "${id}_qFit.pdb" "${id}_qFit.mtz" "${id}_qFit.log"

pre_free=$(free_percent "${id}.updated_refine_001.log")
final_free=$(free_percent "${id}_qFit.log")
echo "free set: pre-qFit ${pre_free:-?} %, final ${final_free:-?} %"
if [ -z "${pre_free}" ] || [ -z "${final_free}" ]; then
  die "could not read the free-set percentage from the refinement logs."
fi
[ "${pre_free}" = "${final_free}" ] || \
  die "final refinement used a different free set (${final_free} %) from the pre-qFit refinement (${pre_free} %)."

# R-free check: final vs the pre-qFit refinement (same free set, checked above), not vs the start of the script's last 
# refinement round, with the same limit as the pre-qFit gate. Never stops the structure: 
# the result goes to <id>_rfree.txt, which status.sh reads.
limit="${RFREE_MAX_INCREASE:-0.025}"
pre_rfree=$(rfree_of "${id}.updated_refine_001.log" Final)
final_rfree=$(rfree_of "${id}_qFit.log" Final)
[ -n "${pre_rfree}" ] && [ -n "${final_rfree}" ] || \
  die "could not read the final R-free from the refinement logs."
change=$(rfree_change "${pre_rfree}" "${final_rfree}")
verdict=pass
rfree_rose "${pre_rfree}" "${final_rfree}" "${limit}" && verdict=flag
echo "R-free: pre-qFit ${pre_rfree}, final ${final_rfree}, change ${change}"
echo "R-free check: limit +${limit}: ${verdict}"
printf 'pre_rfree=%s\nfinal_rfree=%s\nchange=%s\nlimit=%s\nverdict=%s\n' \
  "${pre_rfree}" "${final_rfree}" "${change}" "${limit}" "${verdict}" > "${id}_rfree.txt"
