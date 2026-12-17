#!/bin/bash
# Tests the pipeline logic with stub versions of Phenix, qFit, apptainer,
# sbatch and squeue, so it runs anywhere in seconds. Nothing scientific is
# tested here: the stubs only write the files the real tools would.
# Usage: tests/run_tests.sh
set -uo pipefail
REPO=$(cd "$(dirname "$0")/.." && pwd)
T=$(mktemp -d "${TMPDIR:-/tmp}/qfit_pipeline_test.XXXXXX")
# KEEP=1 tests/run_tests.sh keeps the test directory for debugging.
trap 'if [ -n "${KEEP:-}" ]; then echo "Kept ${T}"; else rm -rf "${T}"; fi' EXIT
PASS=0; FAIL=0

check() {  # check DESCRIPTION COMMAND...
  if "${@:2}" >/dev/null 2>&1; then PASS=$((PASS + 1)); echo "  ok   $1"
  else FAIL=$((FAIL + 1)); echo "  FAIL $1"; fi
}
contains() { grep -q -- "$2" "$1"; }

#______________________________ STUBS ______________________________
B="${T}/bin"; mkdir -p "${B}" "${T}/py/qfit"
touch "${T}/py/qfit/__init__.py" "${T}/py/qfit/solvers.py"
stub() { printf '#!/bin/bash\n%s\n' "$2" > "${B}/$1"; chmod +x "${B}/$1"; }
here='id=$(basename "$PWD" | tr A-Z a-z)'

# An .mtz containing "mtz-noflags" has R-free flags that are all 1 (no test set).
stub phenix.mtz.dump 'lo=0; [ "$(cat "$1")" = mtz-noflags ] && lo=1
printf "%s\n" "    label  #valid  %valid  min  max type" \
  "    FOBS     100 100.00%  1 2 F: amplitude" "    SIGFOBS  100 100.00%  1 2 Q: standard deviation" \
  "    R-free-flags-1 100 100.00% 0 19 I: integer" "    R-free-flags 100 100.00% $lo 1 I: integer"'
# fix_inputs.py: the model fix is plain Python and runs for real; the
# reflection fix (iotbx) is imitated.
stub phenix.python 'case "$2" in
  model) exec python3 "$@" ;;
  reflections) id=$3; src=mtz_rebuilt; [ -f $id-sf.cif ] && src=mtz_from_sf_cif
    [ -f $id.mtz ] && [ ! -f $id.original.mtz ] && cp $id.mtz $id.original.mtz
    printf "%s\tstub\n" $src >> ${id}_fixes.txt
    if [ "$(cat $id.original.mtz 2>/dev/null)" = mtz-noflags ] || [ "$(cat $id-sf.cif 2>/dev/null)" = cif-noflags ]; then
      printf "rfree_flags_generated\tstub\n" >> ${id}_fixes.txt; fi
    echo mtz > $id.mtz ;;
  *) exec python3 "$@" ;; esac'
stub phenix.fetch_pdb 'echo "fetch should not be called" >&2; exit 1'
# No updated file for 2XYZ, to test the ready_set fallback.
stub phenix.ready_set "${here}"'; [ "$id" = 2xyz ] || cp "$1" "${1%.pdb}.updated.pdb"'
stub phenix.refine 'printf "%s\n" "$@" > refine_args.txt
b=$(basename "$1" .pdb)_refine_001; cp "$1" $b.pdb; echo mtz > $b.mtz
id=$(basename "$PWD" | tr A-Z a-z); f=0.2200; [ "$id" = "${STUB_PRE_BAD:-}" ] && f=0.2550
printf "|--(resolution: 1.5 - 30 A, n_refl.=20000 (all), 5.00  %% free)--|\nStart R-work = 0.2000, R-free = 0.2300\nFinal R-work = 0.1900, R-free = $f\n" > $b.log'
stub phenix.composite_omit_map 'echo map > composite_omit_map.mtz'
stub qfit_protein "${here}"'; printf "%s\n" "$@" > qfit_args.txt
[ "$id" = "${STUB_FAIL_QFIT:-}" ] && { echo "qfit crashed" >&2; exit ${STUB_QFIT_RC:-3}; }
echo "qfit log" > qfit.log
# Residue 1: conformer B is an exact copy of C (kept as qFit wrote it).
printf "%s\n" \
"ATOM      1  CA ALEU A   1       1.000   2.000   3.000  0.34 20.00           C" \
"ATOM      2  CA BLEU A   1       1.500   2.000   3.000  0.21 20.00           C" \
"ATOM      3  CA CLEU A   1       1.500   2.000   3.000  0.45 20.00           C" END > multiconformer_model2.pdb'
stub qfit_final_refine_xray.sh 'n=${1%.mtz}; echo final > ${n}_qFit.pdb; echo mtz > ${n}_qFit.mtz; echo params > qFit_occupancy.params
f=0.2250; [ "$n" = "${STUB_POST_BAD:-}" ] && f=0.2450
printf "|--(resolution: 1.5 - 30 A, n_refl.=20000 (all), ${STUB_FINAL_FREE:-5.00}  %% free)--|\nStart R-work = 0.21, R-free = 0.2400\nFinal R-work = 0.18, R-free = $f\n" > ${n}_qFit.log'
for c in create_restraints_file.py redistribute_cull_low_occupancies remove_duplicates; do stub "$c" 'exit 0'; done
stub sbatch 'n=$(cat '"${T}"'/sbatch_n 2>/dev/null || echo 100); n=$((n + 1)); echo $n > '"${T}"'/sbatch_n
printf "%s\n" "$@" > '"${T}"'/sbatch_$n.args; echo "$n;cluster1"'
# squeue -j JOB: alive if JOB is STUB_ALIVE_JOB. squeue -u USER: prints STUB_QUEUE ("job_task STATE" lines).
stub squeue 'case "$*" in
  *" -u "*) [ -n "${STUB_QUEUE:-}" ] && printf "%s\n" "${STUB_QUEUE}" ;;
  *"${STUB_ALIVE_JOB:-none}"*) echo "  $STUB_ALIVE_JOB R" ;; esac'
stub scancel 'printf "%s\n" "$@" > '"${T}"'/scancel.args'
# apptainer exec --bind BINDS IMAGE CMD...  ->  run CMD natively
stub apptainer 'case "$1" in
  exec) echo "$@" >> '"${T}"'/apptainer_calls; shift 4; exec "$@" ;;
  inspect) echo "qfit.commit abc1234" ;; esac'
export PATH="${B}:${PATH}" PYTHONPATH="${T}/py" PHENIX=/stub/phenix

# Inputs, laid out like test_data/
for id in 1abc 2xyz; do
  ID=$(echo ${id} | tr a-z A-Z); mkdir -p "${T}/inputs/${ID}"
  echo "ATOM" > "${T}/inputs/${ID}/${id}.pdb"; echo "mtz" > "${T}/inputs/${ID}/${id}.mtz"
done
cfg() {  # cfg FILE [CONTAINER]
  sed -e "s|^CONTAINER=.*|CONTAINER=\"${2:-}\"|" -e "s|^INPUT_DIR=.*|INPUT_DIR=\"${T}/inputs\"|" \
      -e 's|^QFIT_CPUS=.*|QFIT_CPUS=3|' \
      -e 's|^APPTAINER_BINDS=.*|APPTAINER_BINDS="/data,/scratch"|' "${REPO}/config.sh" > "$1"
}
cfg "${T}/config.sh"
# IDs with blank lines, CRLF, lower case, a duplicate, a comment, no final newline
printf '1abc\r\n\n  # comment\n2XYZ\n1ABC\n2xyz' > "${T}/ids.txt"

#______________________________ TESTS ______________________________
echo "1. Local run, one structure's qFit fails"
R="${T}/run1"
STUB_FAIL_QFIT=2xyz bash "${REPO}/run_local.sh" -r "${R}" -c "${T}/config.sh" "${T}/ids.txt" > "${T}/out1" 2>&1
check "IDs normalized (1ABC, 2XYZ)" test "$(cat "${R}/run_info/ids.txt" | tr '\n' ,)" = "1ABC,2XYZ,"
check "config frozen in run" cmp -s "${T}/config.sh" "${R}/run_info/config.sh"
check "versions recorded" contains "${R}"/run_info/submissions/*/versions.txt "pipeline commit"
for s in pre_qfit qfit post_qfit; do check "1ABC ${s} done" test -f "${R}/structures/1ABC/status/${s}.done"; done
check "1ABC final model" test -s "${R}/structures/1ABC/1abc_qFit.pdb"
check "pre-qFit refine got R-free-flags (not -1)" contains "${R}/structures/1ABC/refine_args.txt" "r_free_flags.label=R-free-flags$"
check "weight optimization on by default" bash -c "grep -q 'optimize_xyz_weight=true' '${R}/structures/1ABC/refine_args.txt' && grep -q 'optimize_adp_weight=true' '${R}/structures/1ABC/refine_args.txt'"
check "qFit used QFIT_CPUS=3" contains "${R}/structures/1ABC/qfit_args.txt" "^3$"
check "post_qfit log compares final R-free with pre-qFit" contains "${R}/structures/1ABC/logs/post_qfit.log" "R-free: pre-qFit 0.2200, final 0.2250, change +0.0050"
check "qFit got --scale-rmask from config" contains "${R}/structures/1ABC/qfit_args.txt" "^--scale-rmask$"
check "qFit output passed to final refinement unchanged (copies kept)" contains "${R}/structures/1ABC/multiconformer_model2.pdb" " CA BLEU A   1       1.500   2.000   3.000  0.21"
check "raw inputs not modified before refinement" test "$(cat "${R}/structures/1ABC/1abc.pdb")" = "ATOM"
check "2XYZ ready_set fallback copied the model" test -s "${R}/structures/2XYZ/2xyz.updated_refine_001.pdb"
check "2XYZ qfit failed marker" test -f "${R}/structures/2XYZ/status/qfit.failed"
check "2XYZ post_qfit not run" test ! -e "${R}/structures/2XYZ/status/post_qfit.done"
check "failed marker has exit code 3" contains "${R}/structures/2XYZ/status/qfit.failed" "exit_code=3"
bash "${REPO}/status.sh" -r "${R}" > "${T}/status1"
check "status: 1ABC complete" contains "${T}/status1" "^1ABC  *complete"
check "status: 2XYZ failed at qfit with log" contains "${T}/status1" "^2XYZ  *failed  *qfit .*command failed with exit code 3.*logs/qfit.log"
check "status -l failed lists 2XYZ" test "$(bash "${REPO}/status.sh" -r "${R}" -l failed)" = "2XYZ"

echo "2. Rerun the same command: only 2XYZ, pre_qfit skipped"
bash "${REPO}/run_local.sh" -r "${R}" "${T}/ids.txt" > "${T}/out2" 2>&1
check "only 2XYZ to run" contains "${T}/out2" "Structures: 1 to run"
check "2XYZ pre_qfit skipped" contains "${T}/out2" "2XYZ pre_qfit: already done"
check "2XYZ now complete" test -f "${R}/structures/2XYZ/status/post_qfit.done"
check "previous qfit log kept" bash -c "ls '${R}'/structures/2XYZ/logs/previous/qfit.*.log"
check "old failed marker removed" test ! -e "${R}/structures/2XYZ/status/qfit.failed"
check "status: all complete" contains <(bash "${REPO}/status.sh" -r "${R}") "complete: 2"
check "different -c on existing run refused" bash -c "! bash '${REPO}/run_local.sh' -r '${R}' -c '${REPO}/config.sh' '${T}/ids.txt'"

echo "3. Final refinement on a different free set"
R="${T}/run3"
STUB_FINAL_FREE=9.07 bash "${REPO}/run_local.sh" -r "${R}" -c "${T}/config.sh" "${T}/ids.txt" > "${T}/out3" 2>&1
check "post_qfit failed" test -f "${R}/structures/1ABC/status/post_qfit.failed"
check "reason in log" contains "${R}/structures/1ABC/logs/post_qfit.log" "different free set (9.07 %) from the pre-qFit refinement (5.00 %)"

echo "4. Rerunning a stage invalidates later stages"
R="${T}/run1"
rm "${R}/structures/1ABC/status/qfit.done"
bash "${REPO}/lib/run_stage.sh" "${R}" qfit 1ABC > /dev/null 2>&1
check "qfit done again" test -f "${R}/structures/1ABC/status/qfit.done"
check "post_qfit.done removed" test ! -e "${R}/structures/1ABC/status/post_qfit.done"
check "status: 1ABC pending at post_qfit" contains <(bash "${REPO}/status.sh" -r "${R}") "^1ABC  *pending  *post_qfit"

echo "5. Interrupted and running stages"
printf 'host=%s\npid=999999\njob=\nstart=x\n' "$(hostname)" > "${R}/structures/1ABC/status/post_qfit.running"
check "dead local pid -> interrupted" contains <(bash "${REPO}/status.sh" -r "${R}") "^1ABC  *interrupted"
printf 'host=node1\npid=1\njob=555_1\nstart=x\n' > "${R}/structures/1ABC/status/post_qfit.running"
check "job gone from squeue -> interrupted" contains <(bash "${REPO}/status.sh" -r "${R}") "^1ABC  *interrupted"
check "job in squeue -> running" contains <(STUB_ALIVE_JOB=555_1 bash "${REPO}/status.sh" -r "${R}") "^1ABC  *running"
STUB_ALIVE_JOB=555_1 bash "${REPO}/run_local.sh" -r "${R}" "${T}/ids.txt" > "${T}/out5" 2>&1
check "running structure not relaunched" contains "${T}/out5" "Skipping 1ABC: post_qfit is still running"
bash "${REPO}/run_local.sh" -r "${R}" "${T}/ids.txt" > "${T}/out5b" 2>&1
check "interrupted structure relaunched and finished" test -f "${R}/structures/1ABC/status/post_qfit.done"

echo "6. SLURM submission (stub sbatch) and array tasks"
R="${T}/run6"; rm -f "${T}"/sbatch_*
bash "${REPO}/submit_slurm.sh" -r "${R}" -c "${T}/config.sh" "${T}/ids.txt" > "${T}/out6" 2>&1
check "three arrays submitted" test "$(ls "${T}"/sbatch_*.args | wc -l | tr -d ' ')" = 3
check "pre array 1-2%100, 1 cpu" bash -c "grep -q -- '--array=1-2%100' '${T}/sbatch_101.args' && grep -q -- '--cpus-per-task=1' '${T}/sbatch_101.args'"
check "qfit after pre (aftercorr:101)" contains "${T}/sbatch_102.args" "^--dependency=aftercorr:101$"
check "post after qfit (aftercorr:102)" contains "${T}/sbatch_103.args" "^--dependency=aftercorr:102$"
check "qfit array 3 cpus, 18G" bash -c "grep -q -- '--cpus-per-task=3' '${T}/sbatch_102.args' && grep -q -- '--mem=18G' '${T}/sbatch_102.args'"
check "job ids recorded without cluster suffix" contains "${R}"/run_info/submissions/*/jobs.txt "^qfit=102$"
ids_file=$(ls "${R}"/run_info/submissions/*/ids.txt)
for s in pre_qfit qfit post_qfit; do
  for i in 1 2; do
    QFIT_PIPELINE_REPO="${REPO}" SLURM_ARRAY_JOB_ID=7 SLURM_ARRAY_TASK_ID=$i SLURM_CPUS_PER_TASK=2 \
      bash "${REPO}/lib/slurm_task.sh" "${s}" "${R}" "${ids_file}" > /dev/null 2>&1
  done
done
check "array tasks completed both structures" contains <(bash "${REPO}/status.sh" -r "${R}") "complete: 2"
check "SLURM cores override config (2)" contains "${R}/structures/2XYZ/qfit_args.txt" "^2$"
check "job recorded in done marker" contains "${R}/structures/2XYZ/status/qfit.done" "job=7_2"
bash "${REPO}/submit_slurm.sh" -r "${R}" "${T}/ids.txt" > "${T}/out6b" 2>&1
check "resubmitting a finished run submits nothing" contains "${T}/out6b" "Nothing to submit"
# Queued jobs of an earlier launch: a new run submitted as jobs 104-106 that has not started.
R="${T}/run6q"
bash "${REPO}/submit_slurm.sh" -r "${R}" -c "${T}/config.sh" "${T}/ids.txt" > /dev/null 2>&1
rm -f "${T}/scancel.args"
STUB_QUEUE=$'106_1 PENDING' bash "${REPO}/submit_slurm.sh" -r "${R}" -n "${T}/ids.txt" > "${T}/out6n" 2>&1
check "dry run: shows the take-over, cancels nothing" bash -c "grep -q 'Taking over 1 queued tasks' '${T}/out6n' && grep -q 'Dry run: would cancel' '${T}/out6n' && [ ! -e '${T}/scancel.args' ]"
STUB_QUEUE=$'105_1 PENDING\n106_[1-2%100] PENDING\n999_1 PENDING' \
  bash "${REPO}/run_local.sh" -r "${R}" "${T}/ids.txt" > "${T}/out6l" 2>&1
check "run_local: queued structures skipped, not cancelled" bash -c "grep -q 'Skipping 1ABC: still queued on SLURM (job 105_1,106_1)' '${T}/out6l' && grep -q 'Skipping 2XYZ: still queued on SLURM (job 106_2)' '${T}/out6l' && [ ! -e '${T}/scancel.args' ]"
STUB_QUEUE=$'104_2 RUNNING\n106_[1-2%100] PENDING\n999_1 PENDING' \
  bash "${REPO}/submit_slurm.sh" -r "${R}" "${T}/ids.txt" > "${T}/out6k" 2>&1
check "resubmit: structure with a running task skipped" contains "${T}/out6k" "Skipping 2XYZ: job 104_2 is running"
check "resubmit: pending tasks of the taken-over structure cancelled, only those" bash -c "[ \"\$(tr '\n' ' ' < '${T}/scancel.args')\" = '--state=PENDING 106_1 ' ]"
check "resubmit: taken-over structure submitted" bash -c "grep -q 'Structures: 1 to run' '${T}/out6k' && [ \"\$(cat \$(ls -d '${R}'/run_info/submissions/*/ | tail -n 1)ids.txt)\" = 1ABC ]"

echo "7. Container mode and environment checks"
R="${T}/run7"; touch "${T}/image.sif"; cfg "${T}/config_c.sh" "${T}/image.sif"
bash "${REPO}/run_local.sh" -r "${R}" -c "${T}/config_c.sh" "${T}/ids.txt" > "${T}/out7" 2>&1
check "stages ran through apptainer exec --bind" contains "${T}/apptainer_calls" "exec --bind /data,/scratch ${T}/image.sif bash ${REPO}/stages/pre_qfit.sh"
check "container labels recorded" contains "${R}"/run_info/submissions/*/versions.txt "label: qfit.commit abc1234"
check "complete in container mode" contains <(bash "${REPO}/status.sh" -r "${R}") "complete: 2"
sed 's|^QFIT_EXPECTED_COMMIT=.*|QFIT_EXPECTED_COMMIT="deadbeef"|' "${T}/config.sh" > "${T}/config_bad.sh"
check "wrong qFit commit refused" bash -c "! bash '${REPO}/run_local.sh' -r '${T}/run7b' -c '${T}/config_bad.sh' '${T}/ids.txt'"
echo 'raise ImportError("numpy.lib.array_utils")' > "${T}/py/qfit/solvers.py"
bash "${REPO}/run_local.sh" -r "${T}/run7c" -c "${T}/config.sh" "${T}/ids.txt" > "${T}/out7c" 2>&1
check "broken qFit import stops before running" contains "${T}/out7c" "array_utils"
check "... and no structure was started" test ! -d "${T}/run7c/structures/1ABC"

echo "8. R-free checks (limit +0.025; the bad stubs rise by exactly 0.025)"
: > "${T}/py/qfit/solvers.py"   # undo the broken import of test 7
R="${T}/run8"
STUB_PRE_BAD=2xyz STUB_POST_BAD=1abc bash "${REPO}/run_local.sh" -r "${R}" -c "${T}/config.sh" "${T}/ids.txt" > "${T}/out8" 2>&1
check "pre gate logged with limit" contains "${R}/structures/1ABC/logs/pre_qfit.log" "R-free gate: input model 0.2300, refined 0.2200, change -0.0100, limit +0.025$"
check "2XYZ rejected at pre_qfit" test -f "${R}/structures/2XYZ/status/pre_qfit.rejected"
check "... not failed, not done" bash -c "[ ! -e '${R}/structures/2XYZ/status/pre_qfit.failed' ] && [ ! -e '${R}/structures/2XYZ/status/pre_qfit.done' ]"
check "... reason recorded" contains "${R}/structures/2XYZ/status/pre_qfit.rejected" "reason=pre-qFit refinement raised R-free from 0.2300 to 0.2550 (limit +0.025)"
check "... no omit map, qFit not run" bash -c "[ ! -e '${R}/structures/2XYZ/composite_omit_map.mtz' ] && [ ! -e '${R}/structures/2XYZ/qfit_args.txt' ]"
check "1ABC flagged but finished" test -f "${R}/structures/1ABC/status/post_qfit.done"
check "rfree.txt verdict flag" bash -c "grep -q '^verdict=flag$' '${R}/structures/1ABC/1abc_rfree.txt' && grep -q '^change=+0.0250$' '${R}/structures/1ABC/1abc_rfree.txt' && grep -q '^limit=0.025$' '${R}/structures/1ABC/1abc_rfree.txt'"
bash "${REPO}/status.sh" -r "${R}" > "${T}/status8"
check "status: 1ABC flagged with R-free detail" contains "${T}/status8" "^1ABC  *flagged  *-  *R-free 0.2200 -> 0.2450 (+0.0250, limit +0.025)"
check "status: 2XYZ rejected at pre_qfit with reason" contains "${T}/status8" "^2XYZ  *rejected  *pre_qfit  *pre-qFit refinement raised R-free"
check "status -l rejected / flagged" test "$(bash "${REPO}/status.sh" -r "${R}" -l rejected),$(bash "${REPO}/status.sh" -r "${R}" -l flagged)" = "2XYZ,1ABC"
bash "${REPO}/run_local.sh" -r "${R}" "${T}/ids.txt" > "${T}/out8b" 2>&1
check "rerun skips rejected and flagged structures" bash -c "grep -q 'Skipping 2XYZ: rejected at pre_qfit' '${T}/out8b' && grep -q 'Nothing to run' '${T}/out8b'"
check "status: passing structure complete with R-free detail" contains <(bash "${REPO}/status.sh" -r "${T}/run1") "^1ABC  *complete  *-  *R-free 0.2200 -> 0.2250 (+0.0050, limit +0.025)"
check "passing verdict recorded" contains "${T}/run1/structures/1ABC/1abc_rfree.txt" "^verdict=pass$"
sed 's|^PRE_RFREE_GATE=.*|PRE_RFREE_GATE=false|' "${T}/config.sh" > "${T}/config_nogate.sh"
STUB_PRE_BAD=2xyz bash "${REPO}/run_local.sh" -r "${T}/run8c" -c "${T}/config_nogate.sh" "${T}/ids.txt" > "${T}/out8c" 2>&1
check "PRE_RFREE_GATE=false: warns and continues" bash -c "grep -q 'WARNING: R-free rose by at least 0.025' '${T}/run8c/structures/2XYZ/logs/pre_qfit.log' && [ -f '${T}/run8c/structures/2XYZ/status/post_qfit.done' ]"
grep -v -E '^(RFREE_MAX_INCREASE|PRE_RFREE_GATE)=' "${T}/config.sh" > "${T}/config_old.sh"
bash "${REPO}/run_local.sh" -r "${T}/run8d" -c "${T}/config_old.sh" "${T}/ids.txt" > "${T}/out8d" 2>&1
check "config without R-free settings (older run) uses defaults" contains <(bash "${REPO}/status.sh" -r "${T}/run8d") "complete: 2"
STUB_FAIL_QFIT=1abc STUB_QFIT_RC=10 bash "${REPO}/run_local.sh" -r "${T}/run8e" -c "${T}/config.sh" "${T}/ids.txt" > "${T}/out8e" 2>&1
sed 's|^RFREE_MAX_INCREASE=.*|RFREE_MAX_INCREASE=0.03|' "${T}/config.sh" > "${T}/config_03.sh"
STUB_PRE_BAD=2xyz bash "${REPO}/run_local.sh" -r "${T}/run8f" -c "${T}/config_03.sh" "${T}/ids.txt" > "${T}/out8f" 2>&1
check "RFREE_MAX_INCREASE from config: +0.025 passes a 0.03 limit" test -f "${T}/run8f/structures/2XYZ/status/post_qfit.done"
check "a tool exiting 10 is a failure, not a rejection" bash -c "[ -f '${T}/run8e/structures/1ABC/status/qfit.failed' ] && [ ! -e '${T}/run8e/structures/1ABC/status/qfit.rejected' ]"

echo "9. Export results"
R="${T}/run8"; O="${T}/export8"   # 1ABC flagged, 2XYZ rejected
echo "ATOM" > "${R}/structures/1ABC/lig.ligands.cif"
bash "${REPO}/export_results.sh" -r "${R}" -o "${O}" > "${T}/out9" 2>&1
check "flagged 1ABC exported" test -s "${O}/1ABC/1abc_qFit.pdb"
check "composite omit map exported" test -s "${O}/1ABC/composite_omit_map.mtz"
check "all key files exported" bash -c "cd '${O}/1ABC' && ls 1abc.pdb 1abc.mtz 1abc.updated_refine_001.pdb 1abc.updated_refine_001.mtz 1abc.updated_refine_001.log multiconformer_model2.pdb qfit.log 1abc_qFit.mtz 1abc_qFit.log qFit_occupancy.params 1abc_rfree.txt lig.ligands.cif logs/pre_qfit.log logs/qfit.log logs/post_qfit.log"
check "intermediate files left out" test ! -e "${O}/1ABC/1abc.updated.pdb"
echo cif > "${R}/structures/1ABC/1abc-sf.cif"; bash "${REPO}/export_results.sh" -r "${R}" -o "${O}" > /dev/null 2>&1
check "sf.cif not exported" test ! -e "${O}/1ABC/1abc-sf.cif"
check "rejected 2XYZ not exported" test ! -e "${O}/2XYZ"
check "summary marks 1ABC flagged, no fixes, no assessment, nothing missing" contains "${O}/summary.tsv" "^1ABC	flagged	0.2200	0.2450	+0.0250						$"
check "run config and versions exported" bash -c "ls '${O}'/run_info/config.sh '${O}'/run_info/versions_*.txt"
bash "${REPO}/export_results.sh" -r "${R}" -o "${T}/export8x" -x > "${T}/out9x" 2>&1
check "-x leaves out flagged structures" bash -c "[ ! -e '${T}/export8x/1ABC' ] && grep -q 'Exported 0 structures' '${T}/out9x'"
rm "${T}/run1/structures/2XYZ/qfit.log"
bash "${REPO}/export_results.sh" -r "${T}/run1" -o "${T}/export1" > "${T}/out9b" 2>&1
check "missing file reported in summary" contains "${T}/export1/summary.tsv" "^2XYZ	complete	.*	qfit.log$"
check "... and on the terminal" contains "${T}/out9b" "2XYZ: missing qfit.log"
check "export into the run directory refused" bash -c "! bash '${REPO}/export_results.sh' -r '${R}' -o '${R}'"

echo "10. Input fixes"
# 3UNX: UNX ion (with LINK and CONECT) next to residue 5; 4NOF: R-free flags
# all 1; 5CIF: only an sf.cif, no .mtz.
mkdir -p "${T}/inputs/3UNX" "${T}/inputs/4NOF" "${T}/inputs/5CIF"
printf "%s\n" \
"LINK         O   ALA A   5                ZN   UNX A 101     1555   1555  2.10" \
"ATOM      1  CA  ALA A   5       1.000   1.000   1.000  1.00 20.00           C" \
"ATOM      2  CA  GLY A  40      30.000  30.000  30.000  1.00 20.00           C" \
"HETATM    3  UNK UNX A 101       2.000   1.000   1.000  0.50 30.00           X" \
"CONECT    3    1" END > "${T}/inputs/3UNX/3unx.pdb"
echo mtz > "${T}/inputs/3UNX/3unx.mtz"
echo ATOM > "${T}/inputs/4NOF/4nof.pdb"; echo mtz-noflags > "${T}/inputs/4NOF/4nof.mtz"
echo ATOM > "${T}/inputs/5CIF/5cif.pdb"; echo cif > "${T}/inputs/5CIF/5cif-sf.cif"
printf '3UNX\n4NOF\n5CIF\n' > "${T}/ids10.txt"
R="${T}/run10"; S="${R}/structures"
STUB_PRE_BAD=4nof bash "${REPO}/run_local.sh" -r "${R}" -c "${T}/config.sh" "${T}/ids10.txt" > "${T}/out10" 2>&1
check "all three complete" contains <(bash "${REPO}/status.sh" -r "${R}") "complete: 3"
check "UNX atom, LINK and CONECT removed" bash -c "! grep -q UNX '${S}/3UNX/3unx.pdb' && ! grep -q -E '^(LINK|CONECT)' '${S}/3UNX/3unx.pdb'"
check "... protein atoms kept" test "$(grep -c '^ATOM' "${S}/3UNX/3unx.pdb")" = 2
check "... deposited model kept as .original.pdb" contains "${S}/3UNX/3unx.original.pdb" "UNX A 101"
check "... residue within 5 A excluded, far one not" bash -c "grep -q 'A	5		ALA' '${S}/3UNX/3unx_excluded_residues.txt' && ! grep -q GLY '${S}/3UNX/3unx_excluded_residues.txt'"
check "... fix recorded" contains "${S}/3UNX/3unx_fixes.txt" "^removed_UNX	1 UNX atoms"
check "no test set: flags generated" contains "${S}/4NOF/4nof_fixes.txt" "^rfree_flags_generated"
check "... pre-qFit gate not applied (R-free rose 0.025)" bash -c "grep -q 'R-free gate: not applied' '${S}/4NOF/logs/pre_qfit.log' && [ ! -e '${S}/4NOF/status/pre_qfit.rejected' ]"
check "... deposited mtz kept as .original.mtz" contains "${S}/4NOF/4nof.original.mtz" "mtz-noflags"
check "sf.cif only: mtz built from it, no fetch" bash -c "grep -q '^mtz_from_sf_cif' '${S}/5CIF/5cif_fixes.txt' && [ -s '${S}/5CIF/5cif.mtz' ]"
check "structure without problems: no fixes file" test ! -e "${T}/run1/structures/1ABC/1abc_fixes.txt"
bash "${REPO}/status.sh" -r "${R}" > "${T}/status10"
check "status shows fixes" contains "${T}/status10" "^4NOF  *complete .*| fixes: mtz_rebuilt,rfree_flags_generated"
check "status -l fixed" test "$(bash "${REPO}/status.sh" -r "${R}" -l fixed | tr '\n' ,)" = "3UNX,4NOF,5CIF,"
rm "${S}"/3UNX/status/{pre,post}_qfit.done "${S}"/5CIF/status/{pre,post}_qfit.done
bash "${REPO}/run_local.sh" -r "${R}" "${T}/ids10.txt" > "${T}/out10b" 2>&1
check "rerun: pre_qfit ran again and fixed again" bash -c "grep -q 'FIX removed_UNX' '${S}/3UNX/logs/pre_qfit.log' && ls '${S}'/3UNX/logs/previous/pre_qfit.*.log && grep -q 'Fixing it' '${S}/5CIF/logs/pre_qfit.log'"
check "... from the deposited inputs, each fix once" bash -c "[ \$(wc -l < '${S}/3UNX/3unx_fixes.txt') -eq 1 ] && grep -q 'UNX A 101' '${S}/3UNX/3unx.original.pdb' && [ \$(wc -l < '${S}/5CIF/5cif_fixes.txt') -eq 1 ]"
check "... and finished" contains <(bash "${REPO}/status.sh" -r "${R}") "complete: 3"
bash "${REPO}/export_results.sh" -r "${R}" -o "${T}/export10" > /dev/null 2>&1
check "export: fixes column and fix files" bash -c "grep -q '^3UNX	complete	.*	removed_UNX					$' '${T}/export10/summary.tsv' && ls '${T}'/export10/3UNX/3unx_fixes.txt '${T}'/export10/3UNX/3unx_excluded_residues.txt '${T}'/export10/3UNX/3unx.original.pdb"
sed 's|^FIX_INPUTS=.*|FIX_INPUTS=false|' "${T}/config.sh" > "${T}/config_nofix.sh"
bash "${REPO}/run_local.sh" -r "${T}/run10b" -c "${T}/config_nofix.sh" "${T}/ids10.txt" > "${T}/out10c" 2>&1
check "FIX_INPUTS=false: fails and names the problem" bash -c "[ -f '${T}/run10b/structures/3UNX/status/pre_qfit.failed' ] && grep -q 'UNX/UNL atoms.*FIX_INPUTS=true would fix this' '${T}/run10b/structures/3UNX/logs/pre_qfit.log'"
check "... and changes no input" bash -c "[ ! -e '${T}/run10b/structures/3UNX/3unx.original.pdb' ] && [ ! -e '${T}/run10b/structures/4NOF/4nof_fixes.txt' ]"

echo "11. Assessment of the final models (assess_results.sh)"
# The geometry checks are plain Python and run for real; the density checks
# need iotbx, which python3 lacks here, so they are skipped and reported
# (their decisions are tested in section 12).
R="${T}/run1"; S="${R}/structures"
# LEU 1: B is A moved 0.2 A (duplicate). SER 2: OG moves 1.5 A, occupancies add up to 1.1. ALA 3: one conformer.
printf "%s\n" \
"ATOM      1  CA ALEU A   1       1.000   2.000   3.000  0.60 20.00           C" \
"ATOM      2  CB ALEU A   1       2.000   2.000   3.000  0.60 20.00           C" \
"ATOM      3  CA BLEU A   1       1.200   2.000   3.000  0.40 20.00           C" \
"ATOM      4  CB BLEU A   1       2.200   2.000   3.000  0.40 20.00           C" \
"ATOM      5  HA BLEU A   1       9.000   9.000   9.000  0.40 20.00           H" \
"ATOM      6  CA  SER A   2       5.000   2.000   3.000  1.00 20.00           C" \
"ATOM      7  OG ASER A   2       6.000   2.000   3.000  0.60 20.00           O" \
"ATOM      8  OG BSER A   2       6.000   3.500   3.000  0.50 20.00           O" \
"ATOM      9  CA  ALA A   3       9.000   2.000   3.000  1.00 20.00           C" \
"HETATM   10  O   HOH A 101      20.000   2.000   3.000  0.50 20.00           O" END > "${S}/1ABC/1abc_qFit.pdb"
cp "${S}/1ABC/1abc_qFit.pdb" "${S}/1ABC/1abc.updated_refine_001.pdb"   # pre-qFit model
echo HETATM > "${S}/2XYZ/2xyz_qFit.pdb"   # no protein: cannot be assessed
bash "${REPO}/assess_results.sh" -r "${R}" -j 2 > "${T}/out11" 2>&1; rc=$?
q="${S}/1ABC/1abc_assessment"
check "LEU 1 duplicate (A=B): one distinct conformer, a note, not a problem" bash -c "grep -q '^A	1	LEU			duplicates A=B	2	1						A:0.60,B:0.40	1.00	0.20		$' '${q}.tsv'"
check "SER 2 occupancy sum, with its reason" bash -c "grep -q '^A	2	SER	occupancy_sum	conformer occupancies add up to 1.10		2	2						A:0.60,B:0.50	1.10	1.06		$' '${q}.tsv'"
check "every protein residue listed, water not" bash -c "[ \$(wc -l < '${q}.tsv') -eq 4 ] && grep -q '^A	3	ALA		' '${q}.tsv'"
check "summary counts" bash -c "grep -qx 'residues=3' '${q}.txt' && grep -qx 'multiconf_residues=2' '${q}.txt' && grep -qx 'distinct_multiconf_residues=1' '${q}.txt' && grep -qx 'duplicate_residues=1' '${q}.txt' && grep -qx 'flagged_residues=1' '${q}.txt' && grep -qx 'attention=' '${q}.txt'"
check "density checks skipped and reported without iotbx" bash -c "grep -q '^density_checked=iotbx not available' '${q}.txt' && grep -q '1ABC: density not checked' '${T}/out11'"
check "pre-qFit model compared" bash -c "grep -qx 'compared_with_input=yes' '${q}.txt'"
check "unassessable structure: FAILED, exit 1, others still assessed" bash -c "[ ${rc} -eq 1 ] && grep -q '2XYZ: FAILED: ERROR: no protein residues' '${T}/out11' && [ ! -e '${S}/2XYZ/2xyz_assessment.txt' ]"
check "run table: one row, flagged count by column name" bash -c "[ \$(wc -l < '${R}/assessment.tsv') -eq 2 ] && [ \"\$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)if(\$i==\"flagged_residues\")c=i;next}{print \$1, \$c}' '${R}/assessment.tsv')\" = '1ABC 1' ]"
check "flagged list: residue with its reason" contains "${R}/assessment_flagged.tsv" "^1ABC	A	2	SER	occupancy_sum	conformer occupancies add up to 1.10$"
check "report names the flagged list and counts" bash -c "grep -q 'Residues that need attention: 1 in 1 structures' '${T}/out11' && grep -q 'occupancy_sum  *1' '${T}/out11'"
check "status shows qa" contains <(bash "${REPO}/status.sh" -r "${R}") "^1ABC  *complete .*| qa: 1 residues flagged$"
bash "${REPO}/assess_results.sh" -r "${R}" > "${T}/out11b" 2>&1
check "rerun skips assessed structures" contains "${T}/out11b" "Assessing 1 structures"
bash "${REPO}/assess_results.sh" -r "${R}" -f > "${T}/out11c" 2>&1
check "-f assesses again" contains "${T}/out11c" "Assessing 2 structures"
bash "${REPO}/export_results.sh" -r "${R}" -o "${T}/export11" > /dev/null 2>&1
check "export: assessment columns and files" bash -c "grep -q '^1ABC	complete	.*	1	0	1		$' '${T}/export11/summary.tsv' && ls '${T}'/export11/1ABC/1abc_assessment.tsv '${T}'/export11/1ABC/logs/assess.log"
rm "${S}/1ABC/status/post_qfit.done"
bash "${REPO}/run_local.sh" -r "${R}" "${T}/ids.txt" > /dev/null 2>&1
check "post_qfit rerun removes the old assessment" bash -c "[ -f '${S}/1ABC/status/post_qfit.done' ] && [ ! -e '${q}.txt' ]"

echo "12. Assessment decisions against a model's input (fake maps)"
# assess_residue with map lookups that are plain functions: CC 0.9 at the
# 'density' positions, 0.1 elsewhere.
python3 - "${REPO}/stages" > "${T}/out12" 2>&1 <<'EOF'
import sys, os, tempfile
sys.path.insert(0, sys.argv[1])
import assess_model as m

def pdb(atoms):  # (resname, resseq, altloc, name, x, y, occ)
    lines = ["ATOM  %5d  %-3s%1s%3s A%4d    %8.3f%8.3f%8.3f%6.2f 20.00           %s"
             % (i + 1, n, alt, rn, seq, x, y, 0.0, occ, n[0]) for i, (rn, seq, alt, n, x, y, occ) in enumerate(atoms)]
    f = tempfile.NamedTemporaryFile("w", suffix=".pdb", delete=False)
    f.write("\n".join(lines) + "\nEND\n"); f.close()
    return m.read_residues(f.name)

sites = {(1.0, 0.0, 0.0), (2.0, 0.0, 0.0)}
fits = lambda xyz: 0.9 if tuple(xyz) in sites else 0.1
poor = lambda xyz: 0.1
maps = {"omit": lambda xyz: 1.0, "diff": lambda xyz: 0.0}
def lys(seq, alt, y, occ=1.0):
    return [("LYS", seq, alt, "CA", 0.0, 0.0, occ), ("LYS", seq, alt, "CB", 0.5, 0.0, occ),
            ("LYS", seq, alt, "CG", 1.0, y, occ), ("LYS", seq, alt, "CD", 2.0, y, occ)]
pre = pdb(lys(1, " ", 0.0) + lys(2, " ", 5.0) + lys(3, " ", 0.0) + lys(4, " ", 0.0))
fin = pdb(lys(1, " ", 3.0)                     # moved 3 A out of density
          + lys(2, " ", 5.0)                   # stays put, never in density
          + lys(3, "A", 0.0, 0.5) + lys(3, "B", 3.0, 0.5)   # A fits, B moved out
          + lys(4, " ", 0.0))                  # stays put; lower CC in the final model only
def run(seq, final_cc=fits):
    r = m.assess_residue(fin[("A", str(seq))], pre[("A", str(seq))], maps, final_cc, fits)
    print(seq, ",".join(r["issues"]) or "-", ";".join(r["notes"]) or "-", r["n_distinct"],
          "%.2f %.2f %.2f" % (r["pre_cc"], r["final_cc"], r["shift"]), r["reasons"])
run(1); run(2); run(3); run(4, final_cc=poor)
# Truncated input side chains: GLU 6 stops at CG in the input (CG still fits),
# GLU 7 has nothing beyond CB; qFit adds CD, OE1, OE2 where there is no density.
def glu(seq, full):
    atoms = [("GLU", seq, " ", "CA", 0.0, 0.0, 1.0), ("GLU", seq, " ", "CB", 0.5, 0.0, 1.0)]
    if full is not None:
        atoms.append(("GLU", seq, " ", "CG", 1.0, 0.0, 1.0))
    if full:
        atoms += [("GLU", seq, " ", n, x, 4.0, 1.0) for n, x in (("CD", 2.0), ("OE1", 3.0), ("OE2", 3.5))]
    return atoms
pre_t, fin_t = pdb(glu(6, False) + glu(7, None)), pdb(glu(6, True) + glu(7, True))
for seq in (6, 7):
    r = m.assess_residue(fin_t[("A", str(seq))], pre_t[("A", str(seq))], maps, fits, fits)
    print("trunc", seq, ",".join(r["issues"]) or "-", ";".join(r["notes"]) or "-",
          " ".join("-" if r[k] is None else "%.2f" % r[k] for k in ("pre_cc", "final_cc", "shift", "added_cc")))
glu = lambda a, b: [("GLU", 5, " ", "CD", 0.0, 0.0, 1.0), ("GLU", 5, " ", a, 1.0, 0.0, 1.0), ("GLU", 5, " ", b, 2.0, 0.0, 1.0)]
print("swap", "%.2f" % m.max_shift(m.side_chain(m.conformers(pdb(glu("OE1", "OE2"))[("A", "5")])[" "]),
                                    m.side_chain(m.conformers(pdb(glu("OE2", "OE1"))[("A", "5")])[" "]), "GLU"))
EOF
check "moved out of density: worse_than_input, with the reason" bash -c "grep -q \"^1 worse_than_input - 1 0.90 0.10 3.00 \['qFit moved the side chain 3.0 A out of density: CC with the omit map 0.90 before qFit, 0.10 after'\]\" '${T}/out12'"
check "weak density, not moved: weak_before_qfit note only" contains "${T}/out12" "^2 - weak_before_qfit 1 0.10 0.10 0.00 \[\]"
check "multiconformer: judged by its worst conformer" contains "${T}/out12" "^3 worse_than_input - 2 0.90 0.10 3.00"
check "worse but not moved: worse_in_place note only" contains "${T}/out12" "^4 - worse_in_place 1 0.90 0.10 0.00 \[\]"
check "swapped symmetric atom names are not a shift" contains "${T}/out12" "^swap 0.00$"
check "truncated input: compared on the atoms it had, added atoms reported" contains "${T}/out12" "^trunc 6 - rebuilt_from_truncated 3 (CD,OE1,OE2) 0.90 0.90 0.00 0.10$"
check "no side chain in the input: the note is the only check" contains "${T}/out12" "^trunc 7 - rebuilt_from_truncated 4 (CG,CD,OE1,OE2) - - - 0.30$"

echo "13. status.sh -t and the read-only dashboard"
R="${T}/run8"
bash "${REPO}/status.sh" -r "${R}" -t > "${T}/status13"
check "status -t: header, 13 columns on every line" bash -c "head -1 '${T}/status13' | grep -q '^id	state	stage	detail	pre_rfree' && [ \"\$(awk -F'\t' '{print NF}' '${T}/status13' | sort -u)\" = 13 ]"
check "status -t: same states as the normal output" bash -c "[ \"\$(tail -n +2 '${T}/status13' | cut -f1-3 | tr '\t' ' ')\" = \"\$(bash '${REPO}/status.sh' -r '${R}' | sed -n '2,/^\$/p' | sed '/^\$/d' | awk '{print \$1, \$2, \$3}')\" ]"
check "status -t: rejected reason and log in their own columns" bash -c "awk -F'\t' '\$1 == \"2XYZ\" && \$2 == \"rejected\" && \$12 ~ /R-free/ && \$13 ~ /logs\/pre_qfit.log\$/' '${T}/status13' | grep -q ."
check "status -t: R-free columns" bash -c "awk -F'\t' '\$1 == \"1ABC\" && \$5 == \"0.2200\" && \$6 == \"0.2450\" && \$7 == \"+0.0250\"' '${T}/status13' | grep -q ."
# The dashboard, on the test folder (all runs above): every page, the token, nothing written.
printf 'attention=\nresidues=3\nflagged_residues=1\n' > "${R}/structures/1ABC/1abc_assessment.txt"
printf 'chain\tresidue\tresname\tissues\treason\tnotes\nA\t2\tSER\toccupancy_sum\tsum 1.10\t\n' \
  > "${R}/structures/1ABC/1abc_assessment.tsv"
touch "${T}/before13"; sleep 1
python3 "${REPO}/gui/dashboard.py" "${T}" > "${T}/dash13" 2>&1 & DASH=$!
for _ in $(seq 50); do grep -q token= "${T}/dash13" && break; sleep 0.1; done
URL=$(grep -o 'http://localhost:[0-9]*/?token=[^ ]*' "${T}/dash13")
cat > "${T}/get.py" <<'EOF'
import sys, urllib.request, urllib.error, http.cookiejar
base, token, out = sys.argv[1], sys.argv[2], sys.argv[3]
cj = http.cookiejar.CookieJar()
op = urllib.request.build_opener(urllib.request.HTTPCookieProcessor(cj))
def get(path, method="GET"):
    try:
        r = op.open(urllib.request.Request(base + path, method=method), timeout=30)
        return r.status, r.read().decode()
    except urllib.error.HTTPError as e:
        return e.code, e.read().decode()
with open(out, "w") as f:
    f.write("notoken %d\n" % get("/")[0])
    c, body = get("/?token=" + token)          # redirected, cookie set
    f.write("login %d %d\n" % (c, len(cj)))
    for name, path in [("runs", "/"), ("run", "/run/run8"), ("s_rej", "/run/run8/s/2XYZ"),
                       ("s_qa", "/run/run8/s/1ABC"), ("log", "/run/run8/s/2XYZ/log/pre_qfit"),
                       ("trav", "/run/run8/s/..%2F..%2Frun_info/log/pre_qfit"),
                       ("trav2", "/run/run8/s/2XYZ/log/..%2F..%2F..%2Frun_info%2Fconfig.sh"),
                       ("noid", "/run/run8/s/9ZZZ"), ("norun", "/run/nope")]:
        c, body = get(path)
        open(out + "." + name, "w").write(body)
        f.write("%s %d\n" % (name, c))
    f.write("post %d\n" % get("/", "POST")[0])
EOF
python3 "${T}/get.py" "${URL%%/?token=*}" "${URL##*token=}" "${T}/get13"
kill ${DASH} 2>/dev/null; wait ${DASH} 2>/dev/null
check "dashboard: prints the link and the ssh tunnel" bash -c "[ -n '${URL}' ] && grep -q 'ssh -N -L' '${T}/dash13'"
check "dashboard: refused without the token" contains "${T}/get13" "^notoken 403$"
check "dashboard: token link sets a cookie" contains "${T}/get13" "^login 200 1$"
check "dashboard: runs page lists the runs in the folder" bash -c "grep -q \"href='/run/run1'\" '${T}/get13.runs' && grep -q \"href='/run/run8'\" '${T}/get13.runs' && grep -q '^runs 200$' '${T}/get13'"
check "dashboard: run page shows each structure with its state" bash -c "grep -q \"data-state='rejected' data-att='0' data-id='2XYZ'\" '${T}/get13.run' && grep -q \"data-state='flagged' data-att='1' data-id='1ABC'\" '${T}/get13.run'"
check "dashboard: structure page shows the reason and log" bash -c "grep -q 'R-free' '${T}/get13.s_rej' && grep -q 'pre_qfit log, last' '${T}/get13.s_rej'"
check "dashboard: structure page shows the assessment" bash -c "grep -q 'Flagged residues (1)' '${T}/get13.s_qa' && grep -q 'occupancy_sum' '${T}/get13.s_qa' && grep -q 'Files' '${T}/get13.s_qa'"
check "dashboard: full log" bash -c "grep -q '^log 200$' '${T}/get13' && [ -s '${T}/get13.log' ]"
check "dashboard: nothing outside the run's IDs and logs is served" test "$(grep -c '^\(trav\|trav2\|noid\|norun\) 404$' "${T}/get13")" = 4
check "dashboard: read-only (POST refused, no file changed)" bash -c "grep -q '^post 405$' '${T}/get13' && [ -z \"\$(find '${T}'/run* -newer '${T}/before13')\" ]"

echo
echo "${PASS} passed, ${FAIL} failed"
[ ${FAIL} -eq 0 ]
