#!/bin/bash
# One SLURM array task: picks its ID from the launch's ID list and runs a stage.
# Usage (by submit_slurm.sh): sbatch --array=... slurm_task.sh STAGE RUN_DIR IDS_FILE
set -uo pipefail
STAGE="$1"; RUN_DIR="$2"; IDS_FILE="$3"
ID=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${IDS_FILE}")
if [ -z "${ID}" ]; then
  echo "No ID on line ${SLURM_ARRAY_TASK_ID} of ${IDS_FILE}" >&2
  exit 1
fi
# submit_slurm.sh passes the repository path, because SLURM runs a copy of
# this script from its spool directory.
bash "${QFIT_PIPELINE_REPO}/lib/run_stage.sh" "${RUN_DIR}" "${STAGE}" "${ID}"
rc=$?
# The task always ends successfully for SLURM. The stage's result is recorded
# in the structure's status/ folder (status.sh reads it). A failed task would
# make SLURM treat the next array's dependency as never satisfiable once this
# array ends, holding back every later task of the launch, not just this
# structure's. The next stage's task checks the status files itself: it stops
# at once if this stage is not done.
[ ${rc} -eq 0 ] || echo "${ID} ${STAGE}: exit code ${rc}; recorded in ${RUN_DIR}/structures/${ID}/status/" >&2
exit 0
