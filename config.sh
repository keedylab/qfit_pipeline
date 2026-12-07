# qfit_pipeline configuration (bash syntax; sourced by every script).
# A run copies this file to <run_dir>/run_info/config.sh when it is created and always uses 
# that copy afterwards, so editing this file never changes a run that already exists.
# Use a new run directory to try different settings.

# __ SOFTWARE __
# Apptainer image with Phenix and the fixed qFit (see container/qfit.def)
# Leave empty to run with Phenix and qFit from the current environment instead 
# (e.g. a workstation where `source phenix_env.sh` and `conda activate qfit` have been run)
CONTAINER="/path/to/qfit_pipeline.sif"

# Host paths visible inside the container. Must include this repository, the
# run directory and INPUT_DIR. Apptainer also binds $HOME and the working
# directory by default.
APPTAINER_BINDS="/path/to/data"

# Optional: abort if the qFit in the container is not this commit 
# (the "+g<hash>" part of its version, or /opt/qfit-3.0.commit in the image)
QFIT_EXPECTED_COMMIT=""

# __ INPUTS __
# Empty: download each structure with phenix.fetch_pdb.
# Otherwise a directory laid out as INPUT_DIR/<ID>/<id>.pdb and <id>.mtz
# (optional: <id>-sf.cif, <id>.fa), e.g. the test_data folder.
INPUT_DIR=""

# __ INPUT FIXES __
# true: fix known problems of deposited inputs before refinement and record
#   each fix in <id>_fixes.txt (README, "Input fixes"):
#   - UNX/UNL atoms (unknown ion / unknown ligand) are removed;
#   - a reflection file that cannot be used is rebuilt from <id>-sf.cif;
#   - data without an R-free test set get one (Phenix defaults, fixed seed).
# false: such a structure fails at pre_qfit with the problem named.
FIX_INPUTS=true

# __ PRE-QFIT REFINEMENT __
PRE_MACRO_CYCLES=8
# refinement.target_weights.optimize_xyz_weight / optimize_adp_weight:
#   true: phenix.refine optimizes the X-ray/restraint weights 
#       (slower, but the fixed default weights can over- or under-fit). 
#   false matches the original pipeline.
OPTIMIZE_WEIGHTS=true

# __ R-FREE CHECKS __
# Largest allowed R-free increase (absolute; 0.025 = 2.5 percentage points) as in RINFAIRE: 
# structures whose R-free rose by >= 0.025 after refinement were removed. Both checks use the same free set.
#   Pre-qFit check: input model vs pre-qFit refinement. 
#     A rise means the baseline was not reproduced (wrong inputs, restraints, labels...), so
#     the structure is REJECTED before qFit runs (PRE_RFREE_GATE=false: warn and continue instead).
#   Post-qFit check: pre-qFit vs final refinement. 
#     Never stops a structure. A rise is FLAGGED (status.sh, <id>_rfree.txt) for inspection.
RFREE_MAX_INCREASE=0.025
PRE_RFREE_GATE=true

# __ QFIT __
# qfit_protein --scale-rmask: scales the radius of the atom mask used to fit the map scale. 
#   1.0 is qFit's default. 
# Larger values (e.g. 2.0) include more solvent in the fit and lower the scaled map's solvent level, which removes
# some alternate conformations in structures with a high map background.
QFIT_SCALE_RMASK=1.0

# __ RESOURCES __
# Cores, memory and time limit per stage. On SLURM these become --cpus-per-task, --mem and --time
# locally only the cores are used
PRE_CPUS=1
PRE_MEM=4G
PRE_TIME=10:00:00

QFIT_CPUS=20
QFIT_MEM=18G
QFIT_TIME=10:00:00

POST_CPUS=1
POST_MEM=4G
POST_TIME=96:00:00

# __ SLURM __
SLURM_ACCOUNT=""       # --account, if your cluster needs one
SLURM_PARTITION=""     # --partition, if your cluster needs one
SLURM_EXTRA_ARGS=""    # anything else for sbatch, e.g. "--qos=long"

# Maximum number of array tasks of each stage running at once.
LIMIT_PRE=100
LIMIT_QFIT=40
LIMIT_POST=100
