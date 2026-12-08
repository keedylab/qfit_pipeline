# qfit_pipeline

Batch qFit runs on a SLURM cluster (or one machine), using Phenix 2.0 and a
fork of qFit with bug fixes (see "qFit version" below).

For each structure, three stages run in order, one job each:

| # | Stage (job) | What it does | Main outputs |
|---|---|---|---|
| 1 | `pre_qfit` | fetch inputs (or copy them from `INPUT_DIR`), [input fixes](#input-fixes), `phenix.ready_set`, `phenix.refine` (8 macro cycles, sites + ADP + occupancies, riding H, X-ray/restraint weight optimization), `phenix.composite_omit_map` | `<id>.updated_refine_001.pdb`, `composite_omit_map.mtz` |
| 2 | `qfit` | `qfit_protein` on the composite omit map, default settings | `multiconformer_model2.pdb` |
| 3 | `post_qfit` | `qfit_final_refine_xray.sh` from the fork | `<id>_qFit.pdb`, `<id>_qFit.mtz`, `<id>_qFit.log`, `<id>_rfree.txt` |

The inputs and qFit's output are used as they are: no files are modified
between stages. The one exception is the [input fixes](#input-fixes): deposited
files that Phenix cannot process are fixed in a defined, recorded way before
refinement.

A stage fails when a tool fails or an expected output is missing, and `post_qfit` fails if the final refinement used a different free set than the pre-qFit refinement.

After a run, [`assess_results.sh`](#assess-the-models) checks the alternate conformers of the final models (density support, duplicates, occupancies). It only reports.

### R-free checks

Both checks use the criterion of the RINFAIRE study: a structure whose R-free rose by 0.025 or more (2.5 percentage points, absolute) after refinement is removed. Both compare R-free values on the same free set.

| Check | Compares | Limit | Result |
|---|---|---|---|
| pre-qFit check (`pre_qfit`) | input model vs pre-qFit refinement | R-free rise ≥ 0.025 | **rejected**: qFit is not run |
| post-qFit check (`post_qfit`) | pre-qFit refinement vs final refinement | R-free rise ≥ 0.025 | **flagged**: the run still finishes |

- **Rejected** means the pipeline's refinement made the starting model worse, so the baseline is not reproduced (wrong inputs, restraints or labels) and qFit results on it would be meaningless. A rejection is a decision, not an error: it is not retried. To run the structure anyway, use a new run with `PRE_RFREE_GATE=false`, or delete `status/pre_qfit.rejected` and resubmit.
- **Flagged** means the final model has a higher R-free than the pre-qFit model. It does not prove that qFit made the model worse: the final refinement (`qfit_final_refine_xray.sh`) uses a different protocol from the pre-qFit refinement, which can change R-free by itself, in both directions. Inspect flagged structures before using them; decide in the analysis whether to exclude them.

The numbers are in `<id>_rfree.txt` (`pre_rfree`, `final_rfree`, `change`, `limit`, `verdict`) and in `status.sh`. The limit is `RFREE_MAX_INCREASE` in the config.

### Input fixes

Some deposited entries cannot be processed as they are. With `FIX_INPUTS=true`
(the default) `pre_qfit` fixes the known problems before refinement
(`stages/fix_inputs.py`). Each fix:

- is triggered by a check of the input files, never by a PDB ID;
- is the same for every structure that needs it;
- keeps the deposited file as `<id>.original.pdb` / `<id>.original.mtz`;
- is recorded in `<id>_fixes.txt`: one line per fix, its name and a sentence
  you can use in a methods section.

| Fix (name in `<id>_fixes.txt`) | Applied when | What is done | e.g. |
|---|---|---|---|
| `removed_UNX`, `removed_UNL` | the model has UNX (unknown atom or ion) or UNL (unknown ligand) atoms: placeholders without chemistry that Phenix cannot process | the atoms are removed, with their `LINK` and `CONECT` records; residues within 5 Å of them are listed in `<id>_excluded_residues.txt` (same asymmetric unit) | 1XI3, 7RUO, 3ECF |
| `mtz_from_sf_cif` | there is no `<id>.mtz` (Phenix could not convert `<id>-sf.cif`), or it has no usable data or R-free flags | `<id>.mtz` is written from `<id>-sf.cif`: the data block that holds the deposited test set, its observed and free rows, the space group from the model, exact duplicate rows (e.g. Friedel mates) dropped | 4J79, 4J82, 4CW9, 1F4N, 3WWF |
| `mtz_rebuilt` | as above, but there is no sf.cif (e.g. an mtz from `INPUT_DIR`) | `<id>.mtz` is written again from its data array | |
| `rfree_flags_generated` | the data have no test set (no flags, or all flags equal) | a test set is generated with Phenix's defaults (10% of reflections, at most 2,000, lattice symmetry) and a fixed random seed, so every run gets the same set | 1N0Q, 2VM1 |

**Generated test sets.** The deposited model was refined against these
reflections, so its R-free is biased low: in 7 such structures, R-free equalled
R-work for the deposited model (gap ~0, against a median 0.030 with deposited
test sets) and rose by a median 0.017 in the pre-qFit refinement as the bias
wore off. The **pre-qFit gate is therefore not applied** to them (its log says
so). The post-qFit check still is: after the pre-qFit refinement, their R-free
change through qFit was within the range of structures with deposited test sets.
Compare their absolute R-free values with other structures with care;
`status.sh` and `summary.tsv` mark them.

Not fixed automatically, because they need a judgement: data without sigmas or
without structure factors (e.g. NMR entries), duplicate reflections with
different values (unmerged or anomalous data), covalent or non-standard
ligands. These fail at `pre_qfit` with the problem named. See
[Structures that need a manual fix](#structures-that-need-a-manual-fix).

With `FIX_INPUTS=false`, a structure that needs a fix fails at `pre_qfit`,
naming the problem, and no file is changed.

## 1. Build the container (once per version)

The image holds Phenix and qFit, so the cluster needs nothing else installed.
Phenix cannot be downloaded automatically or shared, so you supply its
installer.

```bash
git clone https://github.com/ericguan04/qfit_pipeline.git
cd qfit_pipeline/container
ln -s /path/to/Phenix-2.0-5936-Linux-x86_64.sh .     # your Phenix installer
apptainer build qfit_pipeline.sif qfit.def           # add --fakeroot if required
apptainer inspect --labels qfit_pipeline.sif         # qFit commit, Phenix version
mv qfit_pipeline.sif /shared/lab/path/               # anywhere jobs can read
```

The build ends with a self-test (qFit imports, all tools on `PATH`); run it again
with `apptainer test qfit_pipeline.sif`. The qFit commit is set by `QFIT_REF`
in `container/qfit.def`.

**qFit version.** The container uses a fork of qFit
([ericguan04/qfit-3.0](https://github.com/ericguan04/qfit-3.0), branch
`integration`), pinned to one commit. It is upstream qFit's `dev` branch plus
bug fixes that are submitted upstream as separate pull requests:

- final refinement (`qfit_final_refine_xray.sh`): reuse the input R-free flags
  instead of generating new ones; pass the occupancy constraints to every
  final refinement; a missing line continuation in the Reduce fallback;
- occupancy constraint groups (`create_restraints_file.py`): one group per
  multi-conformer segment, so altloc occupancies sum to 1;
- cull loop (`redistribute_cull_low_occupancies`): count only residues that
  lose a conformer, so the loop stops when occupancies converge;
- space-group setting: non-standard settings (e.g. P 2 21 21) are no longer
  replaced by the standard one during map scaling;
- map handling: a map that already covers the unit cell is no longer
  re-expanded with symmetry (which shifted it by up to a voxel);
- residues that qFit cannot sample keep their input coordinates instead of
  being dropped from the model.

qFit's modelling method is unchanged. Once the fixes are merged upstream,
`QFIT_REF` will point to upstream qFit.

## 2. Configure

Copy `config.sh` and edit at least `CONTAINER` and `APPTAINER_BINDS`. The binds
must cover this repository, your run directories and `INPUT_DIR`, if used.
Optionally set `SLURM_ACCOUNT`, `SLURM_PARTITION`, resources and `INPUT_DIR`.

```bash
cp config.sh ~/my_config.sh
```

## 3. Run

Write the structure IDs into a file, one per line:

```bash
./submit_slurm.sh -r /data/$USER/qfit_runs/batch1 -c ~/my_config.sh ids.txt
```

This submits three job arrays. Task *i* of each stage starts when task *i* of
the previous stage succeeded. Use `-n` to set up the run and print the `sbatch`
commands without submitting.

On a single machine (no SLURM), use the same options; `-p N` runs N structures
at a time:

```bash
./run_local.sh -r ~/qfit_runs/test -c ~/my_config.sh -p 2 ids.txt
```

Leave `CONTAINER` empty to use Phenix and qFit from the current environment
instead (`source phenix_env.sh` and activate the qFit conda env first).

## 4. Check progress and retry

```bash
./status.sh -r /data/$USER/qfit_runs/batch1
```

```
ID         STATE        STAGE      DETAIL
1ABC       complete     -          R-free 0.1673 -> 0.1677 (+0.0004, limit +0.025)
3XYZ       flagged      -          R-free 0.1971 -> 0.2257 (+0.0286, limit +0.025)
2XYZ       failed       qfit       exit code 3; ERROR: ... | .../structures/2XYZ/logs/qfit.log
5JKL       rejected     pre_qfit   pre-qFit refinement raised R-free from 0.2100 to 0.2450 (limit +0.025); ... | ...
1N0Q       complete     -          R-free 0.1916 -> 0.1879 (-0.0037, limit +0.025) | fixes: mtz_from_sf_cif,rfree_flags_generated
7UR7       complete     -          R-free 0.2211 -> 0.2449 (+0.0238, limit +0.025) | qa: alt confs 48 (46 distinct), 10 flagged, over half the residues
3DEF       running      post_qfit  since 2026-11-18 09:12:40 (job 4411_3)
4GHI       interrupted  qfit       job 4410_4 ended without a status (killed, timed out or out of memory?) | ...
```

`-l failed` (or `flagged`, `rejected`, `interrupted`, `pending`, ...) prints
just those IDs. `-l fixed` lists the structures with input fixes.

**To retry, run the same submit command again** (without `-c`). Finished
(including flagged) and rejected structures are skipped, and so are finished
stages: a structure that failed in
`qfit` restarts at `qfit`.

### Structures that need a manual fix

When a structure fails for a reason that needs a judgement (the log names the
problem), don't edit its files in the run. Fix the inputs by hand in a separate
folder laid out like `INPUT_DIR` (`<dir>/<ID>/<id>.pdb` and `<id>.mtz` or
`<id>-sf.cif`), write down what you changed and why, and run those structures
as a separate run with `INPUT_DIR` pointing to that folder. The main run stays
untouched, and the manual fix is documented next to its inputs.

## Results
Each structure's files are in `<run_dir>/structures/<ID>/`:

| File | What it is |
|---|---|
| `<id>_qFit.pdb`, `<id>_qFit.mtz` | final multiconformer model and map coefficients |
| `<id>_rfree.txt` | post-qFit R-free check (values and verdict) |
| `multiconformer_model2.pdb` | qFit's output (input to final refinement) |
| `<id>.updated_refine_001.pdb` | pre-qFit refined model (qFit's input) |
| `<id>_fixes.txt` | input fixes, if any: name and methods sentence per line |
| `<id>_excluded_residues.txt` | residues near removed UNX/UNL atoms, to leave out of the analysis |
| `<id>.original.pdb`, `<id>.original.mtz` | deposited inputs, if a fix changed them |

qFit's segment step can give two altloc labels identical coordinates in a residue, so that each conformer path stays continuous through a segment (merging them would break the peptide links between conformers). These copies are kept; refinement moves them slightly apart (typically 0.1–0.3 Å). When counting alternate conformations, count them once: `assess_results.sh` does (`n_distinct`, `distinct_multiconf_residues`).

Per-structure numbers worth checking are in the logs:

```bash
cd <run_dir>/structures
cat */*_rfree.txt                            # R-free check: values and verdict
grep -H "R-free gate:" */logs/pre_qfit.log   # pre-qFit gate
grep -H "free set:" */logs/post_qfit.log     # free-set % in both refinements
cat */*_fixes.txt                            # input fixes
```

## Assess the models

```bash
./assess_results.sh -r /data/$USER/qfit_runs/batch1 -j 8
```

Checks every finished structure's final model, in the run's container (about
10–30 s and one core per structure; `-j` runs several at once). Structures
already assessed are skipped unless their final model changed; `-f` assesses
all again. It never changes a model.

Only protein residues with two or more conformers are checked. Density is
measured on the composite omit map (computed before qFit, so it is not biased
towards qFit's conformers) and the final mFo-DFc map, at each conformer's
*distinct atoms*: those more than 0.5 Å from the same atom in every other
conformer.

| Result | Meaning | Problem? |
|---|---|---|
| duplicate | two conformers where no atom moves more than 0.5 Å; counted once in `n_distinct` | no: qFit makes them on purpose (see [Results](#results)) |
| `weak_density` | a conformer's mean omit density at its distinct atoms is below 0.5σ | yes: the conformer is not supported by the data |
| `no_density` | every conformer of the residue is weak | the residue itself is disordered, not a qFit choice |
| `negative_difference` | final mFo-DFc below −3σ at a distinct atom | yes: too much model where the conformer is |
| `occupancy_sum` | the conformer occupancies do not add up to 1 (±0.05) | yes: occupancy constraints were lost |
| high_multiconf | more than half of the residues have distinct alternate conformers | inspect the whole model |

Outputs:

| File | What it is |
|---|---|
| `<id>_assessment.tsv` | one row per multi-conformer residue: conformers, `n_distinct`, occupancies, duplicates, omit density and lowest mFo-DFc per conformer, issues |
| `<id>_assessment.txt` | summary counts (read by `status.sh` and `export_results.sh`) |
| `<run_dir>/assessment.tsv` | one row per structure |
| `logs/assess.log` | output of the check |

A residue listed with an issue is a candidate to inspect in Coot, not a
verdict. The thresholds are at the top of `stages/assess_model.py` and are
written into each `<id>_assessment.txt`.

```bash
cd <run_dir>/structures
awk -F'\t' '$12 != ""' 7UR7/7ur7_assessment.tsv   # flagged residues of one structure
sort -t$'\t' -k5,5gr ../assessment.tsv | head      # structures with most distinct alt confs
```

## Export a clean dataset

The run directory keeps every file. To collect the important ones from every
finished structure into a separate directory:

```bash
./export_results.sh -r /data/$USER/qfit_runs/batch1 -o /data/$USER/qfit_datasets/batch1
```

Finished structures are found from the status files (rejected and unfinished
ones are left out). Flagged structures are exported too, unless `-x` is
given. Run it again at any time; files are overwritten with the current ones.

```
<out_dir>/
├── summary.tsv          # id, state (complete|flagged), pre-qFit and final R-free, change, fixes,
│                        #   alt-conf residues (all, distinct) and flagged residues if assessed, missing files
├── run_info/            # config.sh, ids.txt, versions_<launch>.txt
└── <ID>/
    ├── <id>.pdb, <id>.mtz, <id>.fa                   # inputs (.fa if present)
    ├── <id>.updated_refine_001.{pdb,mtz,log}         # pre-qFit refinement
    ├── *.ligands.cif                                 # ligand restraints, if any
    ├── composite_omit_map.mtz                        # qFit's input map
    ├── multiconformer_model2.pdb, qfit.log           # qFit output and log
    ├── <id>_qFit.{pdb,mtz,log}, qFit_occupancy.params  # final refinement
    ├── <id>_rfree.txt                                # R-free check
    ├── <id>_fixes.txt, <id>_excluded_residues.txt    # input fixes, if any
    ├── <id>.original.{pdb,mtz}                       # deposited inputs, if fixed
    ├── <id>_assessment.{tsv,txt}                     # model assessment, if run
    └── logs/{pre_qfit,qfit,post_qfit,assess}.log     # pipeline stage logs
```

A file that should exist but does not is listed on the terminal and in
`summary.tsv`. The deposited `<id>-sf.cif` is not exported: every refinement
used `<id>.mtz`, converted from it, and it can be downloaded again from the PDB.

## Run directory

```
<run_dir>/
├── run_info/
│   ├── config.sh              # the config this run uses, frozen at creation
│   ├── ids.txt                # every ID ever requested in this run
│   └── submissions/<time>/    # one per submit: IDs, sbatch commands, job IDs,
│                              #   versions.txt (pipeline/qFit/Phenix/container), SLURM .out files
└── structures/<ID>/
    ├── <all stage inputs and outputs>
    ├── logs/<stage>.log        # full tool output; earlier attempts in logs/previous/
    └── status/<stage>.done | .failed | .rejected | .running
```

Rules that keep runs trustworthy:

- **A stage counts as finished only if it wrote `status/<stage>.done`.** The
  marker is written after the stage exits 0 and its outputs exist and are not
  empty. Output files alone never count, and each stage deletes its old outputs
  before starting.
- **Rerunning a stage invalidates later stages.** Their `.done` markers are
  removed.
- **A run keeps the config it was created with.** To try other settings, start
  a new run directory. `submit_slurm.sh` refuses a different `-c` on an
  existing run.
- **Don't edit or delete files in a run by hand.** To redo a stage for a
  structure, delete its `status/<stage>.done` and resubmit.

## Tests

```bash
tests/run_tests.sh
```

These tests use stub versions of Phenix, qFit, `sbatch`, `squeue` and
`apptainer`, so they run anywhere in seconds. They check the pipeline logic
(markers, resume, failure reporting, SLURM arrays and dependencies, container
calls, when input fixes run and how they are recorded, the assessment's
geometry checks and outputs), not the science. The
reflection fixes need Phenix's iotbx and were checked on real entries (4J79,
4CZX, 4CW9, 4J82, 1F4N, 3WWF, 3QNM, 1N0Q, 1XI3, 7RUO, 3ECF, 4LG8). The
assessment's density checks need iotbx too and were checked on 19 structures
run with two qFit versions.
