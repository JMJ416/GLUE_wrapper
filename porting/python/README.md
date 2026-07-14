# Python GLUE worker (production)

Replaces the R worker (`nodes/GLUE_multhr.r`) with a Python worker that the C++
master (`bin/pcse_wrapper.cpp`) calls directly. Behavior is bit-for-bit faithful
to the R pipeline (R quirks reproduced, not "fixed").

The original R files are kept unchanged for rollback/comparison; the C++ master
now invokes the Python worker via one env var.

## R → Python role mapping

| Original R | Python module | role |
|---|---|---|
| `GLUE_multhr.r` | `glue_multhr.py` | **entry point the C++ master runs** (arg/env contract) |
| `GLUE_multhr.r` body / `ModelRun.r` | `glue_worker.py` | worker orchestration |
| `ReadParamCatalog.r` | `read_param_catalog.py` | read parameter catalog from `WOFOST.xlsx` |
| `RandomGeneration.r`, `Uniform.r` | `random_generation.py` | R `runif` (Mersenne-Twister) |
| `GenotypeChange.r` | `genotype_change.py` | inject parameters into `rice.yaml` |
| `OutputProcessing.r`, `BuildEvaluationFrame.r` | `output_processing.py` | parse `output.csv` → EvaluateFrame |
| `Calculation.r`, `Combination.r`, `IntegratedLikelihoodCalculation.r` | `likelihood_calculation.py` | likelihood (functions inside) |
| R `yaml` merge-key (`<<`) semantics | `r_yaml_compat.py` | "order"/first-occurrence-wins merge |
| R `write_yaml` number formatting | `r_serialization.py` | injected-yaml serialization |
| R `write.csv` (`as.character`) | `r_csv_compat.py` | `parsed_outputs.csv` serialization |

## Data flow

```
WOFOST.xlsx --read_param_catalog--> parameter names + bounds
  --random_generation (seed 2025)--> RandomMatrix (column-major runif)
  --per run: r_yaml_compat (R-merge) + genotype_change --> inject rice.yaml
  --run PCSE (run_pcse_once.sh, unchanged) --> output.csv
  --output_processing--> parsed_outputs.csv, EvaluateFrame_4.txt
  --likelihood_calculation--> IntegratedLikelihood* + RealRandomSets_4.txt
Result files land in result/ ; the C++ master harvests RealRandomSets_4.txt and
IntegratedLikelihoodTreatment_4_1.txt.
```

## C++ master integration

`bin/pcse_header.h` (only file changed) now calls the Python worker instead of
`Rscript GLUE_multhr.r`. `bin/pcse_wrapper.cpp` is unchanged.

- **`GLUE_WORKER_CLI`** (required): absolute path to `glue_multhr.py`. If unset or
  the file does not exist, the launcher prints an error and aborts non-zero
  (`MPI_Abort`).
- **`GLUE_WORKER_TIMEOUT_SEC`** (optional): per-task worker timeout. If unset,
  non-integer, ≤ 0, or absurdly large, the original default **30 s** is used.

The worker keeps the R contract exactly: same cwd (sandbox), env
(`GLUE_RANK/GLUE_TID/GLUE_BASE_SEED/OBS_FILE/GLUE_CROP_NAME/GLUE_VAR_NAME`),
args (`--run --input --task --rank --thread --crop-name --var-name`), the same
`run_pcse_once.sh` PCSE invocation, and the same output filenames/formats.

## Dependencies

Python 3, plus `requirements.txt`:

```
PyYAML
openpyxl
```

(no numpy). Live runs additionally need PCSE/WOFOST and MPI on the server.

## Run example

The C++ master builds and runs the command itself; to run the worker directly
(as the master does, from a sandbox dir):

```bash
export GLUE_WORKER_CLI=/path/to/porting/python/glue_multhr.py
export GLUE_WORKER_TIMEOUT_SEC=300          # optional
cd <sandbox>                                 # has exec/ data/ result/
python3 "$GLUE_WORKER_CLI" \
  --run <name> --input <input.txt> --task <0-based> \
  --rank <r> --thread <t> --crop-name rice --var-name RICE_ILPUM
```

## Parity

Verified on the server against the R baseline (1 task, `num_runs=2`,
`RICE_ILPUM`, seed 2025): the four output files, each run's `output.csv`
(DVS/TAGP/WSO), and `parsed_outputs.csv` (byte-exact) all match the R worker; the
C++ → Python integration passes end-to-end.

> Known issue (unchanged, preserving R parity): at `num_runs ≥ 10000` the run
> folders `RICE_04_%04d` sort lexically so `RICE_04_10000` lands at position 1001,
> misaligning the master's index-based parameter↔likelihood pairing. This is a
> pre-existing pipeline bug, not introduced here.
