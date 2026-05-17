#!/usr/bin/env bash

set -e

module add R
module add python/3.9.20
module add mpich2

HOSTFILE="/work-new/jjm/PE260214/bin/hostfile"
MPIRUN="/usr/local/mpich2/3.0.4/bin/mpiexec"
INPUT_FILE="/work-new/jjm/PE260214/input/ilpeum2025.txt"
OBS_FILE="/work-new/jjm/PE260214/observations/ilpeum2025.txt"

# Each rank resolves its own host via {HOSTNAME}
NODE_DIR_TEMPLATE="/work-new/jjm/nodes/{HOSTNAME}/wofost_glue_wrapper"

mpicxx -O2 -std=c++14 -fopenmp pcse_wrapper.cpp -o pcse_launcher

# MPI config:
# one master thread + sum of allocated threads of workers (max 32 per node)
NP=151

# Simulation config
RUN_NAME="cali_test260311"
GLUE_FLAG=4
NUM_RUNS=30
BASE_SEED=2025

# File paths
CROP_NAME="rice"
VAR_NAME="RICE_ILPUM"

"${MPIRUN}" -n "${NP}" --hostfile "${HOSTFILE}" \
  "$(pwd)/pcse_launcher" \
  --input "${INPUT_FILE}" \
  --run "${RUN_NAME}" \
  --node-dir "${NODE_DIR_TEMPLATE}" \
  --glue-flag "${GLUE_FLAG}" \
  --num-runs "${NUM_RUNS}" \
  --seed "${BASE_SEED}" \
  --obs-file "${OBS_FILE}" \
  --crop-name "${CROP_NAME}" \
  --var-name "${VAR_NAME}"