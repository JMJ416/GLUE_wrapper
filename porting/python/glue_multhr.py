#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
glue_multhr.py

CLI entry point the C++ master invokes INSTEAD of `Rscript GLUE_multhr.r`
(Stage 7). It mirrors GLUE_multhr.r's contract exactly:

  * cwd is the per-(rank,thread) sandbox (C++ does `cd sandbox`);
    DIR_BASE = getcwd(), and exec/data/result are cwd/{exec,data,result}
    (symlinks the C++ created into node_dir) -- identical to R.
  * arguments come from CLI flags with ENV fallback (matches R's getOpt()):
        --run --input --task --rank --thread --crop-name --var-name --node-dir
        --seed --obs --serialization
    env: GLUE_RANK GLUE_TID GLUE_BASE_SEED OBS_FILE GLUE_CROP_NAME GLUE_VAR_NAME
  * num_runs / GLUEFlag are read from data/SimulationControl.csv (as R does).
  * task is 0-based; the worker converts to obs_lines[task+1] (task_id).
  * PCSE is run via the SAME script the C++ built and R used:
        bash ./run_pcse_once.sh   (cwd = exec)
    so the PCSE command/args are byte-identical to the R baseline.
  * serialization defaults to "rcompat" (Stage 6 R-write_yaml parity).
  * exit code 0 on success; non-zero on failure (C++ treats non-zero as a
    failed task -> requeue, exactly like the R worker's stop()).

Outputs land in result/ (RealRandomSets_4.txt, EvaluateFrame_4.txt,
IntegratedLikelihood*.txt) with per-run snapshots in result/runs/RICE_04_XXXX/,
which the C++ master harvests unchanged.
"""

import argparse
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import glue_worker as gw     # noqa: E402


def _env_int(name, default=None):
    v = os.environ.get(name)
    if v is None or str(v).strip() == "":
        return default
    try:
        return int(float(v))
    except ValueError:
        return default


def read_sim_control(path):
    """Read data/SimulationControl.csv -> (num_runs, glue_flag). As R does."""
    num_runs = glue_flag = None
    with open(path) as fh:
        rdr = csv.reader(fh)
        next(rdr, None)  # header
        for row in rdr:
            if len(row) < 2:
                continue
            k, v = row[0].strip(), row[1].strip()
            if k == "NumberOfModelRun":
                num_runs = int(float(v))
            elif k == "GLUEFlag":
                glue_flag = int(float(v))
    return num_runs, glue_flag


def _die(msg, code=2):
    sys.stderr.write("[glue_multhr] ERROR: %s\n" % msg)
    return code


def main(argv=None):
    ap = argparse.ArgumentParser(add_help=True)
    ap.add_argument("--run")
    ap.add_argument("--input")
    ap.add_argument("--task", type=int)
    ap.add_argument("--rank", type=int)
    ap.add_argument("--thread", type=int)
    ap.add_argument("--crop-name", dest="crop_name")
    ap.add_argument("--var-name", dest="var_name")
    ap.add_argument("--node-dir", dest="node_dir")     # accepted; cwd is authoritative
    ap.add_argument("--obs", dest="obs_file")
    ap.add_argument("--seed", type=int)
    ap.add_argument("--serialization", default="rcompat",
                    choices=["rcompat", "full"])
    ap.add_argument("--no-echo", action="store_true")
    a = ap.parse_args(argv)

    # arg-or-env (R getOpt parity)
    rank = a.rank if a.rank is not None else _env_int("GLUE_RANK")
    tid = a.thread if a.thread is not None else _env_int("GLUE_TID")
    task = a.task if a.task is not None else _env_int("GLUE_TASK")
    seed = a.seed if a.seed is not None else _env_int("GLUE_BASE_SEED", 2025)
    crop = a.crop_name or os.environ.get("GLUE_CROP_NAME")
    var = a.var_name or os.environ.get("GLUE_VAR_NAME")
    obs = a.obs_file or os.environ.get("OBS_FILE")

    missing = [n for n, v in (("task", task), ("rank", rank), ("thread", tid),
                              ("crop-name", crop), ("var-name", var),
                              ("obs/OBS_FILE", obs)) if v is None]
    if missing:
        return _die("missing required inputs: %s" % ", ".join(missing))

    # DIR_BASE = sandbox (cwd), identical to R's DIR_BASE fallback
    base = os.getcwd()
    exec_dir = os.path.join(base, "exec")
    data_dir = os.path.join(base, "data")
    out_dir = os.path.join(base, "result")
    xlsx = os.path.join(data_dir, "WOFOST.xlsx")
    obs_units = os.path.join(data_dir, "Observations.csv")
    variance = os.path.join(data_dir, "MeasurementVariance_All.csv")
    rice_yaml = os.path.join(exec_dir, "pcse", "tests",
                             "WOFOST_crop_parameters", "%s.yaml" % crop)
    simctl = os.path.join(data_dir, "SimulationControl.csv")

    for label, p in (("exec", exec_dir), ("data", data_dir),
                     ("WOFOST.xlsx", xlsx), ("rice.yaml", rice_yaml),
                     ("SimulationControl.csv", simctl),
                     ("run_pcse_once.sh", os.path.join(exec_dir, "run_pcse_once.sh"))):
        if not os.path.exists(p):
            return _die("expected %s not found: %s" % (label, p))

    num_runs, glue_flag = read_sim_control(simctl)
    if num_runs is None or glue_flag is None:
        return _die("SimulationControl.csv missing NumberOfModelRun/GLUEFlag")

    os.makedirs(out_dir, exist_ok=True)
    cfg = gw.WorkerConfig(
        rank=rank, thread=tid, task=task, seed=seed,
        crop_name=crop, var_name=var, obs_file=obs,
        glue_flag=glue_flag, num_runs=num_runs,
        xlsx=xlsx, rice_yaml=rice_yaml, obs_units_csv=obs_units,
        variance_csv=variance, out_dir=out_dir, mode="live",
        exec_dir=exec_dir, run_pcse_cmd="bash ./run_pcse_once.sh",
        serialization=a.serialization, snapshot_root=os.path.join(out_dir, "runs"))

    try:
        gw.run_worker(cfg)
    except Exception as e:  # noqa: BLE001  -> non-zero exit -> C++ requeues task
        return _die("worker failed: %s" % e, code=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
