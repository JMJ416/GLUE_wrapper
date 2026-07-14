#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
glue_worker.py

Python replacement for nodes/GLUE_multhr.r (single task = one site-year), wiring
together the already-verified stage ports. NO calculation is re-implemented here;
this module only orchestrates:

    read_param_catalog   (Stage catalog)  -> parameter names + bounds (catalog-driven)
    random_generation                 (Stage 4)         -> R-compatible runif -> RandomMatrix
    r_yaml_compat + genotype_change (Stage 3/3.5) -> R-merge-aware parameter injection
    output_processing   (Stage 2)         -> parse_PCSE / summarise / EvaluateFrame
    likelihood_calculation      (Stage 1)         -> ICL matrix + treatment likelihood

Flow (mirrors GLUE_multhr.r for GLUEFlag==4, RoundOfGLUE==4):
    WOFOST.xlsx -> RandomMatrix (seed) -> [inject rice.yaml -> PCSE | replay fixture]
    -> parse output.csv -> EvaluateFrame -> likelihood -> output files.

Parity note: the ORIGINAL pipeline emits RealRandomSets in numeric run order
(1..N, as generated) but builds EvaluateFrame in R list.dirs() LEXICAL order of
the run folders. Both orderings are reproduced exactly (validated in Stage 4 and
Stage 2 respectively). Do not "fix" this at the parity step.
"""

import csv
import os

import random_generation
import r_yaml_compat
import genotype_change as gc
import read_param_catalog as rpc
import output_processing as s2
import likelihood_calculation as gl


# ------------------------------------------------------------------ config ---
class WorkerConfig:
    def __init__(self, rank, thread, task, seed, crop_name, var_name,
                 obs_file, glue_flag, num_runs, xlsx, rice_yaml, obs_units_csv,
                 variance_csv, out_dir, mode="replay", runs_root=None,
                 exec_dir=None, run_pcse_cmd=None,
                 serialization="rcompat", snapshot_root=None):
        self.rank = rank
        self.thread = thread
        self.task = task                     # 0-based (from C++ --task)
        self.task_id = task + 1              # 1-based (GLUE_multhr.r: task+1)
        self.seed = seed
        self.crop_name = crop_name
        self.var_name = var_name             # variety, e.g. RICE_ILPUM
        self.obs_file = obs_file
        self.glue_flag = glue_flag
        self.num_runs = num_runs
        self.xlsx = xlsx
        self.rice_yaml = rice_yaml
        self.obs_units_csv = obs_units_csv
        self.variance_csv = variance_csv
        self.out_dir = out_dir
        self.mode = mode                     # "replay" | "live"
        self.runs_root = runs_root           # replay: dir of RICE_04_XXXX/
        self.exec_dir = exec_dir             # live: PCSE working dir
        self.run_pcse_cmd = run_pcse_cmd     # live: shell command to run PCSE
        # live serialization of injected rice.yaml:
        #   "rcompat" = R write_yaml rounding (PRIMARY parity)  [Stage 6 req 3]
        #   "full"    = full-precision PyYAML (DIAGNOSTIC)       [Stage 6 req 4]
        self.serialization = serialization
        self.snapshot_root = snapshot_root   # live: dir to save per-run yaml/output
        # GLUEFlag==4 -> single round 4 (GLUE_multhr.r:98-101)
        self.round = 4 if glue_flag == 4 else glue_flag
        self.crop_glue = "RICE"              # GLUE_multhr.r CropName <- "RICE"


# ------------------------------------------------------------- formatting ---
def _fmt(x):
    """R write.table/as.character-style number rendering (15 sig figs)."""
    if x is None:
        return "NA"
    if isinstance(x, int):
        return "%d" % x
    xf = float(x)
    if xf.is_integer() and abs(xf) < 1e15:
        return "%d" % int(xf)
    return "%.15g" % xf


def write_real_random_sets(names, matrix, path):
    """ModelRun.r RealRandomSets_<R>.txt: tab-sep, unquoted header, 15 sig."""
    with open(path, "w") as fh:
        fh.write("\t".join(names) + "\n")
        for row in matrix:
            fh.write("\t".join("%.15g" % v for v in row) + "\n")


def write_evaluate_frame(header, rows, path):
    """BuildEvaluationFrame EvaluateFrame_<R>.txt: quoted header, space-sep body."""
    with open(path, "w") as fh:
        fh.write(" ".join('"%s"' % h for h in header) + "\n")
        for r in rows:
            fh.write(" ".join(_fmt(v) for v in r) + "\n")


# --------------------------------------------------------------- obs line ---
def load_obs_line(obs_file, task_id_1based):
    """GLUE_multhr.r: read.table(OBS_FILE, sep=' ')[task_id, ]  (1-based)."""
    with open(obs_file) as fh:
        lines = [ln for ln in fh.read().splitlines() if ln.strip()]
    header = lines[0].split()
    data = lines[1:]
    if task_id_1based < 1 or task_id_1based > len(data):
        raise IndexError("obs task_id %d out of range (%d rows)"
                         % (task_id_1based, len(data)))
    return dict(zip(header, data[task_id_1based - 1].split()))


# --------------------------------------------------------- RNG (catalog) ----
def generate_random_matrix(cfg):
    """
    Uniform.r (GLUEFlag==4, all flag 'P'): column-major runif per parameter using
    catalog-driven bounds. Returns (names, matrix[num_runs][nparams]).
    """
    cat = rpc.load_glue_catalog_xlsx(cfg.xlsx)
    names = cat["param_names"]
    bounds = list(zip(cat["lower"], cat["upper"]))
    rng = random_generation.RRNG(cfg.seed)
    columns = [rng.runif(cfg.num_runs, lo, hi) for (lo, hi) in bounds]
    matrix = [[columns[c][i] for c in range(len(names))]
              for i in range(cfg.num_runs)]
    return names, matrix, cat


# ------------------------------------------------------ model run (replay) --
def _read_parsed_outputs(path):
    rows = []
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            row = {}
            for k, v in r.items():
                row[k] = None if (v is None or str(v).strip() in ("", "NA")) else v
            for v in s2.VAR_ORDER:
                if v in row:
                    row[v] = s2._coalesce_num(row[v])
            rows.append(row)
    return rows


def replay_run_dirs(cfg):
    """Lexical order of run folders (mirrors R list.dirs())."""
    return sorted(d for d in os.listdir(cfg.runs_root)
                  if os.path.isdir(os.path.join(cfg.runs_root, d)))


def replay_model_output(cfg, run_dir_name):
    """Replay: use the staged parsed_outputs.csv (no PCSE)."""
    p = os.path.join(cfg.runs_root, run_dir_name, "parsed_outputs.csv")
    return _read_parsed_outputs(p)


# -------------------------------------------------------- model run (live) --
def live_inject_rice_yaml(cfg, param_values, out_yaml):
    """
    Live: inject one parameter set into rice.yaml using R-merge-aware loading
    (r_yaml_compat, Stage 3.5) + Stage-3 injection, then write it for PCSE.
    Requirement 8: R-compatible merge; do NOT use plain PyYAML merge semantics.
    Requirement 3/4: serialize with R rounding ("rcompat") or full precision.
    """
    y = r_yaml_compat.load_file(cfg.rice_yaml)
    new_y, _ = gc.genotype_change(y, param_values, cfg.var_name,
                                  crop_name=cfg.crop_name)
    if cfg.serialization == "rcompat":
        import r_serialization
        r_serialization.dump(new_y, out_yaml)             # R write_yaml rounding
    else:  # "full"
        import yaml
        with open(out_yaml, "w") as fh:
            yaml.safe_dump(new_y, fh, default_flow_style=False, sort_keys=False,
                           allow_unicode=True)
    return out_yaml


def write_parsed_outputs(parsed, path):
    """
    Write parse_PCSE rows exactly as R OutputProcessing's write.csv does:
      * quoted header
      * Date column = POSIXct seconds rendered with R as.character (mixed
        fixed/scientific, e.g. 1566000000 -> "1.566e+09")   [r_csv_compat.r_as_character]
      * Biomass/Grain_Yield/BBCH columns = R as.character
      * None -> "NA"
      * trailing newline after the last row (matches R)
    No Dec-31 row is appended (R's append is dead code; see output_processing).
    """
    import calendar
    from datetime import datetime
    import r_csv_compat
    header = ["Date", "Biomass", "Grain_Yield", "Date_BBCH55", "Date_BBCH90"]

    def date_secs(x):
        if x is None:
            return None
        s = str(x).strip()
        for fmt in ("%Y-%m-%d", "%Y-%m-%d %H:%M:%S"):
            try:
                return int(calendar.timegm(datetime.strptime(s, fmt).timetuple()))
            except ValueError:
                continue
        # already numeric seconds?
        try:
            return int(float(s))
        except ValueError:
            return None

    with open(path, "w") as fh:
        fh.write(",".join('"%s"' % h for h in header) + "\n")
        for r in parsed:
            fh.write(",".join([
                r_csv_compat.r_as_character(date_secs(r["Date"])),
                r_csv_compat.r_as_character(r["Biomass"]),
                r_csv_compat.r_as_character(r["Grain_Yield"]),
                r_csv_compat.r_as_character(r["Date_BBCH55"]),
                r_csv_compat.r_as_character(r["Date_BBCH90"])]) + "\n")


def live_model_output(cfg, run_index, param_values):
    """
    Live: inject -> run PCSE -> parse output.csv. Requires a working PCSE exec
    dir + command (cfg.exec_dir, cfg.run_pcse_cmd). Not runnable without PCSE.
    Per-run snapshots (injected yaml, output.csv, parsed_outputs.csv) are saved
    under cfg.snapshot_root/RICE_04_<run> when set (Stage 6 req 2).
    """
    import shutil
    import subprocess
    crop_yaml = os.path.join(cfg.exec_dir, cfg.crop_name + ".yaml")
    out_csv = os.path.join(cfg.exec_dir, "output.csv")
    # requirement 10: avoid stale output being mistaken for a fresh result
    if os.path.exists(out_csv):
        os.remove(out_csv)
    live_inject_rice_yaml(cfg, param_values, crop_yaml)
    rc = subprocess.run(cfg.run_pcse_cmd, shell=True, cwd=cfg.exec_dir,
                        capture_output=True, text=True)
    if rc.returncode != 0:
        raise RuntimeError("PCSE run failed (run %d): %s"
                           % (run_index, rc.stderr[:300]))
    if not (os.path.exists(out_csv) and os.path.getsize(out_csv) > 0):
        raise RuntimeError("PCSE produced no output.csv (run %d)" % run_index)
    parsed = s2.output_processing(out_csv)   # parse_PCSE + Dec-31 snapshot

    if cfg.snapshot_root:
        rd = os.path.join(cfg.snapshot_root, "RICE_04_%04d" % run_index)
        os.makedirs(rd, exist_ok=True)
        shutil.copyfile(crop_yaml, os.path.join(rd, "rice.yaml"))    # injected
        shutil.copyfile(out_csv, os.path.join(rd, "output.csv"))
        write_parsed_outputs(parsed, os.path.join(rd, "parsed_outputs.csv"))
    return parsed


# ------------------------------------------------------------- run worker ---
def run_worker(cfg):
    os.makedirs(cfg.out_dir, exist_ok=True)
    indicator = os.path.join(cfg.out_dir, "ModelRunIndicator.txt")

    def ind(msg, append=True):
        with open(indicator, "a" if append else "w") as fh:
            fh.write(msg + "\n")

    ind("The number of model runs = %d" % cfg.num_runs, append=False)
    ind("Crop = %s" % cfg.crop_glue)
    ind("Model Name = WOFOST")

    # (1) catalog + RNG -> RandomMatrix (Uniform.r)
    names, matrix, _cat = generate_random_matrix(cfg)
    ind("Random parameter sets have been generated...")

    # (2) obs line (GLUE_multhr.r: obs_lines[task_id])
    obs_line = load_obs_line(cfg.obs_file, cfg.task_id)
    obs_units = s2.read_observations_units(cfg.obs_units_csv)
    obs_row_m = s2.build_obs_row_m(obs_line, obs_units)
    site = obs_line.get("Site")
    year = int(obs_line.get("HarvestYear"))

    ind("Model runs are starting...")

    # (3) per-run model output (ModelRun.r loop) + valid-set tracking
    valid_idx = []          # ParameterSetIndex (ModelRun.r)
    sim_rows = []
    if cfg.mode == "replay":
        run_dirs = replay_run_dirs(cfg)      # lexical order (BuildEvaluationFrame)
        # map lexical dir -> its numeric run index (RICE_04_%04d)
        for dname in run_dirs:
            parsed = replay_model_output(cfg, dname)
            sim_rows.append(s2.summarise_run(parsed, site, year))
        # RealRandomSets = matrix rows in NUMERIC run order for valid runs.
        # In replay every run is valid -> full matrix, numeric order 1..N.
        valid_idx = list(range(cfg.num_runs))
    else:  # live
        for i in range(cfg.num_runs):
            pv = {names[c]: matrix[i][c] for c in range(len(names))}
            parsed = live_model_output(cfg, i + 1, pv)
            sim_rows.append(s2.summarise_run(parsed, site, year))
            valid_idx.append(i)
    ind("Model run is finished...")

    # RealRandomSets_<R>.txt  (ModelRun.r) -- numeric run order of valid sets
    rrs_path = os.path.join(cfg.out_dir, "RealRandomSets_%d.txt" % cfg.round)
    write_real_random_sets(names, [matrix[i] for i in valid_idx], rrs_path)

    # (4) EvaluateFrame (BuildEvaluationFrame.r)
    ind("Bulding evaluation frames...")
    header, rows = s2.build_evaluation_frame(sim_rows, obs_row_m)
    eval_path = os.path.join(cfg.out_dir, "EvaluateFrame_%d.txt" % cfg.round)
    write_evaluate_frame(header, rows, eval_path)

    # (5) likelihood (LikelihoodCalculation.r -> IntegratedLikelihoodCalculation.r)
    ind("Likelihood calculation is starting...")
    gl_out = gl.run(eval_frame_path=eval_path,
                    variance_csv_path=cfg.variance_csv,
                    out_dir=cfg.out_dir,
                    round_of_glue=cfg.round,
                    crop_name=cfg.crop_glue)
    ind("Likelihood calculation is finished...")
    ind("The %s round of GLUE is finished."
        % ("first" if cfg.round == 1 else "second"))

    return {
        "RealRandomSets": rrs_path,
        "EvaluateFrame": eval_path,
        "IntegratedLikelihoodMatrix": gl_out["frame"],
        "IntegratedLikelihoodTreatment": gl_out["treatments"][0]
        if gl_out["treatments"] else None,
        "ModelRunIndicator": indicator,
        "obs_line": obs_line,
        "param_names": names,
    }
