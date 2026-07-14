#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
likelihood_calculation.py

Faithful Python port of the R likelihood stage used by the GLUE worker:
  - reference_r/Calculation.r
  - reference_r/Combination.r
  - reference_r/IntegratedLikelihoodCalculation.r  (Steps 1-5)

Design principle: reproduce the CURRENT R behavior exactly, including the parts
that look mathematically odd. Do NOT "fix" anything.

Reproduced quirks (see the R sources for line-by-line correspondence):
  * Calculation() returns a LOG-likelihood:
        log(Constant) - 0.5*log(2*pi*Var) - (M-S)^2/(2*Var)      (Calculation.r:11)
  * Combination() MULTIPLIES the per-measurement (log-)likelihood columns
    together instead of summing them.                            (Combination.r:19)
  * "-99" is treated as missing (NA) before the calculation.     (ILC.r:116-117)
  * After building the per-measurement matrix, any NA cell is replaced by 1
    (a numeric one), and that 1 participates in the product.     (ILC.r:145)
  * Measurement column order = row order in MeasurementVariance_All.csv, filtered
    by Flag (Round 4 keeps Flag == 1 or Flag == 2).              (ILC.r:58-73)
  * Output file layouts mirror R write.table():
        IntegratedLikelihoodMatrix_Frame_<R>.txt  -> every cell quoted,
            col.names = FALSE (first written line is the NAMES row).
        IntegratedLikelihoodTreatment_<R>_<t>.txt -> header quoted,
            data rows unquoted, col.names = TRUE.

Numbers are emitted with "%.15g", matching R's as.character()/write.table()
15-significant-digit rendering closely enough for round-trip; the regression
test compares numerically (atol/rtol) rather than byte-for-byte.
"""

import math
import os
import csv

# ------------------------------------------------------------------ constants
CONSTANT = 10000.0          # Calculation.r: Constant = 10000
MISSING_SENTINEL = -99.0    # ILC.r: values equal to -99 become NA
NA_FILL = 1                 # ILC.r:145  NA -> 1 (integer)


# ============================================================ input parsing ==
def _strip_quotes(tok):
    if len(tok) >= 2 and tok[0] == '"' and tok[-1] == '"':
        return tok[1:-1]
    return tok


def _parse_cell(tok):
    """Return float, or None for R's NA. Empty string is also treated as NA."""
    t = _strip_quotes(tok).strip()
    if t == "" or t == "NA":
        return None
    return float(t)


def read_evaluate_frame(path):
    """
    Read an R write.table()-produced EvaluateFrame_<R>.txt.
    Whitespace separated, header row is quoted.

    Returns (header_names, rows) where rows is a list of lists aligned to header;
    numeric cells are float, NA cells are None.
    """
    with open(path, "r") as fh:
        lines = fh.read().splitlines()
    if not lines:
        raise ValueError("Empty EvaluateFrame: " + path)

    header = [_strip_quotes(t) for t in lines[0].split()]
    rows = []
    for ln in lines[1:]:
        if ln.strip() == "":
            continue
        toks = ln.split()
        rows.append([_parse_cell(t) for t in toks])
    return header, rows


def read_measurement_variance(path):
    """
    Read MeasurementVariance_All.csv (comma separated, has a header).
    Columns: Name,STD,Variance,CV,Flag,Description

    Returns an ordered list of dicts preserving file row order:
        {"Name": str, "Variance": float|None, "CV": float|None, "Flag": int}
    """
    out = []
    with open(path, "r", newline="") as fh:
        reader = csv.DictReader(fh)
        for r in reader:
            def num(key):
                v = (r.get(key) or "").strip()
                return None if v == "" or v.upper() == "NA" else float(v)
            flag_raw = (r.get("Flag") or "").strip()
            out.append({
                "Name": (r.get("Name") or "").strip(),
                "Variance": num("Variance"),
                "CV": num("CV"),
                "Flag": None if flag_raw == "" else int(float(flag_raw)),
            })
    return out


# ==================================================== core computations (R) ==
def calculation(sim, meas, var):
    """
    Port of Calculation.r (element-wise, log scale).

        log(Constant) - 0.5*log(2*pi*Var) - (Measurement - Simulation)^2 / (2*Var)

    Any NA (None) operand -> None, mirroring R's NA propagation.
    """
    if sim is None or meas is None or var is None:
        return None
    return (math.log(CONSTANT)
            - 0.5 * math.log(2.0 * math.pi * var)
            - (meas - sim) ** 2 / (2.0 * var))


def _na_if_sentinel(x):
    """ILC.r:116-117  ifelse(x == -99, NA, x)."""
    if x is None:
        return None
    return None if x == MISSING_SENTINEL else x


def select_measurement_names(var_rows, round_of_glue, crop_name="RICE"):
    """
    Port of ILC.r:51-98 measurement selection.

    Round 4 keeps rows whose Flag is 1 or 2; other rounds keep Flag == round.
    The CropName in {BA, RI, WH} branch would zero PD1T/PWAM flags; for the
    active pipeline CropName == "RICE" so that branch is inert (documented here).
    Evaluate_output.txt is an empty stub in the pipeline, so the PD1P/HWAH
    renames never trigger; not reproduced.
    """
    # ILC.r:51-56 -- inert for CropName == "RICE"
    if crop_name in ("BA", "RI", "WH"):
        for row in var_rows:
            if row["Name"] in ("PD1T", "PWAM"):
                row["Flag"] = 0

    names = []
    for row in var_rows:
        flag = row["Flag"]
        if round_of_glue == 4:
            if flag == 1 or flag == 2:
                names.append(row["Name"])
        else:
            if flag == round_of_glue:
                names.append(row["Name"])
    return names


def integrated_likelihood(header, rows, var_rows,
                          round_of_glue=4, crop_name="RICE"):
    """
    Port of IntegratedLikelihoodCalculation.r Steps 1-5.

    Returns a dict with everything needed to write both golden output files:
        treatment      : list[int]              (X.RUN column)
        meas_names      : list[str]
        meas_columns    : dict name -> list      (per-measurement, NA already -> NA_FILL)
        combined        : list                   (IntegratedCombinedLikelihood)
        treatment_number: int
    """
    col = {name: i for i, name in enumerate(header)}

    # Step 1: treatments (ILC.r:11-13). X.RUN column is column 1 of Evaluation.
    treatment = [int(r[0]) for r in rows]
    treatment_number = max(treatment)

    var_by_name = {row["Name"]: row for row in var_rows}
    meas_names = select_measurement_names(var_rows, round_of_glue, crop_name)

    # Step 3: per-measurement log-likelihood columns.
    meas_columns = {}
    for name in meas_names:
        s_idx = col[name + "S"]
        m_idx = col[name + "M"]
        vr = var_by_name[name]

        column = []
        for r in rows:
            sim = _na_if_sentinel(r[s_idx])
            meas = _na_if_sentinel(r[m_idx])

            # ILC.r:119-126  variance selection
            if vr["CV"] is None:
                var = vr["Variance"]                       # constant column value
            else:
                var = None if meas is None else (meas * vr["CV"]) ** 2

            column.append(calculation(sim, meas, var))
        meas_columns[name] = column

    # ILC.r:145  NA -> 1  (applies to the whole per-measurement matrix)
    for name in meas_names:
        meas_columns[name] = [NA_FILL if v is None else v
                              for v in meas_columns[name]]

    # Step 4: Combination() -- product across measurement columns (Combination.r).
    n = len(rows)
    combined = [1.0] * n
    if meas_names:
        # start from the first measurement column, multiply the rest in
        for i in range(n):
            acc = meas_columns[meas_names[0]][i]
            for name in meas_names[1:]:
                acc = acc * meas_columns[name][i]
            combined[i] = acc

    return {
        "treatment": treatment,
        "meas_names": meas_names,
        "meas_columns": meas_columns,
        "combined": combined,
        "treatment_number": treatment_number,
    }


# ========================================================= output rendering ==
def _fmt(x):
    """Render a number the way R's write.table/as.character does (15 sig digits)."""
    if isinstance(x, int):
        return "%d" % x
    # integer-valued float -> no decimals (R prints 1, not 1.0)
    if float(x).is_integer() and abs(x) < 1e15:
        return "%d" % int(x)
    return "%.15g" % x


def write_matrix_frame(result, path):
    """
    Reproduce IntegratedLikelihoodMatrix_Frame_<R>.txt:
      character matrix, write.table(quote=TRUE, col.names=FALSE, row.names=FALSE).
      First written line is the NAMES row; columns are
      [Treatment, <meas_names...>].
    """
    names = ["Treatment"] + result["meas_names"]
    n = len(result["treatment"])
    with open(path, "w") as fh:
        # names row (quoted), because col.names = FALSE puts it in the body
        fh.write(" ".join('"%s"' % nm for nm in names) + "\n")
        for i in range(n):
            cells = ['"%s"' % _fmt(result["treatment"][i])]
            for nm in result["meas_names"]:
                cells.append('"%s"' % _fmt(result["meas_columns"][nm][i]))
            fh.write(" ".join(cells) + "\n")


def write_treatment_file(result, path, treatment_id=1):
    """
    Reproduce IntegratedLikelihoodTreatment_<R>_<t>.txt for one treatment:
      write.table(quote=TRUE default -> only the header is quoted for a numeric
      data.frame; data rows unquoted), col.names=TRUE, row.names=FALSE.
      Columns: [Treatment, <meas_names...>, IntegratedCombinedLikelihood].
      Rows selected where treatment == treatment_id (ILC.r:185-201).
    """
    names = ["Treatment"] + result["meas_names"] + ["IntegratedCombinedLikelihood"]
    with open(path, "w") as fh:
        fh.write(" ".join('"%s"' % nm for nm in names) + "\n")
        for i, t in enumerate(result["treatment"]):
            if t != treatment_id:
                continue
            cells = [_fmt(t)]
            for nm in result["meas_names"]:
                cells.append(_fmt(result["meas_columns"][nm][i]))
            cells.append(_fmt(result["combined"][i]))
            fh.write(" ".join(cells) + "\n")


# ================================================================== driver ===
def run(eval_frame_path, variance_csv_path, out_dir,
        round_of_glue=4, crop_name="RICE"):
    """
    Full port: read inputs, compute, write both golden-shaped output files.
    Returns the paths written, per treatment for the treatment file.
    """
    os.makedirs(out_dir, exist_ok=True)
    header, rows = read_evaluate_frame(eval_frame_path)
    var_rows = read_measurement_variance(variance_csv_path)
    result = integrated_likelihood(header, rows, var_rows,
                                   round_of_glue=round_of_glue,
                                   crop_name=crop_name)

    frame_path = os.path.join(
        out_dir, "IntegratedLikelihoodMatrix_Frame_%d.txt" % round_of_glue)
    write_matrix_frame(result, frame_path)

    treatment_paths = []
    for t in range(1, result["treatment_number"] + 1):
        tp = os.path.join(
            out_dir,
            "IntegratedLikelihoodTreatment_%d_%d.txt" % (round_of_glue, t))
        write_treatment_file(result, tp, treatment_id=t)
        treatment_paths.append(tp)

    return {"frame": frame_path, "treatments": treatment_paths, "result": result}


if __name__ == "__main__":
    HERE = os.path.dirname(os.path.abspath(__file__))
    PORTING = os.path.dirname(HERE)
    out = run(
        eval_frame_path=os.path.join(PORTING, "fixture", "EvaluateFrame_4.txt"),
        variance_csv_path=os.path.join(PORTING, "reference_r",
                                       "MeasurementVariance_All.csv"),
        out_dir=os.path.join(HERE, "output"),
    )
    print("Wrote:", out["frame"])
    for p in out["treatments"]:
        print("Wrote:", p)
