#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
output_processing.py

Faithful Python port of the GLUE worker's "output -> evaluation frame" stage:
  - nodes/model/OutputProcessing.r   (parse_PCSE + OutputProcessing)
  - nodes/model/BuildEvaluationFrame.r

Design principle (same as stage 1): reproduce the CURRENT R behavior exactly,
including logic that looks odd. Do NOT "fix" anything.

Key R behaviors reproduced (line refs to nodes/model/*.r):

parse_PCSE (OutputProcessing.r:12-66)
  * Columns picked case-insensitively: day|date, dvs, tagp, wso.
        (NOTE: 260216 change -> Grain_Yield comes from the "wso" column, i.e. WSO.)
  * Biomass      = TAGP (daily)          OutputProcessing.r:60
  * Grain_Yield  = WSO  (daily)          OutputProcessing.r:61 (col_pick "^wso$")
  * Date_BBCH55  = which(dvs >= 1)[1]    OutputProcessing.r:50  <-- 1-BASED ROW INDEX,
  * Date_BBCH90  = which(dvs >= 2)[1]    OutputProcessing.r:51      NOT format(date,"%j").
    These are broadcast as constant columns over every daily row.

OutputProcessing (OutputProcessing.r:69-115)
  * Appends an end-of-year (Dec-31) snapshot row that copies the LAST value of
    each column, if a Dec-31 row is not already present.   OutputProcessing.r:94-110
  * Missing output.csv -> a single placeholder row with Biomass=-99,
    Grain_Yield=-99, Date_BBCH55=-99, Date_BBCH90=-99.     OutputProcessing.r:78-92

BuildEvaluationFrame (BuildEvaluationFrame.r)
  * Observation (M) columns are built from a single obs_line + Observations.csv
    units, in Observations.csv row order.                  BuildEvaluationFrame.r:68-81
      - BBCH* names: date "dd/mm/yyyy" -> DOY via strftime %j.  as_doy (L47-55)
      - Grain*/*mass* names: kept ONLY when the unit matches "^g m-2$"; the value
        is returned RAW (no g/m2->kg/ha conversion despite the name/comment).
        Non-matching units return NULL in R, which DROPS that M column entirely.
        as_kgha (L56-60)  ->  Grain_Number(m-2), ProteinContentGrain(%),
        N_in_biomassHarvest(%) are dropped; Biomass and Grain_Yield are kept.
  * Simulation (S) columns per run (.summarise_run_generic, L140-170):
      present = intersect(var_order, names(parsed_outputs))
      var_order = c("Date_BBCH55","Date_BBCH90","Grain_Yield","Biomass")
      aggregation (.default_agg_for, L115-124):
        - names starting with "Date" -> .first_scalar  (first non-NA unique)
        - everything else           -> .last_non_na    (last non-NA)
  * merge key = c("Site","HarvestYear").                   BuildEvaluationFrame.r:193-207
  * Final columns: X.RUN, RUN, <M cols in obs order>, <S cols in var_order>.
                                                            BuildEvaluationFrame.r:200-215
"""

import csv
import math
import os
import re
from datetime import datetime

MISSING = -99


# =============================================================== utilities ===
def _coalesce_num(x):
    """BuildEvaluationFrame.r:44  .coalesce_num -> numeric or None(NA)."""
    if x is None:
        return None
    s = str(x).strip()
    if s == "" or s.upper() == "NA":
        return None
    try:
        return float(s)
    except ValueError:
        return None


def _doy(date_str, fmt="%d/%m/%Y"):
    """.doy(parse_date(x)) -> integer day-of-year, or None on unparsable/NA."""
    if date_str is None:
        return None
    s = str(date_str).strip()
    if s == "" or s.upper() == "NA":
        return None
    try:
        return int(datetime.strptime(s, fmt).strftime("%j"))
    except ValueError:
        return None


# =========================================================== parse_PCSE ======
def parse_pcse(rows, colnames):
    """
    Port of parse_PCSE (OutputProcessing.r:12-66).

    `rows`     : list of dict rows from a PCSE output.csv (already parsed by csv)
    `colnames` : original header names (order preserved)

    Returns a list of "daily" dict rows with keys:
        Date, Biomass, Grain_Yield, Date_BBCH55, Date_BBCH90
    """
    lower = {c.lower().strip(): c for c in colnames}

    def pick(patterns, required=True):
        for rx in patterns:
            for lc, orig in lower.items():
                if re.search(rx, lc, re.IGNORECASE):
                    return orig
        if required:
            raise ValueError("Missing required column matching: " + " | ".join(patterns))
        return None

    day_col = pick([r"^day$", r"^date$"])
    dvs_col = pick([r"^dvs$"])
    tagp_col = pick([r"^tagp$"])
    wso_col = pick([r"^wso$"])            # 260216: twso -> wso

    dvs = [_coalesce_num(r[dvs_col]) for r in rows]
    tagp = [_coalesce_num(r[tagp_col]) for r in rows]
    wso = [_coalesce_num(r[wso_col]) for r in rows]
    dates = [r[day_col] for r in rows]

    # BBCH markers: FIRST ROW INDEX (1-based) where dvs >= threshold. NOT a DOY.
    def first_index_ge(seq, thr):
        for i, v in enumerate(seq):
            if v is not None and v >= thr:
                return i + 1          # R which(...)[1] is 1-based
        return None                   # R which(...)[1] -> NA if none

    bbch55 = first_index_ge(dvs, 1)
    bbch90 = first_index_ge(dvs, 2)

    daily = []
    for i in range(len(rows)):
        daily.append({
            "Date": dates[i],
            "Biomass": tagp[i],
            "Grain_Yield": wso[i],
            "Date_BBCH55": bbch55,     # constant column
            "Date_BBCH90": bbch90,     # constant column
        })
    return daily


def _year_of(date_str):
    """Best-effort year extraction for the Dec-31 snapshot (max(Date))."""
    if date_str is None:
        return None
    s = str(date_str).strip()
    for fmt in ("%Y-%m-%d", "%d/%m/%Y", "%Y/%m/%d", "%Y%m%d"):
        try:
            return datetime.strptime(s, fmt).year
        except ValueError:
            continue
    m = re.search(r"(\d{4})", s)
    return int(m.group(1)) if m else None


def output_processing(output_csv_path):
    """
    Port of OutputProcessing() (OutputProcessing.r:69-115) producing the
    parsed_outputs table (list of dict rows). Missing file -> placeholder row.
    """
    if not os.path.exists(output_csv_path):
        return [{
            "Date": None, "Biomass": MISSING, "Grain_Yield": MISSING,
            "Date_BBCH55": MISSING, "Date_BBCH90": MISSING,
        }]

    with open(output_csv_path, "r", newline="") as fh:
        reader = csv.DictReader(fh)
        cols = reader.fieldnames
        rows = list(reader)

    daily = parse_pcse(rows, cols)

    # NOTE on the Dec-31 end-of-year snapshot (OutputProcessing.r:94-110):
    # In R that append is DEAD CODE and never runs. parse_PCSE builds `dates`
    # via  dates <- ifelse(!is.na(d1), d1, d2)  (OutputProcessing.r:44) and R's
    # ifelse() STRIPS the POSIXct class, so daily$Date is a plain numeric vector.
    # Then  yr_end <- as.integer(format(max(daily$Date), "%Y"))  errors on a
    # numeric (format() has no "%Y" for numerics) -> caught by tryCatch -> NA,
    # so `if (!is.na(yr_end))` is FALSE and no row is appended. Verified by
    # running the real R OutputProcessing on a sample output.csv (301 data rows
    # in, 301 out, last date unchanged). We reproduce that behavior: NO append.
    # (Removing the class-strip / adding Dec-31 would be a FIX, not parity.)
    return daily


# ================================================= observation (M) columns ===
def read_observations_units(obs_csv_path):
    """
    Read Observations.csv (semicolon separated).  Returns an ordered list of
    (Parameter, Unit) preserving file row order.  BuildEvaluationFrame.r:27-39
    """
    out = []
    with open(obs_csv_path, "r", newline="") as fh:
        reader = csv.DictReader(fh, delimiter=";")
        # normalise header names (trim)
        for r in reader:
            rr = { (k.strip() if k else k): (v.strip() if isinstance(v, str) else v)
                   for k, v in r.items() }
            out.append((rr.get("Parameter"), rr.get("Unit")))
    return out


def build_obs_row_m(obs_line, units):
    """
    Port of the ObsRowM construction (BuildEvaluationFrame.r:62-82).

    obs_line : dict of the single observation row (column -> string value)
    units    : ordered list of (Parameter, Unit) from Observations.csv

    Returns an ordered dict {<name>M: value|None} exactly as R would, i.e.:
      * BBCH*  -> DOY (date parsed) or numeric passthrough
      * Grain*/*mass* -> raw numeric ONLY if unit ~ "^g m-2$", else the column is
        omitted entirely (mirrors R assigning NULL, which drops the element).
    """
    unit_map = {p: u for (p, u) in units if p is not None}
    m = {}  # insertion order preserved (Python 3.7+)

    for name, unit in units:
        if name is None:
            continue
        if "BBCH" in name:
            # as_doy (L47-55)
            if unit is not None and re.search(r"dd/mm/yyyy", unit, re.IGNORECASE):
                val = _doy(obs_line.get(name))
            else:
                val = _coalesce_num(obs_line.get(name))
            m[name + "M"] = val
        elif ("Grain" in name) or ("mass" in name):
            # as_kgha (L56-60): keep only if unit matches ^g\s*m-2$, RAW value
            v = _coalesce_num(obs_line.get(name))
            if unit is not None and re.search(r"^g\s*m-2$", unit):
                m[name + "M"] = v
            # else: R returns NULL -> element not created (dropped)
        # other names (e.g. HarvestDate) -> no M column
    return m


# ================================================= simulation (S) columns ====
VAR_ORDER = ["Date_BBCH55", "Date_BBCH90", "Grain_Yield", "Biomass"]


def _first_scalar(vec):
    """.first_scalar (L105-109): first unique non-NA value."""
    seen = [v for v in vec if v is not None]
    if not seen:
        return None
    # R unique() preserves first-seen order; take [1]
    return seen[0]


def _last_non_na(vec):
    """.last_non_na (L110-114): last non-NA value."""
    idx = [i for i, v in enumerate(vec) if v is not None]
    if not idx:
        return None
    return vec[max(idx)]


def _apply_agg(varname, vec):
    """.default_agg_for + .apply_agg (L115-124)."""
    if varname.startswith("Date"):
        return _first_scalar(vec)
    return _last_non_na(vec)


def summarise_run(parsed_rows, site, harvest_year):
    """
    Port of .summarise_run_generic (BuildEvaluationFrame.r:140-170).
    Returns {"Site":.., "HarvestYear":.., "<var>S": value, ...} in var_order.
    """
    present = [v for v in VAR_ORDER if any(v in r for r in parsed_rows)]
    out = {"Site": str(site), "HarvestYear": int(harvest_year)}
    for v in present:
        col = [r.get(v) for r in parsed_rows]
        out[v + "S"] = _apply_agg(v, col)
    return out


def build_evaluation_frame(sim_rows, obs_row_m):
    """
    Port of the merge + assembly (BuildEvaluationFrame.r:172-215).

    sim_rows  : list of summarise_run() dicts (one per model run), in run order
    obs_row_m : ordered dict of M columns from build_obs_row_m

    Returns (header, rows):
      header = ["X.RUN","RUN", <M cols in obs order>, <S cols in var order>]
      rows   = list of lists aligned to header
    """
    m_cols = list(obs_row_m.keys())
    s_cols = [v + "S" for v in VAR_ORDER]

    header = ["X.RUN", "RUN"] + m_cols + s_cols
    rows = []
    for j, sr in enumerate(sim_rows, start=1):
        row = [1, j]
        for mc in m_cols:
            row.append(obs_row_m[mc])
        for sc in s_cols:
            row.append(sr.get(sc))
        rows.append(row)
    return header, rows
