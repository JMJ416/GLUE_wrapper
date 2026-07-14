#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""
read_param_catalog.py

Faithful Python port of nodes/model/ReadParamCatalog.r :: load_glue_catalog_xlsx.
Reads the GLUE parameter catalog from WOFOST.xlsx. Reproduces the CURRENT R
behavior exactly (do NOT "fix" anything).

Dependency: openpyxl (xlsx reader). This mirrors R's readxl::read_excel, which
returns only the non-empty data rows (trailing all-empty rows are dropped) --
reproduced here by skipping fully-empty rows.

R behaviors reproduced (ReadParamCatalog.r):
  * sheets: "major parameters" then "candidate parameters" (row-bound in order),
    plus "variables".                                        (param_sheets order)
  * column names normalised: tolower(gsub("\\s+"," ", trimws(name))).   (norm)
  * getcol(): find a column whose (normalised) name CONTAINS the pattern
    (case-insensitive), return trimmed string cells.          (getcol)
  * num_first(): first number matched by
        [-+]?[0-9]*\.?[0-9]+([eE][-+]?\d+)?      in the cell string.    (num_first)
  * num_last(): last number matched by the same regex.                 (num_last)
  * lower   = num_first(lower_bound_col)
  * upper   = num_first(upper_bound_col); where NA -> num_last(lower_bound_col)
  * default = num_first(default_col);     where NA -> (lower+upper)/2
  * validity: reject rows with NA lower/upper, lower>=upper, or empty name.
  * flag    = "P" for every parameter.
  * variables: column "name of the simulated variable"; unique, non-empty.
"""

import re

try:
    import openpyxl
except ImportError as _e:  # pragma: no cover
    raise ImportError(
        "read_param_catalog requires openpyxl (pip install openpyxl)") from _e


PARAM_SHEETS = ("major parameters", "candidate parameters")
VARS_SHEET = "variables"

_NUM_RE = re.compile(r"[-+]?[0-9]*\.?[0-9]+([eE][-+]?\d+)?")


# --------------------------------------------------------------------------- #
def _norm_name(name):
    """R norm(): tolower(gsub('\\s+',' ', trimws(name)))."""
    if name is None:
        return ""
    s = str(name).strip()
    s = re.sub(r"\s+", " ", s)
    return s.lower()


def _r_as_character(x):
    """
    Mirror R as.character() for the values readxl would hand to num_first().
    Numeric cells become their plain string form (no trailing '.0' for integers),
    matching as.character(1800)->'1800', as.character(12.5)->'12.5'.
    """
    if x is None:
        return None
    if isinstance(x, bool):
        return "TRUE" if x else "FALSE"
    if isinstance(x, int):
        return str(x)
    if isinstance(x, float):
        if x.is_integer():
            return str(int(x))
        return repr(x)
    return str(x).strip()


def _num_first(cell):
    s = _r_as_character(cell)
    if s is None:
        return None
    m = _NUM_RE.search(s)
    return float(m.group(0)) if m else None


def _num_last(cell):
    s = _r_as_character(cell)
    if s is None:
        return None
    matches = list(_NUM_RE.finditer(s))
    return float(matches[-1].group(0)) if matches else None


def _read_sheet_rows(wb, sheet_name):
    """
    Return (headers_normalised, data_rows) for a sheet, dropping fully-empty
    rows to mirror readxl::read_excel's used-range behavior.
    """
    ws = wb[sheet_name]
    rows = list(ws.iter_rows(values_only=True))
    if not rows:
        return [], []
    headers = [_norm_name(h) for h in rows[0]]
    data = []
    for r in rows[1:]:
        if all(c is None or (isinstance(c, str) and c.strip() == "") for c in r):
            continue  # skip fully-empty row (readxl drops these)
        data.append(r)
    return headers, data


def _getcol(headers, data, patterns, required=True):
    """
    R getcol(): pick the first column whose normalised name CONTAINS any pattern
    (case-insensitive substring). Return the trimmed string cells (or None list).
    """
    pats = [patterns] if isinstance(patterns, str) else patterns
    for pat in pats:
        pl = pat.lower()
        for idx, h in enumerate(headers):
            if pl in h:
                return [(_r_as_character(row[idx]) if idx < len(row) else None)
                        for row in data]
    if required:
        raise ValueError("Missing column: " + " | ".join(pats))
    return [None] * len(data)


# --------------------------------------------------------------------------- #
def load_glue_catalog_xlsx(xlsx_path,
                           param_sheets=PARAM_SHEETS,
                           vars_sheet=VARS_SHEET):
    """
    Port of load_glue_catalog_xlsx. Returns a dict with:
        param_names, lower, upper, default, flag, glue_vars, param_table
    """
    wb = openpyxl.load_workbook(xlsx_path, data_only=True, read_only=True)

    # case-insensitive exact sheet-name resolution (R pick(): ^label$)
    def pick(label):
        for s in wb.sheetnames:
            if s.lower() == label.lower():
                return s
        return None

    ps = [pick(s) for s in param_sheets]
    ps = [s for s in ps if s is not None]
    vs = pick(vars_sheet)
    if not ps or vs is None:
        raise ValueError("Required sheets not found in: " + xlsx_path)

    # merge parameter sheets in order (rbind)
    all_headers = None
    param_rows = []
    per_sheet = []
    for s in ps:
        headers, data = _read_sheet_rows(wb, s)
        per_sheet.append((headers, data))
        param_rows.extend([(headers, r) for r in data])

    # getcol runs per-sheet on identical schemas; emulate rbind by concatenating
    pname, lraw, uraw, draw = [], [], [], []
    for headers, data in per_sheet:
        pname += _getcol(headers, data, "name of the parameter")
        lraw += _getcol(headers, data, "lower bound")
        uraw += _getcol(headers, data, "upper bound")
        draw += _getcol(headers, data, "default", required=False)

    lower = [_num_first(x) for x in lraw]
    upper = [_num_first(x) for x in uraw]
    # upper fallback: num_last(lower raw) where NA
    for i in range(len(upper)):
        if upper[i] is None:
            upper[i] = _num_last(lraw[i])
    # default fallback: (lower+upper)/2 where NA
    default = [_num_first(x) for x in draw]
    for i in range(len(default)):
        if default[i] is None:
            if lower[i] is not None and upper[i] is not None:
                default[i] = (lower[i] + upper[i]) / 2.0
            else:
                default[i] = None

    # validity: reject NA bounds, lower>=upper, empty name
    bad = []
    for i in range(len(pname)):
        nm = (pname[i] or "").strip()
        if (lower[i] is None or upper[i] is None
                or lower[i] >= upper[i] or nm == ""):
            bad.append(i + 1)
    if bad:
        raise ValueError("Invalid parameter rows: " + ", ".join(map(str, bad)))

    flag = ["P"] * len(pname)

    # variables sheet
    vheaders, vdata = _read_sheet_rows(wb, vs)
    vcol_idx = None
    for idx, h in enumerate(vheaders):
        if "name of the simulated variable" in h:
            vcol_idx = idx
            break
    if vcol_idx is None:
        raise ValueError("Variables sheet must have a simulated-variable column")
    seen = []
    for r in vdata:
        v = _r_as_character(r[vcol_idx]) if vcol_idx < len(r) else None
        if v is not None and v.strip() != "" and v not in seen:
            seen.append(v)
    glue_vars = seen

    param_table = [
        {"name": pname[i], "lower": lower[i], "upper": upper[i],
         "default": default[i], "flag": "P"}
        for i in range(len(pname))
    ]

    return {
        "param_names": [p.strip() if isinstance(p, str) else p for p in pname],
        "lower": lower,
        "upper": upper,
        "default": default,
        "flag": flag,
        "glue_vars": glue_vars,
        "param_table": param_table,
    }
