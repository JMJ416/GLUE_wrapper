#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
r_serialization.py

Reproduce R yaml::write_yaml / as.yaml number formatting so a Python-written
rice.yaml carries the SAME (rounded) values PCSE would read from the R-written
file. Used by glue_worker's PRIMARY parity ("rcompat") serialization mode.

Empirically determined from R (yaml pkg, precision = getOption("digits") = 7):
  * normal magnitude (1e-4 <= |x| < 1e7):
        round to 7 DECIMAL places, strip trailing zeros, keep at least ".0".
        e.g. 1586.0961239785 -> "1586.096124";  12.3304710201919 -> "12.330471";
             700 -> "700.0";  -99 -> "-99.0"
  * otherwise (|x| >= 1e7 or 0 < |x| < 1e-4):
        scientific with a 7-digit mantissa, stripped, 2-digit signed exponent.
        e.g. 1e7 -> "1.0e+07";  123456789.987 -> "1.2345679e+08";
             1.234567e-5 -> "1.234567e-05"
  * 0 -> "0.0"
Every numeric (R has no int/double distinction in YAML) is rendered this way.

Faithfulness is not assumed: run_stage6.py --check-serialize compares a
Python-rcompat-serialized injected rice.yaml against the actual R write_yaml
output value-by-value (must be 0 diffs).
"""

import math
import yaml


def r_number(x):
    """Return R write_yaml's string form of a numeric value."""
    xf = float(x)
    if math.isnan(xf):
        return ".nan"
    if math.isinf(xf):
        return ".inf" if xf > 0 else "-.inf"
    if xf == 0.0:
        return "0.0"
    ax = abs(xf)
    if 1e-4 <= ax < 1e7:
        s = "%.7f" % xf
        if "." in s:
            s = s.rstrip("0")
            if s.endswith("."):
                s += "0"
        return s
    # scientific, 7-digit mantissa
    s = "%.7e" % xf
    mant, exp = s.split("e")
    if "." in mant:
        mant = mant.rstrip("0")
        if mant.endswith("."):
            mant += "0"
    return "%se%+03d" % (mant, int(exp))


class RDumper(yaml.SafeDumper):
    """SafeDumper emitting numbers with R write_yaml formatting."""
    pass


def _repr_float(dumper, value):
    return dumper.represent_scalar("tag:yaml.org,2002:float", r_number(value))


def _repr_int(dumper, value):
    # R has no integer YAML type -> render like a double (".0")
    return dumper.represent_scalar("tag:yaml.org,2002:float", r_number(value))


RDumper.add_representer(float, _repr_float)
RDumper.add_representer(int, _repr_int)


def dump(structure, path):
    """Write `structure` to `path` with R-compatible number serialization."""
    with open(path, "w") as fh:
        yaml.dump(structure, fh, Dumper=RDumper, default_flow_style=False,
                  sort_keys=False, allow_unicode=True)


def dump_str(structure):
    return yaml.dump(structure, Dumper=RDumper, default_flow_style=False,
                     sort_keys=False, allow_unicode=True)
