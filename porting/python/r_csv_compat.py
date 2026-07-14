#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
r_csv_compat.py

Reproduce R's write.csv numeric serialization. R write.table/write.csv render a
numeric column via as.character(), i.e. the SHORTEST decimal string (<=15
significant digits) that round-trips to the same double, choosing fixed vs
scientific notation by whichever string is shorter (scipen = 0). This is NOT the
same as printf %g or format().

  as.character(1566000000) -> "1.566e+09"     (scientific is shorter)
  as.character(1546300800) -> "1546300800"    (fixed is shorter)
  as.character(19260.2047341237) -> "19260.2047341237"
  as.character(0.0) -> "0"

Verified against R as.character() for a batch of values.
"""


def r_as_character(x):
    """R as.character(double) for write.csv; None -> 'NA'."""
    if x is None:
        return "NA"
    xf = float(x)
    if xf != xf:            # NaN
        return "NA"
    if xf == 0.0:
        return "0"

    # minimal significant digits d (1..15) that round-trips
    d = 15
    for k in range(1, 16):
        if float("%.*e" % (k - 1, xf)) == xf:
            d = k
            break

    # scientific candidate (R style: stripped mantissa, signed 2-digit exponent)
    mant, exp = ("%.*e" % (d - 1, xf)).split("e")
    if "." in mant:
        mant = mant.rstrip("0").rstrip(".")
    ei = int(exp)
    sci = "%se%+03d" % (mant, ei)

    # fixed candidate with d significant digits
    dec = (d - 1 - ei) if ei < 0 else max(0, d - 1 - ei)
    fixed = "%.*f" % (dec, xf)
    if "." in fixed:
        fixed = fixed.rstrip("0").rstrip(".")

    # shorter wins; tie -> fixed (matches R scipen=0)
    return fixed if len(fixed) <= len(sci) else sci
