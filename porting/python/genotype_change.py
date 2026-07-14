#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
genotype_change.py

Faithful Python port of nodes/model/GenotypeChange.r (WOFOST crop YAML parameter
injection). Reproduces the CURRENT R behavior exactly, including quirks. Do NOT
"fix" anything.

R reference (GenotypeChange.r) and the behaviors reproduced here:

  * The crop file is DIR_EXEC/<crop_name>.yaml (e.g. rice.yaml). Only the
    selected variety subtree is edited:
        v <- y$CropParameters$Varieties[[variety_name]]      (GenotypeChange.r:61-62)
    and written back in place, overwriting the same file (no backup).
        yaml::write_yaml(y, crop_path)                        (GenotypeChange.r:85)

  * update_by_key (GenotypeChange.r:11-55) -- recursive, case-INSENSITIVE key
    search that changes the FIRST element of the matched value:
      - keys compared with toupper() on both sides.
      - a "direct hit" fires ONLY when the matched value is.list() AND length>=1,
        and it replaces v[[1]] (the first element), leaving unit/description/other
        elements untouched. A matched key whose value is a SCALAR is NOT changed
        (quirk: is.list(scalar) is FALSE).                    (GenotypeChange.r:19-27)
      - DFS: at each mapping, iterate keys in order; for each key check the direct
        hit first, then recurse into its child; return on the FIRST hit.
      - unnamed lists (arrays) are recursed element-by-element. (GenotypeChange.r:43-52)
        (R's post-loop "also handle unnamed lists" pass over a NAMED list is a
        redundant no-op -- it re-descends the same children and can find nothing
        new once the named pass returned no hit -- so it is intentionally omitted.)

  * Values to inject come as a named numeric vector; keys are upper-cased and
    trimmed; lookup is case-insensitive.                      (GenotypeChange.r:64-68)

R's is.list() is TRUE for BOTH mappings (dict) and sequences (list); v[[1]] is the
first element positionally. We mirror that: a dict value's "first element" is the
value of its first key (insertion order).
"""

import copy
import yaml


# --------------------------------------------------------------------------- #
def _is_r_list(x):
    """R is.list(): TRUE for a mapping (dict) or a sequence (list)."""
    return isinstance(x, (dict, list))


def _get_first(container):
    """v[[1]] -- first element of a dict (first key's value) or list."""
    if isinstance(container, list):
        return container[0]
    # dict: first key by insertion order
    first_key = next(iter(container))
    return container[first_key]


def _set_first(container, value):
    """v[[1]] <- value -- set first element in place."""
    if isinstance(container, list):
        container[0] = value
    else:
        first_key = next(iter(container))
        container[first_key] = value


def update_by_key(node, key_up, new_val):
    """
    Port of update_by_key (GenotypeChange.r:11-55).

    Mutates `node` in place when a hit occurs (like R rebinding node[[nm]]).
    Returns (hit: bool, hit_path: list|None, old: value|None).
    """
    if not _is_r_list(node):
        return False, None, None

    if isinstance(node, dict):
        for nm in list(node.keys()):
            # direct hit on this key's name (case-insensitive)
            if nm.upper() == key_up:
                v = node[nm]
                if _is_r_list(v) and len(v) >= 1:
                    old_val = _get_first(v)
                    _set_first(v, new_val)
                    node[nm] = v
                    return True, [nm], old_val
                # matched name but scalar value -> NOT changed; fall through
            # recurse into child
            child = node[nm]
            if _is_r_list(child):
                hit, path, old = update_by_key(child, key_up, new_val)
                if hit:
                    node[nm] = child
                    return True, [nm] + (path or []), old
        return False, None, None

    # unnamed list (array): recurse into each element
    for i, child in enumerate(node):
        if _is_r_list(child):
            hit, path, old = update_by_key(child, key_up, new_val)
            if hit:
                node[i] = child
                return True, ["[%d]" % (i + 1)] + (path or []), old
    return False, None, None


# --------------------------------------------------------------------------- #
def genotype_change(y, param_values, variety_name, crop_name="rice"):
    """
    Port of GenotypeChange() core (GenotypeChange.r:6-86), operating on an
    already-loaded YAML structure `y` (dict). Returns (new_y, changed) where
    `changed` maps upper-cased key -> {"old":.., "new":.., "path": "..."}.

    `param_values` : mapping name -> numeric value (order preserved).
    """
    y = copy.deepcopy(y)
    varieties = y["CropParameters"]["Varieties"]
    v = varieties.get(variety_name)

    # case-insensitive value lookup, upper-cased trimmed target keys
    lut = {str(k).strip().upper(): float(val) for k, val in param_values.items()}
    target_keys = [str(k).strip().upper() for k in param_values.keys()]

    changed = {}
    for k in target_keys:
        new_val = float(lut[k])
        hit, path, old = update_by_key(v, k, new_val)
        if hit:
            changed[k] = {
                "old": old,
                "new": new_val,
                "path": "CropParameters/Varieties/%s/%s"
                        % (variety_name, "/".join(path)),
            }

    varieties[variety_name] = v
    return y, changed


# --------------------------------------------------------------------------- #
def genotype_change_file(crop_yaml_path, param_values, variety_name,
                         crop_name="rice", out_path=None):
    """
    File-level wrapper mirroring GenotypeChange.r: load <crop_name>.yaml, inject,
    write back. If out_path is None the input file is overwritten in place (as R
    does); tests pass an explicit out_path to avoid mutating fixtures.
    """
    with open(crop_yaml_path, "r") as fh:
        y = yaml.safe_load(fh)

    new_y, changed = genotype_change(y, param_values, variety_name, crop_name)

    dst = out_path if out_path is not None else crop_yaml_path
    with open(dst, "w") as fh:
        # sort_keys=False preserves the original key order (structure preservation)
        yaml.safe_dump(new_y, fh, default_flow_style=False, sort_keys=False,
                       allow_unicode=True)
    return {"path": dst, "changed": changed, "structure": new_y}
