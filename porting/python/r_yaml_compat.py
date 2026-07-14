#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
r_yaml_compat.py

R-compatible YAML loader.

The GLUE pipeline loads rice.yaml with R's `yaml::yaml.load_file`, whose default
merge-key precedence is "order" (see formals(yaml.load)$merge.precedence ->
c("order","override"); match.arg picks "order"). That resolves YAML merge keys
'<<' with FIRST-OCCURRENCE-WINS in document order, with '<<' expanded IN PLACE:

  child:
    <<: *base    # expands here; its keys are set first
    B: 99        # B already set by the merge -> IGNORED

  => R result: base's B wins (NOT the spec behavior, where explicit wins).

PyYAML's SafeLoader instead follows the YAML spec (explicit keys override merged
ones regardless of position). This module provides a loader that reproduces R's
"order" semantics so that Python sees the SAME effective parameters R does.

Empirically specified from R (yaml pkg) test battery:
  - '<<' first, explicit dup after   -> base wins        (first-occurrence)
  - explicit first, '<<' after       -> explicit wins    (first-occurrence)
  - key only in explicit / only base -> kept
  - multiple '<<' or '<<: [*a,*b]'   -> earlier source wins per key
Merged values are DEEP-COPIED so that later mutation of one variety (e.g. the
GenotypeChange injection) does not leak into other varieties that share an anchor
-- matching R's copy-on-modify list semantics.
"""

import copy
import yaml


class RYamlLoader(yaml.SafeLoader):
    """SafeLoader with R "order" merge-precedence instead of the YAML spec."""
    pass


def _construct_r_map(loader, node):
    result = {}

    def put(k, v):
        if k not in result:            # first-occurrence wins
            result[k] = v

    for key_node, value_node in node.value:
        if key_node.tag == "tag:yaml.org,2002:merge":
            # '<<' : one mapping (alias) or a sequence of mappings, expanded here
            if isinstance(value_node, yaml.SequenceNode):
                subnodes = value_node.value
            else:
                subnodes = [value_node]
            for sn in subnodes:
                merged = loader.construct_object(sn, deep=True)
                if isinstance(merged, dict):
                    for k, v in merged.items():
                        put(k, copy.deepcopy(v))   # R copy semantics
        else:
            k = loader.construct_object(key_node, deep=True)
            v = loader.construct_object(value_node, deep=True)
            put(k, v)
    return result


RYamlLoader.add_constructor("tag:yaml.org,2002:map", _construct_r_map)


def load_file(path):
    """Load a YAML file with R "order" merge precedence."""
    with open(path, "r") as fh:
        return yaml.load(fh, Loader=RYamlLoader)


def load_str(text):
    return yaml.load(text, Loader=RYamlLoader)
