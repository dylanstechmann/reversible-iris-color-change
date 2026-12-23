#!/usr/bin/env python3
"""Parse an RDS at the serialization layer and summarize its object tree."""
import json
import sys
from pathlib import Path

import numpy as np
import rdata


def brief(value, limit=500):
    text = repr(value)
    return text if len(text) <= limit else text[:limit] + "..."


def summarize(obj, depth=0, max_depth=5):
    if isinstance(obj, rdata.parser.RObject):
        value = obj.value
        result = {
            "r_type": str(obj.info.type),
            "info": brief(obj.info),
            "value_type": type(value).__name__,
            "has_attributes": obj.attributes is not None,
            "tag": brief(obj.tag),
        }
        if isinstance(value, np.ndarray):
            result["value"] = {"shape": list(value.shape), "dtype": str(value.dtype)}
        elif isinstance(value, (bytes, str, int, float, bool, type(None))):
            result["value"] = brief(value)
        elif isinstance(value, (tuple, list)):
            result["length"] = len(value)
            if depth < max_depth:
                result["children"] = [summarize(x, depth + 1, max_depth) for x in value]
        else:
            result["value"] = brief(value)
        if obj.attributes is not None and depth < max_depth:
            result["attributes"] = summarize(obj.attributes, depth + 1, max_depth)
        return result
    if isinstance(obj, np.ndarray):
        return {"python_type": "ndarray", "shape": list(obj.shape), "dtype": str(obj.dtype)}
    if isinstance(obj, (tuple, list)):
        result = {"python_type": type(obj).__name__, "length": len(obj)}
        if depth < max_depth:
            result["children"] = [summarize(x, depth + 1, max_depth) for x in obj]
        return result
    return {"python_type": type(obj).__name__, "value": brief(obj)}


def main():
    source = Path(sys.argv[1])
    destination = Path(sys.argv[2])
    parsed = rdata.parser.parse_file(source, expand_altrep=False)
    report = {
        "source": str(source),
        "versions": brief(parsed.versions),
        "extra": brief(parsed.extra),
        "object": summarize(parsed.object),
    }
    destination.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({"destination": str(destination)}))


if __name__ == "__main__":
    main()
