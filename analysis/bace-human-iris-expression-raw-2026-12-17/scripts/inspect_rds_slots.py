#!/usr/bin/env python3
"""Inspect Seurat S4 slot names and metadata column encoding."""
import json
import sys
from pathlib import Path

import rdata


def symbol_name(obj):
    if obj is None:
        return None
    target = obj.referenced_object if obj.referenced_object is not None else obj
    value = target.value
    while isinstance(value, rdata.parser.RObject):
        value = value.value
    if isinstance(value, bytes):
        return value.decode("utf-8", "replace")
    return str(value)


def pairlist(obj):
    result = {}
    current = obj
    while current is not None and current.info.type != rdata.parser.RObjectType.NILVALUE:
        head, tail = current.value
        result[symbol_name(current.tag)] = head
        current = tail
    return result


def attributes(obj):
    return pairlist(obj.attributes) if obj.attributes is not None else {}


def rstrings(obj):
    return [symbol_name(value) for value in obj.value]


def preview(obj):
    value = obj.value
    if isinstance(value, list):
        return [brief(item) for item in value[:8]]
    if hasattr(value, "shape"):
        return {"shape": list(value.shape), "preview": value[:8].tolist()}
    return brief(value)


def brief(obj):
    text = repr(obj)
    return text if len(text) < 400 else text[:400] + "..."


def main():
    parsed = rdata.parser.parse_file(Path(sys.argv[1]), expand_altrep=False)
    slots = pairlist(parsed.object.attributes)
    report = {"slots": list(slots), "metadata": {}}
    meta = slots["meta.data"]
    meta_attrs = attributes(meta)
    names = rstrings(meta_attrs["names"])
    report["metadata"]["columns"] = names
    report["metadata"]["fields"] = {}
    for name, obj in zip(names, meta.value):
        report["metadata"]["fields"][name] = {
            "type": str(obj.info.type),
            "preview": preview(obj),
            "attributes": list(attributes(obj)),
        }
        field_attrs = attributes(obj)
        if "levels" in field_attrs:
            report["metadata"]["fields"][name]["levels"] = rstrings(field_attrs["levels"])
    for slot_name in ("active.ident", "active.assay"):
        obj = slots[slot_name]
        entry = {"type": str(obj.info.type), "preview": preview(obj),
                 "attributes": list(attributes(obj))}
        field_attrs = attributes(obj)
        if "levels" in field_attrs:
            entry["levels"] = rstrings(field_attrs["levels"])
        if "names" in field_attrs:
            entry["names_preview"] = rstrings(field_attrs["names"])[:5]
        report[slot_name] = entry
    destination = Path(sys.argv[2])
    destination.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
