#!/usr/bin/env python3
"""Inventory an H5AD without loading expression matrices into memory."""
import json
import sys
from pathlib import Path

import h5py
import numpy as np


def scalar(value):
    if isinstance(value, bytes):
        return value.decode("utf-8", "replace")
    if isinstance(value, np.generic):
        return value.item()
    return str(value)


def main():
    source = Path(sys.argv[1]).resolve()
    destination = Path(sys.argv[2]).resolve()
    inventory = {"source": str(source), "objects": []}
    with h5py.File(source, "r") as handle:
        def visitor(name, obj):
            record = {
                "path": name,
                "kind": "group" if isinstance(obj, h5py.Group) else "dataset",
                "attributes": {key: scalar(value) for key, value in obj.attrs.items()},
            }
            if isinstance(obj, h5py.Dataset):
                record.update(shape=list(obj.shape), dtype=str(obj.dtype))
            inventory["objects"].append(record)
        handle.visititems(visitor)
        inventory["root_attributes"] = {
            key: scalar(value) for key, value in handle.attrs.items()
        }
    destination.write_text(json.dumps(inventory, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "objects": len(inventory["objects"]),
        "destination": str(destination),
    }))


if __name__ == "__main__":
    main()
