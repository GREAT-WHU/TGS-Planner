#!/usr/bin/env python3
"""Check the v4 native mesh, evidence and labels without any viewer."""
import argparse
import json
from pathlib import Path

import numpy as np


def require(ok, message):
    if not ok:
        raise ValueError(message)


def validate(folder):
    folder = Path(folder)
    data = folder / "map" if (folder / "map").is_dir() else folder

    def array(name, dtype, shape=(), rows=None):
        values = np.load(data / (name + ".npy"), allow_pickle=False)
        require(values.dtype == np.dtype(dtype), name + " has the wrong type")
        require(values.ndim == len(shape) + 1 and values.shape[1:] == shape,
                name + " has the wrong dimensions")
        if rows is not None:
            require(len(values) == rows, name + " has the wrong row count")
        if values.dtype.kind == "f":
            require(np.isfinite(values).all(), name + " contains non-finite data")
        return values

    def indices(values, limit, name):
        require(not values.size or (values.min() >= 0 and values.max() < limit),
                name + " has an invalid index")

    vertices = array("vertices", "<f8", (3,))
    faces = array("triangles", "<u8", (3,))
    cells = array("evidence_cells", "<i8", (10,))
    corners = array("evidence_vertices", "<f8", (3,))
    count, n = len(faces), len(cells)
    require(count > 0 and n > 0, "empty native map")
    indices(faces, len(vertices), "triangles")
    require(np.all(faces[:, 0] != faces[:, 1]) and np.all(faces[:, 1] != faces[:, 2])
            and np.all(faces[:, 2] != faces[:, 0]), "repeated triangle index")
    indices(cells[:, 5:9], len(corners), "cell corners")
    owners = array("owners", "<u8", rows=count)
    indices(owners, n, "owners")
    costs = array("costs", "u1", rows=count)
    status = array("cost_status", "u1", rows=count)
    require(np.array_equal(status, (costs != 0).astype(np.uint8)), "cost_status disagrees with costs")
    refs = array("cost_reference_cells", "<u8", rows=count)
    indices(refs, n, "cost_reference_cells")
    array("cost_reference_xyz", "<f8", (3,), count)
    array("cell_reference_planes", "<f8", (3,), n)
    require((array("cell_support_area", "<f8", rows=n) > 0).all(), "invalid support area")
    links = array("evidence_links", "<u8", (3,))
    indices(links[:, :2], n, "evidence_links")
    require((links[:, 2] <= 1).all(), "invalid step label")
    domains = array("domain_triangles", "<f8", (3, 2))
    indices(array("domain_owners", "<u8", rows=len(domains)), n, "domain_owners")
    return {"valid": True, "vertices": len(vertices), "faces": count, "cells": n,
            "links": len(links), "blocked_faces": int(np.count_nonzero(costs)),
            "physical_navigation_accepted": False}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("map", type=Path)
    args = parser.parse_args()
    try:
        print(json.dumps(validate(args.map), indent=2))
    except (OSError, ValueError, EOFError) as error:
        parser.exit(1, f"Invalid map: {error}\n")
