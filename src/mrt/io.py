"""Explicit output only; prevents accidental replacement of prior calculations."""

import csv
import json
from pathlib import Path
import numpy as np
from scipy.io import savemat


def write_json(path, value):
    path = Path(path)
    text = json.dumps(value, indent=2, allow_nan=False) + "\n"
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x", encoding="utf-8") as handle:
        handle.write(text)


def read_json(path):
    def unique_keys(items):
        data = {}
        for key, value in items:
            if key in data:
                raise ValueError(f"Duplicate JSON key: {key}")
            data[key] = value
        return data

    return json.loads(
        Path(path).read_text(encoding="utf-8"), object_pairs_hook=unique_keys
    )


def write_mat(path, result):
    """Write a MAT-format metrics structure; undefined injection fields use NaN."""

    def convert(value):
        if value is None:
            return np.nan
        if isinstance(value, dict):
            return {k: convert(v) for k, v in value.items()}
        if isinstance(value, list):
            return [convert(v) for v in value]
        return value

    # Store metrics and complete JSON metadata as separate variables.
    metrics = {k: result[k] for k in ("meta", "armchair", "zigzag", "debug")}
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("xb") as handle:
        savemat(
            handle,
            {
                "qb_metrics": convert(metrics),
                "python_result_json": json.dumps(result, allow_nan=False),
            },
            do_compression=True,
            long_field_names=True,
        )


def write_csv(path, results):
    path = Path(path)
    rows = []
    for result in results:
        meta = result["meta"]
        for direction in ("armchair", "zigzag"):
            rows.append(
                {
                    "case_label": meta["case_label"],
                    "direction": direction,
                    "n2D_cm2": meta["n0"],
                    "temperature_K": meta["T_K"],
                    "impurity_density_cm2": meta["ND_cm2"],
                    **result["sheet_transport"][direction],
                }
            )
    if not rows:
        raise ValueError("No results to export")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
