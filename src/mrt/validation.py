"""Numerical regression against bundled fixed benchmark observations."""

from dataclasses import replace
from importlib.resources import files
import json
import numpy as np
from .config import SolverConfig
from .solver import solve

# Fixed numerical acceptance tolerances.
MOBILITY_RTOL = 1e-7
DENSITY_RTOL = 1e-12
PROXY_RTOL = 1e-7


def references():
    return json.loads(
        files("mrt").joinpath("data/benchmarks.json").read_text(encoding="utf-8")
    )


def reference_config(record):
    return SolverConfig.from_dict(record["config"])


def compare(result, record):
    expected = record["metrics"]
    checks = []

    def check(path, tolerance):
        observed, wanted = result, expected
        for key in path:
            observed, wanted = observed[key], wanted[key]
        if wanted is None:
            passed = observed is None
            relative = None
        else:
            relative = float(
                abs(observed - wanted) / max(abs(wanted), np.finfo(float).tiny)
            )
            passed = bool(np.isfinite(observed) and relative <= tolerance)
        checks.append(
            {
                "quantity": ".".join(path),
                "expected": wanted,
                "observed": observed,
                "relative_error": relative,
                "rtol": tolerance,
                "passed": passed,
            }
        )

    for name in ("n0", "n0K", "n0QA", "n0QB"):
        check(("meta", name), DENSITY_RTOL)
    for name in ("muAT_g", "muZT_g"):
        check(("meta", name), MOBILITY_RTOL)
    for direction in ("armchair", "zigzag"):
        for group, keys in (
            ("lambda_eff", ("K", "QA", "QB", "total")),
            ("v_inj_ch", ("K", "QA", "QB", "total", "K_QA_only")),
        ):
            for key in keys:
                check((direction, group, key), PROXY_RTOL)
    return {
        "benchmark_id": record["id"],
        "passed": all(c["passed"] for c in checks),
        "checks": checks,
        "diagnostics": result["diagnostics"],
        "provenance": result["provenance"],
    }


def select_references(suite="baseline"):
    if suite not in ("baseline", "sio2", "all"):
        raise ValueError("suite must be baseline, sio2, or all")
    return [record for record in references() if suite in record["suites"]]


def validate(suite="baseline", *, threads=1, progress=None):
    reports = []
    cache = {}
    for record in select_references(suite):
        config = reference_config(record)
        identity = replace(config, label="")
        if identity not in cache:
            cache[identity] = solve(config, threads=threads)
        report = compare(cache[identity], record)
        reports.append(report)
        if progress:
            progress(report)
    return {
        "assessment": "NUMERICAL_REGRESSION",
        "suite": suite,
        "passed": bool(reports) and all(r["passed"] for r in reports),
        "cases": reports,
    }
