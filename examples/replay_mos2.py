"""Check the material-file API against all bundled MoS2 reference values."""

import json

from mrt import mos2_reference, run_material
from mrt.validation import compare, select_references


def main():
    material = mos2_reference()
    fixed = {"strain_case": 26, **material["layer"], **material["screening"]}
    cache = {}
    records = select_references("all")
    comparisons = 0
    for record in records:
        state = record["config"].copy()
        for key, value in fixed.items():
            if state.pop(key) != value:
                raise ValueError(f"{record['id']} needs a different material ({key})")
        for key in ("target_density_cm2", "fermi_eV"):
            if state.get(key) is None:
                state.pop(key, None)
        state.pop("label", None)
        key = json.dumps(state, sort_keys=True)
        if key not in cache:
            cache[key] = run_material(material, state)
        report = compare(cache[key], record)
        if not report["passed"]:
            failed = [c["quantity"] for c in report["checks"] if not c["passed"]]
            raise SystemExit(f"{record['id']} failed for {failed}")
        comparisons += len(report["checks"])
    if not comparisons:
        raise SystemExit("No reference values found")
    print(f"Passed {len(records)} cases ({len(cache)} states), {comparisons} checks")


if __name__ == "__main__":
    main()
