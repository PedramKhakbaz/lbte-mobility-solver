"""Reproduce the intrinsic K/Q comparisons in docs/TMDC_EXAMPLES.md."""

from copy import deepcopy
from pathlib import Path

from mrt import run_material
from mrt.io import read_json

HERE = Path(__file__).resolve().parent


def main():
    state = read_json(HERE / "states/intrinsic.json")
    trials = [
        ("reference", {}),
        ("window", {"energy_points": 225}),
        ("angles", {"angles": 24}),
        ("step", {"energy_points": 300, "energy_step_eV": 0.0005}),
        ("D0", {}),
    ]
    print("material,trial,mu_armchair_cm2_V_s,relative_change_percent")
    for name in ("mose2", "ws2", "wse2"):
        original = read_json(HERE / f"materials/{name}.json")
        for trial, grid in trials:
            params = deepcopy(original)
            if trial == "D0":
                # Sensitivity to one forward matrix element, with all others fixed.
                params["D0_eV_per_m"]["KQ_Q_ac"] *= 0.1
                params["revision"] += "-sensitivity"
            result = run_material(params, state | grid)
            mu = result["meta"]["muAT_g"]
            if trial == "reference":
                reference = mu
            print(f"{params['id']},{trial},{mu:.6f},{100 * (mu / reference - 1):.4f}")


if __name__ == "__main__":
    main()
