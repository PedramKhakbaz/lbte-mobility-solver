"""Run a serial density/temperature study: python examples/parameter_sweep.py."""

from dataclasses import replace
from pathlib import Path

from mrt import SolverConfig, solve
from mrt.io import write_csv, write_json


def main():
    output = Path("sweep_results")
    if output.exists():
        raise FileExistsError(f"Choose a new output directory: {output}")
    base = SolverConfig(bottom_dielectric="SiO2", impurity_density_cm2=1e12)
    results = []
    for temperature in (300.0, 350.0):
        for density in (3e12, 5e12):
            label = f"T{temperature:g}_n{density:.2e}"
            config = replace(
                base, temperature_K=temperature, target_density_cm2=density, label=label
            )
            result = solve(config)
            write_json(output / f"{label}.json", result)
            results.append(result)
    write_csv(output / "sheet_transport.csv", results)


if __name__ == "__main__":
    main()
