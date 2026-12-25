"""Command-line entry points for configuration, transport and validation."""

import argparse
from dataclasses import replace
from pathlib import Path
import sys

from .config import DIELECTRICS, SolverConfig
from .io import read_json, write_json, write_mat, write_csv
from .metrics import bridge
from .materials import mos2_reference, validate_material
from .solver import run_material, solve
from .validation import validate


def _positive_integer(value):
    number = int(value)
    if number < 1:
        raise argparse.ArgumentTypeError("must be a positive integer")
    return number


def _state_arguments(parser):
    parser.add_argument(
        "--config",
        type=Path,
        help="JSON configuration; command-line values override it",
    )
    parser.add_argument("--temperature", type=float, help="temperature [K]")
    carrier = parser.add_mutually_exclusive_group()
    carrier.add_argument(
        "--fermi-eV",
        type=float,
        help="Fermi level relative to the model minimum [eV]; clears target density",
    )
    carrier.add_argument(
        "--density-cm2",
        type=float,
        help="mobile sheet density [cm^-2]; solves for the Fermi level",
    )
    parser.add_argument(
        "--impurities-cm2", type=float, help="charged impurity density [cm^-2]"
    )
    parser.add_argument(
        "--top-dielectric", choices=DIELECTRICS, help="upper environment preset"
    )
    parser.add_argument("--energy-points", type=int, help="energy samples per valley")
    parser.add_argument("--energy-step-eV", type=float, help="energy spacing [eV]")
    parser.add_argument(
        "--angles", type=int, help="angular samples, at least 8 and divisible by 4"
    )
    parser.add_argument(
        "--strain-case",
        type=int,
        help="dataset index, 1..102; default 26 is unstrained",
    )
    parser.add_argument("--label", help="user-defined result label")
    parser.add_argument(
        "--threads",
        type=_positive_integer,
        default=1,
        help="BLAS thread limit (default: 1)",
    )


def _configuration(args):
    config = (
        SolverConfig.from_dict(read_json(args.config))
        if args.config
        else SolverConfig()
    )
    updates = {}
    names = {
        "temperature": "temperature_K",
        "impurities_cm2": "impurity_density_cm2",
        "energy_points": "energy_points",
        "energy_step_eV": "energy_step_eV",
        "angles": "angles",
        "strain_case": "strain_case",
        "label": "label",
    }
    for argument, field in names.items():
        value = getattr(args, argument)
        if value is not None:
            updates[field] = value
    if args.top_dielectric:
        updates["top_dielectric"] = args.top_dielectric
    if getattr(args, "dielectric", None):
        updates["bottom_dielectric"] = args.dielectric
    if args.fermi_eV is not None:
        updates.update(fermi_eV=args.fermi_eV, target_density_cm2=None)
    if args.density_cm2 is not None:
        updates["target_density_cm2"] = args.density_cm2
    return replace(config, **updates)


def _check_outputs(*paths):
    targets = [path.resolve() for path in paths if path is not None]
    if len(set(targets)) != len(targets):
        raise ValueError("Output paths must be distinct")
    for path in targets:
        if path.exists():
            raise ValueError(f"Output already exists: {path}")
        parent = path.parent
        while not parent.exists():
            parent = parent.parent
        if not parent.is_dir():
            raise ValueError(f"Output parent is not a directory: {parent}")


def _print_material_result(result):
    """Report sheet coefficients in the basis used by the selected model."""
    material = result["material"]
    meta = result["meta"]
    print(
        f"{material['id']}  {material['carrier']} density = {meta['n0']:.6g} cm^-2"
        f"  T = {meta['T_K']:g} K"
    )
    if "sheet_tensor" in result:
        print("Mobility tensor [cm^2/(V s)] in the x, y basis")
        for row in result["sheet_tensor"]["mobility_cm2_V_s"]:
            print(f"  {row[0]:12.6g}  {row[1]:12.6g}")
    else:
        for direction, data in result["sheet_transport"].items():
            print(
                f"{direction:8}  mobility = {data['mobility_cm2_V_s']:.6g} cm^2/(V s)"
                f"  sheet resistance = {data['resistance_ohm_square']:.6g} ohm/sq"
            )


def main(argv=None):
    parser = argparse.ArgumentParser(
        prog="mrt-lbte", description="Low-field mobility and sheet transport"
    )
    from . import __version__

    parser.add_argument(
        "--version", action="version", version=f"%(prog)s {__version__}"
    )
    sub = parser.add_subparsers(dest="command", required=True)
    export = sub.add_parser("material-template", help="Export the MoS2 K/Q parameters")
    export.add_argument("--output", type=Path, required=True)
    inspect = sub.add_parser("check-material", help="Check material input without solving")
    inspect.add_argument("material", type=Path)
    explicit = sub.add_parser("run", help="Run separate material and state JSON files")
    explicit.add_argument(
        "--material", type=Path, required=True, help="material parameters (JSON)"
    )
    explicit.add_argument(
        "--state", type=Path, required=True, help="temperature, carriers and environment (JSON)"
    )
    explicit.add_argument(
        "--output", type=Path, required=True, help="new file for the full result (JSON)"
    )
    explicit.add_argument("--threads", type=_positive_integer, default=1)
    init = sub.add_parser(
        "init",
        help="Write an editable, complete JSON configuration without running a calculation",
    )
    init.add_argument("--dielectric", choices=DIELECTRICS, default="SrTiO3")
    init.add_argument("--output", type=Path, default=Path("mrt_config.json"))
    sub.add_parser("dielectrics", help="List dielectric presets and units")
    run = sub.add_parser("solve", help="Run one low-field MRT calculation")
    _state_arguments(run)
    run.add_argument(
        "--dielectric", choices=DIELECTRICS, help="lower environment preset"
    )
    run.add_argument("--output", type=Path, required=True, help="JSON result path")
    run.add_argument("--mat-output", type=Path, help="optional MAT-format export")
    run.add_argument(
        "--csv-output", type=Path, help="optional two-direction CSV export"
    )
    check = sub.add_parser(
        "validate", help="Run bundled numerical regression benchmarks"
    )
    check.add_argument(
        "--suite", choices=("baseline", "sio2", "all"), default="baseline"
    )
    check.add_argument("--output", type=Path, required=True)
    check.add_argument("--threads", type=_positive_integer, default=1)
    sweep = sub.add_parser(
        "sweep", help="Run a serial dielectric sweep at one configured state"
    )
    _state_arguments(sweep)
    sweep.add_argument("--dielectrics", nargs="+", choices=DIELECTRICS, required=True)
    sweep.add_argument("--output-dir", type=Path, required=True)
    post = sub.add_parser(
        "bridge", help="Calculate MFP-based proxies from an existing JSON result"
    )
    post.add_argument("input", type=Path)
    post.add_argument("--lengths-nm", nargs="+", type=float, default=[10, 20, 50])
    post.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        if args.command == "material-template":
            write_json(args.output, mos2_reference())
        elif args.command == "check-material":
            material = read_json(args.material)
            validate_material(material)
            print(f"{material['id']} ({material['model']}): input structure checked")
        elif args.command == "run":
            _check_outputs(args.output)
            result = run_material(
                read_json(args.material), read_json(args.state), threads=args.threads
            )
            write_json(args.output, result)
            _print_material_result(result)
            print(f"Wrote {args.output}")
        elif args.command == "init":
            config = SolverConfig(bottom_dielectric=args.dielectric)
            write_json(args.output, config.to_dict())
            print(
                f'Wrote {args.output}; edit it and run: mos2-mrt solve --config "{args.output}" --output result.json'
            )
        elif args.command == "dielectrics":
            print(
                f"{'Preset':18s} {'eps_static':>12s} {'eps_intermediate':>18s} {'TO energy [meV]':>18s}"
            )
            for name, (eps0, epsint, energy) in DIELECTRICS.items():
                print(f"{name:18s} {eps0:12g} {epsint:18g} {energy:18g}")
        elif args.command == "solve":
            config = _configuration(args)
            _check_outputs(args.output, args.mat_output, args.csv_output)
            result = solve(config, threads=args.threads)
            write_json(args.output, result)
            if args.mat_output:
                write_mat(args.mat_output, result)
            if args.csv_output:
                write_csv(args.csv_output, [result])
            print(
                f"n = {result['meta']['n0']:.12g} cm^-2; mu_AT = {result['meta']['muAT_g']:.12g}; mu_ZT = {result['meta']['muZT_g']:.12g} cm^2/V/s"
            )
        elif args.command == "validate":
            _check_outputs(args.output)

            def progress(report):
                print(
                    ("PASS " if report["passed"] else "FAIL ") + report["benchmark_id"],
                    flush=True,
                )

            report = validate(args.suite, threads=args.threads, progress=progress)
            write_json(args.output, report)
            return 0 if report["passed"] else 1
        elif args.command == "sweep":
            _check_outputs(args.output_dir)
            if len(set(args.dielectrics)) != len(args.dielectrics):
                raise ValueError("Duplicate dielectric cases are not allowed")
            config = _configuration(args)
            # Validate the whole set before creating any output.
            cases = [
                replace(
                    config,
                    bottom_dielectric=name,
                    label=f"{config.label}_{name}".lstrip("_"),
                )
                for name in args.dielectrics
            ]
            results = []
            for name, case in zip(args.dielectrics, cases):
                result = solve(case, threads=args.threads)
                write_json(args.output_dir / f"{name}.json", result)
                results.append(result)
                print(f"Finished {name}", flush=True)
            write_csv(args.output_dir / "sheet_transport.csv", results)
        else:
            _check_outputs(args.output)
            write_json(
                args.output,
                {
                    "meaning": "MFP-based proxies; no quantum contact resistance",
                    "rows": bridge(read_json(args.input), args.lengths_nm),
                },
            )
    except (ValueError, RuntimeError, ArithmeticError, OSError) as error:
        print(f"mrt-lbte: {error}", file=sys.stderr)
        return 2
    return 0
