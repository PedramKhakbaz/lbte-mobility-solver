"""Public in-memory solver; only explicit output functions write files."""

from importlib.resources import files
import hashlib
import json
from copy import deepcopy
import time
import numpy as np
import scipy
from threadpoolctl import threadpool_limits
from .acoustic import solve_acoustic
from .bands import build_bands
from .config import SolverConfig
from .constants import Q
from .metrics import assemble_metrics
from .screening import build_screening
from .materials import validate_material, validate_state
from .scattering import phonon_energies, scattering_matrix
from .statistics import resolve_fermi, occupation
from .transport import collision_operator, solve_response


def _provenance():
    from . import __version__

    return {
        "package_version": __version__,
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "constants": "Fixed model constants in mrt.constants",
        "python_sources_sha256": {
            p.name: hashlib.sha256(p.read_bytes()).hexdigest()
            for p in files("mrt").iterdir()
            if p.name.endswith(".py")
        },
    }


def _digest(data):
    encoded = json.dumps(data, sort_keys=True, allow_nan=False, separators=(",", ":"))
    return hashlib.sha256(encoded.encode("utf-8")).hexdigest()


def _kq_config(material, state):
    grid = ("angles", "energy_points", "energy_step_eV", "label")
    if material["screening"] is None:
        validate_state(state, optional=grid)
        environment = dict(
            impurity_density_cm2=0, top_dielectric="vacuum", bottom_dielectric="vacuum"
        )
    else:
        validate_state(
            state,
            required=("impurity_density_cm2", "top_dielectric", "bottom_dielectric"),
            optional=(*grid, "remote_model", "remote_surface_energy_meV"),
        )
        environment = material["screening"]
    return SolverConfig(**material["layer"], **environment, **state)


def run_material(material, state, *, threads=1):
    """Run a versioned material definition at a separately specified state."""
    material, state = deepcopy(material), deepcopy(state)
    validate_material(material)
    if type(threads) is not int or threads < 1:
        raise ValueError("threads must be a positive integer")
    if material["model"] == "elliptic-acoustic":
        validate_state(state)
        with threadpool_limits(limits=threads), np.errstate(
            over="raise", divide="raise", invalid="raise"
        ):
            result = solve_acoustic(material, state)
    else:
        config = _kq_config(material, state)
        result = _solve_kq(config, threads, material)
    result["material"] = material
    result["state"] = state
    result["provenance"] = {
        **_provenance(),
        "material_sha256": _digest(material),
        "state_sha256": _digest(state),
    }
    return result


def solve(config=None, *, threads=1):
    """Solve the low-field transport model, defaulting to one BLAS thread.

    Returns a JSON-compatible dictionary with units, diagnostics and model limits.
    This function performs no file writes.
    """
    config = SolverConfig() if config is None else config
    if not isinstance(config, SolverConfig):
        raise TypeError("config must be a SolverConfig")
    if type(threads) is not int or threads < 1:
        raise ValueError("threads must be a positive integer")
    result = _solve_kq(config, threads)
    result["config"] = config.to_dict()
    result["provenance"] = _provenance()
    for key, name in (
        ("band_npz_sha256", "Uniaxial.npz"),
        ("mos2_parameters_sha256", "mos2.json"),
        ("benchmark_sha256", "benchmarks.json"),
    ):
        data = files("mrt").joinpath("data", name).read_bytes()
        result["provenance"][key] = hashlib.sha256(data).hexdigest()
    return result


def _solve_kq(config, threads, material=None):
    started = time.perf_counter()
    intrinsic_only = material is not None and material["screening"] is None
    with threadpool_limits(limits=threads):
        bands = build_bands(config, material)
        ef, populations = resolve_fermi(bands, config)
        screening = None if intrinsic_only else build_screening(bands, config, ef * Q)
        scatter = scattering_matrix(bands, config, screening, material)
        operator, occ = collision_operator(scatter, bands, config, ef * Q)
        response, diagnostics = solve_response(operator, occ, bands, config)
        metrics = assemble_metrics(bands, config, ef, populations, response)
    if material is not None:
        metrics["meta"]["driver"] = "mrt.run_material"
        metrics["meta"]["material_id"] = material["id"]
        if intrinsic_only:
            for field in ("DItop", "DIback", "ND_cm2"):
                del metrics["meta"][field]
    metrics["diagnostics"] = {
        **diagnostics,
        "elapsed_seconds": time.perf_counter() - started,
        "scattering_nonzeros": int(scatter.nnz),
        "operator_nonzeros": int(operator.nnz),
        "full_unknowns": int(operator.shape[0]),
        "resolved_fermi_eV": ef,
        "delta_Q_eV": bands.delta_Q_eV,
        "Q_minus_K_grid_eV": float((bands.Q.offset - bands.K.offset) * config.energy_step_eV),
        "energy_step_eV": config.energy_step_eV,
    }
    ceiling = {
        name: float(grid.ne[-1] * config.energy_step_eV)
        for name, grid in (("K", bands.K), ("Q", bands.Q))
    }
    edge_occupation = {
        name: float(occupation(energy * Q, ef * Q, config.temperature_K))
        for name, energy in ceiling.items()
    }
    metrics["diagnostics"]["energy_ceiling_eV"] = ceiling
    metrics["diagnostics"]["occupation_at_energy_ceiling"] = edge_occupation
    metrics["units"] = {
        "density": "cm^-2",
        "mobility": "cm^2/(V s)",
        "Ef_J": "J",
        "lambda_eff": "m",
        "v_inj_ch": "m/s",
        "conductivity": "S",
        "sheet_resistance": "ohm/square",
    }
    limitations = [
        "Angular elimination with interpolated relaxation times at omitted angles",
        "One shared Q grid for all six Q pockets; spin degeneracy two",
        "QB/total injection velocity unavailable; K+QA reference is partial",
        "MFP/bridge values are proxies, not additional contact resistance",
        "Numerical regression does not establish grid convergence or model validity at new states",
    ]
    if intrinsic_only:
        limitations.append("Intrinsic phonons only. Charged impurities and remote modes are absent.")
    else:
        limitations.extend([
            "Static theta_q=0 screening",
            "One remote phonon branch; no complete two-polar-dielectric model",
        ])
    if material is not None:
        limitations.append("External material inputs have no automatic validation status.")
        metrics["diagnostics"]["phonon_grid_meV"] = {
            key: float(value / Q * 1e3)
            for key, value in phonon_energies(config, material).items()
        }
        split = config.energy_points * config.angles
        counts = {"KQ": scatter[:split, split:].nnz, "QK": scatter[split:, :split].nnz}
        metrics["diagnostics"]["intervalley_nonzeros"] = counts
        if not all(counts.values()):
            limitations.append("Empty intervalley block. Check energy window and couplings.")
    if config.strain_case != 26:
        limitations.append(
            "Non-default strain: frozen masses and shared QA/QB grid are approximations; not regression-qualified"
        )
    if config.top_dielectric[0] != config.top_dielectric[1]:
        limitations.append(
            "Polar top dielectric: missing lower remote branch; not a complete two-polar-dielectric model"
        )
    if any(v < 0 for v in metrics["debug"]["negative_mobility_contributions"].values()):
        limitations.append(
            "Negative individual mobility contributions retained; clipped only in MFP weights"
        )
    if max(edge_occupation.values()) > 1e-3:
        limitations.append(
            "Occupation at an energy ceiling exceeds 1e-3; check energy-window convergence"
        )
    metrics["limitations"] = limitations
    return metrics
