"""Public in-memory solver; only explicit output functions write files."""

from importlib.resources import files
import hashlib
import time
import numpy as np
import scipy
from threadpoolctl import threadpool_limits
from .bands import build_bands
from .config import SolverConfig
from .constants import Q
from .metrics import assemble_metrics
from .screening import build_screening
from .scattering import scattering_matrix
from .statistics import resolve_fermi, occupation
from .transport import collision_operator, solve_response


def solve(config=None, *, threads=1):
    """Solve the low-field transport model, defaulting to one BLAS thread.

    Returns a JSON-compatible dictionary with units, diagnostics and model limits.
    This function performs no file writes.
    """
    config = config or SolverConfig()
    if not isinstance(config, SolverConfig):
        raise TypeError("config must be a SolverConfig")
    if type(threads) is not int or threads < 1:
        raise ValueError("threads must be a positive integer")
    started = time.perf_counter()
    with threadpool_limits(limits=threads):
        bands = build_bands(config)
        ef, populations = resolve_fermi(bands, config)
        screening = build_screening(bands, config, ef * Q)
        scatter = scattering_matrix(bands, config, screening)
        operator, occ = collision_operator(scatter, bands, config, ef * Q)
        response, diagnostics = solve_response(operator, occ, bands, config)
        metrics = assemble_metrics(bands, config, ef, populations, response)
    metrics["config"] = config.to_dict()
    metrics["diagnostics"] = {
        **diagnostics,
        "elapsed_seconds": time.perf_counter() - started,
        "scattering_nonzeros": int(scatter.nnz),
        "operator_nonzeros": int(operator.nnz),
        "full_unknowns": int(operator.shape[0]),
        "resolved_fermi_eV": ef,
        "delta_Q_eV": bands.delta_Q_eV,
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
    metrics["provenance"] = {
        "package_version": "0.2.0",
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "band_npz_sha256": hashlib.sha256(
            files("mrt").joinpath("data/Uniaxial.npz").read_bytes()
        ).hexdigest(),
        "mos2_parameters_sha256": hashlib.sha256(
            files("mrt").joinpath("data/mos2.json").read_bytes()
        ).hexdigest(),
        "constants": "Fixed model constants in mrt.constants",
        "benchmark_sha256": hashlib.sha256(
            files("mrt").joinpath("data/benchmarks.json").read_bytes()
        ).hexdigest(),
        "python_sources_sha256": {
            p.name: hashlib.sha256(p.read_bytes()).hexdigest()
            for p in files("mrt").iterdir()
            if p.name.endswith(".py")
        },
    }
    limitations = [
        "Angular elimination with interpolated relaxation times at omitted angles",
        "Static theta_q=0 screening and a single shared Q grid",
        "One remote phonon branch; no complete two-polar-dielectric model",
        "QB/total injection velocity unavailable; K+QA reference is partial",
        "MFP/bridge values are proxies, not additional contact resistance",
        "Numerical regression does not establish grid convergence or model validity at new states",
    ]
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
