"""Parabolic valleys with elastic, intravalley acoustic deformation scattering."""

import numpy as np
from scipy.optimize import brentq

from .constants import HBAR, KB, M0, Q


def _populations(state, edges, prefactors, thermal_eV):
    """Fermi integrals for a constant 2D DOS, in carrier energy coordinates."""

    def densities(eta):
        return prefactors * np.logaddexp(0.0, eta - edges / thermal_eV)

    if "fermi_eV" in state:
        eta = state["fermi_eV"] / thermal_eV
    else:
        target = state["target_density_cm2"]
        # log(1 + exp(x)) <= exp(x), and >= x for the zero-edge pockets.
        low = np.log(target / prefactors.sum()) - 1
        high = target / prefactors[edges == 0].sum()
        eta = brentq(
            lambda x: float(densities(x).sum() / target) - 1,
            low, high, xtol=1e-13,
        )
    n = densities(eta)
    if not np.all(np.isfinite(n)) or n.sum() <= 0:
        raise ValueError("Carrier density is outside the representable range")
    return float(eta * thermal_eV), n


def solve_acoustic(material, state):
    """Integrate the odd LBTE response with a constant relaxation time per valley."""
    valleys = material["valleys"]
    thermal = KB * state["temperature_K"]
    stiffness = material["elastic_modulus_N_m"]
    edges = np.array([v["edge_eV"] for v in valleys], dtype=float)
    masses = M0 * np.array([[v["m1_m0"], v["m2_m0"]] for v in valleys])
    dos_mass = np.sqrt(masses[:, 0] * masses[:, 1])
    counts = np.array([v["spin"] * v["copies"] for v in valleys], dtype=float)
    dos = counts * dos_mass / (2 * np.pi * HBAR**2)
    ef, densities = _populations(state, edges, dos * thermal * 1e-4, thermal / Q)
    n = float(densities.sum())
    sigma = np.zeros((2, 2))
    resolved = {}
    for i, valley in enumerate(valleys):
        # Final states are in the same pocket and spin channel.
        d1 = Q * valley["D1_eV"]
        tau = HBAR**3 * stiffness / (thermal * dos_mass[i] * d1**2)
        if not np.isfinite(tau) or tau <= 0:
            raise FloatingPointError("Relaxation time must be finite and positive")
        phi = np.deg2rad(valley["angle_deg"])
        c, s = np.cos(phi), np.sin(phi)
        rotation = np.array([[c, -s], [s, c]])
        principal = 1e4 * Q * tau / masses[i]
        mu = (rotation * principal) @ rotation.T
        sigma += Q * densities[i] * mu
        resolved[valley["id"]] = {
            "density_cm2": float(densities[i]),
            "tau_s": float(tau),
            "mobility_cm2_V_s": mu.tolist(),
        }

    if not np.all(np.isfinite(sigma)) or np.linalg.eigvalsh(sigma)[0] <= 0:
        raise FloatingPointError("Sheet conductivity must be finite and positive definite")
    rho = np.linalg.inv(sigma)
    return {
        "meta": {
            "driver": "mrt.run_material",
            "material_id": material["id"],
            "n0": n,
            "T_K": state["temperature_K"],
        },
        "diagnostics": {
            "resolved_fermi_eV": ef,
            "fermi_reference": "EF-Ec" if material["carrier"] == "electron" else "Ev-EF",
        },
        "valleys": resolved,
        "sheet_tensor": {
            "axes": ["x", "y"],
            "mobility_cm2_V_s": (sigma / (Q * n)).tolist(),
            "conductivity_S": sigma.tolist(),
            "resistivity_ohm_square": rho.tolist(),
        },
        "limitations": [
            "Parabolic valleys with fixed masses and a common carrier chemical potential",
            "Elastic intravalley acoustic scattering in equipartition with scalar coupling",
            "No intervalley, optical, impurity or remote phonon scattering",
        ],
    }
