"""Discrete carrier populations and bounded inversion of density to Fermi level."""

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit
from .constants import HBAR, KB, Q


def occupation(energy_J, fermi_J, temperature_K):
    return expit((fermi_J - energy_J) / (KB * temperature_K))


def density(bands, config, fermi_eV):
    dE = config.energy_step_eV * Q
    result = []
    for grid, degeneracy in ((bands.K, 4), (bands.Q, 8), (bands.Q, 4)):
        dos = (
            1e-4
            * degeneracy
            / (2 * np.pi * HBAR**2)
            * np.sqrt(grid.mass_l * grid.mass_t)
            * (1 + 2 * grid.alpha * (grid.ne - grid.offset) * dE)
        )
        result.append(
            float(
                np.sum(
                    dos
                    * occupation(grid.ne * dE, fermi_eV * Q, config.temperature_K)
                    * dE
                )
            )
        )
    return dict(zip(("K", "QA", "QB"), result))


def resolve_fermi(bands, config):
    if config.target_density_cm2 is None:
        ef = config.fermi_eV
    else:
        thermal_eV = KB * config.temperature_K / Q
        lowest = min(bands.K.ne[0], bands.Q.ne[0]) * config.energy_step_eV
        highest = max(bands.K.ne[-1], bands.Q.ne[-1]) * config.energy_step_eV
        low, high = lowest - 50 * thermal_eV, highest + 50 * thermal_eV

        def residual(x):
            return sum(density(bands, config, x).values()) - config.target_density_cm2

        if residual(low) >= 0 or residual(high) <= 0:
            raise ValueError("Target density is outside the finite band-grid capacity")
        ef = brentq(residual, low, high, xtol=1e-14, maxiter=100)
    return float(ef), density(bands, config, ef)
