"""Static screening with finite-thickness form-factor quadrature.

Retains fixed theta_q=0, separate K/Q sampling, and nearest-lower lookup.
"""

import numpy as np
from .constants import HBAR, KB, EPS0, Q
from .statistics import occupation


def momentum_grid(bands, config):
    # Antipodal states exist on this mesh. Chunking also reproduces the exact
    # complex-distance operation without two dense N x N arrays.
    maximum = 0.0
    for grid in (bands.K, bands.Q):
        for start in range(0, grid.k_complex.size, 128):
            maximum = max(
                maximum,
                float(
                    np.max(
                        np.abs(
                            grid.k_complex[start : start + 128, None]
                            - grid.k_complex[None, :]
                        )
                    )
                ),
            )
    dq = 1.01 * maximum / config.energy_points
    return dq * np.arange(1, config.energy_points + 1), dq


def polarization(grid, qgrid, config, ef_J):
    nr, nt = config.energy_points, config.angles
    dE, dt = config.energy_step_eV * Q, 2 * np.pi / nt
    E1 = grid.ne[:, None] * dE
    kin = E1 - grid.offset * dE
    k = np.sqrt(2 * grid.mass_angle[None, :] * kin * (1 + grid.alpha * kin)) / HBAR
    f1 = occupation(E1, ef_J, config.temperature_K)
    factors = []
    for momentum in qgrid:
        gamma = (
            HBAR**2
            / 2
            * (
                (k * np.cos(grid.theta) + momentum) ** 2 / grid.mass_l
                + (k * np.sin(grid.theta)) ** 2 / grid.mass_t
            )
        )
        if grid.alpha == 0:
            shifted = gamma
        else:
            shifted = (-1 + np.sqrt(1 + 4 * grid.alpha * gamma)) / (2 * grid.alpha)
        E2 = grid.offset * dE + shifted
        f2 = occupation(E2, ef_J, config.temperature_K)
        difference = E2 - E1
        # Analytic removable limit is only used at exact degeneracy.
        quotient = np.divide(
            f2 - f1, difference, out=np.zeros_like(E2), where=difference != 0
        )
        equal = difference == 0
        quotient[equal] = np.broadcast_to(
            -f1 * (1 - f1) / (KB * config.temperature_K), E2.shape
        )[equal]
        terms = (
            2
            * grid.mass_angle
            / (2 * np.pi * HBAR) ** 2
            * quotient
            * dE
            * dt
            * (1 + 2 * grid.alpha * kin)
        )
        factors.append(np.sum(terms))
    return np.asarray(factors)


def form_factor(qgrid, config):
    nr = config.energy_points
    thickness = config.thickness_m
    er = config.relative_permittivity
    eb, et = config.bottom_dielectric[0], config.top_dielectric[0]
    dz = thickness / nr
    z = np.arange(1, nr + 1) * dz
    weights = 2 / thickness * np.sin(np.pi * z / thickness) ** 2 * dz
    out = []
    for p in qgrid:
        c1 = (
            (er - eb) * (er - et) * np.exp(-p * np.abs(z))
            + (er + eb) * (er - et) * np.exp(-p * (np.abs(thickness - z) - thickness))
        ) / ((er + eb) * (er + et) * np.exp(2 * p * thickness) - (er - eb) * (er - et))
        c2 = (er - eb) * (c1 + np.exp(-p * np.abs(z))) / (er + eb)
        aa = (
            (Q**2 / (2 * p * EPS0 * er))
            * (p * EPS0 * (er + eb) / Q**2)
            * (
                np.exp(-p * np.abs(z[:, None] - z[None, :]))
                + np.exp(p * z[:, None]) * c1
                + np.exp(-p * z[:, None]) * c2
            )
        )
        out.append(np.sum(np.sum(aa * weights[None, :], axis=1) * weights))
    return np.asarray(out)


def build_screening(bands, config, ef_J):
    qgrid, dq = momentum_grid(bands, config)
    ff = form_factor(qgrid, config)
    prefactor = -(Q**2) / (
        EPS0 * (config.relative_permittivity + config.bottom_dielectric[0])
    )
    sk = prefactor * 2 * polarization(bands.K, qgrid, config, ef_J) * ff / qgrid
    sq = prefactor * 6 * polarization(bands.Q, qgrid, config, ef_J) * ff / qgrid
    if not np.all(np.isfinite([sk, sq])):
        raise FloatingPointError("Nonfinite static screening")
    return sk, sq, dq


def lookup(values, momentum, dq):
    indices = np.floor(momentum / dq).astype(int)  # Zero-based nearest-lower sample.
    if np.any(indices < 0) or np.any(indices >= len(values)):
        raise ValueError("Screening lookup outside the tabulated momentum grid")
    return values[indices]
