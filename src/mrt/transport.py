"""Coupled linearized BTE and angular elimination/restoration."""

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu
from .constants import HBAR, KB, Q
from .statistics import occupation
from .scattering import cell_area


def angular_indices(config, direction):
    nt, nr = config.angles, config.energy_points
    if direction == "l":
        removed = [nt // 4 - 1, nt // 4, 3 * nt // 4 - 1, 3 * nt // 4]
        source = nt // 4 - 2
    elif direction == "t":
        removed = [0, nt // 2 - 1, nt // 2, nt - 1]
        source = 0
    else:
        raise ValueError("direction must be l or t")
    kept_angles = np.delete(np.arange(nt), removed)
    within = (kept_angles[:, None] * nr + np.arange(nr)).ravel()
    return np.concatenate([within, within + nt * nr]), kept_angles, source


def restore_relaxation(reduced, config, kept_angles, source):
    nr, nt = config.energy_points, config.angles
    blocks = reduced.reshape(2, nt - 4, nr)
    restored = np.empty((2, nt, nr))
    for valley in range(2):
        restored[valley] = blocks[valley, source]
        restored[valley, kept_angles] = blocks[valley]
    return restored.reshape(2, nt * nr)


def collision_operator(m2, bands, config, ef_J):
    energies = (
        np.concatenate([np.tile(g.ne, config.angles) for g in (bands.K, bands.Q)])
        * config.energy_step_eV
        * Q
    )
    f = occupation(energies, ef_J, config.temperature_K)
    if np.any((f == 0) | (f == 1)):
        raise ValueError(
            "Occupation saturation makes BTE ratios undefined; reduce the state/grid range"
        )
    phase = np.concatenate([g.k_mid / g.dE_dk for g in (bands.K, bands.Q)]) * (
        2 * np.pi / config.angles
    )
    phase *= cell_area(config) / (2 * np.pi * HBAR)
    coo = m2.tocoo()
    r, c = coo.row, coo.col
    b = coo.data * (1 - f[c]) / (1 - f[r]) * phase[c]
    cc = -coo.data * f[r] / f[c] * phase[c]
    diagonal = np.bincount(r, weights=b, minlength=m2.shape[0])
    matrix = sparse.coo_matrix((cc, (r, c)), shape=m2.shape).tocsr() + sparse.diags(
        diagonal
    )
    matrix.eliminate_zeros()
    return matrix.tocsr(), f


def solve_response(matrix, f, bands, config):
    thermal = KB * config.temperature_K
    responses, diagnostics = {}, {}
    for direction in ("l", "t"):
        velocity = np.concatenate(
            [getattr(g, f"velocity_{direction}") for g in (bands.K, bands.Q)]
        )
        rhs = velocity * f * (1 - f) / thermal
        keep, angles, source = angular_indices(config, direction)
        reduced = matrix[keep, :][:, keep].tocsc()
        # Scalar rescaling improves numerical range without changing the equation.
        scale = float(np.max(np.abs(reduced.data)))
        if not np.isfinite(scale) or scale <= 0:
            raise FloatingPointError("Invalid collision operator scale")
        lu = splu(reduced / scale)
        g = lu.solve(rhs[keep] / scale)
        residual = reduced @ g - rhs[keep]
        relative = float(np.linalg.norm(residual) / np.linalg.norm(rhs[keep]))
        if not np.isfinite(relative) or relative > 1e-9:
            raise FloatingPointError(
                f"{direction} solve residual {relative} exceeds 1e-9"
            )
        tau = thermal * g / (velocity[keep] * f[keep] * (1 - f[keep]))
        if not np.all(np.isfinite(tau)):
            raise FloatingPointError("Nonfinite relaxation response")
        responses[direction] = restore_relaxation(tau, config, angles, source)
        diagnostics[f"relative_residual_{direction}"] = relative
        diagnostics[f"reduced_unknowns_{direction}"] = len(keep)
        diagnostics[f"lu_nonzeros_{direction}"] = int(lu.L.nnz + lu.U.nnz)
    return responses, diagnostics


def mobility_contributions(grid, density_per_valley_cm2, tau, direction, config, ef_J):
    f = occupation(grid.ne * config.energy_step_eV * Q, ef_J, config.temperature_K)
    derivative = np.tile(f * (1 - f) / (KB * config.temperature_K), config.angles)
    velocity = getattr(grid, f"velocity_{direction}")
    return (
        Q
        / density_per_valley_cm2
        / (4 * np.pi**2)
        * velocity**2
        * tau
        * derivative
        * grid.dk
        * grid.k_mid
        * (2 * np.pi / config.angles)
        * 2
    )
