"""Phonon and impurity operators assembled on energy-allowed sparse support.

No Matthiessen mobility shortcut: operators are summed before the coupled solve.
"""

import numpy as np
from scipy import sparse
from .bands import snap_grid_steps
from .constants import EPS0, HBAR, KB, Q
from .screening import lookup
from .materials import CHANNELS, mos2_reference


def cell_area(config):
    return 0.5 * np.sqrt(3) * config.lattice_m**2


def energy_delta(initial, final, shift):
    return np.abs(final[None, :] - initial[:, None] - shift) < 1e-3


def optical_kernel(dp, initial, final, phonon_J, config, emission=False):
    """Optical absorption/emission with two-bin energy interpolation."""
    step = config.energy_step_eV * Q
    pl = np.floor(phonon_J / step)
    ph = pl + 1
    sign = -1 if emission else 1
    delta = (ph - phonon_J / step) * energy_delta(initial, final, sign * pl) + (
        phonon_J / step - pl
    ) * energy_delta(initial, final, sign * ph)
    bose = 1 / np.expm1(phonon_J / (KB * config.temperature_K)) + int(emission)
    return (
        bose
        * delta
        * np.pi
        * dp**2
        / (config.mass_density_kg_m2 * cell_area(config) * (phonon_J / HBAR))
    )


def phonon_energies(config, material):
    step = config.energy_step_eV * Q
    energy = {
        mode: np.floor(snap_grid_steps(meV * 0.001 * Q / step)) * step
        for mode, meV in material["phonon_meV"].items()
    }
    if min(energy.values()) <= 0:
        raise ValueError("Energy step is too large to resolve intrinsic phonons")
    return energy


def phonon_energy_blocks(bands, config, material=None):
    if material is None:
        material = mos2_reference()
    energy = phonon_energies(config, material)
    grids = {"K": bands.K.ne, "Q": bands.Q.ne}

    def acoustic(ne, dp):
        return (
            (2 * np.pi / HBAR)
            * 2
            * KB
            * config.temperature_K
            / (2 * config.mass_density_kg_m2 * cell_area(config))
            * dp**2
            / config.sound_velocity_m_s**2
            * energy_delta(ne, ne, 0)
        )

    def block(pair):
        initial, final = (grids[key] for key in pair)
        total = 0.0
        if pair[0] == pair[1]:
            total = acoustic(initial, material["D1_eV"][pair[0]] * Q)
        for mode, count in CHANNELS[pair]:
            dp = material["D0_eV_per_m"][f"{pair}_{mode}"] * Q
            args = (dp, initial, final, energy[mode], config)
            total = total + count * (
                optical_kernel(*args) + optical_kernel(*args, emission=True)
            )
        return HBAR / (2 * np.pi) * total

    return tuple(block(pair) for pair in ("KK", "KQ", "QK", "QQ"))


def coulomb_amplitude(momentum, config):
    """Coulomb amplitude before the elastic delta; diagonal is excluded."""
    thickness, er = config.thickness_m, config.relative_permittivity
    eb, et = config.bottom_dielectric[0], config.top_dielectric[0]
    p = np.asarray(momentum)
    if np.any(p <= 0):
        raise ValueError("The Coulomb diagonal must be excluded before evaluation")
    qad = p * thickness
    c1 = (
        (er - eb) * (er - et) * np.exp(-qad / 2)
        + (er + eb) * (er - et) * np.exp(qad / 2)
    ) / ((er + eb) * (er + et) * np.exp(2 * qad) - (er - eb) * (er - et))
    c2 = (er - eb) * (c1 + np.exp(-qad / 2)) / (er + eb)
    return (
        Q**2
        / (qad * EPS0 * er)
        * (
            (1 / p - p / (p * p + (2 * np.pi / thickness) ** 2))
            * (
                c1 * (np.exp(qad) - 1) / 2
                + c2 * (1 - np.exp(-qad)) / 2
                - np.exp(-qad / 2)
            )
            + (1 / p + p / (p * p + (2 * np.pi / thickness) ** 2))
        )
    )


def surface_mode(config):
    """Return the upper coupled branch or an explicitly specified surface mode."""
    t0, ti, to = config.top_dielectric
    b0, bi, bo = config.bottom_dielectric
    if config.remote_model == "surface_energy":
        energy = config.remote_surface_energy_meV * 0.001 * Q
        inverse_eps = 1 / (ti + bi) - 1 / (b0 + ti)
        return energy, inverse_eps
    if t0 == ti and b0 == bi:
        return 0.0, 0.0
    et, eb = to * 0.001 * Q, bo * 0.001 * Q
    a = ti + bi
    b = -(t0 + bi) * et**2 - (b0 + ti) * eb**2
    c = (t0 + b0) * et * et * eb * eb
    discriminant = b * b - 4 * a * c
    if discriminant < 0:
        raise ValueError("Remote-phonon mode has negative discriminant")
    energy = np.sqrt((-b + np.sqrt(discriminant)) / (2 * a))
    if t0 == ti:
        eps_top_at_mode = ti  # exact vacuum/nonpolar limit; no unused 0/0 arrays.
    else:
        denominator = 1 - (energy / et) ** 2
        if denominator == 0:
            raise ValueError(
                "Degenerate coupled modes require a separate physical treatment"
            )
        eps_top_at_mode = ti + (t0 - ti) / denominator
    inverse_eps = 1 / (bi + eps_top_at_mode) - 1 / (b0 + eps_top_at_mode)
    if not np.isfinite(inverse_eps) or inverse_eps < 0:
        raise ValueError("Unsupported remote-phonon coupling")
    return float(energy), float(inverse_eps)


def extrinsic_blocks(bands, config, screening):
    sk, sq, dq = screening
    nr, nt = config.energy_points, config.angles
    energy, inverse_eps = surface_mode(config)
    pso = int(np.floor(energy / (config.energy_step_eV * Q)))
    index = np.arange(nr)
    elastic = energy_delta(index, index, 0)
    absorb = energy_delta(index, index, pso) if inverse_eps else np.zeros_like(elastic)
    emit = energy_delta(index, index, -pso) if inverse_eps else np.zeros_like(elastic)
    support = sparse.kron(
        np.ones((nt, nt)), sparse.csr_matrix(elastic | absorb | emit), format="coo"
    )
    use = support.row != support.col
    rows, cols = support.row[use], support.col[use]
    ek, eq = bands.K.k_complex, bands.Q.k_complex
    pk, pq = np.abs(ek[rows] - ek[cols]), np.abs(eq[rows] - eq[cols])
    scrk, scrq = lookup(sk, pk, dq), lookup(sq, pq, dq)
    denominator = 1 + scrk + scrq
    if np.any(denominator == 0):
        raise FloatingPointError("Zero dielectric screening denominator")
    ri, ci = rows % nr, cols % nr
    ck, cq = np.zeros_like(pk), np.zeros_like(pq)
    if config.impurity_density_cm2:
        mask = elastic[ri, ci]
        ck[mask], cq[mask] = coulomb_amplitude(pk[mask], config), coulomb_amplitude(
            pq[mask], config
        )
    screened_ck = ((1 + scrq) * ck - scrq * cq) / denominator
    screened_cq = ((1 + scrk) * cq - scrk * ck) / denominator
    impurity_factor = 1e4 * config.impurity_density_cm2 / cell_area(config)
    value_k, value_q = (
        impurity_factor * screened_ck**2,
        impurity_factor * screened_cq**2,
    )
    if inverse_eps:
        bose = 1 / np.expm1(energy / (KB * config.temperature_K))
        transition = absorb[ri, ci] * bose + emit[ri, ci] * (bose + 1)
        factor = energy * Q**2 * inverse_eps / (2 * EPS0 * cell_area(config))
        rk, rq = np.sqrt(factor * transition / pk), np.sqrt(factor * transition / pq)
        value_k += (((1 + scrq) * rk - scrq * rq) / denominator) ** 2
        value_q += (((1 + scrk) * rq - scrk * rk) / denominator) ** 2
    shape = (nr * nt, nr * nt)
    return tuple(
        sparse.coo_matrix((v, (rows, cols)), shape=shape).tocsr()
        for v in (value_k, value_q)
    )


def scattering_matrix(bands, config, screening, material=None):
    kernels = phonon_energy_blocks(bands, config, material)
    angles = np.ones((config.angles, config.angles))
    kk, kq, qk, qq = [
        sparse.kron(angles, sparse.csr_matrix(k), format="csr") for k in kernels
    ]
    if screening is not None:
        extrak, extraq = extrinsic_blocks(bands, config, screening)
        kk, qq = kk + extrak, qq + extraq
    matrix = sparse.bmat([[kk, kq], [qk, qq]], format="csr")
    matrix.eliminate_zeros()
    if not np.all(np.isfinite(matrix.data)) or np.any(matrix.data < 0):
        raise FloatingPointError("Nonfinite or negative scattering matrix elements")
    return matrix
