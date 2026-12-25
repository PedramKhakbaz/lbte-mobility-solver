"""Nonparabolic effective-mass bands and angle-major state ordering."""

from dataclasses import dataclass
from importlib.resources import files
import numpy as np

from .constants import HBAR, M0, Q
from .datasets import decode_arrays
from .materials import mos2_reference


def load_dataset(name="Uniaxial"):
    if name not in ("Uniaxial", "Biaxial"):
        raise ValueError("Unknown bundled dataset")
    with files("mrt").joinpath(f"data/{name}.npz").open("rb") as handle:
        with np.load(handle, allow_pickle=False) as data:
            return decode_arrays(data)


@dataclass
class ValleyGrid:
    ne: np.ndarray
    offset: int
    mass_l: float
    mass_t: float
    alpha: float
    theta: np.ndarray
    mass_angle: np.ndarray
    k_edge: np.ndarray
    k_mid: np.ndarray
    dk: np.ndarray
    dE_dk: np.ndarray
    velocity_l: np.ndarray
    velocity_t: np.ndarray
    k_complex: np.ndarray


@dataclass
class BandModel:
    K: ValleyGrid
    Q: ValleyGrid
    theta_QA: float
    theta_QB1: float
    theta_QB2: float
    edge_energies_J: np.ndarray
    delta_Q_eV: float


def _grid(config, offset, ml, mt, alpha):
    nt, nr = config.angles, config.energy_points
    dE = config.energy_step_eV * Q
    theta = np.arange(1, nt + 1) * (2 * np.pi / nt) - np.pi / nt
    mass_angle = 1 / (np.cos(theta) ** 2 / ml + np.sin(theta) ** 2 / mt)
    ne = np.arange(1, nr + 1) + offset
    ekin = (ne - offset) * dE
    momentum = np.sqrt(2 * mass_angle[:, None] * ekin * (1 + alpha * ekin))
    k = momentum / HBAR
    dk = np.diff(k, axis=1, prepend=0.0)
    kmid = k - dk / 2
    der = HBAR * momentum / (mass_angle[:, None] * (1 + 2 * alpha * ekin))
    vl = momentum / (ml * (1 + 2 * alpha * ekin)) * np.cos(theta[:, None])
    vt = momentum / (mt * (1 + 2 * alpha * ekin)) * np.sin(theta[:, None])
    return ValleyGrid(
        ne,
        offset,
        ml,
        mt,
        alpha,
        theta,
        mass_angle,
        k.ravel(),
        kmid.ravel(),
        dk.ravel(),
        der.ravel(),
        vl.ravel(),
        vt.ravel(),
        (kmid * np.exp(1j * theta[:, None])).ravel(),
    )


def _dataset_edges(config):
    data = load_dataset()
    s = config.strain_case - 1

    def scalar(key):
        return float(data[key].ravel()[s])

    edges = (
        np.array(
            [
                scalar("E0K") * 13.6 + 0.002112,
                scalar("E0Q") * 13.6,
                scalar("E0QB1") * 13.6,
                scalar("E0QB2") * 13.6,
            ]
        )
        * Q
    )
    axes = (scalar("thetaQ"), scalar("thetaQB1"), scalar("thetaQB2"))
    return edges, axes


def snap_grid_steps(steps):
    """Preserve exact bin boundaries across floating point unit conversions."""
    nearest = np.rint(steps)
    return np.where(abs(steps - nearest) <= 4 * np.spacing(steps), nearest, steps)


def build_bands(config, material=None):
    if material is None:
        params = mos2_reference()["bands"]
        edges, axes = _dataset_edges(config)
    else:
        params = material["bands"]
        # Explicit inputs are already energies in eV relative to K.
        edges = np.array([0.0] + [params["Q_minus_K_eV"]] * 3) * Q
        axes = params["Q_axes_rad"]
    minimum = min(edges)
    # Use a common Q branch, including for strain-dependent extrema.
    qmin = min(edges[1:])
    steps = (np.array([edges[0], qmin]) - minimum) / (config.energy_step_eV * Q)
    if material is not None:
        steps = snap_grid_steps(steps)
    offsets = np.floor(steps).astype(int)
    mk = params["K_mass_m0"] * M0
    return BandModel(
        _grid(config, offsets[0], mk, mk, params["K_alpha_per_eV"] / Q),
        _grid(
            config, offsets[1], params["Q_mass_l_m0"] * M0,
            params["Q_mass_t_m0"] * M0, params["Q_alpha_per_eV"] / Q,
        ),
        *axes,
        edges,
        float((qmin - minimum) / Q),
    )


def angular_factors(bands):
    angles_a = bands.theta_QA + np.array([0, 1, 3, 4]) * np.pi / 3
    # QB longitudinal and transverse factors use distinct orientation conventions.
    ca = np.sum(np.cos(angles_a) ** 2)
    sa = np.sum(np.sin(angles_a) ** 2)
    cb = np.cos(bands.theta_QB1) ** 2 + np.cos(bands.theta_QB2 + np.pi) ** 2
    sb = np.sin(bands.theta_QB2) ** 2 + np.sin(bands.theta_QB2 + np.pi) ** 2
    return float(ca), float(sa), float(cb), float(sb)
