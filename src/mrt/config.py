"""Validated simulation parameters in explicit physical units."""

from dataclasses import asdict, dataclass, fields
from difflib import get_close_matches
import math
from numbers import Real

from .materials import mos2_reference

_REFERENCE = mos2_reference()

# Relative static/intermediate permittivities, transverse optical energy [meV].
DIELECTRICS = {
    "vacuum": (1.0, 1.0, 0.0),
    "SiO2": (3.90, 2.5, 55.60),
    "HfO2": (23.0, 5.03, 12.40),
    "ZrO2": (24.0, 4.0, 16.67),
    "CaF2": (6.40, 1.82, 31.87),
    "hBN": (5.09, 4.10, 93.07),
    "AlN": (9.14, 4.8, 81.4),
    "Al2O3": (12.53, 3.1, 48.18),
    "SrTiO3": (300.0, 6.29, 11.96),
    "SrTiO3_12p88": (12.88, 6.29, 57.9),
}


@dataclass(frozen=True)
class SolverConfig:
    """Low-field transport inputs; target density takes precedence over Fermi level.

    Dielectrics accept a preset name or (eps_static, eps_intermediate, TO_meV).
    Use ``to_dict`` and ``from_dict`` for portable JSON configurations.
    """

    temperature_K: float = 300.0
    fermi_eV: float = 0.0121
    target_density_cm2: float | None = None
    impurity_density_cm2: float = 1e12
    top_dielectric: tuple[float, float, float] = DIELECTRICS["vacuum"]
    bottom_dielectric: tuple[float, float, float] = DIELECTRICS["SrTiO3"]
    energy_step_eV: float = 0.001
    energy_points: int = 150  # K/Q screening requires equal resolutions.
    angles: int = 16
    strain_case: int = 26  # One-based dataset index; 26 is unstrained.
    lattice_m: float = _REFERENCE["layer"]["lattice_m"]
    thickness_m: float = _REFERENCE["screening"]["thickness_m"]
    relative_permittivity: float = _REFERENCE["screening"]["relative_permittivity"]
    mass_density_kg_m2: float = _REFERENCE["layer"]["mass_density_kg_m2"]
    sound_velocity_m_s: float = _REFERENCE["layer"]["sound_velocity_m_s"]
    remote_model: str = "coupled_upper"
    remote_surface_energy_meV: float | None = (
        None  # Explicit surface_energy convention.
    )
    label: str = ""

    def __post_init__(self):
        def finite(key, value):
            if (
                isinstance(value, bool)
                or not isinstance(value, Real)
                or not math.isfinite(value)
            ):
                raise ValueError(f"{key} must be a finite number")

        for key in (
            "temperature_K",
            "energy_step_eV",
            "lattice_m",
            "thickness_m",
            "relative_permittivity",
            "mass_density_kg_m2",
            "sound_velocity_m_s",
        ):
            finite(key, getattr(self, key))
            if getattr(self, key) <= 0:
                raise ValueError(f"{key} must be finite and positive")
        finite("fermi_eV", self.fermi_eV)
        finite("impurity_density_cm2", self.impurity_density_cm2)
        if self.impurity_density_cm2 < 0:
            raise ValueError("impurity_density_cm2 must be finite and nonnegative")
        if self.target_density_cm2 is not None:
            finite("target_density_cm2", self.target_density_cm2)
            if self.target_density_cm2 <= 0:
                raise ValueError("target_density_cm2 must be finite and positive")
        for key in ("energy_points", "angles", "strain_case"):
            if type(getattr(self, key)) is not int:
                raise ValueError(f"{key} must be an integer")
        if self.energy_points < 2 or self.angles < 8 or self.angles % 4:
            raise ValueError("Need >=2 energy points and >=8 angles divisible by four")
        if not 1 <= self.strain_case <= 102:
            raise ValueError("strain_case is a one-based Uniaxial case in 1..102")
        for name in ("top_dielectric", "bottom_dielectric"):
            values = getattr(self, name)
            if isinstance(values, str):
                if values not in DIELECTRICS:
                    raise ValueError(
                        f"Unknown dielectric {values!r}; choose from {', '.join(DIELECTRICS)}"
                    )
                values = DIELECTRICS[values]
            if not isinstance(values, (list, tuple)) or len(values) != 3:
                raise ValueError(f"{name} needs a preset name or three finite numbers")
            for value in values:
                finite(name, value)
            values = tuple(float(x) for x in values)
            if values[0] < values[1] or values[1] <= 0 or values[2] < 0:
                raise ValueError(
                    f"{name}: require eps_static >= eps_intermediate > 0 and energy >= 0"
                )
            if values[0] > values[1] and values[2] == 0:
                raise ValueError(
                    f"{name}: a polar dielectric needs a positive phonon energy"
                )
            object.__setattr__(self, name, values)
        if self.remote_model not in ("coupled_upper", "surface_energy"):
            raise ValueError("remote_model must be coupled_upper or surface_energy")
        if self.remote_model == "surface_energy":
            if self.top_dielectric != DIELECTRICS["vacuum"]:
                raise ValueError("surface_energy requires vacuum above the sheet")
            finite("remote_surface_energy_meV", self.remote_surface_energy_meV)
            if self.remote_surface_energy_meV <= 0:
                raise ValueError(
                    "surface_energy requires an explicit positive surface energy"
                )
        elif self.remote_surface_energy_meV is not None:
            raise ValueError(
                "remote_surface_energy_meV requires remote_model='surface_energy'"
            )
        if not isinstance(self.label, str):
            raise ValueError("label must be a string")

    def to_dict(self):
        return asdict(self)

    @classmethod
    def from_dict(cls, values):
        if not isinstance(values, dict):
            raise ValueError("Configuration must be a JSON object")
        known = {field.name for field in fields(cls)}
        for key in values:
            if key not in known:
                matches = get_close_matches(str(key), known, n=1)
                hint = f"; did you mean {matches[0]!r}?" if matches else ""
                raise ValueError(f"Unknown configuration key {key!r}{hint}")
        return cls(**values)
