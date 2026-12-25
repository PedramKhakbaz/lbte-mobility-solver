"""Versioned material inputs and the hexagonal K/Q transition graph."""

from importlib.resources import files
import json
import math


# (phonon wave vector and branch, accessible final valleys per initial valley).
# Spin is conserved. The intravalley acoustic terms are elastic and use D1.
CHANNELS = {
    "KK": (("Gamma_op", 1), ("K_ac", 1), ("K_op", 1)),
    "KQ": (("Q_ac", 3), ("Q_op", 3), ("M_ac", 3), ("M_op", 3)),
    "QK": (("Q_ac", 1), ("Q_op", 1), ("M_ac", 1), ("M_op", 1)),
    "QQ": (
        ("Gamma_op", 1), ("Q_ac", 2), ("Q_op", 2), ("M_ac", 2),
        ("M_op", 2), ("K_ac", 1), ("K_op", 1),
    ),
}


def mos2_reference():
    """Return a fresh, editable copy of the case 26 material parameters."""
    path = files("mrt").joinpath("data/mos2.json")
    return json.loads(path.read_text(encoding="utf-8"))


def _fields(data, required, optional=(), *, name):
    if not isinstance(data, dict) or not all(isinstance(k, str) for k in data):
        raise ValueError(f"{name} must be a JSON object with string keys")
    missing = set(required) - data.keys()
    extra = data.keys() - set(required) - set(optional)
    if missing:
        raise ValueError(f"{name} missing {', '.join(sorted(missing))}")
    if extra:
        raise ValueError(f"{name} has unsupported fields: {', '.join(sorted(extra))}")


def _number(key, x, *, minimum=None):
    if type(x) not in (int, float) or not math.isfinite(x):
        raise ValueError(f"{key} must be a finite number")
    if minimum is not None and x < minimum:
        raise ValueError(f"{key} must be at least {minimum}")


def _positive(key, x):
    _number(key, x)
    if x <= 0:
        raise ValueError(f"{key} must be positive")


def _positive_group(material, group, keys):
    _fields(material[group], keys, name=group)
    for key, x in material[group].items():
        _positive(f"{group}.{key}", x)


def _validate_kq(material):
    if material["carrier"] != "electron":
        raise ValueError("hexagonal-kq supports electrons only")
    _positive_group(material, "layer", ("lattice_m", "mass_density_kg_m2", "sound_velocity_m_s"))
    if material["screening"] is not None:
        _positive_group(material, "screening", ("relative_permittivity", "thickness_m"))
    bands = material["bands"]
    masses = ("K_mass_m0", "Q_mass_l_m0", "Q_mass_t_m0")
    alphas = ("K_alpha_per_eV", "Q_alpha_per_eV")
    _fields(bands, (*masses, *alphas, "Q_minus_K_eV", "Q_axes_rad"), name="bands")
    for key in masses:
        _positive(key, bands[key])
    for key in alphas:
        _number(key, bands[key], minimum=0)
    _number("Q_minus_K_eV", bands["Q_minus_K_eV"])
    axes = bands["Q_axes_rad"]
    if not isinstance(axes, list) or len(axes) != 3:
        raise ValueError("Q_axes_rad requires [QA, QB1, QB2] in radians")
    for angle in axes:
        _number("Q_axes_rad", angle)
        if abs(angle) > 2 * math.pi:
            raise ValueError("Q_axes_rad values must lie within one turn of zero")
    # The reference transverse QB weight uses QB2 twice. Bound its trace error.
    if abs(math.sin(axes[1]) ** 2 - math.sin(axes[2]) ** 2) > 1e-6:
        raise ValueError("Q_axes_rad violates the shared QB orientation convention")
    modes = {mode for modes in CHANNELS.values() for mode, _ in modes}
    channels = {f"{pair}_{mode}" for pair, modes in CHANNELS.items() for mode, _ in modes}
    _positive_group(material, "phonon_meV", modes)
    _positive_group(material, "D1_eV", ("K", "Q"))
    _fields(material["D0_eV_per_m"], channels, name="D0_eV_per_m")
    for key, x in material["D0_eV_per_m"].items():
        _number(f"D0_eV_per_m.{key}", x, minimum=0)


def _validate_acoustic(material):
    if material["carrier"] not in ("electron", "hole"):
        raise ValueError("carrier must be electron or hole")
    _positive("elastic_modulus_N_m", material["elastic_modulus_N_m"])
    valleys = material["valleys"]
    if not isinstance(valleys, list) or not valleys:
        raise ValueError("valleys must be a nonempty array")
    names = set()
    for i, valley in enumerate(valleys):
        _fields(
            valley,
            ("id", "edge_eV", "m1_m0", "m2_m0", "angle_deg", "copies", "spin", "D1_eV"),
            name=f"valleys[{i}]",
        )
        name = valley["id"]
        if not isinstance(name, str) or not name.strip() or name in names:
            raise ValueError("Valley id must be unique and nonempty")
        names.add(name)
        for key in ("m1_m0", "m2_m0", "D1_eV"):
            _positive(key, valley[key])
        for key in ("copies", "spin"):
            if type(valley[key]) is not int or valley[key] < 1:
                raise ValueError(f"{key} must be a positive integer")
        if valley["spin"] not in (1, 2):
            raise ValueError("spin must be 1 or 2")
        _number("angle_deg", valley["angle_deg"])
        _number("edge_eV", valley["edge_eV"], minimum=0)
    if min(v["edge_eV"] for v in valleys) != 0:
        raise ValueError("At least one valley must set edge_eV to zero")


def validate_material(material):
    """Check completeness, units encoded in keys and supported model topology."""
    common = ("schema_version", "id", "revision", "source", "model", "carrier")
    if not isinstance(material, dict):
        raise ValueError("material must be a JSON object")
    if type(material.get("schema_version")) is not int or material["schema_version"] != 1:
        raise ValueError("Expected integer schema_version 1")
    for key in common[1:]:
        if not isinstance(material.get(key), str) or not material[key].strip():
            raise ValueError(f"material.{key} must be a nonempty string")
    if material["model"] == "hexagonal-kq":
        _fields(material, (*common, "layer", "bands", "screening", "phonon_meV",
                           "D1_eV", "D0_eV_per_m"), name="material")
        _validate_kq(material)
    elif material["model"] == "elliptic-acoustic":
        _fields(material, (*common, "elastic_modulus_N_m", "valleys"), name="material")
        _validate_acoustic(material)
    else:
        raise ValueError(f"Unsupported material model: {material['model']}")


def validate_state(state, required=(), optional=()):
    controls = ("fermi_eV", "target_density_cm2")
    _fields(state, ("temperature_K", *required), (*controls, *optional), name="state")
    _positive("temperature_K", state["temperature_K"])
    if sum(key in state for key in controls) != 1:
        raise ValueError("Supply exactly one of fermi_eV and target_density_cm2")
    if "fermi_eV" in state:
        _number("fermi_eV", state["fermi_eV"])
    else:
        _positive("target_density_cm2", state["target_density_cm2"])
