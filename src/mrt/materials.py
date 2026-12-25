"""Material parameters and the transition graph of the hexagonal K/Q model."""

from importlib.resources import files
import json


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
