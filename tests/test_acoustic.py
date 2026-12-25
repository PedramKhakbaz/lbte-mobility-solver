"""Analytic and symmetry checks for elliptical 2D pockets."""

import json
from pathlib import Path
import unittest

import numpy as np

from mrt import run_material, validate_material
from mrt.constants import HBAR, KB, M0, Q
from mrt.io import read_json
from mrt.metrics import bridge

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"
STATE = {"temperature_K": 300, "target_density_cm2": 1e12}


class Acoustic(unittest.TestCase):
    def setUp(self):
        self.params = read_json(EXAMPLES / "materials/rotated-valleys.json")
        self.v = self.params["valleys"][0]
        self.params["valleys"] = [self.v]
        self.v.update(angle_deg=0, m1_m0=0.5, m2_m0=0.5)

    def test_isotropic_limit(self):
        state = {"temperature_K": 300, "fermi_eV": 0}
        result = run_material(self.params, state)
        m = M0 * 0.5
        n = m * KB * 300 * np.log(2) / (np.pi * HBAR**2) * 1e-4
        mu = 1e4 * Q * HBAR**3 * 120 / (m**2 * KB * 300 * (4 * Q)**2)
        self.assertAlmostEqual(result["meta"]["n0"] / n, 1)
        np.testing.assert_allclose(
            result["sheet_tensor"]["mobility_cm2_V_s"], np.eye(2) * mu, rtol=1e-13
        )
        self.assertEqual(result["diagnostics"]["fermi_reference"], "Ev-EF")
        self.assertEqual(result, json.loads(json.dumps(result, allow_nan=False)))
        with self.assertRaisesRegex(ValueError, "K/Q"):
            bridge(result)

    def test_fermi_inversion_and_rotated_resistivity(self):
        self.v.update(m1_m0=0.3, m2_m0=1.2, angle_deg=45)
        r = run_material(self.params, STATE)
        tensor = r["sheet_tensor"]
        mu = np.array(tensor["mobility_cm2_V_s"])
        self.assertAlmostEqual(mu[0, 0], mu[1, 1])
        self.assertAlmostEqual(mu[0, 1] / mu[0, 0], 0.6)
        np.testing.assert_allclose(
            np.array(tensor["conductivity_S"]) @ tensor["resistivity_ohm_square"],
            np.eye(2), atol=1e-13,
        )
        again = run_material(self.params, {
            "temperature_K": 300, "fermi_eV": r["diagnostics"]["resolved_fermi_eV"]
        })
        self.assertAlmostEqual(again["meta"]["n0"] / 1e12, 1, places=12)

    def test_explicit_copies_and_spin_affect_density_only_at_fixed_fermi_level(self):
        state = {"temperature_K": 300, "fermi_eV": 0}
        r = run_material(self.params, state)
        self.v.update(copies=6, spin=1)
        new = run_material(self.params, state)
        self.assertAlmostEqual(new["meta"]["n0"] / r["meta"]["n0"], 3)
        self.assertEqual(r["valleys"]["A"]["tau_s"], new["valleys"]["A"]["tau_s"])

    def test_three_rotations_restore_isotropy(self):
        self.v.update(m1_m0=0.2, m2_m0=1.0)
        self.params["valleys"] = [
            self.v | {"id": str(i), "angle_deg": i * 120} for i in range(3)
        ]
        r = run_material(self.params, STATE)
        mu = np.array(r["sheet_tensor"]["mobility_cm2_V_s"])
        self.assertAlmostEqual(mu[0, 0], mu[1, 1])
        self.assertAlmostEqual(mu[0, 1], 0)
        self.assertAlmostEqual(sum(v["density_cm2"] for v in r["valleys"].values()) / 1e12, 1)

    def test_scaling_with_coupling_and_temperature(self):
        def mobility(t):
            r = run_material(self.params, STATE | {"temperature_K": t})
            return r["sheet_tensor"]["mobility_cm2_V_s"][0][0]

        first = mobility(300)
        self.assertAlmostEqual(first / mobility(600), 2)
        self.v["D1_eV"] *= 2
        self.assertAlmostEqual(first / mobility(300), 4)

    def test_unsupported_fields_and_invalid_populations(self):
        for changes in ({"copies": True}, {"spin": 3}, {"edge_eV": 0.1}, {"D1_eV": 0}):
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                validate_material(self.params | {"valleys": [self.v | changes]})
        with self.assertRaisesRegex(ValueError, "unique"):
            validate_material(self.params | {"valleys": [self.v, self.v]})
        with self.assertRaisesRegex(ValueError, "impurity_density"):
            run_material(self.params, STATE | {"impurity_density_cm2": 1e12})
