"""Transcription, unit conversions and reduced intrinsic example runs."""

from pathlib import Path
import math
import unittest

from mrt import run_material
from mrt.io import read_json

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


class TmdcInputs(unittest.TestCase):
    def test_ws2_mass_per_cell_and_mode_averages(self):
        params = read_json(EXAMPLES / "materials/ws2.json")
        area = math.sqrt(3) / 2 * (3.10e-10)**2
        mass = (183.84 + 2 * 32.06) * 1.66053906892e-27
        self.assertAlmostEqual(params["layer"]["mass_density_kg_m2"] * area / mass, 1)
        self.assertEqual(params["phonon_meV"]["K_ac"], (17.4 + 23.6) / 2)
        self.assertAlmostEqual(params["phonon_meV"]["Q_op"], (45.3 + 42.3 + 50) / 3, 6)
        self.assertEqual(params["D0_eV_per_m"]["KQ_Q_ac"], 7.3e8 * 100)
        self.assertEqual(params["D0_eV_per_m"]["QK_Q_ac"], 1.4e8 * 100)

    def test_example_density_and_intervalley_support(self):
        state = read_json(EXAMPLES / "states/intrinsic.json")
        for name, offset in (("MoSe2", 28), ("WS2", 67), ("WSe2", 16)):
            with self.subTest(material=name):
                params = read_json(EXAMPLES / f"materials/{name.lower()}.json")
                self.assertEqual(params["id"], name)
                self.assertIsNone(params["screening"])
                result = run_material(params, state | {"angles": 8, "energy_points": 100})
                diag = result["diagnostics"]
                self.assertAlmostEqual(diag["Q_minus_K_grid_eV"] * 1000, offset)
                self.assertTrue(all(diag["intervalley_nonzeros"].values()))
                meta = result["meta"]
                self.assertAlmostEqual(meta["n0"] / state["target_density_cm2"], 1)
                self.assertGreater(meta["muAT_g"], 0)
                self.assertAlmostEqual(meta["muAT_g"] / meta["muZT_g"], 1)
