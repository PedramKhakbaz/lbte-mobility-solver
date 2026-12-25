"""Check the directed intervalley couplings and the named parameter set."""

import unittest
from mrt.materials import CHANNELS, mos2_reference


class Channels(unittest.TestCase):
    def test_inventory(self):
        params = mos2_reference()
        keys = {
            f"{pair}_{mode}" for pair, modes in CHANNELS.items() for mode, _ in modes
        }
        self.assertEqual(keys, set(params["D0_eV_per_m"]))
        self.assertEqual(len(keys), 18)
        self.assertEqual(params["D0_eV_per_m"]["KQ_Q_ac"], 9.3e9)
        self.assertEqual(params["D0_eV_per_m"]["QK_Q_ac"], 1.5e10)
        self.assertEqual(dict(CHANNELS["KQ"])["Q_ac"], 3)
        self.assertEqual(dict(CHANNELS["QK"])["Q_ac"], 1)

    def test_reference_is_not_shared(self):
        mos2_reference()["bands"]["K_mass_m0"] = 1.0
        self.assertEqual(mos2_reference()["bands"]["K_mass_m0"], 0.47)
