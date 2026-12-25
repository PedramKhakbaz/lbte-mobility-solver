"""Energy thresholds and the common elastic limit of both transport models."""

import unittest

from mrt import SolverConfig, mos2_reference, run_material
from mrt.constants import Q
from mrt.scattering import phonon_energies


class GridLimits(unittest.TestCase):
    def test_exact_and_subthreshold_phonons(self):
        material = mos2_reference()
        material["phonon_meV"].update(K_op=45, K_ac=14.999, M_op=39)
        energies = phonon_energies(SolverConfig(energy_step_eV=0.003), material)
        for key, wanted in (("K_op", 45), ("K_ac", 12), ("M_op", 39)):
            with self.subTest(key=key):
                self.assertAlmostEqual(energies[key] * 1e3 / Q, wanted)

    def test_refined_kq_grid_approaches_continuum_acoustic_limit(self):
        # Eight equivalent circular pockets with no intervalley transitions.
        params = mos2_reference()
        params.update(id="circular", source="Synthetic elastic limit", screening=None)
        params["bands"].update(
            K_mass_m0=0.5, Q_mass_l_m0=0.5, Q_mass_t_m0=0.5,
            K_alpha_per_eV=0, Q_alpha_per_eV=0, Q_minus_K_eV=0,
            Q_axes_rad=[1.0471975511965976, 0, 0],
        )
        params["D0_eV_per_m"] = dict.fromkeys(params["D0_eV_per_m"], 0)
        params["D1_eV"] = {"K": 4, "Q": 4}
        layer = params["layer"]
        continuum = {
            "schema_version": 1, "id": "circular", "revision": "1",
            "model": "elliptic-acoustic", "carrier": "electron",
            "source": "Synthetic elastic limit",
            "elastic_modulus_N_m": (
                layer["mass_density_kg_m2"] * layer["sound_velocity_m_s"]**2
            ),
            "valleys": [{
                "id": "pocket", "edge_eV": 0, "m1_m0": 0.5, "m2_m0": 0.5,
                "angle_deg": 0, "copies": 8, "spin": 2, "D1_eV": 4,
            }],
        }
        state = {"temperature_K": 300, "fermi_eV": 0}
        exact = run_material(continuum, state)
        target_mu = exact["sheet_tensor"]["mobility_cm2_V_s"][0][0]
        prior_mu = prior_n = float("inf")
        for count in (64, 128, 256, 512):
            grid = {"energy_points": count, "angles": 8, "energy_step_eV": 0.256 / count}
            result = run_material(params, state | grid)
            mu_error = abs(result["meta"]["muAT_g"] / target_mu - 1)
            n_error = abs(result["meta"]["n0"] / exact["meta"]["n0"] - 1)
            self.assertLess(mu_error, prior_mu)
            self.assertLess(n_error, prior_n)
            prior_mu, prior_n = mu_error, n_error
        self.assertLess(mu_error, 0.011)
        self.assertLess(n_error, 0.008)
