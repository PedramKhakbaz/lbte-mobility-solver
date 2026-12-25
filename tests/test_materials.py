"""Material/state separation, reproducibility and checks on the active physics."""

from contextlib import redirect_stderr, redirect_stdout
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from mrt import SolverConfig, mos2_reference, run_material, validate_material
from mrt.bands import build_bands
from mrt.cli import main
from mrt.io import read_json
from mrt.scattering import phonon_energy_blocks
from mrt.validation import compare, select_references

STATE = {
    "temperature_K": 300,
    "target_density_cm2": 1e12,
    "energy_points": 45,
    "angles": 8,
}
STACK = {
    "top_dielectric": "vacuum",
    "bottom_dielectric": "SiO2",
    "impurity_density_cm2": 1e12,
}


class MaterialInputs(unittest.TestCase):
    def test_incomplete_or_incompatible_inputs_rejected(self):
        for path, invalid in [
            ("schema_version", True),
            ("model", "unknown"),
            ("carrier", "hole"),
            ("source", " "),
            ("layer.lattice_m", -3),
            ("screening.thickness_m", 0),
            ("bands.K_mass_m0", float("nan")),
            ("bands.Q_mass_t_m0", "0.5"),
            ("bands.Q_alpha_per_eV", -0.5),
            ("bands.Q_axes_rad", [0, 0, 90]),
            ("bands.Q_axes_rad", [0, 0, 1]),
            ("D1_eV.K", 0),
            ("D0_eV_per_m.QK_M_ac", False),
            ("phonon_meV.M_ac", 0),
        ]:
            params = mos2_reference()
            target = params
            *fields, key = path.split(".")
            for field in fields:
                target = target[field]
            target[key] = invalid
            with self.subTest(path=path), self.assertRaises(ValueError):
                validate_material(params)
        params = mos2_reference()
        del params["D0_eV_per_m"]["QK_M_op"]
        with self.assertRaisesRegex(ValueError, "QK_M_op"):
            validate_material(params)
        with self.assertRaisesRegex(ValueError, "K_mass_kg"):
            validate_material(mos2_reference() | {"K_mass_kg": 0.1})

    def test_state_cannot_supply_a_partial_material(self):
        for extra in ({}, {"strain_case": 26}, {"fermi_eV": 0.1}, {"lattice_m": 3e-10}):
            state = STATE if not extra else STATE | STACK | extra
            with self.subTest(extra=extra), self.assertRaises(ValueError):
                run_material(mos2_reference(), state)
        intrinsic = mos2_reference() | {"screening": None}
        with self.assertRaisesRegex(ValueError, "bottom_dielectric"):
            run_material(intrinsic, STATE | STACK)
        with self.assertRaisesRegex(ValueError, "exactly one"):
            run_material(intrinsic, {"temperature_K": 300})

    def test_nested_duplicate_keys_rejected(self):
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "in.json"
            path.write_text('{"bands":{"K_mass_m0":0.5,"K_mass_m0":1}}')
            with self.assertRaisesRegex(ValueError, "Duplicate JSON key"):
                read_json(path)

    def test_case_26_matches_fixed_sio2_benchmark_without_band_archive(self):
        record = select_references("sio2")[0]
        state = STACK | {"temperature_K": 300, "fermi_eV": record["config"]["fermi_eV"]}
        with patch("mrt.bands.load_dataset", side_effect=AssertionError):
            result = run_material(mos2_reference(), state)
        self.assertTrue(compare(result, record)["passed"])
        self.assertNotIn("band_npz_sha256", result["provenance"])
        self.assertEqual(result["diagnostics"]["Q_minus_K_grid_eV"], 0.16)

    def test_reversed_edge_order_and_parabolic_screening(self):
        params = mos2_reference()
        params["bands"].update(Q_minus_K_eV=-0.011, K_alpha_per_eV=0, Q_alpha_per_eV=0)
        result = run_material(params, STATE | STACK)
        self.assertAlmostEqual(result["diagnostics"]["Q_minus_K_grid_eV"], -0.011)
        self.assertGreater(result["meta"]["n0QA"], result["meta"]["n0K"])
        self.assertAlmostEqual(result["meta"]["n0"] / STATE["target_density_cm2"], 1)
        self.assertTrue(all(result["diagnostics"]["intervalley_nonzeros"].values()))
        self.assertTrue(np.isfinite(result["meta"]["muAT_g"]))

    def test_forward_parameter_affects_only_forward_block(self):
        params = mos2_reference()
        params["bands"]["Q_minus_K_eV"] = 0.015
        config = SolverConfig(energy_points=60, angles=8)
        bands = build_bands(config, params)
        original = phonon_energy_blocks(bands, config, params)
        params["D0_eV_per_m"]["KQ_Q_ac"] *= 2
        updated = phonon_energy_blocks(bands, config, params)
        for i in (0, 2, 3):
            np.testing.assert_array_equal(original[i], updated[i])
        self.assertGreater(np.max(updated[1] - original[1]), 0)

    def test_inputs_are_preserved_and_hashes_follow_content(self):
        params = mos2_reference() | {"screening": None}
        state = STATE.copy()
        with patch("mrt.solver.build_screening", side_effect=AssertionError):
            one = run_material(params, state)
            two = run_material(dict(reversed(list(params.items()))), state)
            params["D1_eV"]["K"] *= 2
            three = run_material(params, state)
        self.assertEqual(one["provenance"], two["provenance"])
        self.assertNotEqual(one["provenance"]["material_sha256"],
                            three["provenance"]["material_sha256"])
        self.assertEqual(one["material"]["D1_eV"]["K"], 4.5)
        self.assertLess(three["meta"]["muAT_g"], one["meta"]["muAT_g"])
        self.assertNotIn("DIback", one["meta"])
        state.clear()
        self.assertEqual(one["state"], STATE)

    def test_cli_template_check_and_run(self):
        with tempfile.TemporaryDirectory() as work, redirect_stdout(io.StringIO()), \
                redirect_stderr(io.StringIO()):
            material, state, out = [str(Path(work) / f"{n}.json") for n in ("m", "s", "r")]
            self.assertEqual(main(["material-template", "--output", material]), 0)
            self.assertEqual(main(["check-material", material]), 0)
            command = ["run", "--material", material, "--state", state, "--output", out]
            Path(state).write_text(json.dumps(STATE | STACK))
            self.assertEqual(main(command), 0)
            self.assertEqual(read_json(out)["material"], mos2_reference())
            self.assertEqual(main(command), 2)
