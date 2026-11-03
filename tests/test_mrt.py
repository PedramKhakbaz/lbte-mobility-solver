"""Unit and reduced integration checks; full benchmarks use mrt validate."""

from dataclasses import replace
import json
from pathlib import Path
import tempfile
import unittest
import numpy as np
from scipy import sparse
from scipy.io import loadmat

from mrt import DIELECTRICS, SolverConfig, solve
from mrt.bands import build_bands, load_dataset
from mrt.constants import HBAR, KB, Q
from mrt.datasets import assert_equal, decode_arrays, encode_arrays
from mrt.io import write_json, write_mat, write_csv
from mrt.metrics import bridge
from mrt.scattering import (
    cell_area,
    energy_delta,
    phonon_energy_blocks,
    surface_mode,
    scattering_matrix,
)
from mrt.screening import build_screening, lookup
from mrt.statistics import density, resolve_fermi
from mrt.transport import angular_indices, collision_operator, restore_relaxation
from mrt.validation import references, select_references


class InputsAndBands(unittest.TestCase):
    def test_default_parameters(self):
        c = SolverConfig()
        self.assertEqual(c.bottom_dielectric, (300, 6.29, 11.96))
        self.assertEqual((c.angles, c.energy_points, c.strain_case), (16, 150, 26))

    def test_invalid_inputs(self):
        for options in (
            {"angles": 10},
            {"angles": True},
            {"temperature_K": 0},
            {"impurity_density_cm2": -1},
            {"target_density_cm2": float("nan")},
            {"bottom_dielectric": (2, 4, 30)},
            {"remote_model": "surface_energy"},
        ):
            with self.subTest(options=options), self.assertRaises(ValueError):
                SolverConfig(**options)

    def test_config_roundtrip(self):
        c = SolverConfig(bottom_dielectric=DIELECTRICS["SiO2"])
        self.assertEqual(c, SolverConfig.from_dict(json.loads(json.dumps(c.to_dict()))))

    def test_native_band_values(self):
        data = load_dataset()
        self.assertEqual(float(data["E0K"].ravel()[25]), -0.24255)
        self.assertEqual(float(data["E0Q"].ravel()[25]), -0.23063)
        band = build_bands(SolverConfig())
        self.assertAlmostEqual(band.delta_Q_eV, 0.160, places=13)
        self.assertEqual(band.Q.offset, 160)

    def test_auxiliary_struct_roundtrip(self):
        data = load_dataset("Biaxial")
        self.assertEqual(data["data"].shape, (1, 204))
        self.assertEqual(data["data"].dtype.names, ("Kres", "mass"))
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "cells.npz"
            np.savez_compressed(path, **encode_arrays(data))
            with np.load(path, allow_pickle=False) as archive:
                reconstructed = decode_arrays(archive)
            assert_equal(data["data"], reconstructed["data"])

    def test_density_matches_benchmark(self):
        c = SolverConfig()
        actual = density(build_bands(c), c, c.fermi_eV)
        reference = select_references("sio2")[0]["metrics"]["meta"]
        np.testing.assert_allclose(
            list(actual.values()),
            [reference["n0K"], reference["n0QA"], reference["n0QB"]],
            rtol=1e-13,
        )

    def test_target_density_and_monotonicity(self):
        target = 3.3702570604472754e12
        c = SolverConfig(target_density_cm2=target)
        b = build_bands(c)
        ef, n = resolve_fermi(b, c)
        self.assertAlmostEqual(sum(n.values()) / target, 1, places=12)
        self.assertAlmostEqual(ef, -0.025398314066649687, places=12)
        self.assertLess(sum(density(b, c, ef - 0.001).values()), target)
        self.assertGreater(sum(density(b, c, ef + 0.001).values()), target)

    def test_unrepresentable_density_rejected(self):
        c = SolverConfig(energy_points=2, target_density_cm2=1e30)
        with self.assertRaisesRegex(ValueError, "capacity"):
            resolve_fermi(build_bands(c), c)


class PhysicsOperators(unittest.TestCase):
    def test_transition_signs(self):
        e = np.arange(1, 7)
        absorption = energy_delta(e, e, 2)
        emission = energy_delta(e, e, -2)
        self.assertTrue(absorption[0, 2])
        self.assertFalse(absorption[2, 0])
        np.testing.assert_array_equal(absorption.T, emission)

    def test_vacuum_surface_mode_analytic(self):
        c = SolverConfig(bottom_dielectric=DIELECTRICS["SiO2"])
        energy, coupling = surface_mode(c)
        self.assertAlmostEqual(energy / Q * 1000, 55.6 * np.sqrt(4.9 / 3.5), places=12)
        self.assertAlmostEqual(coupling, 1 / 3.5 - 1 / 4.9, places=15)

    def test_nonpolar_stack_has_no_remote_mode(self):
        c = SolverConfig(bottom_dielectric=DIELECTRICS["vacuum"])
        self.assertEqual(surface_mode(c), (0, 0))

    def test_surface_energy_uses_surface_not_TO_energy(self):
        c = SolverConfig(
            bottom_dielectric=DIELECTRICS["SiO2"],
            remote_model="surface_energy",
            remote_surface_energy_meV=61.16,
        )
        self.assertAlmostEqual(surface_mode(c)[0] / Q * 1000, 61.16, places=12)

    def test_screen_lookup_floor_convention(self):
        np.testing.assert_array_equal(
            lookup(np.array([10, 20, 30]), np.array([0, 0.9, 1, 2.1]), 1),
            [10, 10, 20, 30],
        )
        with self.assertRaises(ValueError):
            lookup(np.array([1, 2]), np.array([2]), 1)

    def test_angular_indices_and_reconstruction(self):
        c = SolverConfig(energy_points=3)
        for direction, removed, copy_angle in [
            ("l", [3, 4, 11, 12], 2),
            ("t", [0, 7, 8, 15], 1),
        ]:
            keep, angles, source = angular_indices(c, direction)
            full = np.arange(2 * 16 * 3, dtype=float).reshape(2, 16, 3)
            restored = restore_relaxation(
                full.ravel()[keep], c, angles, source
            ).reshape(2, 16, 3)
            np.testing.assert_array_equal(restored[:, angles], full[:, angles])
            for angle in removed:
                np.testing.assert_array_equal(restored[:, angle], full[:, copy_angle])

    def test_sparse_operator_matches_literal_dense_equation(self):
        c = SolverConfig(
            energy_points=8, angles=8, bottom_dielectric=DIELECTRICS["SiO2"]
        )
        bands = build_bands(c)
        ef, _ = resolve_fermi(bands, c)
        screen = build_screening(bands, c, ef * Q)
        m2 = scattering_matrix(bands, c, screen)
        operator, f = collision_operator(m2, bands, c, ef * Q)
        dense = m2.toarray()
        weights = (
            np.concatenate([g.k_mid / g.dE_dk for g in (bands.K, bands.Q)])
            * 2
            * np.pi
            / c.angles
        )
        prefactor = cell_area(c) / (2 * np.pi * HBAR)
        b = dense * ((1 - f)[None, :] / (1 - f)[:, None]) * weights[None, :] * prefactor
        cc = -dense * (f[:, None] / f[None, :]) * weights[None, :] * prefactor
        literal = cc + np.diag(np.sum(b, axis=1))
        np.testing.assert_allclose(operator.toarray(), literal, rtol=5e-14, atol=0.05)
        equilibrium = f * (1 - f)
        self.assertLess(
            np.linalg.norm(operator @ equilibrium)
            / (np.linalg.norm(operator.data) * np.linalg.norm(equilibrium)),
            1e-14,
        )


class Outputs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result = solve(
            SolverConfig(
                energy_points=30, angles=8, bottom_dielectric=DIELECTRICS["SiO2"]
            )
        )

    def test_reduced_solve_and_sheet_units(self):
        r = self.result
        self.assertLess(r["diagnostics"]["relative_residual_l"], 1e-10)
        self.assertLess(r["diagnostics"]["relative_residual_t"], 1e-10)
        for direction, mu in [("armchair", "muAT_g"), ("zigzag", "muZT_g")]:
            sigma = Q * r["meta"]["n0"] * r["meta"][mu]
            self.assertEqual(r["sheet_transport"][direction]["conductivity_S"], sigma)
            self.assertAlmostEqual(
                sigma * r["sheet_transport"][direction]["resistance_ohm_square"], 1
            )
        self.assertIsNone(r["armchair"]["v_inj_ch"]["total"])

    def test_json_mat_csv_roundtrip_and_no_overwrite(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)
            write_json(p / "result.json", self.result)
            recovered = json.loads((p / "result.json").read_text())
            self.assertEqual(recovered["meta"], self.result["meta"])
            with self.assertRaises(FileExistsError):
                write_json(p / "result.json", {})
            write_mat(p / "result.mat", self.result)
            mat_data = loadmat(p / "result.mat", simplify_cells=True)["qb_metrics"]
            self.assertEqual(mat_data["meta"]["muAT_g"], self.result["meta"]["muAT_g"])
            self.assertTrue(np.isnan(mat_data["armchair"]["v_inj_ch"]["total"]))
            write_csv(p / "result.csv", [self.result])
            self.assertEqual(len((p / "result.csv").read_text().splitlines()), 3)

    def test_bridge_is_bounded_and_monotone(self):
        rows = bridge(self.result, [10, 20, 50])
        values = [r["armchair"]["transmission_proxy"] for r in rows]
        self.assertTrue(1 > values[0] > values[1] > values[2] > 0)

    def test_reference_inventory_and_suite(self):
        self.assertEqual(len(references()), 40)
        self.assertEqual(len(select_references("baseline")), 9)


if __name__ == "__main__":
    unittest.main()
