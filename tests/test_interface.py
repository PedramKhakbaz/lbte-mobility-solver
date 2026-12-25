"""Configuration and command-line behavior independent of transport cost."""

from contextlib import redirect_stderr, redirect_stdout
from dataclasses import replace
import hashlib
from importlib.resources import files
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from mrt import DIELECTRICS, SolverConfig
from mrt.cli import main
from mrt.io import read_json
from mrt.validation import references


class Configuration(unittest.TestCase):
    def test_names_custom_values_and_roundtrip(self):
        config = SolverConfig(top_dielectric="vacuum", bottom_dielectric="SiO2")
        self.assertEqual(config.bottom_dielectric, DIELECTRICS["SiO2"])
        self.assertEqual(
            config, SolverConfig.from_dict(json.loads(json.dumps(config.to_dict())))
        )
        custom = replace(config, bottom_dielectric=[4.2, 2.1, 60])
        self.assertEqual(custom.bottom_dielectric, (4.2, 2.1, 60))

    def test_malformed_configs_fail_with_parameter_name(self):
        for field, value in [
            ("temperature_K", "300"),
            ("temperature_K", True),
            ("label", []),
            ("bottom_dielectric", None),
            ("top_dielectric", [True, 1, 0]),
            ("target_density_cm2", []),
            ("remote_surface_energy_meV", 61.16),
        ]:
            with self.subTest(field=field), self.assertRaisesRegex(ValueError, field):
                SolverConfig.from_dict({field: value})
        with self.assertRaisesRegex(ValueError, "did you mean 'temperature_K'"):
            SolverConfig.from_dict({"temperature_k": 300})
        with self.assertRaisesRegex(ValueError, "JSON object"):
            SolverConfig.from_dict([])

    def test_all_benchmark_inputs_load(self):
        for record in references():
            with self.subTest(case=record["id"]):
                SolverConfig.from_dict(record["config"])

    def test_bundled_data_integrity(self):
        root = files("mrt").joinpath("data")
        manifest = json.loads(
            root.joinpath("datasets.json").read_text(encoding="utf-8")
        )
        for name, entry in manifest["datasets"].items():
            with self.subTest(dataset=name):
                self.assertEqual(
                    hashlib.sha256(root.joinpath(name).read_bytes()).hexdigest(),
                    entry["sha256"],
                )


class CommandLine(unittest.TestCase):
    def invoke(self, args):
        with redirect_stderr(io.StringIO()) as stderr, redirect_stdout(
            io.StringIO()
        ) as stdout:
            code = main(args)
        return code, stdout.getvalue(), stderr.getvalue()

    def test_init_is_editable_and_does_not_run_or_overwrite(self):
        with tempfile.TemporaryDirectory() as directory, patch(
            "mrt.cli.solve"
        ) as solve:
            path = Path(directory) / "my config.json"
            code, _, _ = self.invoke(
                ["init", "--dielectric", "SiO2", "--output", str(path)]
            )
            self.assertEqual(code, 0)
            self.assertEqual(
                SolverConfig.from_dict(read_json(path)).bottom_dielectric,
                DIELECTRICS["SiO2"],
            )
            before = path.read_bytes()
            code, _, _ = self.invoke(["init", "--output", str(path)])
            self.assertEqual(code, 2)
            self.assertEqual(before, path.read_bytes())
            solve.assert_not_called()

    def test_cli_overrides_temperature_density_and_grid(self):
        with tempfile.TemporaryDirectory() as directory:
            config_file = Path(directory) / "input.json"
            config_file.write_text(
                json.dumps({"target_density_cm2": 3e12, "bottom_dielectric": "SiO2"}),
                encoding="utf-8",
            )
            with patch("mrt.cli.solve", side_effect=RuntimeError("captured")) as solve:
                code, _, _ = self.invoke(
                    [
                        "solve",
                        "--config",
                        str(config_file),
                        "--fermi-eV=-0.02",
                        "--temperature",
                        "350",
                        "--dielectric",
                        "hBN",
                        "--angles",
                        "24",
                        "--energy-points",
                        "200",
                        "--output",
                        str(Path(directory) / "result.json"),
                    ]
                )
                self.assertEqual(code, 2)
                c = solve.call_args.args[0]
                self.assertIsNone(c.target_density_cm2)
                self.assertEqual(
                    (c.fermi_eV, c.temperature_K, c.angles, c.energy_points),
                    (-0.02, 350, 24, 200),
                )
                self.assertEqual(c.bottom_dielectric, DIELECTRICS["hBN"])
            with patch("mrt.cli.solve", side_effect=RuntimeError("captured")) as solve:
                self.invoke(
                    [
                        "solve",
                        "--density-cm2",
                        "4e12",
                        "--output",
                        str(Path(directory) / "density.json"),
                    ]
                )
                self.assertEqual(solve.call_args.args[0].target_density_cm2, 4e12)

    def test_invalid_json_and_output_collisions_fail_before_solve(self):
        with tempfile.TemporaryDirectory() as directory, patch(
            "mrt.cli.solve"
        ) as solve:
            path = Path(directory) / "input.json"
            for contents in ('{"temperature_k":300}', "[]", "{broken"):
                path.write_text(contents, encoding="utf-8")
                code, _, error = self.invoke(
                    [
                        "solve",
                        "--config",
                        str(path),
                        "--output",
                        str(Path(directory) / "out.json"),
                    ]
                )
                self.assertEqual(code, 2)
                self.assertNotIn("Traceback", error)
            code, _, _ = self.invoke(["solve", "--output", str(path)])
            self.assertEqual(code, 2)
            out = str(Path(directory) / "new.json")
            code, _, _ = self.invoke(["solve", "--output", out, "--csv-output", out])
            self.assertEqual(code, 2)
            solve.assert_not_called()

    def test_sweep_validates_all_cases_before_execution(self):
        with tempfile.TemporaryDirectory() as directory, patch(
            "mrt.cli.solve"
        ) as solve:
            out = str(Path(directory) / "runs")
            code, _, _ = self.invoke(
                ["sweep", "--dielectrics", "SiO2", "SiO2", "--output-dir", out]
            )
            self.assertEqual(code, 2)
            self.assertFalse(Path(out).exists())
            solve.assert_not_called()

    def test_preset_listing_does_not_run(self):
        with patch("mrt.cli.solve") as solve:
            code, output, _ = self.invoke(["dielectrics"])
            self.assertEqual(code, 0)
            self.assertIn("TO energy [meV]", output)
            self.assertIn("SiO2", output)
            solve.assert_not_called()


class MaterialOutput(unittest.TestCase):
    def run_example(self, material, work):
        root = Path(__file__).resolve().parents[1] / "examples"
        state = read_json(root / "states/intrinsic.json")
        if material == "ws2":
            state.update(energy_points=100, angles=8)
        state_file = Path(work) / "state.json"
        state_file.write_text(json.dumps(state), encoding="utf-8")
        output = Path(work) / "result.json"
        stream = io.StringIO()
        with redirect_stdout(stream):
            status = main([
                "run", "--material", str(root / f"materials/{material}.json"),
                "--state", str(state_file), "--output", str(output),
            ])
        self.assertEqual(status, 0)
        return stream.getvalue(), read_json(output)

    def test_kq_summary_uses_both_sheet_directions(self):
        with tempfile.TemporaryDirectory() as work:
            text, result = self.run_example("ws2", work)
        self.assertIn("WS2  electron density", text)
        for direction, data in result["sheet_transport"].items():
            self.assertIn(direction, text)
            self.assertIn(f"{data['mobility_cm2_V_s']:.6g} cm^2/(V s)", text)
            self.assertIn(f"{data['resistance_ohm_square']:.6g} ohm/sq", text)

    def test_rotated_valleys_print_the_full_tensor(self):
        with tempfile.TemporaryDirectory() as work:
            text, result = self.run_example("rotated-valleys", work)
        self.assertIn("hole density", text)
        self.assertIn("x, y basis", text)
        self.assertNotIn("armchair", text)
        for row in result["sheet_tensor"]["mobility_cm2_V_s"]:
            self.assertIn(f"{row[0]:12.6g}  {row[1]:12.6g}", text)


if __name__ == "__main__":
    unittest.main()
