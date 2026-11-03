# MRT-LBTE Mobility Solver

A Python package for low-field electron mobility and sheet resistance in
monolayer MoS₂. The solver combines intrinsic phonon, charged-impurity and remote
surface-phonon scattering in a coupled linearized Boltzmann equation. It returns
armchair and zigzag transport coefficients, valley populations and numerical
diagnostics.

MRT denotes momentum relaxation time; LBTE denotes the linearized Boltzmann
transport equation. The current parameterization and numerical benchmarks are
**MoS₂-specific**. The repository is
[`lbte-mobility-solver`](https://github.com/PedramKhakbaz/lbte-mobility-solver);
the Python distribution and command remain `mos2-mrt`, and the import is `mrt`.

**Author:** Pedram Khakbaz\
**Affiliation:** University of Udine, Italy\
**Contact:** [pedram.khakbaz@tuwien.at](mailto:pedram.khakbaz@tuwien.at)

The research underlying this package was carried out during the author's PhD at
the University of Udine. Citation information is available in [CITATION.cff](CITATION.cff).

## Scientific scope

The calculation proceeds from multivalley bands through scattering transition
rates and the coupled LBTE/MRT response to directional mobility and sheet
resistance. It is intended for uncovered, channel-like monolayer MoS₂.

| Component | Implemented treatment |
| --- | --- |
| K and Q valleys | Nonparabolic effective masses; anisotropic Q dispersion; spin and valley statistics |
| Intrinsic phonons | Intravalley acoustic/optical and intervalley phonon scattering |
| Charged impurities | Static carrier screening and finite-thickness electrostatic form factors |
| Remote surface phonons | One upper coupled branch or one specified surface energy |
| Strain | Dataset extrema and orientations; fixed masses and shared Q grid; only unstrained case 26 is benchmarked |
| Neutral defects | Not implemented |
| Strain-fluctuation scattering | Not implemented |

This is a low-field semiclassical transport solver. It does not calculate
high-field Monte Carlo trajectories, self-consistent transistor electrostatics,
NEGF transport or contact resistance. Strongly metal-hybridized material requires
a separately justified band and scattering model; changing carrier density alone
does not establish applicability to that state.

## Installation

Requirements: **Python 3.10 or newer**, **NumPy ≥ 1.23**, **SciPy ≥ 1.10**, and
**threadpoolctl ≥ 3**. The band datasets and numerical benchmarks are included in
the package. No external solver, license server, repository-specific tooling,
or network connection is needed at runtime.

Extract the source archive, open a terminal in the extracted directory, and
create a virtual environment:

```bash
python -m venv .venv
```

Activate it on Linux or macOS:

```bash
source .venv/bin/activate
```

On Windows PowerShell:

```powershell
.venv\Scripts\Activate.ps1
```

Install the package and its dependencies:

```bash
python -m pip install .
python -m mrt --version
```

Alternatively, install the release wheel:

```bash
python -m pip install mos2_mrt-0.2.0-py3-none-any.whl
```

All commands below can use `python -m mrt` in place of `mos2-mrt`. This is useful
when the environment's command directory is not on `PATH`. The installed solver
can run from any working directory; data paths are resolved within the package.

For a machine without internet access, download the wheel and its dependencies
on a connected machine with a compatible Python version, operating system and
architecture:

```bash
python -m pip download --dest wheelhouse mos2_mrt-0.2.0-py3-none-any.whl
```

Transfer `wheelhouse` to the destination machine and install there:

```bash
python -m pip install --no-index --find-links wheelhouse mos2-mrt==0.2.0
```

## First calculation

```bash
mos2-mrt solve --dielectric SiO2 --output results/sio2.json --csv-output results/sio2.csv
```

This uses vacuum above the sheet, SiO₂ below it, 300 K, a Fermi level of
0.0121 eV, and a charged-impurity density of 10¹² cm⁻². At the default grid the
reference mobility is approximately **64.2554335675 cm²/(V s)** and the mobile
sheet density is **1.02704970423 × 10¹³ cm⁻²**.

Output directories are created as needed. Existing files are never overwritten;
choose a new output name for each calculation. Importing `mrt` does not run a
simulation or write files. A run uses one BLAS thread by default; use `--threads`
to change the limit.

Without `--dielectric`, the default lower dielectric is **SrTiO₃**, with
parameters `[300, 6.29, 11.96]`. Use `--dielectric SiO2` explicitly for SiO₂.

## Set density, temperature and environment

To prescribe the mobile electron sheet density instead of the Fermi level:

```bash
mos2-mrt solve --density-cm2 3e12 --temperature 300 --dielectric SiO2 --impurities-cm2 1e12 --output results/density_3e12.json
```

The solver finds the Fermi level from the discrete carrier-density sum and
reports both the achieved density and resolved Fermi level. Mobile density and
charged-impurity density are independent inputs. Changing one does not change
the other.

To prescribe a Fermi level, including a negative value:

```bash
mos2-mrt solve --fermi-eV=-0.025 --temperature 350 --dielectric hBN --output results/hbn_350K.json
```

Fermi levels are measured relative to the model's minimum conduction-band edge.
They are not absolute electrostatic potentials. The temperature changes carrier
occupations and phonon populations; dielectric presets and material parameters
are held fixed unless supplied separately.

List available dielectric presets and their units:

```bash
mos2-mrt dielectrics
```

## Editable configuration

Generate a complete input file without running a calculation:

```bash
mos2-mrt init --dielectric SiO2 --output my_config.json
```

Edit the JSON file with any text editor, then run:

```bash
mos2-mrt solve --config my_config.json --output results/my_run.json
```

A minimal density-driven configuration is:

```json
{
  "temperature_K": 300.0,
  "target_density_cm2": 3e12,
  "impurity_density_cm2": 1e12,
  "top_dielectric": "vacuum",
  "bottom_dielectric": "SiO2",
  "label": "SiO2_density_3e12"
}
```

Unspecified parameters use defaults. Dielectrics accept a preset name or a
three-number array `[eps_static, eps_intermediate, TO_energy_meV]`, for example
`[3.9, 2.5, 55.6]`. Permittivities are relative and dimensionless. Supply the
transverse-optical energy, not a surface-mode energy, for `coupled_upper`.

Command-line values override the configuration. A non-null `target_density_cm2`
takes precedence over `fermi_eV` in JSON; `--fermi-eV` explicitly clears a target
density. The two carrier controls cannot be passed together on the command line.
Unknown keys, nonfinite values and invalid parameter combinations are rejected.

See the [complete parameter reference](docs/PARAMETERS.md) for all inputs,
including custom dielectrics, grid controls, strain indices and material values.
Examples are in [examples/](examples/).

## Python API

```python
from mrt import SolverConfig, solve
from mrt.io import write_json, write_csv

config = SolverConfig(
    temperature_K=300.0,
    target_density_cm2=3e12,
    bottom_dielectric="SiO2",
    impurity_density_cm2=1e12,
)
result = solve(config, threads=1)

print(result["sheet_transport"]["armchair"]["mobility_cm2_V_s"])
print(result["sheet_transport"]["armchair"]["resistance_ohm_square"])
print(result["diagnostics"]["resolved_fermi_eV"])
write_json("result.json", result)
write_csv("result.csv", [result])
```

`SolverConfig` is immutable. Use `dataclasses.replace(config, temperature_K=350)`
to create a modified case. `solve()` returns an ordinary dictionary and performs
no output writes. [examples/parameter_sweep.py](examples/parameter_sweep.py)
shows how to run a serial density/temperature study with separate result files.

For a serial dielectric sweep at fixed mobile density:

```bash
mos2-mrt sweep --density-cm2 3e12 --temperature 300 --dielectrics SiO2 hBN AlN --output-dir results/dielectrics
```

The command writes one JSON file per dielectric and a combined CSV. If a run
fails, completed case files remain available; the command reports the error.

## Results and units

| Result | Location in the result dictionary | Unit |
| --- | --- | --- |
| Total mobile density | `meta.n0` | cm⁻² |
| Valley populations | `meta.n0K`, `meta.n0QA`, `meta.n0QB` | cm⁻² |
| Resolved Fermi level | `diagnostics.resolved_fermi_eV` | eV |
| Directional mobility | `sheet_transport.<direction>.mobility_cm2_V_s` | cm²/(V s) |
| Sheet conductivity | `sheet_transport.<direction>.conductivity_S` | S |
| Sheet resistance | `sheet_transport.<direction>.resistance_ohm_square` | Ω/□ |
| Mean-free-path proxy | `<direction>.lambda_eff` | m |
| Partial injection velocity | `<direction>.v_inj_ch` | m/s |

Here `<direction>` is `armchair` or `zigzag`. Spin and valley multiplicities are
already included. Sheet conductivity is `q * n2D * mobility`; the cm-based density
and mobility units cancel. Sheet resistance is its reciprocal. Do not multiply
by layer thickness or by another degeneracy factor.

Each result contains the inputs, units, source/data hashes, dependency versions,
linear-system residuals, energy-ceiling occupations and model limitations.
Undefined injection velocities are `null` in JSON. Optional MAT-format output is
available with `--mat-output result.mat`; undefined values are NaN in that format.

The `bridge` command evaluates mean-free-path-based transmission and ballisticity
proxies at specified lengths:

```bash
mos2-mrt bridge results/sio2.json --lengths-nm 10 20 50 --output results/proxies.json
```

These proxies do not constitute quantum transmission calculations or contact
resistances.

## Model scope and numerical checks

The model describes low-field, in-plane transport in monolayer MoS₂ with fixed
nonparabolic effective masses, static carrier screening and a single remote
surface mode. It does not solve electrostatics, metal-contact injection,
high-field transport or temperature-dependent dielectric response.

Read [the physical model](docs/PHYSICS.md) before using new parameter regimes.
In particular, a polar material above and below the sheet requires more physics
than the one-branch remote-mode model includes. Nondefault strain cases retain
fixed masses and a shared Q grid. A valid input is not evidence that the
approximation is accurate in that regime.

For a new density or temperature, examine
`diagnostics.occupation_at_energy_ceiling` and check mobility against energy-window,
energy-spacing and angular refinement. An edge occupation above 10⁻³ produces a
result note; this is a truncation indicator, not an error estimate or convergence
criterion. A low linear residual alone does not establish physical convergence.

Run a quick installed-package regression or the full bundled benchmark suite:

```bash
mos2-mrt validate --suite sio2 --output checks/sio2.json
mos2-mrt validate --suite all --output checks/all.json
```

The full suite comprises **40 cases and 960 comparisons** at 300 K and one
Fermi level, covering different dielectric and impurity parameters. It is a
numerical regression suite, not a density/temperature convergence study.

## Development and project structure

```bash
python -m pip install -e ".[dev]"
python -m unittest discover -s tests -v
python -m build
```

The unit tests use the standard library's `unittest`; they require only the
runtime dependencies. Build tools and formatting tools are optional development
dependencies. CI is configured for Linux, macOS and Windows. Local verification
and available benchmark evidence are described in [VALIDATION.md](docs/VALIDATION.md).

| Module | Responsibility |
| --- | --- |
| `config` | Parameters, presets and input validation |
| `bands`, `datasets` | Bundled band data and momentum/energy grids |
| `statistics` | Carrier populations and density-to-Fermi inversion |
| `screening` | Static polarization and form factors |
| `scattering` | Intrinsic, impurity and remote-phonon kernels |
| `transport` | Sparse collision operator and coupled linear solve |
| `metrics` | Mobility, sheet quantities and auxiliary proxies |
| `solver` | Public in-memory calculation API |
| `io`, `cli`, `validation` | Exports, command-line workflows and benchmarks |

The source archive includes the modules, datasets, documentation, examples,
tests and CI workflow. The wheel includes the runtime modules and datasets.

Additional documentation:

- [Numerical method and valley assembly](docs/NUMERICAL_METHOD.md)
- [Units and conventions](docs/UNITS_AND_CONVENTIONS.md)
- [Datasets and reproducibility](docs/DATA_AND_REPRODUCIBILITY.md)
- [Contribution guidelines](CONTRIBUTING.md)
- [Release procedure](docs/RELEASING.md) and [changelog](CHANGELOG.md)

## Citation and license status

Use [CITATION.cff](CITATION.cff) to cite the software, specifying the version or
commit and the configuration used. A software DOI has not been assigned.

No open-source license has been assigned. Contact the author regarding use or
redistribution permissions; see [NOTICE.md](NOTICE.md). Publication of a release
and any change of licensing or repository visibility are separate maintainer
decisions.
