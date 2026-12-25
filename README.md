# MRT-LBTE Mobility Solver

[![Tests](https://github.com/PedramKhakbaz/lbte-mobility-solver/actions/workflows/tests.yml/badge.svg?branch=main)](https://github.com/PedramKhakbaz/lbte-mobility-solver/actions/workflows/tests.yml)
[Quick start](#quick-start) · [Add a material](docs/MATERIALS.md) · [Theory](docs/PHYSICS.md) · [Verification](docs/VALIDATION.md) · [Cite](#citation-and-licenses)

MRT-LBTE calculates low-field carrier mobility, valley populations and sheet
resistance in two-dimensional semiconductors. It solves the linearized
Boltzmann transport equation (LBTE) for coupled K and Q electron valleys
using a momentum relaxation time (MRT) formulation.

**Dr. Pedram Khakbaz** developed the underlying transport model extensions
during his [PhD at the University of Udine, Italy](https://air.uniud.it/handle/11390/1224190).
The Python package includes a MoS₂ reference calculation and editable
material files for other 2D semiconductors.

## How does the substrate affect mobility?

Changing the substrate changes both the screening of charged impurities
and the remote phonon contribution. The example below keeps the MoS₂ bands,
temperature, mobile density and impurity density fixed. Only the lower
dielectric changes.

![Calculated armchair mobility and sheet resistance in monolayer MoS₂ for eight substrates at 300 K. SiO₂ gives 64.26 cm² per volt second and 9.46 kilohms per square.](docs/figures/dielectrics.svg)

These are calculated values for the [specified dielectric parameters](docs/PARAMETERS.md#dielectrics)
and a single remote phonon branch. The SiO₂ point is the quick-start case.
[Reproduce the figure and export the numerical values](examples/README.md#compare-eight-substrates).

## Quick start

Use **Python 3.10 or later**. [Download the source ZIP](https://github.com/PedramKhakbaz/lbte-mobility-solver/archive/refs/heads/main.zip)
and extract it, or clone the repository.

```bash
git clone https://github.com/PedramKhakbaz/lbte-mobility-solver.git
cd lbte-mobility-solver
```

Run the following commands from the directory containing `pyproject.toml`.

**Linux and macOS**

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install .
```

**Windows PowerShell**

```powershell
py -m venv .venv
.venv\Scripts\Activate.ps1
python -m pip install .
```

**Run MoS₂ on SiO₂** using the same two commands on any platform.

```bash
mrt-lbte material-template --output results/mos2.json
mrt-lbte run --material results/mos2.json --state examples/states/sio2.json --output results/sio2.json
```

The [state file](examples/states/sio2.json) sets the Fermi level 12.1 meV
above the conduction-band minimum at 300 K. The expected mobile sheet
density is 1.02705 × 10¹³ cm⁻². The armchair mobility is **64.2554 cm²/(V s)**
and the sheet resistance is **9.458 kΩ/□**.

The terminal shows the main results. Open `results/sio2.json` for the full
inputs, per-valley populations, numerical diagnostics and model limits.
Choose a new output path when repeating a calculation. If the command is
outside your shell's search path, use `python -m mrt` in place of `mrt-lbte`.

## Choose a transport model

| Model | Bands and scattering | Available inputs |
| --- | --- | --- |
| `hexagonal-kq` | Two K and six Q electron valleys. Intrinsic acoustic, optical and intervalley phonons, with optional screened impurities and a remote surface mode. | [MoS₂ reference](docs/MOS2.md) and intrinsic [MoSe₂, WS₂ and WSe₂ examples](docs/TMDC_EXAMPLES.md) |
| `elliptic-acoustic` | Rotated parabolic electron or hole valleys. Elastic intravalley acoustic scattering in equipartition. Returns the full in-plane mobility tensor. | [Two synthetic hole valleys](examples/materials/rotated-valleys.json) |

For a material within either model, provide its band and scattering data in
one JSON file. Keep temperature, carrier density or Fermi level, and the
environment in a separate state file. The [input guide](docs/MATERIALS.md)
defines the units, energy references and valley multiplicities.

The MoS₂ regression suite covers the unstrained reference. The other TMDC
files illustrate parameter conversion and numerical sensitivity. Inelastic
scattering between arbitrary sets of valleys requires additional physics.
The solver does not calculate metal contacts, high-field transport or
self-consistent device electrostatics.

## Python example

This calculation sets the mobile sheet density for an intrinsic WS₂ example.

```python
from mrt import run_material
from mrt.io import read_json

material = read_json("examples/materials/ws2.json")
state = {"temperature_K": 300, "target_density_cm2": 1e12}
result = run_material(material, state)

print(result["sheet_transport"]["armchair"]["mobility_cm2_V_s"])
print(result["diagnostics"]["resolved_fermi_eV"])
```

The distribution name is `mos2-mrt`. Both `mrt-lbte` and `mos2-mrt` expose
the same commands. Existing `SolverConfig`, `solve` and `sweep` workflows
are described in the [MoS₂ guide](docs/MOS2.md).

## Numerical verification

```bash
python -m unittest discover -s tests -v
mrt-lbte validate --suite all --output checks/mos2.json
python examples/replay_mos2.py
```

The two interfaces compare against the same 40 MoS₂ records and 960
reference quantities. An independent test checks the discrete solver against
the closed-form acoustic limit. See [verification](docs/VALIDATION.md)
for the scope of each test and [the numerical method](docs/NUMERICAL_METHOD.md)
for the collision operator and valley weights.

## Citation and licenses

Cite [MRT-LBTE Mobility Solver](CITATION.cff) with the version or commit
used in your calculation. Include the sources of the material parameters.
[Scientific background](AUTHORS.md) lists the thesis and earlier model.

- Software and documentation are distributed under the [MIT License](LICENSE).
- Original data are distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
  See [copyright and attribution](NOTICE.md) and [data provenance](docs/DATA_AND_REPRODUCIBILITY.md).

[Examples](examples/README.md) · [Contributing](CONTRIBUTING.md) · [Changelog](CHANGELOG.md) · [Report an issue](https://github.com/PedramKhakbaz/lbte-mobility-solver/issues)
