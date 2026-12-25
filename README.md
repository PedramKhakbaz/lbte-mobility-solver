# MRT-LBTE Mobility Solver

Calculate low-field carrier mobility and sheet resistance in two-dimensional
semiconductors. Supply a material file with the band and scattering parameters
and a state file with the temperature, carrier density or Fermi level and,
where applicable, the dielectric environment.

The momentum relaxation time (MRT) formulation solves the linearized Boltzmann
transport equation (LBTE) for coupled K and Q electron valleys. A separate
analytical model covers rotated parabolic valleys in the elastic acoustic limit.

| Model | Use it for | Examples and evidence |
| --- | --- | --- |
| `hexagonal-kq` | Two K and six Q electron pockets, intrinsic phonons and optional screened impurity and remote-mode scattering | [MoS₂ reference](docs/VALIDATION.md) with 40 numerical cases. [MoSe₂, WS₂ and WSe₂ examples](docs/TMDC_EXAMPLES.md) with intrinsic phonons only |
| `elliptic-acoustic` | Any number of parabolic electron or hole pockets, with a separate mass tensor and orientation per group | [Synthetic hole valleys](examples/materials/rotated-valleys.json) with analytical and symmetry tests |

## Install and run

Use Python 3.10 or later. From the repository root, install in a virtual
environment. On Windows, activate with `.venv\Scripts\Activate.ps1`.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install .
mrt-lbte --version
```

Reproduce the MoS₂ example with vacuum above the layer and SiO₂ below it.

```bash
mrt-lbte material-template --output results/mos2.json
mrt-lbte check-material results/mos2.json
mrt-lbte run --material results/mos2.json --state examples/states/sio2.json --output results/sio2.json
```

At 300 K, a Fermi level of +12.1 meV and 10¹² cm⁻² charged impurities,
the reference grid gives an armchair mobility of **64.2554 cm²/(V s)**
and a mobile sheet density of **1.02705 × 10¹³ cm⁻²**. The result file
contains both inputs, their hashes, the populations, transport coefficients
and diagnostics. Use a fresh output path for each run.

Try a second compound at a fixed mobile density of 10¹² cm⁻².

```bash
mrt-lbte run --material examples/materials/ws2.json --state examples/states/intrinsic.json --output results/ws2.json
```

These examples have different environments and carrier controls. For a
material comparison, use the same physical conditions and check the grid
for each compound.

## Add a material

Follow [the input guide](docs/MATERIALS.md) to choose a model, enter units
and count valley copies. A new material that fits either model requires
only a JSON file. The same calculation is available from Python.

```python
from mrt import run_material
from mrt.io import read_json

material = read_json("examples/materials/ws2.json")
state = {"temperature_K": 300, "target_density_cm2": 1e12}
result = run_material(material, state)
print(result["sheet_transport"]["armchair"]["mobility_cm2_V_s"])
```

The Python distribution remains `mos2-mrt`. The `mos2-mrt` and `mrt-lbte`
commands share the same interface, also available via `python -m mrt`.
Existing `solve`, `sweep`, `SolverConfig` and `solve()` calls use the
[MoS₂ configuration](docs/MOS2.md). Use `run` for separate material and state files.

## Reproduce the checks

```bash
python -m unittest discover -s tests -v
mrt-lbte validate --suite all --output checks/mos2.json
python examples/replay_mos2.py
```

The two MoS₂ runs check the original and material-file interfaces against
the same 960 reference values. The [validation notes](docs/VALIDATION.md)
describe the independent analytical tests and their limits.

The calculations describe in-plane transport. They exclude contact resistance,
high-field transport and self-consistent device electrostatics. For a different
valley structure with inelastic intervalley scattering, the collision operator
must include the appropriate transitions. Changing the material name cannot
supply those processes.

## Documentation

- [Material and state files](docs/MATERIALS.md) and [TMDC input sources](docs/TMDC_EXAMPLES.md)
- [MoS₂ calculations, sweeps and exports](docs/MOS2.md) and [parameters](docs/PARAMETERS.md)
- [Physical assumptions](docs/PHYSICS.md), [numerical method](docs/NUMERICAL_METHOD.md) and [units](docs/UNITS_AND_CONVENTIONS.md)
- [Data provenance](docs/DATA_AND_REPRODUCIBILITY.md) and [numerical checks](docs/VALIDATION.md)
- [Contributing](CONTRIBUTING.md), [release procedure](docs/RELEASING.md) and [changes](CHANGELOG.md)

## Citation and permissions

Developed and maintained by [Pedram Khakbaz](AUTHORS.md). The underlying
research was carried out at the University of Udine. Cite the software
using [CITATION.cff](CITATION.cff), identify the commit or release and
cite the parameter sources used in the calculation.

The software uses the [MIT License](LICENSE). Original data are available
under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
See [NOTICE.md](NOTICE.md) for attribution and scope.
