# Datasets and reproducibility

The installed package loads its data with `importlib.resources`. No external
working directory or precomputed scattering matrix is required.

| Resource | Role |
| --- | --- |
| `mrt/data/Uniaxial.npz` | Active band extrema and valley orientations; case 26 is the unstrained reference |
| `mrt/data/Biaxial.npz` | Auxiliary structured dataset; not an active transport model |
| `mrt/data/benchmarks.json` | Forty fixed numerical cases with explicit configurations and expected values |
| `mrt/data/datasets.json` | Resource descriptions and SHA-256 integrity hashes |

The NPZ resources store numeric arrays and an explicit schema for structured
values. They load with `allow_pickle=False`. Benchmark values are immutable
regression inputs; they are not overwritten by validation commands.

Each calculation records the effective configuration, resolved Fermi level,
density, units, source hashes, active band-data hash, benchmark-resource hash,
package and dependency versions, and numerical diagnostics. Keep the full JSON
result with any exported CSV or figure. A package version or repository commit
alone does not specify the input density, dielectric parameters or grid.

For reproducibility, record the exact software commit or release archive and
Python environment alongside the result. Hashes bind bytes; they do not establish
the physical accuracy of a material parameterization, grid convergence, or rights
to redistribute data.

The supplied suite checks numerical regression at its stated configurations.
No separately reproduced experimental, thesis or Monte Carlo benchmark is
bundled. Such comparisons require the reference data, units, physical regime,
model assumptions and independently defined acceptance criteria before they can
support a validation claim. Published model-parameter sources are cited in
[PHYSICS.md](PHYSICS.md); parameter citations are not themselves validation runs.

See [VALIDATION.md](VALIDATION.md) for the tested scope and
[NOTICE.md](../NOTICE.md) for license status.
