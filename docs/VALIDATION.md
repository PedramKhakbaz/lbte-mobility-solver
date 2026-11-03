# Validation

The package contains 40 fixed numerical benchmark cases with 24 checks per case:
four carrier populations, two mobilities, and directional mean-free-path and
injection quantities. Undefined injection quantities are compared as undefined.
Release 0.2.0 passes all 960 comparisons. The maximum relative mobility
difference is **1.98 × 10⁻¹⁵**. All **28 unit and reduced integration tests**
pass. The acceptance tolerances are fixed at `1e-12` relative for density and `1e-7`
for mobility and auxiliary quantities.

The cases use 300 K, a Fermi level of +12.1 meV, unstrained case 26, 150 energy
samples per valley, a 1 meV step and 16 angles. They cover eight dielectric
species, additional SrTiO₃ parameter choices, charged-impurity densities of
0, 10¹⁰ and 10¹² cm⁻², and two explicitly prescribed surface-mode cases.

Run `mos2-mrt validate --suite all --output regression.json` to create a report
for the installed package and its current dependency versions. Each report
records the inputs through the benchmark definitions, expected and observed
values, tolerances, residuals, package version and source/data hashes. Repeated
identical physical configurations are solved once per invocation.

The unit and reduced integration tests cover carrier counting and inversion,
phonon-transition signs, analytic vacuum surface modes, screening lookup,
angular reconstruction, sparse versus independently assembled dense collision
operators, the equilibrium null vector, unit conversion and output integrity.
Configuration and CLI tests cover parameter overrides, preset resolution,
invalid inputs and refusing to overwrite outputs.

The release is checked locally on Linux using Python 3.11, NumPy 1.26.4 and
SciPy 1.10.1. An installed-wheel check runs outside the source tree and reads
only the installed modules and datasets. The CI workflow additionally specifies
Linux, macOS and Windows environments; those remote CI jobs must pass before
claiming verification on those platforms.

Benchmark consistency is separate from convergence and physical applicability.
This suite does not cover a range of densities or temperatures. Use the checks
in [PHYSICS.md](PHYSICS.md) and [PARAMETERS.md](PARAMETERS.md) for new regimes.
