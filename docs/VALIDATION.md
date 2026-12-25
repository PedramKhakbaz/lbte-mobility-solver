# Numerical verification and model limits

## MoS₂ reference cases

The repository contains 40 fixed records covering 36 distinct numerical
states. Each has 24 comparisons covering four populations, two mobilities
and directional mean-free-path and injection quantities. Undefined injection
quantities must remain undefined. Relative tolerances are 10⁻¹² for density
and 10⁻⁷ for mobility and auxiliary quantities.

All cases use 300 K, a Fermi level of +12.1 meV, unstrained case 26,
150 energy samples per valley, 1 meV steps and 16 angles. They cover eight
dielectrics, additional SrTiO₃ parameter choices, impurity densities of
0, 10¹⁰ and 10¹² cm⁻² and two explicitly prescribed surface-mode cases.

From a checkout with the package installed, run

```bash
python -m unittest discover -s tests -v
mrt-lbte validate --suite all --output checks/all.json
python examples/replay_mos2.py
```

`validate` uses the original `SolverConfig` and bundled band archive.
The [replay script](../examples/replay_mos2.py) builds the same states
using the explicit MoS₂ parameters. Both compare directly to the original
records. Identical states are computed once. The two paths share the
transport kernel, so agreement tests the input conversion and stability
of the implementation.

The development checks on Linux with Python 3.12.16, NumPy 2.3.5 and
SciPy 1.17.0 passed 960 comparisons through each interface. The original
interface reproduced all 960 values from the 0.2.0 calculation in the same
environment. The largest relative mobility difference from the stored
benchmark values was 1.98 × 10⁻¹⁵.

## Independent limits and symmetries

- The K/Q tests cover phonon signs and thresholds, screening, sparse and
  independently assembled dense operators, the equilibrium null vector,
  population inversion and the vacuum surface-mode limit.
- The elliptical model tests the Fermi integral at a band edge, explicit
  spin and copy counts, inverse temperature and squared coupling scaling,
  a rotated anisotropic pocket and three rotations restoring isotropy.
  The product of sheet conductivity and resistivity must be the identity.
- [The common-limit test](../tests/test_grid_limits.py) sets all eight
  K/Q pockets to circular, degenerate parabolic bands with the same
  intravalley acoustic coupling. At 300 K, `fermi_eV = 0`, 8 angles and a
  fixed 256 meV window, increasing the samples from 64 to 128, 256 and 512
  reduces the relative mobility error against the continuum solution from
  9.48% to 4.42%, 2.10% and 1.00%, respectively. The finest-grid criteria
  are 1.1% for mobility and 0.8% for density. These limits apply only to
  this synthetic elastic case.

## New regimes

The [TMDC example checks](TMDC_EXAMPLES.md) cover input conversions,
density recovery, active K↔Q transitions and numerical sensitivity.
They establish neither agreement with experiment nor equivalence to a
full-band calculation. The MoS₂ records also do not qualify a density or
temperature range.

For a new material or regime, compare the predicted observable under
independent refinements of energy window, spacing and angular resolution.
Inspect thresholds, residuals, active channels and occupations. Define
the acceptable error from the intended use and compare to an independent
reference at matched temperature, density, layer count, strain and
environment. Report the parameter uncertainties separately from grid error.
