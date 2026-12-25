# Physical model and numerical representation

This chapter describes the MoS₂ reference and the coupled K/Q model.
See [material inputs](MATERIALS.md) for user-defined bands, intrinsic-only
runs and the separate parabolic acoustic model.

## Observable and regime

The solver predicts low-field, in-plane electron mobility in monolayer MoS₂.
For each direction, sheet conductivity and sheet resistance are

```text
sigma_sheet = q * n2D * mobility
R_sheet = 1 / sigma_sheet
```

With density in cm⁻² and mobility in cm²/(V s), conductivity is in S. The layer
thickness is used in electrostatic form factors, not in sheet normalization.
Spin and valley multiplicities are included once in carrier populations and
mobility assembly.

## Bands and statistics

K and Q valleys use anisotropic nonparabolic effective-mass dispersions,
`E * (1 + alpha * E) = hbar² * (kx²/ml + ky²/mt) / 2`.
The K masses are `0.47 m0`; Q longitudinal/transverse masses are `1.14 m0` and
`0.54 m0`. Nonparabolicities are `0.94 eV⁻¹` and `1.16 eV⁻¹`, respectively.

The band-extrema dataset uses an energy scale converted by 13.6 eV; the K edge
includes a 2.112 meV adjustment. At unstrained case 26, the Q–K separation is
160 meV. The transport representation uses one K grid and one shared Q grid.
K, QA and QB populations include spin × valley multiplicities of 4, 8 and 4.
The QA and QB sets differ in orientation/counting but share the Q dispersion.

Fermi–Dirac populations are integrated on the discrete energy grid. A prescribed
sheet density is inverted with a bounded scalar root solve. No Poisson equation
or charge-induced band renormalization is performed.

## Scattering and screening

The collision operator includes intravalley acoustic scattering, optical phonons,
K↔Q and Q↔Q intervalley phonons, screened charged impurities and a remote surface
mode. Intrinsic deformation-potential parameters follow the parameterization
associated with X. Li et al., *Intrinsic electrical transport properties of
monolayer silicene and MoS₂ from first principles*, Physical Review B **87**,
115418 (2013), [doi:10.1103/PhysRevB.87.115418](https://doi.org/10.1103/PhysRevB.87.115418).
The MoS₂ values are defined in [mos2.json](../src/mrt/data/mos2.json).
The explicit K/Q interface uses the supplied material parameters and skips
the uniaxial archive and its K-edge adjustment. A null screening group
selects intrinsic scattering only.

Carrier screening uses static polarization sampled at momentum angle zero, with
separate K/Q grids and nearest-lower momentum lookup. The finite-thickness form
factor uses the scalar dielectric constants of the sheet and its surroundings.

The remote contribution contains only the upper coupled surface branch, or a
single explicitly prescribed surface energy. A stack with polar materials on
both sides generally requires additional branches. The current model does not
include a complete two-polar-dielectric spectrum.

## Transport solve

Equation 3.23 in Section 3.2 of [Khakbaz's doctoral thesis](https://air.uniud.it/handle/11390/1224190)
expresses the response to a field along direction $d$ as

$$
\left(\sum_s M_s\right)g_d = G_d .
$$

Each $M_s$ describes one scattering mechanism. The code combines the
transition kernels before assembling the collision operator, with the
same equilibrium occupations and final-state weights for each mechanism.
The unknown $g_d$ describes the common response of the coupled valleys.
[The discrete equations](NUMERICAL_METHOD.md#coupled-collision-operator)
give the phase-space factors and the normalization of the driving term.
This treatment retains transitions between valleys and between energies
that would be absent from an average of scalar mobilities.

The sparse reduced systems are solved by SciPy's SuperLU interface. A uniform
rescaling controls numerical magnitude without changing the equations. Selected
angular equations are removed, and relaxation times at omitted angles are
reconstructed from a fixed retained angular sample for each direction. This restriction is part of
the numerical representation; it must be considered during angular convergence
checks. Each direction's normalized residual is reported.

The physical constants in `mrt.constants` are fixed values defining this
parameterization. They are not automatically updated from an external constants
library. Directional QB weights use distinct longitudinal/transverse angle
expressions, which are kept explicit in `mrt.bands.angular_factors`.

## Auxiliary quantities

Mean-free-path values are mobility-weighted proxies. Negative local mobility
contributions remain in the total mobility, but are clipped when forming these
proxy weights. The partial injection velocity includes K and QA only. QB and
all-valley injection velocities are undefined and are returned as null.

For a length L and effective mean-free-path proxy λ, `bridge` evaluates
`T = λ / (λ + L)` and `B = T / (2 - T)`. These expressions are transport proxies,
not simulated quantum transmission, interface injection laws or contact
resistivities.

## Limits of use

The model omits self-consistent electrostatics, explicit spin–orbit splitting,
metal interfaces, quantum interference, high-field distributions, additional
defect mechanisms and temperature-dependent material parameter models. Strain
changes dataset extrema and orientations while masses remain fixed and the Q
branches remain collapsed. Nondefault strain results require separate validation.

Numerical regression establishes consistency for the benchmark inputs. It does
not establish experimental agreement or convergence at a new density,
temperature, dielectric environment or grid. Check the energy window, energy
spacing and angular resolution for the observable and state of interest. Avoid
interpreting a small linear residual as a model-validity test.
