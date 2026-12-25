# Units and conventions

These conventions apply to K/Q electron transport. The [material guide](MATERIALS.md)
specifies hole excitation energies, rotation angles and tensor output for
the parabolic acoustic model.

## Inputs and internal quantities

| Quantity | Input or internal convention |
| --- | --- |
| Temperature | K |
| Mobile carrier density | cm⁻²; independent of charged-impurity density |
| Charged-impurity density | cm⁻²; converted to m⁻² in scattering kernels |
| Fermi level | eV relative to the minimum model conduction edge |
| Carrier energy | eV in configuration; J inside statistics and kernels |
| Energy step | eV in configuration |
| Dielectric phonon energy | meV; transverse-optical energy for `coupled_upper` |
| Direct surface-mode energy | meV; only for `surface_energy` |
| Permittivity inputs | Dimensionless relative permittivities |
| Wavevector | m⁻¹; not mechanical momentum |
| Band orientations | Radians |
| Layer thickness and lattice parameter | m |
| Areal mass density | kg/m² |
| Acoustic sound speed and group velocity | m/s |
| Effective mass | kg internally; specified multiples of m0 in the band model |
| Nonparabolicity | J⁻¹ internally; quoted as eV⁻¹ in the model documentation |
| Intravalley acoustic deformation potential D1 | eV in the parameter table; J in kernels |
| Optical/intervalley deformation potential D0 | eV/m in the parameter table; J/m in kernels |

The name `momentum` in screening/scattering routines denotes the magnitude of a
wavevector difference in m⁻¹. Band construction forms mechanical momentum only
as an intermediate step before division by hbar. Substituting hbar*k for these
wavevector arguments would change the model.

The band dataset's extrema are converted with the model's fixed 13.6 eV scale,
and the K edge includes a 2.112 meV adjustment. The energy zero for occupations
is the minimum of those adjusted extrema. Valley offsets are then floored to the
configured energy step. Dataset indices are one-based configuration identifiers,
not percentages of applied strain.

## Degeneracy and orientations

The population sums include spin degeneracy 2 and valley counts K=2, QA=4 and
QB=2. These factors are already present in exported densities and mobilities.
Do not multiply the result by another spin or valley factor.

`l` and `t` are local valley directions. `armchair` and `zigzag` are the reported
sheet directions after the explicit angular-weight assembly. See
[NUMERICAL_METHOD.md](NUMERICAL_METHOD.md) for the formulas, including the QB
orientation convention.

## Outputs

| Quantity | Unit and interpretation |
| --- | --- |
| Density | cm⁻²; `meta.n0` is the sum of the three valley-set populations |
| Mobility | cm²/(V s); low-field electron drift mobility |
| Sheet conductivity | S; q × density × mobility with the above cm-based units |
| Sheet resistance | Ω/□; reciprocal sheet conductivity |
| Mean-free-path proxy | m |
| Partial injection velocity | m/s; K+QA only when so named |
| Bridge length | nm in the CLI; converted to m for proxy evaluation |
| Linear-system residual | Dimensionless relative residual of the reduced system |

Thickness is never used to turn sheet resistance into a bulk resistivity. These
results do not determine contact area, interface conductance, specific contact
resistivity or a two-terminal device resistance.

Undefined injection quantities are `null` in JSON and NaN in MAT-format output.
Undefined is not equivalent to zero. The exact fixed values of q, hbar, kB, m0
and epsilon0 are in `mrt.constants` and are part of the numerical model.
