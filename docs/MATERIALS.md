# Adding a 2D semiconductor

A material file describes a specific band and scattering model. A state
file describes one calculation. Several state files can reuse a material,
and materials with compatible controls can share a state. Neither file
needs to be installed in the package.

## Choose a model before collecting inputs

| Physical question | Model and starting file |
| --- | --- |
| Do electrons occupy two K and six Q pockets with one Q edge? | Use `hexagonal-kq`. Start from [MoS₂](../src/mrt/data/mos2.json) for environmental scattering or [WS₂](../examples/materials/ws2.json) for intrinsic phonons. |
| Is the elastic intravalley acoustic limit useful for a set of parabolic electron or hole pockets? | Use `elliptic-acoustic`. Start from [two rotated hole valleys](../examples/materials/rotated-valleys.json). |
| Do inequivalent Q edges, spin-dependent transitions, arbitrary inelastic valley pairs or tabulated full bands control the result? | Neither model covers those processes. They require a new band representation or collision operator. |

Each file requires `schema_version` (integer `1`), `id`, `revision`,
`source`, `model` and `carrier`. The last five are nonempty strings. In
`source` identify the material phase, layer count, strain, source table or
calculation and any approximation. Increment `revision` when changing
parameters. Input names are case-sensitive. Duplicate JSON keys, unknown
fields and missing parameters are rejected. The program does not infer a
material from its name.

## Run an example

From a source checkout with the package installed, copy an example to a
working directory. Replace the parameters and provenance for your system.

```bash
mrt-lbte check-material examples/materials/rotated-valleys.json
mrt-lbte run --material examples/materials/rotated-valleys.json --state examples/states/intrinsic.json --output results/holes.json
```

`check-material` tests the schema and allowed ranges. `run` also checks
the state against the model. A value expressed in the wrong units can
still pass these checks. Review the units against the original data.

## State file

Both models require a positive `temperature_K` and exactly one of
`target_density_cm2` (positive mobile sheet density) and `fermi_eV`.
Use positive carrier densities for electrons and holes. The energy convention
is `EF − Ec,min` for electrons and `Ev,max − EF` for holes. An example
at 300 K and 10¹² cm⁻² is

```json
{
  "temperature_K": 300,
  "target_density_cm2": 1e12
}
```

This is the entire state for `elliptic-acoustic`. For `hexagonal-kq`, the
optional controls are `energy_points` (default 150 per valley),
`energy_step_eV` (0.001), `angles` (16) and `label`. Use at least two
energies and eight angles, with the angle count divisible by four.
Additional fields depend on the material's `screening` value.

- `null` selects intrinsic phonons only. Omit all dielectric and impurity fields.
- An object with positive `thickness_m` and `relative_permittivity` enables
  the environment model. Supply `top_dielectric`, `bottom_dielectric` and
  `impurity_density_cm2` in the state, even for zero impurities. See the
  [SiO₂ state](../examples/states/sio2.json), [dielectric presets and remote
  modes](PARAMETERS.md#dielectrics) and [one-branch limitation](PHYSICS.md).
  The optional `remote_model` defaults to `coupled_upper`. The alternative
  `surface_energy` requires vacuum above and `remote_surface_energy_meV`.

## K/Q electron model

Use `carrier: "electron"`. The following groups are required in addition
to the common fields and `screening`. For a complete set of keys, run
`mrt-lbte material-template --output results/reference.json`. The template
contains actual MoS₂ parameters. Replace every material-dependent value
when changing compounds.

| Group | Parameters and convention |
| --- | --- |
| `layer` | `lattice_m` in m, `mass_density_kg_m2` in kg/m², `sound_velocity_m_s` in m/s. All positive. The primitive area is √3 a²/2. |
| `bands` | Positive `K_mass_m0`, `Q_mass_l_m0`, `Q_mass_t_m0` in free electron masses. Nonnegative `K_alpha_per_eV` and `Q_alpha_per_eV`, with zero for parabolic bands. |
| `bands.Q_minus_K_eV` | Signed edge separation E_Q − E_K in eV. A negative value places Q below K. No strain index, energy conversion or MoS₂ edge shift is applied. |
| `bands.Q_axes_rad` | Three angles [QA, QB1, QB2] in radians measured from the armchair axis. For six equivalent unstrained orientations use [π/3, 0, 0] as numbers. |
| `phonon_meV` | Positive energies for `Gamma_op`, `K_ac`, `K_op`, `Q_ac`, `Q_op`, `M_ac` and `M_op`. |
| `D1_eV` | Positive intravalley acoustic amplitudes `K` and `Q` in eV. |
| `D0_eV_per_m` | All 18 directed amplitudes in eV/m. Convert eV/cm by multiplying by 100. Use zero only to disable a specified channel intentionally. |

The K group contains two pockets and Q contains four QA plus two QB pockets.
Each has two spin states. QA axes follow the first angle plus multiples
0, 1, 3 and 4 of π/3. The [QB projection](NUMERICAL_METHOD.md) uses QB2
twice for the transverse weight. The squared sines of QB1 and QB2 must
agree within 10⁻⁶. All Q pockets use the same masses and energy grid.

**Directed couplings.** Join the transition prefix to the mode with an
underscore. For example, `KQ_Q_ac` acts from K to Q and `QK_Q_ac` acts
from Q to K. Each entry is an amplitude for one final valley. The kernel
applies final-valley multiplicity and includes absorption and emission.

| Prefix | Modes | Number of accessible final pockets per mode |
| --- | --- | --- |
| `KK` | `Gamma_op`, `K_ac`, `K_op` | 1, 1, 1 |
| `KQ` | `Q_ac`, `Q_op`, `M_ac`, `M_op` | 3, 3, 3, 3 |
| `QK` | `Q_ac`, `Q_op`, `M_ac`, `M_op` | 1, 1, 1, 1 |
| `QQ` | `Gamma_op`, `Q_ac`, `Q_op`, `M_ac`, `M_op`, `K_ac`, `K_op` | 1, 2, 2, 2, 2, 1, 1 |

The input checker cannot establish consistency of forward and reverse rates.
Check their microscopic definitions, degeneracies and equilibrium fluxes before
using a fitted set in a new regime. See [the TMDC examples](TMDC_EXAMPLES.md)
for the effect of one directed coupling.

Inspect `diagnostics.Q_minus_K_grid_eV`, `phonon_grid_meV`,
`intervalley_nonzeros` and `occupation_at_energy_ceiling`. The solver
floors edge offsets from the lowest valley and finite intrinsic mode energies
to the mesh, preserving exact bin boundaries within floating point precision.
Changing the step can change an emission threshold. Check energy window,
spacing and angular sampling separately. A zero intervalley block can indicate
a short window, forbidden transitions or deliberately disabled channels.

Read `sheet_transport.armchair` and `sheet_transport.zigzag` for mobility,
sheet conductivity and resistance. See [the K/Q result fields](MOS2.md#results-and-units).
The partial injection diagnostic omits QB.

## Rotated parabolic valleys

Use `carrier` equal to `electron` or `hole`. The only other top-level fields
are `elastic_modulus_N_m`, a positive scalar 2D elastic modulus in N/m, and
a nonempty `valleys` array. Each entry has these fields.

| Field | Meaning |
| --- | --- |
| `id` | Unique pocket group name |
| `edge_eV` | Nonnegative excitation edge above the conduction minimum for electrons or below the valence maximum for holes. At least one edge must be zero. |
| `m1_m0`, `m2_m0` | Positive principal effective masses in units of m₀ |
| `angle_deg` | Counterclockwise angle of axis 1 from sheet x, in degrees |
| `copies` | Positive number of identical pockets with that orientation. List distinct rotations separately. |
| `spin` | 1 for a resolved branch, 2 for an unsplit spin pair |
| `D1_eV` | Positive magnitude of the acoustic deformation potential in eV |

The model assumes scalar, elastic intravalley acoustic scattering in
equipartition, one common carrier chemical potential and no inter-pocket
scattering. Write $m_d=\sqrt{m_1m_2}$ and use SI quantities, including
$D_1$ in joules. For each group the code evaluates

$$
n_i=\frac{g_i m_{d,i} k_B T}{2\pi\hbar^2}
\ln\!\left[1+\exp\!\left(\frac{E_F^*-\Delta_i}{k_B T}\right)\right],
\qquad
\tau_i=\frac{\hbar^3 C_{2D}}{k_B T\,m_{d,i}D_{1,i}^2}.
$$

Here $E_F^*$ follows the carrier convention above and $g_i$ is spin times
copies. The destination states for scattering remain in the same pocket
and spin branch. Counts enter density once. The continuum expression yields
m⁻², converted to cm⁻² for output.

The code rotates the principal mobilities $q\tau_i/m_{1,i}$ and
$q\tau_i/m_{2,i}$ to the sheet axes. It adds $q n_i\boldsymbol{\mu}_i$
over groups and inverts the complete conductivity matrix. Read
`sheet_tensor.mobility_cm2_V_s`, `sheet_tensor.conductivity_S` and
`sheet_tensor.resistivity_ohm_square` as 2 × 2 matrices. A nonzero
off-diagonal term can result from rotating anisotropic masses at zero field.

## What to preserve

Keep the input and result JSON, code revision and dependency versions.
Record the source and uncertainty of each fit, the strain convention, any
omitted interaction and the independent reference used for comparison.
[Validation](VALIDATION.md) separates schema checks, regression, limiting
cases and evidence needed for a physical prediction.
