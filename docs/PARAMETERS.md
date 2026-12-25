# Simulation parameters

This table covers the MoS₂ single-file configuration for `solve` and `sweep`.
For `run`, see [material and state files](MATERIALS.md).

All fields below are accepted by `SolverConfig` and by a JSON configuration.
`mos2-mrt init` writes the complete default set. Parameters are case-sensitive.

| Field | Default | Meaning and allowed values |
| --- | --- | --- |
| `temperature_K` | `300.0` | Positive temperature in K; affects occupations and phonon populations |
| `fermi_eV` | `0.0121` | Finite Fermi level relative to the minimum model conduction edge, in eV |
| `target_density_cm2` | `null` | Positive mobile electron sheet density in cm⁻²; when set, determines the Fermi level |
| `impurity_density_cm2` | `1e12` | Nonnegative charged-impurity sheet density in cm⁻²; zero disables this contribution |
| `top_dielectric` | `[1, 1, 0]` | Preset name or `[eps_static, eps_intermediate, TO_energy_meV]` |
| `bottom_dielectric` | `[300, 6.29, 11.96]` | Same convention as the upper dielectric |
| `energy_step_eV` | `0.001` | Positive energy step in eV; must resolve the intrinsic phonon energies |
| `energy_points` | `150` | Integer ≥ 2, common to K and Q; determines each valley's energy span |
| `angles` | `16` | Integer ≥ 8, divisible by four |
| `strain_case` | `26` | One-based index in the bundled uniaxial dataset, 1..102; 26 is unstrained |
| `lattice_m` | `3.11e-10` | Positive lattice parameter in m; used in unit-cell area |
| `thickness_m` | `6.5e-10` | Positive layer thickness in m, used only in scattering form factors |
| `relative_permittivity` | `7.6` | Positive relative sheet permittivity |
| `mass_density_kg_m2` | `3.1e-6` | Positive areal mass density in kg/m² |
| `sound_velocity_m_s` | `6600` | Positive acoustic sound velocity in m/s |
| `remote_model` | `"coupled_upper"` | `coupled_upper` or `surface_energy`, described below |
| `remote_surface_energy_meV` | `null` | Positive direct surface energy for `surface_energy`; otherwise must be null |
| `label` | `""` | Optional string identifying a result |

Nonfinite numbers, booleans used as numbers, invalid grid dimensions and unknown
keys are rejected. JSON uses `null` for an unspecified density or surface energy.
The generated template uses numeric dielectric arrays; names are also accepted.

## Dielectrics

| Preset | Static ε | Intermediate ε | TO energy, meV |
| --- | ---: | ---: | ---: |
| `vacuum` | 1 | 1 | 0 |
| `SiO2` | 3.90 | 2.50 | 55.60 |
| `HfO2` | 23.0 | 5.03 | 12.40 |
| `ZrO2` | 24.0 | 4.0 | 16.67 |
| `CaF2` | 6.40 | 1.82 | 31.87 |
| `hBN` | 5.09 | 4.10 | 93.07 |
| `AlN` | 9.14 | 4.80 | 81.40 |
| `Al2O3` | 12.53 | 3.10 | 48.18 |
| `SrTiO3` | 300 | 6.29 | 11.96 |
| `SrTiO3_12p88` | 12.88 | 6.29 | 57.90 |

These are fixed scalar parameterizations for this model, not a complete
temperature-, field- or frequency-dependent description of the materials.
The two SrTiO₃ parameterizations are distinct model choices. They must not be
interchanged without evaluating the physical assumptions.

For custom arrays, require `eps_static >= eps_intermediate > 0` and a nonnegative
TO energy. A polar dielectric (`eps_static > eps_intermediate`) needs positive
TO energy. A polar upper dielectric is accepted as an approximate calculation,
but the missing lower surface branch is reported in the result limitations.

With `coupled_upper`, the surface-mode energy is calculated from the dielectric
parameters and only the upper branch is included. With vacuum above the sheet:

```text
surface_energy = TO_energy * sqrt((eps_static + 1) / (eps_intermediate + 1))
```

For a directly prescribed surface energy, use:

```json
{
  "top_dielectric": "vacuum",
  "bottom_dielectric": "SiO2",
  "remote_model": "surface_energy",
  "remote_surface_energy_meV": 61.16
}
```

This mode requires vacuum above the sheet. Its remote-mode energy comes from
`remote_surface_energy_meV`; the dielectric array still supplies the
permittivities. Supplying a direct surface energy with `coupled_upper` is an
error rather than an ignored input.

## Grid and carrier controls

`energy_points * energy_step_eV` is the energy span above each discretized valley
edge. The K and Q offsets are floored to the energy grid. Phonon energies are
also discretized. To refine the spacing while retaining the same window, increase
`energy_points` accordingly. Refining only the number of points at fixed spacing
extends the window. Angular refinement is an independent check.

Density inversion uses this same finite-grid density expression. A target beyond
the grid's carrier capacity is rejected. Extremely degenerate or dilute states
can saturate occupations or underflow minority populations; such calculations
are rejected when the transport ratios become undefined. An achieved density
does not by itself prove that the energy window is sufficient.

The strain index is a dataset identifier, not a strain percentage. The model
retains fixed masses and a shared Q grid for all indices. Only case 26 is covered
by the bundled benchmarks. The auxiliary biaxial dataset is accessible through
`mrt.bands.load_dataset("Biaxial")`; it is not a selectable transport model.

## Execution controls

`threads` is an argument to `solve`, or `--threads` on the CLI, rather than a
physical parameter. It sets the BLAS thread limit and must be a positive integer.
Output paths are controlled separately through `mrt.io` or CLI output flags.

Precedence is: built-in defaults → JSON fields → explicit CLI overrides. The
`--fermi-eV` flag clears any density target loaded from JSON. The `sweep` command
uses the same state controls as `solve`, with a list of lower dielectrics.
