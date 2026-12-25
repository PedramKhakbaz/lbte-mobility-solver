# Changelog

## 0.3.0

- Print density, temperature and directional sheet transport or the full
  in-plane mobility tensor when running a material file.
- Add a reproducible eight-substrate MoS₂ comparison with CSV and figure export.
- Apply the MIT License to software and CC BY 4.0 to original data.
- Add `mrt-lbte run` and `mrt.run_material` with separate material and state
  inputs. Keep the existing MoS₂ commands, Python API and reference records.
- Name the directed K/Q phonon channels, support explicit band edges and
  parabolic bands, and report the realized grid thresholds and input hashes.
- Add an analytical elastic acoustic model for rotated electron or hole
  valleys with sheet conductivity and resistivity tensors.
- Preserve exactly grid-aligned intrinsic phonon energies across floating
  point unit conversions. Results on some custom grids can change by one
  threshold bin. The 40 reference cases are unchanged.
- Include intrinsic MoSe₂, WS₂ and WSe₂ examples with input sources,
  numerical sensitivity checks and a script for replaying the MoS₂ cases.

## 0.2.0 (Python baseline)

- Coupled low-field MoS₂ transport with bundled band datasets, intrinsic phonons,
  charged impurities, carrier screening and a single remote surface mode.
- Directional mobility, sheet resistance and separate mean-free-path/injection
  diagnostics, with explicit units and model limitations.
- Immutable configuration, density-to-Fermi inversion, dielectric presets,
  command-line workflows and JSON/CSV/MAT output.
- Forty fixed regression cases, 960 comparisons and 28 unit/integration tests.
- Standalone wheel/source packaging, author/citation metadata, installation and
  parameter documentation, contribution guidelines and cross-platform CI.
