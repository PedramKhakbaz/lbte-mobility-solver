# Worked examples

Run these commands from the [repository root](../README.md#quick-start)
after installation. Each command creates its output directory as needed
and preserves existing results. Use new paths when repeating an example.

## Compare eight substrates

```bash
python -m pip install ".[plot]"
python examples/compare_dielectrics.py --plot
```

[The script](compare_dielectrics.py) uses the [MoS₂ reference](../src/mrt/data/mos2.json)
and [SiO₂ state](states/sio2.json). It changes only the lower dielectric
and case label. Each calculation uses the same band model, vacuum above
the sheet, a Fermi level of +12.1 meV, a temperature of 300 K and an
impurity density of 10¹² cm⁻². The calculated sheet density stays fixed
because the model uses the same dispersion and Fermi level.

The default grid has 150 energies per valley spaced by 1 meV and 16 angles.
The plotted quantities are the armchair mobility and sheet resistance
$R_\mathrm{s} = 1/(q n_\mathrm{2D} \mu)$. The solver assembles the
scattering operators before solving for the transport response.

| Output in `results/dielectrics/` | Contents |
| --- | --- |
| `sheet_transport.csv` | Both transport directions for all eight substrates |
| `dielectrics.svg` | The armchair comparison shown in the README |
| `SiO2.json` and seven other JSON files | Full inputs, results, diagnostics and source hashes |

Omit `--plot` to export the data without Matplotlib. Use `--output-dir` to
choose a different directory. Each row corresponds to one of the bundled
[reference cases](../docs/VALIDATION.md). Results depend on the selected
[permittivities and phonon energies](../docs/PARAMETERS.md#dielectrics)
and the single-branch approximation.

## Change the material

```bash
mrt-lbte check-material examples/materials/ws2.json
mrt-lbte run --material examples/materials/ws2.json --state examples/states/intrinsic.json --output results/ws2.json
```

Use [MoSe₂](materials/mose2.json) or [WSe₂](materials/wse2.json) with the
same [intrinsic state](states/intrinsic.json) to compare examples at
300 K and 10¹² cm⁻² mobile density. These files omit substrates and charged
impurities. The [parameter notes](../docs/TMDC_EXAMPLES.md) explain the
isotropic Q mass and the sensitivity to intervalley scattering.

## Resolve a mobility tensor

```bash
mrt-lbte run --material examples/materials/rotated-valleys.json --state examples/states/intrinsic.json --output results/holes.json
```

The [synthetic example](materials/rotated-valleys.json) combines an
anisotropic hole pocket rotated by 30° and a second group 50 meV lower
in the valence band. Inspect `sheet_tensor.mobility_cm2_V_s`. The off-diagonal
elements arise from the rotation of the anisotropic pocket. The sheet
resistivity is the matrix inverse of the summed conductivity.

## More calculations

- [parameter_sweep.py](parameter_sweep.py) varies temperature and mobile density for MoS₂ on SiO₂.
- [replay_mos2.py](replay_mos2.py) checks the material-file interface against every MoS₂ reference.
- [tmdc_sensitivity.py](tmdc_sensitivity.py) varies the energy window, spacing, angular sampling and one deformation potential.
- [The material guide](../docs/MATERIALS.md) lists all required inputs and conventions.
