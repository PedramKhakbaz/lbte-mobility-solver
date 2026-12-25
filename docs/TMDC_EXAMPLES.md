# Intrinsic TMDC examples

The [MoSe₂](../examples/materials/mose2.json), [WS₂](../examples/materials/ws2.json)
and [WSe₂](../examples/materials/wse2.json) files illustrate how to construct
a K/Q material from published parameters. They represent monolayer electrons,
a common Q edge and intrinsic phonons. Each file uses its own material inputs.
None of the files assigns a compound to a row of the bundled band archives.

## Sources and approximations

The numerical inputs follow Z. Jin et al., [Phys. Rev. B **90**, 045422
(2014)](https://doi.org/10.1103/PhysRevB.90.045422). Table and page numbers
refer to [arXiv:1406.4569v1](https://arxiv.org/pdf/1406.4569v1).

- [Table I](https://arxiv.org/pdf/1406.4569v1#page=13) gives the lattice
  constant, Q–K separation and conduction-band masses. The Q mass is a
  geometric mean. Assigning this value to both principal axes preserves the
  parabolic density of states and discards individual-pocket anisotropy.
  Both nonparabolicities are set to zero.
- [Table II](https://arxiv.org/pdf/1406.4569v1#page=14) gives the sound speeds
  and phonon energies. At each wave vector the finite acoustic energy is the
  mean of TA and LA. The optical energy is the mean of TO, LO and A₁.
  The Γ acoustic mode uses the elastic kernel. Energies in the files precede
  grid quantization.
- [Table IV](https://arxiv.org/pdf/1406.4569v1#page=16) gives the K and Q
  acoustic deformation potentials in eV and directed zero-order couplings
  in units of 10⁸ eV/cm. One table unit becomes 10¹⁰ eV/m. The initial and
  final valleys fix the key order. The Q′ acoustic K → Q entry becomes
  `KQ_Q_ac`. Its reverse channel `QK_Q_ac` has its own entry.
- Areal mass density is computed for one MX₂ formula unit per primitive cell,
  `(M + 2X) u / [(√3/2) a²]`, using [abridged atomic weights](https://ciaaw.org/abridged-atomic-weights.htm)
  (Mo 95.95, W 183.84, S 32.06, Se 78.971) and
  [u = 1.66053906892 × 10⁻²⁷ kg](https://physics.nist.gov/cgi-bin/cuu/Value?ukg=).

The input files use the table values as printed. For **MoS₂**, the K → Q
acoustic entry at Q′ is 9.3 × 10⁸ eV/cm in Jin et al., Table IV, and
9.3 × 10⁷ eV/cm in [Li et al., Table IV](https://arxiv.org/pdf/1301.7709#page=20).
The MoS₂ regression uses the latter, 9.3 × 10⁹ eV/m. This discrepancy provides
no basis for applying a common factor to the other compounds.

## Numerical sensitivity

Run `python examples/tmdc_sensitivity.py` from the repository root. The
[script](../examples/tmdc_sensitivity.py) sets T = 300 K and n = 10¹² cm⁻².
The reference grid uses 150 energies per valley at 1 meV and 16 angles.
Each column changes one choice from that reference. Changes are relative
to the armchair mobility in the same row.

| Material | Reference μ (cm²/V s) | 225 meV window | 24 angles | 0.5 meV step, 150 meV window | `KQ_Q_ac` × 0.1 |
| --- | ---: | ---: | ---: | ---: | ---: |
| MoSe₂ | 11.34 | +0.09% | 0.00% | −2.45% | +68.01% |
| WS₂ | 560.11 | −0.32% | 0.00% | −1.96% | +9.08% |
| WSe₂ | 23.47 | +0.67% | 0.00% | +3.94% | +32.21% |

Reducing the step also moves some phonon energies on the grid. The last
column changes one forward amplitude with all other channels fixed. It is
a sensitivity experiment with no claim of microscopic reciprocity. The
strong MoSe₂ dependence makes the source and convention of this coupling
particularly important.

These numbers describe the example calculations. They do not reproduce the
full-band Monte Carlo calculation in the paper or establish material accuracy.
Before using a file for predictions, check the band offsets, anisotropy,
spin splitting, forward and reverse rate conventions, mesh sensitivity
and an independent mobility or scattering-rate reference at a matched state.
