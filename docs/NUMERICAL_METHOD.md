# Numerical method and valley mobility assembly

These equations apply to the coupled K/Q electron model. The continuum
acoustic equations are given in [the material guide](MATERIALS.md).

This document specifies the implemented discrete equations. The physical regime
and omitted mechanisms are described in [PHYSICS.md](PHYSICS.md).

## State representation and carrier statistics

Two transport grids represent K and Q. States are ordered by valley, then angle,
then energy. For Nθ angular samples, the angles are
`theta_j = (j + 1/2) * 2*pi/Ntheta`, with `j = 0, ..., Ntheta-1`.
Both valleys use the same number of energy samples. Band offsets and intrinsic
phonon energies are floored onto the energy grid.

The density-of-states expression for each valley set is

```text
D(E) = gs * gv * sqrt(ml * mt) / (2*pi*hbar^2) * (1 + 2*alpha*Ekin)
n    = sum_E D(E) * f(E) * dE
```

The calculation converts the resulting density from m⁻² to cm⁻². Here `gs = 2`
and `gv` is 2 for K, 4 for QA and 2 for QB. QA and QB share the Q dispersion and
energy grid. Occupations use the Fermi–Dirac distribution. Density inversion
solves this same finite sum, with no separate continuum density approximation.

## Coupled collision operator

Let `M2_ij` be the sum of the scattering kernels from initial state i to final
state j. Define the phase-weighted quantity

```text
P_ij = M2_ij * Acell/(2*pi*hbar) * k_mid,j/(dE/dk)_j * dtheta
B_ij = P_ij * (1 - f_j)/(1 - f_i)
C_ij = -P_ij * f_i/f_j
A    = C + diag(sum_j B_ij)
```

For each local direction d, the field-normalized response satisfies

```text
A * g_d = v_d * f * (1 - f) / (kB*T)
tau_d   = kB*T * g_d / (v_d * f * (1 - f))
```

These equations are implemented by `mrt.transport.collision_operator` and
`solve_response`. A reduced system removes four angular samples per valley for
each direction. The response at omitted angles is reconstructed from a fixed
retained angular sample for that direction. This is a numerical approximation;
a small residual of the reduced system does not test the discarded equations.

The sparse LU solve rescales both sides by the same scalar. The reported relative
residual is `norm(A_reduced*g - rhs) / norm(rhs)` and must not exceed `1e-9`.
The test suite independently assembles a small dense operator and checks the
full operator's equilibrium null vector.

## Mobility integrals

For a representative valley, the directional mobility is evaluated as

```text
mu_d = q * gs / (n_per_valley * (2*pi)^2)
       * sum_states v_d^2 * tau_d * f*(1-f)/(kB*T) * k_mid * dk * dtheta
```

`n_per_valley` includes spin and is `nK/2`, `nQA/4` or `nQB/2` for the respective
sets. With SI wavevectors and the density denominator in cm⁻², the returned
mobility is in cm²/(V s). Density and mobility quadratures retain their specified
energy-edge and radial-midpoint conventions; their grids must be refined when
assessing convergence.

## From valley axes to armchair and zigzag

The local directions `l` and `t` denote longitudinal and transverse valley axes.
They are rotated into the reported sheet directions. The code evaluates K's
longitudinal mobility for both sheet directions, consistent with the isotropic
K parameterization.

For QA, let `phi_r = theta_QA + r*pi/3`, with `r` in `{0, 1, 3, 4}`. The angular
weights are

```text
CA = sum_r cos(phi_r)^2
SA = sum_r sin(phi_r)^2
CB = cos(theta_QB1)^2 + cos(theta_QB2 + pi)^2
SB = sin(theta_QB2)^2 + sin(theta_QB2 + pi)^2
```

The distinct QB angle expressions are part of the implemented convention; they
must not be replaced by an assumed rotation identity for nondefault strain.
Writing `n = nK + nQA + nQB`, the total mobilities are

```text
mu_armchair = (nK/n) * mu_K,l
            + (nQA/(4*n)) * (CA*mu_QA,l + SA*mu_QA,t)
            + (nQB/(2*n)) * (CB*mu_QB,l + SB*mu_QB,t)

mu_zigzag   = (nK/n) * mu_K,l
            + (nQA/(4*n)) * (SA*mu_QA,l + CA*mu_QA,t)
            + (nQB/(2*n)) * (SB*mu_QB,l + CB*mu_QB,t)
```

The standard result exports valley populations and the two total mobilities.
The intermediate per-valley mobility integrals are not separate public result
fields. The output is not a complete off-diagonal mobility tensor.

## Postprocessing boundary

Sheet conductivity is `q*n*mu` for each direction, and sheet resistance is its
reciprocal. Injection and mean-free-path proxies are computed afterwards and do
not feed back into the collision operator or the total mobility. In particular,
clipping negative contributions for proxy weighting does not clip the mobility
integral itself.
