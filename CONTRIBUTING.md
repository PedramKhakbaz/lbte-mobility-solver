# Contributing

Use Issues to report reproducible numerical failures or propose model extensions.
Include the input configuration, package and dependency versions, command,
observed output and expected behavior. For physics changes, identify the regime,
assumptions, parameter sources and evidence that can distinguish the proposed
model from the current one.

## Development checks

```bash
python -m pip install -e ".[dev]"
python -m unittest discover -s tests -v
mos2-mrt validate --suite all --output checks/regression.json
python examples/replay_mos2.py
python -m build
```

Use a new output path for a repeated run. The solver refuses to replace previous
results. Keep generated results and build products out of commits; the bundled
datasets and benchmark definitions are intentional versioned inputs.

## Scientific change discipline

- Keep software refactoring distinct from changes to physical equations,
  material parameters or numerical approximations.
- Preserve spin/valley multiplicities, energy references and sheet units.
- Compare the same physical inputs and grid against the fixed benchmark values.
  Do not replace expected values or relax tolerances simply to make a test pass.
- Add an analytic, conservation or independent numerical check when changing a
  physical or numerical method. State what the check does and does not establish.
- Keep injection and mean-free-path diagnostics downstream of the mobility
  calculation. Undefined quantities must remain explicitly undefined.
- Document new parameter regimes and omitted mechanisms. Successful execution
  does not establish model accuracy or grid convergence.

For a justified numerical or physical change that alters a reference result,
explain the mechanism, preserve the prior evidence, document the new reference
source, and record the change in the changelog before replacing any benchmark.

## Adding materials

Choose a [supported model](docs/MATERIALS.md). Include a complete material
file, a compatible state, source tables and conversions, a check of the
units and population counts, and a small reproducible test. Document
uncertain inputs and sensitivity to mesh and model parameters. Label
illustrations separately from independently benchmarked material models.

## Review and history

Work on a short-lived branch from `main`. Use a focused commit title such
as `test: check the acoustic limit of the K/Q operator`. In the pull
request, explain which observable changes and how it was checked. Follow
[the release procedure](docs/RELEASING.md) for versioned distributions.
