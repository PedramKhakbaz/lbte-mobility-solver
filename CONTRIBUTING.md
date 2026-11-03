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

## Review and history

Use focused changes and descriptive commit titles, for example
`docs: specify valley mobility normalization` or
`test: check the analytic vacuum surface mode`. Describe the observable affected
and the evidence used to validate the change. Do not construct fictitious
intermediate commits for work that was not separately recorded.

Release tags identify actual tested commits. Follow [the release procedure](docs/RELEASING.md)
before publishing a snapshot or changing repository visibility.
