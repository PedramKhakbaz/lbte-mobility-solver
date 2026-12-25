# Reproducing a distribution

The source archive contains the Python package, material files, reference
data, examples, tests and documentation. The wheel contains the runtime
modules and their bundled data. Both distributions include the [software
license](../LICENSE), the [data license](../LICENSES/CC-BY-4.0.txt) and
[attribution notice](../NOTICE.md).

## Build from a checkout

Use a clean Python environment at the revision of interest.

```bash
python -m pip install ".[dev]"
python -m unittest discover -s tests -v
mrt-lbte validate --suite all --output checks/all.json
python examples/replay_mos2.py
python -m build
```

The build places the source archive and wheel in `dist/`. The distribution
name is `mos2-mrt` and the Python import is `mrt`. The name in a wheel
filename uses an underscore.

## Verify the installed wheel

In a fresh environment outside the checkout, install the wheel by its full
path. For version 0.3.0 on Linux or macOS, with `DIST` set to the absolute
path of the build directory, run

```bash
python -m pip install "$DIST/mos2_mrt-0.3.0-py3-none-any.whl"
mrt-lbte --version
mrt-lbte validate --suite sio2 --output checks/installed.json
mrt-lbte solve --dielectric SiO2 --output results/sio2.json
```

The [SiO₂ example](MOS2.md#first-calculation) gives the expected mobility
and sheet density. The [test workflow](../.github/workflows/tests.yml)
also exercises the package on Linux, macOS and Windows. See
[numerical verification](VALIDATION.md) for the comparison criteria.
