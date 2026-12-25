# Data and reproducibility

## Bundled resources

The installed package locates its resources through `importlib.resources`.
The NPZ files contain numeric values and an explicit schema for structured
arrays and load with `allow_pickle=False`.

| Resource in `src/mrt/data` | Role |
| --- | --- |
| `mos2.json` | Case 26 K/Q bands, sheet parameters, phonon energies and named deformation potentials. Also supplies defaults for the MoS₂ interface. |
| `Uniaxial.npz` | Band extrema and orientations for the original `solve` command. The active index range is 1–102. Only case 26 is benchmarked. |
| `Biaxial.npz` | 204 auxiliary records of extrema and mass fits. No transport command selects a record from this file. |
| `benchmarks.json` | Forty fixed numerical inputs and expected values. Validation reads these records without altering them. |
| `datasets.json` | Resource descriptions and SHA-256 integrity hashes |

The biaxial archive has no explicit per-row compound and strain labels.
Keep the original ordering. Before defining a material from a row, recover
the generating calculation or an authoritative index that gives the row
number and indexing convention, compound, phase, layer count, strain tensor,
band-edge reference, valley ordering, units and fit provenance. Check an
independent unstrained case and the continuity of adjacent strain points.
Band fits alone do not supply the phonon energies, scattering couplings or
environmental response. The [literature examples](TMDC_EXAMPLES.md) are
independent inputs.

## Preserve a calculation

The original `solve` interface records the resolved configuration, source
hashes, the uniaxial resource, MoS₂ parameter and benchmark hashes.
The explicit `run` interface records the full `material` and `state`
objects and a SHA-256 digest of each. It uses no band archive. Recompute
an input digest in Python with

```python
import hashlib
import json

def digest(data):
    text = json.dumps(data, sort_keys=True, allow_nan=False, separators=(",", ":"))
    return hashlib.sha256(text.encode("utf-8")).hexdigest()
```

This definition ignores key order and input whitespace. Numeric representations
such as `1` and `1.0` may produce different digests. Both interfaces record the
package, NumPy and SciPy versions, model limits and numerical outputs.
Keep the result JSON together with the software commit, Python environment,
input source citations and parameter derivation. Store generated files
outside the tracked source tree.

Source hashes identify the implementation. They cannot establish fit
accuracy, convergence or permission to redistribute inputs. See
[validation](VALIDATION.md) and [license status](../NOTICE.md).
