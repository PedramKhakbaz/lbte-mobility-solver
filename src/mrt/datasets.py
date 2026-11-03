"""Lossless numeric/struct/cell NPZ codec; never loads pickle/object payloads."""

import json
import numpy as np


def encode_arrays(values):
    arrays = {}

    def encode(value):
        value = np.asarray(value)
        if value.dtype.names:
            return {
                "kind": "struct",
                "shape": list(value.shape),
                "fields": {name: encode(value[name]) for name in value.dtype.names},
            }
        if value.dtype.hasobject:
            return {
                "kind": "cell",
                "shape": list(value.shape),
                "items": [encode(item) for item in value.flat],
            }
        key = f"array_{len(arrays):05d}"
        arrays[key] = value
        return {"kind": "array", "key": key}

    schema = {key: encode(value) for key, value in values.items()}
    arrays["__schema_json__"] = np.asarray(json.dumps(schema))
    return arrays


def decode_arrays(archive):
    if "__schema_json__" not in archive:
        return {key: archive[key].copy() for key in archive.files}

    def decode(node):
        if node["kind"] == "array":
            return archive[node["key"]].copy()
        if node["kind"] == "cell":
            result = np.empty(node["shape"], dtype=object)
            for i, item in enumerate(node["items"]):
                result.flat[i] = decode(item)
            return result
        result = np.empty(
            node["shape"], dtype=[(name, object) for name in node["fields"]]
        )
        for name, value in node["fields"].items():
            result[name] = decode(value)
        return result

    return {
        key: decode(value)
        for key, value in json.loads(str(archive["__schema_json__"])).items()
    }


def assert_equal(original, converted):
    if original.dtype.names:
        assert original.dtype.names == converted.dtype.names
        assert original.shape == converted.shape
        for name in original.dtype.names:
            assert_equal(original[name], converted[name])
    elif original.dtype.hasobject:
        assert original.shape == converted.shape
        for a, b in zip(original.flat, converted.flat):
            assert_equal(a, b)
    else:
        assert original.dtype == converted.dtype
        np.testing.assert_array_equal(original, converted)
