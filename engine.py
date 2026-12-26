"""Use the browser's compiled Rust scorer on calibrated BAM site weights."""

from functools import lru_cache
from pathlib import Path

import numpy as np
import wasmtime


@lru_cache(maxsize=1)
def _module():
    engine = wasmtime.Engine()
    path = Path(__file__).parent / "docs" / "claderunner.wasm"
    return engine, wasmtime.Module.from_file(engine, str(path))


def placement(parents, sites, weights):
    engine, module = _module()
    store = wasmtime.Store(engine)
    exports = wasmtime.Instance(store, module, []).exports(store)
    memory = exports["memory"]
    exports["resize"](store, len(parents), len(sites))
    for key, values, dtype in (
        ("parents", parents, "<u4"),
        ("sites", sites, "<u4"),
        ("weights", weights, "<f8"),
    ):
        if len(values):
            memory.write(store, np.asarray(values, dtype=dtype).tobytes(), exports[key](store))
    result = exports["place"](store)
    return result & 0xFFFFFFFF, result >> 32
