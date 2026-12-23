"""Build the WebAssembly engine with two compressed columnar reference sections."""

import gzip
import json
import struct
import subprocess
import sys
import tempfile
import zlib
from array import array
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / ".cache"


def uleb(n):
    return bytes([n]) if n < 128 else bytes([128 | (n & 127)]) + uleb(n >> 7)


def packed(key):
    if key == "0":
        return 0
    return (int(key[:-2]) << 4) | ("ACGT".index(key[-2]) << 2) | "ACGT".index(key[-1])


def section(name, path):
    with gzip.open(path, "rt") as inp:
        h = json.loads(next(inp))
        data = [array("I", h["parents"]), array("I"), array("I"), array("I")]
        labels = bytearray("\n".join(h["names"]).encode("ascii"))
        for line in inp:
            node, marker, k37, k38 = line.rstrip().split("\t")
            data[1].append(int(node))
            data[2].append(packed(k37))
            data[3].append(packed(k38))
            labels.extend(("\n" + marker).encode("ascii"))
    assert len(data[1]) == h["markers"]
    binary = bytearray(struct.pack("<II", len(data[0]), len(data[1])))
    for col in data:
        assert col.itemsize == 4
        if sys.byteorder != "little":
            col.byteswap()
        binary.extend(col.tobytes())
    binary.extend(labels)
    payload = uleb(len(name)) + name.encode("ascii") + zlib.compress(binary, 6)
    return bytes([0]) + uleb(len(payload)) + payload


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as d:
        target = Path(d) / "engine.wasm"
        subprocess.run(
            [
                "rustc",
                "--edition=2021",
                "--target=wasm32-unknown-unknown",
                "--crate-type=cdylib",
                "-O",
                "-C",
                "strip=symbols",
                "-C",
                "panic=abort",
                "src/lib.rs",
                "-o",
                str(target),
            ],
            check=True,
            cwd=ROOT,
        )
        result = (
            target.read_bytes()
            + section("ftdna-8704", CACHE / "ftdna.gz")
            + section("yfull", CACHE / "panel.gz")
        )
        (ROOT / "docs/claderunner.wasm").write_bytes(result)
        print(len(result), "bytes")
