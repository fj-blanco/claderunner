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

from catalogue import BUILDS, Panel, reconcile, reference_y

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / ".cache"


def uleb(n):
    return bytes([n]) if n < 128 else bytes([128 | (n & 127)]) + uleb(n >> 7)


def packed(key):
    if key == "0":
        return 0
    return (int(key[:-2]) << 4) | ("ACGT".index(key[-2]) << 2) | "ACGT".index(key[-1])


def section(name, binary):
    payload = uleb(len(name)) + name.encode("ascii") + zlib.compress(binary, 6)
    return bytes([0]) + uleb(len(payload)) + payload


def panel(name, path, additions, audit):
    sources = bytearray()
    with gzip.open(path, "rt") as inp:
        h = json.loads(next(inp))
        data = [array("I", h["parents"]), array("I"), array("I"), array("I")]
        labels = bytearray("\n".join(h["names"]).encode("ascii"))
        for line in inp:
            node, marker, k37, k38 = line.rstrip().split("\t")
            data[1].append(int(node))
            mask = 0
            for i, key in enumerate((k37, k38)):
                if (marker, i) in additions:
                    if key != "0":
                        raise ValueError(f"Would replace native coordinate for {marker}")
                    key, donor = additions[marker, i]
                    mask |= 1 << i
                    audit.write(f"{name}\t{marker}\t{BUILDS[i]}\t{key[:-2]}\t{key[-2]}\t{key[-1]}\t{donor}\n")
                data[2 + i].append(packed(key))
            sources.append(mask)
            labels.extend(("\n" + marker).encode("ascii"))
    assert len(data[1]) == h["markers"]
    binary = bytearray(struct.pack("<II", len(data[0]), len(data[1])))
    for col in data:
        assert col.itemsize == 4
        if sys.byteorder != "little":
            col.byteswap()
        binary.extend(col.tobytes())
    binary.extend(labels)
    # Keep the existing layout and stable numeric IDs for saved BAM reports.
    return section(name, binary) + section(name + "-shared", sources)


def references():
    paths = CACHE / "ftdna.gz", CACHE / "panel.gz"
    ft, yf = map(Panel.read, paths)
    sequences = {b: reference_y(CACHE, b) for b in BUILDS}
    print("Catalogue", reconcile(ft, yf, sequences), flush=True)
    with gzip.open(CACHE / "shared.tsv.gz", "wt") as audit:
        audit.write("recipient\tmarker\tbuild\tposition\tancestral\tderived\tdonor_marker\n")
        return panel("ftdna-8704", paths[0], ft.additions, audit) + panel(
            "yfull", paths[1], yf.additions, audit
        )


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
        result = target.read_bytes() + references()
        (ROOT / "docs/claderunner.wasm").write_bytes(result)
        print(len(result), "bytes")
