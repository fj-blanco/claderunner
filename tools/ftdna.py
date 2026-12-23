"""Build a branch and marker index from the public Y haplotree."""

import argparse
import gzip
import hashlib
import json
import re
from collections import defaultdict
from pathlib import Path

from pyliftover import LiftOver

OUT = Path(__file__).resolve().parents[1] / ".cache"
LIMITS = {37: (2649520, 59034050), 38: (2781479, 56887903)}
SOURCE = "https://www.familytreedna.com/public/y-dna-haplotree/get"
CHAIN = "14a712e8e147d9fc8e9d87d51977b46f6f8ddb93efbe5d0843d86b6205f587b1"


def unique_map(records, build):
    # A conflict at either end invalidates the association, independent of row order.
    lo, hi = LIMITS[build]
    by_marker, by_position = {}, {}
    for marker, pos, a, d in records:
        if (
            not lo < pos < hi
            or len(a) != 1
            or len(d) != 1
            or a not in "ACGT"
            or d not in "ACGT"
            or a == d
        ):
            continue
        coord = (pos, a + d)
        if by_marker.setdefault(marker, coord) != coord:
            by_marker[marker] = None
        if by_position.setdefault(pos, marker) != marker:
            by_position[pos] = None
    return {
        k: str(c[0]) + c[1]
        for k, c in by_marker.items()
        if c and by_position[c[0]] == k
    }


def write(name, header, groups, maps):
    header["markers"] = len(groups)
    header["stats"] = {b: {"mapped": len(m)} for b, m in maps.items()}
    OUT.mkdir(exist_ok=True)
    dst = OUT / (name + ".gz")
    with (
        dst.open("wb") as stream,
        gzip.GzipFile(
            filename="", fileobj=stream, mode="wb", mtime=0, compresslevel=6
        ) as out,
    ):
        out.write(json.dumps(header, separators=(",", ":")).encode())
        for key, (node, aliases) in groups.items():
            out.write(
                f"\n{node}\t{aliases}\t{maps[37].get(key, '0')}\t{maps[38].get(key, '0')}".encode()
            )
    print(
        name,
        len(header["names"]),
        header["markers"],
        header["stats"],
        dst.stat().st_size,
        flush=True,
    )


def build(src, chain_path):
    with chain_path.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != CHAIN:
            raise ValueError("Unexpected coordinate conversion table")
    data = json.loads(src.read_bytes())
    if data["id"] != 8704 or not data["publishedDate"].startswith("2026-12-18"):
        raise ValueError("Expected public tree 8704, dated 2026-12-18")
    graph = data["allNodes"]
    children = defaultdict(list)
    for k, node in graph.items():
        parent = node.get("parentId")
        if parent is not None and str(parent) not in graph:
            raise ValueError(f"Unknown parent of {k}")
        children[str(parent)].append(k)
    if len(children["None"]) != 1:
        raise ValueError("Expected one root")
    # Keep one explicit unresolved state above the named root.
    names, parents = ["Y root"], [0]
    groups = {}
    bad = set()
    ids = []

    def visit(k, parent):
        i = len(names)
        names.append(graph[k]["name"])
        parents.append(parent)
        ids.append(k)
        for child in children[k]:
            visit(child, i)

    visit(children["None"][0], 0)
    assert len(set(names)) == len(names) == len(graph) + 1

    def variants():
        for i, k in enumerate(ids, 1):
            for v in graph[k].get("variants") or []:
                key = v["variant"].upper()
                if not re.fullmatch("[A-Z0-9_+-]+", key):
                    continue
                if groups.setdefault(key, (i, key))[0] != i:
                    bad.add(key)
                if v.get("position"):
                    yield (
                        key,
                        int(v["position"]),
                        v.get("ancestral") or "",
                        v.get("derived") or "",
                    )

    hg38 = unique_map(variants(), 38)
    for key in bad:
        hg38.pop(key, None)
    groups = {k: groups[k] for k in hg38}
    graph.clear()
    del data
    chain = LiftOver(str(chain_path))

    claimed = set()
    attempted = set()

    def mapped():
        for k, coord in hg38.items():
            hits = chain.convert_coordinate("chrY", int(coord[:-2]) - 1)
            if hits:
                attempted.add(k)
                claimed.update(p + 1 for chrom, p, *_ in hits if chrom == "chrY")
            if hits and len(hits) == 1 and hits[0][0] == "chrY" and hits[0][2] == "+":
                yield k, hits[0][1] + 1, coord[-2], coord[-1]

    hg19 = unique_map(mapped(), 37)
    write(
        "ftdna",
        dict(
            version="FTDNA 2026-12-18 · 8704",
            sources=[SOURCE, CHAIN],
            names=names,
            parents=parents,
            rejected={
                37: {
                    "positions": sorted(claimed.difference(int(s[:-2]) for s in hg19.values())),
                    "markers": sorted(attempted - hg19.keys()),
                },
                38: {"positions": [], "markers": []},  # Every retained marker has GRCh38.
            },
        ),
        groups,
        {37: hg19, 38: hg38},
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tree", type=Path)
    parser.add_argument("chain", type=Path)
    args = parser.parse_args()
    build(args.tree, args.chain)
