"""Reconcile a pinned YFull snapshot with two build-specific Yleaf position tables."""

import gzip
import hashlib
import json
import re
import sys
import urllib.request
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / ".cache"
YFULL = "YFullTeam/YTree/3b60781f9b77f4f020b34edefe739260a4ed5d54"
YLEAF = "genid/Yleaf/a230e4fdd0d86c2e2b0e222a014a9d9bfe1fe523"
FILES = {
    "tree.json": (
        YFULL + "/current_tree.json",
        "702adadc4fdc9f01e1a7a932f079f57131df2b2265b361e86b41c68a62f6c900",
    ),
    "version.txt": (
        YFULL + "/current_version.txt",
        "cdd3fbad8268f83e938c9466a8a55af73b3da3ea28a6f8c610413eccf9053993",
    ),
    "hg19.txt": (
        YLEAF + "/yleaf/data/hg19/new_positions.txt",
        "1c259a8a093fbe11a604ad971c5002d5bf1e7b579fec9fa0b641c2979ef96af0",
    ),
    "hg38.txt": (
        YLEAF + "/yleaf/data/hg38/new_positions.txt",
        "c249a86420fb115e12348253d7bdaed061887eb5c093ab3795a1569d74c0df90",
    ),
}


def fetch():
    CACHE.mkdir(parents=True, exist_ok=True)
    for name, (url, digest) in FILES.items():
        f = CACHE / name
        if not f.exists():
            if "--fetch" not in sys.argv:
                sys.exit("Missing reference. Run tools/reference.py --fetch")
            with urllib.request.urlopen(
                "https://raw.githubusercontent.com/" + url, timeout=90
            ) as r:
                data = r.read()
            if hashlib.sha256(data).hexdigest() != digest:
                sys.exit("Unexpected download for " + name)
            f.write_bytes(data)
        if hashlib.sha256(f.read_bytes()).hexdigest() != digest:
            sys.exit("Unexpected revision of " + name)


def build():
    fetch()
    names, parents, loci = [], [], []
    by_alias = {}
    recurring = set()

    def visit(t, parent):
        name = t["id"] or "Y root"
        if name.endswith("*") and not t["snps"] and not t.get("children"):
            return
        i = len(names)
        names.append(name)
        parents.append(parent)
        for group in t["snps"].upper().split(", "):
            if not group:
                continue
            aliases = list(dict.fromkeys(group.split("/")))
            group = "/".join(aliases)
            if any(not re.fullmatch(r"[A-Z0-9_+-]+", a) for a in aliases):
                recurring.update(re.split(r"[.!]", a)[0] for a in aliases)
                continue
            k = len(loci)
            loci.append((i, group))
            for a in aliases:
                if a in by_alias:
                    recurring.add(a)
                by_alias[a] = k
        for child in t.get("children", []):
            visit(child, i)

    visit(json.loads((CACHE / "tree.json").read_bytes()), 0)
    assert len(set(names)) == len(names)
    # Remove every occurrence, including synonyms of the first occurrence.
    omit = {
        k for k, (_, s) in enumerate(loci) if any(a in recurring for a in s.split("/"))
    }
    assert all(
        by_alias[a] == k
        for k, (_, s) in enumerate(loci)
        if k not in omit
        for a in s.split("/")
    )
    indices = []
    rejected = {}
    stats = {}
    for build, filename, lower, upper in [
        (37, "hg19.txt", 2649520, 59034050),
        (38, "hg38.txt", 2781479, 56887903),
    ]:
        counts = Counter()
        locations, reverse = {}, {}
        ambiguous = set()
        claimed = set()
        seen = set()
        for row in (CACHE / filename).read_text().splitlines():
            chrom, alias, old, pos, _, a, d = row.split("\t")
            k = by_alias.get(alias.upper())
            pos = int(pos)
            claimed.add(pos)
            if k is not None:
                seen.add(k)
            counts["rows"] += 1
            if (
                pos <= lower
                or pos >= upper
                or not re.fullmatch("[ACGT]{2}", a + d)
                or len(a) != 1
                or a == d
            ):
                ambiguous.add(pos)
                continue
            key = (k, a, d)
            if pos in reverse and reverse[pos] != key:
                ambiguous.add(pos)
            reverse[pos] = key
            if k is None or k in omit:
                continue
            if k in locations and locations[k] != (pos, a, d):
                ambiguous.update([pos, locations[k][0]])
            locations[k] = (pos, a, d)
        safe = {k: v for k, v in locations.items() if v[0] not in ambiguous}
        assert len({v[0] for v in safe.values()}) == len(safe)
        # A filtered claim is not an empty slot for the other provider.
        rejected[build] = {
            "positions": sorted(claimed.difference(v[0] for v in safe.values())),
            "markers": sorted(loci[k][1] for k in seen - safe.keys() - omit),
        }
        indices.append(safe)
        counts["mapped"] = len(safe)
        stats[build] = dict(counts)
    # A single locus ID covers all synonyms and both builds. A build gets its
    # own ancestral/derived pair. Do not lift coordinates or fill gaps by name.
    rows = []
    for k, (node, aliases) in enumerate(loci):
        if k in omit:
            continue
        coords = []
        for table in indices:
            pos, a, d = table.get(k, (0, "", ""))
            coords.append(str(pos) + a + d)
        rows.append(f"{node}\t{aliases}\t{coords[0]}\t{coords[1]}")
    header = dict(
        version=(CACHE / "version.txt").read_text().strip(),
        names=names,
        parents=parents,
        sources=[YFULL, YLEAF],
        stats=stats,
        rejected=rejected,
        markers=len(rows),
    )
    payload = json.dumps(header, separators=(",", ":")) + "\n" + "\n".join(rows)
    out = CACHE / "panel.gz"
    out.write_bytes(gzip.compress(payload.encode(), compresslevel=6, mtime=0))
    print(
        len(names),
        "nodes,",
        len(rows),
        "SNP groups",
        stats,
        out.stat().st_size,
        "bytes",
    )


if __name__ == "__main__":
    build()
