"""Join marker identities at build time. Branches never enter this join."""

import gzip
import hashlib
import json
from collections import Counter

BUILDS = (37, 38)
DIGEST = {
    37: "acb5a25c2f7bd887fd291d7aae21df0151c62ca15bfd64395ac506681f2256de",
    38: "09cfa7f8323762334801450fff74b893664dc4d3c89ccb4854d704ec779a8787",
}


def reference_y(directory, build):
    with gzip.open(directory / f"chrY.{build}.fa.gz", "rt") as f:
        next(f)
        seq = "".join(f.read().split()).upper()
    if hashlib.sha256(seq.encode("ascii")).hexdigest() != DIGEST[build]:
        raise ValueError(f"Unexpected chromosome Y sequence for GRCh{build}")
    return seq


class Panel:
    def __init__(self, markers, rejected):
        self.markers = markers  # label -> (GRCh37, GRCh38), encoded as position + ancestral + derived
        self.blocked = set()
        self.occupied = []
        self.aliases = {}
        self.additions = {}
        for build in BUILDS:
            self.blocked.update(rejected[str(build)]["markers"])
            self.occupied.append(set(rejected[str(build)]["positions"]))
        for label, coords in markers.items():
            for alias in label.split("/"):
                if alias in self.aliases:
                    raise ValueError(f"Non-unique alias in input panel: {alias}")
                self.aliases[alias] = label
            for i, coord in enumerate(coords):
                if coord != "0":
                    pos = int(coord[:-2])
                    if pos in self.occupied[i]:
                        raise ValueError(f"Non-unique position on GRCh{BUILDS[i]}: {pos}")
                    self.occupied[i].add(pos)

    @classmethod
    def read(cls, path):
        with gzip.open(path, "rt") as f:
            header = json.loads(next(f))
            markers = {}
            for line in f:
                _, label, a, b = line.rstrip().split("\t")
                markers[label] = (a, b)
        if len(markers) != header["markers"] or "rejected" not in header:
            raise ValueError(f"Rebuild {path} with the current panel builder")
        return cls(markers, header["rejected"])

    def matches(self, label):
        return {self.aliases[a] for a in label.split("/") if a in self.aliases}


def reconcile(ftdna, yfull, sequences):
    """Only add a missing coordinate from a reciprocal, unambiguous alias match."""
    stats = Counter()
    for y, yc in yfull.markers.items():
        matches = ftdna.matches(y)
        if not matches:
            continue
        if len(matches) != 1:
            stats["ambiguous"] += 1
            continue
        f = next(iter(matches))
        if yfull.matches(f) != {y}:
            stats["ambiguous"] += 1
            continue
        if f in ftdna.blocked or y in yfull.blocked:
            stats["filtered"] += 1
            continue
        fc = ftdna.markers[f]
        # Any disagreement vetoes the whole match, including the other build.
        if len({c[-2:] for c in fc + yc if c != "0"}) != 1 or any(
            a != b and "0" not in (a, b) for a, b in zip(fc, yc)
        ):
            stats["conflict"] += 1
            continue
        for i, (a, b) in enumerate(zip(fc, yc)):
            if a == b:
                continue
            if b == "0":
                target, label, donor, coord, key = yfull, y, f, a, "yfull"
            else:
                target, label, donor, coord, key = ftdna, f, y, b, "ftdna"
            pos = int(coord[:-2])
            if pos in target.occupied[i]:
                stats["occupied"] += 1
                continue
            if sequences[BUILDS[i]][pos - 1] not in coord[-2:]:
                stats["reference_mismatch"] += 1
                continue
            # The input maps are injective. Never use an addition as a donor.
            target.additions[label, i] = (coord, donor)
            stats[f"{key}_{BUILDS[i]}"] += 1
    return dict(stats)
