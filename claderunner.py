"""Sample-specific residual C>T / G>A noise. Indexed single-person BAM."""

import argparse
import json
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np

from fragments import aggregate, extract, likelihoods
from placement import Tree


@dataclass(frozen=True)
class Calibration:
    floor: float = 0.0
    controls: int = 0
    events: int = 0
    expected_without_floor: float = 0.0


def parameters(obs):
    """P(observed base) = background + contrast * P(base after damage)."""
    _, _, bq, mq, dl, dr, _ = obs
    eb, em = 10.0 ** (-bq / 10.0), 10.0 ** (-mq / 10.0)
    return (
        (1 - em) * eb / 3 + em / 4,
        (1 - em) * (1 - 4 * eb / 3),
        0.2 * np.exp(-dl / 2),
        0.2 * np.exp(-dr / 2),
    )


def calibrate(tree, panel, obs, stable):
    if stable is None:
        return Calibration()
    anchor = tree.index[stable]
    _, nodes, a, d = panel[:, obs[0]]
    disjoint = (tree.end[nodes] <= anchor) | (nodes >= tree.end[anchor])
    # At a C/G transversion the damage product cannot be either tree allele.
    product = np.where(a == 1, 3, 0)
    use = disjoint & ((a == 1) | (a == 2)) & (d != product)
    if not use.any():
        return Calibration()
    y = obs[1][use] == product[use]
    eps, c, ct, ga = parameters(tuple(v[use] for v in obs))
    rate = np.where(a[use] == 1, ct, ga)
    base = eps + c * rate
    inc = c * (1 - rate)

    def slope(f):
        p = base + f * inc
        return np.sum(inc * (y - p) / (p * (1 - p)))

    # Concave Bernoulli log likelihood. Only evaluate the open upper endpoint by limit.
    lo, hi = 0.0, 1.0
    if slope(0) > 0:
        for _ in range(40):
            mid = (lo + hi) / 2
            if slope(mid) > 0:
                lo = mid
            else:
                hi = mid
    return Calibration(lo, len(y), int(y.sum()), float(base.sum()))


def calibrated_llr(obs, panel, floor):
    if not 0 <= floor < 1:
        raise ValueError("Invalid residual probability")
    eps, c, ct, ga = parameters(obs)
    b = obs[1]

    def emit(allele):
        product = np.where(allele == 1, 3, np.where(allele == 2, 0, allele))
        d = np.where(allele == 1, ct, np.where(allele == 2, ga, 0.0))
        rate = d + (1 - d) * floor
        return eps + c * ((1 - rate) * (b == allele) + rate * (b == product))

    return np.log(emit(panel[3, obs[0]]) / emit(panel[2, obs[0]]))


def predict(tree, panel, obs, percent=100):
    """Only observations below the split reach either placement or the fit."""
    if not 1 <= percent <= 100:
        raise ValueError("Expected 1..100 percent")
    train = obs[-1] < percent
    z = tuple(v[train] for v in obs)
    all_train = np.ones(len(z[0]), dtype=bool)

    raw = aggregate(z, panel, all_train, likelihoods(z, panel))[-1]
    anchor = tree.calibration_anchor(raw)
    fit = calibrate(tree, panel, z, anchor.stable)
    before = tree.place(raw)
    if not fit.floor:
        return before, before, fit
    corrected = calibrated_llr(z, panel, fit.floor)
    after = tree.place(aggregate(z, panel, all_train, corrected)[-1])
    return after, before, fit


def reference(path, tree_name):
    """Read the selected binary columns from the same module the browser uses."""
    import zlib

    key = {"ftdna": "ftdna-8704", "yfull": "yfull"}[tree_name]
    with path.open("rb") as f:

        def size():
            result = 0
            for shift in range(0, 35, 7):
                b = f.read(1)
                if not b:
                    break
                result |= (b[0] & 127) << shift
                if b[0] < 128:
                    return result
            raise ValueError("Invalid WebAssembly section")

        if f.read(8) != b"\0asm\x01\0\0\0":
            raise ValueError("Invalid WebAssembly header")
        while tag := f.read(1):
            length = size()
            stop = f.tell() + length
            if tag == b"\0" and f.read(size()).decode() == key:
                raw = zlib.decompress(f.read(stop - f.tell()))
                break
            f.seek(stop)
        else:
            raise ValueError("Reference not found")
    n, k = map(int, np.frombuffer(raw, "<u4", 2))
    parents = np.frombuffer(raw, "<u4", n, 8).astype(int)
    nodes = np.frombuffer(raw, "<u4", k, 8 + 4 * n)
    coords = np.frombuffer(raw, "<u4", k, 8 + 4 * (n + k))
    names = raw[8 + 4 * (n + 3 * k) :].split(b"\n", n)
    ids = np.flatnonzero(coords)
    data = coords[ids]
    panel = np.array([data >> 4, nodes[ids], (data >> 2) & 3, data & 3], dtype=np.int32)
    if len(np.unique(panel[0])) != len(ids):
        raise ValueError("Ambiguous positions")
    tree = Tree([v.decode("ascii") for v in names[:n]], parents, panel[1])
    return tree, panel, ids


def analyze(reads, reserve=False, tree_name="ftdna"):
    names = [s for s in reads.references if s in ("Y", "chrY")]
    if len(names) != 1 or reads.get_reference_length(names[0]) != 59373566:
        raise ValueError("Expected one GRCh37 Y contig")
    if len({r.get("SM") for r in reads.header.to_dict().get("RG", [])}) > 1:
        raise ValueError("Use one individual per BAM")
    tree, panel, ids = reference(
        Path(__file__).parent / "docs" / "claderunner.wasm", tree_name
    )
    obs, stats = extract(reads, names[0], panel[0], "Y")
    level = 20 if reserve else 100
    call, initial, fit = predict(tree, panel, obs, level)
    mask = obs[-1] < level
    w = calibrated_llr(obs, panel, fit.floor) if fit.floor else likelihoods(obs, panel)
    weights = aggregate(obs, panel, mask, w)[-1]
    result = dict(
        format="claderunner-beta2",
        model="H",
        reference="ftdna-8704" if tree_name == "ftdna" else "yfull",
        **asdict(call),
        calibration=asdict(fit),
        percent=level,
        families=stats["families"],
        sites=[[int(ids[j]), float(weights[j])] for j in np.unique(obs[0][mask])],
    )
    if reserve:
        held = aggregate(obs, panel, ~mask, likelihoods(obs, panel))[-1]
        result["reserve"] = tree.verify(call.tip, held)
    return result


def main():
    import pysam

    p = argparse.ArgumentParser(description="CladeRunner · Beta 2")
    p.add_argument("bam", type=Path, help="Indexed GRCh37 BAM, one individual")
    p.add_argument(
        "--reserve",
        action="store_true",
        help="Place with 20%% of families and check the last branch with the rest",
    )
    p.add_argument("--tree", choices=("ftdna", "yfull"), default="ftdna")
    args = p.parse_args()
    with pysam.AlignmentFile(args.bam, "rb") as reads:
        if not reads.has_index():
            p.error("Index the BAM before running CladeRunner")
        result = analyze(reads, args.reserve, args.tree)
    print(json.dumps(result, allow_nan=False, separators=(",", ":")))


if __name__ == "__main__":
    main()
