"""One observation per physical-coordinate family and position, prior to splitting."""

import hashlib
from array import array
from bisect import bisect_left

import numpy as np


def usable(read):
    return not read.flag & 0xF04 and 30 <= read.mapping_quality < 255


def span(read):
    start, end = read.reference_start, read.reference_end
    if not read.is_paired:
        return start, end
    if (
        read.mate_is_unmapped
        or read.next_reference_id != read.reference_id
        or not read.template_length
        or not read.is_proper_pair
    ):
        return None
    left = min(start, read.next_reference_start)
    right = left + abs(read.template_length)
    return (left, right) if end <= right else None


def extract(reads, chrom, positions, accession):
    """Exclude inconsistent QNAMEs. Same outer endpoints always travel together."""
    ordered = np.argsort(positions)
    coords = (positions[ordered] - 1).tolist()
    names, bad = {}, set()
    rows = array("q")
    for r in reads.fetch(chrom):
        if (
            not usable(r)
            or not r.query_name
            or not r.query_length
            or not r.reference_end
        ):
            continue
        bounds = span(r)
        if not bounds:
            continue
        left, right = bounds
        key = (left << 32) | right
        # Only a primary sorted alignment or its mate can contribute.
        name = r.query_name.removesuffix("/1").removesuffix("/2")
        prev = names.setdefault(name, key)
        if prev != key:
            bad.update((prev, key))
        start = r.reference_start
        lo = bisect_left(coords, start)
        hi = bisect_left(coords, r.reference_end, lo)
        if hi == lo:
            continue
        seq, qs = r.query_sequence, r.query_qualities
        if not seq or qs is None:
            continue
        simple = len(r.cigartuples) == 1 and r.cigartuples[0][0] in (0, 7, 8)
        offsets = (
            None
            if simple
            else {p: q for q, p in r.get_aligned_pairs(matches_only=True)}
        )
        for j in range(lo, hi):
            pos = coords[j]
            q = pos - start if simple else offsets.get(pos)
            if q is None or not 20 <= qs[q] < 255:
                continue
            b = "ACGT".find(seq[q])
            if b >= 0:
                rows.extend((key, j, b, qs[q], r.mapping_quality))
                if len(rows) > 5 * 6_000_000:
                    raise OSError("Observation count exceeds working memory limit")
    del names
    x = np.frombuffer(rows, dtype=np.int64).reshape(-1, 5)
    if bad:
        x = x[~np.isin(x[:, 0], list(bad))]
    if not len(x):
        raise ValueError("No informative overlaps")
    # Keep one representative for concordant overlapping mates or duplicate endpoints.
    # An allele disagreement invalidates the entire family at that position.
    x = x[np.lexsort((-x[:, 4], -x[:, 3], x[:, 1], x[:, 0]))]
    idx = np.flatnonzero(np.r_[True, (x[1:, 0] != x[:-1, 0]) | (x[1:, 1] != x[:-1, 1])])
    good = np.minimum.reduceat(x[:, 2], idx) == np.maximum.reduceat(x[:, 2], idx)
    key, j, b, bq, mq = x[idx[good]].T
    site = ordered[j]
    unique, inverse = np.unique(key, return_inverse=True)
    seed = hashlib.sha256(("claderunner/beta1/" + accession).encode()).digest()
    bucket = np.fromiter(
        (
            int.from_bytes(
                hashlib.blake2b(
                    int(k).to_bytes(8, "big"), key=seed, digest_size=8
                ).digest(),
                "big",
            )
            % 100
            for k in unique
        ),
        dtype=np.uint8,
        count=len(unique),
    )
    stats = {
        "families": len(unique),
        "training": int((bucket < 20).sum()),
        "reserve": int((bucket >= 20).sum()),
        "conflicts": int((~good).sum()),
        "excluded_spans": len(bad),
        "observations": len(site),
    }
    # BAM bases are reference-oriented. For a double-stranded library the 5' C>T
    # risk on the opposite strand becomes 3' G>A after reverse complementation.
    dl = positions[site] - 1 - (key >> 32)
    dr = (key & 0xFFFFFFFF) - positions[site]
    return (site, b, bq, mq, dl, dr, bucket[inverse]), stats


def likelihoods(obs, panel, damage=0.2, decay=2.0):
    """Double-stranded end-decay sensitivity scenario, not fitted to sample labels."""
    if not 0 <= damage < 1 or decay <= 0:
        raise ValueError("Invalid damage profile")
    j, b, bq, mq, dl, dr, _ = obs
    eb, em = 10.0 ** (-bq / 10.0), 10.0 ** (-mq / 10.0)
    ct, ga = damage * np.exp(-dl / decay), damage * np.exp(-dr / decay)

    def emit(base):
        after = np.where(base == 1, 3, np.where(base == 2, 0, base))
        rate = np.where(base == 1, ct, np.where(base == 2, ga, 0.0))
        prob = (1 - rate) * (b == base) + rate * (b == after)
        return (1 - em) * ((1 - eb) * prob + (1 - prob) * eb / 3) + em * 0.25

    return np.log(emit(panel[3][j]) / emit(panel[2][j]))


def aggregate(obs, panel, mask, llr):
    """Shared 90% consensus and matched biallelic observations for every engine."""
    j, b = obs[0][mask], obs[1][mask]
    n = len(panel[0])
    anc, der = b == panel[2][j], b == panel[3][j]
    ac = np.bincount(j[anc], minlength=n)
    dc = np.bincount(j[der], minlength=n)
    total = np.bincount(j, minlength=n)
    ok = (total > 0) & (10 * np.maximum(ac, dc) >= 9 * total)
    gt = np.where(ok, np.where(dc > ac, 2, 0), 3)
    weights = np.bincount(j, weights=np.asarray(llr)[mask] * (anc | der), minlength=n)
    weights[~ok] = 0.0
    return gt, ac, dc, weights
