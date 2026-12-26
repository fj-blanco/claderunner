"""Compare both implementations on simulated evidence with fixed random seeds."""

import json
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from claderunner import reference  # noqa: E402


def cases(name):
    tree, panel, ids = reference(ROOT / "docs/claderunner.wasm", name)
    rng = np.random.default_rng(132)
    for count in (1, 3, 12, 120, 1250):
        for _ in range(8):
            sample = rng.choice(len(ids), count, replace=False)
            weight = np.zeros(len(ids))
            weight[sample] = rng.normal(0, 6, count)
            outcome = tree.place(weight)
            yield dict(
                reference="ftdna-8704" if name == "ftdna" else name,
                format="claderunner-beta2",
                sites=[[int(ids[i]), weight[i]] for i in sample],
                tip=outcome.tip,
                stable=outcome.stable,
            )


if __name__ == "__main__":
    batch = [row for name in ("ftdna", "yfull") for row in cases(name)]
    subprocess.run(
        ["node", "tests/parity.mjs"],
        cwd=ROOT,
        input=json.dumps(batch),
        text=True,
        check=True,
    )
