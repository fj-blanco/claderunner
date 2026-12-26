"""Round-trip a synthetic sample. No downloaded or donated genotypes."""

import tempfile
import unittest
from pathlib import Path

import pysam

from claderunner import analyze


def example(path):
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "Y", "LN": 59373566}],
    }
    with pysam.AlignmentFile(path, "wb", header=header) as out:
        for i, (pos, base) in enumerate(
            [
                (2887824, "A"),
                (6753511, "A"),
                (8502236, "A"),
                (15026424, "C"),
                (15581983, "G"),
                (16492547, "T"),
                (21380200, "A"),
                (22157311, "A"),
                (22739367, "C"),
            ]
        ):
            # Only the central base is callable. Flanks cannot contribute other SNPs.
            read = pysam.AlignedSegment()
            read.query_name = f"synthetic{i}"
            read.reference_id = 0
            read.reference_start = pos - 31
            read.mapping_quality = 60
            read.cigarstring = "61M"
            read.query_sequence = "N" * 30 + base + "N" * 30
            read.query_qualities = [40] * 61
            out.write(read)
    pysam.index(str(path))


class ReaderTest(unittest.TestCase):
    def test_round_trip(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "example.bam"
            example(path)
            with pysam.AlignmentFile(path, "rb") as bam:
                report = analyze(bam)
            self.assertEqual(report["tip"], "R-DF27")
            self.assertEqual(report["model"], "H")
            self.assertEqual(report["format"], "claderunner-beta2")
            self.assertEqual(report["families"], 9)
            self.assertEqual(len(report["sites"]), 9)
            self.assertNotIn("synthetic", str(report))
