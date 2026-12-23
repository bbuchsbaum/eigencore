"""Regression checks for the standalone paired-build timing summary."""

import csv
import io
from pathlib import Path
import runpy
import unittest


summary = runpy.run_path(str(Path(__file__).with_name("summarize-eigen-2.0.py")))


def matched_rows():
    for rep in range(1, 5):
        for i, name in enumerate(("upstream", "eigencore")):
            yield dict(case="dense", engine=name, rep=rep, planned_reps=4, version="2.0.0",
                       first=str(i != rep % 2).upper(), binary=("a" if i else "b") * 32,
                       input_md5="c" * 32, planned_methods="upstream|eigencore",
                       profile="focus", sample_id=14, settings="standard",
                       matrix_seed=77, solve_seed=10077 + rep, n=512, k=1, count=1,
                       target="LA", general="FALSE", sides_required="right", sides_mode="right",
                       reference="LAPACK", set_error=1e-13, allowed_set_error=1e-7,
                       orthogonality=1e-13, backward=1e-12, certificate="TRUE",
                       completeness="inertia_verified", valid="TRUE", elapsed_ms=4 if i else 8)


def score(rows):
    stream = io.StringIO()
    writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
    writer.writeheader()
    writer.writerows(rows)
    stream.seek(0)
    results = summary["compare"](*summary["read_panel"](stream, "elapsed_ms", 1))
    return results[0]


class BuildComparison(unittest.TestCase):
    def setUp(self):
        self.rows = list(matched_rows())

    def test_matched_pair(self):
        result = score(self.rows)
        self.assertEqual(result["speedup"], 2)
        self.assertEqual(result["faster_rounds"], 4)

    def test_same_version_cannot_mask_identical_binaries(self):
        for row in self.rows:
            row["binary"] = "a" * 32
        with self.assertRaisesRegex(ValueError, "same binary"):
            score(self.rows)

    def test_mismatched_sides(self):
        self.rows[0]["sides_mode"] = "both"
        with self.assertRaisesRegex(ValueError, "sides"):
            score(self.rows)

    def test_failed_round_excludes_whole_build(self):
        self.rows[0].update(valid="FALSE", elapsed_ms=0.001)
        result = score(self.rows)
        self.assertIsNone(result["speedup"])
        self.assertEqual(result["disqualified"], "upstream")

    def test_missing_or_inaccurate_round_is_rejected(self):
        for bad in (self.rows[:-1], self.rows + self.rows[:1]):
            with self.assertRaises(ValueError):
                score(bad)
        for key, value in (("set_error", 1), ("certificate", "FALSE"), ("backward", 1),
                           ("orthogonality", 1), ("solve_seed", 0), ("elapsed_ms", "NaN")):
            with self.subTest(field=key), self.assertRaises(ValueError):
                score([dict(self.rows[0], **{key: value})] + self.rows[1:])


if __name__ == "__main__":
    unittest.main()
