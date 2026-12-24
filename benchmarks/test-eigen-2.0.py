"""Regression checks for the standalone paired-build timing summary."""

import csv
import io
from pathlib import Path
import runpy
import unittest


summary = runpy.run_path(str(Path(__file__).with_name("summarize-eigen-2.0.py")))
audit = runpy.run_path(str(Path(__file__).with_name("audit-eigen-2.0.py")))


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


class ThreeBuildComparison(unittest.TestCase):
    def test_size_clock_is_required_and_zero_cpu_is_still_rejected(self):
        check = audit["check_clock"]
        check("focus31", {}, "historical")
        check("prior33", {"cpu_clock": "getrusage"}, "paired")
        for row in ({}, {"cpu_clock": "proc.time"}):
            with self.assertRaisesRegex(ValueError, "clock"):
                check("focus40", row, "external")
        sample = dict(next(matched_rows()), cpu_ms=0, cpu_clock="getrusage")
        with self.assertRaisesRegex(ValueError, "Unusable time"):
            summary["verify_trial"](sample, "cpu_ms")

    def test_same_schedule_on_unseen_matrices(self):
        used = set(audit["ORIGINAL"]) | set(audit["REPLAY"])
        for group, draws in (("LEADING", (21, 22)), ("VALIDATION", (23, 24)),
                             ("FOLLOWUP", (25, 26)), ("EXTREMES", (27, 28)),
                             ("EDGE", (29, 30)), ("REAL", (31, 32))):
            panels = audit[group]
            self.assertFalse(used & set(panels))
            used.update(panels)
            self.assertEqual(len(panels), 6)
            for new, old in zip(panels, audit["REPLAY"]):
                sample, reps, cases = audit["PANELS"][new]
                self.assertEqual(sample, draws[int(old.endswith("15"))])
                self.assertEqual((reps, cases), audit["PANELS"][old][1:])
                paired = new.startswith(("main", "prior"))
                methods = [audit["schedule"](new, case, not paired) for case in cases]
                self.assertEqual(reps * sum(map(len, methods)), 216 if paired else 798)
                if paired:
                    self.assertEqual(methods[0], ["upstream", "eigencore"])

    def test_size_study_keeps_both_builds_and_every_external_setting(self):
        self.assertEqual(len(audit["SIZES"]), 24)
        for sample in range(33, 41):
            for prefix in ("main", "prior", "focus"):
                name = f"{prefix}{sample}"
                draw, reps, cases = audit["SIZES"][name]
                self.assertEqual(draw, sample)
                self.assertEqual(cases, audit["GENERAL"] + ("cov_mid", "indefinite", "lower", "decay"))
                extended = prefix == "focus"
                timed = reps * sum(len(audit["schedule"](name, case, extended)) for case in cases)
                self.assertEqual(timed, 462 if extended else 120)

    def test_reselect_after_omitting_a_round_without_readmitting_failures(self):
        def rounds(*times):
            return dict(enumerate(times, 1))
        methods = {"eigencore": rounds(10, 10, 10, 10, 10),
                   "RSpectra": rounds(11, 11, 11, 11, 11),
                   "RSpectra.wide": rounds(1, 1, 18, 18, 18),
                   "PRIMME": rounds(1, 1, 1, 1, None)}
        rows = summary["compare"]({"a": methods}, 5, sensitivity=True)
        result = next(x for x in rows if x["comparison"] == "best_any")
        self.assertEqual(result["competitor"], "RSpectra")
        self.assertTrue(result["faster_omitting_any_round"])
        self.assertAlmostEqual(result["min_omitting_round"], 0.95)
        self.assertAlmostEqual(result["max_omitting_round"], 1.1)

    def test_compare_distinct_binaries_even_at_equal_versions(self):
        check = audit["check_build"]
        builds = {}
        for name, digest in zip(("upstream", "previous", "eigencore"), "abc"):
            check(builds, name, digest * 32, "paired")
        check(builds, "eigencore", "c" * 32, "external")
        for bad in (None, "", "a" * 32, "d" * 32):
            with self.subTest(binary=bad), self.assertRaisesRegex(ValueError, "Wrong build"):
                check(builds, "eigencore", bad, "external")
        with self.assertRaisesRegex(ValueError, "same binary"):
            check({"upstream": "a" * 32}, "previous", "a" * 32, "paired")


if __name__ == "__main__":
    unittest.main()
