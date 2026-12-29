"""Regression checks for the standalone paired-build timing summary."""

import csv
import io
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory
import unittest


summary = runpy.run_path(str(Path(__file__).with_name("summarize-eigen-2.0.py")))
audit = runpy.run_path(str(Path(__file__).with_name("audit-eigen-2.0.py")))
interface = runpy.run_path(str(Path(__file__).with_name("audit-eigs-sym-2.0.py")))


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
        for panel in ("focus41", "prior42", "main43", "focus48",
                      "focus49", "main50", "prior51", "focus56",
                      "main57", "focus58", "prior59", "main66", "prior67", "focus72",
                      "focus73", "main74", "prior75", "focus82", "main83", "focus88",
                      "main89", "prior90", "focus91", "main98", "focus99", "prior104",
                      "main105", "prior110", "focus116", "main117", "prior129", "focus132",
                      "main133", "prior137", "focus144", "main145", "prior150", "focus156",
                      "main157", "prior162", "focus168"):
            check(panel, {"cpu_clock": "getrusage"}, "dense")
            with self.assertRaisesRegex(ValueError, "clock"):
                check(panel, {"cpu_clock": "proc.time"}, "dense")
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
                             ("EDGE", (29, 30)), ("REAL", (31, 32)),
                             ("DENSE_SETUP", (41, 42)), ("INTERIOR", (49, 50)),
                             ("MAGNITUDE", (57, 58)), ("VALIDATION_REPEAT", (73, 74)),
                             ("GUARDED", (89, 90))):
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
        self.assertFalse(set(audit["SIZES"]) & set(audit["DENSITY"]))
        for name, start in (("SIZES", 33), ("DENSITY", 59), ("DENSITY_REPEAT", 75),
                            ("GUARDED_DENSITY", 91)):
            self.check_sizes(audit[name], start)
        self.check_sizes(audit["LONG_SEARCH"], 133, 12)

    def check_sizes(self, panels, start, draws=8):
        self.assertEqual(len(panels), 3 * draws)
        for sample in range(start, start + draws):
            for prefix in ("main", "prior", "focus"):
                name = f"{prefix}{sample}"
                draw, reps, cases = panels[name]
                self.assertEqual(draw, sample)
                self.assertEqual(cases, audit["GENERAL"] + ("cov_mid", "indefinite", "lower", "decay"))
                extended = prefix == "focus"
                timed = reps * sum(len(audit["schedule"](name, case, extended)) for case in cases)
                self.assertEqual(timed, 462 if extended else 120)

    def test_density_study_validates_the_target_and_conjugate_boundary(self):
        check = audit["check_spectrum"]
        for sample, sizes, rank, sparse_side, dense_side in (
                (59, (5807, 9811, 557, 543, 798), 4, "SR", "LR"),
                (64, (11512, 19566, 1572, 1443, 1983), 10, "LR", "SR"),
                (66, (13794, 23468, 1978, 1803, 2457), 4, "LR", "SR"),
                (75, (5807, 9811, 557, 543, 798), 4, "SR", "LR"),
                (82, (13794, 23468, 1978, 1803, 2457), 4, "LR", "SR"),
                (91, (5807, 9811, 557, 543, 798), 4, "SR", "LR"),
                (95, (10371, 17615, 1369, 1263, 1746), 11, "SR", "LR"),
                (98, (13794, 23468, 1978, 1803, 2457), 4, "LR", "SR"),
                (133, (5549, 9901, 597, 545, 2048), 4, "SR", "LR"),
                (137, (8833, 15593, 1033, 1053, 2637), 11, "SR", "LR"),
                (144, (14580, 25554, 1796, 1942, 3959), 4, "LR", "SR"),
                (145, (5849, 9389, 512, 559, 557), 4, "SR", "LR"),
                (151, (10811, 18527, 1025, 1448, 2017), 10, "SR", "LR"),
                (152, (11638, 20050, 1211, 1449, 2197), 11, "LR", "SR"),
                (156, (14946, 26142, 2003, 2048, 4001), 4, "LR", "SR"),
                (157, (5849, 9389, 512, 559, 557), 4, "SR", "LR"),
                (164, (11638, 20050, 1211, 1449, 2197), 11, "LR", "SR"),
                (168, (14946, 26142, 2003, 2048, 4001), 4, "LR", "SR")):
            name = f"focus{sample}"
            a, b, sp, de, sym = sizes
            ns = (a, b, sp, sp, de, de, sym, sym, sym, sym)
            ranks = (4, 6) + (rank,) * 4 + (1,) * 4
            targets = ("LM", "LM", "LM", sparse_side, "LM", dense_side, "LA", "LM", "SA", "LA")
            for pos, (n, k, target) in enumerate(zip(ns, ranks, targets), 1):
                row = dict(n=str(n), k=str(k), target=target, general="TRUE" if pos <= 6 else "FALSE")
                if any(name in audit[g] for g in ("LONG_SEARCH", "INTEGRATED", "REPLICATION")):
                    row["reference"] = "analytic" if pos in (1, 2, 10) else "LAPACK"
                    with self.assertRaisesRegex(ValueError, "reference"):
                        check(name, sample, pos, dict(row, reference="unverified"), name)
                check(name, sample, pos, row, name)
                allowed_extra = 3 <= pos <= 6
                if allowed_extra:
                    check(name, sample, pos, dict(row, k=str(k + 1)), name)
                bad_rank = str(k + 2 if allowed_extra else k + 1)
                for col, value in (("target", "SM"), ("n", "0"), ("k", bad_rank),
                                   ("general", "FALSE" if pos <= 6 else "TRUE")):
                    with self.assertRaisesRegex(ValueError, "density"):
                        check(name, sample, pos, dict(row, **{col: value}), name)

    def test_integrated_order_schedules_and_sparse_reference(self):
        check = audit["check_spectrum"]
        self.assertEqual(len(audit["INTEGRATED"]), 36)
        self.assertEqual(len(audit["REPLICATION"]), 36)
        self.assertFalse(set(audit["REPLICATION"]) & set(audit["INTEGRATED"]))
        panels = {**audit["INTEGRATED"], **audit["REPLICATION"]}
        a = (20, 24, 32, 24, 32, 20, 32, 20, 24, 20, 24, 32)
        b = (60, 48, 40, 48, 40, 60, 40, 60, 48, 60, 48, 40)
        for name, (sample, reps, cases) in panels.items():
            self.assertEqual(cases, audit["SIZE_CASES"] + ("rank_a", "rank_b"))
            self.assertEqual(audit["PANELS"][name], (sample, reps, cases))
            j = (sample - 145) % 12
            extended = name.startswith("focus")
            timed = reps * sum(len(audit["schedule"](name, case, extended)) for case in cases)
            self.assertEqual(timed, 546 if extended else 144)
            for pos, n, k, target in (
                    (11, 9997 + 541*j, a[j], ("LA", "SA", "LM")[j % 3]),
                    (12, 19681 + 1399*j, b[j], ("LM", "LA", "SA")[j % 3])):
                row = dict(n=str(n), k=str(k), target=target, general="FALSE",
                           reference="oversampled consensus")
                check(name, sample, pos, row, name)
                for col, value in (("k", str(k + 1)), ("n", "0"), ("target", "SM"),
                                   ("general", "TRUE"), ("reference", "single solver")):
                    with self.assertRaisesRegex(ValueError, "higher-rank"):
                        check(name, sample, pos, dict(row, **{col: value}), name)

    def test_replication_repeats_design_with_distinct_draws(self):
        for name, (sample, reps, cases) in audit["REPLICATION"].items():
            self.assertIn(sample, range(157, 169))
            old = name.replace(str(sample), str(sample - 12))
            self.assertEqual(audit["INTEGRATED"][old], (sample - 12, reps, cases))
            for case in cases:
                extended = name.startswith("focus")
                self.assertEqual(audit["schedule"](old, case, extended),
                                 audit["schedule"](name, case, extended))

    def test_dense_count_studies_keep_sizes_references_and_rotations(self):
        self.assertEqual(len(audit["SHORT_DENSE"]), 18)
        self.assertEqual(len(audit["COUNT_RANGE"]), 36)
        self.assertEqual(len(audit["SEARCH_RANGE"]), 48)
        check = audit["check_spectrum"]
        count = (512, 661, 767, 823, 1024, 1281, 1536, 1939, 2048, 2431, 2767, 3072)
        sizes = (512, 559, 613, 671, 719, 767) + count * 2 + (3271, 3452, 3453, 4096)
        for sample, n in enumerate(sizes, 99):
            for prefix in ("main", "prior", "focus"):
                panel = f"{prefix}{sample}"
                study = "SHORT_DENSE" if sample <= 104 else "COUNT_RANGE" if sample <= 116 else "SEARCH_RANGE"
                self.assertIn(panel, audit[study])
                draw, reps, cases = audit["PANELS"][panel]
                self.assertEqual(draw, sample)
                self.assertEqual(cases, ("cov_mid", "indefinite", "lower", "decay"))
                external = prefix == "focus"
                timed = reps * sum(len(audit["schedule"](panel, c, external)) for c in cases)
                self.assertEqual(timed, 168 if external else 48)
                for pos, target in enumerate(("LA", "LM", "SA", "LA"), 1):
                    row = dict(n=str(n), k="1", target=target, general="FALSE",
                               reference="analytic" if pos == 4 else "LAPACK")
                    check(panel, draw, pos, row, panel)
                    for field, bad in (("n", "0"), ("k", "2"), ("target", "SM"),
                                       ("general", "TRUE"), ("reference", "unverified")):
                        with self.assertRaisesRegex(ValueError, "dense count"):
                            check(panel, draw, pos, dict(row, **{field: bad}), panel)

    def test_decay_study_keeps_every_exponent_and_external_setting(self):
        self.assertEqual(len(audit["DECAY"]), 18)
        for sample in range(43, 49):
            for prefix in ("main", "prior", "focus"):
                name = f"{prefix}{sample}"
                draw, reps, cases = audit["DECAY"][name]
                self.assertEqual(draw, sample)
                self.assertEqual(cases, ("power085", "power115", "power165"))
                external = prefix == "focus"
                timed = reps * sum(len(audit["schedule"](name, case, external)) for case in cases)
                self.assertEqual(timed, 126 if external else 36)

    def test_dense_blocks_balance_targets_and_keep_all_settings(self):
        panels = audit["DENSE_BLOCKS"]
        self.assertEqual(len(panels), 18)
        sizes = (593, 863, 1163, 1511, 1907, 2371)
        series = (("LM", 1), ("LR", 6), ("SR", 1), ("LM", 6), ("LR", 1), ("SR", 6))
        for sample, n in enumerate(sizes, 83):
            for prefix in ("main", "prior", "focus"):
                name = f"{prefix}{sample}"
                draw, reps, cases = panels[name]
                self.assertEqual(draw, sample)
                self.assertEqual(cases, ("band_real", "band_pair", "full_real",
                                         "full_pair", "perm_real", "perm_pair"))
                for pos, case in enumerate(cases, 1):
                    methods = audit["schedule"](name, case, prefix == "focus")
                    self.assertNotIn("PRIMME", methods)
                    self.assertEqual(reps * len(methods), 49 if prefix == "focus" else 12)
                    target, k = series[pos - 1]
                    row = dict(n=str(n), k=str(k), target=target, general="TRUE",
                               reference="known diagonal blocks")
                    audit["check_spectrum"](name, sample, pos, row, name)
                    for field, value in (("n", "590"), ("k", "2"), ("target", "SM"),
                                         ("general", "FALSE"), ("reference", "LAPACK")):
                        with self.assertRaisesRegex(ValueError, "triangular"):
                            audit["check_spectrum"](name, sample, pos,
                                                    dict(row, **{field: value}), name)
            series = series[1:] + series[:1]

    def test_concentrated_spectra_are_separate_and_keep_target_and_size(self):
        self.assertFalse(set(audit["CONCENTRATED"]) & set(audit["POWER_REPEAT"]))
        self.check_power(audit["CONCENTRATED"], 51, (893, 1195, 1537, 1879, 2221, 2581))
        self.check_power(audit["POWER_REPEAT"], 67, (811, 1117, 1439, 1771, 2101, 2491))

    def check_power(self, panels, start, sizes):
        self.assertEqual(len(panels), 18)
        self.assertFalse(set(panels) & set(audit["DECAY"]))
        cases = ("power066", "power073", "power079", "power085", "power099", "mixed076")
        for j, n in enumerate(sizes):
            for prefix in ("main", "prior", "focus"):
                name = f"{prefix}{start + j}"
                external = prefix == "focus"
                sample, reps, ids = panels[name]
                self.assertEqual((sample, ids), (start + j, cases))
                timed = reps * sum(len(audit["schedule"](name, case, external)) for case in cases)
                self.assertEqual(timed, 252 if external else 72)
                targets = (("LA", "SA", "LM"), ("SA", "LM", "LA"), ("LM", "LA", "SA"))
                for pos, target in enumerate(targets[j % 3] * 2, 1):
                    row = dict(n=str(n), k="1", target=target, general="FALSE")
                    audit["check_spectrum"](name, sample, pos, row, name)
                    for col, value in (("target", "LR"), ("n", "0"), ("k", "2"), ("general", "TRUE")):
                        with self.assertRaisesRegex(ValueError, "spectrum"):
                            audit["check_spectrum"](name, sample, pos, dict(row, **{col: value}), name)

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


class InterfaceComparison(unittest.TestCase):
    def test_all_orders_layouts_and_certificates_are_required(self):
        with TemporaryDirectory() as directory:
            inputs = Path(directory)
            rows = []
            base = next(matched_rows())
            for pos, case in enumerate(audit["DENSE"], 7):
                path = inputs / f"draw-41-{case}.rds"
                path.write_text(case)
                seed = 3718219 + 10000019 * 41 + 71 * pos
                for j, layout in enumerate(("full", "lower", "upper")):
                    for rep, order in enumerate(("012", "120", "201", "210", "021", "102"), 1):
                        for index in order:
                            rows.append(dict(base, case=case, layout=layout, rep=rep,
                                             engine=interface["methods"][int(index)], binary=index * 32,
                                             input_md5=audit["fingerprint"](path), sample_id=41,
                                             k="1", count="1", planned_reps="6", matrix_seed=seed,
                                             solve_seed=seed + 10000 + rep, cpu_clock="getrusage",
                                             requested_tol=1e-8, cpu_ms=1, triangle_hash=str(j) * 32))

            def verify(trials):
                return list(interface["verify"](trials, inputs, 41, {}, {}))

            self.assertEqual(len(verify(rows)), 72)
            for bad in (rows[:-1], rows + rows[:1], [rows[1], rows[0]] + rows[2:]):
                with self.assertRaises(ValueError):
                    verify(bad)
            for key, value in (("binary", "1" * 32), ("triangle_hash", "9" * 32),
                               ("certificate", "FALSE"), ("input_md5", ""), ("set_error", 1)):
                with self.subTest(key=key), self.assertRaises(ValueError):
                    verify([dict(rows[0], **{key: value})] + rows[1:])
            # A failed competitor stays in the audit but earns no speed ratio.
            result = verify(rows[:2] + [dict(rows[2], valid="FALSE")] + rows[3:])
            self.assertIsNone(result[1]["speedup"])


if __name__ == "__main__":
    unittest.main()
