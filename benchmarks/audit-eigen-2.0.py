"""Verify all panels from run-eigen-2.0.sh and export the per-problem results."""

import argparse
import csv
import hashlib
import runpy
from functools import lru_cache
from pathlib import Path


summary = runpy.run_path(str(Path(__file__).with_name("summarize-eigen-2.0.py")))
require = summary["require"]
GENERAL = ("directed4", "directed6", "sparse_mod", "sparse_real", "dense_mod", "dense_real")
DENSE = ("cov_small", "cov_mid", "cov_large", "indefinite", "lower", "decay")
RANK = ("rank20", "rank24", "rank32", "rank40", "rank48", "rank60")
FOCUS = GENERAL + DENSE + RANK
APPS = ("county_walk", "KNexPCA", "KNex", "USCounties", "wrld_1deg")
BIG_GENERAL = ("sparse8192", "sparse16384", "sparse32768")
TRANSITION = tuple(f"rank{k}{target}" for target in ("LA", "SA", "LM") for k in (6, 8, 10, 12))
# Each entry fixes the saved sample, number of timed rounds and case order.
ORIGINAL = {
    "main9": (9, 6, FOCUS),
    "focus9": (9, 7, FOCUS),
    "focus10": (10, 7, FOCUS),
    "main10": (10, 6, FOCUS),
    "main14": (14, 6, FOCUS),
    "focus14": (14, 7, FOCUS),
    "focus15": (15, 7, FOCUS),
    "main15": (15, 6, FOCUS),
    "main-transition": (18, 6, TRANSITION),
    "transition": (18, 7, TRANSITION),
    "both": (9, 5, GENERAL),
    "applications": (0, 5, APPS),
    "main-applications": (0, 6, APPS),
    "walk-both": (0, 5, ("county_walk",)),
    "higher": (6, 3, ("rank72", "rank84", "rank100")),
    "stress": (0, 5, ("stress",)),
    "openblas": (9, 3, FOCUS),
    "reference": (9, 3, GENERAL[2:] + ("cov_small", "rank20", "rank32")),
    "large": (11, 5, BIG_GENERAL + ("cov4096", "indefinite5120", "cov6144")),
    "window": (11, 5, BIG_GENERAL),
}


def comparison_panels(draws, cases=FOCUS):
    return {f"{prefix}{sample}": (sample, reps, cases)
            for sample in draws for prefix, reps in (("main", 6), ("prior", 6), ("focus", 7))}


EXTREMES = comparison_panels((27, 28))
EDGE = comparison_panels((29, 30))
REAL = comparison_panels((31, 32))
DENSE_SETUP = comparison_panels((41, 42))
DECAY = comparison_panels(range(43, 49), ("power085", "power115", "power165"))
INTERIOR = comparison_panels((49, 50))
POWER_CASES = ("power066", "power073", "power079", "power085", "power099", "mixed076")
SIZE_CASES = GENERAL + ("cov_mid", "indefinite", "lower", "decay")
CONCENTRATED = comparison_panels(range(51, 57), POWER_CASES)
SIZES = comparison_panels(range(33, 41), SIZE_CASES)
MAGNITUDE = comparison_panels((57, 58))
DENSITY = comparison_panels(range(59, 67), SIZE_CASES)
POWER_REPEAT = comparison_panels(range(67, 73), POWER_CASES)
DENSE_BLOCK_CASES = ("band_real", "band_pair", "full_real", "full_pair", "perm_real", "perm_pair")
VALIDATION_REPEAT = comparison_panels((73, 74))
DENSITY_REPEAT = comparison_panels(range(75, 83), SIZE_CASES)
DENSE_BLOCKS = comparison_panels(range(83, 89), DENSE_BLOCK_CASES)
GUARDED = comparison_panels((89, 90))
GUARDED_DENSITY = comparison_panels(range(91, 99), SIZE_CASES)
COUNT_CASES = ("cov_mid", "indefinite", "lower", "decay")
SHORT_DENSE = comparison_panels(range(99, 105), COUNT_CASES)
COUNT_RANGE = comparison_panels(range(105, 117), COUNT_CASES)
SEARCH_RANGE = comparison_panels(range(117, 133), COUNT_CASES)
LONG_SEARCH = comparison_panels(range(133, 145), SIZE_CASES)
INTEGRATED_CASES = SIZE_CASES + ("rank_a", "rank_b")
INTEGRATED = comparison_panels(range(145, 157), INTEGRATED_CASES)
REPLICATION = comparison_panels(range(157, 169), INTEGRATED_CASES)
FOLLOWUP = comparison_panels((25, 26))
VALIDATION = comparison_panels((23, 24))
LEADING = comparison_panels((21, 22))
REPLAY = comparison_panels((14, 15))
PANELS = {**ORIGINAL, **REPLAY, **LEADING, **VALIDATION, **FOLLOWUP, **EXTREMES,
          **EDGE, **REAL, **SIZES, **DENSE_SETUP, **DECAY, **INTERIOR, **CONCENTRATED,
          **MAGNITUDE, **DENSITY, **POWER_REPEAT, **VALIDATION_REPEAT, **DENSITY_REPEAT,
          **DENSE_BLOCKS, **GUARDED, **GUARDED_DENSITY, **SHORT_DENSE, **COUNT_RANGE,
          **SEARCH_RANGE, **LONG_SEARCH, **INTEGRATED, **REPLICATION}


@lru_cache(maxsize=None)
def fingerprint(path):
    # Match R's tools::md5sum on the bytes saved before either build ran.
    digest = hashlib.md5()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def schedule(panel, case, extended):
    if panel.startswith(("main", "prior")):
        return ["upstream", "eigencore"]
    if panel == "window":
        return ["eigencore", "RSpectra.plus4", "RSpectra.plus8", "RSpectra.plus12"]
    methods = ["eigencore", "RSpectra"]
    general = case in GENERAL + DENSE_BLOCK_CASES + BIG_GENERAL + ("county_walk", "stress")
    if not general:
        methods.append("PRIMME")
    methods.append("RSpectra.wide")
    if extended:
        methods += ["RSpectra.narrow", "RSpectra.mid"]
        if general:
            methods += ["RSpectra.tight", "RSpectra.tight.wide"]
    if case in ("USCounties", "wrld_1deg"):
        methods += ["PRIMME.block", "PRIMME.block.shift"]
    if case in ("USCounties", "wrld_1deg", "county_walk"):
        methods += ["RSpectra.shift", "RSpectra.shift.wide"]
        if case != "county_walk":
            methods += ["RSpectra.shift.224", "RSpectra.shift.36", "RSpectra.shift.48"]
    return methods


def check_build(builds, key, binary, label):
    require(binary and len(binary) == 32 and all(c in "0123456789abcdef" for c in binary)
            and builds.setdefault(key, binary) == binary, f"Wrong build for {label}")
    require(len(set(builds.values())) == len(builds), "Two builds use the same binary")


def check_clock(panel, row, label):
    if PANELS[panel][0] >= 33:
        require(row.get("cpu_clock") == "getrusage", f"Wrong process clock for {label}")
    else:
        # Earlier comparison files predate the explicit clock field.
        require(row.get("cpu_clock", "proc.time") == "proc.time", f"Wrong process clock for {label}")


def check_spectrum(panel, sample, pos, row, label):
    if panel in DECAY:
        j = sample - 43
        n = (771, 1033, 1525, 1967, 2297, 2653)[j]
    elif panel in CONCENTRATED:
        j = sample - 51
        n = (893, 1195, 1537, 1879, 2221, 2581)[j]
    elif panel in POWER_REPEAT:
        j = sample - 67
        n = (811, 1117, 1439, 1771, 2101, 2491)[j]
    elif panel in DENSE_BLOCKS:
        j = sample - 83
        n = (593, 863, 1163, 1511, 1907, 2371)[j]
        offset = pos - 1 + j
        target = ("LM", "LR", "SR")[offset % 3]
        rank = "6" if offset % 2 else "1"
        require((row["n"], row["k"], row["target"], row["general"], row["reference"]) ==
                (str(n), rank, target, "TRUE", "known diagonal blocks"),
                f"Wrong dense triangular problem for {label}")
        return
    elif panel in SHORT_DENSE or panel in COUNT_RANGE or panel in SEARCH_RANGE:
        if panel in SHORT_DENSE:
            n = (512, 559, 613, 671, 719, 767)[sample - 99]
        else:
            start = 105 if panel in COUNT_RANGE else 117
            n = (512, 661, 767, 823, 1024, 1281, 1536, 1939,
                 2048, 2431, 2767, 3072, 3271, 3452, 3453, 4096)[sample - start]
        target = ("LA", "LM", "SA", "LA")[pos - 1]
        reference = "analytic" if pos == 4 else "LAPACK"
        require((row["n"], row["k"], row["target"], row["general"], row["reference"]) ==
                (str(n), "1", target, "FALSE", reference), f"Wrong dense count problem for {label}")
        return
    elif any(panel in study for study in (DENSITY, DENSITY_REPEAT, GUARDED_DENSITY, LONG_SEARCH,
                                           INTEGRATED, REPLICATION)):
        if panel in INTEGRATED or panel in REPLICATION:
            j = sample - (145 if panel in INTEGRATED else 157)
            if pos in (11, 12):
                slot = (j + j // 3) % 3
                if pos == 11:
                    n, k, target = 9997 + 541*j, (20, 24, 32)[slot], ("LA", "SA", "LM")[j % 3]
                else:
                    n, k, target = 19681 + 1399*j, (60, 48, 40)[slot], ("LM", "LA", "SA")[j % 3]
                require((row["n"], row["k"], row["target"], row["general"], row["reference"]) ==
                        (str(n), str(k), target, "FALSE", "oversampled consensus"),
                        f"Wrong higher-rank sparse problem for {label}")
                return
            k = (4, 5, 7, 8, 11, 10, 10, 11, 8, 7, 5, 4)[j]
            sp = (512, 641, 731, 883, 1007, 1024, 1025, 1211, 1411, 1561, 1847, 2003)[j]
            de = (559, 713, 793, 991, 1079, 1311, 1448, 1449, 1537, 1801, 2029, 2048)[j]
            n = (557, 701, 768, 913, 1193, 1543, 2017, 2197, 2491, 3089, 3453, 4001)[j]
            sizes = (5849 + 827*j, 9389 + 1523*j) + (sp,) * 2 + (de,) * 2 + (n,) * 4
            reference = "analytic" if pos in (1, 2, 10) else "LAPACK"
            require(row["reference"] == reference, f"Wrong integrated study reference for {label}")
        elif panel in LONG_SEARCH:
            j = sample - 133
            k = (4, 6, 7, 9, 11, 10, 10, 11, 9, 7, 6, 4)[j]
            n = (2048, 2141, 2359, 2483, 2637, 2849, 3025, 3173, 3331, 3451, 3581, 3959)[j]
            sizes = (5549 + 821*j, 9901 + 1423*j) + (597 + 109*j,) * 2 + (545 + 127*j,) * 2 + (n,) * 4
            reference = "analytic" if pos in (1, 2, 10) else "LAPACK"
            require(row["reference"] == reference, f"Wrong long search reference for {label}")
        else:
            j = sample - (91 if panel in GUARDED_DENSITY else 75 if panel in DENSITY_REPEAT else 59)
            k = (4, 7, 10, 11, 11, 10, 7, 4)[j]
            sizes = (5807 + 1141*j, 9811 + 1951*j, 557 + 203*j, 557 + 203*j,
                     543 + 180*j, 543 + 180*j) + (798 + 237*j,) * 4
        targets = ("LM", "LM", "LM", "LR" if j % 2 else "SR", "LM",
                   "SR" if j % 2 else "LR", "LA", "LM", "SA", "LA")
        # A general search may keep one extra root for a conjugate pair.
        ranks = ((4,), (6,)) + ((k, k + 1),) * 4 + ((1,),) * 4
        require(row["n"] == str(sizes[pos - 1]) and int(row["k"]) in ranks[pos - 1]
                and row["target"] == targets[pos - 1]
                and row["general"] == ("TRUE" if pos <= 6 else "FALSE"),
                f"Wrong density study problem for {label}")
        return
    else:
        return
    target = ("LA", "SA", "LM")[(pos - 1 + j) % 3]
    require((row["n"], row["k"], row["target"], row["general"]) ==
            (str(n), "1", target, "FALSE"), f"Wrong spectrum for {label}")


def check_schedule(panel, rows, inputs, builds, versions, identities, three_builds=False):
    sample, reps, cases = PANELS[panel]
    paired = panel.startswith(("main", "prior"))
    extended = not paired and panel not in ("openblas", "reference", "stress")
    settings = "window" if panel == "window" else "extended" if extended else "standard"
    sides = "both" if panel.endswith("both") else "right"
    profile = "focus" if sample else "tuning" if panel == "stress" else "applications"
    cursor = 0
    for pos, case in enumerate(cases, 1):
        methods = schedule(panel, case, extended)
        if profile != "tuning":
            prefix = f"draw-{sample}" if sample else "applications"
            expected_hash = fingerprint(inputs / f"{prefix}-{case}.rds")
        for rep in range(1, reps + 1):
            offset = (rep + pos) % 2 if paired else rep % len(methods)
            for i, name in enumerate(methods[offset:] + methods[:offset]):
                label = f"{panel} {case} {name} round {rep}"
                require(cursor < len(rows), f"Missing {label}")
                r = rows[cursor]
                cursor += 1
                check_clock(panel, r, label)
                require((r["case"], r["engine"], int(r["rep"]), int(r["planned_reps"])) ==
                        (case, name, rep, reps), f"Unexpected order or count at {label}")
                require(r["profile"] == profile and int(r["sample_id"]) == sample and
                        r["settings"] == settings and
                        r["sides_required"] == sides == r["sides_mode"], f"Wrong setup for {label}")
                require(float(r["requested_tol"]) ==
                        (1e-10 if name.startswith("RSpectra.tight") else 1e-8),
                        f"Wrong tolerance for {label}")
                check_spectrum(panel, sample, pos, r, label)
                previous = panel.startswith("prior") and name == "upstream"
                package = "previous" if previous else name.split(".")[0]
                require(versions.setdefault(package, r["version"]) == r["version"],
                        f"Mixed package versions for {label}")
                if paired:
                    check_build(builds, package, r["binary"], label)
                    require(r["first"] == ("TRUE" if i == 0 else "FALSE"), f"Wrong order for {label}")
                elif three_builds:
                    check_build(builds, "eigencore", r.get("candidate_binary"), label)
                if three_builds:
                    require(int(r["matrix_seed"]) == 3718219 + 10000019 * sample + 71 * pos,
                            f"Wrong matrix seed for {label}")
                if profile != "tuning":
                    require(r["input_md5"] == expected_hash, f"Wrong file for {label}")
                problem = tuple(r[k] for k in ("matrix_seed", "n", "k", "target", "general",
                                               "reference", "allowed_set_error"))
                require(identities.setdefault((sample, case), problem) == problem,
                        f"Problem changed across panels for {label}")
    require(cursor == len(rows), f"Extra solves in {panel}")


def verify_panel(panel, root, inputs, builds, versions, identities, three_builds=False):
    with (root / f"{panel}.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
        check_schedule(panel, rows, inputs, builds, versions, identities, three_builds)
        first = {r["case"]: r for r in rows}
        for metric in ("elapsed_ms", "cpu_ms"):
            stream.seek(0)
            data, reps = summary["read_panel"](stream, metric, len(first))
            recomputed = summary["compare"](data, reps)
            table = root / f"{panel}-{metric}.csv"
            with table.open(newline="") as saved:
                actual = list(csv.DictReader(saved))
            require(actual == [dict(metric=metric, **{k: "" if v is None else str(v)
                                                     for k, v in x.items()}) for x in recomputed],
                    f"Summary disagrees with trials in {table}")
            if metric == "elapsed_ms":
                if three_builds:
                    recomputed = summary["compare"](data, reps, sensitivity=True)
                for x in recomputed:
                    r = first[x["case"]]
                    if ((x["comparison"] == "best_PRIMME" and r["general"] == "TRUE") or
                            (panel == "window" and x["comparison"] == "RSpectra")):
                        continue
                    if panel.startswith("prior"):
                        # The paired driver calls either baseline 'upstream' in the raw file.
                        x["comparison"] = "previous"
                        if x["competitor"]:
                            x["competitor"] = "previous"
                        if x["disqualified"]:
                            x["disqualified"] = x["disqualified"].replace("upstream", "previous")
                    yield dict(panel=panel, n=r["n"], k=r["k"], target=r["target"], **x)
    print(f"{panel}: {len(rows)} timed solves checked")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("--out", type=Path, help="New CSV summarizing all elapsed-time comparisons")
    parser.add_argument("--large", action="store_true", help="Require the supplementary size study")
    parser.add_argument("--confirmation", action="store_true",
                        help="Use fresh draws 14 and 15 and require the rank 6-12 study")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--extremes", action="store_const", dest="study", const=EXTREMES,
                       help="Check the three builds and competitors on draws 27 and 28")
    group.add_argument("--edge", action="store_const", dest="study", const=EDGE,
                       help="Check the three builds and competitors on draws 29 and 30")
    group.add_argument("--real", action="store_const", dest="study", const=REAL,
                       help="Check the three builds and competitors on draws 31 and 32")
    group.add_argument("--setup", action="store_const", dest="study", const=DENSE_SETUP,
                       help="Check the three builds and competitors on draws 41 and 42")
    group.add_argument("--decay", action="store_const", dest="study", const=DECAY,
                       help="Check the three exponents at six dimensions on draws 43 through 48")
    group.add_argument("--interior", action="store_const", dest="study", const=INTERIOR,
                       help="Check the three builds and competitors on draws 49 and 50")
    group.add_argument("--concentrated", action="store_const", dest="study", const=CONCENTRATED,
                       help="Check five rates of decay and alternating signs on draws 51 through 56")
    group.add_argument("--magnitude", action="store_const", dest="study", const=MAGNITUDE,
                       help="Check the three builds and competitors on draws 57 and 58")
    group.add_argument("--density", action="store_const", dest="study", const=DENSITY,
                       help="Check size, rank and sparse density variation on draws 59 through 66")
    group.add_argument("--power-repeat", action="store_const", dest="study", const=POWER_REPEAT,
                       help="Check the six concentrated spectra on draws 67 through 72")
    group.add_argument("--validation-repeat", action="store_const", dest="study", const=VALIDATION_REPEAT,
                       help="Compare three builds and competitors on draws 73 and 74")
    group.add_argument("--density-repeat", action="store_const", dest="study", const=DENSITY_REPEAT,
                       help="Check independent matrices with the same sizes and densities on draws 75 through 82")
    group.add_argument("--dense-blocks", action="store_const", dest="study", const=DENSE_BLOCKS,
                       help="Check real dense triangular matrices with known roots on draws 83 through 88")
    group.add_argument("--guarded", action="store_const", dest="study", const=GUARDED,
                       help="Compare three builds and competitors on draws 89 and 90")
    group.add_argument("--guarded-density", action="store_const", dest="study", const=GUARDED_DENSITY,
                       help="Repeat the size and density study on draws 91 through 98")
    group.add_argument("--short-dense", action="store_const", dest="study", const=SHORT_DENSE,
                       help="Check leading dense eigenpairs at 512 to 767 rows on draws 99 through 104")
    group.add_argument("--count-range", action="store_const", dest="study", const=COUNT_RANGE,
                       help="Check the full dense count range on draws 105 through 116")
    group.add_argument("--search-range", action="store_const", dest="study", const=SEARCH_RANGE,
                       help="Check dense searches across the panel size limit on draws 117 through 132")
    group.add_argument("--long-search", action="store_const", dest="study", const=LONG_SEARCH,
                       help="Check sparse column lengths and long dense searches on draws 133 through 144")
    group.add_argument("--replication", action="store_const", dest="study", const=REPLICATION,
                       help="Check the four groups on independent draws 157 through 168")
    group.add_argument("--integrated", action="store_const", dest="study", const=INTEGRATED,
                       help="Check the three original gaps and higher sparse ranks on draws 145 through 156")
    group.add_argument("--sizes", action="store_const", dest="study", const=SIZES,
                       help="Check the separate size and rank study on draws 33 through 40")
    group.add_argument("--followup", action="store_const", dest="study", const=FOLLOWUP,
                       help="Check the three builds and competitors on draws 25 and 26")
    group.add_argument("--validation", action="store_const", dest="study", const=VALIDATION,
                       help="Check the three builds and competitors on new draws 23 and 24")
    group.add_argument("--leading", action="store_const", dest="study", const=LEADING,
                       help="Check the three builds and competitors on earlier draws 21 and 22")
    group.add_argument("--replay", action="store_const", dest="study", const=REPLAY,
                       help="Check the same comparison on development draws 14 and 15")
    args = parser.parse_args()
    builds, versions, identities = {}, {}, {}
    three_builds = args.study is not None
    if three_builds:
        if args.large or args.confirmation:
            parser.error("Run the three-build comparisons separately from the integration study")
        panels = args.study
    else:
        panels = [p for p in ORIGINAL
                  if (PANELS[p][0] != 11 or args.large)
                  and (PANELS[p][0] not in (14, 15, 18) or args.confirmation)
                  and (p not in ("main9", "focus9", "main10", "focus10") or not args.confirmation)]
    rows = [row for panel in panels for row in verify_panel(
        panel, args.results, args.inputs, builds, versions, identities, three_builds)]
    expected = {"eigencore", "upstream"} | ({"previous"} if three_builds else set())
    require(set(builds) == expected, "Missing paired build")
    print("Packages", versions)
    print("Paired binaries", builds)
    if args.out:
        with args.out.open("x", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    main()
