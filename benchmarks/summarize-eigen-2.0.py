"""Check a bench-eigen-2.0.R CSV and compare medians on identical problems."""

import argparse
import csv
import math
from collections import defaultdict
from statistics import geometric_mean, median


def require(ok, message):
    if not ok:
        raise ValueError(message)


def verify_trial(row, metric):
    """Discard failed solves. Reject a successful flag inconsistent with the audit."""
    tag = f"{row['case']} {row['engine']} round {row['rep']}"
    require(int(row["solve_seed"]) == int(row["matrix_seed"]) + 10000 + int(row["rep"]),
            f"Unmatched seed for {tag}")
    require(row["sides_mode"] == row["sides_required"] in ("right", "both"),
            f"Inconsistent requested sides for {tag}")
    require(row["valid"] in ("TRUE", "FALSE"), f"Missing verdict for {tag}")
    if row["valid"] == "FALSE":
        return False
    require(0 < float(row[metric]) < math.inf, f"Unusable time for {tag}")
    require(row["k"] == row["count"] and 0 <= float(row["backward"]) <= 1e-8 and
            0 <= float(row["set_error"]) <= float(row["allowed_set_error"]) < math.inf,
            f"Invalid eigenpairs for {tag}")
    if row["general"] == "FALSE":
        require(0 <= float(row["orthogonality"]) <= 1e-7, f"Loss of orthogonality for {tag}")
    if row["sides_required"] == "both":
        require(0 <= float(row["left_backward"]) <= 1e-8 and
                0 <= float(row["biorthogonality"]) <= 1e-7, f"Invalid left vectors for {tag}")
    if row["engine"] in ("eigencore", "upstream"):
        require(row["certificate"] == "TRUE" and
                row["completeness"] in ("exact", "inertia_verified", "probed", "repaired") and
                (row["sides_required"] != "both" or row["left_certificate"] == "TRUE"),
                f"Missing certificate for {tag}")
    return True


def read_panel(stream, metric, expected_cases):
    """Require every planned configuration and every timed repetition."""
    data = defaultdict(lambda: defaultdict(dict))
    runs, inputs, versions = set(), {}, {}
    first, binaries = defaultdict(dict), {}
    for row in csv.DictReader(stream):
        case, engine = row["case"], row["engine"]
        runs.add(tuple(row[field] for field in (
            "profile", "sample_id", "settings", "sides_required", "planned_reps")))
        key = tuple(row.get(field) for field in (
            "matrix_seed", "n", "k", "target", "general", "reference", "allowed_set_error",
            "input_md5", "planned_methods"))
        require(inputs.setdefault(case, key) == key, f"Different inputs or methods for {case}")
        pkg = engine.split(".")[0]
        require(versions.setdefault(pkg, row["version"]) == row["version"], f"Mixed {pkg} versions")
        trials = data[case][engine]
        rep = int(row["rep"])
        require(rep not in trials, f"Duplicate {case} {engine} round {rep}")
        if "binary" in row:
            require(row["binary"] and binaries.setdefault(engine, row["binary"]) == row["binary"],
                    f"Different installed builds for {engine}")
            require(row["first"] in ("TRUE", "FALSE"), "Missing execution order")
            if row["first"] == "TRUE":
                require(rep not in first[case], f"Two builds ran first in {case} round {rep}")
                first[case][rep] = engine
        trials[rep] = float(row[metric]) if verify_trial(row, metric) else None
    require(len(runs) == 1, "Expected one non-empty panel with consistent settings")
    if expected_cases is not None:
        require(len(data) == expected_cases, f"Expected {expected_cases} cases, got {len(data)}")
    reps = int(next(iter(runs))[-1])
    require(reps > 0, "No timed repetitions")
    rounds = set(range(1, reps + 1))
    for case, methods in data.items():
        require("eigencore" in methods and set(methods) == set(inputs[case][-1].split("|")),
                f"Missing configuration for {case}")
        for engine, trials in methods.items():
            require(set(trials) == rounds, f"Missing trials for {case} {engine}")
        if "upstream" in methods:
            require(set(methods) == {"eigencore", "upstream"} and inputs[case][-2] and
                    reps % 2 == 0 and set(first[case]) == rounds and
                    all(first[case][i] != first[case][i-1] for i in range(2, reps + 1)),
                    f"Unmatched build comparison for {case}")
            require(binaries["eigencore"] != binaries["upstream"],
                    f"Both builds use the same binary for {case}")
    return data, reps


def omitted_median(trials, skip):
    return median(time for i, time in trials.items() if i != skip)


def compare(data, reps, sensitivity=False):
    # A method must pass *all* rounds on this case. Include a blank comparison
    # when no competitor in the requested group qualified.
    results = []
    for case, methods in data.items():
        times = {m: median(t.values()) for m, t in methods.items() if None not in t.values()}
        ec = times.get("eigencore")
        rejected = "|".join(m for m in methods if m not in times)
        comparisons = (
            ("RSpectra", ["RSpectra"]),
            ("best_RS", [m for m in methods if m.startswith("RSpectra")]),
            ("best_PRIMME", [m for m in methods if m.startswith("PRIMME")]),
            ("best_any", [m for m in methods if m != "eigencore"]),
        )
        if "upstream" in methods:
            comparisons = [("upstream", ["upstream"])]
        for group, names in comparisons:
            best = min((m for m in names if m in times), key=times.get, default=None)
            other = times.get(best)
            score = wins = stable = None
            if ec and other:
                score = other / ec
                x, y = methods["eigencore"], methods[best]
                wins = sum(x[i] < y[i] for i in x)
                if reps >= 3:
                    stable = all(omitted_median(x, i) < omitted_median(y, i) for i in x)
            row = dict(case=case, comparison=group, competitor=best,
                       eigencore_ms=ec, competitor_ms=other, speedup=score,
                       faster_rounds=wins, reps=reps, faster_omitting_any_round=stable,
                       disqualified=rejected)
            if sensitivity:
                # Reselect the fastest eligible method after each omission.
                # A failed accuracy check excludes a method even if we omit that round.
                ratios = []
                if score is not None and reps >= 3:
                    eligible = [m for m in names if m in times]
                    for skip in x:
                        fastest = min(omitted_median(methods[m], skip) for m in eligible)
                        ratios.append(fastest / omitted_median(x, skip))
                row.update(min_omitting_round=min(ratios, default=None),
                           max_omitting_round=max(ratios, default=None))
            results.append(row)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv")
    parser.add_argument("--out", required=True, help="New file for per-case ratios")
    parser.add_argument("--metric", choices=("elapsed_ms", "cpu_ms"), default="elapsed_ms")
    parser.add_argument("--expected-cases", type=int)
    args = parser.parse_args()
    with open(args.csv, newline="") as stream:
        data, reps = read_panel(stream, args.metric, args.expected_cases)
    rows = compare(data, reps)
    with open(args.out, "x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=["metric", *rows[0]])
        writer.writeheader()
        writer.writerows(dict(metric=args.metric, **row) for row in rows)
    print(args.metric, len(data), "cases,", reps, "timed solves per configuration")
    for row in rows:
        if row["comparison"] in ("upstream", "best_any") and row["disqualified"]:
            print(row["case"], "disqualified", row["disqualified"])
    for group in ("upstream", "RSpectra", "best_RS", "best_PRIMME", "best_any"):
        ratios = [r["speedup"] for r in rows if r["comparison"] == group and r["speedup"]]
        if ratios:
            print(group, sum(x > 1 for x in ratios), "wins in", len(ratios),
                  "qualified pairs, geometric mean", round(geometric_mean(ratios), 3))


if __name__ == "__main__":
    main()
