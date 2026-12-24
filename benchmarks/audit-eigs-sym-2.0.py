"""Verify the eigs_sym trials on the same full matrices as draws 41 and 42."""

import argparse
import csv
import runpy
from pathlib import Path

audit = runpy.run_path(str(Path(__file__).with_name("audit-eigen-2.0.py")))
require = audit["require"]
summary = audit["summary"]
methods = ("previous", "eigencore", "RSpectra")
orders = ("012", "120", "201", "210", "021", "102")


def verify(rows, inputs, sample, builds, versions):
    """Check every slot, including failed competitors, before taking medians."""
    rows = iter(rows)
    for pos, case in enumerate(audit["DENSE"], len(audit["GENERAL"]) + 1):
        source = audit["fingerprint"](inputs / f"draw-{sample}-{case}.rds")
        layouts, problem = {}, {}
        for layout in ("full", "lower", "upper"):
            trials = {metric: {m: {} for m in methods} for metric in ("elapsed_ms", "cpu_ms")}
            for rep, order in enumerate(orders, 1):
                for index in order:
                    name = methods[int(index)]
                    r = next(rows, None)
                    tag = f"{sample} {case} {layout} {rep} {name}"
                    require(r and (r["case"], r["layout"], r["engine"], int(r["rep"])) ==
                            (case, layout, name, rep), f"Order mismatch for {tag}")
                    require(r["input_md5"] == source and int(r["sample_id"]) == sample and
                            int(r["matrix_seed"]) == 3718219 + 10000019 * sample + 71 * pos and
                            r["cpu_clock"] == "getrusage" and r["general"] == "FALSE" and
                            r["planned_reps"] == "6" and r["k"] == "1" and
                            r["sides_mode"] == "right" and float(r["requested_tol"]) == 1e-8,
                            f"Wrong input or settings for {tag}")
                    for k in ("n", "target", "reference", "allowed_set_error"):
                        require(problem.setdefault(k, r[k]) == r[k], f"Changed {k} for {tag}")
                    h = r["triangle_hash"]
                    require(len(h) == 32 and layouts.setdefault(layout, h) == h,
                            f"Different selected triangles for {tag}")
                    audit["check_build"](builds, name, r["binary"], tag)
                    require(versions.setdefault(name, r["version"]) == r["version"],
                            f"Mixed versions for {tag}")
                    # Both builds owe the full eigencore certificate.
                    row = dict(r, engine="eigencore") if name == "previous" else r
                    for metric, data in trials.items():
                        ok = summary["verify_trial"](row, metric)
                        data[name][rep] = float(row[metric]) if ok else None
            for metric, data in trials.items():
                for other in ("previous", "RSpectra"):
                    pair = {m: data[m] for m in ("eigencore", other)}
                    result = summary["compare"]({case: pair}, 6, sensitivity=True)
                    entry = next(x for x in result if x["comparison"] == "best_any")
                    entry["comparison"] = other
                    yield dict(sample=sample, layout=layout, metric=metric, n=problem["n"],
                               target=problem["target"], **entry)
        require(len(set(layouts.values())) == 3, f"Repeated layout for {case}")
    require(next(rows, None) is None, "Unexpected extra trial")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    builds, versions, entries = {}, {}, []
    for sample in (41, 42):
        with (args.results / f"interface{sample}.csv").open(newline="") as stream:
            entries.extend(verify(csv.DictReader(stream), args.inputs, sample, builds, versions))
    with args.out.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=entries[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(entries)
    print("Verified 648 trials", builds, versions)


if __name__ == "__main__":
    main()
