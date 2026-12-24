#!/bin/sh
# Run from the project root. All panels consume the same saved matrices.
# See docs/plans/2.0.0-integration.md for the comparison design.
set -eu
if [ "$#" -lt 4 ]; then
    echo "Usage: sh benchmarks/run-eigen-2.0.sh INPUTS RESULTS CANDIDATE_LIB UPSTREAM_LIB [PANEL ...]" >&2
    exit 2
fi
inputs=$1
dest=$2
export R_LIBS="$3"
upstream=$4
shift 4
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
r=${RSCRIPT:-Rscript}
driver=benchmarks/bench-eigen-2.0.R
mkdir -p "$dest"
"$r" --vanilla -e 'stopifnot(normalizePath(find.package("eigencore")) == file.path(normalizePath(Sys.getenv("R_LIBS")), "eigencore"))'

measure() {
    id=$1
    cases=$2
    shift 2
    csv="$dest/$id.csv"
    if [ -e "$csv" ] || [ -e "$dest/$id.log" ]; then
        echo "Choose a new output directory for $id" >&2
        exit 1
    fi
    echo "Running $id"
    if [ "$1" = "$driver" ]; then set -- "$@" --out="$csv"; fi
    "$r" --vanilla "$@" >"$dest/$id.log" 2>&1 ||
        { tail -12 "$dest/$id.log" >&2; exit 1; }
    for metric in elapsed_ms cpu_ms; do
        python3 benchmarks/summarize-eigen-2.0.py "$csv" --metric "$metric" \
            --expected-cases "$cases" --out "$dest/$id-$metric.csv" > "$dest/$id-$metric.log"
        cat "$dest/$id-$metric.log"
    done
}

# The paired-build driver takes positional arguments and starts isolated
# R sessions. Keep the input directory and matrix ids identical.
paired() {
    measure "$1" "$2" benchmarks/compare-eigen-builds.R "$upstream" "$R_LIBS" \
        "$inputs" "$dest/$1.csv" "$3" 6
}

if [ "$#" -eq 0 ]; then
    set -- main9 focus9 focus10 main10 both applications main-applications walk-both higher stress
fi
for panel in "$@"; do
    case "$panel" in
        main3[3-9]|prior3[3-9]|focus3[3-9]|main4[0-8]|prior4[0-8]|focus4[0-8])
            if [ ! -f "${EIGENCORE_BENCH_CLOCK:-}" ]; then
                echo "Set EIGENCORE_BENCH_CLOCK to the process-clock library. See docs/plans/2.0.0-integration.md." >&2
                exit 2
            fi ;;
    esac
    case "$panel" in
        main9|main10|main14|main15|main2[1-9]|main3[0-2]|main4[1-2]) paired "$panel" 18 "${panel#main}" ;;
        main3[3-9]|main40) paired "$panel" 10 "${panel#main}" ;;
        main4[3-8]) paired "$panel" 3 "${panel#main}" ;;
        prior14|prior15|prior2[1-9]|prior3[0-9]|prior4[0-8])
            n=18
            case "${panel#prior}" in 3[3-9]|40) n=10 ;; 4[3-8]) n=3 ;; esac
            measure "$panel" "$n" benchmarks/compare-eigen-builds.R \
                "${PREVIOUS_LIB:?Set PREVIOUS_LIB to the previous candidate library}" \
                "$R_LIBS" "$inputs" "$dest/$panel.csv" "${panel#prior}" 6 ;;
        main-transition) paired "$panel" 12 18 ;;
        main-applications) paired "$panel" 5 applications ;;
        focus9|focus10|focus14|focus15|focus2[1-9]|focus3[0-9]|focus4[0-8])
            n=18
            case "${panel#focus}" in 3[3-9]|40) n=10 ;; 4[3-8]) n=3 ;; esac
            measure "$panel" "$n" "$driver" --profile=focus --sample="${panel#focus}" \
                --load-inputs="$inputs" --settings=extended --reps=7 ;;
        transition)
            measure "$panel" 12 "$driver" --profile=focus --sample=18 \
                --load-inputs="$inputs" --settings=extended --reps=7 ;;
        both)
            measure "$panel" 6 "$driver" --profile=focus --sample=9 --sides=both \
                --load-inputs="$inputs" --settings=extended --reps=5 ;;
        applications|walk-both)
            if [ "$panel" = applications ]; then n=5; sides=right; else n=1; sides=both; fi
            measure "$panel" "$n" "$driver" --profile=applications --sides="$sides" \
                --load-inputs="$inputs" --settings=extended --reps=5 ;;
        higher)
            measure "$panel" 3 "$driver" --profile=focus --sample=6 \
                --load-inputs="$inputs" --settings=extended --reps=3 ;;
        large)
            measure "$panel" 6 "$driver" --profile=focus --sample=11 \
                --load-inputs="$inputs" --settings=extended --reps=5 ;;
        window)
            measure "$panel" 3 "$driver" --profile=focus --sample=11 \
                --cases=sparse8192,sparse16384,sparse32768 \
                --load-inputs="$inputs" --settings=window --reps=5 ;;
        stress)
            measure "$panel" 1 "$driver" --profile=tuning --cases=stress \
                --engines=eigencore,RSpectra --reps=5 ;;
        openblas)
            measure "$panel" 18 "$driver" --profile=focus --sample=9 \
                --load-inputs="$inputs" --reps=3 ;;
        reference)
            measure "$panel" 7 "$driver" --profile=focus --sample=9 \
                --cases=sparse_mod,sparse_real,dense_mod,dense_real,cov_small,rank20,rank32 \
                --load-inputs="$inputs" --reps=3 ;;
        *) echo "Unknown panel $panel" >&2; exit 2 ;;
    esac
done
