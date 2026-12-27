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
    # The three comparisons for a draw always use the same matrices.
    # Keep their sizes and CPU clock requirements in one place.
    case "$panel" in
        main[0-9]*|prior[0-9]*|focus[0-9]*)
            case "$panel" in
                main*) draw=${panel#main} ;;
                prior*) draw=${panel#prior} ;;
                focus*) draw=${panel#focus} ;;
            esac
            case "$draw" in
                9|10) [ "$panel" != "prior$draw" ] || exit 2; n=18 ;;
                14|15|2[1-9]|3[0-2]|41|42|49|50|57|58|73|74|89|90) n=18 ;;
                3[3-9]|40|59|6[0-6]|7[5-9]|8[0-2]|9[1-8]) n=10 ;;
                99|1[0-2][0-9]|13[0-2]) n=4 ;;
                13[3-9]|14[0-4]) n=10 ;;
                14[5-9]|15[0-9]|16[0-8]) n=12 ;;
                4[3-8]) n=3 ;;
                5[1-6]|6[7-9]|7[0-2]|8[3-8]) n=6 ;;
                *) echo "Unknown panel $panel" >&2; exit 2 ;;
            esac
            if [ "$draw" -ge 33 ] && [ ! -f "${EIGENCORE_BENCH_CLOCK:-}" ]; then
                echo "Set EIGENCORE_BENCH_CLOCK to the process-clock library. See docs/plans/2.0.0-integration.md." >&2
                exit 2
            fi
            case "$panel" in
                main*) paired "$panel" "$n" "$draw" ;;
                prior*) measure "$panel" "$n" benchmarks/compare-eigen-builds.R \
                    "${PREVIOUS_LIB:?Set PREVIOUS_LIB to the previous candidate library}" \
                    "$R_LIBS" "$inputs" "$dest/$panel.csv" "$draw" 6 ;;
                focus*) measure "$panel" "$n" "$driver" --profile=focus --sample="$draw" \
                    --load-inputs="$inputs" --settings=extended --reps=7 ;;
            esac ;;
        main-transition) paired "$panel" 12 18 ;;
        main-applications) paired "$panel" 5 applications ;;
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
