/* Standalone POSIX timing helper for the size study. Built outside the package. */
#include <Rinternals.h>
#include <sys/resource.h>

SEXP eigencore_bench_cpu_seconds(void) {
    struct rusage use;
    if (getrusage(RUSAGE_SELF, &use) != 0)
        Rf_error("Cannot measure process CPU time");
    return Rf_ScalarReal((double) use.ru_utime.tv_sec + use.ru_stime.tv_sec +
                         1e-6 * (use.ru_utime.tv_usec + use.ru_stime.tv_usec));
}
