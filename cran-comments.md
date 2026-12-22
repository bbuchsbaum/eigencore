# eigencore 2.0.0 (draft, 22 December 2026)

## Release summary

The current CRAN release is 1.0.4. Version 2.0.0 changes the meaning of
a passing certificate and the format of saved plans.

* By default `certificate$passed` requires both the residual and target
  checks to pass. The reported target check distinguishes a count from a
  numerical probe, which can still miss a wanted eigenvalue.
* Backward errors use the standard 2-norm definition.
* Users must recreate plans, restart states and PSD factors saved by 1.x.
  Reuse raises an `identity_format_changed` error.

The release adds eigenvalue counting, interval targets and complex
Hermitian solvers. It also speeds up sparse and dense eigenproblems.

## Local R CMD check results

All six runs used the source archive from `d06d7df` and `--as-cran`.
The Linux containers used `--no-manual`.

| System | R | Compiler | Errors | Warnings | Notes |
|---|---|---|---:|---:|---:|
| macOS 27.2 arm64, reference BLAS | 4.6.2 | Apple Clang 21 | 0 | 0 | 0 |
| macOS 27.2 arm64, reference BLAS | R-devel r91136 | Apple Clang 21 | 0 | 0 | 0 |
| macOS 27.2 arm64, OpenBLAS | 4.5.1 | GCC 16.2 | 0 | 0 | 1 |
| macOS 27.2 arm64, OpenBLAS | 4.5.1 | Apple Clang 21 | 0 | 1 | 0 |
| Ubuntu 26.04 arm64 | 4.6.2 | GCC 15.2 | 0 | 0 | 1 |
| Fedora 44 x86_64, emulated | R-devel r90539 | GCC 16.2 | 0 | 0 | 0 |

On R 4.5.1, the GCC check could not reach the external time services.
An independent check found no future timestamps in the 367 archive
entries. Apple Clang warned about `-Wfixed-enum-extension` in the
installed R header `R_ext/Boolean.h`. Ubuntu reported the flags
`-Wdate-time`, `-Werror=format-security` and `-Wformat` from R's build.

On this Mac, base R 4.5.1 and 4.6.2 configured with Accelerate crash in
a complex Hermitian `eigen()` before loading eigencore. The full suites
passed with reference BLAS and OpenBLAS. Accelerate tests covered real
input matrices. An additional run on emulated x86_64 with oneMKL 2026.3.0
passed the full suite and repeatability tests with `MKL_CBWR=AUTO`.

## Reverse dependencies

We tested genpca 0.2.2 against the CRAN 1.0.4 release and this candidate.
The per-test counts matched, with 1,620 passing assertions, one skip,
66 warnings and no errors or failures in each run. Both genpca checks
reported the same warning in R's header on macOS.
