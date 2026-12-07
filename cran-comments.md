## Resubmission

eigencore 1.0.4 is a patch to the CRAN release 1.0.3. It addresses the
[MKL check](https://www.stats.ox.ac.uk/pub/bdr/Rblas/MKL/eigencore.out)
and the [Valgrind check](https://www.stats.ox.ac.uk/pub/bdr/memtests/valgrindExtra/eigencore.out)
reported on December 4.

* The adaptive SVD test now compares all six restart policies with a dense
  SVD and checks each policy's matrix multiplication count against its own
  attempt history. Total work across adaptive solves can vary with the BLAS.
  The fixed-basis tests still check that reusing cached products saves work.
* The retained SVD test uses a wide matrix with a known, separated spectrum.
  It requires native diagnostic reuse and the left/right swap, and compares
  the returned residuals, backward errors and orthogonality with direct
  recomputation in the original coordinates. The tolerances are unchanged.
* R now owns the temporary buffers in dense and tridiagonal shift-invert
  Lanczos (ordinary and generalized) and shifted-tridiagonal LOBPCG.
  Factorization and validation errors can therefore release the buffers.
  LOBPCG also reads constraints directly from the input while
  orthonormalizing into a separate buffer.

## Verification

All checks use the source tarball with SHA-256
`65b33139517997473d002815824381ac27b85fd7c222f93c177991edc75ea928`.

* Intel MKL 2020.4, Ubuntu 24.04 x86_64, R 4.5.2. Both BLAS and LAPACK
  resolved to MKL. The installed test suite passed 3,816 assertions with
  zero failures or warnings and 47 skips.
* Valgrind 3.22.0, Ubuntu 24.04 aarch64, R 4.5.2. Ten repetitions of
  five native error paths lost 6,080 bytes in 120 blocks in CRAN 1.0.3.
  On 1.0.4 all 50 expected errors were observed, with zero errors from
  Memcheck and zero bytes definitely, indirectly or possibly lost.
* Ubuntu 24.04 aarch64, R 4.5.2, OpenBLAS. `R CMD check --as-cran --no-manual`
  finished with zero errors, zero warnings and one note about flags supplied
  by this R installation's `CXX17FLAGS`. Examples, tests and vignette
  rebuilding passed.
* macOS arm64, R 4.5.1, Accelerate. `R CMD check --as-cran` finished with
  zero errors, one warning and one note. Apple clang 21 warned about an
  unknown warning group in R's installed `R_ext/Boolean.h`. R skipped HTML
  manual validation because the system HTML Tidy was too old. All 3,820
  executed assertions passed, as did vignette rebuilding and the PDF manual.
