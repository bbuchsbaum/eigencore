# Exact repeatability tests need a repeatable BLAS. Even qr.Q(qr(A)) in
# base R can change between calls under oneMKL's default dispatch. Request
# its reproducible mode before the first BLAS call in this test process.
if (!nzchar(Sys.getenv("MKL_CBWR"))) Sys.setenv(MKL_CBWR = "AUTO")

library(testthat)
library(eigencore)

test_check("eigencore")
