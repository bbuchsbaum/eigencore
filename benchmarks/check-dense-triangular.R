# Exercise the direct general solver with a known spectrum. No dense
# eigensolver or sparse implementation supplies the expected roots.
suppressPackageStartupMessages(library(eigencore))
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L, !file.exists(args[1L]),
          dirname(find.package("eigencore")) == normalizePath(Sys.getenv("R_LIBS")))
cat(find.package("eigencore"), sessionInfo()$BLAS, "\n")
cases <- list(
  LR = list(largest_real(), c(8, 5 + 2i, 5 - 2i)),
  SR = list(smallest_real(), c(-9, -4 + 3i, -4 - 3i)),
  LM = list(largest_magnitude(), c(-9, 8, 5 + 2i, 5 - 2i, -4 + 3i, -4 - 3i)),
  LI = list(largest_imaginary(), c(-4 + 3i, 5 + 2i)),
  SI = list(smallest_imaginary(), c(-4 - 3i, 5 - 2i))
)
set.seed(785316, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
one <- function(B, name, power, layout) {
  spec <- cases[[name]]
  k <- length(spec[[2L]])
  s <- 2^power
  A <- B * s
  y <- eig_partial(A, k, spec[[1L]], left_vectors = "compute", allow_dense_fallback = "never")
  stopifnot(identical(y$method, "dense block triangular substitution"),
            y$certificate$passed, y$left_certificate$passed,
            identical(y$certificate$target_completeness, "exact"),
            y$plan$controls$two_by_two_blocks == 3L, y$matvecs == 0L,
            identical(operator_identity(y$plan)$A, operator_identity(as_operator(A))))
  lambda <- y$values / s
  V <- y$vectors
  W <- y$left_vectors
  distances <- Mod(outer(spec[[2L]], lambda, "-"))
  stopifnot(all(rowSums(distances < 1e-11) == 1L), all(colSums(distances < 1e-11) == 1L))
  r <- sqrt(colSums(Mod(B %*% V - sweep(V, 2L, lambda, "*"))^2))
  l <- sqrt(colSums(Mod(t(B) %*% W - sweep(W, 2L, lambda, "*"))^2))
  overlap <- max(Mod(t(W) %*% V - diag(k)))
  stopifnot(max(r, l, overlap) < 1e-11)
  data.frame(n = nrow(B), layout = layout, target = name, k = k, power = power,
             right = max(r), left = max(l), overlap = overlap,
             value_error = max(apply(distances, 1L, min)))
}
for (n in c(128L, 151L, 257L, 519L, 1027L)) {
  A <- matrix(rnorm(n^2, sd = .08 / sqrt(n)), n)
  A[upper.tri(A)] <- 0
  diag(A) <- runif(n, -.9, .9)
  # Asymmetric blocks with known trace and determinant. The middle
  # block has two real roots, 8 and 1.
  A[13:14, 13:14] <- rbind(c(6, -2), c(2.5, 4))
  A[56:57, 56:57] <- rbind(c(6, 2), c(5, 3))
  A[94:95, 94:95] <- rbind(c(-4, 6), c(-1.5, -4))
  A[n - 8L, n - 8L] <- -9
  p <- sample.int(n)
  for (layout in c("lower", "upper", "permuted", "band")) {
    B <- switch(layout, lower = A, upper = t(A), permuted = A[p, p],
                band = {
                  strip <- A
                  strip[row(A) - col(A) > 3L] <- 0
                  strip[p, p]
                })
    for (power in c(-600, 0, 600)) for (name in names(cases)) {
      write.table(one(B, name, power, layout), args[1L], sep = ",",
                  append = file.exists(args[1L]), col.names = !file.exists(args[1L]),
                  row.names = FALSE)
    }
  }
  cat(n, "passed\n")
}
d <- read.csv(args[1L])
stopifnot(nrow(d) == 300L, !anyDuplicated(d[c("n", "layout", "target", "power")]))
print(vapply(d[c("right", "left", "overlap", "value_error")], max, 0.))
