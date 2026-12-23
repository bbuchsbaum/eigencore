#!/usr/bin/env Rscript
# Plot the two independent draws separately. Read only the audited case summaries.
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L, !file.exists(args[2L]))
x <- read.csv(args[1L], stringsAsFactors = FALSE)
labels <- c(
  directed4 = "Triangular blocks, 4 pairs", directed6 = "Triangular blocks, 6 pairs",
  sparse_mod = "Sparse, largest magnitude", sparse_real = "Sparse, smallest real part",
  dense_mod = "Dense, largest magnitude", dense_real = "Dense, largest real part",
  cov_small = "Covariance, 823 rows", cov_mid = "Covariance, 1,939 rows",
  cov_large = "Covariance, 3,271 rows", indefinite = "Indefinite, largest magnitude",
  lower = "Indefinite, smallest value", decay = "Decaying spectrum",
  rank20 = "20 largest", rank24 = "24 smallest", rank32 = "32 largest by magnitude",
  rank40 = "40 largest", rank48 = "48 smallest", rank60 = "60 largest by magnitude"
)
panel <- function(id) {
  d <- x[x$comparison == "best_any" & x$panel == id, ]
  stopifnot(nrow(d) == length(labels), setequal(d$case, names(labels)),
            all(d$reps == 7L), all(is.finite(d$speedup)), all(d$speedup > 0),
            isTRUE(all.equal(d$speedup, d$competitor_ms / d$eigencore_ms, tolerance = 1e-13)))
  d <- d[match(names(labels), d$case), ]
  stopifnot(all(d$n[7:9] == c(823, 1939, 3271)))
  d$speedup
}
draws <- if ("focus25" %in% x$panel) {
  25:26
} else if ("focus23" %in% x$panel) {
  23:24
} else if ("focus21" %in% x$panel) {
  21:22
} else if ("focus14" %in% x$panel) {
  14:15
} else 9:10
stopifnot(setequal(grep("^focus", x$panel, value = TRUE), paste0("focus", draws)))
a <- panel(paste0("focus", draws[1L]))
b <- panel(paste0("focus", draws[2L]))
limits <- range(c(-2, 1, floor(log2(c(a, b))), ceiling(log2(c(a, b)))))

png(args[2L], width = 1936, height = 1800, res = 168, type = "cairo", bg = "white")
par(mar = rep(0, 4), family = "sans", xaxs = "i", yaxs = "i")
plot.new()
plot.window(xlim = c(0, 968), ylim = c(900, 0))
ink <- "#142F43"
gray <- "#4A6172"
first <- "#006E68"
second <- "#A13E14"
write_at <- function(x, y, label, color = ink, size = 0.91, bold = FALSE, align = 0) {
  text(x, y, label, adj = c(align, 0.5), cex = size, col = color,
       font = if (bold) 2 else 1)
}
write_at(25, 34, "Time to return the requested eigenpairs", size = 1.58, bold = TRUE)
write_at(25, 66, "Fastest qualifying alternative divided by eigencore, using the median of seven solves.", gray)
px <- function(ratio) 314 + 441 * (log2(ratio) - limits[1]) / diff(limits)
ticks <- 2^seq(limits[1], limits[2])
write_at(25, 107, "Problem", bold = TRUE)
write_at(px(2^(limits[1] / 2)), 98, "Alternative faster", gray, 0.83, TRUE, 0.5)
write_at(px(2^(limits[2] / 2)), 98, "eigencore faster", gray, 0.83, TRUE, 0.5)
write_at(px(ticks), 121, format(ticks, trim = TRUE, drop0trailing = TRUE), gray, 0.75,
         align = 0.5)
points(806, 107, pch = 16, col = first, cex = 0.98)
points(885, 107, pch = 23, col = second, bg = "white", cex = 0.97, lwd = 1.9)
write_at(842, 107, paste("Draw", draws[1L]), first, 0.85, TRUE, 0.5)
write_at(923, 107, paste("Draw", draws[2L]), second, 0.85, TRUE, 0.5)
titles <- c("Nonsymmetric", "One dense symmetric eigenvector", "Higher-rank sparse symmetric")
for (section in 1:3) {
  top <- 148 + (section - 1) * 229
  rect(17, top - 13, 951, top + 13, col = "#EAF1F4", border = NA)
  write_at(25, top, titles[section], size = 0.9, bold = TRUE)
  ix <- (section - 1) * 6 + seq_len(6)
  yy <- top + 4 + 32 * seq_len(6)
  segments(px(ticks), top + 14, px(ticks), top + 213, col = "#D7E2E6")
  segments(px(1), top + 14, px(1), top + 213, col = gray, lwd = 1.5)
  write_at(25, yy, labels[ix], size = 0.85)
  segments(px(a[ix]), yy - 4, px(b[ix]), yy + 4, col = "#8F9FAB", lwd = 2)
  points(px(a[ix]), yy - 4, pch = 16, col = first, cex = 0.98)
  points(px(b[ix]), yy + 4, pch = 23, col = second, bg = "white", cex = 0.97, lwd = 1.9)
  write_at(842, yy, sprintf("%.2fx", a[ix]), first, 0.85, align = 0.5)
  write_at(923, yy, sprintf("%.2fx", b[ix]), second, 0.85, align = 0.5)
}
segments(25, 834, 943, 834, col = "#C4D4DB")
write_at(25, 855, "Apple M3 Max, one thread. Each point compares the same matrix and requested set.", gray, 0.81)
write_at(25, 878, "RSpectra and, on symmetric problems, PRIMME had to pass accuracy checks in every round.", gray, 0.81)
invisible(dev.off())
