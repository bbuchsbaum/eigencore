"""Compare dense and CSC roots with independent 300-digit quadratic formulas.

Run with R_LIBS selecting an installed candidate and RSCRIPT its matching Rscript.
The native planning call returns both values even when the roots coalesce.
"""

from decimal import Decimal, localcontext
import math
import os
from pathlib import Path
from random import Random
from struct import pack, iter_unpack
import subprocess
from tempfile import TemporaryDirectory


R = """
suppressPackageStartupMessages(library(eigencore))
args <- commandArgs(TRUE)
stopifnot(dirname(find.package("eigencore")) == normalizePath(Sys.getenv("R_LIBS")))
cat(find.package("eigencore"), sessionInfo()$BLAS, "\\n")
inputs <- matrix(readBin(args[1], "double", file.size(args[1]) / 8), 4L)
answers <- vapply(seq_len(ncol(inputs)), function(i) {
  a <- matrix(inputs[, i], 2L, 2L, byrow = TRUE)
  dense <- .Call("eigencore_dense_triangular", a, 2L, 0L, 0L, PACKAGE = "eigencore")
  csc <- .Call("eigencore_csc_triangular", c(0L, 1L, 0L, 1L), c(0L, 2L, 4L),
               as.double(a), 2L, 0L, 0L, PACKAGE = "eigencore")
  stopifnot(is.list(dense), identical(dense, csc))
  values <- dense[[2L]]
  as.double(rbind(Re(values), Im(values)))
}, numeric(4L))
writeBin(as.vector(answers), args[2])
"""


def cases():
    rng = Random(7729365)
    for _ in range(2000):
        delta = rng.choice([-1, 1]) * rng.randint(1, 128) * 2.0 ** -52
        t = rng.randint(-160, 160)
        factor = math.ldexp(1., t)
        x = rng.uniform(0.5, 1.5)
        y = rng.uniform(0.5, 1.5)
        scale = math.ldexp(1., rng.randint(-650, 650))
        for a, b, c, d in (
            (x, x, y, y + delta),                   # tiny determinant
            (x, x + delta, -x, -x),                 # near defective
            (1., 1. + delta, -1. + delta, -1.),     # second-order splitting
            (2., 1., -1., delta),                   # inexact a-d
            (2., 1., -1., math.ldexp(delta, -100)),  # lost low diagonal
            (x, -y, x, -y),                         # exact zero
            tuple(rng.uniform(-1, 1) for _ in range(4))
        ):
            yield (a * scale, b * factor * scale, c / factor * scale, d * scale)


def exact(block):
    # Convert the binary inputs exactly, then factor out the shared
    # exponent. No compensated products or determinant quotient here.
    exp = -math.frexp(max(map(abs, block)))[1]
    a, b, c, d = (Decimal.from_float(math.ldexp(x, exp)) for x in block)
    center = (a + d) / 2
    disc = center ** 2 - (a * d - b * c)
    h = abs(disc).sqrt()

    def restore(x):
        return math.ldexp(float(x), -exp)

    if disc < 0:
        return (restore(center), restore(h), restore(center), -restore(h))
    return (restore(center + h), 0., restore(center - h), 0.)


def main():
    samples = list(cases())
    with TemporaryDirectory() as path:
        src = Path(path) / "blocks.bin"
        dst = Path(path) / "values.bin"
        src.write_bytes(b"".join(pack("=4d", *block) for block in samples))
        subprocess.run([os.environ.get("RSCRIPT", "Rscript"), "--vanilla",
                        "-e", R, src, dst], check=True)
        answers = list(iter_unpack("=4d", dst.read_bytes()))
    assert len(answers) == len(samples)
    worst = 0.
    with localcontext() as ctx:
        ctx.prec = 300
        for i, (block, result) in enumerate(zip(samples, answers)):
            expected = exact(block)
            errors = [abs(a - b) / math.ulp(b) for a, b in zip(result, expected)]
            if not all(e <= 8 for e in errors):
                raise ArithmeticError((i, block, result, expected, errors))
            worst = max(worst, max(errors))
    print(len(samples), "blocks in each storage format. Largest error in ulps", worst)


if __name__ == "__main__":
    main()
