# Run each mode in its own R process for peak RSS, e.g. on macOS
# /usr/bin/time -l Rscript benchmarks/tensor-apply.R factors
# /usr/bin/time -l Rscript benchmarks/tensor-apply.R explicit
# Rscript benchmarks/tensor-apply.R check
# Time one coefficient update and matrix-vector product, excluding setup.
# Reference run on macOS arm64, R 4.6.0 and Matrix 1.7-5, ten updates.
# Factors took 5.3 ms/update and 213,630,976 bytes peak process RSS.
# Explicit took 121.4 ms/update and 468,729,856 bytes peak process RSS.
# Maximum absolute difference was 9.72e-15. These are apply costs only.
library(Matrix)
mode <- match.arg(commandArgs(TRUE)[1], c("factors", "explicit", "check"))
ns <- 295L
nt <- 11L
T1 <- bandSparse(nt, k = c(-1, 0),
                 diagonals = list(rep(-0.6, nt - 1), c(0.8, rep(1, nt - 1))))
D <- Matrix(matrix(c(1, -0.3, 0.2, 1.1), 2), sparse = TRUE)
F <- seq(-1, 1, length.out = ns)
K0 <- Diagonal(ns) + Matrix(exp(-abs(outer(F, F, "-"))), sparse = TRUE)
X <- matrix(sin(seq_len(2L * ns * nt)), 2L * ns, nt)
update_product <- function(gamma) {
  S <- kronecker(D, K0 %*% Diagonal(x = exp(-F * gamma)))
  if (mode != "explicit") factored <- as.numeric(S %*% X %*% t(T1))
  if (mode == "factors") return(factored)
  K <- kronecker(T1, S)
  explicit <- as.numeric(K %*% as.vector(X))
  if (mode == "explicit") return(explicit)
  err <- max(abs(factored - explicit))
  print(c(size = nrow(K), nnz = nnzero(K), max_abs_error = err))
  stopifnot(err < 1e-10, nnzero(K) == 7310100)
}
invisible(update_product(0.2))
if (mode != "check") {
  invisible(gc())
  n <- 10L
  elapsed <- system.time(for (i in seq_len(n)) update_product(i / n))["elapsed"]
  cat(mode, as.numeric(elapsed / n), "seconds per update\n")
}
