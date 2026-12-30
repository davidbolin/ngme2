# Rscript benchmarks/operator-constraints.R
# Small reference experiment only. Exact H x = y lives on an affine subspace.
# It must not be passed to ngme() as a zero measurement standard deviation.
library(ngme2)
set.seed(19)
B <- matrix(c(1, 0.35, -0.1, 0.8), 2) # x = B e
H <- matrix(c(0.8, 0.6), 1)
y <- 0.45
a <- drop(H %*% B)

# At fixed V, project independent standard normals onto the constraint.
project <- function(v, mu, z = c(0, 0)) {
  m <- mu * (v - 1)
  b <- a * sqrt(v)
  u <- z + b * ((y - sum(a * m) - sum(b * z)) / sum(b^2))
  m + sqrt(v) * u
}
v <- c(1.3, 0.7)
mean_exact <- drop(B %*% project(v, 0))
basis <- B %*% diag(sqrt(v))
b <- a * sqrt(v)
cov_exact <- tcrossprod(basis %*% (diag(2) - tcrossprod(b) / sum(b^2)))
S <- tcrossprod(basis)
compare <- function(sd) {
  gain <- S %*% t(H) %*% solve(H %*% S %*% t(H) + sd^2)
  c(sd = sd, mean_error = max(abs(mean_exact - drop(gain * y))),
    covariance_error = max(abs(cov_exact - (S - gain %*% H %*% S))))
}
errors <- t(vapply(c(0, 0.1, 0.001), compare, numeric(3)))
print(errors)
stopifnot(max(errors[1, ]) < 1e-12, all(errors[3, -1] < errors[2, -1]))

# NIG innovations, unit volume and sigma. Alternate exact constrained Gaussian
# draws with V | e. Check the free coordinate against direct integration of
# the joint NIG density along the line a[1] e[1] + a[2] e[2] = y.
mu <- 0.4
nu <- 2
moment <- function(k) {
  density <- function(x) dnig(x, delta = -mu, mu = mu, nu = nu, sigma = 1)
  integrate(function(x) x^k * density(x) * density((y - a[1] * x) / a[2]),
            -Inf, Inf, rel.tol = 1e-9)$value
}
m <- vapply(0:2, moment, numeric(1))
reference <- c(mean = m[2] / m[1], variance = m[3] / m[1] - (m[2] / m[1])^2)
draws <- matrix(0, 2, 30100)
for (i in seq_len(ncol(draws))) {
  e <- project(v, mu, rnorm(2))
  draws[, i] <- e
  v <- rgig(2, p = -1, a = nu + mu^2, b = nu + (e + mu)^2, seed = i)
}
residual <- max(abs(H %*% B %*% draws - y))
x <- draws[1, -(1:100)]
estimate <- c(mean = mean(x), variance = var(x))
print(rbind(reference, estimate))
print(c(max_constraint_error = residual))
stopifnot(residual < 1e-12, max(abs(reference - estimate)) < 0.025)
