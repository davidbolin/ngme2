# One small, unclipped update returns the score in the fitted coordinates.
tensor_step <- function(op, A, y, sigma, driver, seed, probes = nrow(A)) {
  step <- 1e-6
  data <- data.frame(y, i = seq_along(y))
  map <- methods::as(Matrix::Matrix(A, sparse = TRUE), "generalMatrix")
  fit <- ngme(
    y ~ 0 + f(i, model = op, A = map, prior = prior_none(), noise = driver),
    data = data,
    family = noise_normal(theta_sigma = log(sigma), B_sigma = diag(length(y)),
                          fix_theta_sigma = TRUE),
    control_opt = control_opt(
      seed = seed, iterations = 1L, burnin = 0L, polish_iterations = 0L,
      n_parallel_chain = 1L, max_num_threads = 1L, optimizer = sgd(stepsize = step),
      start_sd = 0, selinv_max_fill = 0, trace_probing = FALSE,
      n_trace_iter = probes, n_trace_iter_k = length(op$h),
      trace_adapt = FALSE, nig_param_std = 0L,
      rao_blackwellization = TRUE, warn_no_convergence = FALSE
    ),
    control_ngme = control_ngme(n_post_samples = 1L, post_burnin = 0L,
                                n_gibbs_samples = 1L)
  )
  field <- fit$replicates[[1]]$models[[1]]
  list(score = unname((field$theta_K - op$theta_K) / step), V = field$noise$V)
}

# A dense conditional likelihood in observation space, independent of the
# native precision factorization. Hold the mixing variables fixed for NIG.
tensor_reference <- function(make, theta, A, y, sigma, V, mu = 0) {
  loglik <- function(q) {
    op <- make(q)
    Z <- if (is.null(op$Z)) diag(length(op$h)) else as.matrix(op$Z)
    M <- A %*% Z %*% solve(as.matrix(op$K))
    S <- M %*% diag(V) %*% t(M) + diag(sigma^2)
    r <- y - drop(M %*% (mu * (V - op$h)))
    -sum(log(diag(chol(S)))) - sum(r * solve(S, r)) / 2
  }
  unname(apply(diag(1e-5, length(theta)), 2, function(d) {
    (loglik(theta + d) - loglik(theta - d)) / 2e-5
  }))
}

test_that("a tensor score is exact when the probe budget covers the observations", {
  make <- function(q) tp(ar1(1:4, rho = tanh(q[1] / 2)),
                         ar1(1:6, rho = tanh(q[2] / 2)))
  theta <- c(0.7, -0.45)
  op <- make(theta)
  A <- diag(24)[c(1, 3, 6, 7, 11, 15, 18, 21, 23), ]
  A[2, 4] <- 0.4
  sigma <- seq(0.1, 0.3, length.out = nrow(A))
  y <- sin(seq_len(nrow(A)))
  got <- tensor_step(op, A, y, sigma, noise_normal(sigma = 1, fix_theta_sigma = TRUE), 517L)
  expected <- tensor_reference(make, theta, A, y, sigma, op$h)
  expect_equal(got$score, expected, tolerance = 1e-5)

  driver <- noise_nig(mu = 0.25, nu = 0.7, sigma = 1, fix_theta_sigma = TRUE)
  got <- tensor_step(op, A, y, sigma, driver, 517L)
  V <- as.numeric(got$V)
  expect_gt(max(abs(V - op$h)), 0.01)
  expected <- tensor_reference(make, theta, A, y, sigma, V, 0.25)
  expect_equal(got$score, expected, tolerance = 1e-5)
})

test_that("a single sign probe recovers the score for disjoint observation blocks", {
  make <- function(q) tp(ar1(1:4, rho = tanh(q[1] / 2)),
                         ar1(1:6, rho = tanh(q[2] / 2)))
  theta <- c(0.7, 0)
  op <- make(theta)
  # At zero spatial correlation, sites separated by two have disjoint
  # first derivatives. Each observation mixes two consecutive times.
  A <- diag(24)[c(1, 3, 5), ] + 0.7 * diag(24)[c(7, 9, 11), ]
  sigma <- c(0.1, 0.2, 0.3)
  y <- c(0.1, 1.3, -0.2)
  driver <- noise_normal(sigma = 1, fix_theta_sigma = TRUE)
  expected <- tensor_reference(make, theta, A, y, sigma, op$h)
  expect_gt(abs(expected[1]), 0.01)
  for (n in 1:2) {
    got <- tensor_step(op, A, y, sigma, driver, 162L, probes = n)
    expect_equal(got$score, expected, tolerance = 1e-5)
  }
})
