# One unpreconditioned step exposes the score at the initial
# parameter vector without an optimizer trajectory confounding the comparison.
output_score <- function(op, A, y, seed, budget,
                         driver = noise_normal(sigma = 1, fix_theta_sigma = TRUE),
                         family = noise_normal(sigma = 0.001, fix_theta_sigma = TRUE)) {
  step <- 1e-5
  d <- data.frame(y = y, x = seq_along(y))
  a <- methods::as(Matrix::Matrix(A, sparse = TRUE), "generalMatrix")
  fit <- ngme(
    y ~ 0 + f(x, model = op, A = a, prior = prior_none(), noise = driver),
    data = d, family = family,
    control_opt = control_opt(
      seed = seed, iterations = 1L, burnin = 0L, polish_iterations = 0L,
      n_parallel_chain = 1L, max_num_threads = 1L, optimizer = sgd(stepsize = step),
      start_sd = 0, selinv_max_fill = 0, trace_probing = FALSE,
      n_trace_iter = budget, n_trace_iter_k = length(op$h),
      trace_adapt = FALSE, nig_param_std = 0L,
      rao_blackwellization = TRUE, warn_no_convergence = FALSE
    ),
    control_ngme = control_ngme(n_post_samples = 1L, post_burnin = 0L,
                                n_gibbs_samples = 1L)
  )
  field <- fit$replicates[[1]]$models[[1]]
  list(score = unname((field$theta_K - op$theta_K) / step), V = field$noise$V)
}

test_that("fractional output scores are stable for observations in the FEM eigenbasis", {
  skip_if_not_installed("rSPDE")
  n <- 14L
  op <- matern(seq_len(n), alpha = 3, kappa = 1.1, rational_order = 2)
  # These observations diagonalize the rational output map. With tiny
  # measurement noise only the small conditional K correction is stochastic.
  U <- eigen(as.matrix(op$G) / sqrt(outer(op$h, op$h)), symmetric = TRUE)$vectors
  A <- t(U) %*% diag(sqrt(op$h))
  y <- sin(seq_len(n)) / 10
  exact <- output_score(op, A, y, 1L, n)$score
  estimates <- vapply(1:6, function(seed) {
    output_score(op, A, y, seed, 2L)$score
  }, numeric(1))
  expect_lt(max(abs(estimates - exact)), 0.01)
})

test_that("row scale scores match the marginal likelihood with partial observations", {
  skip_if_not_installed("rSPDE")
  skip_if_not("field_scale" %in% getNamespaceExports("ngme2"), "needs field_scale")
  n <- 14L
  x <- seq_len(n)
  F <- cbind(seq(-1, 1, length.out = n), sin(x) - mean(sin(x)))
  gamma <- c(0.07, -0.06)
  base <- matern(x, alpha = 3, kappa = 1.1, rational_order = 2)
  op <- field_scale(base, F, gamma)
  A <- diag(n)[c(1:4, 6:9, 12:14), ]
  y <- sin(seq_len(nrow(A))) / 10
  M <- as.matrix(base$Z) %*% solve(as.matrix(base$K))
  reference <- function(v, mu, sigma) {
    loglik <- function(g) {
      B <- A %*% (drop(exp(F %*% g)) * M)
      S <- B %*% diag(v) %*% t(B) + diag(sigma^2, length(y))
      e <- y - drop(B %*% (mu * (v - base$h)))
      -sum(log(diag(chol(S)))) - sum(e * solve(S, e)) / 2
    }
    apply(diag(1e-5, 2L), 2, function(d) {
      (loglik(gamma + d) - loglik(gamma - d)) / 2e-5
    })
  }
  score <- reference(base$h, 0, 0.001)
  for (budget in c(2L, nrow(A), n)) {
    for (seed in 1:4) {
      got <- output_score(op, A, y, seed, budget)
      expect_lt(max(abs(tail(got$score, 2L) - score)), 0.002)
    }
  }

  # An observation-sized budget is exact even with nonconstant measurement
  # precision. Integrate out W conditional on the very same NIG mixing draw.
  sigma <- seq(0.08, 0.21, length.out = length(y))
  got <- output_score(
    op, A, y, 31L, nrow(A),
    driver = noise_nig(nu = 0.7, mu = 0.4, sigma = 1, fix_theta_sigma = TRUE),
    family = noise_normal(theta_sigma = log(sigma), B_sigma = diag(length(y)),
                          fix_theta_sigma = TRUE)
  )
  expect_equal(tail(got$score, 2L), reference(got$V, 0.4, sigma), tolerance = 1e-6)
})
