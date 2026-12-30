# Use one zero-temperature step to observe the score conditional on the
# same mixing draw the optimizer used. Two chains retain per-chain states.
check_fixed_score <- function(eps, rb = TRUE, loading = rep(1, 4)) {
  dat <- data.frame(t = c(1, 2, 4, 5), x = c(-2, -1, 1, 2),
                    y = c(1.1, -0.3, 2.2, 0.7))
  rho <- 0.4
  mu <- 0.7
  sigma <- 0.8
  beta <- c(0.4, -0.2)
  A <- diag(5)[dat$t, ] * loading
  h <- 1e-7
  fit <- ngme(
    y ~ 1 + x + f(t, model = ar1(rho = rho), A = A,
                  noise = noise_nig(mu = mu, sigma = sigma, nu = 2)),
    data = dat, family = noise_normal(sigma = eps), prior_beta = prior_none(),
    control_ngme = control_ngme(beta_init = beta, n_gibbs_samples = 1,
                                post_burnin = 1, n_post_samples = 2),
    control_opt = control_opt(
      optimizer = sgld(h, temperature = 0), stepsize_control = poly_decay(burnin_iter = 1),
      rao_blackwellization = rb, standardize_fixed = FALSE, start_sd = 0,
      n_parallel_chain = 2, max_num_threads = 1, seed = 344,
      iterations = 1, iters_per_check = 1, burnin = 0, polish_iterations = 0,
      warn_no_convergence = FALSE
    )
  )
  expect_equal(sum(attr(fit, "clipped_steps")), 0)
  X <- cbind(1, dat$x)
  states <- attr(fit, "chain_outputs")
  for (i in 1:2) {
    field <- states[[i]][[1]]$models[[1]]
    if (rb) {
      # Independently integrate out W in observation space.
      v <- drop(field$V)
      K <- diag(5)
      K[1, 1] <- sqrt(1 - rho^2)
      K[cbind(2:5, 1:4)] <- -rho
      B <- A %*% solve(K)
      C <- B %*% diag(sigma^2 * v) %*% t(B) + diag(eps^2, nrow(dat))
      resid <- dat$y - X %*% beta - B %*% (mu * (v - 1))
      score <- solve(C, resid)
    } else {
      score <- (dat$y - X %*% beta - A %*% field$W) / eps^2
    }
    expected <- drop(crossprod(X, score))
    observed <- (tail(attr(fit, "chain_params")[i, ], 2) - beta) / h
    expect_equal(observed, expected, tolerance = 1e-7, ignore_attr = TRUE)
  }
}

test_that("Rao-Blackwell fixed-effect scores stay accurate with tiny measurement noise", {
  check_fixed_score(1e-10)
  check_fixed_score(1e-8, loading = c(2, -0.5, 1, -2))
  check_fixed_score(0.3)
})

test_that("without Rao-Blackwellization the fixed-effect score uses the draw", {
  check_fixed_score(1e-5, rb = FALSE)
})

test_that("repeated observations retain their within-time score contrast", {
  # Both observations share W at time 1. Their difference removes W exactly.
  dat <- data.frame(t = c(1, 1, 2, 3), x = c(1, -1, 0, 0), y = c(1, 0, 2, -1))
  eps <- 1e-6
  h <- 0.01 * eps^2
  fit <- ngme(
    y ~ 0 + x + f(t, model = ar1(rho = 0.3)), data = dat,
    family = noise_normal(sigma = eps), prior_beta = prior_none(),
    control_ngme = control_ngme(beta_init = 0, n_gibbs_samples = 1,
                                post_burnin = 1, n_post_samples = 2),
    control_opt = control_opt(
      optimizer = sgld(h, temperature = 0), stepsize_control = poly_decay(burnin_iter = 1),
      rao_blackwellization = TRUE, standardize_fixed = FALSE, start_sd = 0,
      n_parallel_chain = 1, seed = 123, iterations = 1, iters_per_check = 1,
      burnin = 0, polish_iterations = 0, warn_no_convergence = FALSE
    )
  )
  expect_equal(tail(drop(attr(fit, "chain_params")), 1), h / eps^2,
               tolerance = 1e-9, ignore_attr = TRUE)
})
