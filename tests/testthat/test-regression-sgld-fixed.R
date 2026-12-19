test_that("SGLD retains fixed operator and regression coefficients across refits", {
  dat <- data.frame(y = sin(1:12), t = 1:12)
  fit <- ngme(
    y ~ 1 + f(t, model = ar1(rho = 0.375), name = "field", fix_K = TRUE),
    data = dat, family = noise_normal(),
    control_ngme = control_ngme(beta_init = 1.25, fix_beta = TRUE),
    control_opt = control_opt(
      optimizer = sgld(0.001), stepsize_control = poly_decay(t0 = 10),
      iterations = 5, iters_per_check = 5, burnin = 0, polish_iterations = 0,
      n_parallel_chain = 2, start_sd = 0.1, seed = 233, warn_no_convergence = FALSE
    )
  )
  draws <- ngme_sgld_samples(fit, name = "all")
  expect_equal(draws[["rho (field)"]], rep(0.375, nrow(draws)))
  expect_equal(draws[["(Intercept)"]], rep(1.25, nrow(draws)))
  expect_gt(sd(draws[["sigma (field)"]]), 0)

  # A saved chain from an older fit may contain noise in the fixed slots.
  attr(fit, "chain_params")[, c(1, 4)] <- -1
  resumed <- compute_ngme_sgld_samples(
    fit, iterations = 5, iters_per_check = 5, burnin = 0, n_parallel_chain = 2,
    optimizer = sgld(0.001), seed = 233, name = "all", apply_transform = FALSE
  )
  raw_rho <- 2 * atanh(0.375)
  expect_equal(resumed[["rho (field)"]], rep(raw_rho, nrow(resumed)))
  expect_equal(resumed[["(Intercept)"]], rep(1.25, nrow(resumed)))
  endpoints <- attr(attr(resumed, "refit"), "chain_params")
  expect_equal(endpoints[, 1], rep(raw_rho, 2))
  expect_equal(endpoints[, 4], rep(1.25, 2))
})

test_that("SGLD respects partial ARMA fixing without freezing the free coefficient", {
  dat <- data.frame(y = sin(1:12), t = 1:12)
  fit <- ngme(
    y ~ 0 + f(t, model = arma(ar = 0.25, ma = -0.4, fix_ma = TRUE), name = "field"),
    data = dat, family = noise_normal(),
    control_opt = control_opt(
      optimizer = sgld(0.001), stepsize_control = poly_decay(t0 = 10),
      iterations = 5, iters_per_check = 5, burnin = 0, polish_iterations = 0,
      n_parallel_chain = 2, start_sd = 0.1, seed = 233, warn_no_convergence = FALSE
    )
  )
  draws <- ngme_sgld_samples(fit, name = "all")
  expect_equal(draws[["ma1 (field)"]], rep(-0.4, nrow(draws)))
  expect_gt(sd(draws[["ar1 (field)"]][draws$.chain == 1]), 0)
})
