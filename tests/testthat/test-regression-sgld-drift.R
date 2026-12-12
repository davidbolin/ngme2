# Start from the same parameters and use the same normal innovation for all
# temperatures. One step has the form a + h T grad(log |J|) + sqrt(T) z.
nig_step <- function(mode, optimizer, strategy = "all", lower = 0) {
  dat <- data.frame(id = rep(1:2, c(5, 8)), x = sequence(c(5, 8)))
  dat$y <- c(1, 0, 1, 2, 3, 4, 3, 2)[dat$x]
  fit <- ngme(
    y ~ 0 + f(x, model = ar1(rho = 0.3),
              noise = noise_nig(mu = 0.5, sigma = 1, nu = 1.2, nu_lower_bound = lower)),
    data = dat, replicate = ~id,
    family = noise_nig(mu = -0.3, sigma = 0.7, nu = 1.1, nu_lower_bound = lower),
    control_opt = control_opt(
      optimizer = optimizer, stepsize_control = poly_decay(burnin_iter = 1),
      sampling_strategy = strategy, nig_param_std = mode,
      iterations = 1, iters_per_check = 1, burnin = 2, polish_iterations = 0,
      n_parallel_chain = 1, seed = 321, start_sd = 0, warn_no_convergence = FALSE
    ),
    control_ngme = control_ngme(n_gibbs_samples = 2, post_burnin = 1, n_post_samples = 2)
  )
  drop(attr(fit, "chain_params"))
}

# Independent reference from the determinant of the R transformation Jacobian.
nig_log_det_grad <- function(native, mode) {
  theta <- drop(ngme_nig_native_to_std(matrix(native, 3), mode))
  log_det <- function(t) {
    u <- drop(ngme_nig_std_to_native(matrix(t, 3), mode))
    log(abs(det(ngme_nig_native_jacobian(t, u, mode))))
  }
  h <- 1e-5
  apply(diag(h, 3), 2, function(d) (log_det(theta + d) - log_det(theta - d)) / (2 * h))
}

test_that("SGLD adds one temperature-scaled log-Jacobian score per active NIG triple", {
  h <- 1e-6
  for (mode in 1:3) {
    expected <- c(0, nig_log_det_grad(c(0.5, 0, log(1.2)), mode),
                  nig_log_det_grad(c(-0.3, log(0.7), log(1.1)), mode))
    for (strategy in c("all", "ws")) {
      step <- function(temp) nig_step(mode, sgld(h, temperature = temp), strategy)
      zero <- step(0)
      expect_equal(zero, nig_step(mode, sgd(h), strategy), tolerance = 1e-12)
      # Cancel the common drift and the innovation, leaving half the correction.
      correction <- 2 * (step(1) - 2 * step(0.25) + zero) / h
      expect_equal(correction, expected, tolerance = 1e-7)
    }
  }
})

test_that("shifted nu stays in native coordinates during SGLD", {
  opt <- sgld(1e-6)
  expect_equal(nig_step(3, opt, lower = 0.1), nig_step(0, opt, lower = 0.1))
})

test_that("clipped_steps counts updates once per chain without storing trajectories", {
  run <- function(clip, limit) {
    fit <- ngme(
      y ~ 1, data = data.frame(y = 1:8), family = noise_normal(sigma = 1),
      control_opt = control_opt(
        optimizer = sgd(1e-5), iterations = 4, iters_per_check = 2, burnin = 0,
        step_clip = clip, max_absolute_step = limit, store_traj = FALSE,
        n_parallel_chain = 2, seed = 10, start_sd = 0, polish_iterations = 0,
        warn_no_convergence = FALSE
      ),
      control_ngme = control_ngme(beta_init = 0, n_gibbs_samples = 1,
                                  post_burnin = 1, n_post_samples = 2)
    )
    attr(fit, "clipped_steps")
  }
  for (clip in c("value", "norm", "adaptive")) {
    expect_identical(run(clip, 1e-10), c(4L, 4L))
    expect_identical(run(clip, 1), c(0L, 0L))
  }
})

test_that("Langevin noise alone does not count as a clipped update", {
  # At beta = 0 the balanced responses give zero drift.
  fit <- ngme(
    y ~ 1, data = data.frame(y = c(-1, 1)),
    family = noise_normal(theta_sigma = 0, fix_theta_sigma = TRUE),
    control_opt = control_opt(
      optimizer = sgld(1e-5), stepsize_control = poly_decay(), max_absolute_step = 1e-10,
      iterations = 1, iters_per_check = 1, burnin = 0, polish_iterations = 0,
      n_parallel_chain = 1, seed = 321, start_sd = 0, warn_no_convergence = FALSE
    ),
    control_ngme = control_ngme(beta_init = 0, n_gibbs_samples = 1,
                                post_burnin = 1, n_post_samples = 2)
  )
  expect_gt(abs(drop(attr(fit, "chain_params"))), 1e-10)
  expect_identical(attr(fit, "clipped_steps"), 0L)
})
