sgld_test_fit <- function(mode, store = TRUE) {
  withr::local_seed(10)
  dat <- data.frame(t = 1:24, y = rnorm(24))
  ngme(
    y ~ 0 + f(t, name = "ar", model = ar1(),
              noise = noise_nig(mu = -0.4, sigma = 1.2, nu = 2)),
    data = dat, family = noise_nig(mu = 0.3, sigma = 0.8, nu = 1.4),
    control_opt = control_opt(
      optimizer = adam(stepsize = 0.001), iterations = 8, burnin = 2,
      n_parallel_chain = 2, seed = 15, nig_param_std = mode,
      polish_iterations = 0, warn_no_convergence = FALSE, store_traj = store
    ),
    control_ngme = control_ngme(n_gibbs_samples = 1, n_post_samples = 2)
  )
}

# The C++ fit returns native parameters for each chain independently of the
# trajectory code. With no polish these also describe its last stored state.
native_nig <- function(output) {
  c(output$theta_mu, exp(output$theta_sigma), exp(output$theta_nu))
}

test_that("NIG traces and SGLD starts agree with native per-chain outputs", {
  for (mode in 0:3) {
    fit <- sgld_test_fit(mode)
    out <- attr(fit, "chain_outputs")
    field <- fit$replicates[[1]]$models$ar
    traces <- get_trace_trajectories(fit, "ar")$trajectories
    raw <- get_trace_trajectories(fit, "ar", apply_transform = FALSE)$trajectories
    draws <- ngme_sgld_samples(fit, name = "ar")
    plotted <- traceplot(fit, "ar")$layers[[1]]$data
    for (j in 1:2) {
      native <- native_nig(out[[j]][[1]]$models[[1]])
      expect_equal(unname(vapply(traces[2:4], function(x) x[9, j], 0.0)), native)
      expect_equal(as.numeric(draws[draws$.chain == j & draws$.iter == 9, 5:7]), native)
      expect_equal(as.numeric(raw$mu[, j]), as.numeric(attr(field, "lat_traj")[[j]][2, ]))
    }
    for (nm in c("mu", "sigma", "nu")) {
      expect_equal(plotted$value[plotted$parameter == nm], as.vector(traces[[nm]]))
    }

    # Preserve all seven parameters, including the measurement NIG triple.
    # The third chain recycles chain 1, which has a different state to chain 2.
    for (dest in unique(c(0L, 3L, (mode + 1L) %% 4L))) {
      s <- compute_ngme_sgld_samples(
        fit, nig_param_std = dest, iterations = 3, burnin = 0,
        n_parallel_chain = 3, optimizer = sgld(stepsize = 1e-6), seed = 99
      )
      starts <- s[s$.iter == 1L, , drop = FALSE]
      for (j in 1:3) {
        last <- out[[c(1, 2, 1)[j]]][[1]]
        expected <- c(tanh(last$models[[1]]$theta_K / 2),
                      native_nig(last$models[[1]]), native_nig(last$noise))
        expect_equal(as.numeric(starts[j, 4:10]), expected, tolerance = 1e-10)
      }
    }
  }
})

test_that("SGLD burn-in and thinning index only the current fixed-length run", {
  fit <- sgld_test_fit(3L)
  no_history <- sgld_test_fit(3L, store = FALSE)
  ctl <- control_opt(
    optimizer = sgld(stepsize = 1e-6), stepsize_control = poly_decay(),
    n_parallel_chain = 2, iterations = 100,
    iters_per_check = 5, n_conv_batch = 1, conv_criterion = "drift",
    R_hat_conv_check = TRUE, max_R_hat = 1e8, trend_std_conv_check = FALSE,
    polish_iterations = 100, burnin = 0, seed = 21, nig_param_std = 3L
  )
  for (continue in c(TRUE, FALSE)) {
    ctl$continue_chains <- continue
    run <- function(x) compute_ngme_sgld_samples(
      x, control_opt = ctl, burnin_iter = 5, thinning = 3, combine_chains = FALSE
    )
    draws <- run(fit)
    control <- run(no_history)
    path <- attr(attr(draws, "refit")$replicates[[1]], "block_traj")
    expect_equal(unname(vapply(path, ncol, integer(1))), c(101L, 101L))
    expect_null(attr(path, "n_prev_iters"))
    # Compare every retained parameter and index, independently of history storage.
    for (j in 1:2) {
      expect_identical(draws[[j]]$.iter, seq.int(6L, 101L, by = 3L))
      expect_equal(draws[[j]], control[[j]])
    }
  }
})

test_that("SGLD inherits the NIG mode and warns only for explicit batch counts", {
  fit <- sgld_test_fit(0L)
  withr::local_options(ngme2.n_batch_deprecated_warned = FALSE)
  run <- function(...) compute_ngme_sgld_samples(
    fit, iterations = 10, burnin = 0, n_parallel_chain = 2, seed = 6,
    burnin_iter = 5, optimizer = sgld(stepsize = 1e-6), ...
  )
  expect_no_warning(s <- run())
  expect_equal(attr(s, "refit_control_opt")$nig_param_std, 0L)
  expect_equal(s$.iter, rep(6:11, 2))
  expect_warning(explicit <- run(n_batch = 20), "n_batch is deprecated")
  expect_identical(as.matrix(s), as.matrix(explicit))
  expect_no_warning(run(n_batch = 20))
  options(ngme2.n_batch_deprecated_warned = FALSE)
  expect_warning(run(control_opt = attr(s, "refit_control_opt"), n_batch = 7),
                 "n_batch is deprecated")
})

test_that("a direct continuation converts only active NIG blocks", {
  withr::local_seed(9)
  dat <- data.frame(t = 1:24, y = rnorm(24))
  formula <- y ~ 0 +
    f(t, name = "fixed", model = ar1(), noise = noise_nig(mu = -1, fix_theta_mu = TRUE)) +
    f(t, name = "free", model = ar1(), noise = noise_nig(mu = 0.4))
  fit_model <- function(mode, start = NULL) {
    ngme(formula, data = dat, family = noise_nig(nu_lower_bound = 0.1),
         start = start, control_opt = control_opt(
           optimizer = adam(stepsize = 0.001), seed = 13, n_parallel_chain = 1,
           iterations = 4, burnin = 1, nig_param_std = mode
         ))
  }
  old <- fit_model(3L)
  old_end <- ngme_sgld_samples(old)[5, ]
  expect_false("mu (fixed)" %in% names(old_end))
  expect_equal(old_end[["sigma (fixed)"]], ngme_result(old)$fixed$sigma)
  expect_equal(old_end[["nu"]], ngme_result(old)$data$nu)
  new <- fit_model(0L, old)
  draws <- ngme_sgld_samples(new)
  expect_equal(draws$.iter, 1:5)
  expect_equal(as.numeric(draws[1, -(1:3)]), as.numeric(old_end[, -(1:3)]))
  expect_equal(ngme_sgld_samples(fit_model(0L, new))$.iter, 1:10)
})
