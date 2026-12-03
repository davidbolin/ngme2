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

test_that("auto-started decay changes SGLD draws after its checkpoint", {
  fit <- sgld_test_fit(0L)
  run <- function(alpha) {
    compute_ngme_sgld_samples(
      fit, iterations = 160, n_parallel_chain = 2, burnin = 0, seed = 37,
      optimizer = sgld(stepsize = 1e-5), schedule_auto_start = TRUE,
      alpha = alpha, t0 = 10, iters_per_check = 20, n_conv_batch = 1,
      schedule_arm_z = 1e6
    )
  }
  slow <- run(0.55)
  fast <- run(0.95)
  expect_identical(slow$.iter, rep(1:161, 2))
  # Two checkpoints of four sub-batches each supply the eight required
  # history points. The initial state and the first 40 updates match.
  before <- slow$.iter <= 41
  expect_equal(as.matrix(slow[before, ]), as.matrix(fast[before, ]))
  expect_gt(max(abs(slow$mu[!before] - fast$mu[!before])), 1e-8)
})

test_that("SGLD preserves each chain's fixed effects across coordinate settings", {
  withr::local_seed(16)
  dat <- data.frame(x = seq(3, 12, length.out = 24), y = rnorm(24))
  for (standardize in c(FALSE, TRUE)) {
    fit <- ngme(y ~ x, data = dat, family = noise_nig(mu = -0.4, nu = 2),
      control_opt = control_opt(iterations = 8, burnin = 0, seed = 19,
        optimizer = adam(stepsize = 0.002), n_parallel_chain = 2,
        standardize_fixed = standardize, nig_param_std = 3L, polish_iterations = 0,
        warn_no_convergence = FALSE))
    previous <- ngme_sgld_samples(fit)
    run <- function(...) compute_ngme_sgld_samples(fit, iterations = 2, burnin = 0,
      nig_param_std = 0L, n_parallel_chain = 2, seed = 13,
      optimizer = sgld(stepsize = 1e-6), ...)
    inherited <- run()
    expect_identical(attr(inherited, "refit_control_opt")$standardize_fixed, standardize)
    for (draws in list(inherited, run(standardize_fixed = !standardize))) {
      expect_equal(as.matrix(draws[draws$.iter == 1L, -(1:3)]),
                   as.matrix(previous[previous$.iter == 9L, -(1:3)]),
                   ignore_attr = TRUE, tolerance = 1e-10)
    }
  }
})

test_that("changing nu bounds preserves model-scale chain starts", {
  withr::local_seed(22)
  dat <- data.frame(t = 1:24, y = rnorm(24))
  fit_model <- function(mode, bound, start = NULL) {
    ngme(y ~ 0 + f(t, name = "ar", model = ar1(),
                   noise = noise_nig(nu = bound + 6, nu_lower_bound = bound)),
         data = dat, family = noise_nig(nu = bound + 7, nu_lower_bound = bound), start = start,
         control_opt = control_opt(optimizer = adam(stepsize = 0.001), iterations = 4,
           burnin = 0, seed = 13, n_parallel_chain = 2, nig_param_std = mode,
           warn_no_convergence = FALSE, polish_iterations = 0))
  }
  old <- fit_model(3L, 0)
  for (settings in list(c(0L, 1), c(0L, 2), c(3L, 0))) {
    new <- fit_model(settings[1], settings[2], old)
    prev <- ngme_sgld_samples(old)
    draws <- ngme_sgld_samples(new)
    expect_equal(draws$.iter, rep(1:5, 2))
    expect_equal(as.matrix(draws[draws$.iter == 1, -(1:3)]),
                 as.matrix(prev[prev$.iter == 5, -(1:3)]),
                 ignore_attr = TRUE, tolerance = 1e-10)
    old <- new
  }
  # Pick a bound that the pooled estimate satisfies but at least one
  # individual chain cannot represent.
  last <- draws[draws$.iter == 5, ]
  minimum <- min(last[["nu (ar)"]], last$nu)
  pooled <- min(ngme_result(old)$ar$nu, ngme_result(old)$data$nu)
  expect_lt(minimum, pooled)
  expect_error(fit_model(0L, (minimum + pooled) / 2, old), "must exceed the new nu_lower_bound")

  # Also seed from the fitted native parameters when per-chain starts are absent.
  attr(old, "chain_params") <- NULL
  new <- fit_model(0L, 1, old)
  draws <- ngme_sgld_samples(new)
  expect_equal(draws[["nu (ar)"]][1], ngme_result(old)$ar$nu)
  expect_equal(draws$nu[1], ngme_result(old)$data$nu)
  old$replicates[[1]]$noise$theta_nu <- log(0.5)
  expect_error(fit_model(0L, 1, old), "must exceed the new nu_lower_bound")
  varying <- noise_nig(B_nu = cbind(1, c(-1, 1)), theta_nu = c(log(2), 0.1))
  target <- varying
  target$nu_lower_bound <- 1
  expect_error(ngme_start_noise(target, varying), "intercept-only nu basis")
})

test_that("both trajectory accessors report the same latent NIG model parameters", {
  for (mode in 0:3) {
    fit <- sgld_test_fit(mode)
    traj <- get_trajectories(fit, "ar")
    trace <- get_trace_trajectories(fit, "ar")$trajectories
    expect_equal(lapply(traj, unname), lapply(trace, unname))
    expect_equal(traj$mu[1, 1], -0.4)
  }
})

test_that("batch inference propagates the joint NIG map and its cross-covariances", {
  fit <- sgld_test_fit(3L)
  # Closed-form mode-3 model parameters and Jacobian independent of the
  # batch-estimation code and its native-to-model Jacobian composition.
  reference <- function(x) {
    sd <- exp(x[2])
    psi <- tanh(x[3])
    q <- 1 + abs(psi)
    mu <- sd * psi * q * exp(-x[4] / 2)
    sigma <- sd / cosh(x[3])
    nu <- q^2 * exp(-x[4])
    a <- tanh(x[1] / 2)
    est <- c(a, mu, sigma, nu)
    J <- diag(length(x))
    J[1, 1] <- (1 - a^2) / 2
    J[2, 2:4] <- c(mu, sd * (1 + 2 * abs(psi)) * (1 - psi^2) * exp(-x[4] / 2), -mu / 2)
    J[3, 2:4] <- c(sigma, -sigma * psi, 0)
    J[4, 2:4] <- c(0, 2 * q * sign(psi) * (1 - psi^2) * exp(-x[4]), -nu)
    if (length(x) == 7) {
      est <- c(est, x[5], exp(x[6:7]))
      diag(J)[6:7] <- exp(x[6:7])
    }
    list(est = unname(est), J = unname(J))
  }
  for (component in c("ar", "all")) {
    raw <- ngme_batch_ci(fit, component, M = 2, drop_burnin = FALSE, apply_transform = FALSE)
    ci <- ngme_batch_ci(fit, component, M = 2, drop_burnin = FALSE)
    expected <- reference(raw$estimates)
    cov <- expected$J %*% raw$covariance %*% t(expected$J)
    se <- sqrt(diag(cov) / (raw$n_eff * raw$n_chains))
    expect_equal(unname(ci$estimates), expected$est)
    expect_equal(unname(ci$covariance), unname(cov))
    expect_equal(unname(ci$conf_int), cbind(expected$est - ci$z_value * se,
                                            expected$est + ci$z_value * se))
    for (i in seq_along(ci$chain_results)) {
      cr <- ci$chain_results[[i]]
      ref <- raw$chain_results[[i]]
      chain <- reference(ref$mean)
      expect_equal(unname(cr$mean), chain$est)
      expect_equal(unname(cr$covariance), unname(chain$J %*% ref$covariance %*% t(chain$J)))
      expect_equal(unname(cr$batch_means),
                   unname(t(apply(ref$batch_means, 1, function(x) reference(x)$est))))
    }
  }
})

test_that("near-zero NIG skewness retains its contribution to nu uncertainty", {
  for (mode in 2:3) {
    fit <- sgld_test_fit(mode)
    for (skew in c(-1e-8, 1e-8, 0)) {
      latent <- fit$replicates[[1]]$models$ar
      path <- lapply(attr(latent, "lat_traj"), function(x) {
        x[2:4, ] <- 0
        x[3, ] <- skew + c(-1, 1, rep(0, 7)) / 1024
        x
      })
      attr(fit$replicates[[1]]$models$ar, "lat_traj") <- path
      raw <- ngme_batch_ci(fit, "ar", M = 2, drop_burnin = FALSE, apply_transform = FALSE)
      ci <- ngme_batch_ci(fit, "ar", M = 2, drop_burnin = FALSE)
      expect_gt(raw$covariance[3, 3], 0)
      if (skew == 0) {
        expect_equal(raw$estimates[[3]], 0)
        expect_true(all(is.na(ci$conf_int["nu", ])))
        expect_true(all(is.finite(ci$conf_int["mu", ])))
        expect_equal(ci$estimates[["nu"]], 1)
      } else {
        w <- if (mode == 3L) skew else asinh(skew)
        dw <- if (mode == 3L) 1 else 1 / sqrt(1 + skew^2)
        dnu <- 2 * (1 + abs(tanh(w))) * sign(w) * dw / cosh(w)^2
        expect_equal(ci$covariance[4, 4] / raw$covariance[3, 3], dnu^2)
        dsigma <- -tanh(w) * dw / cosh(w)
        expect_equal(ci$covariance[4, 3] / raw$covariance[3, 3], dnu * dsigma,
                     tolerance = 1e-8)
        expect_equal(sign(ci$covariance[2, 4]), sign(skew))
      }
    }
  }
})

test_that("fixed-length SGLD uses measured drift for trend-triggered step sizes", {
  withr::local_seed(72)
  d <- data.frame(y = rnorm(25))
  fit <- ngme(y ~ 1, data = d, control_opt = control_opt(
    optimizer = adam(stepsize = 0.001), iterations = 4, burnin = 0, seed = 8,
    n_parallel_chain = 2, polish_iterations = 0, warn_no_convergence = FALSE))
  run <- function(gamma, limit, checks) {
    samples <- compute_ngme_sgld_samples(fit, control_opt = control_opt(
      optimizer = sgld(stepsize = 1e-4), iterations = 100, burnin = 0, seed = 27,
      stepsize_control = stepsize_control(decay = stepsize_decay("trend", gamma = gamma)),
      n_parallel_chain = 2, iters_per_check = 5, n_min_batch = 2, n_slope_check = 3,
      trend_std_conv_check = checks, R_hat_conv_check = checks, conv_criterion = "drift",
      trend_rel_lim = limit, max_R_hat = 0, warn_no_convergence = FALSE))
    expect_identical(samples$.iter, rep(1:101, 2))
    as.matrix(samples[, -(1:3), drop = FALSE])
  }
  for (checks in c(FALSE, TRUE)) {
    mild <- run(0.9, 1e8, checks)
    strong <- run(0.1, 1e8, checks)
    before <- rep(1:101 <= 16, 2)
    expect_equal(mild[before, ], strong[before, ])
    expect_gt(max(abs(mild - strong)), 1e-5)
  }
  expect_equal(run(0.1, 0, FALSE), run(0.9, 0, FALSE))
})

nu_restart <- function(bound, chains, old = NULL) {
  d <- data.frame(y = sin(1:16))
  ngme(y ~ 1, data = d, family = noise_nig(nu = bound + 2, nu_lower_bound = bound),
    start = old, control_opt = control_opt(optimizer = adam(stepsize = 1e-5),
      iterations = 2, burnin = 0, seed = 27, nig_param_std = 0L,
      n_parallel_chain = chains, polish_iterations = 0, warn_no_convergence = FALSE))
}

test_that("only selected chain starts must fit the measurement nu bounds", {
  old <- nu_restart(0, 2)
  attr(old, "chain_params")[, 3] <- log(c(4.0615, 2.1384))
  old$replicates[[1]]$noise$theta_nu <- log(3.1)
  for (bound in c(2.5428, 3.5)) {
    first <- ngme_sgld_samples(nu_restart(bound, 1, old))
    expect_equal(first$nu[1], 4.0615)
    expect_error(nu_restart(bound, 2, old), "must exceed the new nu_lower_bound")
  }
})

test_that("rebased measurement nu respects the native upper limit", {
  old <- nu_restart(5000, 2)
  attr(old, "chain_params")[, 3] <- log(c(7500, 3000))
  old$replicates[[1]]$noise$theta_nu <- log(5000)
  expect_error(nu_restart(1000, 1, old), "measurement nu.*10000")
  expect_equal(ngme_sgld_samples(nu_restart(2500, 1, old))$nu[1], 12500)
  attr(old, "chain_params") <- NULL
  old$replicates[[1]]$noise$theta_nu <- log(7500)
  expect_error(nu_restart(1000, 1, old), "measurement nu.*10000")
})

test_that("continuing on a changed design preserves each chain's raw fixed effects", {
  withr::local_seed(42)
  d <- data.frame(x = rnorm(20, 2), z = rnorm(20))
  d$y <- 3 + 2 * d$x - d$z + rnorm(20)
  shifted <- transform(d, x = x + 10, z = 3 * z - x)
  refit <- function(data, standardize, old = NULL) {
    ngme(y ~ x + z, data = data, start = old, control_opt = control_opt(
      optimizer = adam(stepsize = 0.001), iterations = 4, burnin = 0, seed = 22,
      n_parallel_chain = 2, standardize_fixed = standardize, polish_iterations = 0,
      warn_no_convergence = FALSE))
  }
  for (from in c(FALSE, TRUE)) {
    old <- refit(d, from)
    prev <- ngme_sgld_samples(old)
    for (to in c(FALSE, TRUE)) {
      new <- ngme_sgld_samples(refit(shifted, to, old))
      initial <- new$.iter == max(new$.iter) - 4L
      expect_equal(as.matrix(new[initial, -(1:3)]), as.matrix(prev[prev$.iter == 5, -(1:3)]),
                   ignore_attr = TRUE, tolerance = 1e-10)
    }
  }
})

test_that("warm starts can build a model without continuing its chains", {
  d <- data.frame(x = 1:12, y = sin(1:12))
  d$z <- d$x
  fit <- ngme(y ~ x, data = d, control_opt = control_opt(
    iterations = 3, burnin = 0, n_parallel_chain = 2, seed = 22,
    polish_iterations = 0, warn_no_convergence = FALSE))
  rebuilt <- ngme(y ~ z, data = d, start = fit, control_opt = control_opt(estimation = FALSE))
  expect_named(rebuilt$replicates[[1]]$feff, c("(Intercept)", "z"))
  expect_null(attr(rebuilt, "chain_params"))
})

test_that("fixed-effect histories follow their names across formula reordering", {
  withr::local_seed(42)
  d <- data.frame(x = rnorm(24), z = rnorm(24))
  d$y <- 1 + 3 * d$x - 2 * d$z + rnorm(24, sd = 0.1)
  ctrl <- control_opt(optimizer = adam(stepsize = 0.001), iterations = 3,
    burnin = 0, n_parallel_chain = 2, seed = 22,
    polish_iterations = 0, warn_no_convergence = FALSE)
  old <- ngme(y ~ x + z, data = d, control_opt = ctrl)
  new <- ngme(y ~ z + x, data = d, start = old, control_opt = ctrl)
  previous <- ngme_sgld_samples(old)
  combined <- ngme_sgld_samples(new)[names(previous)]
  for (chain in 1:2) {
    before <- as.matrix(previous[previous$.chain == chain, -(1:3)])
    after <- as.matrix(combined[combined$.chain == chain, -(1:3)])
    expect_equal(unname(after[1:4, ]), unname(before))
    expect_equal(unname(after[5, ]), unname(before[4, ]))
  }
  expect_equal(attr(attr(new$replicates[[1]], "block_traj"), "n_prev_iters"), 4L)

  ctrl$continue_chains <- FALSE
  restarted <- ngme(y ~ z + x, data = d, start = old, control_opt = ctrl)
  expect_identical(ngme_sgld_samples(restarted)$.iter, rep(1:4, 2))
})

test_that("NIG traces preserve native parameters even at extreme skewness", {
  dat <- data.frame(t = 1:12, y = sin(1:12))
  cases <- expand.grid(mode = 2:3, mu = c(-0.7, 0.7), sigma = c(1, 1e-8))
  for (i in seq_len(nrow(cases))) {
    case <- cases[i, ]
    initial <- c(mu = case$mu, sigma = case$sigma, nu = 1)
    noise <- noise_nig(mu = case$mu, sigma = case$sigma, nu = 1)
    ctrl <- control_opt(optimizer = adam(stepsize = 1e-15), iterations = 1,
      burnin = 0, n_parallel_chain = 1, seed = 1, nig_param_std = case$mode)
    fits <- list(
      general = ngme(y ~ 0, data = dat, family = noise, control_opt = ctrl),
      ar = ngme(y ~ 0 + f(t, name = "ar", model = ar1(), noise = noise),
                data = dat, control_opt = ctrl)
    )
    for (name in names(fits)) {
      fit <- fits[[name]]
      block <- if (name == "general") "data" else name
      fitted <- unlist(ngme_result(fit)[[block]][names(initial)], use.names = FALSE)
      trace <- get_trace_trajectories(fit, name)$trajectories[names(initial)]
      first <- vapply(trace, function(x) x[1, 1], numeric(1))
      last <- vapply(trace, function(x) x[2, 1], numeric(1))
      # Relative errors check sigma on its own scale, including when it is 1e-8.
      expect_equal(unname(first / initial), rep(1, 3), tolerance = 1e-10)
      expect_equal(unname(last / fitted), rep(1, 3), tolerance = 1e-10)
    }
  }
})

test_that("the analytic NIG Jacobian agrees with finite differences away from symmetry", {
  for (mode in 1:3) {
    for (skew in c(-0.3, 0.4)) {
      theta <- c(log(1.4), skew, -0.2)
      native <- function(x) drop(ngme_nig_std_to_native(matrix(x, ncol = 1), mode))
      J <- ngme_nig_native_jacobian(theta, native(theta), mode)
      expected <- vapply(seq_along(theta), function(i) {
        h <- diag(3)[, i] * 1e-5
        (native(theta + h) - native(theta - h)) / 2e-5
      }, numeric(3))
      expect_equal(unname(J), unname(expected), tolerance = 1e-8)
    }
  }
})
