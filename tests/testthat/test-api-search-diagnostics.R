fit_search_diagnostics <- function(iterations, n_conv_batch = 1, ...) {
  ngme(y ~ 1 + f(i, model = ar1(), noise = noise_normal()),
    data = data.frame(y = sin(seq_len(24)), i = seq_len(24)),
    control_opt = control_opt(seed = 37, burnin = 2, iterations = iterations,
      n_parallel_chain = 2, max_num_threads = 1, polish_iterations = 0,
      R_hat_conv_check = FALSE, n_conv_batch = n_conv_batch, ...))
}

test_that("the final search report describes the criteria used", {
  fit <- fit_search_diagnostics
  expect_warning(fit(5), "insufficient stationarity history")
  default <- capture.output(fit(300, stationarity_ratio_lim = 1e6))
  expect_true(any(grepl("stationarity move/reference=", default, fixed = TRUE)))
  expect_false(any(grepl("R_hat|std/mean|slope", default)))
  expect_warning(fit(100, stationarity_ratio_lim = 0, stationarity_dir_lim = 0),
                 "\\(stationarity\\)")
  expect_warning(fit(100, stationarity_ratio_lim = 1e6, n_conv_batch = 10),
                 "of 10 consecutive checkpoints passed")
  expect_warning(fit(100, conv_criterion = "drift", trend_rel_lim = 1e6,
                     mc_se_lim = 1e-12, max_stepsize_decays = 0),
                 "MC precision")
  drift <- capture.output(fit(150, conv_criterion = "drift", trend_rel_lim = 1e6,
                              mc_se_conv_check = FALSE))
  expect_true(any(grepl("drift/100=", drift, fixed = TRUE)))
  expect_false(any(grepl("stationarity|std/mean|MC error", drift)))
})

test_that("drift warnings identify each failing check", {
  drift_fit <- function(...) {
    fit_search_diagnostics(100, conv_criterion = "drift", mc_se_conv_check = FALSE, ...)
  }
  expect_warning(drift_fit(trend_rel_lim = 0), "[(]drift/100[)]")
  expect_warning(drift_fit(trend_rel_lim = Inf, use_std_check = TRUE, std_lim = 0),
                 "[(]std/mean[)]")
  expect_warning(drift_fit(trend_rel_lim = 0, use_std_check = TRUE, std_lim = 0),
                 "[(]drift/100, std/mean[)]")
})

test_that("MC precision alone leaves the drift search at its fixed budget", {
  expect_no_warning(fit <- fit_search_diagnostics(100, conv_criterion = "drift",
    trend_std_conv_check = FALSE, mc_se_conv_check = TRUE, mc_se_lim = 1e-12))
  paths <- attr(fit$replicates[[1]], "block_traj")
  expect_equal(vapply(paths, ncol, integer(1)), rep(101L, 2))
})

test_that("flat directions report both the final movement and the exclusion", {
  output <- capture.output(fit <- fit_search_diagnostics(300, stationarity_ratio_lim = 0,
    stationarity_min_checks = 2, stationarity_dir_lim = 2))
  flat <- grep("flat direction", output, value = TRUE, fixed = TRUE)
  expect_gt(length(flat), 0)
  expect_true(all(grepl("move/reference=[0-9.eE+-]+ [(]flat direction, excluded[)]", flat)))
})
