# Identical replicates and repeated splits expose accidental reuse directly.
cv_stream_fit <- function(latent = TRUE) {
  d <- data.frame(y = rep(1:6, 2), t = rep(1:6, 2), id = rep(1:2, each = 6))
  ngme(
    if (latent) y ~ 0 + f(t, model = ar1(), name = "field") else y ~ 1,
    data = d, replicate = d$id, family = noise_normal(sigma = 1),
    control_opt = control_opt(estimation = FALSE, seed = 11, solver_backend = "cholmod")
  )
}

cv_stream_run <- function(fit, seed = 123L, ...) {
  cross_validation(
    fit, type = "custom", test_idx = rep(list(c(5:6, 11:12)), 2),
    train_idx = rep(list(c(1:4, 7:10)), 2), seed = seed, print = FALSE,
    N_sim = 2, n_gibbs_samples = 6, n_burnin = 2, max_num_threads = 1, ...
  )
}

test_that("CV measurement errors do not repeat or shift across samples", {
  fit <- cv_stream_fit(latent = FALSE)
  # The linear predictor is constant, so duplicate draws reveal duplicate noise.
  draws <- numeric()
  capture <- function(data) {
    draws <<- c(draws, data$samples1, data$samples2)
    data
  }
  cv_stream_run(fit, metric = capture, thining_gap = 0)
  # Two folds, two replicates, two observations, two simulations, two halves.
  expect_length(draws, 2 * 2 * 2 * 2 * 2 * 6)
  expect_equal(anyDuplicated(draws), 0L)
})

test_that("CV separates posterior chains, simulations and retained predictions", {
  skip_if_not_installed("testthat", minimum_version = "3.2.0")
  fit <- cv_stream_fit()
  attr(fit, "chain_fits") <- list(fit, fit)
  seeds <- numeric()
  sampler <- ngme2:::sampling_cpp
  local_mocked_bindings(
    sampling_cpp = function(..., seed) {
      seeds <<- c(seeds, seed)
      sampler(..., seed = seed)
    },
    .package = "ngme2"
  )
  cv <- cv_stream_run(fit, chain_combine = "predictive_average", keep_pred = TRUE)
  # Each fold and replicate runs two simulations of two chains, plus keep_pred.
  expect_length(seeds, 2 * 2 * (2 * 2 + 1))
  expect_equal(anyDuplicated(c(seeds, seeds + 1000)), 0L)
  for (name in c("pred_1", "pred_2", "Y_1", "Y_2")) {
    values <- unlist(attr(cv, name))
    expect_length(values, 8L)
    expect_equal(anyDuplicated(values), 0L)
  }
  plain <- cv_stream_run(fit, chain_combine = "predictive_average")
  expect_identical(cv$mean.scores, plain$mean.scores)
  expect_identical(cv$sd.scores, plain$sd.scores)
})

test_that("CV seeds preserve splits, repeatability and paired model comparisons", {
  fit <- cv_stream_fit()
  set.seed(123)
  folds <- cut(sample(1:12), breaks = 2, labels = FALSE)
  cv <- cross_validation(fit, k = 2, seed = 123L, N_sim = 1, n_burnin = 2,
                         n_gibbs_samples = 4, print = FALSE, keep_pred = TRUE)
  expect_identical(attr(cv, "test_idx"), lapply(1:2, function(i) which(folds == i)))

  for (s in c(0L, .Machine$integer.max - 1L, .Machine$integer.max)) {
    a <- cv_stream_run(fit, seed = s)
    expect_true(all(is.finite(as.matrix(a$mean.scores))))
    expect_identical(a, cv_stream_run(fit, seed = s))
  }
  state <- .Random.seed
  a <- cv_stream_run(fit)
  expect_identical(.Random.seed, state)
  expect_false(identical(a, cv_stream_run(fit, seed = 124L)))
  paired <- cv_stream_run(list(a = fit, b = fit))
  expect_equal(as.numeric(paired$mean.scores[1, ]), as.numeric(a$mean.scores))
  expect_equal(as.numeric(paired$mean.scores[2, ]), as.numeric(a$mean.scores))

  many <- fit
  attr(many, "chain_fits") <- list(fit, fit)
  pair <- function(models) {
    cv_stream_run(models, chain_combine = "predictive_average")$mean.scores
  }
  expect_identical(pair(list(a = fit, b = many)), pair(list(b = many, a = fit))[2:1, ])

  set.seed(91)
  first <- cv_stream_run(fit, seed = NULL)
  expect_false(identical(first, cv_stream_run(fit, seed = NULL)))
  set.seed(91)
  expect_identical(first, cv_stream_run(fit, seed = NULL))
})

test_that("CV reserves latent and correlated noise offsets across block batches", {
  fit <- ngme(
    y ~ 0 + f(t, model = ar1(), name = "a") + f(t, model = ar1(), name = "b"),
    data = data.frame(y = 1:6, t = 1:6),
    family = noise_normal(corr_measurement = TRUE, index_corr = rep(1:3, each = 2)),
    control_opt = control_opt(estimation = FALSE, seed = 11)
  )
  # Cross the 1000-block boundary without running thousands of chains.
  plan <- ngme2:::cv_seed_plan(list(fit), list(c(2, 4, 6)), N_sim = 3,
                             n_gibbs_samples = 5, thining_gap = 1, n_chains = 401)
  seeds <- unlist(lapply(plan[[1]][[1]], function(task) {
    n <- if (length(task$block) == 1) 5 else ceiling(401 * 5 / 2)
    noise <- ngme2:::cv_noise_seeds(task, n)
    c(outer(task$block, 1000 * 0:2, "+"), outer(c(noise), 1 + 0:3, "+"))
  }))
  expect_equal(anyDuplicated(seeds), 0L)
  expect_true(all(seeds > 0 & seeds <= .Machine$integer.max))
  expect_error(ngme2:::cv_seed_plan(list(fit), list(1:3), 2, 1e9, 0, 1),
               "Too many CV draws")
})

test_that("CV scoring and kept draws agree across worker layouts", {
  skip_on_os("windows")
  skip_on_cran()
  fit <- cv_stream_fit()
  run <- function(...) {
    set.seed(17)
    cv_stream_run(fit, seed = NULL, keep_pred = TRUE, ...)
  }
  serial <- run()
  expect_identical(run(parallel = TRUE, cores_layer1 = 2, cores_layer2 = 1), serial)
  expect_identical(run(parallel = TRUE, cores_layer1 = 1, cores_layer2 = 2), serial)
})
