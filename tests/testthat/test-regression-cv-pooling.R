test_that("point losses pool by observation while distribution scores keep draw pairs", {
  # Errors at two paired locations, interleaved by group. The two draw
  # matrices have means one below and one above each predictive mean.
  y <- c(1, -1, 2, 0)
  group <- factor(c("A", "B", "A", "B"))
  errors <- list(c(3, 4, -1, 2), c(-3, -2, 5, -2))
  score <- function(e, ...) {
    mu <- y + e
    ngme2:::compute_score_given_pred(
      cbind(mu - 2, mu), cbind(mu + 1, mu + 1), y, group, ...
    )
  }
  legacy <- lapply(errors, score)
  expect_null(attr(legacy[[1]], "point"))
  default <- ngme2:::reduce_cv_scores(legacy)
  expect_equal(unname(default$mean_scores[, "MAE"]), c(3, 2.5))
  expect_equal(unname(default$mean_scores[, "MSE"]), c(11, 7))

  pooled <- ngme2:::reduce_cv_scores(lapply(errors, score, keep_point = TRUE))
  # Pooled errors are (0, 1) and (2, 0). E|X-X'| is (3 + 1) / 2
  # for every observation, and E|X-y| averages to 3 and 2.5 by group.
  expect_equal(pooled$mean_scores, cbind(
    MAE = c(A = 1, B = 0.5), MSE = c(2, 0.5),
    neg.CRPS = c(2, 1.5), neg.sCRPS = c(1.5, 1.25) + 0.5 * log(2)
  ))
  expect_identical(pooled$sd_scores, default$sd_scores)
  expect_equal(pooled$sd_scores["A", "MSE"], sd(c(5, 17)))

  merged <- lapply(errors, score, merge_groups = TRUE, merged_group_name = "wind")
  vector_scores <- ngme2:::reduce_cv_scores(lapply(
    errors, score, merge_groups = TRUE, merged_group_name = "wind", keep_point = TRUE
  ))
  expect_equal(vector_scores$mean_scores["wind", "MAE"], 1.5)
  expect_equal(vector_scores$mean_scores["wind", "MSE"], 2.5)
  expect_identical(vector_scores$mean_scores[, 3:4],
                   ngme2:::reduce_cv_scores(merged)$mean_scores[, 3:4])
})

test_that("pooling uses the metric of each transformed draw", {
  score <- function(a, b) ngme2:::compute_score_given_pred(
    matrix(c(a, 0)), matrix(c(0, b)), c(1, 2), factor(c("A", "B")),
    transform = function(x) x^2, metric = function(d) c(total = sum(d$y)),
    keep_point = TRUE
  )
  # Target 5, predictions (9 + 16) / 2 and (1 + 4) / 2, pooled mean 7.5.
  pooled <- ngme2:::reduce_cv_scores(list(score(3, 4), score(1, 2)))
  expect_equal(pooled$mean_scores["total", "MAE"], 2.5)
  expect_equal(pooled$mean_scores["total", "MSE"], 6.25)
})

test_that("cross_validation pools the scored draws after thinning, chains and transforms", {
  withr::local_seed(620)
  fit <- ngme(
    y ~ 0 + f(t, model = ar1()),
    data = data.frame(y = rnorm(20), t = 1:20),
    control_opt = control_opt(
      seed = 4321, iterations = 10, iters_per_check = 10, burnin = 2,
      n_parallel_chain = 2, max_num_threads = 1, solver_backend = "cholmod",
      polish_iterations = 0, warn_no_convergence = FALSE, verbose = FALSE
    )
  )
  # Observe the actual inputs to scoring without duplicating the seed schedule.
  draws <- list()
  metric <- function(d) {
    draws[[length(draws) + 1L]] <<- d
    list(y = d$y, samples1 = d$samples1, samples2 = d$samples2)
  }
  cv <- function(n = 3L, ...) cross_validation(
    fit, type = "custom", test_idx = list(5L), train_idx = list((1:20)[-5]),
    N_sim = n, n_gibbs_samples = 6L, n_burnin = 2L, thining_gap = 1L,
    chain_combine = "predictive_average", keep_pred = TRUE, print = FALSE,
    transform = list(raw = identity, square = function(x) x^2),
    seed = 99L, ...
  )
  default <- cv(metric = metric)
  expect_length(draws, 6L)
  expect_equal(ncol(draws[[1]]$samples1), 6L)
  observed <- draws
  draws <- list()
  pooled <- cv(metric = metric, point_aggregation = "pooled")
  expect_identical(draws, observed)
  expect_identical(default, cv(metric = metric, point_aggregation = "mean_scores"))
  expect_identical(attributes(pooled), attributes(default))
  expect_identical(pooled$sd.scores, default$sd.scores)
  for (i in 1:2) {
    prefix <- c("raw.", "square.")[i]
    e <- vapply(observed[seq(i, 6L, 2L)], function(d) {
      mean(c(d$samples1, d$samples2)) - d$y
    }, numeric(1))
    expect_equal(default$mean.scores[[paste0(prefix, "MSE")]], mean(e^2))
    expect_equal(pooled$mean.scores[[paste0(prefix, "MSE")]], mean(e)^2)
    expect_equal(pooled$mean.scores[[paste0(prefix, "MAE")]], abs(mean(e)))
    expect_equal(pooled$sd.scores[[paste0(prefix, "MSE")]], sd(e^2))
  }
  expect_lt(pooled$mean.scores$raw.MSE, default$mean.scores$raw.MSE)
  distribution <- grep("CRPS", names(default$mean.scores))
  expect_identical(pooled$mean.scores[distribution], default$mean.scores[distribution])
  expect_identical(cv(1L), cv(1L, point_aggregation = "pooled"))
  expect_error(cv(point_aggregation = "invalid"), "mean_scores")
  expect_warning(group_cv(fit, type = "custom", test_idx = list(5L),
                          point_aggregation = "pooled"), "ignores point_aggregation")
})

test_that("pooling stays within folds and replicates for paired observations", {
  dat <- data.frame(t = c(1:8, 1:12), y = sin(1:20))
  fit <- ngme(
    y ~ 0 + f(t, model = ar1()), data = dat,
    group = factor(rep(c("A", "B"), 10)), replicate = factor(rep(1:2, c(8, 12))),
    control_opt = control_opt(estimation = FALSE, seed = 101)
  )
  test <- list(c(1, 2, 9, 10), c(3, 4, 11, 12))
  cv <- function(...) cross_validation(
    fit, type = "custom", test_idx = test,
    train_idx = lapply(test, function(i) (1:20)[-i]),
    N_sim = 3, n_gibbs_samples = 6, n_burnin = 2, seed = 104, print = FALSE,
    point_aggregation = "pooled", ...
  )
  # Independently pool both halves of all three runs for each of the four
  # (fold, replicate) combinations. The replicate weights are 8/20 and 12/20.
  halves <- list()
  by_group <- cv(transform = function(x) {
    if (is.matrix(x)) halves[[length(halves) + 1L]] <<- rowMeans(x)
    x
  })
  means <- vapply(split(halves, rep(1:4, each = 6)), function(h) {
    rowMeans(do.call(cbind, h))
  }, numeric(2))
  errors <- means - matrix(dat$y[unlist(test)], nrow = 2)
  weights <- rep(c(8, 12) / 40, 2)
  merged <- cv(merge_groups = TRUE)
  expect_equal(rownames(by_group$mean.scores), c("model_1_A", "model_1_B"))
  expect_equal(by_group$mean.scores$MSE, as.numeric(errors^2 %*% weights))
  expect_equal(merged$mean.scores$MAE, sum(weights * sqrt(colSums(errors^2))))
  expect_equal(merged$mean.scores$MSE, sum(by_group$mean.scores$MSE))
  expect_identical(merged, cv(merge_groups = TRUE, parallel = TRUE,
                              cores_layer1 = 1, cores_layer2 = 1))
})

test_that("pooling keeps NA without warning when a repetition fails", {
  y <- c(1, 2)
  group <- factor(c("A", "B"))
  ok <- ngme2:::compute_score_given_pred(
    matrix(c(2, 3)), matrix(c(2, 3)), y, group, keep_point = TRUE
  )
  failed <- matrix(
    NA_real_, nrow = 2, ncol = 4,
    dimnames = list(c("A", "B"), c("MAE", "MSE", "neg.CRPS", "neg.sCRPS"))
  )
  expect_no_warning(reduced <- ngme2:::reduce_cv_scores(list(ok, failed)))
  expect_true(all(is.na(reduced$mean_scores[, c("MAE", "MSE")])))
  expect_false(any(is.nan(reduced$mean_scores[, c("MAE", "MSE")])))
})
