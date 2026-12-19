forward_fit <- function(noise = noise_nig(mu = 3.8, sigma = 0.46, nu = 3,
                                          nu_lower_bound = 1)) {
  # The first two rows are in reverse time order, with gaps on both sides
  # of the last training year. The mesh is longer than the observation vector.
  d <- data.frame(year = c(2002, 2000, 2005, 2006), x = 1:4, y = c(1, 0, 3, 2))
  ngme(
    y ~ x + f(year, model = ar1(rho = -0.6), name = "w", noise = noise),
    data = d, family = noise_normal(sigma = 0.2),
    control_opt = control_opt(estimation = FALSE)
  )
}

test_that("forward draws preserve training states and share one path across horizons", {
  withr::local_seed(12)
  fit <- forward_fit()
  years <- c(2005, 2003, 2005)
  newdata <- data.frame(x = c(3, 2, 4))
  pred <- function(type, ..., return_samples = TRUE) {
    predict(fit, map = list(w = years), data = newdata, train_idx = 1:2,
            type = type, return_samples = return_samples, estimator = c("mean", "sd"),
            sampling_size = 500, burnin_size = 50, seed = 123, ...)
  }
  joint <- pred("response")
  expect_identical(joint, pred("response", forecast = "joint"))
  response <- pred("response", forecast = "forward")
  expect_identical(response, pred("response", forecast = "forward"))
  W <- attr(response, "latent_samples")
  original <- attr(joint, "latent_samples")
  expect_equal(dim(W), c(7, 500))
  expect_identical(W[1:3, ], original[1:3, ])
  expect_false(identical(W[7, ], original[7, ]))

  field <- pred("w", forecast = "forward")
  lp <- pred("lp", forecast = "forward")
  expect_identical(attr(lp, "latent_samples"), W)
  expect_equal(attr(field, "samples"), W[c(6, 4, 6), ])
  fixed <- drop(model.matrix(~ x, newdata) %*% fit$replicates[[1]]$feff)
  expect_equal(attr(lp, "samples"), W[c(6, 4, 6), ] + fixed)
  errors <- attr(response, "samples") - attr(lp, "samples")
  expect_equal(sd(as.numeric(errors)), 0.2, tolerance = 0.1)
  expect_lt(abs(cor(errors[1, ], errors[3, ])), 0.15)
  expect_equal(response$mean, rowMeans(attr(response, "samples")))
  summary <- pred("lp", forecast = "forward", return_samples = FALSE)
  expect_equal(summary$sd, lp$sd)
  expect_equal(summary$mean, lp$mean)
  expect_identical(attr(summary, "samples"), W)
})

test_that("forward averaging keeps posterior seeds but separates chain innovations", {
  fit <- forward_fit()
  # Identical fits expose reused innovations without parameter differences.
  attr(fit, "chain_fits") <- list(fit, fit)
  pred <- function(seed, forecast = "forward", return_samples = TRUE) {
    predict(fit, map = list(w = 2003:2006), train_idx = 1:2, type = "w",
            chain_combine = "predictive_average", forecast = forecast,
            estimator = "mean", sampling_size = 32L, burnin_size = 3L,
            return_samples = return_samples, seed = seed)
  }
  a <- pred(233L)
  expect_identical(a, pred(233L))
  expect_identical(pred(.Machine$integer.max), pred(0L))
  x <- attr(a, "samples")
  expect_identical(dim(x), c(4L, 64L))
  expect_equal(a$mean, rowMeans(x))

  paths <- attr(pred(233L, return_samples = FALSE), "samples")
  joint <- attr(pred(233L, "joint", return_samples = FALSE), "samples")
  expect_identical(paths[1:3, ], joint[1:3, ])
  expect_equal(x, paths[4:7, ])
  innovations <- function(w) w[4:7, ] + 0.6 * w[3:6, ]
  next_paths <- attr(pred(234L, return_samples = FALSE), "samples")
  # Chain 2 and the next call's chain 1 share a posterior seed.
  expect_identical(paths[1:3, 33:64], next_paths[1:3, 1:32])
  e <- innovations(paths)
  expect_false(isTRUE(all.equal(e[, 1:32], e[, 33:64])))
  expect_false(isTRUE(all.equal(e[, 33:64], innovations(next_paths)[, 1:32])))
})

test_that("forward NIG prediction defaults a missing nu lower bound to zero", {
  fit <- forward_fit(noise_nig(mu = 1, nu = 3, nu_lower_bound = 0))
  legacy <- fit
  legacy$replicates[[1]]$models[[1]]$noise$nu_lower_bound <- NULL
  legacy$replicates[[1]]$noise$nu_lower_bound <- NULL
  pred <- function(object) {
    predict(object, map = list(w = 2003:2006), train_idx = 1:2,
            data = data.frame(x = 1:4), type = "response",
            forecast = "forward", estimator = "mean", sampling_size = 16L,
            burnin_size = 3L, seed = 42L, return_samples = TRUE)
  }
  expect_identical(pred(legacy), pred(fit))
})

test_that("forward NIG innovations have the fitted law and remove Gibbs persistence", {
  fit <- forward_fit()
  innovations <- function(method) {
    p <- predict(fit, map = list(w = 2005), train_idx = 1:2, type = "w",
                 estimator = "mean", sampling_size = 6000, burnin_size = 300,
                 seed = 42, forecast = method)
    W <- attr(p, "samples")
    W[4:7, ] + 0.6 * W[3:6, ]
  }
  lag_one <- function(x) cor(x[-1], x[-length(x)])
  e <- innovations("forward")
  expect_lt(abs(mean(e)), 0.08)
  expect_equal(var(as.numeric(e)), 0.46^2 + 3.8^2 / 3, tolerance = 0.09)
  expect_gt(mean(e^3), 10)
  expect_lt(abs(lag_one(e[1, ])), 0.06)
  expect_lt(abs(cor(e[1, ], e[2, ])), 0.06)
  expect_gt(lag_one(innovations("joint")[1, ]), 0.85)
})

test_that("Gaussian paths start at the first mesh state and span unrequested years", {
  fit <- forward_fit(noise_normal(sigma = 0.7))
  pred <- function(year, seed) {
    predict(fit, map = list(w = year), train_idx = 2, type = "w",
            estimator = "mean", sampling_size = 3000, burnin_size = 1,
            seed = seed, return_samples = TRUE, forecast = "forward")
  }
  p <- pred(2005, 51)
  W <- attr(p, "latent_samples")
  expect_identical(attr(pred(c(2001, 2005), 51), "latent_samples"), W)
  expect_false(identical(attr(pred(2005, 52), "latent_samples"), W))
  expect_equal(attr(p, "samples"), W[6, , drop = FALSE])
  expect_equal(sd(W[2, ] + 0.6 * W[1, ]), 0.7, tolerance = 0.06)
  expect_equal(var(W[6, ] - (-0.6)^5 * W[1, ]),
               0.7^2 * sum(0.6^(2 * (0:4))), tolerance = 0.1)
})

test_that("an extended mesh supports a forecast from all observations", {
  d <- data.frame(year = 1980:1982, y = c(0.3, 0.1, -0.5))
  fit <- ngme(y ~ 0 + f(year, model = ar1(mesh = 1980:1985), name = "w"),
              data = d, control_opt = control_opt(estimation = FALSE))
  p <- predict(fit, map = list(w = 1985), type = "w", estimator = "mean",
               return_samples = TRUE, forecast = "forward", sampling_size = 1,
               seed = 11)
  expect_equal(dim(attr(p, "latent_samples")), c(6, 1))
  expect_equal(attr(p, "samples"), attr(p, "latent_samples")[6, , drop = FALSE])
})

test_that("forward prediction rejects interpolation and unsupported models", {
  fit <- forward_fit()
  pred <- function(year = 2005, idx = 1:2, object = fit) {
    predict(object, map = list(w = year), train_idx = idx, type = "w",
            estimator = "mean", seed = 123, forecast = "forward")
  }
  expect_error(pred(c(2002, 2005)), "strictly after")
  expect_error(pred(2003, c(3, 2)), "strictly after")
  expect_error(pred(2005, NULL), "strictly after")
  expect_error(pred(2004.5), "mesh")
  expect_error(pred(2007), "mesh")
  expect_error(pred(idx = integer()), "train_idx")
  expect_error(pred(idx = 1.5), "train_idx")
  expect_error(pred(object = forward_fit(noise_gal())), "innovations")
  for (flag in c("single_V", "share_V", "fix_V")) {
    bad <- fit
    bad$replicates[[1]]$models[[1]]$noise[[flag]] <- TRUE
    expect_error(pred(object = bad), "innovations")
  }
  bad <- fit
  bad$replicates[[1]]$models[[1]]$noise$B_sigma[6, 1] <- 2
  expect_error(pred(object = bad), "innovations")
  bad <- fit
  bad$replicates[[1]]$noise$B_sigma[3, 1] <- 2
  expect_error(pred(object = bad), "measurement")
  bad <- fit
  bad$replicates[[1]]$noise$corr_measurement <- TRUE
  expect_error(pred(object = bad), "measurement")
  bad <- fit
  bad$replicates[[1]]$models[[1]]$model <- "rw1"
  expect_error(pred(object = bad), "AR")
  bad <- fit
  bad$replicates[[1]]$models[[1]]$fix_W <- TRUE
  expect_error(pred(object = bad), "unfixed")
  bad <- fit
  bad$replicates[[1]]$models[[2]] <- bad$replicates[[1]]$models[[1]]
  expect_error(pred(object = bad), "one requested")
})
