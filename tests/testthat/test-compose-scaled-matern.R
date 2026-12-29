scaled_pair <- function() {
  F <- cbind(-2:2, c(1, 0, -2, 0, 1))
  S <- field_scale(matern(1:5, alpha = 3, kappa = 1.3), F, c(0.1, -0.12))
  B <- bv(1:5, list(u = S, v = S), theta = 0.2, fix_theta = TRUE, rho = -0.3,
          c1 = 0.9, c2 = 1.2, use_c_param = TRUE, share_param = TRUE)
  tp(ar1(1:2, rho = 0.45), B)
}

# Apply the inverse time, rotation and spatial factors independently. The
# parameter order is time, correlation, two log amplitudes, log kappa, gamma.
scaled_map <- function(q) {
  rho <- tanh(q[1] / 2)
  time <- matrix(c(sqrt(1 - rho^2), -rho, 0, 1), 2)
  rotation <- matrix(c(cos(0.2), sin(0.2), -sin(0.2), cos(0.2)), 2)
  mix <- rotation %*% matrix(c(1, -q[2], 0, sqrt(1 + q[2]^2)), 2)
  base <- matern(1:5, alpha = 3, kappa = exp(q[5]))
  scale <- exp((-2:2) * q[6] + c(1, 0, -2, 0, 1) * q[7])
  spatial <- diag(scale) %*% as.matrix(base$Z) %*% solve(as.matrix(base$K))
  kronecker(solve(time), kronecker(diag(exp(-q[3:4])) %*% solve(mix), spatial))
}

test_that("fractional tp-bv preserves the innovation map, weights and derivatives", {
  op <- scaled_pair()
  q <- unname(op$theta_K)
  expect_length(q, 7)
  h <- rep(c(0.5, 1, 1, 1, 0.5), 4)
  expect_equal(as.numeric(op$h), h)
  map <- scaled_map(q)
  native <- ngme_operator_matrices_cpp(op, q, TRUE)
  direct <- as.matrix(native$Z) %*% solve(as.matrix(native$K))
  expect_equal(direct, map, tolerance = 1e-10)
  expect_equal(direct %*% diag(h) %*% t(direct), map %*% diag(h) %*% t(map))
  expect_equal(as.matrix(op$Z), as.matrix(native$Z))
  expect_equal(as.matrix(op$K), as.matrix(native$K))

  for (j in 5:7) {
    step <- 1e-4 * (seq_along(q) == j)
    for (part in c("K", "Z")) {
      update <- op[[paste0("update_", part)]]
      fd <- (update(q + step) - update(q)) / 1e-4
      expect_equal(as.matrix(native[[paste0("d", part)]][[j]]), as.matrix(fd),
                   tolerance = 1e-7)
    }
  }
  grid <- expand.grid(time = 1:2, site = 1:5, field = c("v", "u"))
  rows <- (grid$time - 1) * 10 + (grid$field == "v") * 5 + grid$site
  model <- f(list(grid$time, grid$site), model = op, group = grid$field,
             noise = noise_normal(sigma = 1))
  expect_equal(as.matrix(model$A), diag(20)[rows, ])
  sim <- simulate(model, seed = 19)
  e <- withr::with_seed(23, sqrt(h) * rnorm(20))
  expect_equal(sim[[1]], drop(map[rows, ] %*% e), tolerance = 1e-10)
})

test_that("shared scaled Matérn fits predict held-out sites with Gaussian and NIG noise", {
  op <- scaled_pair()
  grid <- expand.grid(time = 1:2, site = 1:5, field = c("u", "v"))
  rows <- (grid$time - 1) * 10 + (grid$field == "v") * 5 + grid$site
  grid$y <- drop(scaled_map(op$theta_K)[rows, ] %*% sin(1:20))
  hold <- grid$site == 3
  train <- grid[!hold, ]
  test <- grid[hold, ]
  for (noise in list(noise_normal(sigma = 1, fix_theta_sigma = TRUE),
                     noise_nig(sigma = 1, mu = 0, nu = 3, fix_theta_sigma = TRUE,
                               fix_theta_mu = TRUE, fix_theta_nu = TRUE))) {
    fit <- ngme(y ~ 0 + f(list(time, site), model = op, noise = noise),
                group = train$field, data = train,
                family = noise_normal(sigma = 0.2, fix_theta_sigma = TRUE),
                control_opt = control_opt(
                  seed = 19, iterations = 4, burnin = 2, optimizer = adam(0.005),
                  max_num_threads = 1, n_parallel_chain = 1, polish_iterations = 0,
                  warn_no_convergence = FALSE, verbose = FALSE
                ))
    block <- fit$replicates[[1]]
    fitted <- block$models[[1]]$operator
    q <- unname(fitted$theta_K)
    expect_true(all(is.finite(q)))
    expect_true(any(q[5:7] != op$theta_K[5:7]))
    expect_equal(unname(fitted$second$first$theta_K), q[5:7])
    expect_equal(unname(fitted$second$second$theta_K), q[5:7])
    M <- scaled_map(q)
    expect_equal(as.matrix(fitted$Z) %*% solve(as.matrix(fitted$K)), M)

    if (noise$noise_type == "normal") {
      S <- M %*% diag(as.numeric(op$h)) %*% t(M)
      expect_equal(as.matrix(ngme_cov_matrix(fit, "field1")), S, tolerance = 1e-9)
      expect_equal(as.matrix(ngme_cov_matrix(fit)), S[rows[!hold], rows[!hold]], tolerance = 1e-9)
    }
    pred <- predict(fit, map = list(field1 = list(test$time, test$site)),
                    group = test$field, estimator = "mean", return_samples = TRUE,
                    seed = 27, sampling_size = 16, burnin_size = 5)
    draws <- sampling_cpp(block, 16L, 5L, TRUE, 27L)
    expect_equal(attr(pred, "samples"), do.call(cbind, draws$W)[rows[hold], ])
    # Integrate out the Gaussian field conditional on each draw's own V.
    for (i in c(1L, 16L)) {
      S <- M %*% diag(draws$V[[i]]) %*% t(M)
      obs <- rows[!hold]
      target <- S[rows[hold], obs] %*% solve(S[obs, obs] + diag(0.2^2, length(obs)), train$y)
      expect_equal(draws$cond_W[[i]][rows[hold]], drop(target), tolerance = 1e-7)
    }
  }
})

test_that("unsupported fractional combinations fail before fitting", {
  expect_error(matern(1:5, alpha = 3, rational_order = 5), "rational_order")
  child <- field_scale(matern(1:5, alpha = 3), matrix(-2:2))
  expect_error(bv(1:6, list(u = child, v = child), share_param = TRUE), "match the mesh")
  expect_error(bv(1:5, list(u = matern(alpha = 2), v = matern(alpha = 4)),
                  share_param = TRUE), "compatible")
  op <- scaled_pair()
  expect_error(ngme(y ~ 0 + f(list(time, site), model = op, noise = noise_normal()),
                    data = data.frame(y = 1:2, time = 1:2, site = 1:2),
                    group = c("u", "v")), "global driving noise SD")
  expect_error(bv_matern(1:5, list(u = matern(alpha = 3), v = matern(alpha = 3)),
                         group = c("u", "v")), "Use bv")
})
