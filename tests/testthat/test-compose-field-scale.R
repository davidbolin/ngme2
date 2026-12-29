test_that("field_scale estimates range and centered scale on the field side", {
  F <- cbind(-2:2, c(1, -2, 2, -2, 1))
  base <- matern(1:5, kappa = 1.4)
  op <- field_scale(base, F)
  expect_identical(op$param_name, c("kappa", "gamma1", "gamma2"))
  expect_identical(op$h, base$h)
  expect_false(op$zero_trace)
  expect_equal(as.matrix(op$K), as.matrix(base$K))

  q <- c(log(0.7), 0.3, -0.2)
  K0 <- as.matrix(matern(1:5, kappa = 0.7)$K)
  D <- diag(exp(as.vector(F %*% q[-1])))
  K <- K0 %*% solve(D)
  native <- ngme_operator_matrices_cpp(op, q, TRUE)
  expect_equal(as.matrix(op$update_K(q)), K)
  expect_equal(as.matrix(native$K), K)
  expect_equal(as.matrix(native$Z), diag(5))
  expect_equal(solve(K), D %*% solve(K0))

  for (j in seq_along(q)) {
    step <- 1e-6 * (seq_along(q) == j)
    expected <- (op$update_K(q + step) - op$update_K(q - step)) / 2e-6
    expect_equal(as.matrix(native$dK[[j]]), as.matrix(expected), tolerance = 1e-7)
  }
  scores <- vapply(native$dK, function(dK) sum(diag(solve(K, as.matrix(dK)))), numeric(1))
  expect_gt(scores[1], 0)
  expect_equal(scores[-1], c(0, 0), tolerance = 1e-12)
})

test_that("field_scale applies fractional scaling to the output map", {
  F <- matrix(-2:2)
  op <- field_scale(matern(1:5, alpha = 3), F)
  q <- c(log(0.8), 0.3)
  base <- matern(1:5, alpha = 3, kappa = 0.8)
  D <- diag(exp(F[, 1] * q[2]))
  native <- ngme_operator_matrices_cpp(op, q, TRUE)
  expect_equal(as.matrix(native$K), as.matrix(base$K))
  expect_equal(as.matrix(native$Z), D %*% as.matrix(base$Z))
  expect_equal(as.matrix(op$update_Z(q)), as.matrix(native$Z))
  expect_equal(as.matrix(native$dZ[[2]]), diag(F[, 1]) %*% as.matrix(native$Z))
  expect_equal(as.matrix(native$dK[[2]]), matrix(0, 5, 5))
})

test_that("one joint range and scale update agrees with the Gaussian likelihood", {
  dat <- data.frame(y = c(0.1, -0.7, 0.3, 0.5, 0.6), site = 1:5)
  F <- matrix(-2:2)
  for (a in c(2, 3)) {
    op <- field_scale(matern(1:5, alpha = a, kappa = 1.2), F, 0.08)
    fit <- ngme(
      y ~ 0 + f(site, model = op, prior = prior_none(),
                noise = noise_normal(sigma = 1, fix_theta_sigma = TRUE)),
      data = dat, family = noise_normal(sigma = 0.4, fix_theta_sigma = TRUE),
      control_opt = control_opt(
        optimizer = sgd(1e-6), iterations = 1, iters_per_check = 1, burnin = 0,
        n_parallel_chain = 1, seed = 4, start_sd = 0, polish_iterations = 0,
        warn_no_convergence = FALSE, rao_blackwellization = TRUE,
        n_trace_iter = 32, n_trace_iter_k = 32
      ),
      control_ngme = control_ngme(n_gibbs_samples = 1, post_burnin = 1, n_post_samples = 2)
    )
    score <- (drop(attr(fit, "chain_params")) - op$theta_K) / 1e-6
    loglik <- function(q) {
      base <- matern(1:5, alpha = a, kappa = exp(q[1]))
      G <- diag(exp(q[2] * F[, 1])) %*% as.matrix(base$Z) %*% solve(as.matrix(base$K))
      S <- G %*% diag(base$h) %*% t(G) + diag(0.4^2, 5)
      -sum(log(diag(chol(S)))) - sum(dat$y * solve(S, dat$y)) / 2
    }
    expected <- apply(diag(1e-5, 2), 2, function(d) {
      (loglik(op$theta_K + d) - loglik(op$theta_K - d)) / 2e-5
    })
    # Fractional range derivatives use a forward difference in the native code.
    expect_equal(unname(score), expected, tolerance = if (a == 2) 1e-6 else 5e-4)
  }
})

test_that("field_scale keeps child masks and handles zero child parameters", {
  F <- matrix(-2:2)
  op <- field_scale(arma11(1:5, ar = 0.3, ma = -0.2, fix_ar = TRUE), F)
  native <- ngme_operator_matrices_cpp(op, op$theta_K, TRUE)
  expect_equal(as.matrix(native$dK[[1]]), matrix(0, 5, 5))
  expect_gt(max(abs(as.matrix(native$dZ[[2]]))), 0)
  expect_gt(max(abs(as.matrix(native$dZ[[3]]))), 0)

  fixed <- field_scale(iid(1:5), F, gamma = 0.2)
  expect_true(fixed$zero_trace)
  expect_equal(as.matrix(fixed$K), diag(exp(-0.2 * F[, 1])))
})

test_that("field_scale rejects unidentified and incompatible specifications", {
  op <- matern(1:5)
  F <- matrix(-2:2)
  expect_error(field_scale(matern(), F), "constructed univariate")
  expect_error(field_scale(tp(iid(1:2), op), F), "before bv")
  expect_error(field_scale(op, cbind(1, F)), "centered")
  expect_error(field_scale(op, cbind(F, F)), "independent")
  expect_error(field_scale(op, matrix(1:4)), "one row")
  expect_error(field_scale(op, F, 1:2), "gamma")
  expect_error(field_scale(op, F, Inf), "gamma")
  expect_error(field_scale(op, F, 1000), "non-finite")
})

test_that("field_scale preserves generic parameter keys with custom labels", {
  matrices <- list(Matrix::Diagonal(5))
  h <- rep(1, 5)
  F <- matrix(-2:2)
  expect_error(field_scale(generic(0.1, matrices, h), F), "named theta_K")
  for (base in list(
    generic(c(rate = 0.1), matrices, h, trans = list(rate = "exp"), param_name = "rate label"),
    generic_ns(list(rate = 0.1), matrices, list(c(1, 2)), h,
               trans = list(rate = "exp"), param_name = "rate label")
  )) {
    op <- field_scale(base, F)
    q <- c(0.3, -0.1)
    expect_identical(op$param_name, c("rate label", "gamma1"))
    expect_equal(as.matrix(op$update_K(q)), diag(exp(0.3 + 0.1 * F[, 1])))
    expect_equal(as.matrix(ngme_operator_matrices_cpp(op, q)$K), as.matrix(op$update_K(q)))
  }
})

test_that("partial ARMA masks survive scaling, sharing and a time factor", {
  base <- arma(1:5, ar_order = 2, ma_order = 2, ar = c(0.2, -0.1), ma = c(0.4, 0.1),
               fix_ar = c(TRUE, FALSE), fix_ma = c(FALSE, TRUE))
  S <- field_scale(base, matrix(-2:2))
  op <- tp(iid(1:2), bv(1:5, list(u = S, v = S), share_param = TRUE, fix_theta = TRUE))
  native <- ngme_operator_matrices_cpp(op, op$theta_K, TRUE)
  expect_equal(as.matrix(native$K), as.matrix(op$K))
  expect_equal(as.matrix(native$Z), as.matrix(op$Z))
  # rho, AR1 (fixed), AR2, MA1, MA2 (fixed), gamma.
  expect_equal(Matrix::nnzero(native$dK[[2]]), 0)
  expect_gt(Matrix::nnzero(native$dK[[3]]), 0)
  expect_gt(Matrix::nnzero(native$dZ[[4]]), 0)
  expect_equal(Matrix::nnzero(native$dZ[[5]]), 0)
})

test_that("a refreshed free Matérn order matches the fitted coefficient", {
  op <- field_scale(matern(1:5, alpha = 3, fix_alpha = FALSE), matrix(-2:2))
  q <- op$theta_K
  q[1] <- 0
  updated <- ngme_refresh_operator(op, q)
  expect_equal(updated$operator$alpha, op$param_trans[[1]](0))
  expect_equal(as.matrix(updated$Z), as.matrix(op$update_Z(q)))
})
