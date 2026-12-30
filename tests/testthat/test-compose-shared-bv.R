test_that("shared bv has one child block and one prior, with a joint derivative", {
  child <- ar1(1:4, rho = 0.3)
  make_bv <- function(shared, estimate = FALSE) {
    bv(1:4, list(u = child, v = child), theta = 0.2, rho = 0.1,
       share_param = shared, use_c_param = estimate, c1 = 1.5, c2 = 0.7)
  }
  op <- make_bv(TRUE)
  expect_identical(op$param_name, c("theta", "rho", "rho (shared)"))
  expect_length(op$theta_K, 3L)
  expect_length(op$param_trans, 3L)
  model <- f(
    rep(1:4, 2), model = op, group = rep(c("u", "v"), each = 4),
    noise = list(u = noise_nig(), v = noise_nig()),
    prior = priors(`rho (shared)` = prior_normal(2, 3))
  )
  expect_length(model$prior_theta_K, 3L)
  expect_equal(model$prior_theta_K[[3]], as_internal_prior(prior_normal(2, 3)))

  scales <- make_bv(TRUE, TRUE)
  values <- scales$theta_K
  values[c("c1", "c2")] <- log(c(2, 3))
  updated <- ngme_refresh_operator(scales, values)
  expect_equal(c(updated$c1, updated$c2), c(2, 3))

  for (estimate in c(FALSE, TRUE)) {
    tied <- make_bv(TRUE, estimate)
    free <- make_bv(FALSE, estimate)
    p <- length(tied$theta_K)
    expect_length(free$theta_K, p + 1L)
    expect_identical(tail(free$param_name, 2L), c("rho (1st)", "rho (2nd)"))
    expect_equal(as.matrix(tied$K), as.matrix(free$K))
    step <- numeric(p + 1L)
    step[p] <- 0.1
    delta <- free$update_K(free$theta_K + step) - free$K
    expect_gt(max(abs(delta[, 1:4])), 0)
    expect_equal(max(abs(delta[, 5:8])), 0)

    # Perturb the two independent AR coefficients simultaneously.
    step[p:(p + 1L)] <- 1e-5
    dK <- (free$update_K(free$theta_K + step) -
           free$update_K(free$theta_K - step)) / 2e-5
    cpp <- ngme_operator_matrices_cpp(tied, tied$theta_K, derivatives = TRUE)
    expect_equal(as.matrix(cpp$K), as.matrix(tied$K))
    expect_equal(as.matrix(cpp$dK[[p]]), as.matrix(dK), tolerance = 1e-4)
    for (cols in list(1:4, 5:8)) expect_gt(max(abs(dK[, cols])), 0)
  }
})

test_that("tp callbacks refresh either factor and nested shared children", {
  t1 <- ar1(1:3, rho = 0.4)
  s <- ar1(1:4, rho = 0.3)
  op <- tp(t1, s)
  for (delta in list(c(0.1, 0), c(0, -0.2))) {
    p <- op$theta_K + delta
    target <- kronecker(t1$update_K(p[1]), s$update_K(p[2]))
    expect_equal(as.matrix(op$update_K(p)), as.matrix(target))
  }

  build <- function(a, b) {
    tp(ar1(1:3, rho = a), bv(1:4, list(u = ar1(rho = b), v = ar1(rho = b)),
       theta = 0.3, rho = 0.1, c1 = 2, c2 = 0.5, fix_theta = TRUE, share_param = TRUE))
  }
  nested <- build(0.4, 0.3)
  target <- build(-0.2, 0.5)
  expect_identical(anyDuplicated(nested$param_name), 0L)
  refreshed <- ngme_refresh_operator(nested, target$theta_K)
  expect_equal(as.matrix(refreshed$K), as.matrix(target$K))
  expect_equal(refreshed$second$first$theta_K, refreshed$second$second$theta_K)
  expect_equal(refreshed$second$second$theta_K, target$second$second$theta_K)
  native <- ngme_operator_matrices_cpp(nested, target$theta_K)
  expect_equal(as.matrix(native$K), as.matrix(target$K))
  expect_error(nested$update_K(target$theta_K[-1]), "length")

  # Neither side of a tensor product is required to have parameters.
  fixed <- iid(1:3)
  expect_equal(as.matrix(tp(fixed, s)$update_K(0)), diag(12))
  expect_equal(as.matrix(tp(s, fixed)$update_K(0)), diag(12))
})

test_that("bv checks layouts and propagates fixed masks through tp", {
  shared <- function(u, v) bv(1:4, list(u = u, v = v), share_param = TRUE)
  expect_error(shared(ou(), ar1()), "compatible")
  expect_error(shared(ar1(1:3), ar1(1:4)), "equally sized")
  expect_error(shared(arma(fix_ar = TRUE), arma()), "compatible")
  op <- shared(ar1(rho = 0.1), ar1(rho = -0.2))
  expect_equal(op$first$theta_K, op$second$theta_K)
  expect_equal(op$first$K, op$second$K)

  child <- arma(1:4, ar_order = 2, ma_order = 1, ar = c(0.1, 0.2),
                ma = 0.3, fix_ar = TRUE)
  nested <- tp(iid(1:2), shared(child, child))
  p <- nested$theta_K
  p[5] <- p[5] + 0.1
  native <- ngme_operator_matrices_cpp(nested, p, derivatives = TRUE)
  expect_equal(as.matrix(native$K), as.matrix(nested$update_K(p)))
  expect_equal(as.matrix(native$Z), as.matrix(nested$update_Z(p)))
  expect_equal(max(abs(native$dK[[3]])), 0)
  expect_equal(max(abs(native$dK[[4]])), 0)
  expect_gt(max(abs(native$dZ[[5]])), 0)
})

test_that("field selection does not change when predicting one group at a time", {
  op <- bv(1:3, list(b = ar1(), c = ar1()))
  rows <- function(group) {
    ngme_build_A("bv", op$mesh, rep(1, length(group)), op, group, c("a", "b"))
  }
  expect_equal(as.numeric(rows("b")), as.numeric(rows(c("a", "b"))[2, ]))
})

test_that("generic transformations follow theta_K order through tp", {
  S <- generic(c(a = 0.25, b = 0.75), list(diag(3), 2 * diag(3)), rep(1, 3),
               trans = list(b = c("null", "identity"), a = c("identity", "null")),
               mesh = 1:3)
  op <- tp(iid(1:2), S)
  expect_equal(as.matrix(op$K), diag(6) * 1.75)
  expect_equal(as.matrix(op$update_K(op$theta_K)), as.matrix(op$K))
  expect_equal(as.matrix(ngme_operator_matrices_cpp(op, op$theta_K)$K), as.matrix(op$K))
})
