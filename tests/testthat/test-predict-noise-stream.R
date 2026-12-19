test_that("response predictions do not recycle shifted measurement noise", {
  withr::local_seed(620)
  fit <- ngme(
    y ~ 0 + f(1:20, model = ar1(), name = "field"),
    data = data.frame(y = rnorm(20)),
    family = noise_normal(),
    control_opt = control_opt(
      seed = 4321, iterations = 10, iters_per_check = 10, burnin = 2,
      n_parallel_chain = 2, max_num_threads = 1, solver_backend = "cholmod",
      polish_iterations = 0, warn_no_convergence = FALSE, verbose = FALSE,
      print_check_info = FALSE, store_traj = FALSE
    )
  )

  draws <- function(type, ...) {
    pred <- predict(
      fit, map = list(field = c(3L, 7L, 12L)), type = type, estimator = "mean",
      sampling_size = 128L, burnin_size = 3L, return_samples = TRUE, ...
    )
    attr(pred, "samples")
  }
  # Matching posterior draws cancel, leaving only the measurement error.
  errors <- function(...) draws("response", ...) - draws("lp", ...)
  state <- .Random.seed
  a <- errors(seed = 233L)
  expect_identical(.Random.seed, state)
  expect_identical(dim(a), c(3L, 128L))
  expect_identical(a, errors(seed = 233L))
  for (lag in c(1L, 100L)) {
    b <- errors(seed = 233L + lag)
    expect_false(isTRUE(all.equal(a, b)))
    delta <- a[, -seq_len(lag)] - b[, seq_len(128L - lag)]
    expect_true(all(colSums(abs(delta)) > 1e-10))
  }

  # Adjacent calls must not reuse a whole chain's standardized errors either.
  x <- errors(seed = 233L, chain_combine = "predictive_average")
  y <- errors(seed = 234L, chain_combine = "predictive_average")
  expect_lt(abs(cor(c(x[, 129:256]), c(y[, 1:128]))), 0.5)

  first <- draws("response")
  expect_false(identical(first, draws("response")))
  expect_identical(withr::with_seed(19, draws("response")),
                   withr::with_seed(19, draws("response")))
  for (s in c(0L, .Machine$integer.max - 1L, .Machine$integer.max)) {
    expect_identical(draws("response", seed = s), draws("response", seed = s))
  }
  last <- function() draws("response", seed = .Machine$integer.max,
                           chain_combine = "predictive_average")
  expect_identical(last(), last())
})

test_that("non-Gaussian response noise follows the prediction stream", {
  draw <- function(noise, seed) {
    ngme2:::simulate_predictive_noise_draws(noise, 3L, 12L, seed)
  }
  for (family in list(noise_nig, noise_normal_nig, noise_gal, noise_t, noise_skew_t)) {
    for (shared in c(FALSE, TRUE)) {
      noise <- family(nu = 6, single_V = shared)
      a <- draw(noise, 0L)
      expect_true(all(is.finite(a)))
      expect_identical(a, draw(noise, 0L))
      b <- draw(noise, 1L)
      expect_true(all(colSums(abs(a - b)) > 1e-10))
      expect_true(all(colSums(abs(a[, -1] - b[, -12])) > 1e-10))
    }
  }
})

test_that("single_V shares a mixing draw only within a prediction column", {
  for (shared in c(FALSE, TRUE)) {
    noise <- noise_gal(mu = 1, sigma = 2, nu = 2, single_V = shared)
    actual <- ngme2:::simulate_predictive_noise_draws(noise, 3L, 8L, seed = 42)
    expected <- withr::with_seed(42, vapply(seq_len(8L), function(i) {
      v <- rgamma(if (shared) 1L else 3L, shape = 2, rate = 2)
      (v - 1) + 2 * sqrt(v) * rnorm(3L)
    }, numeric(3L)), .rng_kind = "L'Ecuyer-CMRG")
    expect_equal(actual, expected)
  }
})
