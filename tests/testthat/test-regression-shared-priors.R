# With a fixed seed, changing just the mean of a unit-variance normal prior
# by one shifts its score by exactly one. The likelihood cancels in the pair.
prior_step <- function(sizes, center, strategy, target = "coef") {
  dat <- data.frame(id = rep(seq_along(sizes), sizes), x = sequence(sizes))
  dat$y <- c(1, 0, 1, 2, 3, 4, 3, 2)[dat$x]
  coef_prior <- prior_normal(center, 1)
  noise_prior <- prior_normal(center, 1, target = target)
  fit <- ngme(
    y ~ 1 + f(x, model = ar1(rho = 0.3), prior = priors(rho = coef_prior),
              noise = noise_nig(mu = 0.5, sigma = 1, nu = 1.2, prior = noise_prior)),
    data = dat, replicate = ~id, prior_beta = priors(beta = coef_prior),
    family = noise_nig(mu = -0.3, sigma = 0.7, nu = 1.1, prior = noise_prior),
    control_opt = control_opt(
      optimizer = sgd(1e-7), sampling_strategy = strategy, nig_param_std = 0,
      iterations = 1, iters_per_check = 1, burnin = 2, polish_iterations = 0,
      n_parallel_chain = 1, seed = 321, start_sd = 0, standardize_fixed = FALSE,
      warn_no_convergence = FALSE
    ),
    control_ngme = control_ngme(n_gibbs_samples = 2, post_burnin = 1, n_post_samples = 2)
  )
  drop(attr(fit, "chain_params"))
}

test_that("a shared coefficient prior contributes once for either sampling strategy", {
  for (strategy in c("all", "ws")) {
    for (sizes in list(8L, c(5L, 8L))) {
      shift <- prior_step(sizes, 1, strategy) - prior_step(sizes, 0, strategy)
      # AR coefficient, latent NIG triple, measurement NIG triple, intercept.
      expect_equal(shift / 1e-7, rep(1, 8), tolerance = 1e-7)
    }
  }
})

test_that("field priors still contribute at each local node", {
  sizes <- c(8L, 8L)
  shift <- prior_step(sizes, 1, "all", "field") - prior_step(sizes, 0, "all", "field")
  expect_equal(shift / 1e-7, c(1, rep(sum(sizes), 6), 1), tolerance = 1e-7)
})

test_that("the preconditioner includes shared fixed-effect prior curvature once", {
  dat <- data.frame(id = rep(1:2, c(4, 6)), y = rep(c(-1, 1), 5))
  for (strategy in c("all", "ws")) {
    fit <- ngme(
      y ~ 1, data = dat, replicate = ~id, prior_beta = priors(beta = prior_normal(1, 1)),
      family = noise_normal(theta_sigma = 0, fix_theta_sigma = TRUE),
      control_opt = control_opt(
        optimizer = precond_sgd(0.1), sampling_strategy = strategy,
        iterations = 1, iters_per_check = 1, burnin = 0, polish_iterations = 0,
        n_parallel_chain = 1, seed = 321, start_sd = 0, standardize_fixed = FALSE,
        warn_no_convergence = FALSE
      ),
      control_ngme = control_ngme(beta_init = 0, n_gibbs_samples = 1,
                                  post_burnin = 1, n_post_samples = 2)
    )
    # Each block has zero sample mean. The prior supplies unit score at
    # beta = 0 and adds one to the information, up to the small solver ridge.
    expect_equal(drop(attr(fit, "chain_params")), 0.1 / 11, tolerance = 1e-5)
  }
})
