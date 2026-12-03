nonstationary_fem <- function() {
  skip_if_not_installed("rSPDE")
  x <- seq(0, 1, length.out = 31)
  fem <- rSPDE::rSPDE.fem1d(x)
  lump <- mass_lump_matrices(fem$C)
  B_kappa <- Matrix::Matrix(cbind(1, x), sparse = TRUE)
  theta_kappa <- c(log(10), 0.2)
  kappa <- as.numeric(exp(B_kappa %*% theta_kappa))

  list(
    C = lump$C, Ci = lump$Ci, G = fem$G,
    B_kappa = B_kappa, theta_kappa = theta_kappa, tau = 1.3,
    L = fem$G + lump$C %*% Matrix::Diagonal(length(x), kappa^2),
    scale_factor = min(kappa)^2
  )
}

fractional_cases <- expand.grid(beta = c(0.9, 1.05, 2.8), m = 1:3)

expect_fractional_matrices_equal <- function(actual, expected, beta, m) {
  for (name in c("Pl", "Pr")) {
    expect_equal(as.matrix(actual[[name]]), as.matrix(expected[[name]]),
      tolerance = 1e-7, info = sprintf("%s for beta=%s, m=%s", name, beta, m)
    )
  }
}

test_that("fractional matrix assembly agrees with rSPDE for the same roots", {
  fem <- nonstationary_fem()
  load_cpp_bindings()

  for (i in seq_len(nrow(fractional_cases))) {
    beta <- fractional_cases$beta[i]
    m <- fractional_cases$m[i]
    # Use the same roots that fractional.operators() selects in this version.
    roots <- rSPDE:::get.roots(m, beta)
    expected <- rSPDE::fractional.operators(
      L = fem$L, beta = beta, C = fem$C, scale.factor = fem$scale_factor,
      m = m, tau = fem$tau
    )
    actual <- cpp_fractional_ops_with_roots_bind(
      fem$C, fem$Ci, fem$G, beta, m, fem$tau, fem$theta_kappa, fem$B_kappa,
      roots$rb, roots$rc, roots$factor
    )
    expect_fractional_matrices_equal(actual, expected, beta, m)
  }
})

test_that("the built-in fractional root interpolation agrees with explicit linear roots", {
  fem <- nonstationary_fem()
  load_cpp_bindings()

  get_roots <- rSPDE:::get.roots
  # Older rSPDE releases use linear interpolation and accept only m and beta.
  linear_roots <- if ("type_interp" %in% names(formals(get_roots))) {
    function(m, beta) get_roots(m, beta, type_interp = "linear")
  } else {
    get_roots
  }
  for (i in seq_len(nrow(fractional_cases))) {
    beta <- fractional_cases$beta[i]
    m <- fractional_cases$m[i]
    roots <- linear_roots(m, beta)
    expected <- cpp_fractional_ops_with_roots_bind(
      fem$C, fem$Ci, fem$G, beta, m, fem$tau, fem$theta_kappa, fem$B_kappa,
      roots$rb, roots$rc, roots$factor
    )
    actual <- cpp_fractional_ops_bind(
      fem$C, fem$Ci, fem$G, beta, m, fem$tau, fem$theta_kappa, fem$B_kappa
    )
    expect_fractional_matrices_equal(actual, expected, beta, m)
  }
})

test_that("fractional operators produce a positive-definite precision matrix", {
  fem <- nonstationary_fem()

  for (beta in c(0.3, 1.2, 2.1, 3.2)) {
    for (m in 1:3) {
      op <- rSPDE::fractional.operators(
        L = fem$L, beta = beta, C = fem$C, scale.factor = fem$scale_factor,
        m = m, tau = fem$tau
      )
      D <- diag(rexp(nrow(fem$C)))
      Q <- Matrix::t(op$Pl) %*% D %*% op$Pl + Matrix::t(op$Pr) %*% D %*% op$Pr
      expect_no_error(Matrix::Cholesky(Q))
    }
  }
})
