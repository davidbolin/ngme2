#' Multiply a latent field by a location-dependent scale
#'
#' Estimate the parameters of an operator and a log-linear scale jointly.
#' The field at location \eqn{i} is multiplied by \eqn{\exp((F\gamma)_i)}.
#' For an identity output map this gives \eqn{K = K_0 \mathrm{diag}(\exp(-F\gamma))}.
#' For a fractional Matérn operator the multiplier acts on the output map,
#' giving \eqn{Z = \mathrm{diag}(\exp(F\gamma)) Z_0} with \eqn{K = K_0}.
#'
#' @param operator A constructed univariate operator from \code{\link{matern}},
#'   \code{\link{ar1}}, \code{\link{arma}}, \code{\link{ou}}, \code{\link{iid}},
#'   \code{\link{generic}} or \code{\link{generic_ns}}.
#' @param F Numeric design matrix with one row per field location in mesh order.
#'   Each column must have mean zero and the columns must be linearly independent.
#' @param gamma Initial log-scale coefficients, one per design column.
#'
#' @details Centering gives the multiplier geometric mean one over the mesh nodes.
#'   Use the driving noise standard deviation for the overall amplitude. To estimate
#'   separate amplitudes with \code{\link{bv}} and \code{use_c_param = TRUE},
#'   fix the driving noise standard deviations and put the scaled operators
#'   inside \code{sub_models}. With \code{share_param = TRUE}, both the child
#'   parameters and \code{gamma} are shared.
#' @return An \code{ngme_operator} with the child parameters followed by \code{gamma}.
#' @examples
#' mesh <- fmesher::fm_mesh_1d(1:5)
#' F <- matrix(-2:2, ncol = 1)
#' spatial <- field_scale(matern(mesh, kappa = 1), F, gamma = 0.1)
#' bv(mesh, list(u = spatial, v = spatial), share_param = TRUE, use_c_param = TRUE)
#' @export
field_scale <- function(operator, F, gamma = numeric(ncol(F))) {
  if (!inherits(operator, "ngme_operator") ||
      !operator$model %in% c("matern", "ar1", "arma", "ou", "iid", "generic", "generic_ns")) {
    stop("field_scale requires a constructed univariate operator. Apply it before bv() or tp().")
  }
  if (!(is.matrix(F) || inherits(F, "Matrix")) ||
      nrow(F) != nrow(operator$K) || ncol(F) == 0L) {
    stop("F must be a matrix with one row per field location and at least one column.")
  }
  F <- as.matrix(F)
  if (!is.numeric(F) || any(!is.finite(F))) stop("F must be finite and numeric.")
  if (any(abs(colMeans(F)) > sqrt(.Machine$double.eps) * colMeans(abs(F)))) {
    stop("F must have centered columns. Remove the intercept and subtract each column mean.")
  }
  if (qr(F)$rank != ncol(F)) stop("F must have linearly independent columns.")
  if (!is.numeric(gamma) || !is.null(dim(gamma)) ||
      length(gamma) != ncol(F) || any(!is.finite(gamma))) {
    stop("gamma must be a finite numeric vector with one entry per column of F.")
  }

  # Choose the representation once, even when the current Z happens to be I.
  scale_Z <- (operator$model == "matern" &&
    (!operator$fix_alpha || !operator$alpha %in% c(2, 4))) ||
    (operator$model == "arma" && operator$q > 0L)
  p <- operator$n_theta_K
  if (operator$model == "generic" && p > 0L &&
      (is.null(names(operator$theta_K)) || !identical(names(operator$theta_K), names(operator$trans)))) {
    stop("A generic child needs named theta_K and matching, ordered trans entries.")
  }
  if (length(operator$param_name) != p || length(operator$param_trans) != p) {
    stop("The child must supply one name and transform per operator parameter.")
  }
  multiplier <- function(theta_K) {
    x <- as.vector(F %*% theta_K[p + seq_len(ncol(F))])
    mult <- exp(if (scale_Z) x else -x)
    if (any(!is.finite(mult) | !is.finite(1 / mult))) {
      stop("field_scale scale or inverse is non-finite.")
    }
    Matrix::Diagonal(x = mult)
  }
  update_K <- function(theta_K, K = ngme_child_K(operator, theta_K[seq_len(p)])) {
    if (length(theta_K) != p + ncol(F)) stop("Incorrect field_scale parameter length.")
    if (!scale_Z) K <- K %*% multiplier(theta_K)
    ngme_as_sparse(K)
  }
  update_Z <- function(theta_K, Z = ngme_child_Z(operator, theta_K[seq_len(p)])) {
    if (length(theta_K) != p + ncol(F)) stop("Incorrect field_scale parameter length.")
    if (!scale_Z) return(Z)
    ngme_as_sparse(multiplier(theta_K) %*% Z)
  }
  param_name <- make.unique(c(operator$param_name, paste0("gamma", seq_len(ncol(F)))))
  theta_K <- setNames(c(operator$theta_K, gamma), param_name)
  ngme_operator(
    mesh = operator$mesh, model = "field_scale", operator = operator,
    F = F, gamma = gamma, scale_Z = scale_Z, h = operator$h,
    theta_K = theta_K, param_name = param_name,
    param_trans = c(operator$param_trans, rep(list(identity), ncol(F))),
    K = update_K(theta_K, operator$K), Z = update_Z(theta_K, operator$Z),
    update_K = update_K, update_Z = update_Z,
    symmetric = scale_Z && operator$symmetric,
    zero_trace = operator$zero_trace || p == 0L
  )
}

# With free component amplitudes a common noise scale can absorb the same
# change in both amplitudes. Check only fits, allowing centered contrasts.
check_field_scale <- function(latent) {
  pair <- if (latent$model == "tp") latent$operator$second else latent$operator
  if (latent$fix_theta_K || pair$model != "bv" || !isTRUE(pair$use_c_param) ||
      !("field_scale" %in% c(pair$first$model, pair$second$model))) {
    return(invisible(NULL))
  }
  free <- with(latent$noise, B_sigma[, !fix_theta_sigma, drop = FALSE])
  if (ncol(free) && qr(cbind(free, 1))$rank == qr(free)$rank) {
    stop("With field_scale() and free c1 and c2, fix the global driving noise SD ",
         "using fix_theta_sigma = TRUE or set use_c_param = FALSE.")
  }
  invisible(NULL)
}
