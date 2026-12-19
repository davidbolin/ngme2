# Check the full measurement design before train_idx can hide variation.
validate_forward_ar1 <- function(object, ngme, train_idx, requested_model_names) {
  if (length(object$replicates) != 1L || length(ngme$models) != 1L ||
      length(requested_model_names) != 1L) {
    stop("Forward prediction requires one replicate and one requested AR(1) field.")
  }
  model <- ngme$models[[1]]
  op <- model$operator
  mesh <- op$mesh
  if (!identical(model$model, "ar1") || !is.null(model$replicate) ||
      model$fix_W || length(model$theta_K) != 1L ||
      !isTRUE(abs(ar1_th2a(model$theta_K)) < 1) || length(mesh$loc) != model$W_size ||
      mesh$degree != 1 || mesh$cyclic || any(diff(mesh$loc) != 1) ||
      any(op$h != 1)) {
    stop("Forward prediction requires a single unfixed AR(1) field on a unit-spaced mesh.")
  }

  noise <- model$noise
  if (length(noise$noise_type) != 1L || !noise$noise_type %in% c("normal", "nig") ||
      noise$single_V || noise$share_V || noise$fix_V || noise$corr_measurement ||
      !is_stationary(noise$B_sigma) ||
      (noise$noise_type == "nig" &&
       (!is_stationary(noise$B_mu) || !is_stationary(noise$B_nu)))) {
    stop("Forward prediction requires stationary independent Gaussian or NIG innovations.")
  }
  measurement <- ngme$noise
  if (!identical(measurement$noise_type, "normal") || measurement$corr_measurement ||
      measurement$single_V || measurement$share_V || measurement$fix_V ||
      !is_stationary(measurement$B_sigma)) {
    stop("Forward prediction requires independent Gaussian measurement noise of constant variance.")
  }
  if (!is.null(train_idx) &&
      (!is.numeric(train_idx) || !length(train_idx) || any(!is.finite(train_idx)) ||
       any(train_idx != floor(train_idx)) || anyDuplicated(train_idx))) {
    stop("Forward prediction requires a nonempty set of distinct integer train_idx values.")
  }
}

forward_ar1_origin <- function(model, map) {
  validate_prediction_map(map, model$name)
  times <- map[[model$name]]
  grid <- model$operator$mesh$loc
  if (!is.numeric(times) || !length(times) || NCOL(times) != 1L ||
      !all(times %in% grid)) {
    stop("Forward prediction times must be points on the fitted AR(1) mesh.")
  }

  # A has already been subset. Its columns, not row indices or the original
  # data order, identify all states constrained by the training observations.
  observed <- which(Matrix::colSums(abs(model$A)) > 0)
  if (!length(observed)) stop("Forward prediction requires training observations.")
  last <- max(observed)
  if (any(times <= grid[last])) {
    stop("Forward prediction times must be strictly after the last training observation.")
  }
  last
}

# Keep the forward stream separate from posterior and measurement draws.
# The GIG sampler treats zero as a request for a time-based seed.
forward_ar1_seed <- function(seed) {
  1 + (seed + 49999) %% .Machine$integer.max
}

simulate_forward_ar1 <- function(model, samples_W, last, seed) {
  future <- seq.int(last + 1L, nrow(samples_W))
  n <- length(future) * ncol(samples_W)
  noise <- model$noise
  nig <- noise$noise_type == "nig"
  nu <- if (nig) (noise$nu_lower_bound %||% 0) + exp(noise$theta_nu) else 1
  rho <- ar1_th2a(model$theta_K)

  withr::local_preserve_seed()
  innovations <- simulate_noise(
    noise_type = noise$noise_type,
    h_vec = rep(1, n),
    mu_vec = rep(if (nig) noise$theta_mu else 0, n),
    sigma_vec = rep(exp(noise$theta_sigma), n),
    nu_vec = rep(nu, n),
    seed = seed,
    single_V = FALSE
  )
  dim(innovations) <- c(ncol(samples_W), length(future))
  for (i in seq_along(future)) {
    t <- future[i]
    samples_W[t, ] <- rho * samples_W[t - 1L, ] + innovations[, i]
  }
  samples_W
}
