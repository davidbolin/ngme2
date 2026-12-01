#' Generate control specifications for \code{ngme()} function.
#'
#' These are configurations for \code{ngme}
#' optimization process.
#'
#' @details
#' Multi-chain fits check the search every \code{iters_per_check} iterations.
#' All active criteria must pass for every parameter at \code{n_conv_batch}
#' consecutive checkpoints. Both search rules can use the per-parameter
#' Gelman--Rubin statistic (\code{R_hat <= max_R_hat}).
#'
#' The default \code{"stationarity"} rule compares parameter means in the two
#' halves of a recent window. The absolute difference must be at most
#' \code{stationarity_ratio_lim} times the larger of the complete-data
#' standard-error reference and the estimated Monte Carlo error of the
#' difference. The rule allows non-directional movement classified as a flat
#' direction. The \code{"drift"} rule instead uses \code{trend_std_conv_check}
#' to test the fitted drift per 100 iterations against \code{trend_rel_lim}.
#' With the drift-rate test enabled, \code{use_std_check} adds a relative
#' standard deviation check. With either \code{R_hat_conv_check} or
#' \code{trend_std_conv_check} enabled, \code{mc_se_conv_check} can also
#' check Monte Carlo precision for \code{precond_sgd()}.
#'
#' After the search converges, the polish averages further iterates. With a
#' precision reference, it can stop early after two consecutive passing
#' checkpoints. The precision test compares the Monte Carlo error of the
#' average with \code{mc_se_lim * se_stat} and checks for drift once four
#' complete polish batches are available. A single-chain fit runs the search
#' budget and returns its final iterate.
#' @param seed  random seed. Defaults to a seed drawn from the current R
#'   random number stream, so \code{set.seed()} makes the result reproducible.
#' @param burnin          interations for burn-in periods (before optimization)
#' @param iterations      optimization iterations
#' @param estimation      run the estimation process (call C++ in backend)
#' @param standardize_fixed  whether or not standardize the fixed effect. When
#'   \code{TRUE} (default), the design matrix is SVD-standardized internally and
#'   any user-supplied \code{control_ngme(beta_init = ...)} is automatically
#'   mapped from the original design scale to that standardized basis. Set to
#'   \code{FALSE} to keep both the design matrix and any provided
#'   \code{beta_init} on their original scale.
#'
#' @param n_parallel_chain number of parallel chains
#' @param n_batch     \strong{Deprecated}; use \code{iters_per_check}. It set the
#'   checkpoint interval as a division of the iteration budget, so raising
#'   \code{iterations} silently checked less often.
#' @param iters_per_check how many iterations between convergence checkpoints
#'   (default 25). A fixed count, independent of \code{iterations}, which need
#'   not be a multiple of it.
#' @param n_min_batch   minimum number of checkpoints before any convergence
#'   diagnostic is attempted (default 1).
#' @param n_slope_check number of checkpoints used as the regression window for the trend test
#' @param use_std_check include the relative-standard-deviation part of the trend/std
#'   diagnostic. The raw coefficient of variation conflates chain disagreement with
#'   parameter imprecision, so weakly identified parameters can never pass it.
#' @param n_conv_batch number of consecutive checkpoints that must satisfy the criteria
#'   before convergence is declared (default 2). Guards against a single lucky
#'   checkpoint.
#' @param schedule_auto_start arm the polynomial step-size schedule automatically
#'   at the first checkpoint where the drift criterion passes. Defaults to FALSE.
#' @param schedule_min_scale minimum multiplier allowed for the scheduled step size
#'   (default 0.1).
#' @param mc_se_conv_check add a Monte Carlo precision check to a multi-chain
#'   \code{conv_criterion = "drift"} search with \code{precond_sgd()} (default
#'   TRUE). It requires \code{R_hat_conv_check} or \code{trend_std_conv_check}
#'   to be enabled. With both disabled, the search runs its full budget without
#'   a non-convergence warning. For an eligible checkpoint, precision is checked
#'   for parameters with finite Monte Carlo error and a positive finite reference
#'   once the settling period after a step-size reduction has elapsed.
#'   The stationarity search and polish precision test are independent of this flag.
#' @param max_stepsize_decays maximum number of precision-driven step-size reductions
#'   (default 1).
#' @param n_settle_checks number of checkpoints to wait after a step-size reduction
#'   before assessing convergence again (default 3).
#' @param stepsize_decay_precision_gamma factor by which to multiply the step size
#'   at each precision-driven reduction (default 0.5).
#' @param warn_no_convergence emit a warning when the iteration budget is exhausted without
#'   the convergence criteria being met. Set \code{FALSE} for short runs where convergence
#'   is not expected (e.g. fast unit tests).
#' @param std_lim         maximum allowed standard deviation
#' @param trend_lim reported in \code{attr(fit, "conv_diag")} as a reference
#'   for the fitted slope's t-statistic; it no longer gates convergence.
#' @param trend_rel_lim how fast a parameter must actually be MOVING before a
#'   detectable drift counts as non-convergence, as a fraction of the parameter's
#'   own scale per 100 iterations. The default 0.01 reads as "1\% of itself per
#'   100 iterations". The drift test fails when the estimated rate exceeds this limit.
#' @param print_check_info print the convergence information
#' @param start deprecated guard argument. Do not pass model starts through
#'   \code{control_opt()}; use \code{ngme(..., start = previous_fit)} instead.
#' @param start_sd        standard deviation of the initial parameter (1st chain fixed, other chains random), set 0 to be fixed for all chains
#' @param optimizer choose different sgd optimization method,
#' currently support "sgd", "sgld", "precond_sgd", "momentum", "adagrad", "rmsprop", "adam", "adamW"
#' see ?sgd, ?precond_sgd, ?momentum, ?adagrad, ?rmsprop, ?adam, ?adamW
#'
#' @param max_num_threads maximum number of threads used for parallel computing, by default will be set same as n_parallel_chain.
#' If it is more than n_parallel_chain, the rest will be used to parallel different replicates of the model.
#' @param step_clip how the per-iteration step is limited.
#'   \describe{
#'     \item{\code{"value"}}{the historical behaviour: clip each component at
#'       \code{max_absolute_step}. Because components are truncated
#'       independently, it rotates the search direction.}
#'     \item{\code{"norm"}}{rescale the whole vector when its length exceeds
#'       \code{max_absolute_step * sqrt(p)}.}
#'     \item{\code{"adaptive"}}{the default: rescale only steps far out of line
#'       with the recent typical step length (\code{step_clip_factor} times a
#'       running average of it), with the \code{"norm"} cap as a backstop.
#'       Blow-ups are orders of magnitude out and are caught; a step that is
#'       merely larger than usual, because the method is accumulating one, is
#'       not.}
#'   }
#' @param step_clip_factor for \code{step_clip = "adaptive"}, how many times the
#'   recent typical step length is still considered a normal step.
#' @param max_relative_step   max relative step allowed in 1 iteration
#' @param max_absolute_step   max absolute step allowed in 1 iteration
#' @param trend_std_conv_check enable the drift-rate test under \code{conv_criterion = "drift"}
#'   (uses \code{trend_rel_lim}, \code{n_slope_check}, and optionally \code{std_lim}).
#' @param solver_backend backend in ("eigen", "cholmod", "accelerate", "pardiso").
#'   Defaults to "accelerate" on macOS and "cholmod" elsewhere.
#'   Note that the speed of "cholmod" is set by the BLAS R itself is linked against,
#'   and with R's bundled reference BLAS those kernels run one to two orders of
#'   magnitude below a tuned one. Thus, link R against OpenBLAS or MKL before fitting
#'   large models.
#' @param solver_order fill-reducing ordering for the \code{"accelerate"}
#'   backend. The ordering fixes the fill of the Cholesky factor and so the
#'   cost of every factorization, which is the largest single item in a fit
#'   with a high-dimensional latent field.
#'   \code{"auto"} (default) analyzes the pattern under each candidate ordering
#'   and keeps the one giving the smallest factor.
#'   Its cost is a fixed amount of extra symbolic work at setup, so pass
#'   \code{"default"} (leave Apple's choice, which is AMD) for a short fit.
#'   \code{"amd"} and \code{"metis"} (nested dissection) force one ordering.
#' @param trace_block_probe estimate the operator-side traces of a non-separable
#'   spacetime model with structured probes rather than a dense inverse of each
#'   spatial block. Default \code{FALSE}.
#' @param solver_type factorization type: "llt" or "ldlt"
#' @param nonsym_solver how the operator matrix \code{K} of a non-symmetric
#'   model is factorized when estimating \code{tr(K^-1 dK)}.
#'   "normal_equations" (default) takes a Cholesky of \code{t(K) K} and applies
#'   \code{K^-1} as \code{(t(K) K)^-1 t(K)}; "lu" takes a sparse LU of
#'   \code{K}. The Cholesky is the cheaper of the two for every non-symmetric
#'   operator here. Its one cost is that it squares the
#'   condition number of \code{K}, so switch to "lu" for an operator so
#'   ill-conditioned that the Cholesky of \code{t(K) K} fails.
#' @param rao_blackwellization  replace the sampled latent field by its conditional
#'   expectation \code{E[W | Y, V]} in the gradient (default \code{TRUE}).
#' @param n_trace_iter  use how many iterations to approximate the trace (Hutchinson’s trick).
#'   The starting probe budget; with \code{trace_adapt = TRUE} it is retuned during the run.
#' @param polish_iterations maximum iterations of the post-convergence polish,
#'   whose averaged iterates (Polyak-Ruppert) are the reported estimate. It is a
#'   cap and the polish stops earlier once the precision and drift tests pass.
#'   The polish runs only after search convergence. Without polish the
#'   estimate uses the final iterate of each chain. The budget is capped at the iterations actually
#'   run only under \code{conv_criterion = "drift"}; under \code{"stationarity"}
#'   (the default) the full \code{polish_iterations} is available however short
#'   the search was.
#' @param polish_decay_alpha exponent of the step-size decay applied during the
#'   polish, as \code{(1 + i/polish_decay_t0)^-alpha} in the polish iterations
#'   \code{i}. Set 0 to hold the polish step size constant.
#' @param polish_decay_t0 timescale of that decay, in polish iterations.
#' @param conv_criterion which stopping rule the search phase uses:
#'   \code{"stationarity"} (default) or \code{"drift"}.
#' @param stationarity_window length of the comparison window in sub-batch means.
#'   \code{0} (default) derives it from the measured correlation length.
#' @param stationarity_eff effective samples per half-window when the window is
#'   derived (default 1.5).
#' @param schedule_arm_z threshold for arming the optional step-size schedule
#'   (\code{stepsize_control}). It does not gate the stationarity criterion,
#'   which uses \code{stationarity_ratio_lim}.
#' @param polish_floor_frac lower bound on the polish step, as a fraction of
#'   the step the polish starts from (default 0.25).
#' @param n_trace_iter_k probe budget for the operator traces, which feed both
#'   the gradient of the operator parameters and the operator block of the
#'   preconditioner. \code{NA} (the default) uses \code{n_trace_iter}. A probe
#'   against the operator is cheaper than one against the full precision, so the
#'   two need not be carried at the same value.
#' @param trace_adapt_k whether \code{trace_adapt} also retunes the probe budget
#'   used for the operator traces, which enter the gradient of the operator
#'   parameters. Without it only the budget for the block precision is retuned
#'   and the operator keeps the budget it was built with. Off by default.
#' @param stationarity_ratio_lim how far a parameter may move between the two
#'   halves of the window, as a multiple of the reference described above (default 1.0).
#' @param stationarity_dir_lim directionality threshold for classifying a parameter
#'   that fails the stationarity magnitude test as a flat direction. Let \code{d}
#'   be its last \code{n} signed half-window differences and
#'   \code{dir = abs(sum(d)) / sum(abs(d))}. With \code{stationarity_dir_scaled = TRUE}
#'   (default), the classification requires \code{dir * sqrt(n) < stationarity_dir_lim}.
#'   With scaling disabled, it requires \code{dir < stationarity_dir_lim}.
#'   The default limit is \code{0.5 * sqrt(6)}, equivalent to a raw ratio below
#'   0.5 at the default scaled history length of six. For that raw cutoff with
#'   scaling disabled, set \code{stationarity_dir_lim = 0.5}.
#' @param mc_se_lim target for the polish, as a multiple of the statistical
#'   error: it runs until the Monte Carlo error of the reported average falls
#'   under \code{mc_se_lim * se_stat}. Total error is then about
#'   \code{sqrt(1 + mc_se_lim^2) * se_stat} and the cost goes as
#'   \code{1 / mc_se_lim^2}, so tightening it is quadratically expensive for a
#'   shrinking return. The default is 0.7. This is also the limit for the
#'   optional drift-search precision check described under \code{mc_se_conv_check}.
#' @param stationarity_dir_scaled compare \code{dir * sqrt(n)} against
#'   \code{stationarity_dir_lim} rather than \code{dir} alone, and hold the
#'   direction history to \code{stationarity_min_checks} rather than twice it.
#'   \code{dir = |sum d| / sum|d|} has expectation \code{1/sqrt(n)} under a
#'   stationary null, so a fixed threshold gets steadily more permissive as the
#'   history fills, and the window length ends up setting the test's strictness.
#'   Scaling by \code{sqrt(n)} holds it constant, which matters because the
#'   direction this errs in is premature release of a drifting parameter.
#' @param stationarity_min_checks checkpoints of history required before a
#'   parameter may be called a flat direction (default 6).
#' @param polish_stepsize_factor multiplies the step size at the moment the
#'   polish begins. Default 1.0.
#' @param selinv_max_fill use the exact selected (Takahashi) inverse for the
#'   Rao-Blackwell traces of the block precision when the Cholesky factor of QQ
#'   has \code{nnz(L)/n} at or below this, and Hutchinson probes otherwise.
#'   Triangular operators (ar1, ou, arma) and 1-d meshes give a banded QQ with a
#'   ratio near 2-3, where the exact route is both cheaper and free of probe
#'   noise; a 2-d mesh is nearer 35, where it is far slower. Set to 0 to always
#'   probe. This is a fill threshold rather than a cost comparison on purpose:
#'   the two routes reach very different fractions of peak throughput per
#'   operation -- a probe is a triangular solve over a block of right-hand sides
#'   and vectorises better the denser the factor gets, while the Takahashi
#'   recursion is a scalar scatter/gather -- and the spread between them is
#'   wider than the margin that separates the models wanting one route from
#'   those wanting the other, so counting operations does not decide it.
#' @param n_fisher_probes probe budget for the expected-information estimate the
#'   preconditioner uses for the measurement scale. \code{NA} (the default)
#'   follows \code{n_trace_iter}, which is how it has been sized until now --
#'   but that budget is chosen against gradient variance, which is a different
#'   target, so the two can be set apart.
#' @param selinv_cost_ratio how much dearer one exact selected inverse of the
#'   OPERATOR may be than the probe budget it replaces and still be preferred.
#'   This governs the operator traces only; the block precision is gated by
#'   \code{selinv_max_fill}. Both sides are counted in operations, read off the
#'   factor's sparsity pattern once at the start of a fit, and the choice is
#'   then fixed for the run. Counting rather than timing is what keeps a fit
#'   reproducible: a rule that consults the clock can decide differently on a
#'   busy machine. Above one because the exact route carries no estimation
#'   variance, which probing cannot buy at any finite budget. The comparison is
#'   only trusted here because on the operator side it is not close -- the
#'   operator's factor is far sparser than the probes it replaces, and every
#'   model tested clears the threshold by more than an order of magnitude.
#' @param selinv_max_fill_k the same bound for the operator traces, and
#'   \code{Inf} by default, so there the operation-count comparison always
#'   decides and no fill threshold pre-empts it. The operator can afford that
#'   where the block precision cannot: its traces are taken once per optimizer
#'   iteration, whereas the block-precision traces are retaken on every Gibbs
#'   pass, so the exact route is charged far less over a run, and for operators
#'   that factor into a tensor product it decomposes through the factors.
#'   Set a finite value to restore a hard gate.
#' @param trace_adapt size the Hutchinson probe count automatically (default \code{TRUE}).
#'   The estimator's own variance falls as 1/N and is measured from the spread of the probes,
#'   while the Gibbs sampling noise is measured across iterations; the budget is set so the
#'   former is \code{trace_adapt_frac} of the latter. Only active when Rao-Blackwellisation
#'   is on, since that is where the trace estimators feed the gradient.
#' @param trace_adapt_frac target share of the total gradient variance carried by the trace
#'   estimator (default 0.1, i.e. it adds about 5\% to the gradient standard deviation). A
#'   deadband leaves the budget alone while the measured share is within a factor of two of
#'   this, so the achieved share settles between roughly \code{0.5 * trace_adapt_frac} and
#'   \code{2 * trace_adapt_frac}. Updates are damped and capped at 25\% per step, so the
#'   budget approaches its target over several updates rather than jumping.
#' @param trace_adapt_every minimum iterations between probe-budget updates,
#'   rounded up to the next convergence checkpoint. The budget is changed only
#'   at those checkpoints, because that is where the parallel chains meet: every
#'   chain is given the same budget, since \code{R_hat} reads the spread between
#'   chains as evidence about the spread within them and chains probing at
#'   different budgets carry different estimator variances.
#'
#'   Because each update is capped at 25\%, this also sets how far the budget can
#'   travel in a run, and the default is deliberately slow: it leaves the budget
#'   near where it started. Lowering it lets the budget reach what the
#'   measurement asks for, which is worth doing when the trace estimator is the
#'   only noise in the gradient -- an all-Gaussian Rao-Blackwell fit -- and is
#'   wasted work when it is not. With a non-Gaussian noise the Gibbs sampling
#'   carries most of the gradient variance, extra probes do not move the
#'   estimate, and the budget is sized off the worst-served parameter, which
#'   raises it anyway. Measure before lowering it.
#' @param trace_adapt_min,trace_adapt_max bounds on the adapted probe count.
#' @param trace_adapt_rule how \code{trace_adapt} sizes the probe budget.
#'   \describe{
#'     \item{"cost"}{(default) hold the budget through the search and size it in
#'       the polish to minimise the variance of the reported estimate per unit
#'       of work: \eqn{N^* = \sqrt{(P/V_{gibbs})(a/b)}}, capped where the probes
#'       cost as much as the rest of a pass. Under this rule an all-Gaussian
#'       Rao-Blackwell fit -- where the probes are the only gradient noise --
#'       also gets the cheapest usable colouring from the first iteration.}
#'     \item{"share"}{size the budget so the trace estimator carries
#'       \code{trace_adapt_frac} of the gradient variance, retuned throughout
#'       the search. The behaviour before the cost rule existed.}
#'   }
#'
#'   \code{"share"} targets a share of a quantity that contains the thing being
#'   controlled, so on a converging fit it reduces to holding probe noise to a
#'   fraction of the drift, and the budget climbs to \code{trace_adapt_max}
#'   whatever it measures. \code{"cost"} has no such hole and responds to a
#'   better estimator by asking for fewer probes.
#'
#'   Two limits. A fit that never converges never polishes, so its budget stays
#'   where the search put it -- fine unless the probes are what is holding it
#'   back; \code{"share"} is the fallback if a fit needs its budget to grow.
#'   And the cost model treats the per-probe cost as constant when wider probe
#'   blocks are cheaper per column, so it under-spends rather than over-spends.
#' @param trace_probing structure the Hutchinson probes against the sparsity of
#'   the model rather than drawing them densely (default \code{TRUE}).
#'
#'   The error of a Hutchinson estimate is carried by the off-diagonal terms,
#'   and no choice of probe distribution removes them. What does is the support:
#'   colour the graph of the precision so that two indices share a colour only
#'   when they are several edges apart, and give each probe signs on one colour
#'   class only. The surviving terms are pairs within a class, whose entry of
#'   the inverse has already decayed. Still exactly unbiased; the variance falls
#'   geometrically in the colouring distance where more dense probes buy only
#'   \eqn{1/\sqrt{N}}.
#'
#'   It does not raise the probe count: the distance is the largest whose colour
#'   count fits the budget in force, leftover budget goes into repeat sign draws,
#'   and a budget too small for a distance-1 colouring falls back to dense
#'   probes. The colour count is set by the mesh's local connectivity, not its
#'   size, so the same budget buys the same structure at any \code{n}.
#'
#'   The gain is in the block-precision traces and \eqn{tr(K^{-1} dK)}. The
#'   Hessian pair \eqn{tr(K^{-1}K_k K^{-1}K_j)} gains little -- two inverses
#'   roughly double the decay length -- but rides the same probe block.
#' @param trace_probing_max_dist largest colouring distance \code{trace_probing}
#'   may consider (default 4). The budget bounds the probe count either way, so
#'   this only widens the search for a usable colouring; each colouring is
#'   computed once per sparsity pattern and cached.
#' @param trace_probing_raise_budget the most \code{n_trace_iter} may be
#'   multiplied by to reach the smallest budget at which \code{trace_probing}
#'   engages (default \code{1}, i.e. never). A colouring costs one probe per
#'   colour and that count is a property of the mesh, so a small
#'   \code{n_trace_iter} can sit below the point where any colouring fits.
#'   Raising this lets the budget climb to that point and no further, bounded
#'   also by \code{trace_adapt_max}; a bound below the floor raises nothing
#'   rather than raising partway. It is off by default because the extra probes
#'   were measured to buy accuracy but not convergence. Ignored under
#'   \code{trace_adapt_rule = "cost"}, which makes this decision itself.
#'
#' @param verbose print estimation
#' @param store_traj store the optimizer trajectory for diagnostics (set FALSE to reduce memory)
#' @param sampling_strategy subsampling method of replicates of model, c("all", "ws")
#' "all" means using all replicates in each iteration,
#' "ws" means weighted sampling (each iteration use 1 replicate to compute the gradient, the sample probability is proption to its number of observations)
#' @param stepsize_control unified stepsize configuration created by
#'   \code{stepsize_control()}, \code{poly_decay()}, or \code{batch_decay()}.
#'   For polynomial schedule, \code{poly_decay(..., burnin_iter = B)} keeps
#'   schedule scale at 1 for the first \code{B} iterations, then starts decay
#'   with reset local time index.
#' @param nig_param_std optimizer coordinates for latent and measurement NIG
#'   noise, following Cabral, Bolin and Rue (2023). The transformation requires
#'   one free coefficient each for \code{mu}, \code{sigma} and \code{nu}, with
#'   unshifted \code{nu}. Measurement noise must also be uncorrelated with
#'   constant unit bases. Other components use native coordinates. The native
#'   variance \code{h(sigma^2 + mu^2/nu)} is shared by all three, giving a long
#'   flat ridge; these coordinates turn that ridge into an axis. Only the
#'   optimiser's coordinates change and the objective, the priors and the
#'   reported estimates stay native, so fits remain comparable across settings.
#'
#'   \describe{
#'     \item{0}{native \code{(theta_mu, log sigma, log nu)}}
#'     \item{1}{standardised \code{(log sigma_marg, zeta,
#'       log eta)} with \code{eta = 1/nu}, \code{zeta = mu/sigma} and
#'       \code{sigma_marg = sqrt(sigma^2 + mu^2/nu)} the marginal SD}
#'     \item{2}{additionally orthogonalised,
#'       \code{zeta* = zeta sqrt(eta)}, \code{eta* = eta / xi^2} with
#'       \code{xi = 1 + zeta*^2 - |zeta*| sqrt(1 + zeta*^2)}, which makes the
#'       kurtosis invariant to skewness}
#'     \item{3}{as 2 with \code{zeta*} carried as \code{asinh(zeta*)}, which
#'       keeps the skewness coordinate unbounded and better scaled (default)}
#'   }
#' @param precond_meas_sigma curvature \code{precond_sgd()} uses for the
#'   measurement noise \code{sigma}.
#'   \describe{
#'     \item{"auto"}{(default) the marginal Fisher information for non-Gaussian
#'       measurement noise, the complete-data Hessian for Gaussian noise.}
#'     \item{"fisher"}{always the marginal Fisher information, with the latent
#'       field integrated out. It keeps \code{sigma} from stalling near zero
#'       when the starting values are poor, e.g. fixed effects started far
#'       from their OLS estimates, at some extra cost per iteration.}
#'     \item{"complete"}{always the complete-data Hessian. Only supported for
#'       Gaussian measurement noise; other noise uses \code{"fisher"}, with a
#'       warning.}
#'   }
#'   Only used for uncorrelated measurement noise.
#' @param fisher_refresh_every how often, in iterations, the Fisher information
#'   for the measurement \code{sigma} is recomputed (default 10). It is also
#'   recomputed as soon as \code{sigma} has moved by more than 5\%, and is
#'   never computed more than once per iteration.
#' @param robust use robust mode in the backend optimizer/model updates
#' @param continue_chains make \code{ngme(start = previous_fit)} a true
#'   continuation (default \code{TRUE}). Three things follow from it:
#'   \code{start_sd} is not applied,  each chain resumes
#'   from its OWN final parameters and its own latent state (\code{W} and the
#'   mixing variables \code{V}); and
#'   the stored optimisation trajectory is concatenated across the restarts
#'   instead of replaced. A run split into chunks is then the same optimisation
#'   as one long run.
#'
#'   Set \code{FALSE} to recover the old behaviour, which is what you want if
#'   you are deliberately re-dispersing chains from a fitted point to test
#'   whether they return to it. The per-chain part is skipped, with a warning,
#'   when the previous fit has a different parameterization; the no-jitter part
#'   still applies, since it needs nothing from the previous fit but the fact
#'   that it is one.
#' @param R_hat_conv_check use the R-hat diagnostic for convergence checking
#' @param max_R_hat maximum allowed R_hat
#' @return list of control variables
#' @export
control_opt <- function(
    seed = ngme_random_seed(),
    burnin = 100,
    iterations = 500,
    estimation = TRUE,
    standardize_fixed = TRUE,
    n_batch = NULL,
    iters_per_check = 25,
    optimizer = precond_sgd(),
    start = NULL,
    start_sd = 0.5,
    # parallel options
    n_parallel_chain = 4,
    max_num_threads = n_parallel_chain,
    print_check_info = FALSE,
    max_relative_step = 0.5,
    max_absolute_step = 0.5,
    step_clip = c("adaptive", "norm", "value"),
    step_clip_factor = 5,
    rao_blackwellization = TRUE,
    n_trace_iter = 10,
    polish_iterations = 2000L,
    polish_stepsize_factor = 1.0,
    polish_decay_alpha = 0.6,
    polish_decay_t0 = 13.5,
    selinv_max_fill = 4,
    selinv_cost_ratio = 2,
    n_fisher_probes = NA_integer_,
    selinv_max_fill_k = Inf,
    trace_adapt = TRUE,
    trace_adapt_frac = 0.1,
    trace_adapt_every = 100L,
    trace_adapt_min = 5L,
    trace_adapt_max = 200L,
    trace_adapt_rule = c("cost", "share"),
    trace_probing = TRUE,
    trace_probing_max_dist = 4L,
    trace_probing_raise_budget = 1,
    n_trace_iter_k = NA_integer_,
    trace_adapt_k = FALSE,
    trace_block_probe = FALSE,
    sampling_strategy = "all",
    solver_backend = if (Sys.info()["sysname"] == "Darwin") "accelerate" else "cholmod",
    solver_type = "llt",
    nonsym_solver = "normal_equations",
    solver_order = c("auto", "default", "amd", "metis"),
    # opt print
    verbose = FALSE,
    store_traj = TRUE,
    robust = FALSE,
    nig_param_std = 3,
    precond_meas_sigma = c("auto", "fisher", "complete"),
    fisher_refresh_every = 10L,
    stepsize_control = NULL,
    n_min_batch = 1,
    n_slope_check = 3,
    trend_std_conv_check = TRUE,
    std_lim = 0.01,
    trend_lim = 2,
    trend_rel_lim = 0.01,
    use_std_check = FALSE,
    n_conv_batch = 2,
    warn_no_convergence = TRUE,
    schedule_auto_start = FALSE,
    schedule_min_scale = 0.1,
    schedule_arm_z = 2,
    stationarity_window = 0L,
    stationarity_eff = 1.5,
    polish_floor_frac = 0.25,
    stationarity_ratio_lim = 1.0,
    stationarity_dir_lim = 0.5 * sqrt(6),
    stationarity_min_checks = 6L,
    stationarity_dir_scaled = TRUE,
    conv_criterion = c("stationarity", "drift"),
    mc_se_conv_check = TRUE,
    mc_se_lim = 0.7,
    max_stepsize_decays = 1L,
    n_settle_checks = 3L,
    stepsize_decay_precision_gamma = 0.5,
    continue_chains = TRUE,
    R_hat_conv_check = TRUE,
    max_R_hat = 1.1) {
  step_clip <- match.arg(step_clip)
  precond_meas_sigma <- match.arg(precond_meas_sigma)
  stopifnot(
    "fisher_refresh_every must be a positive whole number" =
      length(fisher_refresh_every) == 1 && is.finite(fisher_refresh_every) &&
      fisher_refresh_every >= 1 && fisher_refresh_every == round(fisher_refresh_every)
  )
  strategy_list <- c("all", "ws")
  solver_backend_list <- c("eigen", "cholmod", "accelerate", "pardiso")
  solver_factor_list <- c("llt", "ldlt")
  nonsym_solver_list <- c("lu", "normal_equations")
  stepsize_decay_list <- c("none", "grad_norm_plateau", "trend")
  stepsize_schedule_list <- c("constant", "poly")

  if (!is.null(start)) {
    stop(
      "`start` is not a `control_opt()` argument. ",
      "Pass previous fits via `ngme(..., start = previous_fit)` instead.",
      call. = FALSE
    )
  }

  if (is.null(stepsize_control)) {
    stepsize_control <- .default_stepsize_control()
  }
  stopifnot(inherits(stepsize_control, "ngme_stepsize_control"))
  stepsize_decay_method <- stepsize_control$decay$method
  stepsize_decay_patience <- stepsize_control$decay$patience
  stepsize_decay_gamma <- stepsize_control$decay$gamma
  stepsize_decay_min_delta <- stepsize_control$decay$min_delta
  stepsize_decay_warmup <- stepsize_control$decay$warmup
  stepsize_decay_min_stepsize <- stepsize_control$decay$min_stepsize
  stepsize_schedule_method <- stepsize_control$schedule$method
  stepsize_schedule_alpha <- stepsize_control$schedule$alpha
  stepsize_schedule_t0 <- stepsize_control$schedule$t0
  stepsize_schedule_burnin_iter <- stepsize_control$schedule$burnin_iter

  numerical_eps <- 1e-5
  if (optimizer$method == "precond_sgd") {
    numerical_eps <- optimizer$numerical_eps
  }

  # `iters_per_check` is how often the convergence checks run, and is now the
  # only way to set that. `n_batch` survives below as a DERIVED count -- how
  # many checkpoints a run will have -- which sizes the diagnostic buffers and
  # bounds the trend window; it is no longer something a caller sets.
  # Deprecation notices fire once per session: a fit is often called in a loop,
  # and a warning repeated hundreds of times buries whatever else is reported.
  .warn_once <- function(...) {
    if (!isTRUE(getOption("ngme2.n_batch_deprecated_warned", FALSE))) {
      options(ngme2.n_batch_deprecated_warned = TRUE)
      warning(..., call. = FALSE)
    }
  }
  if (!is.null(n_batch)) {
    # Deprecated, and NOT translated into iters_per_check. It set the interval
    # as a division of the iteration budget, so raising `iterations` silently
    # checked less often and a run sat past its convergence point; honouring it
    # would preserve exactly the behaviour it is deprecated for. The explicit
    # iters_per_check wins if one was given, otherwise the default applies.
    if (!missing(iters_per_check)) {
      .warn_once("n_batch is deprecated and was ignored in favour of ",
                 "iters_per_check = ", iters_per_check, ".")
    } else {
      .warn_once("n_batch is deprecated and was IGNORED; the convergence ",
                 "checks now run every iters_per_check = ", iters_per_check,
                 " iterations regardless of `iterations`. Pass ",
                 "iters_per_check to choose the interval.")
    }
  }
  stopifnot(
    "iters_per_check must be a positive whole number" =
      length(iters_per_check) == 1 && is.finite(iters_per_check) &&
      iters_per_check >= 1 && iters_per_check == round(iters_per_check)
  )
  iters_per_check <- min(as.integer(iters_per_check), as.integer(iterations))
  # How many checkpoints the buffers must hold. `iterations` need NOT be a
  # multiple of the interval: the final batch is clamped in C++.
  n_batch <- as.integer(ceiling(iterations / iters_per_check))
  # The trend window cannot be longer than the run has checkpoints. It used to
  # follow n_batch by construction; now that the interval is fixed, a short run
  # can have fewer checkpoints than the default window.
  n_slope_check <- min(as.integer(n_slope_check), n_batch)
  # n_min_batch and n_slope_check are denominated in CHECKPOINTS, so their
  # meaning moves with the interval; neither can exceed the number of
  # checkpoints a run will have. Clamping preserves the intent -- "wait this
  # long before believing the diagnostic" -- where erroring would only punish a
  # caller for a unit they did not choose.
  n_min_batch <- min(as.integer(n_min_batch), n_batch)

  # resolve solver backend + factorization; send both to C++ and let it map
  solver_backend <- match.arg(solver_backend, solver_backend_list)
  solver_factor <- match.arg(solver_type, solver_factor_list)
  nonsym_solver <- match.arg(nonsym_solver, nonsym_solver_list)
  solver_order <- match.arg(solver_order)
  # -1 leaves Accelerate's own default in place; the rest are SparseOrder_t.
  solver_order_idx <- c(default = -1L, auto = -2L, amd = 2L, metis = 3L)[[solver_order]]
  stepsize_decay_method <- match.arg(stepsize_decay_method, stepsize_decay_list)
  stepsize_schedule_method <- match.arg(stepsize_schedule_method, stepsize_schedule_list)
  solver_backend_idx <- match(solver_backend, solver_backend_list) - 1L
  solver_factor_idx <- match(solver_factor, solver_factor_list) - 1L
  nonsym_solver_idx <- match(nonsym_solver, nonsym_solver_list) - 1L

  if (identical(optimizer$method, "sgld") &&
      identical(stepsize_schedule_method, "constant") &&
      identical(stepsize_decay_method, "none")) {
    warning(
      "optimizer = sgld() is using constant stepsize (no decay). ",
      "For asymptotically exact SGLD sampling, use diminishing stepsize ",
      "(e.g., stepsize_control = poly_decay(alpha = 0.6, t0 = 10)).",
      call. = FALSE
    )
  }

  # platform guard: accelerate only on macOS; pardiso disabled on macOS builds without MKL
  is_mac <- Sys.info()["sysname"] == "Darwin"
  if (solver_backend == "pardiso" && !has_pardiso()) {
    stop(
      "solver_backend 'pardiso' requires MKL (compiled with USEMKL). ",
      "Reinstall ngme2 with MKLROOT set so MKL/Pardiso can be enabled."
    )
  }
  if (is_mac && solver_backend == "pardiso" && !has_pardiso()) {
    stop("solver_backend 'pardiso' is not available on this macOS build; reinstall with MKLROOT to enable Pardiso.")
  }
  if (!is_mac && solver_backend == "accelerate") {
    stop("solver_backend 'accelerate' is only available on macOS")
  }

  stopifnot(
    sampling_strategy %in% strategy_list,
    "start_sd must be a numeric scalar" =
      is.numeric(start_sd) && length(start_sd) == 1 && is.finite(start_sd),
    is.numeric(max_num_threads) && length(max_num_threads) == 1,
    iterations > 0 && n_batch > 0,
    "n_min_batch must be numeric" = is.numeric(n_min_batch),
    "n_min_batch must be a single value" = length(n_min_batch) == 1,
    "n_min_batch must be greater than 0" = n_min_batch > 0,
    "n_min_batch cannot be greater than n_batch" = n_min_batch <= n_batch,
    is.numeric(n_slope_check) && length(n_slope_check) == 1 &&
      n_slope_check > 0 && n_slope_check <= n_batch,
    inherits(optimizer, "ngme_optimizer"),
    "solver backend must map to 0:3" = solver_backend_idx %in% 0:3,
    "solver factor must be 0 (llt) or 1 (ldlt)" = solver_factor_idx %in% 0:1,
    "stepsize_decay must be one of 'none' or 'grad_norm_plateau'" =
      stepsize_decay_method %in% stepsize_decay_list,
    "stepsize_decay_patience must be >= 1" =
      stepsize_decay_method == "none" ||
        (is.numeric(stepsize_decay_patience) && length(stepsize_decay_patience) == 1 &&
          stepsize_decay_patience >= 1),
    "stepsize_decay_gamma must be in (0, 1)" =
      stepsize_decay_method == "none" ||
        (is.numeric(stepsize_decay_gamma) && length(stepsize_decay_gamma) == 1 &&
          stepsize_decay_gamma > 0 && stepsize_decay_gamma < 1),
    "stepsize_decay_min_delta must be >= 0" =
      stepsize_decay_method == "none" ||
        (is.numeric(stepsize_decay_min_delta) &&
          length(stepsize_decay_min_delta) == 1 && stepsize_decay_min_delta >= 0),
    "stepsize_decay_warmup must be >= 0" =
      stepsize_decay_method == "none" ||
        (is.numeric(stepsize_decay_warmup) && length(stepsize_decay_warmup) == 1 &&
          stepsize_decay_warmup >= 0),
    "stepsize_decay_min_stepsize must be >= 0" =
      stepsize_decay_method == "none" ||
        (is.numeric(stepsize_decay_min_stepsize) &&
          length(stepsize_decay_min_stepsize) == 1 && stepsize_decay_min_stepsize >= 0),
    "stepsize_schedule must be one of 'constant' or 'poly'" =
      stepsize_schedule_method %in% stepsize_schedule_list,
    "stepsize_schedule_alpha must be numeric scalar" =
      is.numeric(stepsize_schedule_alpha) && length(stepsize_schedule_alpha) == 1,
    "stepsize_schedule_t0 must be a non-negative numeric scalar" =
      is.numeric(stepsize_schedule_t0) && length(stepsize_schedule_t0) == 1 &&
        stepsize_schedule_t0 >= 0,
    "stepsize_schedule_burnin_iter must be a non-negative integer scalar" =
      is.numeric(stepsize_schedule_burnin_iter) &&
        length(stepsize_schedule_burnin_iter) == 1 &&
        is.finite(stepsize_schedule_burnin_iter) &&
        stepsize_schedule_burnin_iter >= 0 &&
        abs(stepsize_schedule_burnin_iter - round(stepsize_schedule_burnin_iter)) <
          sqrt(.Machine$double.eps),
    "for stepsize_schedule='poly', alpha must satisfy 1/2 < alpha < 1" =
      stepsize_schedule_method != "poly" ||
        (stepsize_schedule_alpha > 0.5 && stepsize_schedule_alpha < 1)
  )

  trace_adapt_rule <- match.arg(trace_adapt_rule)
  stopifnot(
    "trace_probing must be a single TRUE or FALSE" =
      is.logical(trace_probing) && length(trace_probing) == 1 &&
        !is.na(trace_probing),
    "trace_probing_max_dist must be a positive integer scalar" =
      is.numeric(trace_probing_max_dist) &&
        length(trace_probing_max_dist) == 1 &&
        is.finite(trace_probing_max_dist) && trace_probing_max_dist >= 1,
    "trace_probing_raise_budget must be a single number >= 1" =
      is.numeric(trace_probing_raise_budget) &&
        length(trace_probing_raise_budget) == 1 &&
        is.finite(trace_probing_raise_budget) &&
        trace_probing_raise_budget >= 1
  )
  trace_probing_max_dist <- as.integer(trace_probing_max_dist)

  # variance reduction techniques (not used for now)
  {
    reduce_var <- FALSE
    reduce_power <- 0.75
    threshold <- 1e-5
    window_size <- 1
    stopifnot(
      "reduceVar should be in (0.5,1]" =
        (reduce_power > 0.5) && (reduce_power <= 1)
    )
  }

  control <- list(
    seed = seed,
    start_sd = start_sd,
    burnin = burnin,
    iterations = iterations,
    estimation = estimation,
    standardize_fixed = standardize_fixed,
    n_parallel_chain = n_parallel_chain,
    n_batch = n_batch,
    iters_per_check = iters_per_check,
    n_min_batch = n_min_batch, # minimum batches before checking
    n_slope_check = n_slope_check, # window for trend regression
    std_lim = std_lim,
    trend_lim = trend_lim,
    trend_rel_lim = trend_rel_lim,
    use_std_check = use_std_check,
    n_conv_batch = n_conv_batch,
    warn_no_convergence = warn_no_convergence,
    schedule_auto_start = schedule_auto_start,
    schedule_min_scale = schedule_min_scale,
    schedule_arm_z = schedule_arm_z,
    stationarity_window = stationarity_window,
    stationarity_eff = stationarity_eff,
    polish_floor_frac = polish_floor_frac,
    stationarity_ratio_lim = stationarity_ratio_lim,
    stationarity_dir_lim = stationarity_dir_lim,
    stationarity_min_checks = as.integer(stationarity_min_checks),
    stationarity_dir_scaled = stationarity_dir_scaled,
    conv_criterion = match.arg(conv_criterion),
    mc_se_conv_check = mc_se_conv_check,
    mc_se_lim = mc_se_lim,
    max_stepsize_decays = as.integer(max_stepsize_decays),
    n_settle_checks = as.integer(n_settle_checks),
    stepsize_decay_precision_gamma = stepsize_decay_precision_gamma,
    continue_chains = continue_chains,
    num_threads = c(
      max(min(n_parallel_chain, max_num_threads), 1),
      max(floor(max_num_threads / n_parallel_chain), 1)
    ),
    rao_blackwellization = rao_blackwellization,
    n_trace_iter = n_trace_iter,
    polish_iterations = polish_iterations,
    polish_stepsize_factor = polish_stepsize_factor,
    polish_decay_alpha = polish_decay_alpha,
    polish_decay_t0 = polish_decay_t0,
    selinv_max_fill = selinv_max_fill,
    selinv_cost_ratio = selinv_cost_ratio,
    n_fisher_probes = as.integer(n_fisher_probes),
    selinv_max_fill_k = selinv_max_fill_k,
    trace_adapt = trace_adapt,
    trace_adapt_frac = trace_adapt_frac,
    trace_adapt_every = trace_adapt_every,
    trace_adapt_min = trace_adapt_min,
    trace_adapt_max = trace_adapt_max,
    trace_adapt_rule = trace_adapt_rule,
    trace_probing = trace_probing,
    trace_probing_max_dist = trace_probing_max_dist,
    trace_probing_raise_budget = trace_probing_raise_budget,
    n_trace_iter_k = as.integer(n_trace_iter_k),
    trace_adapt_k = trace_adapt_k,
    trace_block_probe = trace_block_probe,
    print_check_info = print_check_info,
    verbose = verbose,
    store_traj = store_traj,
    sampling_strategy = which(strategy_list == sampling_strategy) - 1, # start from 0
    max_relative_step = max_relative_step,
    max_absolute_step = max_absolute_step,
    step_clip_mode = match(step_clip, c("value", "norm", "adaptive")) - 1L,
    step_clip_factor = step_clip_factor,
    trend_std_conv_check = trend_std_conv_check,

    # preconditioner related
    numerical_eps = numerical_eps,

    # optimization method related
    stepsize = optimizer$stepsize,
    sgd_method = optimizer$method,
    sgd_parameters = optimizer$sgd_parameters,
    line_search = optimizer$line_search,

    # solver related
    solver_backend = solver_backend_idx,
    solver_factor = solver_factor_idx,
    nonsym_solver = nonsym_solver_idx,
    solver_order = solver_order_idx,

    # stepsize decay
    stepsize_decay = stepsize_decay_method,
    stepsize_decay_patience = stepsize_decay_patience,
    stepsize_decay_gamma = stepsize_decay_gamma,
    stepsize_decay_min_delta = stepsize_decay_min_delta,
    stepsize_decay_warmup = stepsize_decay_warmup,
    stepsize_decay_min_stepsize = stepsize_decay_min_stepsize,
    stepsize_schedule = stepsize_schedule_method,
    stepsize_schedule_alpha = stepsize_schedule_alpha,
    stepsize_schedule_t0 = stepsize_schedule_t0,
    stepsize_schedule_burnin_iter = as.integer(round(stepsize_schedule_burnin_iter)),

    # variance reduction (not used for now)
    reduce_var = reduce_var,
    reduce_power = reduce_power,
    threshold = threshold,
    window_size = window_size,
    robust = robust,
    nig_param_std = nig_param_std,
    precond_meas_sigma = match(precond_meas_sigma, c("auto", "fisher", "complete")) - 1L,
    fisher_refresh_every = as.integer(fisher_refresh_every),
    R_hat_conv_check = R_hat_conv_check,
    max_R_hat = max_R_hat
  )

  class(control) <- "control_opt"
  control
}

#' Generate CI-focused control settings for batch-means inference
#'
#' @description
#' Convenience wrapper for \code{control_opt()} with defaults tailored for
#' Xi-style batch-means confidence intervals.
#'
#' @details
#' This helper enforces trajectory-friendly defaults:
#' \itemize{
#'   \item \code{store_traj = TRUE}
#'   \item \code{trend_std_conv_check = FALSE}
#'   \item \code{R_hat_conv_check = FALSE}
#'   \item \code{stepsize_control = poly_decay(alpha, t0, schedule_burnin_iter)}
#' }
#' Any of these can still be overridden through \code{...}.
#'
#' @param optimizer optimizer object, default \code{sgd(stepsize = 0.03)}.
#' @param burnin burn-in iterations before optimization.
#' @param iterations optimization iterations.
#' @param iters_per_check iterations between checkpoints (default 100).
#' @param n_parallel_chain number of parallel chains.
#' @param alpha polynomial stepsize exponent for \code{poly_decay(alpha, t0)}.
#' @param t0 non-negative schedule offset.
#' @param schedule_burnin_iter non-negative integer. Initial optimization
#'   iterations where polynomial schedule scaling is disabled.
#' @param ... additional arguments forwarded to \code{control_opt()} to override
#'   defaults.
#'
#' @return object of class \code{control_opt}.
#' @export
control_opt_batch_ci <- function(
    optimizer = sgd(stepsize = 0.03),
    burnin = 100,
    iterations = 2000,
    iters_per_check = 100,
    n_parallel_chain = 4,
    alpha = 0.501,
    t0 = 1,
    schedule_burnin_iter = 0,
    ...) {
  defaults <- list(
    optimizer = optimizer,
    burnin = burnin,
    iterations = iterations,
    iters_per_check = iters_per_check,
    n_parallel_chain = n_parallel_chain,
    store_traj = TRUE,
    trend_std_conv_check = FALSE,
    R_hat_conv_check = FALSE,
    stepsize_control = poly_decay(
      alpha = alpha,
      t0 = t0,
      burnin_iter = schedule_burnin_iter
    )
  )

  args <- utils::modifyList(defaults, list(...))
  do.call(control_opt, args)
}


#' Generate control specifications for the ngme model
#'
#' @param n_gibbs_samples    number of gibbs samples at each iteration.
#'   Raising it lowers the variance of each gradient but costs proportionally more per
#'   iteration, so the number of iterations needed to satisfy the
#'   convergence checks is largely unchanged and the wall-clock time to
#'   converge goes up. Raise it when the estimates are noisy at
#'   convergence.
#' @param post_burnin number of Gibbs sweeps to discard before recording the
#'   posterior samples of W and V returned by \code{ngme()}. A burn-in is
#'   needed because the chain is restarted from the stored W and V, which are
#'   averaged over the parallel chains and so are not themselves a draw from
#'   the posterior. Set to 0 only if you know the stored state is a valid draw.
#' @param fix_beta       logical, fix fixed effect estimation
#' @param beta_init      fixed effect initial value on the original design
#'   scale. If \code{control_opt(standardize_fixed = TRUE)} (the default), the
#'   vector is internally rotated/scaled to match the SVD-standardized design
#'   matrix before being passed to the optimizer. Provide values on the raw
#'   design scale; no manual rescaling is required.
#' @param n_post_samples number of posterior samples, see ?ngme_post_samples()
#' @param debug          debug mode
#' @param ... additional arguments. Legacy aliases \code{feff} and
#'   \code{fix_feff} are still recognized and mapped to \code{beta_init} and
#'   \code{fix_beta}. Anything else is ignored with a warning naming it.
#' @return a list of control variables for ngme
#' @export
control_ngme <- function(
    n_gibbs_samples = 5,
    post_burnin = 100,
    fix_beta = FALSE,
    n_post_samples = 100,
    beta_init = NULL,
    debug = FALSE,
    ...) {
  dots <- list(...)
  # backward compatibility for legacy arguments
  if (!is.null(dots$feff)) beta_init <- dots$feff
  if (!is.null(dots$fix_feff)) fix_beta <- dots$fix_feff

  # Anything else in ... used to be dropped without a word, which quietly hides
  # real mistakes: control_ngme(rao_blackwellization = FALSE) looks like it
  # works but does nothing, since that argument belongs to control_opt(). Warn
  # rather than stop, so existing scripts keep running.
  legacy <- c("feff", "fix_feff")
  nms <- names(dots)
  if (is.null(nms)) nms <- rep("", length(dots))
  unknown <- setdiff(nms[nzchar(nms)], legacy)
  n_unnamed <- sum(!nzchar(nms))
  if (length(unknown) || n_unnamed) {
    bits <- character(0)
    if (length(unknown))
      bits <- c(bits, paste0("unrecognised argument(s) ",
                             paste0("`", unknown, "`", collapse = ", ")))
    if (n_unnamed)
      bits <- c(bits, sprintf("%d unnamed argument(s)", n_unnamed))
    msg <- paste0("control_ngme(): ", paste(bits, collapse = " and "),
                  " ignored.")
    # The most likely mistake is reaching for a control_opt() argument.
    opt_args <- setdiff(names(formals(control_opt)), "...")
    in_opt <- intersect(unknown, opt_args)
    if (length(in_opt))
      msg <- paste0(msg, "\n  ", paste0("`", in_opt, "`", collapse = ", "),
                    if (length(in_opt) == 1L) " is an argument of"
                    else " are arguments of",
                    " control_opt(), not control_ngme().")
    # Otherwise offer the nearest formal, which catches plain typos.
    own <- setdiff(names(formals(control_ngme)), "...")
    rest <- setdiff(unknown, in_opt)
    near <- unlist(lapply(rest, function(u) {
      cand <- agrep(u, own, max.distance = 0.3, value = TRUE)
      if (length(cand)) sprintf("`%s` -> did you mean `%s`?", u, cand[1]) else NULL
    }))
    if (length(near)) msg <- paste0(msg, "\n  ", paste(near, collapse = "\n  "))
    warning(msg, call. = FALSE)
  }

  control <- list(
    n_gibbs_samples = n_gibbs_samples,
    post_burnin = post_burnin,
    fix_beta = fix_beta,
    beta_init = beta_init,
    # legacy names preserved for downstream code until fully migrated
    fix_feff = fix_beta,
    feff = beta_init,
    n_post_samples = n_post_samples,
    debug = debug
  )

  class(control) <- "control_ngme"
  control
}

update_control_ngme <- function(control_ngme, control_opt) {
  control_ngme$rao_blackwellization <- control_opt$rao_blackwellization
  control_ngme$n_trace_iter <- control_opt$n_trace_iter
  control_ngme$selinv_max_fill <- control_opt$selinv_max_fill
  control_ngme$selinv_cost_ratio <- control_opt$selinv_cost_ratio
  control_ngme$n_fisher_probes <- control_opt$n_fisher_probes
  control_ngme$selinv_max_fill_k <- control_opt$selinv_max_fill_k
  control_ngme$trace_adapt <- control_opt$trace_adapt
  control_ngme$trace_adapt_frac <- control_opt$trace_adapt_frac
  control_ngme$trace_adapt_every <- control_opt$trace_adapt_every
  control_ngme$trace_adapt_min <- control_opt$trace_adapt_min
  control_ngme$trace_adapt_max <- control_opt$trace_adapt_max
  control_ngme$trace_adapt_rule <- control_opt$trace_adapt_rule
  control_ngme$trace_probing <- control_opt$trace_probing
  control_ngme$trace_probing_max_dist <- control_opt$trace_probing_max_dist
  control_ngme$trace_probing_raise_budget <-
    control_opt$trace_probing_raise_budget
  control_ngme$n_trace_iter_k <- control_opt$n_trace_iter_k
  control_ngme$trace_adapt_k <- control_opt$trace_adapt_k
  control_ngme$trace_block_probe <- control_opt$trace_block_probe
  control_ngme$stepsize <- control_opt$stepsize
  control_ngme$solver_backend <- control_opt$solver_backend
  control_ngme$solver_factor <- control_opt$solver_factor
  control_ngme$nonsym_solver <- control_opt$nonsym_solver
  control_ngme$solver_order <- control_opt$solver_order
  control_ngme$robust <- control_opt$robust
  control_ngme$nig_param_std <- control_opt$nig_param_std
  control_ngme$precond_meas_sigma <- control_opt$precond_meas_sigma
  control_ngme$fisher_refresh_every <- control_opt$fisher_refresh_every

  control_ngme
}
