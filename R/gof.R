# split a panel into period matrices, keeping singleton dimensions
.lame_gof_periods <- function(Y) {
	if (length(dim(Y)) == 3L) {
		z <- lapply(
			seq_len(dim(Y)[3L]),
			function(t) matrix(
				Y[, , t],
				nrow = dim(Y)[1L],
				ncol = dim(Y)[2L],
				dimnames = dimnames(Y)[1:2]
			)
		)
		names(z) <- dimnames(Y)[[3L]]
	} else z <- if (is.list(Y) && !is.data.frame(Y)) Y else list(Y)
	if (!length(z) || !all(vapply(z, function(y) is.matrix(y) && (is.numeric(y) || is.logical(y)), logical(1))))
		.lame_abort(
			"GOF data must be a numeric matrix, a three-dimensional array, or a list of numeric matrices.", class = "lame_gof_alignment"
		)
	z
}

# align a predictive replicate to the observed actors and cells
.lame_gof_align_replicate <- function(y, observed) {
	for (axis in 1:2) {
		want <- dimnames(observed)[[axis]]; have <- dimnames(y)[[axis]]
		if (!is.null(want) && !is.null(have)) {
			if (anyDuplicated(want) || anyDuplicated(have) || anyNA(want) || anyNA(have))
				.lame_abort("GOF actor labels must be unique and nonmissing.", class = "lame_gof_alignment")
			idx <- match(want, have)
			if (anyNA(idx)) .lame_abort(
				"Observed GOF actors are absent from the fitted predictive grid.", class = "lame_gof_alignment"
			)
			y <- if (axis == 1L) y[idx, , drop = FALSE] else y[, idx, drop = FALSE]
		} else if (dim(y)[axis] != dim(observed)[axis]) {
			.lame_abort(
				"GOF dimensions differ and actor labels are unavailable for alignment.", class = "lame_gof_alignment"
			)
		}
	}
	y[!is.finite(observed)] <- NA_real_
	y
}

# restrict an observed period to the actors of its predictive grid; an actor outside the grid
# must be absent from the period, with no observed cell on that axis
.lame_gof_present <- function(observed, grid) {
	for (axis in 1:2) {
		have <- dimnames(observed)[[axis]]; want <- dimnames(grid)[[axis]]
		if (is.null(have) || is.null(want)) next
		out <- !(have %in% want)
		if (!any(out)) next
		cells <- if (axis == 1L) observed[out, , drop = FALSE] else observed[, out, drop = FALSE]
		if (any(is.finite(cells))) .lame_abort(
			"Observed GOF actors are absent from the fitted predictive grid.", class = "lame_gof_alignment"
		)
		observed <- if (axis == 1L) observed[!out, , drop = FALSE] else observed[, !out, drop = FALSE]
	}
	observed
}

# average a custom statistic over periods, checking it is consistent
.lame_gof_custom_average <- function(fun, periods, scalar = FALSE) {
	z <- lapply(periods, fun)
	valid <- vapply(
		z,
		function(x) .custom_gof_numbers(x, length(z[[1L]])) && identical(names(x), names(z[[1L]])),
		logical(1)
	)
	if (!all(valid) || (scalar && length(z[[1L]]) != 1L))
		.lame_abort(
			"Custom GOF must return a numeric vector with consistent length and names for every period.", call = NULL
		)
	Reduce(`+`, z) / length(z)
}

#' Compute GOF statistics from saved posterior samples
#'
#' @description
#' Computes goodness-of-fit statistics after model estimation by generating
#' posterior predictive networks from the saved MCMC samples. This is useful
#' when the model was fitted with \code{gof = FALSE} to speed up MCMC sampling,
#' or when you want to evaluate custom GOF statistics without re-running the model.
#'
#' @param fit An ame or lame model object that was run with posterior sampling
#'   enabled, or an ALS fit (\code{method = "als"}, \code{\link{ame_als}},
#'   \code{\link{lame_als}})
#' @param Y Original data. For ame objects, an n x n matrix (or nA x nB for
#'   bipartite). For lame objects, a list of matrices (one per time period).
#'   If NULL, extracted from the fit object.
#' @param custom_gof Optional custom GOF function(s), each accepting one
#'   period's matrix. A function can return a named numeric vector; a list
#'   contains scalar-valued functions. Observed and replicated statistics
#'   are both averaged across the same fitted periods. Each function is called
#'   on the observed network of every period first; an error there, a value
#'   that is not numbers, or a function whose statistics differ in length or
#'   names between periods stops \code{gof()} with an error naming the period.
#'   Random numbers a function draws come from a stream of its own, so the
#'   replicates are the same whatever the function draws.
#' @param nsim Number of posterior predictive simulations to generate (default 100).
#'   Posterior rows are sampled with replacement, so this may exceed the
#'   number of stored rows. If NULL, uses the number of post-initial rows.
#' @param verbose Logical; print progress information
#'
#' @return (A fit without the aligned joint draws is refused, class
#'   \code{lame_predictive_draws}.) A \code{(nsim + 1) x n_stat} matrix of GOF statistics: the first
#'   row holds the observed statistics, the remaining rows the posterior
#'   predictive ones. For an \code{ame} fit this is the format of
#'   \code{fit$GOF}; a \code{lame} fit stores its own goodness of fit as a
#'   per-statistic list of period-by-draw matrices instead, so the two are
#'   not interchangeable. Attributes \code{replication_method} and
#'   \code{draw_index} record joint replication and the sampled MCMC rows.
#'
#' @details
#' Gaussian bipartite checks use weighted \code{four.cycle.dep}; a nonzero
#' count would be fixed by the missing-cell pattern. Each replicate is
#' evaluated on the same observed cells as its corresponding data slice,
#' aligning actor labels before applying the mask. Named data periods are
#' matched to the fit; unnamed periods must be in fitted order. All custom
#' functions receive individual matrices for both observed and replicated
#' data, and their values are averaged over periods with equal weight.
#'
#' For the ordinal family the posterior predictive draws are quantile-matched
#' to the observed category frequencies (the cutpoints are induced from the
#' data), so the simulated marginal distribution always equals the observed
#' one: the GOF statistics and \code{YPM} cannot show a marginal misfit for
#' ordinal outcomes and only assess the dependence structure (degree spread,
#' dyadic and triadic dependence).
#'
#' A panel whose actor set changes is checked period by period on the actors
#' present in each period, as the sampler's own goodness of fit is; an actor
#' absent from a period has no observed cell there.
#'
#' An ALS fit has no posterior draws: its replicates are those of
#' \code{\link{simulate.ame_als}} with \code{posterior = TRUE}, the
#' replicates \code{\link{gof_plot}} draws for it. Each draws the
#' coefficients, the sender and receiver effects and the latent factors from
#' the fit's approximate posterior and then the noise (attribute
#' \code{replication_method} \code{"approximate posterior"}), so the check
#' carries the uncertainty of the estimates as the sampler's posterior
#' predictive check does. A fit with moving effects, positions or coefficients
#' stores no joint posterior of them, and its replicates are drawn at the
#' estimates (\code{"point estimate"}).
#'
#' For a sampler fit this function requires joint posterior replication and refuses fits that
#' lack aligned saved draws; it never substitutes conditional mean trajectories.
#' This function requires that the model was estimated with posterior sampling
#' of the parameters needed to generate posterior predictive datasets.
#' Specifically, it needs:
#' - BETA: regression coefficients
#' - VC: variance components
#' - For models with random effects: samples of a, b
#' - For models with latent factors: U_samples, V_samples
#'
#' To enable posterior sampling during model estimation, use:
#' \code{posterior_opts = posterior_options(save_UV = TRUE, save_ab = TRUE,
#' thin_UV = 1, thin_ab = 1)}. At rank zero, omit \code{save_UV}.
#'
#' Computing GOF post-hoc has several advantages:
#' - Faster MCMC sampling (no GOF overhead)
#' - Can experiment with different GOF statistics without re-running model
#' - Can control number of posterior predictive simulations independently
#'
#' @examples
#' \donttest{
#' # Run model without GOF during fitting
#' data(YX_nrm)
#' # chains = 1 keeps the example short; the default runs two chains and compares them
#' fit <- ame(YX_nrm$Y, Xdyad = YX_nrm$X, R = 2, gof = FALSE,
#'            nscan = 100, burn = 10, odens = 1, verbose = FALSE,
#'            posterior_opts = posterior_options(save_ab = TRUE, save_UV = TRUE,
#'                                               thin_ab = 1, thin_UV = 1), chains = 1)
#'
#' # Compute GOF post-hoc
#' gof_result <- gof(fit)
#' }
#'
#' @seealso \code{\link{ame}}, \code{\link{lame}}, \code{\link{gof_plot}}
#' @author Cassy Dorff, Shahryar Minhas, Tosin Salau
#' @export
gof <- function(
	fit,
	Y = NULL,
	custom_gof = NULL,
	nsim = 100,
	verbose = TRUE
) {
	# a multi-panel fit has one network per panel: its panel fits are checked one at a time
	if (inherits(fit, "lame_multi")) .lame_multi_per_panel("gof")
	# the fit of one network or panel by ame() or lame(), sampled or fast
	if (!inherits(fit, c("ame", "lame", "ame_als"))) {
		.lame_abort(c(
			"{.fn gof} takes a fit of {.fn ame} or {.fn lame}.",
			"x" = "This is an object of class {.cls {class(fit)}}."
		), class = "lame_no_method")
	}
	# argument checks (R/check_args.R)
	if (!is.null(Y)) .chk_network(Y)
	.chk_fit_specs$custom_gof(custom_gof, "custom_gof", environment())
	custom_gof <- .custom_gof_own_stream(custom_gof)
	.chk_count(nsim, min = 1, null_ok = TRUE)
	.chk_flag(verbose)

	Y_list <- .lame_gof_observed_periods(fit, Y, custom_gof)

	# an ALS fit has no draws: its replicates are drawn from its approximate posterior, as in gof_plot()
	is_als <- inherits(fit, "ame_als")
	if (!is_als) {
		if (is.null(fit$BETA) || is.null(fit$VC)) {
			.lame_abort("Model must have BETA and VC posterior samples. Re-run with appropriate posterior_opts.")
		}
		n_mcmc <- nrow(fit$BETA)
		if (n_mcmc < 2) {
			.lame_abort("Insufficient MCMC samples. Model must have at least 2 saved iterations. Check burn, nscan, and odens parameters.")
		}
	}

	is_bipartite <- identical(fit$mode, "bipartite")
	if (is.null(nsim)) nsim <- if (is_als) 100L else n_mcmc - 1L
	if (length(nsim) != 1L || !is.finite(nsim) || nsim < 1L || nsim > .Machine$integer.max || nsim != as.integer(nsim))
		.lame_abort("nsim must be a positive integer.")

	if (verbose) {
		cli::cli_alert_info("Computing GOF statistics post-hoc")
		cli::cli_alert_info("Using {nsim} posterior predictive simulations")
	}

	network_mode <- if (is_bipartite) "bipartite" else "unipartite"

	sims <- if (is_als) {
		simulate(fit, nsim = nsim, seed = 6886, posterior = TRUE)
	} else tryCatch(
		simulate(fit, nsim = nsim, seed = 6886, type = "posterior"),
		lame_predictive_draws = function(e) .refuse_no_joint_draws("gof")
	)

	# each period on the actors present in it, as in the sampler's own GOF
	grid <- .lame_gof_periods(sims$Y[[1L]])
	if (length(grid) != length(Y_list))
		.lame_abort("Predictive and observed GOF periods differ.", class = "lame_gof_alignment")
	period_labels <- names(Y_list) %||% seq_along(Y_list)
	Y_list <- lapply(seq_along(Y_list), function(t) .lame_gof_present(Y_list[[t]], grid[[t]]))
	# a period with no observed cell has no statistic: the averages run over the observed periods
	n_periods <- length(Y_list)
	obs_t <- which(vapply(Y_list, function(y) any(!is.na(y)), logical(1)))
	if (!length(obs_t)) obs_t <- seq_len(n_periods)
	Y_list <- Y_list[obs_t]
	period_labels <- if (n_periods > 1L) period_labels[obs_t]

	# the statistics of period t's network; a two-mode ordinal response counts ties above the lowest
	# category observed in that period, in its data and in every replicate of it
	lowest <- if (is_bipartite && identical(fit$family, "ordinal")) vapply(Y_list, .lame_lowest_category, numeric(1))
	stats_of <- function(y, t) if (is.null(lowest)) gof_stats(y, mode = network_mode, family = fit$family) else .lame_gof_bipartite(y, fit$family, lowest[t])

	# observed GOF averaged over periods
	obs_gof_list <- lapply(seq_along(Y_list), function(t) stats_of(Y_list[[t]], t))
	obs_gof <- Reduce("+", obs_gof_list) / length(obs_gof_list)

	n_base_stats <- length(obs_gof)

	# collects custom_gof failures for a single warning at the end
	.cg_tracker <- .new_custom_gof_err_tracker()
	obs <- .lame_gof_custom_observed(custom_gof, Y_list, obs_gof, period_labels)
	obs_gof <- obs$obs_gof
	n_custom_stats <- obs$n_custom_stats
	custom_gof_names <- obs$custom_gof_names
	rm(obs)

	n_total_stats <- length(obs_gof)
	GOF <- matrix(NA, nsim + 1, n_total_stats)
	GOF[1, ] <- obs_gof

	base_names <- names(stats_of(Y_list[[1]], 1L))
	all_names <- c(base_names, custom_gof_names)
	colnames(GOF) <- all_names
	rownames(GOF) <- c("obs", rep("", nsim))

	if (verbose) {
		cli::cli_progress_bar("Computing posterior predictive GOF", total = nsim)
	}

	# GOF of a simulated dataset averaged over periods
	avg_gof <- function(y_sim) {
		gof_list <- lapply(seq_along(y_sim), function(t) stats_of(y_sim[[t]], t))
		Reduce("+", gof_list) / length(gof_list)
	}

	for (i in seq_len(nsim)) {
		Y_sim <- .lame_gof_periods(sims$Y[[i]])
		if (length(Y_sim) != n_periods)
			.lame_abort("Predictive and observed GOF periods differ.", class = "lame_gof_alignment")
		Y_sim <- Y_sim[obs_t]
		Y_sim <- lapply(
			seq_along(Y_sim),
			function(t)
				.lame_gof_align_replicate(Y_sim[[t]], Y_list[[t]])
		)

		GOF[i + 1, 1:n_base_stats] <- avg_gof(Y_sim)

		GOF <- .core_custom_gof_row(GOF, i + 1, custom_gof, Y_sim, n_base_stats, .cg_tracker, average = TRUE,
			n_custom_stats = n_custom_stats, custom_gof_names = custom_gof_names)

		if (verbose) {
			cli::cli_progress_update()
		}
	}

	if (verbose) {
		cli::cli_progress_done()
		cli::cli_alert_success("GOF computation complete")
	}

	.maybe_warn_custom_gof(.cg_tracker, where = "GOF simulation")

	attr(GOF, "replication_method") <- sims$method
	attr(GOF, "draw_index") <- sims$draw_index
	return(GOF)
}

# gof(): the observed network (`Y`, else the fit's) as a list of periods, checked against the fitted periods
# (aligned by their labels) and against the custom statistics
.lame_gof_observed_periods <- function(fit, Y, custom_gof) {
	if (is.null(Y)) {
		if (!is.null(fit$Y)) {
			Y <- fit$Y
		} else {
			.lame_abort("Y must be provided either as argument or stored in fit object")
		}
	}

	Y_list <- .lame_gof_periods(Y)
	.chk_custom_gof_obs(custom_gof, Y_list[[1L]], period = if (length(Y_list) > 1L) names(Y_list)[1L] %||% 1L)
	if (!is.null(fit$Y)) {
		reference <- .lame_gof_periods(fit$Y)
		if (length(reference) != length(Y_list))
			.lame_abort("GOF data must contain the fitted number of periods.", class = "lame_gof_alignment")
		if (!is.null(names(reference)) && !is.null(names(Y_list))) {
			idx <- match(names(reference), names(Y_list))
			if (anyNA(idx) || anyDuplicated(names(reference)) || anyDuplicated(names(Y_list)))
				.lame_abort(
					"GOF period labels must match the fitted periods uniquely.", class = "lame_gof_alignment"
				)
			Y_list <- Y_list[idx]
		}
	}
	Y_list
}

# gof(): the custom statistics of the observed periods appended to the observed base statistics `obs_gof`.
# Each observed period is checked first (.chk_custom_gof_obs, named by `period_labels` when there are
# several): a statistic that fails there, or a function whose statistics differ between periods, is
# refused. list of obs_gof, n_custom_stats and custom_gof_names
.lame_gof_custom_observed <- function(custom_gof, Y_list, obs_gof, period_labels) {
	custom_gof_names <- NULL
	n_custom_stats <- 0

	if (!is.null(custom_gof)) {
		vals <- vector("list", length(Y_list))
		for (t in seq_along(Y_list)) {
			vals[[t]] <- .chk_custom_gof_obs(custom_gof, Y_list[[t]], period = period_labels[t])
		}
		if (is.function(custom_gof)) {
			same <- vapply(vals, function(x) length(x) == length(vals[[1L]]) && identical(names(x), names(vals[[1L]])), logical(1))
			if (!all(same)) {
				e <- new.env(parent = baseenv())
				e$first <- period_labels[1L]
				e$odd <- period_labels[which(!same)[1L]]
				.lame_abort(c("{.arg custom_gof} must return the same statistics, by length and names, for every observed period.",
					"x" = "Period {odd} gives other statistics than period {first}."), class = "lame_bad_argument", .envir = e)
			}
			test_output <- Reduce(`+`, vals) / length(vals)
			.chk_names_once(as.list(test_output), "custom_gof", "statistic", NULL)
			n_custom_stats <- length(test_output)
			custom_gof_names <- names(test_output)
			if (is.null(custom_gof_names)) {
				custom_gof_names <- paste0("custom", seq_len(n_custom_stats))
			}
			obs_gof <- c(obs_gof, test_output)
		} else if (is.list(custom_gof)) {
			n_custom_stats <- length(custom_gof)
			custom_gof_names <- names(custom_gof)
			if (is.null(custom_gof_names)) {
				custom_gof_names <- paste0("custom", seq_len(n_custom_stats))
			}
			custom_obs <- vapply(custom_gof, function(f) .lame_gof_custom_average(f, Y_list, scalar = TRUE), numeric(1), USE.NAMES = FALSE)
			obs_gof <- c(obs_gof, custom_obs)
		}
	}
	list(obs_gof = obs_gof, n_custom_stats = n_custom_stats, custom_gof_names = custom_gof_names)
}
