# global variables for R CMD check
if (getRversion() >= "2.15.1") {
	utils::globalVariables("pit")
}

# probability-integral-transform (PIT) calibration check of h-step forecasts from a
# dynamic lame() fit; discrete families use the randomised PIT

# deterministic Poisson-lognormal CDF and PMF with bounded omitted tails; for y >= 1,
# ppois(y - 1, lambda) = P(Gamma(y, 1) > lambda), whose quantiles isolate sharp
# transitions before integration
.lame_pois_cdf_mass <- function(y, eta, ve, tolerance = 1e-9) {
	stopifnot(length(y) == length(eta), length(ve) == length(eta))
	if (length(tolerance) != 1L || !is.finite(tolerance) || tolerance <= 0 || tolerance >= .01 ||
			any(!is.finite(y) | y < 0 | y != floor(y)) || any(!is.finite(eta)) ||
			any(!is.finite(ve) | ve < 0))
		.lame_abort("Poisson predictive scoring requires finite counts, predictors, nonnegative variances and a valid accuracy tolerance.")
	answer <- matrix(NA_real_, length(y), 2L, dimnames = list(NULL, c("lower", "mass")))
	for (i in seq_along(y)) {
		if (ve[i] == 0) {
			lambda <- exp(eta[i])
			answer[i, ] <- c(stats::ppois(y[i] - 1, lambda), stats::dpois(y[i], lambda))
			next
		}
		sigma <- sqrt(ve[i]); epsilon <- tolerance / 128
		bound <- stats::qnorm(1 - epsilon)
		integrate_one <- function(fn, lo, hi) {
			if (lo >= hi) return(0)
			res <- stats::integrate(
				fn,
				lo,
				hi,
				subdivisions = 1000L,
				abs.tol = tolerance / 64,
				rel.tol = tolerance / 64,
				stop.on.error = TRUE
			)
			if (!is.finite(res$value) || !is.finite(res$abs.error) || res$abs.error > tolerance / 32)
				.lame_abort("Poisson predictive integration did not meet its accuracy tolerance.")
			res$value
		}
		transition <- (log(max(y[i], 1)) - eta[i]) / sigma
		gamma_bounds <- (log(stats::qgamma(c(epsilon, 1 - epsilon), shape = max(y[i], 1))) - eta[i]) / sigma
		if (y[i] == 0) {
			lower <- 0
		} else {
			# the truncated tails cost at most 3 epsilon of CDF error; splitting at zero and at
			# the transition avoids quadrature-node aliasing
			lo <- max(gamma_bounds[1L], -bound); hi <- min(gamma_bounds[2L], bound)
			cdf_fn <- function(z) stats::ppois(y[i] - 1, exp(eta[i] + sigma * z)) * stats::dnorm(z)
			lower <- stats::pnorm(gamma_bounds[1L])
			if (lo < hi) {
				cuts <- sort(unique(c(lo, hi, c(0, transition)[c(0, transition) > lo & c(0, transition) < hi])))
				lower <- lower + sum(vapply(
					seq_len(length(cuts) - 1L),
					function(j) integrate_one(cdf_fn, cuts[j], cuts[j + 1L]),
					numeric(1)
				))
			}
		}
		# omitted normal tails cost at most 2 epsilon of PMF; the transition cuts keep a narrow peak
		bound <- stats::qnorm(1 - epsilon)
		width <- 12 / (sigma * sqrt(max(y[i], 1)))
		cuts <- sort(unique(pmax(
			-bound,
			pmin(
				bound,
				c(
					-bound,
					bound,
					gamma_bounds,
					transition,
					transition - width,
					transition + width
				)
			)
		)))
		mass_fn <- function(z) stats::dpois(y[i], exp(eta[i] + sigma * z)) * stats::dnorm(z)
		mass <- sum(vapply(
			seq_len(length(cuts) - 1L),
			function(j) integrate_one(mass_fn, cuts[j], cuts[j + 1L]),
			numeric(1)
		))
		answer[i, ] <- c(lower, mass)
	}
	if (any(!is.finite(answer)) || any(answer < 0) || any(rowSums(answer) > 1 + tolerance))
		.lame_abort("Invalid integrated Poisson predictive CDF.")
	answer
}

# the held-out period k on the forecast grid and its scored cells (observed ones): a two-mode grid
# keeps its diagonal, a one-mode grid must be square, drops its diagonal and, for a symmetric fit,
# scores each pair once (upper triangle)
.lame_pit_heldout <- function(y_k, fc, dm, k, fit) {
	Y <- .lfo_align_heldout(y_k, dimnames(fc)[[1L]], dimnames(fc)[[2L]], dm[1L], dm[2L], k)
	ok <- is.finite(Y)
	if (!identical(fit$mode, "bipartite")) {
		if (nrow(Y) != ncol(Y)) .lame_abort("Unipartite forecast grids must be square.", call = parent.frame())
		diag(ok) <- FALSE
		if (isTRUE(fit$symmetric)) ok[lower.tri(ok)] <- FALSE
	}
	list(Y = Y, ix = which(ok))
}

# the forecast predictors of period k on the scored cells ix: one row per cell, one column per
# selected draw (n_draws of them)
.lame_pit_eta <- function(fc, dm, k, n_draws, ix) {
	matrix(fc[, , k, , drop = FALSE], prod(dm[1:2]), n_draws)[ix, , drop = FALSE]
}

# the period and actors of the scored cells ix of the held-out matrix Y
.lame_pit_cell_ids <- function(k, ix, Y) {
	ij <- arrayInd(ix, dim(Y))
	data.frame(
		period = k,
		row_actor = (rownames(Y) %||% seq_len(nrow(Y)))[ij[, 1L]],
		col_actor = (colnames(Y) %||% seq_len(ncol(Y)))[ij[, 2L]]
	)
}

.lame_pit_result <- function(pit, lower, upper, idx, ids, family, h) {
	# nothing to score: no held-out cell is an observed dyad of the actors the fit forecasts
	if (!length(pit)) {
		.lame_abort(
			c(
				"{.arg y_future} holds no observed dyad of the actors of the fit, so there is nothing to score.",
				"i" = "Held-out periods are matched to the fit by actor name: give {.arg y_future} the row and column names of the fitted network."
			),
			class = c("lame_pit_no_cells", "lame_bad_argument"),
			call = NULL
		)
	}
	ks <- suppressWarnings(stats::ks.test(pit, "punif"))
	out <- list(
		pit = pit,
		ks_stat = unname(ks$statistic),
		ks_p = NA_real_,
		cover_95 = mean(pit >= .025 & pit <= .975),
		family = family,
		h = h,
		n_obs = length(pit),
		ks_inference = "Global p-value unavailable: network dependence is not calibrated",
		cdf_lower = lower,
		cdf_upper = upper,
		draw_index = idx,
		cells = if (length(ids)) do.call(rbind, ids) else data.frame()
	)
	class(out) <- c("forecast_pit", "list"); out
}

#' Probability-integral-transform calibration check for h-step forecasts
#'
#' For a panel fit (a fit without moving terms forecasts its last fitted
#' period), evaluates how well the
#' \code{h}-step posterior-predictive distribution covers the actually
#' observed outcomes at the corresponding period(s). A well-calibrated
#' forecast produces approximately Uniform(0, 1) PIT values.
#'
#' Workflow: fit on periods \code{1:(T - h)}, forecast \code{h} steps
#' ahead, score against the held-out \code{T - h + 1 : T} observations.
#' The forecasts are those of \code{predict(fit, h = )}: with
#' \code{time_index}, moving coefficients, effects and positions move over
#' the last fitted gap into every held-out period.
#' Returns a numeric vector of PIT values (one per observed dyad in the
#' held-out periods), plus a one-row summary with the Kolmogorov-Smirnov
#' statistic against Uniform(0, 1) and a fraction-of-observed-dyads
#' coverage diagnostic.
#'
#' \strong{Families.} For \code{family = "normal"}, the
#' PIT averages the Gaussian CDF over matched predictor and residual-variance
#' draws. For
#' discrete families (\code{"binary"}, \code{"poisson"}, \code{"ordinal"})
#' the randomised PIT of Czado, Gneiting & Held (2009) is used. Poisson forecasts
#' integrate the Gaussian observation effect and future exposure. Ordinal scoring
#' requires saved explicit posterior cutpoints; data-induced joint rank simulation
#' does not define a fixed future threshold law.
#'
#' \strong{Plotting.} The companion \code{plot()} method on the returned
#' object renders a histogram with a uniform reference line. Use
#' \code{ggplot2::ggplot(pit$pit) + geom_histogram()} for custom plots.
#'
#' @param fit A fitted \code{lame} object trained on the first
#'   \code{T - h} periods (the function does not refit; the user is
#'   responsible for the train/forecast split).
#' @param y_future A list of length \code{h} of held-out observed
#'   matrices, one per forecast period. The same shape as
#'   the fitted actor grid. Named periods are aligned to shared actors; unshared
#'   actors and missing outcomes are excluded. Unipartite self cells are excluded
#'   and symmetric networks score each unordered dyad once. Bipartite grids retain
#'   cells whose row and column positions coincide. Held-out periods that leave no
#'   cell to score (no shared actor, or no observed outcome) are refused (class
#'   \code{lame_pit_no_cells}).
#' @param h The forecast horizon (length of \code{y_future}). Inferred
#'   from \code{length(y_future)} when not supplied.
#' @param n_draws Number of posterior draws to use for the forecast.
#'   Default uses all stored draws. The forecast paths are drawn with R's
#'   random numbers: call \code{set.seed()} first to repeat a result.
#' @param newdata Future dyadic covariates passed to the forecaster: a list
#'   of arrays, one per horizon (one array or matrix is used for every horizon).
#'   Named arrays hold the actors scored in their period; a fitted actor in
#'   neither a period's outcomes nor its covariates has left and is not scored.
#' @param newdesign Full prepared future designs, including nodal roles: a list
#'   of actor x actor x coefficient arrays, one per horizon (one array is used
#'   for every horizon), with slices named as the fit's coefficients or unnamed
#'   in their order.
#' @param newexposure Future Poisson exposures, one per horizon. Defaults to the
#'   last fitted exposure. Zero exposure defines a degenerate zero-count law.
#' @return A list of class \code{forecast_pit} with components
#'   \code{pit} (numeric vector), \code{ks_stat} (KS statistic against
#'   Uniform), \code{ks_p} (\code{NA}; a dependent-network null reference is
#'   unavailable), \code{cover_95} (fraction of
#'   PIT values in \code{[0.025, 0.975]}), matched \code{draw_index}, predictive
#'   \code{cdf_lower}/\code{cdf_upper}, and scored actor/period \code{cells}.
#'   Network cells need not be independent. The KS statistic, histogram and coverage
#'   are descriptive. No global model-adequacy p-value is reported without a
#'   calibrated joint network reference. \code{ks_inference} records this restriction.
#'
#' @examples
#' \donttest{
#' data(YX_bin_list)
#' Y_train <- lapply(YX_bin_list$Y, function(y) 1 * (y > 0))[1:3]
#' Y_test <- lapply(YX_bin_list$Y, function(y) 1 * (y > 0))[4]
#' X_train <- YX_bin_list$X[1:3]
#' # chains = 1 keeps the example short; the default runs two chains and compares them
#' fit <- lame(Y_train, Xdyad = X_train,
#'             family = "binary", R = 0,
#'             dynamic_ab = TRUE,
#'             nscan = 60, burn = 15, odens = 5, verbose = FALSE, chains = 1)
#' pit <- forecast_pit(fit, y_future = Y_test)
#' pit$ks_stat
#' plot(pit)
#' }
#' @references Czado, C., Gneiting, T., & Held, L. (2009). Predictive
#'   model assessment for count data. \emph{Biometrics}, 65(4), 1254-1261.
#' @export
forecast_pit <- function(
	fit,
	y_future,
	h = NULL,
	n_draws = NULL,
	newdata = NULL,
	newdesign = NULL,
	newexposure = NULL
) {
	# argument checks (R/check_args.R)
	.chk_present("y_future", "a list of held-out observed matrices, one per forecast period")
	.chk_network(y_future)
	.refuse_fast_fit(fit, "forecast_pit", "A fast fit makes no forecasts; refit with {.code method = \"mcmc\"} for forecast PIT values.")
	if (!inherits(fit, "lame"))
		.lame_abort("PIT requires a fitted lame object.")
	if (!is.list(y_future)) y_future <- list(y_future)
	# held-out ties given as TRUE / FALSE are read as 1 / 0, as the data were
	y_future <- lapply(y_future, function(y) if (is.logical(y) && is.matrix(y)) { storage.mode(y) <- "double"; y } else y)
	if (is.null(h)) h <- length(y_future)
	if (length(h) != 1L || !is.finite(h) || h < 1 || h != floor(h) ||
			length(y_future) != h)
		.lame_abort("h must be a positive integer matching the held-out period list.")
	if (!all(vapply(
		y_future,
		function(y) is.matrix(y) && is.numeric(y) &&
			all(is.na(y) | is.finite(y)),
		logical(1)
	)))
		.lame_abort("Held-out outcomes must be numeric matrices with finite values or NA.")
	for (y in y_future) for (nm in list(rownames(y), colnames(y)))
		if (!is.null(nm) && (anyNA(nm) || any(!nzchar(nm)) || anyDuplicated(nm)))
		.lame_abort("Held-out actor names must be nonmissing, nonempty and unique.")
	family <- fit$family
	if (length(family) != 1L || !family %in% c("normal", "binary", "poisson", "ordinal"))
		.lame_abort("Unsupported PIT observation family.")
	if (family == "ordinal" && !identical(fit$ordinal_cutpoints, "explicit"))
		.lame_abort(
			c(
				"Ordinal PIT requires saved explicit posterior cutpoints.",
				"i" = "Refit with ordinal_cutpoints = 'explicit'. Data-induced ordinal simulation uses joint random network quantiles, not a saved future threshold law."
			),
			class = "lame_forecast_ordinal_model"
		)
	if (family == "poisson") {
		newexposure <- newexposure %||% rep(utils::tail(fit$period_exposure %||% 1, 1L), h)
		if (length(newexposure) != h || any(!is.finite(newexposure) | newexposure < 0))
			.lame_abort("Future exposures must be finite nonnegative values, one per horizon.")
	} else if (!is.null(newexposure)) .lame_abort("newexposure is used only by Poisson forecasts.")
	# forecast the latent mean states once; their posterior indices select observation
	# variances and cutpoints from the same joint draws
	fc <- .forecast_lame(
		fit,
		h = h,
		type = "link",
		by_draw = TRUE,
		n_draws = n_draws,
		newdata = newdata,
		newdesign = newdesign,
		scored = lapply(y_future, function(y) list(rows = rownames(y), cols = colnames(y)))
	)
	dm <- dim(fc); idx <- attr(fc, "draw_index")
	if (length(dm) != 4L || dm[3L] != h || dm[4L] < 1L ||
			length(idx) != dm[4L] || any(
				!is.finite(idx) | idx != floor(idx) |
					idx < 1 | idx > nrow(fit$BETA)
			))
		.lame_abort("Forecast scoring requires matched joint posterior draw indices.")
	S <- dm[4L]
	ve <- rep(1, S)
	if (family %in% c("normal", "poisson")) {
		if (!is.matrix(fit$VC) || !"ve" %in% colnames(fit$VC) || max(idx) > nrow(fit$VC))
			.lame_abort("Forecast scoring requires matched named observation variance draws.")
		ve <- fit$VC[idx, "ve"]
		if (any(!is.finite(ve) | if (family == "normal") ve <= 0 else ve < 0))
			.lame_abort("Forecast observation variance draws are invalid.")
	}
	cuts <- NULL; levels <- NULL
	if (family == "ordinal") {
		levels <- fit$ordinal_levels
		if (!is.numeric(levels) || length(levels) < 2L || any(!is.finite(levels)) ||
				any(diff(levels) <= 0)) .lame_abort("Ordinal category levels are missing or invalid.")
		K <- length(levels)
		if (K > 2L && (!is.matrix(fit$ALPHA) || ncol(fit$ALPHA) != K - 2L ||
				max(idx) > nrow(fit$ALPHA))) .lame_abort("Ordinal PIT requires matched posterior cutpoint draws.")
		cuts <- cbind(-Inf, 0, if (K > 2L) fit$ALPHA[idx, , drop = FALSE] else NULL, Inf)
		if (nrow(cuts) != S) cuts <- cuts[rep(1L, S), , drop = FALSE]
		if (any(!is.finite(cuts[, 2:K, drop = FALSE])) ||
				any(apply(cuts, 1L, function(x) any(diff(x) <= 0))))
			.lame_abort("Ordinal posterior cutpoints must be finite and strictly increasing.")
	}
	pit <- lower_all <- upper_all <- numeric(0); ids <- list()
	for (k in seq_len(h)) {
		held <- .lame_pit_heldout(y_future[[k]], fc, dm, k, fit)
		Y <- held$Y; ix <- held$ix; if (!length(ix)) next
		y <- Y[ix]
		eta <- .lame_pit_eta(fc, dm, k, S, ix)
		if (any(!is.finite(eta))) .lame_abort("Observed held-out cells require finite forecast predictors in every selected draw.")
		if (family == "normal") {
			lower <- upper <- rowMeans(matrix(
				stats::pnorm(
					y - eta,
					sd = matrix(rep(sqrt(ve), each = length(ix)), length(ix))
				),
				length(ix),
				S
			))
		} else if (family == "binary") {
			if (any(!y %in% c(0, 1))) .lame_abort("Binary held-out outcomes must be zero or one.")
			p <- rowMeans(stats::pnorm(eta))
			lower <- ifelse(y == 0, 0, 1 - p); upper <- ifelse(y == 0, 1 - p, 1)
		} else if (family == "poisson") {
			if (any(y < 0 | y != floor(y))) .lame_abort("Poisson held-out outcomes must be nonnegative integer counts.")
			if (newexposure[k] == 0) {
				lower <- ifelse(y == 0, 0, 1); upper <- rep(1, length(y))
			} else {
				cdf <- .lame_pois_cdf_mass(
					rep(y, S),
					c(eta) + log(newexposure[k]),
					rep(ve, each = length(ix))
				)
				lower <- rowMeans(matrix(cdf[, "lower"], length(ix), S))
				upper <- lower + rowMeans(matrix(cdf[, "mass"], length(ix), S))
			}
		} else {
			category <- match(y, levels)
			if (anyNA(category)) .lame_abort("Held-out ordinal outcomes contain an unknown category label.")
			L <- U <- matrix(NA_real_, length(ix), S)
			for (s in seq_len(S)) {
				L[, s] <- stats::pnorm(cuts[s, category] - eta[, s])
				U[, s] <- stats::pnorm(cuts[s, category + 1L] - eta[, s])
			}
			lower <- rowMeans(L); upper <- rowMeans(U)
		}
		if (any(!is.finite(lower) | !is.finite(upper) | lower < 0 | upper > 1 + 1e-9 | lower > upper))
			.lame_abort("Invalid posterior predictive CDF bounds.")
		lower <- pmin(lower, 1); upper <- pmin(upper, 1) # bounded quadrature roundoff only
		value <- if (family == "normal") lower else lower + stats::runif(length(ix)) * (upper - lower)
		pit <- c(pit, value); lower_all <- c(lower_all, lower); upper_all <- c(upper_all, upper)
		ids[[length(ids) + 1L]] <- .lame_pit_cell_ids(k, ix, Y)
	}
	.lame_pit_result(pit, lower_all, upper_all, idx, ids, family, h)
}
#' @method print forecast_pit
#' @export
print.forecast_pit <- function(x, digits = 3, ...) {
	.lame_refuse_dots(list(...), "print")
	# argument checks (R/check_args.R)
	.chk_digits(digits)
	.lame_cli_stdout({
		cli::cli_h2("Forecast PIT calibration check")
		cli::cli_ul(c(
			"Family: {.val {x$family}}",
			"Forecast horizon: {.val {x$h}}",
			"Held-out dyads: {.val {x$n_obs}}",
			"Kolmogorov-Smirnov statistic against Uniform(0, 1): {.val {signif(x$ks_stat, digits)}}",
			"Global calibration p-value: unavailable for dependent network cells",
			"Fraction in [0.025, 0.975]: {.val {signif(x$cover_95, digits)}} (expect {.val {0.95}})"
		))
		cli::cli_text("These are descriptive diagnostics. Network dependence requires a calibrated joint reference for global inference.")
	})
	invisible(x)
}

#' @method plot forecast_pit
#' @export
plot.forecast_pit <- function(x, ...) .plot_object_show(autoplot.forecast_pit(x, ...))

#' @method autoplot forecast_pit
#' @exportS3Method ggplot2::autoplot
#' @noRd
autoplot.forecast_pit <- function(object, ...) {
	.lame_refuse_dots(list(...), "plot", class = "lame_plot_argument")
	x <- object
	df <- data.frame(pit = x$pit)
	ggplot2::ggplot(df, ggplot2::aes(x = pit)) +
		ggplot2::geom_histogram(bins = 20) +
		ggplot2::geom_hline(
			yintercept = nrow(df) / 20,
			linetype = "dashed"
		) +
		ggplot2::labs(
			x = "PIT value",
			y = "Count",
			title = "Forecast calibration check",
			subtitle = sprintf(
				"Horizon %d, %s family; descriptive KS statistic = %.3f",
				x$h,
				x$family,
				x$ks_stat
			)
		) +
		ggplot2::theme_bw() +
		ggplot2::theme(
			panel.border = ggplot2::element_blank(),
			plot.caption = ggplot2::element_text(hjust = 0),
			axis.ticks = ggplot2::element_blank()
		)
}
