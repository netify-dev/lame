# exact rolling-origin leave-future-out CV: each leave-out period t is scored by a refit on periods 1:(t-1)

# row-wise log(mean(exp(x))) on the log scale, so one underflowing draw cannot sink the average
#' @noRd
.lfo_log_mean_exp_rows <- function(m) {
	if (nrow(m) == 0L) return(numeric(0))
	mx <- apply(m, 1L, max)
	mx[!is.finite(mx)] <- 0
	mx + log(rowMeans(exp(m - mx)))
}

# align a held-out period to the refit's forecast grid; with changing actors, cells the two do not
# share are dropped
#' @noRd
.lfo_align_heldout <- function(Y_t, row_nm, col_nm, n_r, n_c, t_out) {
	if (identical(dim(Y_t), c(n_r, n_c)) &&
			(is.null(rownames(Y_t)) || is.null(colnames(Y_t)) || is.null(row_nm) || is.null(col_nm) ||
					(identical(rownames(Y_t), row_nm) && identical(colnames(Y_t), col_nm)))) return(Y_t)
	if (is.null(row_nm) || is.null(col_nm) ||
			is.null(rownames(Y_t)) || is.null(colnames(Y_t))) {
		.lame_abort(c(
			"Period {.val {t_out}} is {.val {nrow(Y_t)}} x {.val {ncol(Y_t)}} but the refit forecasts a {.val {n_r}} x {.val {n_c}} grid.",
			"i" = "Actor names on {.arg Y} are needed to align periods with different actor sets."
		))
	}
	out <- matrix(NA_real_, n_r, n_c, dimnames = list(row_nm, col_nm))
	ri <- intersect(row_nm, rownames(Y_t))
	ci <- intersect(col_nm, colnames(Y_t))
	if (length(ri) > 0L && length(ci) > 0L) out[ri, ci] <- Y_t[ri, ci]
	out
}

# subset only the time margin; static designs remain static
.lfo_subset_covariate <- function(x, periods, nodal = FALSE) {
	if (is.null(x)) return(NULL)
	if (is.list(x)) return(x[periods])
	d <- dim(x)
	if (length(d) == if (nodal) 3L else 4L) {
		idx <- lapply(d, seq_len); idx[[length(d)]] <- periods
		return(do.call(`[`, c(list(x), idx, list(drop = FALSE))))
	}
	x
}

#' Exact rolling-origin leave-future-out cross-validation
#'
#' For a fitted \code{lame} object with \eqn{T} periods, refits the
#' model on the first \eqn{t - 1} periods (for each \eqn{t} in
#' \code{periods}) and computes the expected log predictive density
#' (elpd) of period \eqn{t} under the refit. Returns the summed elpd
#' across all leave-out periods, along with per-period contributions.
#'
#' The one-step forecast is taken with the leave-out period's own dyadic
#' covariates supplied as \code{newdata}. This matters because
#' \code{predict(fit, h = 1)} called without \code{newdata} reuses the last
#' fitted period's covariate array, which scores the held-out period against
#' the wrong covariates whenever they vary over time.
#'
#' Each dyad is scored by its posterior predictive log density,
#' \eqn{\log \frac{1}{S} \sum_s p(y \mid \eta_s)}, averaging the family
#' density over the posterior draws of the forecast linear predictor rather
#' than evaluating it once at the posterior-mean predictor. For
#' normal and Poisson models, each predictor uses its matching residual
#' variance draw. Poisson scoring integrates the lognormal observation
#' effect and uses held-out exposure. Supported families are normal, binary
#' and Poisson; an ordinal fit is refused, and its forecasts are checked
#' with \code{predict(fit, h = 1)} and its fit with \code{\link{gof}} or
#' \code{\link{gof_temporal}}. Symmetric networks score each unordered dyad once. A fit with
#' \code{dynamic_rho = TRUE} is refused: its residual variance and reciprocity
#' move by period with no law for the period being forecast. Score held-out
#' cells of the fitted periods with \code{\link{evaluate_heldout}} instead.
#' Refits retain the original covariate roles, selected dynamic coefficients
#' and user priors, recomputing empirical defaults on training data only.
#' With \code{time_index}, a refit moves its coefficients, effects and
#' positions over the gap into the held-out period, as \code{predict(h = 1)}
#' does over a fitted gap.
#'
#' @param fit A fitted \code{lame} object.
#' @param periods Integer vector of leave-out periods to evaluate.
#'   Default is the last 3 periods from period 2 on (from period 3 on for a
#'   refit of a fit with moving positions, effects or reciprocity). A one-period fit has
#'   no period to forecast from and is refused (class \code{lame_lfo_periods}). Each
#'   period \eqn{t} must satisfy \eqn{t \ge 2}, and \eqn{t \ge 3} for a refit
#'   of a fit with moving positions, effects or reciprocity, which need two
#'   training periods.
#' @param refit Logical; if \code{TRUE} (default), refits on the
#'   training window. If \code{FALSE}, scores each period under the
#'   original fit, which was estimated on every period including the one
#'   being scored, so the elpd is optimistic.
#' @param ... Passed to the refit \code{lame()} call (typically
#'   \code{nscan}, \code{burn}, \code{odens}, \code{verbose}).
#'
#' @return A list with \code{elpd_lfo} (total summed elpd), \code{pointwise}
#'   (per-dyad log-density at each leave-out period; a list of numeric
#'   vectors, one per period -- \code{unlist(pointwise)} gives a flat vector
#'   suitable for \code{loo::loo_compare()}-style stacking),
#'   \code{p_lfo} (\code{NA}; an effective parameter count is not
#'   estimated by this rolling-origin calculation), \code{per_period}
#'   (data frame with \code{period}, \code{name} (the period's name in the fit, or its
#'   number when the periods have none), \code{elpd}, \code{n_obs}), and
#'   \code{periods} (the periods evaluated).
#'
#' @examples
#' \donttest{
#' data(YX_bin_list)
#' # chains = 1 keeps the example short; the default runs two chains and compares them
#' fit <- lame(lapply(YX_bin_list$Y, function(y) 1 * (y > 0)), YX_bin_list$X, family = "binary", R = 0,
#'             dynamic_beta = "dyad", dynamic_beta_kind = "rw1",
#'             nscan = 60, burn = 15, odens = 5, verbose = FALSE, chains = 1)
#' lfo_res <- lfo(fit, periods = 4L, refit = TRUE,
#'                nscan = 50, burn = 10, odens = 5, verbose = FALSE)
#' print(lfo_res)
#' }
#'
#' @importFrom stats predict
#' @export
lfo <- function(fit, periods = NULL, refit = TRUE, ...) {
	# argument checks (R/check_args.R)
	.chk_numbers(periods, lower = 1, whole = TRUE, null_ok = TRUE)
	.chk_flag(refit)
	.refuse_fast_fit(fit, "lfo", "Use {.fn evaluate_heldout} to score held-out cells of a fast fit, or refit with {.code method = \"mcmc\"} for leave-future-out scores.")
	if (!inherits(fit, "lame")) {
		.lame_abort("{.arg fit} must be a fitted {.cls lame} object.")
	}
	# short training windows often put rho_beta at the unit root; count those notes and report them once
	unit_root_hits <- 0L
	muffle_unit_root <- function(expr) {
		withCallingHandlers(expr, warning = function(w) {
			if (grepl("rho_beta", conditionMessage(w), fixed = TRUE)) {
				unit_root_hits <<- unit_root_hits + 1L
				invokeRestart("muffleWarning")
			}
		})
	}

	# per-period Y; fit$Y can be a list or a 3-d array
	Y_src <- fit$Y_obs %||% fit$Y
	Y_list <- if (is.list(Y_src)) {
		Y_src
	} else if (is.array(Y_src) && length(dim(Y_src)) == 3L) {
		lapply(seq_len(dim(Y_src)[3L]), function(t) Y_src[, , t])
	} else {
		.lame_abort("Could not extract per-period Y from the fit.")
	}
	T_per <- length(Y_list)
	X_list <- fit$Xlist
	if (is.null(X_list)) X_list <- rep(list(NULL), T_per)

	family <- fit$family %||% "normal"
	periods <- .lfo_periods(fit, periods, refit, T_per, family)

	# the period's name in the fit, or its number when the periods have none
	period_names <- names(Y_src) %||% dimnames(Y_src)[[3L]]
	per_period <- data.frame(
		period = periods,
		name = if (length(period_names) == T_per) period_names[periods] else as.character(periods),
		elpd = NA_real_,
		n_obs = NA_integer_
	)
	# per-dyad pointwise log-density at each leave-out period
	pointwise_list <- vector("list", length(periods))
	names(pointwise_list) <- as.character(periods)

	# under changing composition the stored Y spans every actor; each training period keeps the
	# actors of that period, as its covariates do
	period_actors <- function(t) {
		y <- Y_list[[t]]
		yp <- if (is.list(fit$YPM) && length(fit$YPM) >= t) fit$YPM[[t]] else NULL
		if (is.null(yp)) y else .lame_match_cells(y, yp)
	}

	for (rr in seq_along(periods)) {
		t_out <- periods[rr]
		Y_train <- lapply(seq_len(t_out - 1L), period_actors)
		names(Y_train) <- names(Y_list)[seq_len(t_out - 1L)]
		Y_test <- Y_list[[t_out]]
		X_test <- X_list[[t_out]]

		refit_args <- .lfo_refit_args(fit, Y_train, t_out, list(...))


		if (isTRUE(refit)) {
			refit_obj <- muffle_unit_root(do.call(lame, refit_args))
		} else {
			refit_obj <- fit
		}

		# the held-out design supplies covariates and the forecaster maps named actors; a refit steps
		# its paths over the gap of time_index into the held-out period
		ti_full <- fit$refit_options$time_index
		eta_draws <- muffle_unit_root(.forecast_lame(
			refit_obj,
			h = 1L,
			type = "link",
			newdesign = list(X_test),
			by_draw = TRUE,
			future_gaps = if (isTRUE(refit) && length(ti_full) >= t_out) ti_full[t_out] - ti_full[t_out - 1L]
		))

		score <- .lfo_period_loglik(eta_draws, Y_test, refit_obj, fit, family, T_per, t_out)
		ll_dyad <- score$ll
		n_obs_t <- score$n_obs
		pointwise_list[[rr]] <- ll_dyad
		per_period$elpd[rr] <- sum(ll_dyad)
		per_period$n_obs[rr] <- n_obs_t
	}

	elpd_lfo <- sum(per_period$elpd)
	# between-period score variation is not an effective parameter count, so none is reported
	p_lfo <- NA_real_

	if (unit_root_hits > 0L) {
		cli::cli_inform(
			c(
				"i" = "{unit_root_hits} of the {nrow(per_period)} window refits had a {.code rho_beta} posterior at the unit root, as short training windows often do; their one-step forecasts carry the unit-root variance."
			)
		)
	}
	res <- list(
		elpd_lfo = elpd_lfo,
		p_lfo = p_lfo,
		per_period = per_period,
		periods = periods,
		refit = refit,
		# per-dyad log-density for each leave-out period
		pointwise = pointwise_list
	)
	class(res) <- c("lfo_lame", "list")
	res
}

# the leave-out periods of lfo(): `periods` checked, or by default the last three periods that can be
# forecast (from period 3 on when a refit carries moving terms); fits whose periods cannot be scored
# are refused
.lfo_periods <- function(fit, periods, refit, T_per, family) {
	# a forecast of period t is made from the periods before it, so a one-period fit has none
	if (T_per < 2L) {
		.lame_abort(c(
			"{.fn lfo} forecasts each left-out period from the periods before it, and this fit has one period.",
			"i" = "Check the fit to its period with {.fn gof}."
		), class = "lame_lfo_periods", call = NULL)
	}
	# the default leaves out the last three periods that can be forecast: from period 2 on, and from
	# period 3 on when a refit carries moving terms, which need two training periods
	if (is.null(periods)) {
		first <- if (isTRUE(refit) && (isTRUE(fit$dynamic_uv) || isTRUE(fit$dynamic_ab) || isTRUE(fit$dynamic_rho))) 3L else 2L
		periods <- utils::tail(seq_len(T_per), 3L)
		periods <- periods[periods >= first]
		if (!length(periods)) periods <- 2L
	}
	periods <- sort(unique(as.integer(periods)))
	if (any(periods < 2L) || any(periods > T_per)) {
		.lame_abort(c(
			"Every leave-out period must be in {.val {paste0('2:', T_per)}}: period 1 has no earlier period to forecast it from.",
			"i" = "Pass {.arg periods} between 2 and {T_per}."
		), class = "lame_lfo_periods", call = NULL)
	}

	if (!family %in% c("normal", "binary", "poisson")) {
		.lame_abort(
			c(
				"LFO scoring needs a predictive density for each held-out cell; it supports normal, binary and Poisson outcomes, and this fit is {.val {family}}.",
				"i" = "Check the forecasts with {.code predict(fit, h = 1)}, and the fit to the observed periods with {.fn gof} or {.fn gof_temporal}."
			),
			class = "lame_lfo_family"
		)
	}
	# moving positions, effects and reciprocity need two training periods
	if (isTRUE(refit) && any(periods < 3L) &&
			(isTRUE(fit$dynamic_uv) || isTRUE(fit$dynamic_ab) || isTRUE(fit$dynamic_rho))) {
		.lame_abort(
			c(
				"Leaving out period {min(periods)} would refit on one period, and the fit's moving terms need at least two.",
				"i" = if (T_per >= 3L) "Leave out periods from 3 on ({.code periods = 3:{T_per}}), or score the full fit with {.code refit = FALSE}." else
					"This fit has {T_per} periods; score the full fit with {.code refit = FALSE}, or held-out cells with {.fn evaluate_heldout}."
			),
			class = "lame_lfo_periods"
		)
	}
	# a period-specific error variance has no law for the period being forecast
	if (isTRUE(fit$dynamic_rho)) {
		.lame_abort(
			c(
				"LFO scoring is not available for {.code dynamic_rho = TRUE}: its residual variance and reciprocity move by period with no law for a forecast period.",
				"i" = "Score held-out cells of the fitted periods with {.fn evaluate_heldout} instead."
			),
			class = "lame_forecast_model"
		)
	}
	if (isTRUE(refit) && (is.null(fit$refit_options) || is.null(fit$refit_data))) {
		.lame_abort(
			c(
				"This fit lacks the original model specification for faithful LFO refits.",
				"i" = "Refit with the current version of {.fn lame} before calling {.fn lfo}."
			),
			class = "lame_lfo_refit"
		)
	}
	periods
}

# the arguments of the refit of lfo() on the periods before t_out (training responses Y_train): the
# fit's own options and data cut to those periods, one quiet chain, then the caller's overrides `usr`
.lfo_refit_args <- function(fit, Y_train, t_out, usr) {
	refit_args <- fit$refit_options %||% list()
	refit_args$Y <- Y_train
	for (nm in c("Xdyad", "Xrow", "Xcol")) {
		refit_args[nm] <- list(.lfo_subset_covariate(
			fit$refit_data[[nm]],
			seq_len(t_out - 1L),
			nodal = nm != "Xdyad"
		))
	}
	for (nm in c("time_index", "period_exposure")) {
		if (!is.null(refit_args[[nm]])) refit_args[[nm]] <- refit_args[[nm]][seq_len(t_out - 1L)]
	}
	refit_args$chains <- 1L
	refit_args$verbose <- FALSE
	refit_args$plot <- FALSE

	# user overrides such as nscan, burn, odens
	refit_args[names(usr)] <- usr
	refit_args
}

# the log predictive density of each observed held-out cell of period t_out (list ll, n_obs) from the
# one-step forecast draws eta_draws of refit_obj: the cell's density averaged over the draws, with the
# residual variance of the same draws and the period's exposure for Poisson
.lfo_period_loglik <- function(eta_draws, Y_test, refit_obj, fit, family, T_per, t_out) {
	draw_index <- attr(eta_draws, "draw_index")
	dm <- dim(eta_draws)
	fc_rows <- dimnames(eta_draws)[[1L]]
	fc_cols <- dimnames(eta_draws)[[2L]]
	Y_score <- .lfo_align_heldout(
		Y_test,
		fc_rows,
		fc_cols,
		dm[1L],
		dm[2L],
		t_out
	)
	# [n_row, n_col, h = 1, draw] to one column of dyads per draw
	dim(eta_draws) <- c(dm[1L] * dm[2L], dm[4L])
	if (!identical(refit_obj$mode, "bipartite")) diag(Y_score) <- NA_real_
	if (isTRUE(refit_obj$symmetric)) Y_score[lower.tri(Y_score, diag = TRUE)] <- NA_real_
	obs_idx <- which(is.finite(Y_score))
	y_obs <- Y_score[obs_idx]
	if (family == "binary" && any(!y_obs %in% c(0, 1)))
		.lame_abort("Binary held-out outcomes must be zero or one.")
	if (family == "poisson" && any(y_obs < 0 | y_obs != floor(y_obs)))
		.lame_abort("Poisson held-out outcomes must be nonnegative integer counts.")
	eta_obs <- eta_draws[obs_idx, , drop = FALSE]
	if (any(!is.finite(eta_obs))) .lame_abort("Held-out cells require finite predictive draws.")
	n_obs_t <- length(y_obs)

	# residual variance from the same posterior draws as the forecasts
	s2 <- if (family == "binary") rep(1, ncol(eta_obs)) else {
		if (is.null(draw_index) || is.null(refit_obj$VC) || !"ve" %in% colnames(refit_obj$VC))
			.lame_abort("LFO scoring requires matched residual variance draws.")
		variance <- refit_obj$VC[draw_index, "ve"]
		if (any(!is.finite(variance) | variance <= 0))
			.lame_abort("LFO scoring requires finite positive residual variance draws.")
		variance
	}
	exposure <- (fit$period_exposure %||% rep(1, T_per))[t_out]
	if (family == "poisson" && (length(exposure) != 1L || !is.finite(exposure) || exposure < 0))
		.lame_abort("Held-out Poisson exposure must be finite and nonnegative.")
	lp <- matrix(NA_real_, n_obs_t, ncol(eta_obs))
	for (ss in seq_len(ncol(eta_obs))) {
		eta <- eta_obs[, ss]
		lp[, ss] <- switch(
			family,
			normal = stats::dnorm(y_obs, mean = eta, sd = sqrt(s2[ss]), log = TRUE),
			binary = ifelse(
				y_obs == 1,
				stats::pnorm(eta, log.p = TRUE),
				stats::pnorm(eta, lower.tail = FALSE, log.p = TRUE)
			),
			poisson = if (exposure == 0) ifelse(y_obs == 0, 0, -Inf) else
				.lame_pois_marginal_loglik(y_obs, eta + log(exposure), s2[ss])
		)
	}

	lp <- matrix(lp, nrow = n_obs_t)
	ll_dyad <- .lfo_log_mean_exp_rows(lp)
	list(ll = ll_dyad, n_obs = n_obs_t)
}

#' Print method for lfo() results
#' @param x A \code{lfo_lame} object.
#' @param digits significant digits of the printed values (default 5).
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#' @return \code{x}, invisibly. Called for its side effect of printing a
#'   summary of the leave-future-out cross-validation results.
#' @export
#' @method print lfo_lame
print.lfo_lame <- function(x, digits = 5, ...) {
	.lame_refuse_dots(list(...), "print")
	# argument checks (R/check_args.R)
	.chk_digits(digits)
	.lame_cli_stdout({
		cli::cli_h2("Exact rolling-origin LFO")
		cli::cli_text("Periods evaluated: {.val {x$periods}}")
		cli::cli_text("Refit per leave-out: {.val {x$refit}}")
		cli::cli_text("Total elpd_lfo: {.val {signif(x$elpd_lfo, digits)}}")
		# no significant digit is read as one, as signif() reads it
		cli::cli_verbatim(utils::capture.output(print(x$per_period, row.names = FALSE, digits = max(digits, 1L))))
	})
	invisible(x)
}
