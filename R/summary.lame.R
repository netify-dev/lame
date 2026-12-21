#' Summary of a LAME object
#'
#' Summarizes a fitted LAME (Longitudinal Additive and Multiplicative Effects)
#' model, including parameter estimates, standard errors, credible intervals,
#' and model diagnostics.
#'
#' @details
#' The summary includes:
#' \describe{
#'   \item{Regression coefficients}{Posterior means, posterior standard deviations,
#'         z-values, normal-tail p-values, and 95% credible intervals for dyadic,
#'         sender, and receiver covariates. The z-value is the posterior mean
#'         divided by the posterior SD, and the p-value is the two-sided
#'         normal tail probability of that z-value: a posterior summary, not a
#'         frequentist test. The credible intervals are posterior quantiles of
#'         the draws, and the full posterior is in the BETA matrix. A
#'         coefficient that follows a path over the periods (\code{dynamic_beta},
#'         or the intercept under \code{dynamic_ab}) has no z-value or p-value:
#'         its row gives the posterior of its mean level over the periods, and
#'         the print method adds its posterior mean, sd and 95% interval in
#'         each period, as \code{coef()} and \code{confint()} report it.}
#'   \item{Variance components}{Estimates and standard errors for:
#'     \describe{
#'       \item{va}{Variance of additive sender/row effects}
#'       \item{cab}{Covariance between sender and receiver effects}
#'       \item{vb}{Variance of additive receiver/column effects}
#'       \item{rho}{Dyadic correlation (reciprocity)}
#'       \item{ve}{Residual variance}
#'     }
#'     The print leaves out a row the model does not have: \code{ve} of a
#'     binary or ordinal model (fixed at 1), \code{rho} of a fit with
#'     \code{dcor = FALSE}, \code{cab} and \code{rho} of a bipartite model.}
#'   \item{Rhat, Threshold and ESS}{A fit of two or more chains adds the
#'     columns \code{Rhat}, \code{Threshold} and \code{ESS} to both tables, as
#'     \code{\link{summary.ame}} does: the split rank-normalised R-hat and the
#'     threshold the between-chain gate held the quantity to (from
#'     \code{fit$rhat}; a coefficient monitored per period shows the period with
#'     the largest R-hat), and the effective sample size of the pooled draws, the
#'     total over all chains (the fewest over the periods for a coefficient
#'     monitored per period; \code{fit$rhat$ess} counts effective draws per split
#'     chain instead).
#'     The print adds the gate's verdict: agreement on every monitored quantity,
#'     or the quantities on which the chains disagree or hold too few effective
#'     draws to be compared.}
#'   \item{Dynamic coefficients per period}{Only printed when the fit was
#'         produced with \code{dynamic_beta} on at least one coefficient. The
#'         table has one row per coefficient with columns:
#'         \describe{
#'           \item{Mean}{average of the per-period posterior means across t}
#'           \item{Min, Max}{smallest and largest per-period posterior mean}
#'           \item{Drift}{\code{Max - Min}: the absolute range of the
#'                 per-period posterior means, in coefficient units}
#'           \item{Drift_pct}{\code{100 * Drift / |Mean|}, the drift as a
#'                 percentage of the average level. Reported as \code{NA} when
#'                 the time-average is near zero (within 5\% of the drift
#'                 range), because a trajectory that crosses zero makes the
#'                 percentage explode; read \code{Drift} in that case}
#'           \item{Dynamic}{\code{"Y"} if the coefficient was flagged as
#'                 dynamic, \code{"N"} if it was held static}
#'         }
#'         The block also prints the per-block AR(1) hyperparameters
#'         (\code{rho_beta = ...}) and the long-run mean of each AR(1)
#'         coefficient path (\code{mu_beta = ...}), the level its path and its
#'         forecasts revert to. For per-period credible intervals use
#'         \code{\link{confint.lame}}.}
#' }
#'
#'
#' For dynamic fits the summary reports the posterior means of the
#' persistence parameters \code{rho_uv} (latent positions) and
#' \code{rho_ab} (additive effects). These are learned from period-to-period
#' transitions, so on short panels, and on sparse bipartite panels where each
#' period's positions are themselves uncertain, the data inform them weakly.
#' The summary measures how weakly. For each reported persistence it divides
#' the posterior standard deviation by the standard deviation of the prior the
#' fit used (the normal prior of \code{prior$rho_uv_mean} and
#' \code{prior$rho_uv_sd}, or of \code{prior$rho_ab_mean} and
#' \code{prior$rho_ab_sd}, truncated to the support of the sampler,
#' \eqn{|\rho| < 0.99}, and for \code{rho_uv} folded onto \eqn{|\rho|}, the gauge of
#' its stored draws, or truncated to \eqn{0 \le \rho < 0.99} when the positions
#' (\code{rho_uv}) or the effects (\code{rho_ab}) move over a gap of
#' \code{time_index} that is not an integer; see
#' \code{prior_summary()}) and returns the ratio in
#' \code{persistence_prior_check}. A ratio near one says that the posterior is
#' as wide as the prior, so the data add little to that persistence. When the
#' ratio is above 0.6 the printed summary states it, for example
#' \code{rho_uv: posterior sd 0.212 is 0.92 of the prior sd 0.230: the data
#' barely inform it}. The cutoff, a posterior sd above 0.6 of the prior sd, is
#' the one \code{rho_beta_prior_check} applies to the coefficient persistences.
#'
#' @param object an object of class "lame", typically the result of fitting a
#'        longitudinal AME model using the \code{lame} function
#' @param digits digits of the printed summary, kept in the summary for its print method (whose own \code{digits} overrides it).
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#' @return A list of class "summary.lame" containing:
#'   \item{call}{The original function call}
#'   \item{beta}{Matrix of regression coefficient estimates and statistics;
#'     \code{z_value} and \code{p_value} are \code{NA} for a coefficient path, which
#'     the print shows apart from the other coefficients, without them}
#'   \item{beta_path}{for a fit with coefficient paths, a named logical vector
#'     marking them (\code{NULL} otherwise)}
#'   \item{beta_dynamic_per_t, beta_dynamic_per_t_sd, beta_dynamic_per_t_lower,
#'     beta_dynamic_per_t_upper}{for a fit with coefficient paths, the
#'     coefficient-by-period posterior means, sds and 95% interval bounds}
#'   \item{variance}{Matrix of variance component estimates. On a directed
#'     binary panel of two periods or more with fewer than 1.2 events per
#'     actor-period the \code{va} and \code{vb} rows are \code{NA}: in simulated
#'     panels their 95 percent intervals covered the generating variances in
#'     0.28 to 0.91 of the panels below that rate. The draws stay in
#'     \code{fit$VC}. Under a supplied effects prior the rows are reported
#'     under it.}
#'   \item{ab_var_unidentified}{\code{TRUE} when those rows are \code{NA}}
#'   \item{ab_var_unidentified_reason}{\code{"sparse"} when the event rate put
#'     them there (\code{NA} when they are reported)}
#'   \item{ab_data_reason}{the same reason read off the data alone: it differs
#'     from \code{ab_var_unidentified_reason} when the effects prior was
#'     supplied, in which case the rows are reported under that prior}
#'   \item{ab_coef_reason}{\code{"sparse"} when the
#'     intercept is \code{NA} (an event rate
#'     below 0.6, or 1.6 with a multiplicative term), \code{NA} otherwise}
#'   \item{prior_supplied}{\code{TRUE} when the fit's \code{prior} carried
#'     \code{Sab0}, \code{eta0} or \code{etaab}; the print method then names
#'     the prior the variances are reported under}
#'   \item{events_per_actor_period}{events per actor per period (\code{NULL}
#'     on families without an event rate), the rate the sparse-panel rules read}
#'   \item{events_per_actor}{events per actor over the panel (\code{NULL} on
#'     families without an event rate and on fits saved before it was recorded)}
#'   \item{persistence_prior_check}{for dynamic fits, a data frame with one row
#'     per reported persistence (\code{rho_uv}, \code{rho_ab}): the posterior
#'     standard deviation \code{post_sd}, the standard deviation of the
#'     truncated prior it started from \code{prior_sd}, their ratio
#'     \code{sd_ratio}, and \code{weak}, \code{TRUE} when the ratio is above
#'     0.6 (\code{NULL} when no persistence is reported)}
#'   \item{mu_beta}{for fits with AR(1) coefficient paths, a matrix with one
#'     row per such coefficient: the posterior mean, standard deviation and 95
#'     percent interval of its long-run mean (\code{NULL} otherwise)}
#'   \item{n.periods}{Number of time periods in the longitudinal data}
#'   \item{cutpoints}{for an ordinal fit with explicit cutpoints, their posterior
#'     means, standard deviations and 95\% intervals (the first fixed at 0);
#'     \code{NULL} otherwise}
#' @author Cassy Dorff, Shahryar Minhas, Tosin Salau
#' @seealso \code{\link{lame}}, \code{\link{print.summary.lame}}
#' @method summary lame
#' @export
summary.lame <- function(object, digits = NULL, ...) {
	.lame_refuse_dots(list(...), "summary")
	.lame_require_draws(object, "summary")
	fit <- object

	# formatted model call, or the raw call if formatting fails
	display_call <- tryCatch(
		format_ame_call(fit),
		error = .lame_halt_through(function(e) fit$call)
	)

	# coefficient summaries; under dynamic_beta the main table is time-collapsed
	# and the per-period means go to the print method
	beta_sum <- .summary_lame_beta(fit)
	beta_table <- beta_sum$table

	# R-hat, threshold and ESS of a multi-chain fit
	beta_table <- .lame_summary_chain_cols(beta_table, fit)

	# a sparse panel leaves the intercept unfixed: withhold it (draws stay in fit$BETA)
	coef_hide <- .lame_coef_withheld(fit, rownames(beta_table))
	if (length(coef_hide)) beta_table[coef_hide, ] <- NA_real_

	vc_mean <- apply(fit$VC, 2, mean)
	vc_sd <- apply(fit$VC, 2, sd)

	vc_table <- cbind(
		Estimate = vc_mean,
		StdError = vc_sd
	)
	vc_table <- .lame_summary_chain_cols(vc_table, fit)
	# effect variances of a sparse panel are withheld (draws stay in fit$VC)
	# unless the effects prior was supplied
	ab_reason <- .lame_ab_var_unident_reason(fit)
	ab_prior_supplied <- isTRUE(fit$prior_supplied)
	ab_unident <- !is.na(ab_reason)
	vc_table <- .lame_summary_hide_ab(vc_table, ab_reason)

	n_periods <- fit$n_time

	# `coefficients` aliases `beta`, as in summary(lm())
	sum_obj <- c(list(
		call = display_call,
		beta = beta_table,
		coefficients = beta_table,
		variance = vc_table,
		diagnostics = .lame_summary_diag(fit),
		ab_var_unidentified = ab_unident,
		ab_var_unidentified_reason = ab_reason,
		ab_data_reason = .lame_ab_data_reason(fit)
	), .lame_summary_ab_fields(fit, ab_prior_supplied), list(
		latent_strength = .lame_dim_strength(fit),
		rank_text = .lame_rank_text(fit),
		n.periods = n_periods
	), .lame_summary_model_fields(fit), list(
		dynamic_beta = isTRUE(fit$dynamic_beta),
		dynamic_beta_kind = fit$dynamic_beta_kind,
		dynamic_beta_kind_by_block = if (isTRUE(fit$dynamic_beta)) .lame_beta_block_kinds(fit) else NULL,
		beta_dynamic_mask = fit$beta_dynamic_mask,
		beta_dynamic_per_t = beta_sum$per_t_mean,
		beta_dynamic_per_t_sd = beta_sum$per_t_sd,
		beta_dynamic_per_t_lower = beta_sum$per_t_lower,
		beta_dynamic_per_t_upper = beta_sum$per_t_upper,
		beta_path = beta_sum$path,
		beta_dynamic_min = beta_sum$min,
		beta_dynamic_max = beta_sum$max,
		beta_dynamic_drift = beta_sum$drift,
		beta_dynamic_drift_pct = beta_sum$drift_pct
	), .summary_lame_rho_beta_fields(fit), list(
		rho_ab = if (isTRUE(fit$dynamic_ab) && !is.null(fit$rho_ab)) mean(fit$rho_ab) else NULL,
		sigma_ab = if (isTRUE(fit$dynamic_ab) && !is.null(fit$sigma_ab)) mean(fit$sigma_ab) else NULL,
		# posterior against prior sd of rho_uv and rho_ab
		persistence_prior_check = .lame_persistence_prior_check(fit),
		rho_uv = if (isTRUE(fit$dynamic_uv) && !is.null(fit$rho_uv)) mean(fit$rho_uv) else NULL,
		sigma_uv = if (isTRUE(fit$dynamic_uv) && !is.null(fit$sigma_uv)) mean(fit$sigma_uv) else NULL,
		# snap reset rate
		pi_snap = if (isTRUE(fit$dynamic_uv) && is.numeric(fit$pi_snap) &&
				length(fit$pi_snap) > 0L) mean(fit$pi_snap) else NULL,
		dynamic_uv_kind = fit$dynamic_uv_kind,
		refusal_share = fit$refusal_share,
		bound_line = .lame_bound_share_line(fit),
		unsettled_line = .lame_chain_unsettled_line(fit$auto_extend, fit),
		dropped_line = .lame_dropped_line(fit$dropped_actors),
		intercept_level = .lame_intercept_level(fit),
		cutpoints = .lame_summary_cutpoints(fit)
	))

	class(sum_obj) <- "summary.lame"
	.lame_summary_digits(sum_obj, digits)
}

# the coefficient table of summary.lame() (estimate, sd, z, p and 95% interval per coefficient) and,
# under dynamic_beta, the table of the time-averaged coefficients with the per-period means, sds and
# intervals, the coefficient paths and the range and drift of each coefficient's per-period means
.summary_lame_beta <- function(fit) {
	beta_is_dyn <- length(dim(fit$BETA)) == 3L
	if (beta_is_dyn) {
		# time-averaged coefficient with the range of its per-period means
		beta_mean_overall <- apply(fit$BETA, 2, mean, na.rm = TRUE)
		beta_sd_overall <- apply(apply(fit$BETA, c(1, 2), mean), 2, sd, na.rm = TRUE)
		beta_min <- apply(apply(fit$BETA, c(2, 3), mean), 1, min)
		beta_max <- apply(apply(fit$BETA, c(2, 3), mean), 1, max)
		# drift in coefficient units
		beta_drift <- beta_max - beta_min
		# percentage drift relative to |time-average|; NA when |average| is below
		# 5% of the range, where the ratio is unstable
		drift_pct <- ifelse(
			beta_drift <= 0,
			0,
			ifelse(
				abs(beta_mean_overall) >= 0.05 * beta_drift,
				100 * beta_drift / abs(beta_mean_overall),
				NA_real_
			)
		)
		beta_z <- ifelse(beta_sd_overall > 0, beta_mean_overall / beta_sd_overall, NA_real_)
		beta_p <- 2 * (1 - pnorm(abs(beta_z)))
		# a coefficient path has no z or p-value pooled over periods: its row is the mean level
		beta_path <- .lame_beta_path_rows(fit)
		beta_z[beta_path] <- NA_real_
		beta_p[beta_path] <- NA_real_
		beta_lower <- apply(
			apply(fit$BETA, c(1, 2), mean),
			2,
			quantile,
			probs = 0.025,
			na.rm = TRUE
		)
		beta_upper <- apply(
			apply(fit$BETA, c(1, 2), mean),
			2,
			quantile,
			probs = 0.975,
			na.rm = TRUE
		)
		beta_table <- cbind(
			Estimate = beta_mean_overall,
			StdError = beta_sd_overall,
			z_value = beta_z,
			p_value = beta_p,
			CI_lower = beta_lower,
			CI_upper = beta_upper
		)
		# per-period posterior means, sds and 95% intervals
		beta_per_t_mean <- apply(fit$BETA, c(2, 3), mean)
		beta_per_t_sd <- apply(fit$BETA, c(2, 3), sd)
		beta_per_t_lower <- apply(fit$BETA, c(2, 3), quantile, probs = 0.025, na.rm = TRUE)
		beta_per_t_upper <- apply(fit$BETA, c(2, 3), quantile, probs = 0.975, na.rm = TRUE)
	} else {
		beta_mean <- apply(fit$BETA, 2, mean, na.rm = TRUE)
		beta_sd <- apply(fit$BETA, 2, sd, na.rm = TRUE)
		beta_z <- ifelse(beta_sd > 0, beta_mean / beta_sd, NA_real_)
		beta_p <- 2 * (1 - pnorm(abs(beta_z)))
		# 95% quantile-based credible interval
		beta_lower <- apply(fit$BETA, 2, quantile, probs = 0.025, na.rm = TRUE)
		beta_upper <- apply(fit$BETA, 2, quantile, probs = 0.975, na.rm = TRUE)
		beta_table <- cbind(
			Estimate = beta_mean,
			StdError = beta_sd,
			z_value = beta_z,
			p_value = beta_p,
			CI_lower = beta_lower,
			CI_upper = beta_upper
		)
		beta_per_t_mean <- NULL
		beta_per_t_sd <- NULL
		beta_per_t_lower <- NULL
		beta_per_t_upper <- NULL
		beta_path <- NULL
		beta_min <- NULL; beta_max <- NULL; beta_drift <- NULL; drift_pct <- NULL
	}
	list(
		table = beta_table,
		per_t_mean = beta_per_t_mean,
		per_t_sd = beta_per_t_sd,
		per_t_lower = beta_per_t_lower,
		per_t_upper = beta_per_t_upper,
		path = beta_path,
		min = beta_min,
		max = beta_max,
		drift = beta_drift,
		drift_pct = drift_pct
	)
}

# the summary.lame() fields of the AR(1) coefficient blocks: rho_beta, sigma_beta, the long-run means
# mu_beta, the blocks whose rho_beta the data barely inform and the near-unit-root check
.summary_lame_rho_beta_fields <- function(fit) {
	list(
	# posterior mean of the rho_beta draws of the ar1 blocks; fit$rho_beta is the last draw
	rho_beta = if (isTRUE(fit$dynamic_beta)) {
		RB <- .lame_rho_beta_ar1(fit)
		if (is.matrix(RB) && nrow(RB) > 0L) colMeans(RB, na.rm = TRUE)
		else if (!is.null(RB)) mean(RB, na.rm = TRUE)
		else fit$rho_beta
	} else NULL,
	sigma_beta = if (isTRUE(fit$dynamic_beta)) fit$sigma_beta else NULL,
	# long-run means of the ar1 coefficient paths
	mu_beta = if (is.matrix(fit$MU_BETA) && ncol(fit$MU_BETA) > 0L && nrow(fit$MU_BETA) > 0L) {
		M <- fit$MU_BETA
		cbind(
			mean = colMeans(M),
			sd = apply(M, 2, stats::sd),
			`2.5%` = apply(M, 2, stats::quantile, 0.025),
			`97.5%` = apply(M, 2, stats::quantile, 0.975)
		)
	} else NULL,
	# flag blocks whose rho_beta posterior sd exceeds 0.6 of the prior sd
	rho_beta_prior_check = if (isTRUE(fit$dynamic_beta) &&
			is.matrix(.lame_rho_beta_ar1(fit)) &&
			ncol(.lame_rho_beta_ar1(fit)) > 0L &&
			nrow(fit$RHO_BETA) > 1L) {
		RB <- .lame_rho_beta_ar1(fit)
		prior_sd <- fit$prior$rho_beta_sd %||% 0.15
		post_sd <- apply(RB, 2, stats::sd, na.rm = TRUE)
		data.frame(
			block = colnames(RB) %||%
				paste0("b", seq_along(post_sd)),
			post_sd = post_sd,
			prior_sd = prior_sd,
			dominated = is.finite(post_sd) & post_sd > 0.6 * prior_sd,
			stringsAsFactors = FALSE,
			row.names = NULL
		)
	} else NULL,
	# near-unit-root check per block: q05 >= 0.97 and IQR < 0.1
	rho_beta_stationarity = if (isTRUE(fit$dynamic_beta) && !is.null(fit$RHO_BETA)) {
		RB <- .lame_rho_beta_ar1(fit)
		if (is.matrix(RB) && nrow(RB) > 0L && ncol(RB) > 0L) {
			q05 <- apply(RB, 2, quantile, probs = 0.05, na.rm = TRUE)
			q25 <- apply(RB, 2, quantile, probs = 0.25, na.rm = TRUE)
			q75 <- apply(RB, 2, quantile, probs = 0.75, na.rm = TRUE)
			iqr <- q75 - q25
			warn <- (q05 >= 0.97) & (iqr < 0.1)
			data.frame(
				block = colnames(RB) %||% paste0("b", seq_along(q05)),
				q05 = q05,
				iqr = iqr,
				warn = warn,
				stringsAsFactors = FALSE,
				row.names = NULL
			)
		} else NULL
	} else NULL
	)
}

# coefficients of a 3-d BETA that follow a path over the periods: the fit's dynamic mask, or the
# coefficients whose draws differ between periods when the mask is not stored
.lame_beta_path_rows <- function(fit) {
	B <- fit$BETA
	p <- dim(B)[2L]
	mask <- fit$beta_dynamic_mask
	out <- if (is.logical(mask) && length(mask) == p && !anyNA(mask)) {
		mask
	} else {
		vapply(seq_len(p), function(k) {
			x <- matrix(B[, k, ], nrow = dim(B)[1L])
			any(abs(x - x[, 1L]) > 0, na.rm = TRUE)
		}, logical(1))
	}
	stats::setNames(out, dimnames(B)[[2L]])
}

# sd of a normal(mean, sd^2) truncated to (lo, hi)
.lame_truncnorm_sd <- function(mean, sd, lo, hi) {
	a <- (lo - mean) / sd
	b <- (hi - mean) / sd
	z <- stats::pnorm(b) - stats::pnorm(a)
	if (!is.finite(z) || z <= 0) return(NA_real_)
	v <- 1 + (a * stats::dnorm(a) - b * stats::dnorm(b)) / z -
		((stats::dnorm(a) - stats::dnorm(b)) / z)^2
	sd * sqrt(max(v, 0))
}

# sd of |x| for x normal truncated to (lo, hi), lo < 0 < hi: the prior of rho_uv as its stored draws
# see it, each one in the gauge rho_uv >= 0 (R/uv_rho_flip.R)
.lame_folded_truncnorm_sd <- function(mean, sd, lo, hi) {
	a <- (lo - mean) / sd
	b <- (hi - mean) / sd
	c0 <- -mean / sd
	z <- stats::pnorm(b) - stats::pnorm(a)
	if (!is.finite(z) || z <= 0) return(NA_real_)
	# first moments of x over (0, hi) and (lo, 0)
	m_pos <- mean * (stats::pnorm(b) - stats::pnorm(c0)) + sd * (stats::dnorm(c0) - stats::dnorm(b))
	m_neg <- mean * (stats::pnorm(c0) - stats::pnorm(a)) + sd * (stats::dnorm(a) - stats::dnorm(c0))
	e_abs <- (m_pos - m_neg) / z
	e_x <- (m_pos + m_neg) / z
	e_x2 <- .lame_truncnorm_sd(mean, sd, lo, hi)^2 + e_x^2
	sqrt(max(e_x2 - e_abs^2, 0))
}

# posterior against prior sd of rho_uv and rho_ab under their truncated prior (folded for rho_uv,
# [0, 0.99) over a fractional gap); weak means a ratio above 0.6
.lame_persistence_prior_check <- function(fit) {
	# exact lookup, since $prior would partial-match prior_supplied
	prior <- fit[["prior", exact = TRUE]]
	if (!is.list(prior)) return(NULL)
	spec <- list(
		rho_uv = list(
			on = isTRUE(fit$dynamic_uv),
			draws = fit$rho_uv,
			mean = prior$rho_uv_mean,
			sd = prior$rho_uv_sd
		),
		rho_ab = list(
			on = isTRUE(fit$dynamic_ab),
			draws = fit$rho_ab,
			mean = prior$rho_ab_mean,
			sd = prior$rho_ab_sd
		)
	)
	# positions moving over a fractional gap: rho_uv has the support [0, 0.99), no mirror
	ti <- fit$time_index
	frac_gap <- length(ti) >= 2L && any(abs(diff(as.numeric(ti)) - round(diff(as.numeric(ti)))) > 1e-10)
	uv_pos_only <- frac_gap && isTRUE(fit$dynamic_uv)
	# effects that move per unit of time_index over a fractional gap: rho_ab has the support [0, 0.99)
	ab_pos_only <- frac_gap && isTRUE(fit$dynamic_ab)
	rows <- lapply(names(spec), function(nm) {
		x <- spec[[nm]]
		if (!x$on || !is.numeric(x$draws) || length(x$draws) < 2L ||
				length(x$mean) != 1L || length(x$sd) != 1L ||
				!is.finite(x$mean) || !is.finite(x$sd) || x$sd <= 0) return(NULL)
		post_sd <- stats::sd(x$draws, na.rm = TRUE)
		prior_sd <- if (identical(nm, "rho_uv") && uv_pos_only) .lame_truncnorm_sd(x$mean, x$sd, 0, 0.99) else
			if (identical(nm, "rho_uv")) .lame_folded_truncnorm_sd(x$mean, x$sd, -0.99, 0.99) else
			if (ab_pos_only) .lame_truncnorm_sd(x$mean, x$sd, 0, 0.99) else
			.lame_truncnorm_sd(x$mean, x$sd, -0.99, 0.99)
		# a chain that never moved has no posterior sd to compare
		if (!is.finite(post_sd) || post_sd <= 0 || !is.finite(prior_sd) || prior_sd <= 0)
			return(NULL)
		data.frame(
			parameter = nm,
			post_sd = post_sd,
			prior_sd = prior_sd,
			sd_ratio = post_sd / prior_sd,
			weak = post_sd > 0.6 * prior_sd,
			stringsAsFactors = FALSE
		)
	})
	rows <- rows[!vapply(rows, is.null, logical(1))]
	if (!length(rows)) return(NULL)
	out <- do.call(rbind, rows)
	rownames(out) <- NULL
	out
}

# summary line for a persistence whose posterior is nearly as wide as its prior
.lame_persistence_prior_line <- function(check, parameter) {
	if (is.null(check)) return(NULL)
	r <- check[check$parameter == parameter, , drop = FALSE]
	if (nrow(r) != 1L || !isTRUE(r$weak)) return(NULL)
	sprintf(
		"%s: posterior sd %.3f is %.2f of the prior sd %.3f: the data %s.",
		parameter,
		r$post_sd,
		r$sd_ratio,
		r$prior_sd,
		if (r$sd_ratio >= 0.8) "barely inform it" else "inform it only weakly"
	)
}

# the bullet of .lame_persistence_prior_line(), printed when there is one
.lame_print_persistence_prior <- function(check, parameter) {
	pl <- .lame_persistence_prior_line(check, parameter)
	if (!is.null(pl)) cli::cli_bullets(c(" " = "{pl}"))
}

# bullets naming the family and the mode of the fit or summary `x`, added to `info`; the cli templates
# read `x` where the caller prints them
.lame_family_mode_info <- function(x, info) {
	if (!is.null(x$family)) {
		info <- c(info, "*" = "Family: {.field {x$family}}")
	}
	if (!is.null(x$mode)) {
		info <- c(info, "*" = "Mode: {.field {x$mode}}")
	}
	info
}

#' Print method for summary.lame objects
#'
#' Prints a formatted summary of a LAME model fit
#'
#' @param x a summary.lame object
#' @param digits number of digits to display (default: 3)
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#' @return the summary.lame object invisibly
#' @method print summary.lame
#' @export
print.summary.lame <- function(x, digits = attr(x, "digits") %||% 3, ...) {
	.lame_refuse_dots(list(...), "print")
	# argument checks (R/check_args.R)
	.chk_digits(digits)
	.lame_cli_stdout({
		cli::cli_h1("Longitudinal AME model summary")
		.lame_print_call(x)

		cli::cli_h3("Model")
		model_info <- character()
		if (!is.null(x$n.periods)) {
			model_info <- c(model_info, "*" = "Time periods: {.val {x$n.periods}}")
		}
		model_info <- .lame_family_mode_info(x, model_info)
		cli::cli_bullets(model_info)
		.lame_print_latent_lines(x)
		if (!is.null(x$bound_line)) cli::cli_alert_info("{x$bound_line}", wrap = TRUE)
		.lame_print_fit_lines(x)
		.lame_print_summary_dynamic(x)
		# note a static fit to a longitudinal panel
		if (!is.null(x$n.periods) && x$n.periods > 1L &&
				!isTRUE(x$dynamic_uv) && !isTRUE(x$dynamic_ab) && !isTRUE(x$dynamic_beta)) {
			cli::cli_alert_info(
				paste0(
					"Static fit: U, V, a and b are shared across the {x$n.periods} periods, ",
					"and per-period predictions vary through the per-period covariates. ",
					"{.code dynamic_uv = TRUE} and {.code dynamic_ab = TRUE} let them vary over time."
				),
				wrap = TRUE
			)
		}

		.lame_print_summary_coefs(x, digits)

		.lame_print_vc_table(x, digits)
		if (isTRUE(x$dynamic_ab)) {
			cli::cli_bullets(c(
				" " = "Under {.code dynamic_ab}, va and vb are the variances of the actor levels; rho_ab and sigma_ab describe the per-period deviations around them."
			))
		}
		# why va, vb and cab are withheld, or the prior they are reported under
		for (st_ in .lame_ab_statements(x)) cli::cli_alert_info("{st_}", wrap = TRUE)
		.lame_print_gate_verdict(x$diagnostics)
	})
	invisible(x)
}

# the dynamic components of print.summary.lame(): positions, additive effects and coefficient
# blocks with their persistence, and the notes on weakly informed or near-unit-root rho_beta
.lame_print_summary_dynamic <- function(x) {
	if (isTRUE(x$dynamic_uv)) {
		uv_parts <- c(
			if (!is.null(x$dynamic_uv_kind)) paste0("kind = ", x$dynamic_uv_kind),
			if (!is.null(x$rho_uv)) paste0("rho_uv = ", round(x$rho_uv, 3)),
			if (!is.null(x$pi_snap)) paste0("pi_snap = ", round(x$pi_snap, 3))
		)
		uv_txt <- if (length(uv_parts)) paste0(" (", paste(uv_parts, collapse = ", "), ")") else ""
		cli::cli_bullets(c("*" = "Dynamic latent positions: enabled{uv_txt}"))
		.lame_print_persistence_prior(x$persistence_prior_check, "rho_uv")
	}
	if (isTRUE(x$dynamic_ab)) {
		ab_txt <- if (!is.null(x$rho_ab)) paste0(" (rho_ab = ", round(x$rho_ab, 3), ")") else ""
		cli::cli_bullets(c("*" = "Dynamic additive effects: enabled{ab_txt}"))
		.lame_print_persistence_prior(x$persistence_prior_check, "rho_ab")
	}
	if (isTRUE(x$dynamic_beta)) {
		beta_parts <- c(
			if (!is.null(x$dynamic_beta_kind_by_block) && length(x$dynamic_beta_kind_by_block)) {
				paste0("kind = ", .lame_beta_kind_text(x$dynamic_beta_kind_by_block))
			} else if (!is.null(x$dynamic_beta_kind)) paste0("kind = ", x$dynamic_beta_kind),
			if (!is.null(x$rho_beta) && length(x$rho_beta) > 0) {
				paste0(
					"rho_beta = ",
					paste(names(x$rho_beta), ":", round(x$rho_beta, 2), collapse = ", ")
				)
			},
			if (!is.null(x$mu_beta) && nrow(x$mu_beta) > 0) {
				paste0(
					"mu_beta = ",
					paste(rownames(x$mu_beta), ":", round(x$mu_beta[, "mean"], 2), collapse = ", ")
				)
			}
		)
		beta_txt <- if (length(beta_parts)) paste0(" (", paste(beta_parts, collapse = "; "), ")") else ""
		cli::cli_bullets(c("*" = "Dynamic regression coefficients: enabled{beta_txt}"))
		# rho_beta weakly informed by the data
		pc <- x$rho_beta_prior_check
		if (!is.null(pc) && any(pc$dominated)) {
			dom <- pc[pc$dominated, , drop = FALSE]
			dom_blocks <- paste(dom$block, collapse = ", ")
			dom_post <- paste(sprintf("%.2f", dom$post_sd), collapse = ", ")
			dom_prior <- sprintf("%.2f", dom$prior_sd[1])
			cli::cli_bullets(c(
				"i" = "rho_beta is weakly informed by the data for block(s): {dom_blocks} (posterior sd {dom_post} vs prior sd {dom_prior}).",
				" " = "The posterior of rho_beta stays near its prior; {.fn dynamic_beta_prior_summary} shows that prior, and {.code prior = list(rho_beta_mean = , rho_beta_sd = )} sets it."
			))
		}
		# rho_beta near a unit root: suggest rw1
		stat <- x$rho_beta_stationarity
		if (!is.null(stat)) {
			bad <- stat[stat$warn, , drop = FALSE]
			if (nrow(bad) > 0L) {
				bad_blocks <- paste(bad$block, collapse = ", ")
				bad_q05 <- paste(sprintf("%.3f", bad$q05), collapse = ", ")
				bad_iqr <- paste(sprintf("%.3f", bad$iqr), collapse = ", ")
				cli::cli_bullets(c(
					"!" = "The rho_beta posterior is concentrated near 1 for block(s): {bad_blocks}.",
					" " = "q05 = {bad_q05}; IQR = {bad_iqr}.",
					" " = "The data are consistent with a near-random-walk; consider refitting with {.code dynamic_beta_kind = \"rw1\"}."
				))
			}
		}
	}
}

# the coefficient tables of print.summary.lame(): the static coefficients, the coefficient paths
# (mean level), and under dynamic_beta the per-period summary and each path by period
.lame_print_summary_coefs <- function(x, digits) {
	path_nms <- names(x$beta_path)[x$beta_path %in% TRUE]
	coef_table <- x$beta[!rownames(x$beta) %in% path_nms, , drop = FALSE]
	cli::cli_h3("Regression coefficients")
	if (nrow(coef_table) > 0L) {
		.lame_print_coef_stars(coef_table, digits)
	} else if (!length(path_nms)) cli::cli_bullets(c(" " = .lame_no_coef_text))
	# what the intercept is (R121, ?lame)
	if (!is.null(s <- .lame_intercept_sentence(x))) cli::cli_bullets(c(" " = s))
	.lame_print_cutpoints(x, digits)
	if (length(path_nms)) {
		if (nrow(coef_table) > 0L) cli::cli_h3("Coefficient paths")
		path_tab <- x$beta[path_nms, setdiff(colnames(x$beta), c("z_value", "p_value")), drop = FALSE]
		cli::cli_verbatim(utils::capture.output(print(round(path_tab, digits))))
		# the chain columns are there for a fit of several chains only
		chain_note <- if ("Rhat" %in% colnames(path_tab)) "; R-hat is the largest and ESS the smallest over the periods" else ""
		cli::cli_bullets(c(
			"i" = "{.field {path_nms}} {?is a coefficient path/are coefficient paths}: the row gives the mean level over the periods and its interval{chain_note}. The periods are below."
		))
	}

	# per-period dynamic coefficients
	if (isTRUE(x$dynamic_beta) && !is.null(x$beta_dynamic_per_t)) {
		cli::cli_h3("Dynamic coefficients per period")
		num_tbl <- data.frame(
			Mean = rowMeans(x$beta_dynamic_per_t),
			Min = x$beta_dynamic_min,
			Max = x$beta_dynamic_max,
			Drift = x$beta_dynamic_drift %||%
				(x$beta_dynamic_max - x$beta_dynamic_min),
			Drift_pct = x$beta_dynamic_drift_pct,
			row.names = rownames(x$beta_dynamic_per_t)
		)
		num_tbl <- round(num_tbl, digits)
		# add the dynamic flag after rounding so the numeric columns stay numeric
		if (!is.null(x$beta_dynamic_mask) && length(x$beta_dynamic_mask) == nrow(num_tbl)) {
			num_tbl$Dynamic <- ifelse(x$beta_dynamic_mask, "Y", "N")
		}
		cli::cli_verbatim(utils::capture.output(print(num_tbl)))
		if (anyNA(num_tbl$Drift_pct)) cli::cli_bullets(c(
			" " = "Drift_pct is NA where the mean level is near zero and a percentage of it says nothing; read Drift there."
		))
		# each path by period, with its 95% intervals
		if (!is.null(x$beta_dynamic_per_t_lower)) {
			for (k in names(x$beta_path)[x$beta_path %in% TRUE]) {
				cli::cli_h3("{k} by period")
				per_tbl <- data.frame(
					Estimate = x$beta_dynamic_per_t[k, ],
					StdError = x$beta_dynamic_per_t_sd[k, ],
					CI_lower = x$beta_dynamic_per_t_lower[k, ],
					CI_upper = x$beta_dynamic_per_t_upper[k, ],
					row.names = colnames(x$beta_dynamic_per_t)
				)
				cli::cli_verbatim(utils::capture.output(print(round(per_tbl, digits))))
			}
		}
	}
}
