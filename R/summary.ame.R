#' Summary of an AME object
#'
#' Summarizes a fitted AME (Additive and Multiplicative Effects) model,
#' including parameter estimates, standard errors, credible intervals, and
#' model diagnostics.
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
#'         the draws, and the full posterior is in the BETA matrix.}
#'   \item{Variance components}{Estimates and standard errors for:
#'     \describe{
#'       \item{va}{Variance of additive sender/row effects (asymmetric networks)}
#'       \item{cab}{Covariance between sender and receiver effects}
#'       \item{vb}{Variance of additive receiver/column effects (asymmetric networks)}
#'       \item{rho}{Dyadic correlation (reciprocity in directed networks)}
#'       \item{ve}{Residual variance}
#'     }
#'     For symmetric networks, only va and ve are estimated. The print leaves out
#'     a row the model does not have: \code{ve} of a binary or ordinal model
#'     (fixed at 1), \code{rho} of a fit with \code{dcor = FALSE}, \code{cab}
#'     and \code{rho} of a bipartite model.}
#'   \item{Rhat, Threshold and ESS}{A fit of two or more chains adds the
#'     columns \code{Rhat}, \code{Threshold} and \code{ESS} to both tables.
#'     \code{Rhat} is the split rank-normalised R-hat of Vehtari et al. (2021)
#'     on the draws the fit holds (the last block of every chain); for a
#'     monitored quantity it is the value in \code{fit$rhat}, and for a
#'     coefficient monitored per period that of the period with the largest. \code{Threshold}
#'     is the R-hat the between-chain gate held that quantity to: 1.05, or the
#'     R-hat settled chains with its effective draws reach by chance when every
#'     monitored quantity is compared, whichever is larger. The print names any
#'     monitored quantity on which the chains disagree or hold too few effective
#'     draws to be compared, or that they agree on every one. \code{ESS} is
#'     the effective sample size of the pooled draws, the total over all chains
#'     (\code{fit$rhat$ess} counts effective draws per split chain instead); for a
#'     coefficient monitored per period it is the fewest over the periods. A
#'     one-chain fit has none of these columns: R-hat compares chains.}
#' }
#'
#' @param object an object of class "ame", typically the result of fitting an
#'        AME model using the \code{ame} function
#' @param ... additional parameters (currently not used)
#' @return A list of class "summary.ame" containing:
#'   \item{call}{The original function call}
#'   \item{beta}{Matrix of regression coefficient estimates and statistics}
#'   \item{variance}{Matrix of variance component estimates; every row is
#'     reported (a single period carries no event-rate rule)}
#'   \item{ab_var_unidentified}{\code{TRUE} when variance rows are \code{NA}}
#'   \item{ab_coef_reason}{the reason the intercept is withheld; \code{NA}
#'     for a single network, where no rule withholds it}
#'   \item{prior_supplied}{\code{TRUE} when the fit's \code{prior} carried
#'     \code{Sab0}, \code{eta0} or \code{etaab}; the print method names the
#'     prior}
#' @author Cassy Dorff, Shahryar Minhas, Tosin Salau
#' @seealso \code{\link{ame}}, \code{\link{print.summary.ame}}
#' @method summary ame
#' @export
summary.ame <- function(object, ...) {
	.lame_require_draws(object, "summary")
	fit <- object

	# regression coefficient summaries
	beta_mean <- apply(fit$BETA, 2, mean)
	beta_sd <- apply(fit$BETA, 2, sd)
	beta_z <- ifelse(beta_sd > 0, beta_mean / beta_sd, NA_real_)
	beta_p <- 2 * (1 - pnorm(abs(beta_z)))

	# 95% quantile interval, computed as in confint() and tidy() so the three agree
	a <- (1 - 0.95) / 2
	beta_lower <- apply(fit$BETA, 2, quantile, probs = a)
	beta_upper <- apply(fit$BETA, 2, quantile, probs = 1 - a)

	# coefficient names, falling back to colnames(fit$BETA) (bipartite fits) and then beta0..betan
	if (!is.null(fit$X_names)) {
		beta_names <- fit$X_names
	} else if (!is.null(dimnames(fit[["X"]])[[3]])) {
		beta_names <- dimnames(fit[["X"]])[[3]]
	} else if (!is.null(colnames(fit$BETA))) {
		beta_names <- colnames(fit$BETA)
	} else {
		beta_names <- paste0("beta", 0:(ncol(fit$BETA) - 1))
	}

	beta_table <- cbind(
		Estimate = beta_mean,
		StdError = beta_sd,
		z_value = beta_z,
		p_value = beta_p,
		CI_lower = beta_lower,
		CI_upper = beta_upper
	)

	# variance component summaries
	vc_mean <- apply(fit$VC, 2, mean)
	vc_sd <- apply(fit$VC, 2, sd)

	vc_table <- cbind(
		Estimate = vc_mean,
		StdError = vc_sd
	)

	if (length(beta_names) == nrow(beta_table)) {
		rownames(beta_table) <- beta_names
	}

	display_call <- tryCatch({
		format_ame_call(fit)
	}, error = function(e) {
		fit$call
	})

	# multi-chain diagnostics (R-hat, threshold, ESS) when the fit carries them
	diag_block <- .lame_summary_diag(fit)
	beta_table <- .lame_summary_chain_cols(beta_table, fit)
	vc_table <- .lame_summary_chain_cols(vc_table, fit)

	# a sparse panel reports its variances as not estimated (the draws stay in
	# fit$VC) unless the effects prior was supplied
	ab_reason <- .lame_ab_var_unident_reason(fit)
	ab_data_reason <- .lame_ab_data_reason(fit)
	ab_prior_supplied <- isTRUE(fit$prior_supplied)
	ab_unident <- !is.na(ab_reason)
	if (ab_unident) {
		hide <- intersect(rownames(vc_table), .lame_ab_var_hidden_rows(ab_reason))
		if (length(hide)) vc_table[hide, ] <- NA_real_
	}
	# the intercept and row-covariate coefficients go with the sender effects;
	# an effects prior does not identify the level of a row
	coef_hide <- .lame_ab_coef_hidden_rows(.lame_ab_coef_reason(fit), rownames(beta_table))
	if (length(coef_hide)) beta_table[coef_hide, ] <- NA_real_

	# `coefficients` aliases `beta`, as in summary(lm())$coefficients
	sum_obj <- list(
		call = display_call,
		beta = beta_table,
		coefficients = beta_table,
		variance = vc_table,
		ab_var_unidentified = ab_unident,
		ab_var_unidentified_reason = ab_reason,
		ab_data_reason = ab_data_reason,
		prior_supplied = ab_prior_supplied,
		ab_prior_text = if (ab_prior_supplied) .lame_ab_prior_text(fit) else NULL,
		events_per_actor_period = fit$events_per_actor_period,
		events_per_actor = fit$events_per_actor,
		ab_coef_reason = .lame_ab_coef_reason(fit),
		R = fit$R,
		dynamic_ab = fit$dynamic_ab,
		symmetric = isTRUE(fit$symmetric),
		mode = fit$mode %||% "unipartite",
		family = fit$family,
		dcor = fit$dcor,
		dynamic_uv = isTRUE(fit$dynamic_uv),
		dynamic_ab = isTRUE(fit$dynamic_ab),
		diagnostics = diag_block,
		unsettled_line = .lame_chain_unsettled_line(fit$auto_extend),
		dropped_line = .lame_dropped_line(fit$dropped_actors),
		latent_strength = .lame_dim_strength(fit),
		rank_text = .lame_rank_text(fit)
	)

	class(sum_obj) <- "summary.ame"
	return(sum_obj)
}

#' Print method for summary.ame objects
#'
#' Prints a formatted summary of an AME model fit
#'
#' @param x a summary.ame object
#' @param digits number of digits to display (default: 3)
#' @param ... additional arguments (not used)
#' @return the summary.ame object invisibly
#' @method print summary.ame
#' @export
print.summary.ame <- function(x, digits = 3, ...) {
	.lame_cli_stdout({
		cli::cli_h1("AME model summary")
		cli::cli_h3("Call")
		# a formatted call is one string; anything else prints as R would show it
		call_lines <- if (is.character(x$call)) x$call else utils::capture.output(print(x$call))
		cli::cli_verbatim(call_lines)

		cli::cli_h3("Regression coefficients")
		if (nrow(x$beta) > 0L) {
			coef_table <- x$beta
			coef_table <- round(coef_table, digits)
			stars <- symnum(
				x$beta[, "p_value"],
				corr = FALSE,
				na = FALSE,
				cutpoints = c(0, 0.001, 0.01, 0.05, 0.1, 1),
				symbols = c("***", "**", "*", ".", " ")
			)
			coef_table <- cbind(coef_table, " " = stars)
			cli::cli_verbatim(utils::capture.output(print(coef_table, quote = FALSE, right = TRUE)))
			cli::cli_verbatim(
				"---",
				"Signif. codes: 0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1"
			)
			cli::cli_bullets(c(
				"i" = "Stars are a visual hint from the posterior mean / SD only; for inference use the credible intervals."
			))
		} else cli::cli_bullets(c(" " = .lame_no_coef_text))

		cli::cli_h3("Variance components")
		vc_print <- .lame_vc_print(x)
		var_table <- round(vc_print$table, digits)
		cli::cli_verbatim(utils::capture.output(print(var_table, quote = FALSE, right = TRUE)))
		cli::cli_bullets(c(" " = vc_print$legend))
		.lame_print_latent_lines(x)
		# why va and cab are not estimated, or the prior they are reported under
		for (st_ in .lame_ab_statements(x)) cli::cli_alert_info("{st_}", wrap = TRUE)
		if (!is.null(x$dropped_line)) cli::cli_alert_info("{x$dropped_line}", wrap = TRUE)
		if (!is.null(x$unsettled_line)) cli::cli_alert_warning("{x$unsettled_line}", wrap = TRUE)
		.lame_print_gate_verdict(x$diagnostics)
	})
	invisible(x)
}

# rows of the variance table that a summary prints, and their legend: the rows the model does not
# have are left out (see .lame_vc_absent). the summary object keeps every row
.lame_vc_print <- function(x) {
	tab <- x$variance
	rn <- rownames(tab)
	bip <- identical(x$mode, "bipartite")
	drop <- .lame_vc_absent(x)
	words <- if (isTRUE(x$symmetric)) {
		c(va = "nodal variance", ve = "residual variance")
	} else if (bip) {
		c(va = "row variance", vb = "column variance", ve = "residual variance")
	} else {
		c(
			va = "sender variance",
			cab = "sender-receiver covariance",
			vb = "receiver variance",
			rho = "dyadic correlation",
			ve = "residual variance"
		)
	}
	keep <- !rn %in% drop
	shown <- intersect(rn[keep], names(words))
	list(
		table = tab[keep, , drop = FALSE],
		legend = paste(paste(shown, "=", words[shown]), collapse = ", ")
	)
}

# Rhat, Threshold and ESS columns of a summary table: the R-hat and threshold of the between-chain
# gate (fit$rhat) for a monitored quantity, a quantity monitored per period showing its period with the
# largest R-hat, and the total effective draws over the chains (fit$diagnostics$ess)
.lame_summary_chain_cols <- function(tab, fit) {
	dg <- fit$diagnostics
	rn <- rownames(tab)
	if (is.null(rn)) return(tab)
	if (is.null(dg) || (is.null(dg$rhat) && is.null(dg$ess))) return(tab)
	gate <- fit$rhat
	idx <- rep(NA_integer_, length(rn))
	if (is.data.frame(gate) && nrow(gate) > 0L) for (r in seq_along(rn)) {
		i <- match(rn[r], gate$parameter)
		if (is.na(i)) {
			per <- which(startsWith(gate$parameter, paste0(rn[r], "[")))
			if (length(per)) i <- per[if (all(is.na(gate$rhat[per]))) 1L else which.max(gate$rhat[per])]
		}
		idx[r] <- i
	}
	if (!is.null(dg$rhat) || any(!is.na(idx))) {
		rh <- if (is.null(dg$rhat)) rep(NA_real_, length(rn)) else unname(dg$rhat[rn])
		rh[!is.na(idx)] <- gate$rhat[idx[!is.na(idx)]]
		tab <- cbind(tab, Rhat = rh)
		if (is.data.frame(gate) && !is.null(gate$threshold)) tab <- cbind(tab, Threshold = gate$threshold[idx])
	}
	if (!is.null(dg$ess)) {
		# total effective draws over the chains; a coefficient monitored per period shows its fewest
		ess <- unname(dg$ess[rn])
		for (r in which(is.na(ess))) {
			per <- dg$ess[startsWith(names(dg$ess), paste0(rn[r], "["))]
			if (length(per) && any(is.finite(per))) ess[r] <- min(per, na.rm = TRUE)
		}
		tab <- cbind(tab, ESS = ess)
	}
	tab
}

# the line a summary prints in place of the coefficient table of a fit without coefficients
.lame_no_coef_text <- "None: the model has no intercept and no covariates."

# the chain block of a summary: chains, largest R-hat, smallest ESS and the gate's verdict
.lame_summary_diag <- function(fit) {
	dg <- fit$diagnostics
	if (is.null(dg) || (is.null(dg$rhat) && is.null(dg$ess))) return(NULL)
	gate <- fit$rhat
	has_gate <- is.data.frame(gate) && nrow(gate) > 0L && !is.null(gate$threshold)
	rhat_all <- c(dg$rhat, if (has_gate) stats::setNames(gate$rhat, gate$parameter))
	bad <- if (has_gate) .lame_gate_flagged(gate) else gate[0, , drop = FALSE]
	short <- if (has_gate) .lame_gate_short(bad) else logical(0)
	list(
		n_chains = dg$n_chains %||% NA_integer_,
		max_rhat = if (length(rhat_all) > 0L && any(!is.na(rhat_all))) max(rhat_all, na.rm = TRUE) else NA_real_,
		min_ess = if (length(dg$ess) > 0L && any(!is.na(dg$ess))) min(dg$ess, na.rm = TRUE) else NA_real_,
		gate = has_gate,
		too_few = if (has_gate) bad$parameter[short] else character(0),
		above = if (has_gate) .lame_gate_text(bad[!short, , drop = FALSE]) else character(0)
	)
}

# the gate's verdict under the tables of a printed summary
.lame_print_gate_verdict <- function(d) {
	if (!isTRUE(d$gate)) return(invisible())
	cli::cli_bullets(c(
		"i" = "Threshold is the R-hat the between-chain gate held each monitored quantity to: 1.05, or the R-hat that settled chains with the same effective draws reach by chance, if larger."
	))
	if (length(d$above)) cli::cli_alert_warning("The chains disagree on {d$above}.", wrap = TRUE)
	if (length(d$too_few)) cli::cli_alert_warning(
		"The chains hold too few effective draws to be compared on {.val {d$too_few}}.",
		wrap = TRUE
	)
	if (!length(d$above) && !length(d$too_few)) cli::cli_alert_success(
		"The chains agree on every monitored quantity (R-hat at most its threshold, with enough effective draws to compare)."
	)
	invisible()
}
