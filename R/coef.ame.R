# coefficient and period names of a 3-d BETA [iter x p x t]: its dimnames, each missing one
# replaced on its own by p_prefix1, p_prefix2, ... or t1, t2, ...
.lame_beta_dim_names <- function(B, p_prefix = "v") {
	dn <- dimnames(B)
	list(
		p = dn[[2L]] %||% paste0(p_prefix, seq_len(dim(B)[2])),
		t = dn[[3L]] %||% paste0("t", seq_len(dim(B)[3]))
	)
}

# names of the flattened coefficient paths, period-outer and coefficient-inner: "p[t]"
.lame_beta_wide_names <- function(nms_p, nms_t) {
	as.vector(outer(nms_p, nms_t, function(p, t) paste0(p, "[", t, "]")))
}

# a 3-d BETA [iter x p x t] flattened to an iter x (p*t) matrix, columns period-outer
.lame_beta_wide <- function(B, dimnames = NULL) {
	matrix(B, nrow = dim(B)[1], ncol = dim(B)[2] * dim(B)[3], dimnames = dimnames)
}

#' Extract model coefficients from AME model
#'
#' Returns posterior means of regression coefficients from a fitted AME or
#' LAME model.
#'
#' For a static fit (the default, and any model with \code{dynamic_beta = FALSE}),
#' coefficients are returned as a named numeric vector computed as
#' \code{colMeans(fit$BETA)}.
#'
#' For a dynamic fit (\code{lame(..., dynamic_beta = ...)} where some
#' coefficient is time-varying), \code{fit$BETA} is a 3-dimensional array
#' \code{[n_stored, p, T]} and \code{coef.lame} returns a \code{[p, T]}
#' matrix of per-period posterior means. Rownames are the coefficient names;
#' colnames are the period labels (from \code{names(Y)} or \code{t1, t2, ...}).
#' Static coefficients in a dynamic fit are constant across the columns.
#' A coefficient whose path is AR(1) reverts to its own long-run mean; its
#' posterior mean is in \code{fit$mu_beta}, its draws in \code{fit$MU_BETA},
#' and \code{confint(fit, parm = "mu_beta")} gives its intervals.
#'
#' For binary models, these are on the probit (latent) scale. Use
#' \code{\link{predict.ame}} with \code{type = "response"} to get predicted
#' probabilities.
#'
#' \strong{What \code{coef()} does not return.} The multiplicative latent
#' positions \eqn{U}, \eqn{V} are not part of the coefficient vector;
#' they live on \code{fit$U} and \code{fit$V} (or as 3-D arrays
#' \code{[n, R, T]} when \code{dynamic_uv} is on). The additive
#' sender / receiver effects \eqn{a, b} are on \code{fit$APM} and
#' \code{fit$BPM}. For a tidy frame of latent positions use
#' \code{\link{latent_positions}}; for sender / receiver lollipops use
#' \code{\link{ab_plot}}.
#'
#' @param object Fitted AME model (class \code{"ame"} or \code{"lame"}).
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#'
#' @return Named numeric vector (static fit) or \code{p x T} matrix
#'   (\code{dynamic_beta} fit) of posterior mean coefficients. A coefficient
#'   the fit withholds (the intercept of a sparse binary panel, see
#'   \code{\link{summary.lame}}) is \code{NA} here as in \code{summary()},
#'   \code{confint()} and \code{tidy()}; its draws stay in \code{fit$BETA}.
#'
#' @seealso \code{\link{vcov.ame}} for the posterior covariance matrix,
#'   \code{\link{confint.ame}} for credible intervals,
#'   \code{\link{summary.ame}} for a full summary table
#'
#' @method coef ame
#' @export
coef.ame <- function(object, ...) {
	.lame_refuse_dots(list(...), "coef")
	.lame_require_draws(object, "coef")
	if (is.null(object$BETA)) {
		return(numeric(0))
	}
	# dynamic_beta draws are [iter x p x t]; return the p x t matrix of posterior means
	if (length(dim(object$BETA)) == 3L) {
		if (dim(object$BETA)[1] == 0L) return(numeric(0))
		out <- apply(object$BETA, c(2, 3), mean)
		dn <- dimnames(object$BETA)
		if (!is.null(dn)) {
			rownames(out) <- dn[[2]]
			colnames(out) <- dn[[3]]
		}
		# a coefficient the fit withholds is NA, as in summary() and confint()
		out[rownames(out) %in% .lame_coef_withheld(object, rownames(out)), ] <- NA_real_
		return(out)
	}
	if (nrow(object$BETA) == 0L) return(numeric(0))
	out <- colMeans(object$BETA)
	nms <- colnames(object$BETA)
	if (!is.null(nms)) names(out) <- nms
	# a coefficient the fit withholds is NA, as in summary() and confint() (its draws stay in fit$BETA)
	out[names(out) %in% .lame_coef_withheld(object, names(out))] <- NA_real_
	out
}

#' @rdname coef.ame
#' @method coef lame
#' @export
coef.lame <- function(object, ...) {
	.lame_require_draws(object, "coef")
	coef.ame(object, ...)
}

#' Posterior covariance of AME model coefficients
#'
#' Returns the posterior covariance matrix of regression coefficients.
#'
#' @param object fitted AME model (class "ame")
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#'
#' @return p x p covariance matrix of posterior BETA draws; the row and
#'   column of a coefficient that \code{summary()} withholds are \code{NA}
#'   (its draws stay in \code{object$BETA}). A fit with one stored draw
#'   gives a matrix of \code{NA} with the same names.
#'
#' @method vcov ame
#' @export
vcov.ame <- function(object, ...) {
	.lame_refuse_dots(list(...), "vcov")
	.lame_require_draws(object, "vcov")
	if (is.null(object$BETA)) {
		return(matrix(NA, 0, 0))
	}
	# flatten dynamic_beta draws to [iter x (p*t)] for a (p*t) x (p*t) covariance
	if (length(dim(object$BETA)) == 3L) {
		B <- object$BETA
		nms <- .lame_beta_dim_names(B)
		nms_p <- nms$p
		nms_t <- nms$t
		wide_names <- .lame_beta_wide_names(nms_p, nms_t)
		wide <- .lame_beta_wide(B)
		# one stored draw has no covariance: NA, with the same names as with more draws
		out <- if (nrow(wide) < 2L) matrix(NA_real_, ncol(wide), ncol(wide)) else cov(wide)
		dimnames(out) <- list(wide_names, wide_names)
		# a coefficient the fit withholds is NA in every period, row and column
		hide <- rep(nms_p %in% .lame_coef_withheld(object, nms_p), times = length(nms_t))
		out[hide, ] <- NA_real_
		out[, hide] <- NA_real_
		return(out)
	}
	p <- ncol(object$BETA)
	# one stored draw has no covariance: NA, with the same names as with more draws
	out <- if (nrow(object$BETA) < 2L) matrix(NA_real_, p, p) else cov(object$BETA)
	nms <- colnames(object$BETA)
	if (!is.null(nms)) {
		rownames(out) <- colnames(out) <- nms
		# a coefficient the fit withholds is NA, row and column, as in summary() (its draws stay in fit$BETA)
		hide <- nms %in% .lame_coef_withheld(object, nms)
		out[hide, ] <- NA_real_
		out[, hide] <- NA_real_
	}
	out
}

#' @rdname vcov.ame
#' @method vcov lame
#' @export
vcov.lame <- function(object, ...) {
	.lame_require_draws(object, "vcov")
	vcov.ame(object, ...)
}

#' Bayesian credible intervals for AME model parameters
#'
#' Returns posterior \strong{equal-tailed quantile-based} credible intervals
#' (not highest-posterior-density, HPD). Built directly from
#' \code{quantile(object$BETA, c(alpha/2, 1-alpha/2))} and
#' \code{quantile(object$VC, ...)}. These are Bayesian credible intervals, not
#' frequentist confidence intervals.
#'
#' @param object fitted AME / LAME model.
#' @param parm character vector of parameter names, or numeric indices
#'   (positions among the regression coefficients; a position the fit does not
#'   have is refused, class \code{lame_confint_parm}). When
#'   \code{parm} is character, both BETA names (e.g. \code{"intercept"},
#'   \code{"x1_dyad"}; on a fit with coefficient paths a name selects that
#'   coefficient in every period, \code{"x1_dyad[t2]"} one period) and
#'   variance-component names (\code{"va"}, \code{"vb"},
#'   \code{"cab"}, \code{"rho"}, \code{"ve"}) are accepted; on a unipartite
#'   binary panel carrying fewer than one event per actor-period
#'   the
#'   \code{"va"}, \code{"vb"} and \code{"cab"} intervals are \code{NA},
#'   because the panel carries too few events per actor-period to estimate
#'   those variances (the draws stay in \code{object$VC}), unless the effects
#'   prior was supplied, when they are the intervals under that prior. \code{NULL}
#'   (default) returns intervals for the regression coefficients only, the
#'   parameters \code{coef()} reports; name variance components in
#'   \code{parm} to include them. In a \code{dynamic_beta} fit with AR(1)
#'   coefficient paths, \code{"mu_beta"} selects the long-run mean of every
#'   such path and \code{"mu_beta[x1_dyad]"} that of one coefficient.
#'   Numeric indices select coefficient rows.
#' @param level credible level (default 0.95).
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#'
#' @return Matrix with one row per parameter and two columns
#'   (e.g. \code{"2.5\%"}, \code{"97.5\%"}).
#'
#' @section Note on interval type:
#' These are equal-tailed quantile intervals, not HPD. For an HPD interval use
#' e.g. \code{coda::HPDinterval} on the columns of \code{object$BETA} and
#' \code{object$VC} directly.
#'
#' @method confint ame
#' @export
confint.ame <- function(object, parm = NULL, level = 0.95, ...) {
	.lame_refuse_dots(list(...), "confint")
	# argument checks (R/check_args.R)
	.chk_select(parm)
	.chk_prob(level, lower_open = TRUE, upper_open = TRUE)
	.lame_require_draws(object, "confint")
	if (length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1) {
		.lame_abort("{.arg level} must be a single number in (0, 1).")
	}
	alpha <- (1 - level) / 2
	probs <- c(alpha, 1 - alpha)
	pct <- paste0(round(probs * 100, 1), "%")

	# rows run time-outer, coef-inner, matching vcov.ame() and as_draws.ame(); a fit with no
	# coefficient has no coefficient row, and its variance components are still read from parm
	if (is.null(object$BETA) || (length(dim(object$BETA)) >= 2L && any(dim(object$BETA)[1:2] == 0L))) {
		beta_ci <- matrix(numeric(0), 0L, 2L, dimnames = list(NULL, pct))
	} else if (length(dim(object$BETA)) == 3L) {
		B <- object$BETA
		nms <- .lame_beta_dim_names(B)
		nms_p <- nms$p
		nms_t <- nms$t
		ci_list <- list()
		for (t_ in seq_len(dim(B)[3])) {
			for (k in seq_len(dim(B)[2])) {
				q <- quantile(B[, k, t_], probs = probs, na.rm = TRUE)
				ci_list[[paste0(nms_p[k], "[", nms_t[t_], "]")]] <- q
			}
		}
		beta_ci <- do.call(rbind, ci_list)
		colnames(beta_ci) <- pct
	} else {
		beta_ci <- t(apply(object$BETA, 2, quantile, probs = probs, na.rm = TRUE))
		colnames(beta_ci) <- pct
	}
	# a sparse panel leaves the intercept unfixed: no interval for it
	coef_base <- sub("\\[.*$", "", rownames(beta_ci))
	coef_hide <- .lame_coef_withheld(object, unique(coef_base))
	if (length(coef_hide)) beta_ci[coef_base %in% coef_hide, ] <- NA_real_

	if (!is.null(parm)) {
		vc_ci <- if (!is.null(object$VC) && ncol(object$VC) > 0) {
			m <- t(apply(object$VC, 2, quantile, probs = probs, na.rm = TRUE))
			colnames(m) <- pct
			# too few events per actor leaves the effect
			# variances to the prior: no interval unless that prior was supplied
			ab_reason <- .lame_ab_var_unident_reason(object)
			if (!is.na(ab_reason)) {
				hide <- intersect(rownames(m), .lame_ab_var_hidden_rows(ab_reason))
				if (length(hide)) m[hide, ] <- NA_real_
			}
			m
		} else {
			matrix(numeric(0), 0, 2, dimnames = list(NULL, pct))
		}
		# long-run means of the ar1 coefficient paths, as mu_beta[coefficient]
		mu_ci <- if (is.matrix(object$MU_BETA) && ncol(object$MU_BETA) > 0L) {
			m <- t(apply(object$MU_BETA, 2, quantile, probs = probs, na.rm = TRUE))
			colnames(m) <- pct
			rownames(m) <- paste0("mu_beta[", colnames(object$MU_BETA), "]")
			m
		} else matrix(numeric(0), 0, 2, dimnames = list(NULL, pct))
		all_ci <- rbind(beta_ci, vc_ci, mu_ci)
		if (is.character(parm)) {
			if ("mu_beta" %in% parm) parm <- unique(c(setdiff(parm, "mu_beta"), rownames(mu_ci)))
			# a coefficient of a 3-d BETA named alone selects its rows in every period
			if (length(dim(object$BETA)) == 3L) {
				parm <- unlist(lapply(parm, function(nm) {
					if (nm %in% rownames(all_ci) || !(nm %in% coef_base)) nm else rownames(beta_ci)[coef_base == nm]
				}), use.names = FALSE)
			}
			bad <- setdiff(parm, rownames(all_ci))
			if (length(bad) > 0L) {
				.lame_abort(c(
					"Unknown parameter name{?s} in {.arg parm}: {.val {bad}}.",
					"i" = "Available: {.val {rownames(all_ci)}}."
				), class = "lame_bad_argument")
			}
			return(all_ci[parm, , drop = FALSE])
		} else if (is.numeric(parm)) {
			# positional indexing applies to beta rows only
			bad <- parm[is.na(parm) | parm < 1 | parm > nrow(beta_ci) | parm != round(parm)]
			if (length(bad) > 0L) {
				.lame_abort(c(
					"{.arg parm} = {.val {bad}} is not the position of a coefficient: this fit has {nrow(beta_ci)} coefficient{?s}.",
					"i" = if (nrow(beta_ci) > 0L) "Use positions 1 to {nrow(beta_ci)}, or names: {.val {rownames(all_ci)}}." else "Ask for the variance components by name: {.val {rownames(all_ci)}}."
				), class = "lame_confint_parm", call = NULL)
			}
			return(beta_ci[parm, , drop = FALSE])
		}
	}

	beta_ci
}

#' @rdname confint.ame
#' @method confint lame
#' @export
confint.lame <- function(object, parm = NULL, level = 0.95, ...) {
	# argument checks (R/check_args.R)
	.chk_select(parm)
	.chk_prob(level, lower_open = TRUE, upper_open = TRUE)
	.lame_require_draws(object, "confint")
	confint.ame(object, parm = parm, level = level, ...)
}
