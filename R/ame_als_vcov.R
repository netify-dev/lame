# covariance of the coefficients of an ALS fit: the Laplace covariance, or that of an
# attached bootstrap

#' Covariance of the coefficients of a fast AME fit
#'
#' @description
#' Returns the covariance matrix of every regression coefficient of an
#' \code{\link{ame_als}} or \code{\link{lame_als}} fit: the intercept, the
#' dyadic coefficients and the node-covariate coefficients.
#'
#' @details
#' Every fit the fast route returns is an empirical-Bayes fit (see
#' \code{\link{ame_als}}), and
#' its covariance is the Laplace covariance: the inverse of the penalised
#' Fisher information of all the parameters (the coefficients, the actor
#' effects, the node-covariate coefficients and the latent factors) at the
#' final weights (for a normal fit the exact information of the Gaussian cell,
#' whose Laplace approximation is exact for the coefficients and the effects).
#' It propagates the uncertainty of the actor effects and the factors, and
#' adds that of the estimated hyperparameters that \code{fit$eb$vcov_includes}
#' names: the scale of the factor prior (a fit with latent factors), the
#' variance components of a binary fit (the covariance of the actor effects
#' and, when it is estimated, the dyadic correlation) and the noise variance
#' \code{ve} of a count fit (see \strong{Standard errors} in
#' \code{\link{ame_als}}); the other hyperparameters are held at their
#' estimates. A dynamic fit (\code{\link{lame}} with \code{method = "als"})
#' adds the scale of the prior of its static factors and the \code{ve} of a
#' count panel. \code{print()} and \code{summary()} say which. The covariance
#' conditional on the factors is
#' \code{fit$eb$vcov_cond}. A fit an earlier release made with a setting
#' this release no longer has stops with an error of class
#' \code{lame_als_removed_setting}; refit it with \code{\link{ame_als}} or
#' \code{\link{lame_als}}.
#'
#' A bootstrap attached to the fit (\code{bootstrap = N}) takes precedence: its
#' covariance is that of the replicates, and a coefficient the bootstrap gives
#' no standard error for (see \code{\link{ame_als_bootstrap}}) keeps its
#' analytic variance, with zero covariance with the others
#' (\code{fit$bootstrap$se_source} names it).
#'
#' @param object an \code{ame_als} fit.
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#' @return A covariance matrix with matching row/column names, covering every
#'   coefficient of \code{coef()}. When \code{coef()} is a coefficient by period
#'   matrix (a fit whose intercept or coefficients move by period), it covers
#'   every coefficient in every period, named \code{name[period]}, periods
#'   outer and coefficients inner, as for a sampler fit.
#' @method vcov ame_als
#' @seealso \code{\link{ame_als_bootstrap}} for bootstrap uncertainty.
#' @export
vcov.ame_als <- function(object, ...) {
	.lame_refuse_dots(list(...), "vcov")
	# an attached bootstrap supplies the covariance, so vcov(), summary() and confint()
	# agree on one fit (cov() of the replicates reproduces $bootstrap$se)
	boot_coefs <- object$bootstrap[["coefs", exact = TRUE]]
	if (is.matrix(boot_coefs)) {
		# failed replicates are NA rows, dropped as the se and interval code drops them
		boot_coefs <- boot_coefs[stats::complete.cases(boot_coefs), , drop = FALSE]
	}
	if (is.matrix(boot_coefs) && nrow(boot_coefs) > 1L) {
		# a parameter the bootstrap returns no standard error for takes its analytic covariance
		return(vcov.boot_ame(object$bootstrap))
	}
	# empirical-Bayes fit: the Laplace covariance of the penalised Hessian
	.ae_fit_estimator(object)
	if (!is.null(.ae_coef_cells(object))) return(.ae_vcov_cells(object))
	object$eb$vcov
}

# the coefficient x period cells of a fit whose coef() is a matrix (a coefficient path), as one vector
# in the samplers' order (periods outer, coefficients inner) named name[period]; NULL for a fit whose
# coef() is a vector
.ae_coef_cells <- function(object) {
	cf <- stats::coef(object)
	if (!is.matrix(cf)) return(NULL)
	stats::setNames(
		as.vector(cf),
		as.vector(outer(rownames(cf), colnames(cf), function(a, b) paste0(a, "[", b, "]")))
	)
}

# the coefficients vcov(), confint() and tidy() report: the cells of a path, else coef()
.ae_coef_flat <- function(object) .ae_coef_cells(object) %||% object$coefficients

# Laplace covariance of the cells of a coefficient path: the covariance of the path states each cell
# reads (fit$eb$path_index into fit$eb$vcov_path), each cell rescaled to the standard error of the
# path table (fit$eb$se_path, which carries the intercept's centring terms), so vcov(), confint() and
# the path table of summary() agree; a withheld cell is NA
.ae_vcov_cells <- function(object) {
	cells <- .ae_coef_cells(object)
	cf <- stats::coef(object)
	idx <- object$eb$path_index
	W <- object$eb$vcov_path
	se <- object$eb$se_path
	if (!is.matrix(idx) || !is.matrix(W) || !is.matrix(se)) {
		.lame_abort(c(
			"This fit does not carry the covariance of its coefficient paths.",
			"i" = "Refit the model with the current version of {.fn lame}."
		), class = "lame_als_removed_setting")
	}
	k <- as.vector(idx[rownames(cf), colnames(cf), drop = FALSE])
	V <- W[k, k, drop = FALSE]
	s0 <- sqrt(pmax(diag(V), 0))
	s1 <- as.vector(se[rownames(cf), colnames(cf), drop = FALSE])
	d <- s1 / s0
	ok <- is.finite(d) & s0 > 0
	dd <- ifelse(ok, d, 0)
	V <- V * outer(dd, dd)
	fill <- !ok & is.finite(s1)
	if (any(fill)) diag(V)[fill] <- s1[fill]^2
	gone <- !is.finite(s1) | !is.finite(cells)
	V[gone, ] <- NA_real_
	V[, gone] <- NA_real_
	dimnames(V) <- list(names(cells), names(cells))
	V
}

# Wald intervals est -/+ z se at confidence `level`: a two-column matrix with the bounds named as
# percentages, as confint() names them
.ae_wald_interval <- function(est, se, level) {
	a <- (1 - level) / 2
	z <- stats::qnorm(c(a, 1 - a))
	ci <- cbind(est + z[1] * se, est + z[2] * se)
	colnames(ci) <- paste0(format(100 * c(a, 1 - a), trim = TRUE), "%")
	ci
}

#' Confidence intervals for a fast AME fit
#'
#' @description
#' Wald confidence intervals for every regression coefficient of an
#' \code{\link{ame_als}} fit, from its covariance (\code{\link{vcov.ame_als}}).
#'
#' @details
#' The intervals use the Laplace covariance of the empirical-Bayes fit, which
#' propagates the uncertainty of the actor effects, the latent factors and the
#' estimated hyperparameters that \code{fit$eb$vcov_includes} names (see
#' \code{\link{vcov.ame_als}}), and covers the node-covariate coefficients too. A fit carrying a bootstrap
#' returns the bootstrap intervals of its coefficients instead
#' (\code{confint(fit$bootstrap, which = "beta")}, see \code{\link{confint.boot_ame}}),
#' with analytic Wald intervals for the coefficients the bootstrap gives none;
#' the intervals of the variance components, effects and positions are
#' \code{confint(fit$bootstrap, which = ...)}.
#'
#' @param object an \code{ame_als} fit.
#' @param parm character vector of parameter names, or integer indices; if
#'   \code{NULL} (default) all available coefficients are returned.
#' @param level confidence level (default 0.95).
#' @param ... \code{which}, the channel of a fit with a bootstrap
#'   (\code{"beta"}, the default, \code{"vc"}, \code{"a"}, \code{"b"},
#'   \code{"U"}, \code{"V"}, \code{"L"} or \code{"all"}, see
#'   \code{\link{confint.boot_ame}});
#'   and, with a bootstrap, its \code{ci_type}; any other argument is refused
#'   (class \code{lame_unused_argument}). A \code{parm} naming a
#'   variance component or effect of a fit with a bootstrap returns its
#'   bootstrap interval.
#' @return A matrix with one row per coefficient (per coefficient and period,
#'   named \code{name[period]}, for a fit whose \code{coef()} is a coefficient
#'   by period matrix) and lower/upper bound columns.
#'   A fit without a bootstrap refuses \code{which} other than \code{"beta"}
#'   (class \code{"lame_confint_which"}) and an unknown \code{parm} (class
#'   \code{"lame_confint_parm"}, naming \code{which = "vc"} for a variance
#'   component).
#' @method confint ame_als
#' @seealso \code{\link{ame_als_bootstrap}} for bootstrap intervals on all
#'   parameters.
#' @importFrom stats vcov
#' @export
confint.ame_als <- function(object, parm = NULL, level = 0.95, ...) {
	# argument checks (R/check_args.R)
	.chk_select(parm)
	.chk_prob(level, lower_open = TRUE, upper_open = TRUE)
	if (length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1) {
		.lame_abort("{.arg level} must be a single number in (0, 1).", class = "lame_confint_level")
	}
	# `which` chooses the channel of a bootstrap (confint.boot_ame); the coefficients by default
	dots <- list(...)
	# `ci_type` is an argument of the bootstrap's confint(); any other is refused
	.lame_refuse_dots(dots, "confint", c("which", if (!is.null(object$bootstrap)) "ci_type"))
	which <- if (is.null(dots[["which"]])) "beta" else dots[["which"]]
	dots[["which"]] <- NULL
	vc_names <- names(object$VC)
	# no interval for a variance component the model does not have (.lame_vc_absent): a bootstrap made
	# by an earlier build may still hold its replicates
	no_rho <- function(ci) ci[!rownames(ci) %in% .lame_vc_absent(object), , drop = FALSE]
	if (!is.null(object$bootstrap)) {
		ci <- no_rho(do.call(stats::confint, c(list(object$bootstrap, level = level, which = which), dots)))
		if (is.null(parm)) return(ci)
		if (is.character(parm) && !all(parm %in% rownames(ci))) {
			# a name of another channel (a variance component, an effect) is found among all of them
			all_ci <- no_rho(do.call(stats::confint, c(list(object$bootstrap, level = level, which = "all"), dots)))
			if (all(parm %in% rownames(all_ci))) return(all_ci[parm, , drop = FALSE])
			bad <- setdiff(parm, rownames(all_ci))
			.lame_abort(c(
				"Unknown parameter name in {.arg parm}: {.val {bad}}.",
				"i" = "Available: {.val {rownames(all_ci)}}."
			), class = "lame_confint_parm")
		}
		if (is.numeric(parm) && (any(parm < 1) || any(parm > nrow(ci)))) {
			.lame_abort("{.arg parm} index is out of range (1:{nrow(ci)}).", class = "lame_confint_parm")
		}
		return(ci[parm, , drop = FALSE])
	}
	if (!identical(which, "beta")) {
		.lame_abort(c(
			"{.code which = \"{which}\"} needs a bootstrap: this fit has Wald intervals for its coefficients only.",
			"i" = "Fit with {.code bootstrap = 200} (or call {.fn ame_als_bootstrap}) for intervals of the variance components, effects and positions; {.fn summary} gives the standard errors of the variance components."
		), class = "lame_confint_which")
	}
	V <- do.call(stats::vcov, c(list(object), dots))
	est <- .ae_coef_flat(object)[rownames(V)]
	se <- sqrt(diag(V))
	ci <- .ae_wald_interval(est, se, level)
	rownames(ci) <- rownames(V)
	if (!is.null(parm)) {
		if (is.character(parm)) {
			bad <- setdiff(parm, rownames(ci))
			if (length(bad)) {
				vc_bad <- intersect(bad, vc_names)
				.lame_abort(c(
					"Unknown parameter name in {.arg parm}: {.val {bad}}.",
					"i" = "Available: {.val {rownames(ci)}}.",
					"i" = if (length(vc_bad)) "{.val {vc_bad}} {?is a variance component/are variance components}: their intervals are {.code confint(fit, which = \"vc\")} on a fit with a bootstrap ({.arg bootstrap} of {.fn ame_als}); {.fn summary} gives their standard errors."
				), class = "lame_confint_parm")
			}
		} else if (is.numeric(parm) &&
				(any(parm < 1) || any(parm > nrow(ci)))) {
			.lame_abort("{.arg parm} index is out of range (1:{nrow(ci)}).", class = "lame_confint_parm")
		}
		ci <- ci[parm, , drop = FALSE]
	}
	ci
}

# the order in which the samplers report the coefficients of the same call: intercept, node covariates
# (sender then receiver, or the undirected node terms), dyadic covariates. a two-mode fit is assembled
# in the samplers' order already (intercept, dyadic, row, column); a one-mode fast fit is assembled
# intercept, dyadic, node, so its reported fields are put in the samplers' order (.ae_report_order)
.ae_sampler_coef_names <- function(object) {
	cn <- names(object$coefficients)
	if (identical(object$mode, "bipartite") || length(cn) < 3L) return(cn)
	icpt <- intersect("intercept", cn)
	des <- c(icpt, names(object$beta) %||% object$x_names)
	pd <- dim(object[["X"]])[3L]
	if (!setequal(des, cn) || length(des) != length(cn) || length(pd) != 1L || !is.finite(pd)) return(cn)
	dyad <- des[length(icpt) + seq_len(min(as.integer(pd), length(des) - length(icpt)))]
	# the node covariates of a fast fit already stand row before column (R/design_array.R)
	.design_coef_order(length(icpt) > 0L, setdiff(des, c(icpt, dyad)), character(0), dyad)
}

# a one-mode fast fit as it is returned: its coefficients, their covariances and standard errors, its
# point coefficients (BETA) and its multistart record in the samplers' order (.ae_sampler_coef_names);
# every field is read by name, so the reorder is idempotent. the coefficient paths (coef_path) keep the
# order of the design, which the fitted values are formed in, and coef() returns them in this order
.ae_report_order <- function(fit) {
	if (!is.list(fit) || is.null(names(fit$coefficients))) return(fit)
	ord <- .ae_sampler_coef_names(fit)
	if (identical(ord, names(fit$coefficients))) return(fit)
	vec <- function(x) if (is.numeric(x) && !is.matrix(x) && setequal(names(x), ord) && length(x) == length(ord)) x[ord] else x
	sq <- function(x) if (is.matrix(x) && setequal(rownames(x), ord) && setequal(colnames(x), ord) && nrow(x) == length(ord)) x[ord, ord, drop = FALSE] else x
	cols <- function(x) if (is.matrix(x) && setequal(colnames(x), ord) && ncol(x) == length(ord)) x[, ord, drop = FALSE] else x
	beta3 <- function(B) {
		if (is.matrix(B)) return(cols(B))
		if (length(dim(B)) == 3L && setequal(dimnames(B)[[2L]], ord) && dim(B)[2L] == length(ord)) return(B[, ord, , drop = FALSE])
		B
	}
	fit$coefficients <- fit$coefficients[ord]
	if (is.list(fit$eb)) {
		for (k in c("se", "vcov", "vcov_cond")) if (!is.null(fit$eb[[k]])) fit$eb[[k]] <- sq(vec(fit$eb[[k]]))
		if (is.list(fit$eb$population)) fit$eb$population$vcov <- sq(fit$eb$population$vcov)
		# the stored views the internal computations switch between (.ae_report_set, .ae_product_restore,
		# .lde_intercept_restore) keep the same order
		for (v in c("state", "report")) {
			if (is.list(fit$eb$report_fold[[v]]) && !is.null(fit$eb$report_fold[[v]]$coefficients)) {
				fit$eb$report_fold[[v]]$coefficients <- vec(fit$eb$report_fold[[v]]$coefficients)
			}
		}
		dr <- fit$eb$retirement$dropped$report
		if (is.list(dr) && !is.null(dr$coefficients)) fit$eb$retirement$dropped$report$coefficients <- vec(dr$coefficients)
		m <- fit$eb$intercept_withheld$means
		if (is.list(m)) {
			if (!is.null(m$top$coefficients)) m$top$coefficients <- vec(m$top$coefficients)
			if (!is.null(m$top$BETA)) m$top$BETA <- beta3(m$top$BETA)
			for (k in intersect(c("se", "vcov", "vcov_cond"), names(m$eb))) m$eb[[k]] <- sq(vec(m$eb[[k]]))
			fit$eb$intercept_withheld$means <- m
		}
	}
	if (!is.null(fit[["BETA", exact = TRUE]])) fit$BETA <- beta3(fit$BETA)
	if (!is.null(fit$multistart_coefficients)) fit$multistart_coefficients <- cols(fit$multistart_coefficients)
	if (is.list(fit$multistart_alternative) && !is.null(fit$multistart_alternative$coefficients)) {
		for (k in c("coefficients", "se_difference")) {
			if (!is.null(fit$multistart_alternative[[k]])) fit$multistart_alternative[[k]] <- vec(fit$multistart_alternative[[k]])
		}
	}
	fit
}

