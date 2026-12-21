#' @importFrom stats nobs logLik formula
NULL

#' Number of observed dyads in an AME / LAME fit
#'
#' The number of observations the likelihood uses: the observed cells of
#' \code{Y}, summed over the periods of a longitudinal fit, less the diagonal
#' of a one-mode network and less any cell left unobserved by a missing
#' covariate. In a symmetric network an undirected dyad counts once. This is
#' the number \code{glance()} reports and the number of columns of
#' \code{read_log_lik()}. Useful as a denominator for sample-size reporting
#' and as the basis for AIC/BIC \emph{if} you also have a log-likelihood
#' (which \code{ame()} / \code{lame()} do not directly expose; see
#' \code{\link{logLik.ame}}).
#'
#' @param object an \code{ame} or \code{lame} fit.
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#' @return Integer: number of observed dyads in \code{Y}.
#' @method nobs ame
#' @export
nobs.ame <- function(object, ...) {
	.lame_refuse_dots(list(...), "nobs")
	if (identical(object$likelihood_unit, "unordered_dyad_period")) return(as.integer(object$observed_dyads))
	Y <- object[["Y", exact = TRUE]]
	if (is.null(Y)) Y <- object$Y_obs
	if (is.null(Y)) {
		.lame_abort("Cannot compute {.fn nobs}: {.field Y} not stored on the fit.")
	}
	.lame_observed_dyads(object, Y)
}

# observed dyads the likelihood uses: finite cells off a one-mode diagonal whose covariates are
# all observed, an undirected dyad once
.lame_observed_dyads <- function(object, Y) {
	periods <- if (is.list(Y)) Y else if (length(dim(Y)) == 3L)
		lapply(seq_len(dim(Y)[3L]), function(t) matrix(Y[, , t], dim(Y)[1L], dim(Y)[2L], dimnames = dimnames(Y)[1:2])) else
		list(Y)
	design <- object[["Xlist", exact = TRUE]] %||% object[["X", exact = TRUE]]
	bip <- identical(object$mode, "bipartite")
	sym <- isTRUE(object$symmetric) && !bip
	total <- 0L
	for (t in seq_along(periods)) {
		y <- periods[[t]]
		ok <- is.finite(y)
		if (!bip && nrow(ok) == ncol(ok)) diag(ok) <- FALSE
		X <- if (is.list(design)) design[[min(t, length(design))]] else design
		if (!is.null(X) && length(dim(X)) == 3L) {
			x_ok <- apply(is.finite(X), c(1L, 2L), all)
			rn <- rownames(y); cn <- colnames(y)
			if (!is.null(rn) && !is.null(cn) && all(rn %in% rownames(x_ok)) && all(cn %in% colnames(x_ok))) {
				ok <- ok & x_ok[rn, cn, drop = FALSE]
			} else if (identical(dim(x_ok), dim(ok))) {
				ok <- ok & x_ok
			}
		}
		if (sym && nrow(ok) == ncol(ok)) ok <- (ok | t(ok)) & upper.tri(ok)
		total <- total + sum(ok)
	}
	as.integer(total)
}

#' @rdname nobs.ame
#' @method nobs lame
#' @export
nobs.lame <- nobs.ame

#' Log-likelihood is not directly exposed for ame() / lame() fits
#'
#' \code{ame()} and \code{lame()} produce a posterior sample, not a maximum-
#' likelihood point, so \code{logLik()} (and the AIC / BIC generics that
#' dispatch through it) error out informatively rather than return a
#' misleading number.
#'
#' For Bayesian model comparison fit with \code{save_log_lik = TRUE}, which
#' stores the pointwise log-likelihood of every stored draw, and call
#' \code{\link{loo.ame}} (\code{loo(fit)}) or \code{waic(fit)}; or use the
#' posterior-predictive checks of \code{\link{gof}} / \code{\link{gof_plot}}.
#'
#' @param object an \code{ame} or \code{lame} fit.
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#' @return Never returns; raises an error.
#' @method logLik ame
#' @export
logLik.ame <- function(object, ...) {
	.lame_refuse_dots(list(...), "logLik")
	.lame_abort(c(
		"A point log-likelihood is not stored on an {.fn ame} / {.fn lame} fit.",
		"i" = "These are Bayesian MCMC fits, so {.fn AIC} / {.fn BIC} dispatch through {.fn logLik} would be misleading.",
		"i" = "For model comparison call {.code loo(fit)} or {.code waic(fit)} on fits made with {.code save_log_lik = TRUE}, or use {.fn gof} / {.fn gof_plot} (posterior predictive checks)."
	))
}

#' @rdname logLik.ame
#' @method logLik lame
#' @export
logLik.lame <- logLik.ame

#' formula() is not defined for an ame() / lame() fit
#'
#' \code{ame()} and \code{lame()} use named arguments (\code{Xrow}, \code{Xcol},
#' \code{Xdyad}, \code{symmetric}, etc.) rather than a formula interface. The
#' \code{summary()} output renders a pseudo-formula for diagnostic display, but
#' it is not a valid R formula and cannot be passed back to a fitting function.
#'
#' @param x an \code{ame} or \code{lame} fit.
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#' @return Never returns; raises an error.
#' @method formula ame
#' @export
formula.ame <- function(x, ...) {
	.lame_refuse_dots(list(...), "formula")
	.lame_abort(c(
		"{.fn ame} / {.fn lame} do not use a formula interface.",
		"i" = "Covariates are passed via {.arg Xrow}, {.arg Xcol}, and {.arg Xdyad}.",
		"i" = "The {.field Call} line printed by {.fn summary} is a diagnostic, not a re-usable formula."
	))
}

#' @rdname formula.ame
#' @method formula lame
#' @export
formula.lame <- formula.ame
