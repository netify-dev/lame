# broom-style tidy() and glance() methods and a long-format prediction-draws helper

#' Tidy method for fitted `ame` / `lame` objects
#'
#' Returns a data frame with one row per estimated coefficient,
#' compatible with the \pkg{broom} idiom. For \code{dynamic_beta} fits
#' (3-D \code{BETA}), returns one row per coefficient \emph{per period}
#' with a \code{period} column. Standard errors are posterior standard
#' deviations; \code{statistic} is \code{estimate / std.error}.
#'
#' \strong{Note on \code{p.value}.} This column is included for
#' \pkg{broom} compatibility; it is a posterior summary, not a classical test:
#' the two-sided Normal tail probability of the posterior mean over the marginal
#' posterior standard deviation, matching \code{summary(fit)}. The
#' \code{conf.low} / \code{conf.high} columns are the credible interval. The
#' posterior probability of the sign is available directly from \code{x$BETA},
#' for example \code{mean(sign(BETA) == sign(mean(BETA)))}.
#'
#' Loaded as an S3 method against \code{generics::tidy} when the
#' \pkg{generics} package is available; works as
#' \code{tidy(fit)} either way once \pkg{broom} is loaded.
#'
#' @param x A fitted \code{ame} / \code{lame} object.
#' @param conf.int Logical; include 95\% credible interval columns
#'   (\code{conf.low}, \code{conf.high}). Default \code{TRUE}.
#' @param conf.level Confidence level for the interval. Default
#'   \code{0.95}.
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#'
#' @return Data frame with columns \code{term}, \code{estimate},
#'   \code{std.error}, \code{statistic}, \code{p.value},
#'   \code{conf.low}, \code{conf.high}, and (for dynamic_beta fits)
#'   \code{period}.
#'
#' @examples
#' \donttest{
#' data(YX_bin_list)
#' # chains = 1 keeps the example short; the default runs two chains and compares them
#' fit <- lame(lapply(YX_bin_list$Y, function(y) 1 * (y > 0)), YX_bin_list$X, family = "binary", R = 0,
#'             nscan = 100, burn = 20, odens = 5, verbose = FALSE, chains = 1)
#' tidy(fit)
#' }
#'
#' @export
#' @exportS3Method generics::tidy
tidy.ame <- function(x, conf.int = TRUE, conf.level = 0.95, ...) {
	.lame_refuse_dots(list(...), "tidy")
	# argument checks (R/check_args.R)
	.chk_flag(conf.int)
	.chk_prob(conf.level, lower_open = TRUE, upper_open = TRUE)
	.lame_require_draws(x, "tidy")
	alpha <- (1 - conf.level) / 2
	probs <- c(alpha, 1 - alpha)

	B <- x$BETA
	if (is.null(B)) {
		.lame_abort("Fit has no {.code $BETA} to tidy.")
	}
	# no coefficients: an empty table
	if (dim(B)[2L] == 0L) {
		out <- data.frame(
			term = character(0),
			estimate = numeric(0),
			std.error = numeric(0),
			statistic = numeric(0),
			p.value = numeric(0),
			conf.low = numeric(0),
			conf.high = numeric(0),
			stringsAsFactors = FALSE
		)
		if (length(dim(B)) == 3L) out$period <- character(0)
		# the same columns and class as a table with rows
		if (!isTRUE(conf.int)) {
			out$conf.low <- NULL; out$conf.high <- NULL
		}
		if (.lame_has_pkg("tibble")) out <- tibble::as_tibble(out)
		return(out)
	}

	if (length(dim(B)) == 3L) {
		# dynamic_beta: [n_iter, p, t]
		coef_nms <- dimnames(B)[[2]] %||% paste0("v", seq_len(dim(B)[2]))
		per_nms <- dimnames(B)[[3]] %||% paste0("t", seq_len(dim(B)[3]))
		out_list <- list()
		for (t_idx in seq_along(per_nms)) {
			slice <- B[, , t_idx, drop = FALSE]
			slice <- matrix(slice, nrow = dim(slice)[1L], ncol = dim(slice)[2L])
			est <- colMeans(slice)
			se <- apply(slice, 2L, stats::sd)
			ci <- apply(slice, 2L, stats::quantile, probs = probs, na.rm = TRUE)
			out_list[[t_idx]] <- data.frame(
				term = coef_nms,
				period = per_nms[t_idx],
				estimate = est,
				std.error = se,
				statistic = est / pmax(se, .Machine$double.eps),
				p.value = 2 * (1 - stats::pnorm(abs(est / pmax(se, .Machine$double.eps)))),
				conf.low = ci[1L, ],
				conf.high = ci[2L, ],
				stringsAsFactors = FALSE
			)
		}
		out <- do.call(rbind, out_list)
		rownames(out) <- NULL
	} else {
		coef_nms <- colnames(B) %||% paste0("v", seq_len(ncol(B)))
		est <- colMeans(B)
		se <- apply(B, 2L, stats::sd)
		ci <- apply(B, 2L, stats::quantile, probs = probs, na.rm = TRUE)
		stat <- est / pmax(se, .Machine$double.eps)
		out <- data.frame(
			term = coef_nms,
			estimate = est,
			std.error = se,
			statistic = stat,
			p.value = 2 * (1 - stats::pnorm(abs(stat))),
			conf.low = ci[1L, ],
			conf.high = ci[2L, ],
			stringsAsFactors = FALSE
		)
		rownames(out) <- NULL
	}
	# a sparse panel leaves the intercept unfixed: withhold it
	coef_hide <- .lame_coef_withheld(x, unique(out$term))
	if (length(coef_hide)) {
		num_cols <- intersect(
			c(
				"estimate", "std.error", "statistic", "p.value",
				"conf.low", "conf.high"
			),
			names(out)
		)
		out[out$term %in% coef_hide, num_cols] <- NA_real_
	}

	if (!isTRUE(conf.int)) {
		out$conf.low <- NULL; out$conf.high <- NULL
	}
	# a tibble when tibble is installed
	if (.lame_has_pkg("tibble")) {
		out <- tibble::as_tibble(out)
	}
	out
}

#' @rdname tidy.ame
#' @export
#' @exportS3Method generics::tidy
tidy.lame <- function(x, conf.int = TRUE, conf.level = 0.95, ...) {
	# argument checks (R/check_args.R)
	.chk_flag(conf.int)
	.chk_prob(conf.level, lower_open = TRUE, upper_open = TRUE)
	.lame_require_draws(x, "tidy")
	tidy.ame(x, conf.int = conf.int, conf.level = conf.level, ...)
}

# fallback generic so `tidy(fit)` works without broom or generics; NAMESPACE
# registers the methods with generics::tidy when generics loads

#' S3 generic for `tidy`
#'
#' Light-weight fallback generic so that calls of the form
#' \code{tidy(fit)} dispatch through R's S3 system even when the
#' \pkg{broom} or \pkg{generics} packages are not loaded. When either
#' is loaded, its generic resolves first; this generic only fires for
#' bare-namespace use.
#'
#' @param x An object to tidy.
#' @param ... Passed to the relevant method.
#' @return A data frame; method-specific schema.
#' @examples
#' set.seed(1)
#' n <- 12
#' Y <- matrix(rnorm(n * n), n, n); diag(Y) <- NA
#' # chains = 1 keeps the example short; the default runs two chains and compares them
#' fit <- ame(Y, R = 1, nscan = 20, burn = 5, odens = 1, verbose = FALSE, chains = 1)
#' tidy(fit)
#' @export
tidy <- function(x, ...) UseMethod("tidy")

# posterior-mean sender and receiver effects of period t: the period's column under dynamic_ab, else
# APM and BPM; a symmetric fit stores no BPM and its receiver effects are its sender effects
.lame_ab_period <- function(object, t) {
	a_t <- if (!is.null(object$a_dynamic)) object$a_dynamic[, t] else object$APM
	b_t <- if (!is.null(object$b_dynamic)) object$b_dynamic[, t] else object$BPM
	if (is.null(b_t) && isTRUE(object$symmetric)) b_t <- a_t
	list(a = a_t, b = b_t)
}

# glance: one-row model summary for broom and modelsummary

#' Glance method for fitted `ame` / `lame` objects
#'
#' One-row data frame summarising model-level statistics, in the
#' \pkg{broom} idiom. Used by \code{modelsummary::modelsummary()} and
#' similar tabling tools to populate the lower goodness-of-fit panel of
#' a regression table.
#'
#' @param x A fitted \code{ame} / \code{lame} object.
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#'
#' @return A one-row data frame with columns:
#' \itemize{
#'   \item \code{nobs} -- number of observed dyads, as \code{nobs()} counts them.
#'   \item \code{n_actors} -- number of distinct actors; for bipartite
#'     fits this is the row-actor count (a 12 x 9 fit reports 12).
#'   \item \code{n_row_actors}, \code{n_col_actors} -- row and column
#'     actor counts for bipartite fits (\code{NA} for unipartite).
#'   \item \code{n_periods} -- number of time periods (1 for \code{ame}).
#'   \item \code{n_stored} -- number of stored MCMC draws.
#'   \item \code{family} -- outcome family, such as \code{"normal"} or
#'     \code{"binary"}.
#'   \item \code{mode} -- \code{"unipartite"} or \code{"bipartite"}.
#'   \item \code{R} -- latent-space dimension (or max of \code{R_row},
#'     \code{R_col} for bipartite).
#'   \item \code{dynamic_uv}, \code{dynamic_ab}, \code{dynamic_beta} --
#'     logicals; whether each component is time-varying.
#'   \item \code{elpd_loo} -- leave-one-out expected log predictive
#'     density. Populated only when a \code{loo} object has been cached
#'     on the fit: fit with \code{save_log_lik = TRUE}, then attach it
#'     via \code{fit$loo <- loo(fit)}. NA otherwise (calling
#'     \code{loo(fit)} alone does not modify the fit object).
#'     \code{loo(fit)} needs scores that factor over cells: a symmetric
#'     or two-mode fit, or a directed fit with \code{dcor = FALSE}; it
#'     refuses a directed fit with dyadic correlation (the default), class
#'     \code{lame_loo_factorization_unsupported} (see \code{\link{loo.ame}}).
#' }
#' @examples
#' \donttest{
#' data(YX_bin_list)
#' # chains = 1 keeps the example short; the default runs two chains and compares them
#' fit <- lame(lapply(YX_bin_list$Y, function(y) 1 * (y > 0)), YX_bin_list$X, family = "binary", R = 0,
#'             nscan = 100, burn = 20, odens = 5, verbose = FALSE, chains = 1)
#' glance(fit)
#' }
#' @export
#' @exportS3Method generics::glance
glance.ame <- function(x, ...) {
	.lame_refuse_dots(list(...), "glance")
	.lame_require_draws(x, "glance")
	# exact lookup, since `$Y` partial-matches `$YPM`
	Y <- x[["Y", exact = TRUE]] %||% x$YPM
	# one count of observations everywhere: that of nobs()
	nobs <- if (is.null(x[["Y", exact = TRUE]]) && is.null(x$Y_obs) &&
			!identical(x$likelihood_unit, "unordered_dyad_period")) NA_integer_ else stats::nobs(x)

	is_bip <- identical(x$mode, "bipartite")
	nA_bip <- if (is_bip) length(x$APM %||% x$row_names %||% integer(0)) else NA_integer_
	nB_bip <- if (is_bip) length(x$BPM %||% x$col_names %||% integer(0)) else NA_integer_
	# for bipartite fits n_actors is the row count; n_col_actors holds the columns
	n_act <- if (is_bip) {
		as.integer(nA_bip)
	} else {
		length(x$APM %||% x$BPM %||% integer(0))
	}

	n_periods <- if (is.list(Y)) length(Y) else
	if (length(dim(Y)) == 3L) dim(Y)[3] else 1L
	n_stored <- if (is.matrix(x$BETA)) nrow(x$BETA) else
	if (length(dim(x$BETA)) == 3L) dim(x$BETA)[1L] else NA_integer_

	# elpd_loo only when a loo result is cached on the fit, else NA
	elpd <- NA_real_
	if (!is.null(x$loo) && inherits(x$loo, "loo")) {
		est <- x$loo$estimates
		if (is.matrix(est) && "elpd_loo" %in% rownames(est)) {
			elpd <- as.numeric(est["elpd_loo", "Estimate"])
		}
	}

	# an amen fit carries no $family or $R: take the rank from U, family stays NA
	is_legacy <- is.null(x[["family", exact = TRUE]]) &&
		is.null(x[["R", exact = TRUE]])
	R_used <- if (is_bip) {
		max(c(x$R_row %||% 0L, x$R_col %||% 0L, x$R %||% 0L))
	} else if (is_legacy) {
		if (is.matrix(x$U)) ncol(x$U) else 0L
	} else {
		x$R %||% 0L
	}

	# dynamic flags from the fit, else inferred from the shapes of U, the
	# additive effects and BETA
	dyn_uv_flag <- if (!is.null(x$dynamic_uv)) isTRUE(x$dynamic_uv) else
		(!is.null(x$U) && length(dim(x$U)) == 3L)
	dyn_ab_flag <- if (!is.null(x$dynamic_ab)) isTRUE(x$dynamic_ab) else
		(!is.null(x$a_dynamic) || !is.null(x$b_dynamic) ||
				(!is.null(x$APS) && length(dim(x$APS)) == 3L) ||
				(!is.null(x$BPS) && length(dim(x$BPS)) == 3L))
	dyn_beta_flag <- if (!is.null(x$dynamic_beta)) isTRUE(x$dynamic_beta) else
		(!is.null(x$BETA) && length(dim(x$BETA)) == 3L)

	out <- data.frame(
		nobs = as.integer(nobs),
		n_actors = as.integer(n_act),
		n_row_actors = as.integer(nA_bip),
		n_col_actors = as.integer(nB_bip),
		n_periods = as.integer(n_periods),
		n_stored = as.integer(n_stored),
		family = x$family %||% NA_character_,
		mode = if (is_bip) "bipartite" else "unipartite",
		R = as.integer(R_used),
		dynamic_uv = dyn_uv_flag,
		dynamic_ab = dyn_ab_flag,
		dynamic_beta = dyn_beta_flag,
		elpd_loo = elpd,
		stringsAsFactors = FALSE
	)
	if (.lame_has_pkg("tibble")) {
		out <- tibble::as_tibble(out)
	}
	out
}

#' @rdname glance.ame
#' @export
#' @exportS3Method generics::glance
glance.lame <- function(x, ...) glance.ame(x, ...)

# fallback generic so `glance(fit)` works without broom or generics
#' S3 generic for `glance`
#'
#' Light-weight fallback so \code{glance(fit)} dispatches through S3
#' even when \pkg{broom} or \pkg{generics} is not loaded.
#'
#' @param x An object to glance at.
#' @param ... Passed to the method.
#' @return A one-row data frame.
#' @examples
#' set.seed(1)
#' n <- 12
#' Y <- matrix(rnorm(n * n), n, n); diag(Y) <- NA
#' # chains = 1 keeps the example short; the default runs two chains and compares them
#' fit <- ame(Y, R = 1, nscan = 20, burn = 5, odens = 1, verbose = FALSE, chains = 1)
#' glance(fit)
#' @export
glance <- function(x, ...) UseMethod("glance")


#' Tidy method for fitted `ame_als` / `lame_als` objects
#'
#' Returns a data frame with one row per regression coefficient,
#' compatible with the \pkg{broom} idiom, so that ALS fits compose with
#' \pkg{modelsummary} / \pkg{kableExtra} pipelines next to MCMC fits.
#' Standard errors come from the bootstrap object attached to
#' \code{x$bootstrap} when present (preferred, fully propagated), and
#' otherwise from \code{\link{vcov.ame_als}}, the Laplace covariance of the
#' empirical-Bayes fit.
#' \code{statistic} is \code{estimate / std.error};
#' \code{p.value} is the Normal-approximation two-sided tail
#' \eqn{2(1 - \Phi(|z|))} from the bootstrap or Laplace standard error. It is
#' a Wald-style summary of the empirical-Bayes fit, not a posterior probability.
#'
#' One row is returned for every regression coefficient of \code{coef(fit)}:
#' the intercept, the dyadic covariates and the node covariates. Additive
#' (\code{a}, \code{b}) and multiplicative (\code{U}, \code{V}) parameters are
#' not included; their posterior standard deviations are \code{fit$a_sd},
#' \code{fit$b_sd}, \code{fit$U_sd} and \code{fit$V_sd}.
#'
#' @param x A fitted \code{ame_als} / \code{lame_als} object.
#' @param conf.int Logical; include \code{conf.low} / \code{conf.high}
#'   columns. Default \code{TRUE}.
#' @param conf.level Confidence level. Default \code{0.95}.
#' @param ... \code{ci_type} of a fit with a bootstrap (passed to its
#'   \code{confint()}); any other argument is refused (class
#'   \code{lame_unused_argument}).
#' @return Data frame with columns \code{term}, \code{estimate},
#'   \code{std.error}, \code{statistic}, \code{p.value},
#'   \code{conf.low}, \code{conf.high}, plus a \code{se_source} column
#'   recording \code{"bootstrap"} or \code{"laplace"} (the Laplace covariance,
#'   which covers every coefficient, node-covariate coefficients included).
#'   A fit whose \code{coef()} is a coefficient by period matrix gives one row
#'   per coefficient and period, with a \code{period} column after \code{term},
#'   as \code{\link{tidy.lame}} does for a sampler fit.
#' @examples
#' \donttest{
#' data(YX_nrm)
#' # the first 40 actors keep the example short
#' keep <- 1:40
#' fit <- ame_als(Y = YX_nrm$Y[keep, keep], Xdyad = YX_nrm$X[keep, keep, 2:3],
#'                family = "normal", R = 1, verbose = FALSE)
#' tidy(fit)
#' }
#' @export
#' @exportS3Method generics::tidy
tidy.ame_als <- function(x, conf.int = TRUE, conf.level = 0.95, ...) {
	.lame_refuse_dots(list(...), "tidy", if (!is.null(x$bootstrap)) "ci_type")
	# argument checks (R/check_args.R)
	.chk_flag(conf.int)
	.chk_prob(conf.level, lower_open = TRUE, upper_open = TRUE)
	# regression coefficients only, with bootstrap summaries when available,
	# else the Laplace covariance
	# a fit with coefficient paths reports one row per coefficient and period, as the sampler's tidy()
	coefs <- .ae_coef_flat(x)
	if (!is.null(x$bootstrap)) {
		coef_nms <- names(coefs)
		boot_coefs <- x$bootstrap$coefs
		# the coefficient columns of the bootstrap replicates
		nms <- intersect(coef_nms, colnames(boot_coefs))
		if (length(nms) == 0L) {
			nms <- coef_nms
		}
		# point estimates are the fit's coefficients, not the bootstrap mean
		est <- coefs[nms]
		if (!is.null(boot_coefs) && all(nms %in% colnames(boot_coefs))) {
			# the standard errors and intervals of the bootstrap object, as confint() and summary() of
			# it give them: replicate end points, and for a coefficient the bootstrap gives no interval
			# the analytic ones of the fit (.ae_boot_source_of() names those)
			bt <- x$bootstrap
			se <- stats::setNames(unname(bt$se[match(nms, bt$param_names %||% colnames(boot_coefs))]), nms)
			.ae_boot_check_level(bt$n_valid, conf.level, "conf.level")
			ci <- stats::confint(bt, level = conf.level, which = "beta")
			ci <- ci[match(nms, rownames(ci)), , drop = FALSE]
			rownames(ci) <- nms
			se_source <- .ae_boot_source_of(bt, nms)
		} else {
			# standard errors from the confint() half-width
			ci_all <- suppressMessages(stats::confint(x, level = conf.level, ...))
			ci <- ci_all[intersect(rownames(ci_all), nms), , drop = FALSE]
			nms <- rownames(ci)
			est <- coefs[nms]
			a <- (1 - conf.level) / 2
			z <- stats::qnorm(1 - a)
			se <- (ci[, 2L] - ci[, 1L]) / (2 * z)
			se_source <- "bootstrap"
		}
	} else {
		V <- suppressMessages(stats::vcov(x, ...))
		# terms outside the covariance (node covariates) get NA uncertainty
		nms <- names(coefs)
		est <- coefs
		se <- stats::setNames(rep(NA_real_, length(nms)), nms)
		se[rownames(V)] <- sqrt(diag(V))
		ci <- .ae_wald_interval(est, se, conf.level)
		rownames(ci) <- nms
		se_source <- "laplace"
	}
	out <- .tidy_coef_frame(nms, est, se, ci[, 1L], ci[, 2L], se_source)
	cells <- stats::coef(x)
	if (is.matrix(cells)) {
		# term and period apart, as the sampler's tidy() gives them
		key <- outer(rownames(cells), colnames(cells), function(a, b) paste0(a, "[", b, "]"))
		at <- match(nms, key)
		out$term <- rep(rownames(cells), ncol(cells))[at]
		out <- cbind(out[1L], period = rep(colnames(cells), each = nrow(cells))[at], out[-1L], stringsAsFactors = FALSE)
	}
	.tidy_finish(out, conf.int)
}

#' @rdname tidy.ame_als
#' @export
#' @exportS3Method generics::tidy
tidy.lame_als <- function(x, conf.int = TRUE, conf.level = 0.95, ...) {
	# argument checks (R/check_args.R)
	.chk_flag(conf.int)
	.chk_prob(conf.level, lower_open = TRUE, upper_open = TRUE)
	tidy.ame_als(x, conf.int = conf.int, conf.level = conf.level, ...)
}

#' Glance method for fitted `ame_als` / `lame_als` objects
#'
#' One-row data frame summarising an ALS fit, compatible with
#' \pkg{broom} / \pkg{modelsummary}. Reports observation count, actor
#' count, latent dimension, family, mode, ALS convergence flag, and
#' iteration count.
#'
#' @param x A fitted \code{ame_als} / \code{lame_als} object.
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#' @return One-row data frame with columns \code{nobs},
#'   \code{n_actors}, \code{n_row_actors} and \code{n_col_actors} (the two
#'   actor sets of a two-mode network, \code{NA} otherwise), \code{n_periods},
#'   \code{family}, \code{mode}, \code{R}, \code{non_normal_method},
#'   \code{converged}, \code{iterations}, \code{se_source}.
#' @examples
#' \donttest{
#' data(YX_nrm)
#' # the first 40 actors keep the example short
#' keep <- 1:40
#' fit <- ame_als(Y = YX_nrm$Y[keep, keep], Xdyad = YX_nrm$X[keep, keep, 2:3],
#'                family = "normal", R = 1, verbose = FALSE)
#' glance(fit)
#' }
#' @export
#' @exportS3Method generics::glance
glance.ame_als <- function(x, ...) {
	.lame_refuse_dots(list(...), "glance")
	Y <- x$Y
	# one definition of the number of observations on every route (nobs.ame_als)
	nobs <- as.integer(stats::nobs(x))

	is_bip <- identical(x$mode, "bipartite")
	a_len <- length(x$a %||% x$a_row %||% integer(0))
	b_len <- length(x$b %||% x$b_col %||% integer(0))
	# for bipartite fits n_actors is the row count, as in glance.ame
	n_act <- if (is_bip) as.integer(a_len) else as.integer(max(a_len, b_len))
	nA_bip <- if (is_bip) as.integer(a_len) else NA_integer_
	nB_bip <- if (is_bip) as.integer(b_len) else NA_integer_

	n_periods <- if (isTRUE(x$longitudinal)) {
		if (is.list(Y)) length(Y) else
		if (length(dim(Y)) == 3L) dim(Y)[3] else 1L
	} else 1L

	se_src <- if (!is.null(x$bootstrap)) {
		"bootstrap"
	} else if (!is.null(x$eb$vcov)) {
		"laplace"
	} else {
		"none"
	}
	nnm <- x$non_normal_method %||% NA_character_
	out <- data.frame(
		nobs = as.integer(nobs),
		n_actors = n_act,
		n_row_actors = nA_bip,
		n_col_actors = nB_bip,
		n_periods = as.integer(n_periods),
		family = x$family %||% NA_character_,
		mode = if (is_bip) "bipartite" else "unipartite",
		R = as.integer(x$R %||% 0L),
		non_normal_method = nnm,
		converged = isTRUE(x$converged),
		iterations = as.integer(x$iterations %||% NA_integer_),
		se_source = se_src,
		stringsAsFactors = FALSE
	)
	if (.lame_has_pkg("tibble")) {
		out <- tibble::as_tibble(out)
	}
	out
}

#' @rdname glance.ame_als
#' @export
#' @exportS3Method generics::glance
glance.lame_als <- function(x, ...) glance.ame_als(x, ...)


# where the standard error of each coefficient `nms` of a bootstrap comes from: "bootstrap", or
# "laplace" for one the bootstrap gives no interval and the fit's analytic error fills (x$se_source)
.ae_boot_source_of <- function(x, nms) {
	src <- rep("bootstrap", length(nms))
	filled <- x$se_source
	if (!is.null(filled)) src[nms %in% filled$parameter[filled$kind == "coefficient"]] <- "laplace"
	src
}

#' @rdname tidy.boot_ame
#' @return \code{glance()}: a one-row data frame with the bootstrap's type,
#'   the family, and the replicates run, used and dropped.
#' @export
#' @exportS3Method generics::glance
glance.boot_ame <- function(x, ...) {
	.lame_refuse_dots(list(...), "glance")
	data.frame(
		type = x$type %||% NA_character_,
		family = x$family %||% NA_character_,
		replicates = x$n_total %||% NA_integer_,
		valid = x$n_valid %||% NA_integer_,
		dropped = x$n_failed %||% 0L,
		stringsAsFactors = FALSE
	)
}

#' Tidy method for a standalone bootstrap object (`boot_ame`)
#'
#' `ame_als_bootstrap()` returns an object of class \code{"boot_ame"}
#' (not \code{"ame_als"}); this tidy method exposes the bootstrap
#' estimates as a broom-style data frame so the standalone object
#' composes with \pkg{modelsummary} the same way an embedded
#' \code{ame_als(..., bootstrap = N)} fit does.
#'
#' @param x A \code{boot_ame} object.
#' @param conf.int Logical; include \code{conf.low} / \code{conf.high}
#'   columns. Default \code{TRUE}.
#' @param conf.level Confidence level. Default \code{0.95}.
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#' @return Data frame with columns \code{term, estimate, std.error,
#'   statistic, p.value, conf.low, conf.high, se_source}.
#' @export
#' @exportS3Method generics::tidy
tidy.boot_ame <- function(x, conf.int = TRUE, conf.level = 0.95, ...) {
	.lame_refuse_dots(list(...), "tidy")
	# argument checks (R/check_args.R)
	.chk_flag(conf.int)
	.chk_prob(conf.level, lower_open = TRUE, upper_open = TRUE)
	nms <- x$param_names %||% colnames(x$coefs)
	est <- x$point_est
	se <- x$se
	# the intervals of confint(): the replicate end points, and for a coefficient the bootstrap gives
	# no interval the analytic one of the fit, which x$se holds too (x$se_source names those)
	.ae_boot_check_level(x$n_valid, conf.level, "conf.level")
	ci <- stats::confint(x, level = conf.level, which = "beta")
	ci <- ci[match(nms, rownames(ci)), , drop = FALSE]
	ci_lo <- ci[, 1L]; ci_hi <- ci[, 2L]
	src <- .ae_boot_source_of(x, nms)
	out <- .tidy_coef_frame(nms, est, se, ci_lo, ci_hi, src)
	.tidy_finish(out, conf.int)
}

# coefficient table of the fast-route tidy() methods: estimate, standard error, z statistic and its
# two-sided p value, the interval ends and where the standard error came from
.tidy_coef_frame <- function(nms, est, se, lo, hi, src) {
	stat <- est / pmax(se, .Machine$double.eps)
	data.frame(
		term = nms,
		estimate = unname(est),
		std.error = unname(se),
		statistic = unname(stat),
		p.value = 2 * (1 - stats::pnorm(abs(unname(stat)))),
		conf.low = unname(lo),
		conf.high = unname(hi),
		se_source = src,
		stringsAsFactors = FALSE
	)
}

# the interval columns left out when not asked for, a tibble when the package is there
.tidy_finish <- function(out, conf.int) {
	if (!isTRUE(conf.int)) {
		out$conf.low <- NULL; out$conf.high <- NULL
	}
	if (.lame_has_pkg("tibble")) {
		out <- tibble::as_tibble(out)
	}
	out
}
