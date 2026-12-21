# family-specific predictive scores on held-out cells

#' Held-out predictive evaluation for an ame / lame fit
#'
#' Computes family-appropriate held-out predictive scores given a fit
#' and a logical mask of cells to score. The function does not split the
#' data for you: it expects you to have either (a) refit on a training
#' subset and now want to score the held-out cells of the same matrix,
#' or (b) have predicted probabilities you want scored. Both AUROC and
#' PR-AUC are reported when applicable, alongside Brier and mean log
#' density.
#'
#' \strong{Workflow.} The typical pattern is: mask a random sample of
#' dyads to \code{NA} in \code{Y}, refit (\code{lame()} handles \code{NA}
#' internally via data augmentation), call
#' \code{predict(fit, type = "response")}, then pass that prediction
#' alongside the original \code{Y} and the held-out mask to this
#' function. See the examples.
#'
#' \strong{Dependencies.} AUROC / PR-AUC use \pkg{precrec} when
#' available; if not installed, only Brier and mean log-density are
#' computed and a one-line note is emitted.
#'
#' @param y_obs Observed outcomes. For longitudinal fits, a list of
#'   per-period matrices; for cross-sectional, a single matrix. Cells
#'   not in \code{mask} are ignored. With \code{family = "binary"} an outcome
#'   with values other than 0 and 1 is thresholded at zero, with a warning, as
#'   the fitters do, and the scored cells must hold both classes.
#' @param y_pred Predicted probabilities / means on the response scale.
#'   Same shape as \code{y_obs}. A matrix (or array of periods) that carries the
#'   row and column names of \code{y_obs} in another order is paired with it by
#'   actor name, and periods (a named list, or the third dimension of an
#'   array) named as those of \code{y_obs} in another order are paired by
#'   period name; cells are paired by position otherwise. The same holds for
#'   \code{mask}.
#' @param mask Logical mask of the same shape as \code{y_obs} marking
#'   cells to score (\code{TRUE} = include in evaluation; a missing value
#'   is a cell that is not scored).
#' @param family The family of the response, which picks the scoring rule:
#'   \code{"binary"} (the default), \code{"normal"} or \code{"poisson"}.
#' @param fit For \code{family = "normal"}: the fit that produced
#'   \code{y_pred} (an \code{ame}/\code{lame} MCMC fit or an
#'   \code{ame_als}/\code{lame_als} fit of the normal family). Its residual
#'   variance sets the predictive density of \code{mean_logdens}; without it
#'   \code{mean_logdens} is \code{NA}. Ignored for the other families.
#'
#' @return A one-row data frame with columns appropriate to the family:
#'   \code{n_eval}, plus \code{auroc} + \code{auprc} + \code{brier} +
#'   \code{logloss} (binary), or \code{rmse} + \code{mae} +
#'   \code{mean_logdens} (normal), or \code{mean_logdens} +
#'   \code{rmse} (poisson).
#'
#'   For the normal family \code{mean_logdens} is the mean over the scored
#'   cells of \eqn{\log \phi(y; \hat y, v_e)}, the normal log density at the
#'   prediction with the fit's residual variance \eqn{v_e}: the posterior mean
#'   of \code{VC[, "ve"]} for an MCMC fit, the fitted \code{VC["ve"]} for a
#'   fast fit. A \code{lame()} fit with \code{dynamic_rho = TRUE} scores each
#'   cell at the posterior mean of its period's variance (\code{fit$VE}), so
#'   \code{y_obs} is then a list of one matrix per period. It is \code{NA}
#'   when \code{fit} is not supplied.
#'
#' @examples
#' \donttest{
#' set.seed(1)
#' n <- 25; Y <- matrix(rbinom(n*n, 1, 0.3), n, n); diag(Y) <- NA
#' rownames(Y) <- colnames(Y) <- paste0("a", sprintf("%02d", 1:n))
#' # mask 20% of dyads
#' mask <- matrix(FALSE, n, n)
#' obs_idx <- which(!is.na(Y))
#' set.seed(1)
#' mask[sample(obs_idx, floor(0.2 * length(obs_idx)))] <- TRUE
#' Y_train <- Y; Y_train[mask] <- NA
#' # chains = 1 keeps the example short; the default runs two chains and compares them
#' fit <- ame(Y_train, R = 0, family = "binary",
#'            burn = 15, nscan = 60, odens = 5, verbose = FALSE, plot = FALSE, chains = 1)
#' y_pred <- predict(fit, type = "response")
#' evaluate_heldout(Y, y_pred, mask, family = "binary")
#' }
#' @export
evaluate_heldout <- function(y_obs, y_pred, mask, family = "binary", fit = NULL) {
	if (is.character(family)) family <- unname(family)
	# argument checks (R/check_args.R)
	family <- .chk_choice(family, c("binary", "normal", "poisson"))
	numbers <- function(v) (is.numeric(v) || is.logical(v)) && !is.factor(v)
	for (a in c("y_obs", "y_pred", "mask")) {
		z <- get(a)
		# a data frame of numbers (a matrix read from a file) is its matrix
		if (is.data.frame(z) && ncol(z) > 0L && all(vapply(z, numbers, logical(1L)))) {
			z <- as.matrix(z)
			assign(a, z)
		}
		if (!(numbers(z) || (is.list(z) && !is.data.frame(z) && length(z) > 0L && all(vapply(z, numbers, logical(1L)))))) {
			.chk_fail(a, "numbers (a vector, matrix or array), or a list of them", z, environment())
		}
	}
	# cells are paired by actor name when a matrix carries the row and column names of y_obs in another
	# order, by position otherwise
	y_pred <- .heldout_by_name(.heldout_periods_by_name(y_pred, y_obs), y_obs)
	mask <- .heldout_by_name(.heldout_periods_by_name(mask, y_obs), y_obs)
	# flatten inputs to matching vectors
	to_vec <- function(z) {
		if (is.list(z)) unlist(lapply(z, as.vector)) else as.vector(z)
	}
	y <- to_vec(y_obs); p <- to_vec(y_pred); m <- to_vec(mask)
	# the period of each cell: list element or slice of a 3-d array
	per <- if (is.list(y_obs)) {
		rep(seq_along(y_obs), vapply(y_obs, length, integer(1)))
	} else if (length(dim(y_obs)) == 3L) {
		rep(seq_len(dim(y_obs)[3L]), each = prod(dim(y_obs)[1:2]))
	} else rep(1L, length(y))
	if (length(y) != length(p) || length(y) != length(m)) {
		.lame_abort("{.arg y_obs}, {.arg y_pred} and {.arg mask} must have the same shape.")
	}
	# a cell whose mask is missing is not held out
	keep <- is.finite(y) & is.finite(p) & (as.logical(m) %in% TRUE)
	if (!any(keep)) {
		.lame_abort("{.arg mask} selects no observed, finite cells.")
	}
	y <- y[keep]; p <- p[keep]
	n_eval <- length(y)
	n_per <- if (is.list(y_obs)) length(y_obs) else if (length(dim(y_obs)) == 3L) dim(y_obs)[3L] else 1L
	per <- per[keep]

	if (family %in% "binary") {
		# an outcome with values other than 0/1 is thresholded at zero, as ame_als(), ame() and lame() do
		if (!all(y %in% c(0, 1))) {
			.ae_warn_thresholded()
			y <- 1 * (y > 0)
		}
		if (length(unique(y)) < 2L) {
			.lame_abort(c(
				"The held-out cells hold a single class ({.val {unique(y)}}).",
				"i" = "AUROC and PR-AUC need both 0 and 1 among the scored cells; mask more cells."
			))
		}
		# keep p inside (0, 1) so the log loss is finite
		p_c <- pmin(pmax(p, 1e-12), 1 - 1e-12)
		brier <- mean((p_c - y)^2)
		log_l <- -mean(y * log(p_c) + (1 - y) * log(1 - p_c))
		out <- data.frame(
			n_eval = n_eval,
			auroc = NA_real_,
			auprc = NA_real_,
			brier = brier,
			logloss = log_l
		)
		if (.lame_has_pkg("precrec")) {
			mm <- precrec::evalmod(scores = p_c, labels = y)
			auc_df <- precrec::auc(mm)
			out$auroc <- as.numeric(auc_df$aucs[auc_df$curvetypes == "ROC"])
			out$auprc <- as.numeric(auc_df$aucs[auc_df$curvetypes == "PRC"])
		} else if (.lame_has_pkg("pROC")) {
			rr <- pROC::roc(response = y, predictor = p_c, quiet = TRUE)
			out$auroc <- as.numeric(pROC::auc(rr))
			# no pr-auc without precrec
		} else {
			cli::cli_inform(c("i" = "Install {.pkg precrec} or {.pkg pROC} for AUROC / PR-AUC."))
		}
		return(out)
	}

	if (family == "normal") {
		err <- y - p
		rmse <- sqrt(mean(err^2))
		mae <- mean(abs(err))
		# the predictive density uses the fit's own residual variance
		ve <- if (is.null(fit)) NA_real_ else .lame_heldout_ve(fit)
		# a dynamic_rho fit: each cell at its period's residual variance
		if (length(ve) > 1L) {
			if (n_per != length(ve)) {
				.lame_abort(
					"{.arg y_obs} needs one matrix per period of {.arg fit} ({length(ve)}), as its residual variance moves by period.",
					class = "lame_heldout_fit"
				)
			}
			ve <- ve[per]
		}
		mean_logdens <- if (anyNA(ve)) NA_real_ else
			mean(stats::dnorm(y, mean = p, sd = sqrt(ve), log = TRUE))
		return(data.frame(
			n_eval = n_eval,
			rmse = rmse,
			mae = mae,
			mean_logdens = mean_logdens
		))
	}

	# poisson
	lam <- pmin(pmax(p, 1e-12), 1e8)
	err <- y - lam
	rmse <- sqrt(mean(err^2))
	mean_logdens <- mean(stats::dpois(round(y), lambda = lam, log = TRUE))
	data.frame(
		n_eval = n_eval,
		rmse = rmse,
		mean_logdens = mean_logdens
	)
}

# residual variance of a normal fit: posterior mean of ve (MCMC) or fitted ve (ALS)
.lame_heldout_ve <- function(fit) {
	if (!inherits(fit, c("ame", "lame", "ame_als"))) {
		.lame_abort(
			"{.arg fit} must be an {.cls ame}, {.cls lame} or {.cls ame_als} fit.", class = "lame_heldout_fit"
		)
	}
	if (!identical(fit$family %||% "normal", "normal")) {
		.lame_abort(
			"{.arg fit} is a {.val {fit$family}} fit; the normal held-out density needs a normal fit.", class = "lame_heldout_fit"
		)
	}
	VC <- fit$VC
	ve <- if (isTRUE(fit$dynamic_rho) && is.matrix(fit$VE)) {
		unname(colMeans(fit$VE))
	} else if (is.matrix(VC) && "ve" %in% colnames(VC)) mean(VC[, "ve"]) else if ("ve" %in% names(VC)) unname(VC[["ve"]]) else NA_real_
	# a dynamic_rho period with no data has no variance (NA); a cell scored there has no density
	has <- if (isTRUE(fit$dynamic_rho) && length(ve) > 1L) !is.na(ve) else rep(TRUE, length(ve))
	if (!any(has) || !all(is.finite(ve[has])) || any(ve[has] <= 0)) {
		.lame_abort(
			"{.arg fit} carries no finite positive residual variance {.code ve}.", class = "lame_heldout_fit"
		)
	}
	ve
}

# evaluate_heldout(): `z` in the order of the actors of `ref` (a matrix, an array of periods or a list
# of them), when both name the same actors in their rows and in their columns; unchanged otherwise
.heldout_by_name <- function(z, ref) {
	if (is.list(z) && is.list(ref) && !is.data.frame(z) && !is.data.frame(ref)) {
		if (length(z) != length(ref)) return(z)
		# periods named in another order are paired by name
		pz <- names(z); pr <- names(ref)
		if (!is.null(pz) && !is.null(pr) && !identical(pz, pr) && !anyDuplicated(pr) && !anyDuplicated(pz) && setequal(pz, pr)) z <- z[pr]
		out <- Map(.heldout_by_name, z, ref)
		names(out) <- names(z)
		return(out)
	}
	if (is.list(z) || is.list(ref) || length(dim(z)) < 2L || !identical(dim(z), dim(ref))) return(z)
	rn <- rownames(ref); cn <- colnames(ref); zr <- rownames(z); zc <- colnames(z)
	if (is.null(rn) || is.null(cn) || is.null(zr) || is.null(zc)) return(z)
	if (identical(zr, rn) && identical(zc, cn)) return(z)
	if (anyDuplicated(rn) || anyDuplicated(cn) || !setequal(zr, rn) || !setequal(zc, cn)) return(z)
	if (length(dim(z)) == 2L) z[rn, cn, drop = FALSE] else if (length(dim(z)) == 3L) z[rn, cn, , drop = FALSE] else z
}

# evaluate_heldout(): the periods of the array `z` in the order of those of `ref`, when both name the
# same periods on their third dimension in another order
.heldout_periods_by_name <- function(z, ref) {
	if (is.list(z) || is.list(ref) || length(dim(z)) != 3L || !identical(dim(z), dim(ref))) return(z)
	pz <- dimnames(z)[[3L]]; pr <- dimnames(ref)[[3L]]
	if (is.null(pz) || is.null(pr) || identical(pz, pr) || anyDuplicated(pr) || anyDuplicated(pz) || !setequal(pz, pr)) return(z)
	z[, , pr, drop = FALSE]
}
