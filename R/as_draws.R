# as_draws methods for ame / lame fits (posterior, bayesplot, tidybayes, loo)

#' Convert an AME / LAME fit to a posterior draws object
#'
#' Reshapes the BETA + VC posterior draws stored on an \code{ame} or
#' \code{lame} fit into a \code{posterior::draws_array} (or
#' \code{draws_df}-equivalent) suitable for downstream packages that
#' consume that representation. Multi-chain fits
#' (\code{ame(..., chains = N)}, two chains by default) are reshaped with chain as a separate
#' dimension; single-chain fits are returned as a single-chain
#' \code{draws_array}.
#'
#' The reshape uses \code{fit$chain_indicator} (set when \code{chains > 1})
#' to keep chain identity separate so within-chain Rhat / ESS estimates and
#' chain-coloured traceplots resolve correctly.
#'
#' @param x an \code{ame} or \code{lame} fit.
#' @param include character; which parameter blocks to include. Default
#'   \code{c("beta", "vc")}; can also include \code{"rho_uv"}, \code{"rho_ab"}
#'   for dynamic LAME fits, and \code{"rho_path"} and \code{"ve_path"} (the
#'   per-period residual correlation and error variance draws) for
#'   \code{dynamic_rho = TRUE} fits. Variance components the model does not
#'   have (\code{ve} of a binary or ordinal fit, \code{cab}, \code{vb} and
#'   \code{rho} of a symmetric fit, \code{cab} and \code{rho} of a two-mode
#'   fit, \code{rho} with \code{dcor = FALSE}) are left out, as in
#'   \code{summary()}. Blocks with no draws on the fit (the
#'   coefficients of a fit with no intercept and no covariates) are refused
#'   when nothing else is asked for (class \code{lame_as_draws_empty}).
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#' @return A \code{posterior::draws_array} (when \pkg{posterior} is
#'   available) or otherwise a plain 3-D array with named dimnames.
#' @export
#' @exportS3Method posterior::as_draws
as_draws.ame <- function(x, include = c("beta", "vc"), ...) {
	.lame_refuse_dots(list(...), "as_draws")
	# argument checks (R/check_args.R)
	include <- .chk_choice(include, c("beta", "vc", "rho_uv", "rho_ab", "rho_path", "ve_path"), several_ok = TRUE)
	.lame_require_draws(x, "as_draws")
	if (is.null(x$BETA) || dim(x$BETA)[1] == 0L) {
		.lame_abort("Fit has no stored posterior draws (BETA is empty).")
	}
	include <- unique(include)
	# flatten dynamic_beta draws to [iter x (p*t)] with combined names
	beta_is_dyn <- length(dim(x$BETA)) == 3L
	beta_mat <- if (beta_is_dyn) {
		B <- x$BETA
		nms <- .lame_beta_dim_names(B, p_prefix = "beta")
		wide <- .lame_beta_wide(B)
		colnames(wide) <- .lame_beta_wide_names(nms$p, nms$t)
		wide
	} else {
		x$BETA
	}
	# infer n_chains / n_iter from chain_indicator if present
	ci <- x$chain_indicator
	n_iter_total <- dim(x$BETA)[1]
	if (is.null(ci) || length(ci) != n_iter_total) {
		n_chains <- 1L
		n_iter <- n_iter_total
		idx_list <- list(seq_len(n_iter))
	} else {
		uc <- sort(unique(ci))
		n_chains <- length(uc)
		idx_list <- lapply(uc, function(c) which(ci == c))
		lens <- vapply(idx_list, length, integer(1))
		if (length(unique(lens)) != 1L) {
			cli::cli_warn("Unequal-length chains; truncating to the shortest.")
			n_iter <- min(lens)
			idx_list <- lapply(idx_list, head, n_iter)
		} else {
			n_iter <- lens[[1]]
		}
	}
	# assemble named draw matrices for each requested block
	blocks <- list()
	if ("beta" %in% include) blocks$beta <- beta_mat
	# the variance components of the model: those it does not have are stored as constants and left
	# out, as summary() leaves them out (.lame_vc_absent)
	if ("vc" %in% include && !is.null(x$VC)) {
		vc <- if (is.null(colnames(x$VC))) x$VC else x$VC[, setdiff(colnames(x$VC), .lame_vc_absent(x)), drop = FALSE]
		if (ncol(vc)) blocks$vc <- vc
	}
	if ("rho_uv" %in% include && !is.null(x$rho_uv))
		blocks$rho_uv <- matrix(x$rho_uv, ncol = 1, dimnames = list(NULL, "rho_uv"))
	if ("rho_ab" %in% include && !is.null(x$rho_ab))
		blocks$rho_ab <- matrix(x$rho_ab, ncol = 1, dimnames = list(NULL, "rho_ab"))
	# a period with no data (dynamic_rho) has no draws and is left out
	if ("rho_path" %in% include && isTRUE(x$dynamic_rho)) {
		blocks$rho_path <- .as_draws_period_block(x$RHO, "rho")
	}
	if ("ve_path" %in% include && isTRUE(x$dynamic_rho) && is.matrix(x$VE)) {
		blocks$ve_path <- .as_draws_period_block(x$VE, "ve")
	}
	# column-bind the blocks; each has one row per stored draw
	wide <- do.call(cbind, blocks)
	# a fit with no coefficients (no intercept, no covariates) has an empty beta block
	if (is.null(wide) || ncol(wide) == 0L) {
		.lame_abort(c(
			"None of the blocks asked for ({.val {include}}) has draws on this fit: it has no regression coefficients.",
			"i" = "Ask for the variance components with {.code as_draws(fit, include = \"vc\")}."
		), class = "lame_as_draws_empty", call = NULL)
	}
	var_names <- colnames(wide)
	if (is.null(var_names)) var_names <- paste0("v", seq_len(ncol(wide)))
	# reshape into [iter, chain, var]
	arr <- array(
		NA_real_,
		dim = c(n_iter, n_chains, ncol(wide)),
		dimnames = list(
			iteration = NULL,
			chain = paste0("c", seq_len(n_chains)),
			variable = var_names
		)
	)
	for (c in seq_len(n_chains)) {
		arr[, c, ] <- wide[idx_list[[c]], , drop = FALSE]
	}
	if (.lame_has_pkg("posterior")) {
		return(posterior::as_draws_array(arr))
	}
	# without posterior, return the plain array
	arr
}

# the periods of a draws x periods matrix that have draws, named name[t]
.as_draws_period_block <- function(M, name) {
	has <- colSums(!is.na(M)) > 0L
	out <- M[, has, drop = FALSE]
	colnames(out) <- paste0(name, "[", which(has), "]")
	out
}

#' @rdname as_draws.ame
#' @method as_draws lame
#' @export
#' @exportS3Method posterior::as_draws
as_draws.lame <- as_draws.ame

# as_draws for ame_als: bootstrap replicates, or an error with a refit hint
#' @rdname as_draws.ame
#' @method as_draws ame_als
#' @export
#' @exportS3Method posterior::as_draws
as_draws.ame_als <- function(x, ...) {
	.lame_refuse_dots(list(...), "as_draws")
	if (is.null(x$bootstrap)) {
		.lame_abort(c(
			"{.fn posterior::as_draws} requires a draws-like object; an {.cls ame_als} fit without a bootstrap has none.",
			"i" = "For a static fit, refit with {.code ame_als(..., bootstrap = N)} or attach replicates via {.fn ame_als_bootstrap} to get a draws array; the standard errors of every fit are in {.fn vcov}, {.fn confint} and {.fn summary}."
		))
	}
	.ae_boot_draws(x$bootstrap)
}

# the replicates of a bootstrap as draws of the coefficients, one chain
.ae_boot_draws <- function(boot) {
	# per-replicate coefficient draws, treated as one chain
	mat <- boot$coefs
	if (is.null(mat) || !is.matrix(mat)) {
		.lame_abort("The bootstrap object does not expose a per-draw coefficient matrix.")
	}
	# a parameter the bootstrap withholds an interval for gets NA draws
	mat[, intersect(.ae_boot_withheld_names(boot, "coefficient"), colnames(mat))] <- NA_real_
	# iteration / chain attributes per the posterior::as_draws_matrix contract
	if (.lame_has_pkg("posterior")) {
		return(posterior::as_draws_matrix(mat))
	}
	mat
}

#' Generic dispatcher for posterior::as_draws on lame fits
#'
#' Lightweight S3 generic so calls of the form \code{as_draws(fit)} dispatch
#' through R's S3 system even when the \pkg{posterior} package is not loaded.
#' When \pkg{posterior} \emph{is} loaded, its generic of the same name is
#' resolved first by R's namespace search; this fallback only fires for
#' bare-namespace use.
#'
#' @param x a fitted \code{ame} or \code{lame} object.
#' @param ... passed to the relevant method.
#' @return An object dispatched by the relevant method (typically a
#'   \code{posterior::draws_array} for an \code{ame} / \code{lame} fit).
#' @examples
#' set.seed(1)
#' n <- 12
#' Y <- matrix(rnorm(n * n), n, n); diag(Y) <- NA
#' # chains = 1 keeps the example short; the default runs two chains and compares them
#' fit <- ame(Y, R = 1, nscan = 20, burn = 5, odens = 1, verbose = FALSE, chains = 1)
#' draws <- as_draws(fit)
#' @export
as_draws <- function(x, ...) UseMethod("as_draws")
