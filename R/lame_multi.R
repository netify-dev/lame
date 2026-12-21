# multi-panel lame(): fits each panel independently and pools the per-panel
# beta posteriors by precision weighting; K = 1 falls through to lame()

#' Multi-panel lame() with shared coefficients
#'
#' Fits K independent \code{lame()} models (one per panel) and pools
#' the per-panel beta posteriors into a precision-weighted shared
#' posterior. Returns a list with the per-panel fits, the pooled
#' beta posterior, and the panel-specific deviations.
#'
#' This is an R-level wrapper: it fits each panel with its own MCMC and
#' pools the results afterwards. The pooling is exact when the panels are
#' conditionally independent given beta, which is the standard
#' assumption.
#'
#' @param Y_list A list of length K, each element a list (or 3-D array)
#'   of T per-panel network observations.
#' @param Xdyad_list A list of length K, each element a list of T
#'   dyadic covariate arrays, or \code{NULL} (the default) for panels without
#'   dyadic covariates. Where \code{Y_list} and \code{Xdyad_list} carry the same
#'   names, each panel takes the covariates of its name; where they share no name
#'   they are paired by position, and names that agree only in part are refused.
#' @param ... Arguments forwarded to \code{lame()} (e.g. family,
#'   R, mode, nscan, burn, odens, dynamic_beta, dynamic_beta_kind); the pooling
#'   reads posterior draws, so \code{method = "als"} is refused (class \code{lame_multi_method}).
#'   The pooled beta posterior is always returned, per-period when
#'   \code{dynamic_beta} is active (detected from the panel fits).
#'   \code{seed} (default that of \code{lame()}) seeds every panel fit and
#'   the joint draws; \code{seed = NULL} draws one and records it in the call.
#'   With several panels, a file or directory a fit writes
#'   (\code{checkpoint_path}, \code{out_file}, \code{log_lik_path}) is named
#'   for its panel, with \code{_panel1}, \code{_panel2}, ... before the
#'   extension (and before a chain's \code{_chain1}, ...); the chain of one
#'   panel is continued from its checkpoint with
#'   \code{lame_resume(file, Y = Y_list[[k]], Xdyad = Xdyad_list[[k]])}, and
#'   \code{resume_from} is refused (class \code{lame_bad_argument}).
#'
#' @return A list with
#' \itemize{
#'   \item \code{fits}: list of K per-panel \code{lame} fits, under the
#'         names of \code{Y_list}.
#'   \item \code{beta_shared}: pooled posterior mean of beta
#'         (per-period when dynamic).
#'   \item \code{beta_deviations}: list of K panel-specific deviations
#'         from \code{beta_shared}.
#'   \item \code{K}: number of panels.
#'   \item \code{pooled}: one logical per panel, named as the panels, \code{TRUE} when the panel
#'         enters the pooled coefficients. A panel that stored fewer than
#'         two draws (a \code{max_seconds} reached early) is left out with
#'         a warning (class \code{lame_multi_not_pooled}); its fit stays in
#'         \code{fits}.
#'   \item \code{call}, \code{call_values}: the call and the arguments it was
#'         given, for \code{update()}.
#' }
#' Class \code{"lame_multi"}.
#'
#' @seealso \code{\link{lame_parallel}} for the unrelated multi-\emph{chain}
#'   wrapper that runs K MCMC chains of the \emph{same} model (used for
#'   R-hat / ESS diagnostics and pooled effective sample size).
#'   \code{lame_multi} is for K \emph{distinct} panels with shared
#'   regression coefficients; \code{lame_parallel} is for K chains of
#'   one model.
#'
#' @examples
#' \donttest{
#' data(YX_bin_list)
#' # chains = 1 keeps the example short; the default runs two chains and compares them
#' fit_multi <- lame_multi(
#'   Y_list = list(lapply(YX_bin_list$Y, function(y) 1 * (y > 0)),
#'                 lapply(YX_bin_list$Y, function(y) 1 * (y > 0))),
#'   Xdyad_list = list(YX_bin_list$X, YX_bin_list$X),
#'   family = "binary", R = 0,
#'   nscan = 100, burn = 25, odens = 5, verbose = FALSE, chains = 1)
#' dim(fit_multi$beta_shared)
#' }
#'
#' @export
lame_multi <- function(Y_list, Xdyad_list = NULL, ...) {
	# the two forms below are read as another call of lame_multi(), made before any argument is
	# evaluated, so that each argument is evaluated once
	# an argument of lame() given under a shortened name is read under its full name
	full_names <- .lame_multi_full_names(match.call())
	if (!is.null(full_names)) return(eval(full_names, parent.frame()))
	# a name lame() does not take is refused here, by name, before any panel is read (a stand-in
	# lame() that takes only `...` takes any name)
	dot_names <- names(match.call(expand.dots = FALSE)$...)
	takes <- names(formals(lame))
	bad <- if (identical(takes, "...")) character(0) else setdiff(dot_names[nzchar(dot_names)], setdiff(takes, "..."))
	if (length(bad)) {
		.lame_abort_unused(c(
			"{.fn lame_multi} does not take {.arg {bad}}.",
			"i" = "Beside {.arg Y_list} and {.arg Xdyad_list} it takes the arguments of {.fn lame}."
		), bad)
	}
	# seed = NULL: one seed is drawn for every panel and the joint draws, and recorded in the call
	seed_at <- match("seed", names(match.call(expand.dots = FALSE)$...))
	if (!is.na(seed_at) && is.null(...elt(seed_at))) {
		mc <- match.call()
		mc["seed"] <- list(.lame_seed_draw())
		return(eval(mc, parent.frame()))
	}
	# the arguments as given, for update() (.lame_given_args)
	.lame_call_values <- .lame_given_args(environment())
	if (!is.list(Y_list) || length(Y_list) < 1L) {
		.lame_abort("{.arg Y_list} must be a non-empty list of K panels.")
	}
	K <- length(Y_list)
	# the pooling reads posterior draws: the samplers only
	meth <- list(...)[["method"]]
	if (!is.null(meth) && !identical(meth, "mcmc")) {
		.lame_abort(c(
			"{.fn lame_multi} pools the posterior draws of the samplers; {.arg method} = {.val {meth}} is not available.",
			"i" = "Leave {.arg method} out (or use {.code method = \"mcmc\"}), or fit each panel with {.fn lame_als}."
		), class = c("lame_multi_method", "lame_bad_argument"))
	}
	# no dyadic covariates: one NULL per panel
	if (is.null(Xdyad_list)) Xdyad_list <- vector("list", K)
	if (!is.list(Xdyad_list) || is.data.frame(Xdyad_list) || length(Xdyad_list) != K) {
		.lame_abort("{.arg Xdyad_list} must be {.code NULL} or a list of length K = {.val {K}}.", class = "lame_bad_argument")
	}
	# panels and covariates given under the same names are paired by name
	Xdyad_list <- .lame_multi_pair(Y_list, Xdyad_list)

	# a single panel is fit directly, returning the same slots as the pooled path
	if (K == 1L) {
		cli::cli_inform(c(
			"i" = "{.fn lame_multi} with K = 1 falls through to {.fn lame}."
		))
		fit <- lame(Y_list[[1L]], Xdyad = Xdyad_list[[1L]], ...)
		B <- fit$BETA
		# a panel that stored fewer than two draws has no shared coefficients, as in the pooled path
		pooled <- stats::setNames(dim(B)[1L] >= 2L, names(Y_list))
		.lame_multi_warn_not_pooled(pooled, names(Y_list))
		is_3d <- length(dim(B)) == 3L
		if (is_3d) {
			beta_shared <- apply(B, c(2, 3), mean)
			beta_shared_var <- apply(B, c(2, 3), stats::var)
		} else {
			beta_shared <- colMeans(B)
			beta_shared_var <- apply(B, 2L, stats::var)
		}
		if (!pooled) beta_shared[] <- beta_shared_var[] <- NA_real_
		beta_shared_se <- sqrt(pmax(beta_shared_var, 0))
		n_joint_draws <- dim(B)[1L]
		BETA_joint <- B
		# one panel: no pooling, so the deviations are zero
		zero_dev <- if (is_3d) array(0, dim(beta_shared)) else
			rep(0, length(beta_shared))
		if (!pooled) zero_dev[] <- NA_real_
		res <- list(
			fits = stats::setNames(list(fit), names(Y_list)),
			beta_shared = beta_shared,
			beta_shared_var = beta_shared_var,
			beta_shared_se = beta_shared_se,
			BETA_joint = BETA_joint,
			beta_deviations = stats::setNames(list(zero_dev), names(Y_list)),
			var_shrinkage = if (pooled) 1 else NA_real_,
			K = 1L,
			pooled = pooled
		)
		return(.lame_multi_finish(res, match.call(), .lame_call_values))
	}

	# the fit of panel k: the arguments as given, with a file or directory the fit writes named for the
	# panel (<name>_panel<k><ext>), so that no panel writes over another
	fit_panel <- function(k, ..., checkpoint_path, out_file, log_lik_path, resume_from = NULL) {
		if (!is.null(resume_from)) {
			.lame_abort(c(
				"{.fn lame_multi} fits every panel from its start; {.arg resume_from} continues one fit.",
				"i" = "Continue one panel's chain from its checkpoint with {.code lame_resume(file, Y = Y_list[[k]], Xdyad = Xdyad_list[[k]])}."
			), class = "lame_bad_argument", call = NULL)
		}
		cl <- quote(lame(Y_list[[k]], Xdyad = Xdyad_list[[k]], ...))
		# a file argument that names a directory is passed on as it is: lame() refuses it when the fit
		# would write to it
		panel_path <- function(arg, path, directory = FALSE) {
			if (is.character(path) && length(path) == 1L && !is.na(path) && (directory || !.lame_names_directory(path))) {
				path <- .lame_path_tag(sub("[/\\\\]+$", "", path), paste0("_panel", k))
			}
			cl[arg] <<- list(path)
		}
		if (!missing(checkpoint_path)) panel_path("checkpoint_path", checkpoint_path)
		if (!missing(out_file)) panel_path("out_file", out_file)
		if (!missing(log_lik_path)) panel_path("log_lik_path", log_lik_path, directory = TRUE)
		eval(cl)
	}

	# moving coefficients are pooled period by period: refused before any panel is fitted when the panels
	# hold different numbers of periods
	db <- list(...)[["dynamic_beta"]]
	if (!is.null(db) && !isFALSE(db) && length(db) > 0L) {
		.lame_multi_period_check(vapply(Y_list, function(y) {
			shape <- tryCatch(.lame_panel_shape(.lame_plain_data(y)), error = .lame_halt_through(function(e) NULL))
			if (is.null(shape)) NA_integer_ else as.integer(shape$T)
		}, integer(1L)))
	}

	# the coefficients are pooled by name: panels whose dyadic covariates differ are refused before any
	# panel is fitted (R109); a form whose names cannot be read here is checked after the fits
	pre_names <- lapply(Xdyad_list, .lame_multi_dyad_names)
	if (!any(vapply(pre_names, is.null, logical(1L)))) .lame_multi_coef_check(pre_names)

	# fit each panel independently; each panel's warnings are collected and
	# issued once, under the panel's name, after its fit
	fits <- vector("list", K)
	panel_names <- names(Y_list)
	# the thresholding of a binary response is warned once for the call, not once per panel
	thresholded <- FALSE
	for (k in seq_len(K)) {
		panel_warnings <- list()
		fits[[k]] <- withCallingHandlers(
			suppressMessages(fit_panel(k, ...)),
			warning = function(w) {
				if (inherits(w, "lame_binary_thresholded")) thresholded <<- TRUE else panel_warnings[[length(panel_warnings) + 1L]] <<- w
				invokeRestart("muffleWarning")
			}
		)
		if (length(panel_warnings)) {
			label <- if (!is.null(panel_names) && nzchar(panel_names[k])) panel_names[k] else paste0(k, " of ", K)
			msgs <- unique(vapply(panel_warnings, conditionMessage, character(1)))
			cli::cli_warn(
				c(
					"Panel {.val {label}} warned:",
					setNames(gsub("}", "}}", gsub("{", "{{", msgs, fixed = TRUE), fixed = TRUE), rep("!", length(msgs)))
				),
				class = "lame_multi_panel_warning",
				panel = k,
				warnings = panel_warnings
			)
		}
	}
	if (thresholded) .lame_warn_thresholded()

	# information-form pooling: with panels conditionally independent given a
	# shared beta, the posterior precision is sum_k 1 / var_k and the mean is the
	# precision-weighted average
	beta_dims <- vapply(fits, function(f) length(dim(f$BETA)), integer(1L))
	if (!all(beta_dims == beta_dims[1L])) {
		.lame_abort("All panel BETA arrays must have the same dimensionality.")
	}
	# a panel whose periods could not be counted before the fits
	if (beta_dims[1L] == 3L) .lame_multi_period_check(vapply(fits, function(f) dim(f$BETA)[3L], integer(1L)))
	# the coefficients are pooled by name: every panel must hold the same ones, in any order
	coef_names <- lapply(fits, function(f) dimnames(f$BETA)[[2L]])
	.lame_multi_coef_check(coef_names)
	ref_names <- coef_names[[1L]]
	BETA_k <- lapply(fits, function(f) {
		if (is.null(ref_names)) return(f$BETA)
		if (length(dim(f$BETA)) == 3L) f$BETA[, ref_names, , drop = FALSE] else f$BETA[, ref_names, drop = FALSE]
	})
	# a panel that stored fewer than two draws (a time limit reached early) has no posterior variance:
	# the coefficients are pooled over the other panels, and the panel is named
	pooled <- stats::setNames(vapply(fits, function(f) dim(f$BETA)[1L], integer(1L)) >= 2L, panel_names)
	.lame_multi_warn_not_pooled(pooled, panel_names)
	pool_out <- if (beta_dims[1L] == 3L) {
		# [iter x p x T] per panel
		.lame_multi_pool(
			BETA_k[pooled],
			sum(pooled),
			matrix(0, dim(BETA_k[[1L]])[2L], dim(BETA_k[[1L]])[3L]),
			function(b) apply(b, c(2, 3), mean),
			function(b) apply(b, c(2, 3), stats::var)
		)
	} else {
		.lame_multi_pool(
			BETA_k[pooled],
			sum(pooled),
			numeric(ncol(BETA_k[[1L]])),
			colMeans,
			function(b) apply(b, 2L, stats::var)
		)
	}
	beta_shared <- pool_out$mean
	beta_shared_var <- pool_out$var
	# no panel to pool: no shared coefficients
	if (!any(pooled)) beta_shared[] <- beta_shared_var[] <- NA_real_
	beta_shared_se <- sqrt(beta_shared_var)
	# draws from the pooled normal, so the usual summaries apply
	n_joint_draws <- max(vapply(fits, function(f) dim(f$BETA)[1L], integer(1L)))
	# the joint draws follow the seed of the call (that of lame(), 6886, when not given), and leave the
	# session's random numbers as they were
	if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
		old_seed <- get(".Random.seed", envir = globalenv())
		on.exit(assign(".Random.seed", old_seed, envir = globalenv()), add = TRUE)
	} else on.exit(rm(list = intersect(".Random.seed", ls(globalenv(), all.names = TRUE)), envir = globalenv()), add = TRUE)
	set.seed(.lame_call_values$seed %||% 6886L)
	if (beta_dims[1L] == 3L) {
		BETA_joint <- array(NA_real_, c(n_joint_draws, dim(beta_shared)[1L], dim(beta_shared)[2L]))
		for (d in seq_len(n_joint_draws)) {
			noise <- matrix(
				stats::rnorm(length(beta_shared)),
				nrow(beta_shared),
				ncol(beta_shared)
			) *
				sqrt(beta_shared_var)
			BETA_joint[d, , ] <- beta_shared + noise
		}
	} else {
		BETA_joint <- matrix(NA_real_, n_joint_draws, length(beta_shared))
		for (d in seq_len(n_joint_draws)) {
			BETA_joint[d, ] <- beta_shared +
				stats::rnorm(length(beta_shared)) * sqrt(beta_shared_var)
		}
	}

	# a panel that is not pooled has no posterior mean to compare: its deviations are NA
	beta_deviations <- vector("list", K)
	for (k in seq_len(K)) {
		means_k <- if (beta_dims[1L] == 3L)
			apply(BETA_k[[k]], c(2, 3), mean) else colMeans(BETA_k[[k]])
		beta_deviations[[k]] <- means_k - beta_shared
		if (!pooled[k]) beta_deviations[[k]][] <- NA_real_
	}
	names(fits) <- names(beta_deviations) <- panel_names

	# variance shrinkage ratio, about 1 over the number of pooled panels when they share beta
	var_shrinkage <- if (sum(pooled) >= 2L) {
		# average panel posterior variance
		avg_panel_var <- if (beta_dims[1L] == 3L) {
			mean(vapply(
				which(pooled),
				function(k)
					mean(apply(BETA_k[[k]], c(2, 3), stats::var), na.rm = TRUE),
				numeric(1L)
			))
		} else {
			mean(vapply(
				which(pooled),
				function(k)
					mean(apply(BETA_k[[k]], 2L, stats::var), na.rm = TRUE),
				numeric(1L)
			))
		}
		mean(beta_shared_var, na.rm = TRUE) / max(avg_panel_var, 1e-12)
	} else if (any(pooled)) 1 else NA_real_

	res <- list(
		fits = fits,
		beta_shared = beta_shared,
		beta_shared_var = beta_shared_var,
		beta_shared_se = beta_shared_se,
		BETA_joint = BETA_joint,
		beta_deviations = beta_deviations,
		var_shrinkage = var_shrinkage,
		K = K,
		pooled = pooled
	)
	.lame_multi_finish(res, match.call(), .lame_call_values)
}

# the panels left out of the pooled coefficients, named in one warning: those that stored fewer than
# two draws
# the covariates of the panels, in the order of the panels. Where the panels and the covariates carry
# the same names, each panel takes the covariates of its name, in whatever order they were given;
# where no name is shared they are paired by position; names that agree in part are refused, since
# neither reading is safe. Panel names label the results, so a repeated one is refused
#' @noRd
.lame_multi_pair <- function(Y_list, Xdyad_list) {
	yn <- names(Y_list)
	if (is.null(yn)) return(Xdyad_list)
	repeated <- unique(yn[nzchar(yn) & !is.na(yn) & duplicated(yn)])
	if (length(repeated)) {
		.lame_abort(c(
			"The panels of {.arg Y_list} must have distinct names.",
			"x" = "Repeated: {.val {repeated}}."
		), class = c("lame_multi_panel_names", "lame_bad_argument"))
	}
	xn <- names(Xdyad_list)
	if (is.null(xn) || !any(nzchar(xn) & xn %in% yn)) return(Xdyad_list)
	if (anyDuplicated(xn) || !setequal(xn, yn) || anyNA(yn) || !all(nzchar(yn))) {
		unmatched <- c(setdiff(yn, xn), setdiff(xn, yn))
		.lame_abort(c(
			"{.arg Y_list} and {.arg Xdyad_list} share some names and not others, so the panels cannot be paired with their covariates.",
			"x" = if (length(unmatched)) "Without a partner: {.val {unmatched}}." else "Some names are empty or repeated.",
			"i" = "Give both lists the same names (they are then paired by name), or leave the names off {.arg Xdyad_list} (they are then paired by position)."
		), class = c("lame_multi_panel_names", "lame_bad_argument"))
	}
	Xdyad_list[yn]
}

.lame_multi_warn_not_pooled <- function(pooled, panel_names) {
	if (all(pooled)) return(invisible(NULL))
	K <- length(pooled)
	out <- unname(which(!pooled))
	label <- if (!is.null(panel_names) && all(nzchar(panel_names[out]))) panel_names[out] else as.character(out)
	cli::cli_warn(c(
		if (any(pooled)) {
			"The shared coefficients pool {sum(pooled)} of the {K} panels: {cli::qty(length(label))}panel{?s} {.val {label}} stored fewer than two draws."
		} else {
			"No panel stored two draws, so there are no shared coefficients; the panel fits are in {.code $fits}."
		},
		"i" = "Continue a panel's chains with {.fn lame_resume}, or call {.fn lame_multi} again with a larger {.arg max_seconds} or a shorter {.arg burn}."
	), class = "lame_multi_not_pooled", panels = out)
	invisible(NULL)
}

# the precision-weighted pool of the panels' coefficient draws: `zero` is the shape of one panel's
# summary, `mean_of` and `var_of` its posterior mean and variance from the draws
.lame_multi_pool <- function(BETA_k, K, zero, mean_of, var_of) {
	mean_out <- zero
	w_sum <- zero
	for (k in seq_len(K)) {
		means_k <- mean_of(BETA_k[[k]])
		vars_k <- var_of(BETA_k[[k]])
		prec_k <- 1 / pmax(vars_k, 1e-8)
		mean_out <- mean_out + prec_k * means_k
		w_sum <- w_sum + prec_k
	}
	list(
		mean = mean_out / pmax(w_sum, 1e-8),
		var = 1 / pmax(w_sum, 1e-8)
	)
}

# the lame_multi object, with the call and the data it was given, for update()
.lame_multi_finish <- function(res, call, call_values) {
	class(res) <- c("lame_multi", "list")
	res$call <- call
	res$call_values <- call_values
	res$data_print <- tryCatch(.lame_data_print(call_values[intersect(c("Y_list", "Xdyad_list"), names(call_values))]), error = .lame_halt_through(function(e) NULL))
	res
}

#' Print method for lame_multi
#' @param x A \code{lame_multi} object.
#' @param compact logical; the print has one form, which both values give.
#' @param digits Number of significant digits.
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#' @return \code{x}, invisibly. Called for its side effect of printing a
#'   summary of the pooled multi-panel fit.
#' @export
#' @method print lame_multi
print.lame_multi <- function(x, compact = TRUE, digits = 3, ...) {
	.lame_refuse_dots(list(...), "print")
	# argument checks (R/check_args.R)
	.chk_flag(compact)
	.chk_digits(digits)
	.lame_cli_stdout({
		cli::cli_h2("Multi-panel lame fit (K = {.val {x$K}})")
		# the panels the shared coefficients pool: all of them, but for those that stored no draws
		n_pooled <- if (is.logical(x$pooled)) sum(x$pooled) else x$K
		if (n_pooled == 0L) {
			cli::cli_text("No panel stored two draws, so there are no shared coefficients; the panel fits are in {.code $fits}.")
		} else {
			if (n_pooled < x$K) cli::cli_text("The shared coefficients pool {n_pooled} of the {x$K} panels (the rest stored fewer than two draws).")
			cli::cli_text(cli::col_grey(paste0(
				"Information-form pooled posterior. Joint variance shrinks by ",
				"~ 1/K when panels share beta; observed ratio var_shared / avg_panel = ",
				round(x$var_shrinkage, 3),
				" (expected ~ ",
				round(1 / n_pooled, 3),
				")."
			)))
			if (length(dim(x$beta_shared)) == 2L) {
				cli::cli_text("Shared beta posterior mean (p x T):")
			} else {
				cli::cli_text("Shared beta posterior mean (p):")
			}
			cli::cli_verbatim(utils::capture.output(print(round(x$beta_shared, digits))))
			cli::cli_text("")
			cli::cli_text("Shared beta posterior SE:")
			cli::cli_verbatim(utils::capture.output(print(round(x$beta_shared_se, digits))))
		}
	})
	invisible(x)
}

# moving coefficients (dynamic_beta) are pooled period by period, so every panel needs the same number
# of periods; `n_periods` holds each panel's count (NA where it cannot be read before the fit)
.lame_multi_period_check <- function(n_periods, call = parent.frame()) {
	known <- n_periods[!is.na(n_periods)]
	if (length(unique(known)) <= 1L) return(invisible(NULL))
	.lame_abort(c(
		"{.fn lame_multi} with {.arg dynamic_beta} pools the coefficients period by period, so every panel needs the same number of periods.",
		"i" = "The panels hold {.val {n_periods}} periods.",
		"i" = "Give every panel the same periods, or leave {.arg dynamic_beta} out to pool one coefficient vector."
	), class = c("lame_multi_periods", "lame_bad_argument"), call = call)
}

# the call of lame_multi() with the arguments of lame() under their full names, as R completes a
# shortened name; NULL when every name is given in full
.lame_multi_full_names <- function(mc) {
	given <- names(mc)
	if (is.null(given)) return(NULL)
	dots <- which(nzchar(given) & !given %in% c("Y_list", "Xdyad_list"))
	full <- names(formals(lame))[pmatch(given[dots], names(formals(lame)))]
	short <- !is.na(full) & full != given[dots]
	if (!any(short)) return(NULL)
	names(mc)[dots[short]] <- full[short]
	mc
}

# the names of the dyadic covariates of one panel of lame_multi(), as lame() names its coefficients
# (`<name>_dyad`, the default names where the slices carry none): a list of period arrays, a list of
# per-period named lists of matrices, an actor x actor x covariate x period array; NULL for a form
# read only by lame() (its fit is checked after the fits)
.lame_multi_dyad_names <- function(x) {
	if (is.null(x)) return(character(0))
	x <- .lame_plain_data(.lame_array_periods(x))
	if (!is.list(x) || is.data.frame(x) || !is.null(dim(x)) || !length(x)) return(NULL)
	one <- x[[1L]]
	if (is.list(one) && !is.data.frame(one) && is.null(dim(one))) {
		if (!length(one) || is.null(names(one)) || !all(nzchar(names(one)))) return(NULL)
		return(.lame_apply_suffix(names(one), "dyad"))
	}
	if (!(is.numeric(one) || is.logical(one))) return(NULL)
	p <- if (is.matrix(one)) 1L else if (length(dim(one)) == 3L) dim(one)[3L] else return(NULL)
	nm <- if (length(dim(one)) == 3L) dimnames(one)[[3L]] else NULL
	.lame_apply_suffix(nm %||% .lame_default_cov_names(p, "dyad"), "dyad")
}

# lame_multi() pools one coefficient vector by name: every panel holds the same set (R109)
.lame_multi_coef_check <- function(coef_names) {
	ref <- coef_names[[1L]]
	same <- vapply(coef_names, function(x) length(x) == length(ref) && !anyDuplicated(x) && setequal(x, ref), logical(1L))
	if (all(same)) return(invisible(TRUE))
	.lame_abort(c(
		"{.fn lame_multi} pools one coefficient vector over the panels, so every panel needs the same coefficients.",
		"i" = "The panels hold: {paste(vapply(coef_names, function(x) paste(x, collapse = ', '), character(1L)), collapse = ' | ')}.",
		"i" = "Give every panel the same covariates, named alike; their order may differ."
	), class = c("lame_multi_coefficients", "lame_bad_argument"), call = NULL)
}
