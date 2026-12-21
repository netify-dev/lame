#' Validate input data format for lame function
#'
#' Internal validation function that checks the format and consistency of input
#' data for longitudinal AME models. Ensures that network data and covariates
#' are properly formatted as lists with consistent dimensions across time periods.
#'
#' @usage check_format(Y, Xdyad=NULL, Xrow=NULL, Xcol=NULL)
#' @param Y a list of T network matrices, where T is the number of time periods.
#' Each element should be an n x m matrix representing the network at time t.
#' @param Xdyad an optional list of T dyadic covariates. Each element can be
#' either an n x m matrix (single covariate) or an n x m x p array (p covariates).
#' Must have the same length as Y if provided.
#' @param Xrow an optional list of T matrices of row/sender covariates.
#' Each element should be an n x pr matrix where pr is the number of row covariates.
#' Must have the same length as Y if provided.
#' @param Xcol an optional list of T matrices of column/receiver covariates.
#' Each element should be an m x pc matrix where pc is the number of column covariates.
#' Must have the same length as Y if provided.
#'
#' @details
#' Validates input data for longitudinal network analysis:
#' \itemize{
#'   \item Verifying Y is a non-empty list of matrices
#'   \item Checking that all covariates (if provided) are lists of appropriate length
#'   \item Validating data types for all elements
#' }
#'
#' The function uses informative error messages via the cli package to help
#' users identify and correct data formatting issues.
#'
#' @return Invisible TRUE if all checks pass. Throws an error with an informative
#' message if any validation fails.
#'
#' @note This is an internal function primarily used by \code{lame()} but exported
#' for advanced users who want to validate their data before model fitting.
#'
#' @examples
#' n <- 12
#' Y <- lapply(1:3, function(t) matrix(rnorm(n * n), n, n))
#' check_format(Y)
#'
#' @author Cassy Dorff, Shahryar Minhas, Tosin Salau
#'
#'
#' @keywords internal
#' @noRd
check_format <- function(Y, Xdyad = NULL, Xrow = NULL, Xcol = NULL) {

	# validate Y
	if (!is.list(Y)) {
		.lame_abort(c(
			"Y must be a list of matrices.",
			"i" = "Received object of class {class(Y)[1]}."
		))
	}

	if (length(Y) == 0) {
		.lame_abort("Y must contain at least one matrix.")
	}

	for (t in seq_along(Y)) {
		if (!is.matrix(Y[[t]]) && !is.array(Y[[t]])) {
			.lame_abort(c(
				"All elements of Y must be matrices.",
				"i" = "Y[[{t}]] is of class {class(Y[[t]])[1]}."
			))
		}
	}

	N <- length(Y)

	# validate Xdyad, Xrow and Xcol: a list with one element per period
	.check_cov_list(Xdyad, "Xdyad", N, dyadic = TRUE)
	.check_cov_list(Xrow, "Xrow", N, dyadic = FALSE)
	.check_cov_list(Xcol, "Xcol", N, dyadic = FALSE)

	# covariate dimensions must match Y
	for (t in seq_along(Y)) {
		nr <- nrow(Y[[t]])
		nc <- ncol(Y[[t]])
		if (!is.null(Xdyad) && !is.null(Xdyad[[t]])) {
			xd <- Xdyad[[t]]
			if (nrow(xd) != nr || ncol(xd) != nc) {
				.lame_abort(c(
					"Xdyad dimensions must match Y at each time period.",
					"i" = "Y[[{t}]] is {nr} x {nc}, but Xdyad[[{t}]] is {nrow(xd)} x {ncol(xd)}."
				))
			}
		}
		.check_cov_rows(Xrow, "Xrow", t, nr, "row")
		.check_cov_rows(Xcol, "Xcol", t, nc, "column")
	}

	# covariate counts must agree across periods: list_to_array() sizes the array
	# from period 1 and fills every period positionally
	.cov_count <- function(x, dyadic) {
		d <- dim(x)
		if (dyadic) {
			if (length(d) == 3L) d[3L] else 1L
		} else {
			if (length(d) >= 2L) d[2L] else 1L
		}
	}
	for (nm in c("Xdyad", "Xrow", "Xcol")) {
		lst <- switch(nm, Xdyad = Xdyad, Xrow = Xrow, Xcol = Xcol)
		if (is.null(lst)) next
		idx <- which(!vapply(lst, is.null, logical(1)))
		if (length(idx) < 2L) next
		dyadic <- identical(nm, "Xdyad")
		cnt <- vapply(lst[idx], .cov_count, numeric(1), dyadic = dyadic)
		bad <- which(cnt != cnt[1L])
		if (length(bad) > 0L) {
			.lame_abort(c(
				"{.arg {nm}} must carry the same number of covariates in every period.",
				"i" = "Period {idx[1]} has {cnt[1]}, but period {idx[bad[1]]} has {cnt[bad[1]]}.",
				"i" = "Every period carries the same covariates; pad an unobserved covariate with {.val NA} rather than dropping it."
			))
		}
		# a covariate is matched across periods by its name: a name that stands for two covariates is
		# refused here; the word on a period read in the order given comes where the periods are stacked
		.lame_cov_names_check(lst[idx], nm, dyadic, quiet = TRUE)
	}

	# periods of different sizes are aligned by actor names (documented under Y in lame())
	invisible(TRUE)
}

# check_format(): `x` (Xdyad, Xrow or Xcol) is NULL or a list with one element per period of `Y`,
# each a matrix or array (dyadic, never NULL) or a matrix or data frame (nodal, NULL allowed)
#' @noRd
.check_cov_list <- function(x, nm, N, dyadic, call = parent.frame()) {
	if (is.null(x)) return(invisible(NULL))
	e <- new.env(parent = baseenv())
	e$cls <- class(x)[1]
	e$N <- N
	e$len <- length(x)
	if (!is.list(x)) {
		.lame_abort(c(
			paste0(nm, " must be NULL or a list of ", if (dyadic) "matrices/arrays" else "matrices", "."),
			"i" = "Received object of class {cls}."
		), call = call, .envir = e)
	}
	if (length(x) != N) {
		.lame_abort(c(
			paste0(nm, " must have the same length as Y."),
			"i" = paste0("Y has {N} time periods, but ", nm, " has {len}.")
		), class = "lame_bad_argument", call = call, .envir = e)
	}
	for (t in seq_along(x)) {
		e$t <- t
		e$cls <- class(x[[t]])[1]
		# every period carries the same dyadic covariates
		if (dyadic && is.null(x[[t]])) {
			.lame_abort(c(
				paste0(nm, "[[{t}]] is NULL; every period needs its dyadic covariate array."),
				"i" = "Supply an array for that period; a cell with an NA covariate is treated as an unobserved tie."
			), call = call, .envir = e)
		}
		if (dyadic && !is.matrix(x[[t]]) && !is.array(x[[t]])) {
			.lame_abort(c(
				paste0("All elements of ", nm, " must be matrices or arrays."),
				"i" = paste0(nm, "[[{t}]] is of class {cls}.")
			), call = call, .envir = e)
		}
		if (!dyadic && !is.null(x[[t]]) && !is.matrix(x[[t]]) && !is.data.frame(x[[t]])) {
			.lame_abort(c(
				paste0("All non-NULL elements of ", nm, " must be matrices or data frames."),
				"i" = paste0(nm, "[[{t}]] is of class {cls}.")
			), call = call, .envir = e)
		}
	}
	invisible(NULL)
}

# check_format(): period `t` of the node covariate `x` (Xrow or Xcol) has one row per `side` of Y
#' @noRd
.check_cov_rows <- function(x, nm, t, n_y, side, call = parent.frame()) {
	if (is.null(x) || is.null(x[[t]])) return(invisible(NULL))
	xt <- x[[t]]
	if (!(is.matrix(xt) || is.data.frame(xt)) || nrow(xt) == n_y) return(invisible(NULL))
	e <- new.env(parent = baseenv())
	e$t <- t
	e$n_y <- n_y
	e$n_x <- nrow(xt)
	.lame_abort(c(
		paste0(nm, " row count must match Y ", side, " count at each time period."),
		"i" = paste0("Y[[{t}]] has {n_y} ", side, "s, but ", nm, "[[{t}]] has {n_x} rows.")
	), call = call, .envir = e)
}

# covariates far from unit scale only prompt a suggestion to rescale; returns the
# slice standard deviations. `X` is an [n, m, p] or [n, m, p, T] array or a list of [n, m, p] arrays
.lame_check_covariate_scale <- function(X, inform_sd = 1e2) {
	if (is.null(X)) return(invisible(NULL))
	slices <- if (is.list(X)) {
		nm <- dimnames(X[[1]])[[3]]
		lapply(seq_len(dim(X[[1]])[3]), function(k) unlist(lapply(X, function(a) a[, , k])))
	} else if (length(dim(X)) == 4L) {
		nm <- dimnames(X)[[3]]
		lapply(seq_len(dim(X)[3]), function(k) as.numeric(X[, , k, ]))
	} else if (length(dim(X)) == 3L) {
		nm <- dimnames(X)[[3]]
		lapply(seq_len(dim(X)[3]), function(k) as.numeric(X[, , k]))
	} else return(invisible(NULL))
	if (is.null(nm)) nm <- paste0("slice ", seq_along(slices))
	sds <- vapply(slices, function(v) stats::sd(v, na.rm = TRUE), numeric(1))
	sds[!is.finite(sds)] <- 0
	large <- which(sds > inform_sd)
	if (length(large) > 0L) {
		large_txt <- paste0(nm[large], " (sd ", signif(sds[large], 2), ")", collapse = ", ")
		cli::cli_inform(c(
			"i" = "{cli::qty(length(large))}Covariate{?s} with a large standard deviation: {large_txt}; the fit does not depend on the units, but rescaling ({.fn scale} or {.fn log}) makes the coefficients easier to read."
		))
	}
	invisible(sds)
}

# note for a directed fit whose observed dyads are all exactly symmetric
# (symmetric = TRUE fits the undirected model)
.lame_inform_symmetric_y <- function(dcor, panel = FALSE) {
	property <- if (isTRUE(dcor)) {
		paste0(
			"The residuals of reciprocal cells are equal, so the posterior of the dyadic correlation {.code rho} ",
			"concentrates near one."
		)
	} else {
		"The two equal cells of each dyad count as two observations."
	}
	what <- if (isTRUE(panel)) "Every period of {.arg Y} is exactly symmetric" else "{.arg Y} is exactly symmetric"
	cli::cli_inform(
		c(
			"i" = paste0(what, " and {.arg symmetric} = FALSE."),
			"i" = property,
			"i" = "{.code symmetric = TRUE} fits the undirected model."
		),
		class = "lame_symmetric_y_note"
	)
	invisible(NULL)
}
