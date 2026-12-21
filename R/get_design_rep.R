#' Create design array for replicate data
#'
#' @usage get_design_rep(Y, Xdyad, Xrow, Xcol, actorSet, intercept, n, N, pr, pc, pd,
#' symmetric = FALSE)
#' @param Y dependent variable in array format
#' @param Xdyad dyadic covariates in array format
#' @param Xrow sender covariates in array format
#' @param Xcol receiver covariates in array format
#' @param actorSet vector of actors
#' @param intercept logical indicating whether to include intercept
#' @param n number of actors
#' @param N number of replicates
#' @param pr number of receiver covariates
#' @param pc number of sender covariates
#' @param pd number of dyadic covariates
#' @param symmetric logical; in a symmetric network a dyad has one covariate
#' value, so a dyad is unobserved in a period when the dyadic covariate of
#' either of its two cells is missing (\code{\link{lame}} fills a hole in one
#' triangle from the other before the design is built, so only a dyad missing
#' in both reaches this rule)
#' @return returns list of design array values necessary for ame_repL, plus
#' \code{intercept}: the intercept flag actually used (FALSE when the
#' covariates span a constant across the observed panel). A cell whose
#' covariate is missing is set to \code{NA} in the returned \code{Y} and its
#' design value to 0.
#' @author Shahryar Minhas
#'
#' @keywords internal
#' @noRd
get_design_rep <- function(
	Y = Y,
	Xdyad,
	Xrow,
	Xcol,
	actorSet,
	intercept,
	n,
	N,
	pr,
	pc,
	pd,
	symmetric = FALSE
) {

	# covariate slices, before the panel-wide intercept decision
	Xt_list <- vector("list", N)
	for (t in 1:N) {
		# keep the covariate-name dimension when there is a single covariate
		xr <- .lame_node_slice(Xrow, t, n)
		xc <- .lame_node_slice(Xcol, t, n)
		xd <- if (is.null(Xdyad)) NULL else Xdyad[, , , t]
		if (!is.null(xd) && length(dim(xd)) == 2L) {
			xd <- array(
				xd,
				c(n, n, 1),
				dimnames = list(NULL, NULL, dimnames(Xdyad)[[3]])
			)
		}
		Xt_list[[t]] <- design_array_listwisedel(xr, xc, xd, n)
	}

	# the intercept is redundant only if the whole panel design spans it
	keep_int <- isTRUE(as.logical(intercept)) &&
		!.lame_panel_intercept_redundant(Xt_list, Y)
	if (isTRUE(as.logical(intercept)) && !keep_int) {
		cli::cli_inform(c(
			"i" = "The covariates are collinear with the intercept across the observed panel.",
			"i" = "The intercept is dropped; the covariates carry the level."
		), class = "lame_intercept_collinear")
	}

	X <- array(dim = c(n, n, pr + pc + pd + keep_int, N))
	for (t in 1:N) {
		Xt <- Xt_list[[t]]

		# apply the panel-wide intercept decision to every slice
		if (keep_int) {
			tmp <- array(
				dim = dim(Xt) + c(0, 0, 1),
				dimnames = list(NULL, NULL, c('intercept', dimnames(Xt)[[3]]))
			)
			tmp[, , 1] <- 1 ; tmp[, , -1] <- Xt
			Xt <- tmp
		}

		X[, , , t] <- Xt
	}
	if ((pr + pc + pd + keep_int) > 0) {
		dimnames(X) <- list(actorSet, actorSet, dimnames(Xt)[[3]], dimnames(Y)[[3]])
	}
	dimnames(X)[[4]] <- dimnames(Y)[[3]]

	# NAs in the design array become NAs in Y
	if ((pr + pc + pd) > 0) {
		for (t in 1:N) {
			for (p in 1:dim(X)[3]) {
				na_mat <- X[, , p, t] ; na_mat[!is.na(na_mat)] <- 1 ; na_mat[is.nan(na_mat)] <- NA
				Y[, , t] <- Y[, , t] * na_mat
			}
		} ; rm(na_mat)
		# a symmetric dyad has one covariate value, so a missing value in either cell leaves it unobserved
		if (isTRUE(symmetric)) {
			for (tt in 1:N) {
				miss <- rowSums(is.na(X[, , , tt, drop = FALSE]), dims = 2L) > 0
				both <- miss | t(miss)
				if (any(both)) { Yt <- Y[, , tt] ; Yt[both] <- NA ; Y[, , tt] <- Yt }
			}
		}
	}

	# a missing value of the design array takes its covariate's average over the observed ties of its
	# period (.lame_cov_fill)
	X <- .lame_cov_fill(X, "dyad", seen = !is.na(Y), one_mode = TRUE)

	# design array transformations for the beta update
	Xlist <- lapply(1:N, function(t) { array(X[, , , t], dim = dim(X)[1:3], dimnames = dimnames(X)[1:3]) })
	xxLong <- if ((pr + pc + pd + keep_int) > 0) .lame_design_cross(X, Y) else NULL

	return(
		list(
			Y = Y,
			X = X,
			Xlist = Xlist,
			xxLong = xxLong,
			intercept = keep_int
		)
	)
}

# whether the covariates span a constant on the observed panel, reducing one
# period at a time by an orthogonal transformation to bound memory
# the cross products of the one-mode design of every period (coefficients x coefficients x periods); the
# coefficient prior reads the cells that hold an outcome (.lame_prior_cross)
.lame_design_cross <- function(X, Y) {
	N <- dim(X)[4L]
	mXLong <- apply(X, c(3, 4), c)
	xxLong <- array(apply(mXLong, 3, function(x) { t(x) %*% x }), dim = c(dim(X)[3], dim(X)[3], N))
	for (t in seq_len(N)) {
		xxLong[, , t] <- .lame_prior_cross(
			matrix(mXLong[, , t], ncol = dim(X)[3]),
			.lame_cells_without_outcome(.lame_period_cells(Y, t)),
			matrix(xxLong[, , t], dim(X)[3])
		)
	}
	xxLong
}

# TRUE when the covariates of a panel (a list of n_row x n_col x p arrays) span the constant over the
# observed cells, so that an intercept beside them has no coefficient of its own
.lame_panel_intercept_redundant <- function(xlist, y) {
	p <- dim(xlist[[1L]])[3L]
	if (p == 0L) return(FALSE)
	seen <- !is.na(y)
	if (length(dim(seen)) == 2L) seen <- array(seen, c(dim(seen), 1L))
	mom <- .lame_design_moments(xlist, seen)
	m <- mom[, "mean"]; s <- mom[, "sd"]
	if (anyNA(m)) return(FALSE)
	flat <- !is.finite(s) | s <= 0
	# a covariate constant over the observed cells, away from zero, is the intercept
	if (any(flat & m != 0)) return(TRUE)
	s[flat] <- 1
	red <- .lame_design_blocks(.lame_design_to_unit(xlist, m, s), y, p)
	if (is.null(red$r)) return(FALSE)
	# the covariates span the constant when a combination of their deviations vanishes while the same
	# combination of their means does not: measured from the means in units of the spreads, so neither
	# the zero nor the unit of a covariate decides
	sv <- svd(red$r, nu = 0L)
	gone <- seq_len(p) > length(sv$d) | c(sv$d, numeric(p))[seq_len(p)] <= 1e-7 * max(sv$d)
	if (!any(gone)) return(FALSE)
	w <- m / (s * red$scale)
	any(abs(crossprod(sv$v[, gone, drop = FALSE], w)) > 1e-7 * sqrt(sum(w^2)))
}

# the n x p node covariates of period t of a panel (n x p x T), a matrix with its covariate names also
# when p is one; NULL stays NULL
.lame_node_slice <- function(X, t, n) {
	x <- if (is.null(X)) NULL else X[, , t]
	if (!is.null(x) && is.null(dim(x))) {
		x <- matrix(x, n, 1, dimnames = list(NULL, dimnames(X)[[2]]))
	}
	x
}
