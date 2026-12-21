#' Assemble the dyadic design socioarray for an AME model
#'
#' Stacks the row, column and dyadic covariates into a single \eqn{n \times n
#' \times p} array in which slice \eqn{k} holds the dyad-level values of the
#' \eqn{k}th predictor. A sender attribute is broadcast down the rows, a
#' receiver attribute is broadcast across the columns, and a dyadic covariate
#' is copied verbatim. An intercept slice of ones is prepended unless it is
#' switched off; the fits drop a constant predictor beside it before this
#' (R/empty_actors.R) and refuse a collinear set (R/design_rank.R).
#'
#' @usage design_array(Xrow=NULL,Xcol=NULL,Xdyad=NULL,intercept=TRUE,n,warn=TRUE,Y=NULL)
#' @param Xrow an n x pr matrix of row (sender) covariates
#' @param Xcol an n x pc matrix of column (receiver) covariates
#' @param Xdyad an n x n x pd array of dyadic covariates
#' @param intercept logical; prepend a constant slice of ones
#' @param n number of rows/columns
#' @param warn logical; warn when missing covariate values are filled with
#'   their covariate's average (default \code{TRUE}). Set \code{FALSE} when
#'   the caller has already propagated the missingness into the response.
#' @param Y the n x n network, when at hand: the averages that fill missing
#'   covariate values run over its observed ties
#' @return an n x n x (pr+pc+pd+intercept) 3-way array
#' @author lame authors
#' @keywords internal
#' @noRd
design_array <- function(Xrow = NULL, Xcol = NULL, Xdyad = NULL, intercept = TRUE, n, warn = TRUE, Y = NULL) {

	# coerce data frames first, since length() of a data frame counts columns
	if (!is.null(Xrow) && is.data.frame(Xrow)) Xrow <- as.matrix(Xrow)
	if (!is.null(Xcol) && is.data.frame(Xcol)) Xcol <- as.matrix(Xcol)

	# collect n x n covariate layers and their labels, then build the array once
	layers <- vector("list", 0L)
	row_labels <- col_labels <- dyad_labels <- character(0L)

	# row covariates: entry (i, j) carries actor i's value
	if (!is.null(Xrow)) {
		node <- .lame_node_layers(Xrow, n, "row")
		layers <- c(layers, node$layers)
		row_labels <- node$labels
	}

	# column covariates: entry (i, j) carries actor j's value
	if (!is.null(Xcol)) {
		node <- .lame_node_layers(Xcol, n, "col")
		layers <- c(layers, node$layers)
		col_labels <- node$labels
	}

	# dyadic covariates enter as they are
	if (!is.null(Xdyad)) {
		dnms <- dimnames(Xdyad)[[3L]]
		Xd <- if (length(dim(Xdyad)) == 3L) Xdyad else array(Xdyad, dim = c(n, n, 1L))
		pd <- dim(Xd)[3L]
		if (is.null(dnms)) dnms <- .lame_default_cov_names(pd, "dyad")
		for (k in seq_len(pd)) {
			layers <- c(layers, list(Xd[, , k]))
		}
		dyad_labels <- .lame_apply_suffix(dnms, "dyad")
	}

	p <- length(layers)
	if (p > 0L) {
		X <- array(unlist(layers, use.names = FALSE), dim = c(n, n, p))
	} else {
		X <- array(numeric(0L), dim = c(n, n, 0L))
	}

	use_intercept <- isTRUE(intercept)

	if (use_intercept) {
		ones <- array(1, dim = c(n, n, 1L))
		if (p > 0L) {
			X <- array(c(as.vector(ones), as.vector(X)), dim = c(n, n, p + 1L))
		} else {
			X <- ones
		}
	}
	labels <- .design_coef_order(use_intercept, row_labels, col_labels, dyad_labels)

	# predictor names go on the third dimension only
	np <- dim(X)[3L]
	if (np >= 1L) dimnames(X)[[3L]] <- labels

	# a missing value takes its covariate's average over the observed ties (.lame_cov_fill); the
	# warning is for missing off-diagonal values only
	if (anyNA(X)) {
		if (warn) {
			n_missing <- sum(is.na(X))
			n_diag <- sum(is.na(apply(X, 3L, diag)))
			if (n_missing > n_diag && getOption("lame.warn.na", TRUE)) {
				cli::cli_warn("Replacing NAs in design matrix with their covariate's average")
			}
		}
		X <- .lame_cov_fill(X, "dyad", seen = if (is.matrix(Y) && nrow(Y) == n && ncol(Y) == n) !is.na(Y), one_mode = TRUE)
	}

	X
}

#' The n x n layers of the node covariates of one margin, and their labels
#'
#' Row covariates (`kind` "row") give entry (i, j) actor i's value, column covariates ("col") actor j's.
#' @return list of layers (one matrix per covariate) and labels
#' @keywords internal
#' @noRd
.lame_node_layers <- function(X, n, kind) {
	X <- as.matrix(X)
	nms <- colnames(X)
	if (is.null(nms)) nms <- .lame_default_cov_names(ncol(X), kind)
	byrow <- identical(kind, "col")
	layers <- lapply(seq_len(ncol(X)), function(k) matrix(X[, k], n, n, byrow = byrow))
	list(layers = layers, labels = .lame_apply_suffix(nms, kind))
}

#' The coefficient labels of a design in the samplers' order
#'
#' The intercept (when `intercept`), then the row, the column and the dyadic covariates: the order of the
#' slices of design_array() and of the coefficients of ame() and lame(), which the fast fits report too
#' (.ae_sampler_coef_names).
#' @keywords internal
#' @noRd
.design_coef_order <- function(intercept, row_labels, col_labels, dyad_labels) {
	c(if (isTRUE(intercept)) "intercept", row_labels, col_labels, dyad_labels)
}

#' Propagate covariate missingness into the response
#'
#' For an AME fit, a dyad whose covariate value is missing cannot contribute a
#' covariate-coefficient observation. Rather than silently imputing the missing
#' covariate as 0 (which biases the coefficient when the covariate is not
#' mean-centred), the cell is treated as an unobserved tie and handled by data
#' augmentation. This helper sets the affected \code{Y} cells to \code{NA}: the
#' row of a sender whose covariate is missing, the column of a receiver whose
#' covariate is missing, and each cell with a missing dyadic covariate.
#' \code{\link{ame}} uses it for unipartite and bipartite networks;
#' \code{\link{lame}} does the same per period (see \code{\link{get_design_rep}}).
#'
#' @param Y an n_row x n_col response matrix.
#' @param Xrow,Xcol,Xdyad row, column and dyadic covariates (or \code{NULL}).
#'   A 2-D \code{Xdyad} is one n_row x n_col covariate.
#' @param symmetric logical; in a symmetric network a dyad has one covariate
#'   value, so a dyad is unobserved when the dyadic covariate of either of its
#'   two cells is missing (the node covariates already act on a row and its
#'   column together). \code{\link{ame}} and \code{\link{lame}} first fill a
#'   hole in one triangle from the other, so only a dyad missing in both
#'   triangles reaches this rule.
#' @return \code{Y} with covariate-missing cells set to \code{NA}.
#' @noRd
.ame_propagate_cov_na <- function(
	Y,
	Xrow = NULL,
	Xcol = NULL,
	Xdyad = NULL,
	symmetric = FALSE
) {
	if (!is.null(Xrow)) {
		Xr <- as.matrix(Xrow)
		bad <- which(!stats::complete.cases(Xr))
		if (length(bad)) Y[bad, ] <- NA
	}
	if (!is.null(Xcol)) {
		Xc <- as.matrix(Xcol)
		bad <- which(!stats::complete.cases(Xc))
		if (length(bad)) Y[, bad] <- NA
	}
	if (!is.null(Xdyad)) {
		Xd <- if (length(dim(Xdyad)) == 3L) Xdyad else
			array(Xdyad, dim = c(nrow(Y), ncol(Y), 1L))
		miss <- rowSums(is.na(Xd), dims = 2L) > 0
		if (isTRUE(symmetric) && nrow(Y) == ncol(Y)) miss <- miss | t(miss)
		Y[miss] <- NA
	}
	Y
}

# shared note for cells made unobserved by missing covariates
.lame_inform_cov_na <- function(n_cov_na) {
	if (!is.null(n_cov_na) && n_cov_na > 0L && getOption("lame.warn.na", TRUE)) {
		cli::cli_inform(c(
			"i" = "{n_cov_na} {.arg Y} cell{?s} had a missing covariate and {?is/are} treated as unobserved.",
			"i" = "The covariate coefficients are estimated from the complete dyads only."
		))
	}
	invisible(NULL)
}

# a symmetric dyad has one value: a cell missing in one triangle takes the value of its mirror cell.
# x is n x n, or n x n x ... (each slice); returns the filled array and the number of cells filled
.lame_mirror_holes <- function(x) {
	d <- dim(x)
	if (length(d) < 2L || d[1L] != d[2L]) return(list(x = x, n_fill = 0L))
	flip <- aperm(x, c(2L, 1L, seq_along(d)[-(1:2)]))
	hole <- is.na(x) & !is.na(flip)
	n_fill <- sum(hole)
	if (n_fill > 0L) x[hole] <- flip[hole]
	list(x = x, n_fill = n_fill)
}

# the network of a symmetric one-mode fit, on every route: a matrix, an n x n x T array or a list of
# matrices (one per period). a dyad observed in one cell only (one triangle given, or holes in either)
# has that value in both cells; a dyad whose two observed cells differ is refused
.lame_symmetric_y <- function(Y, call = parent.frame()) {
	if (is.list(Y) && !is.data.frame(Y) && is.null(dim(Y))) {
		Y[] <- lapply(Y, .lame_symmetric_y, call = call)
		return(Y)
	}
	if (!(is.numeric(Y) || is.logical(Y))) return(Y)
	d <- dim(Y)
	if (length(d) < 2L || d[1L] != d[2L]) return(Y)
	off <- Y - aperm(Y, c(2L, 1L, seq_along(d)[-(1:2)]))
	off_max <- if (any(is.finite(off))) max(abs(off[is.finite(off)])) else 0
	# against the size of the response, whatever its unit
	if (off_max > 1e-8 * max(abs(Y[is.finite(Y)]), .Machine$double.xmin)) {
		.lame_abort(c(
			"{.arg symmetric} = TRUE, but {.arg Y} is not symmetric (max |Y - t(Y)| = {signif(off_max, 4)}).",
			"i" = "Symmetrize every period (e.g. {.code (y + t(y)) / 2}) or set {.arg symmetric} = FALSE."
		), class = c("lame_not_symmetric", "lame_bad_argument"), call = call)
	}
	.lame_mirror_holes(Y)$x
}

# fill a dyadic covariate missing in one triangle from the other triangle;
# x is n x n x p, or n x n x p x t for a panel
.lame_fill_symmetric_dyadic <- function(x) {
	d <- dim(x)
	if (length(d) < 3L || d[1L] != d[2L]) return(x)
	filled <- .lame_mirror_holes(x)
	x <- filled$x
	n_fill <- filled$n_fill
	if (n_fill > 0L) {
		if (getOption("lame.warn.na", TRUE)) {
			cli::cli_inform(
				c(
					"i" = "{n_fill} {.arg Xdyad} value{?s} missing in one triangle {?was/were} filled from the other triangle.",
					"i" = "A symmetric dyad has one covariate value."
				),
				class = "lame_symmetric_xdyad_fill"
			)
		}
	}
	x
}

# refuse a dyadic covariate slice that is not symmetric under a symmetric fit;
# x is n x n x p, or n x n x p x t for a panel
.lame_check_symmetric_xdyad <- function(x) {
	d <- dim(x)
	if (length(d) < 3L || d[1L] != d[2L]) return(invisible(NULL))
	off <- abs(x - aperm(x, c(2L, 1L, seq_along(d)[-(1:2)])))
	# against the size of each covariate, whatever its unit
	size <- apply(x, 3L, function(v) if (any(is.finite(v))) max(abs(v[is.finite(v)])) else 0)
	bad <- !is.na(off) & off > 1e-8 * size[slice.index(off, 3L)]
	if (!any(bad)) return(invisible(NULL))
	asym <- which(apply(bad, 3L, any))
	slice_nms <- dimnames(x)[[3L]] %||% paste0("k=", seq_len(d[3L]))
	panel <- length(d) == 4L
	where <- ""
	if (panel) {
		first <- which(apply(bad, 4L, any))[1L]
		where <- paste0(" (first in period ", dimnames(x)[[4L]][first] %||% first, ")")
	}
	fix <- if (panel) {
		"e.g. {.code Xdyad[[t]][, , k] <- (Xdyad[[t]][, , k] + t(Xdyad[[t]][, , k])) / 2} in every period"
	} else {
		"e.g. {.code Xdyad[, , k] <- (Xdyad[, , k] + t(Xdyad[, , k])) / 2}"
	}
	.lame_abort(
		c(
			"{.arg symmetric} = TRUE, but {length(asym)} {.arg Xdyad} slice{?s} {.val {slice_nms[asym]}} {?is/are} not symmetric{where}.",
			"i" = paste0(
				"A symmetric fit needs a symmetric regression term. Replace each such slice by {.code (X + t(X)) / 2}, ",
				fix,
				", or set {.arg symmetric} = FALSE."
			)
		),
		class = "lame_symmetric_xdyad"
	)
}

# node covariates of a symmetric model: every column of Xrow, then every column of Xcol that
# does not repeat a column of Xrow (the same missing cells and values equal to a relative 1e-10
# in every period); each enters as beta * (x_i + x_j). Xrow and Xcol are NULL or lists of
# per-period numeric node matrices already aligned to the actors. Returns the merged per-period
# matrices `X`, named by unique `stems` (`<stem>_node` names the coefficient), and `changed`,
# whether X differs from Xrow as given: Xcol adds a covariate or two names had to be made unique
.lame_symmetric_node_covariates <- function(Xrow, Xcol) {
	as_list <- function(X) if (is.null(X)) NULL else lapply(X, as.matrix)
	Xrow <- as_list(Xrow)
	Xcol <- as_list(Xcol)
	ref <- if (is.null(Xrow)) Xcol else Xrow
	Tt <- length(ref)
	pr <- if (is.null(Xrow)) 0L else ncol(Xrow[[1L]])
	pc <- if (is.null(Xcol)) 0L else ncol(Xcol[[1L]])
	same_column <- function(a, b) {
		a <- as.numeric(a); b <- as.numeric(b)
		na <- is.na(a)
		if (!identical(na, is.na(b))) return(FALSE)
		if (all(na)) return(TRUE)
		all(abs(a[!na] - b[!na]) <= 1e-10 * max(abs(a[!na]), abs(b[!na])))
	}
	same <- function(k, i) all(vapply(seq_len(Tt), function(t) {
		same_column(Xcol[[t]][, k], Xrow[[t]][, i])
	}, logical(1L)))
	extra <- which(vapply(seq_len(pc), function(k) {
		!any(vapply(seq_len(pr), function(i) same(k, i), logical(1L)))
	}, logical(1L)))
	# the names a period gives, the same in every period that names its columns
	names_of <- function(X, p) {
		nms <- NULL
		for (m in X) if (!is.null(colnames(m))) { nms <- colnames(m); break }
		if (is.null(nms)) nms <- rep("", p)
		nms[is.na(nms)] <- ""
		nms
	}
	# the covariate's own name, as the samplers turn `<name>_row` into `<name>_node`
	stem <- function(nms, default) {
		out <- sub("_node$", "", .lame_node_name(.lame_apply_suffix(nms, "row")))
		out[!nzchar(nms)] <- default[!nzchar(nms)]
		out
	}
	given <- c(
		stem(names_of(Xrow, pr), .lame_default_cov_names(pr, "node")),
		stem(names_of(Xcol, pc)[extra], paste0("Xnode", pr + seq_along(extra)))
	)
	stems <- make.unique(given)
	X <- lapply(seq_len(Tt), function(t) {
		m <- cbind(
			if (pr > 0L) Xrow[[t]],
			if (length(extra)) Xcol[[t]][, extra, drop = FALSE]
		)
		dimnames(m) <- list(rownames(ref[[t]]), stems)
		m
	})
	names(X) <- names(ref)
	list(X = X, stems = stems, changed = length(extra) > 0L || !identical(stems, given))
}
