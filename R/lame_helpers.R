#' Convert a graph object to a lame-ready adjacency matrix
#'
#' Convenience wrapper that takes an \pkg{igraph} or \pkg{network} object and
#' returns the kind of matrix that \code{\link{ame}} / \code{\link{lame}}
#' expect: a numeric adjacency matrix with \code{NA} on the diagonal (self-ties
#' not modelled) and (if available) actor names preserved on the row/column
#' dimnames.
#'
#' Plain matrices and data.frames are accepted too; data.frames are coerced
#' to a numeric matrix and only the diagonal is rewritten to \code{NA}. A
#' square matrix whose rows name the actors of its columns in another order
#' (as a file can give it) has its rows put in the order of its columns first,
#' so the diagonal holds each actor's tie to itself.
#'
#' @param x an \code{igraph}, \code{network}, \code{matrix}, or
#'   \code{data.frame} representing an adjacency / sociomatrix.
#' @param na_diag logical: replace the diagonal with \code{NA}? Defaults to
#'   \code{TRUE} for square (unipartite) matrices and is ignored for
#'   rectangular (bipartite) matrices.
#' @return A numeric matrix suitable to pass as \code{Y} to
#'   \code{\link{ame}} / \code{\link{lame}}.
#' @examples
#' # plain matrices are returned with the diagonal set to NA
#' m <- matrix(rbinom(25, 1, 0.4), 5, 5,
#'             dimnames = list(letters[1:5], letters[1:5]))
#' as_lame_y(m)
#'
#' if (requireNamespace("igraph", quietly = TRUE)) {
#'   g <- igraph::sample_gnp(8, 0.3)
#'   Y <- as_lame_y(g)
#'   dim(Y)
#' }
#' @export
as_lame_y <- function(x, na_diag = TRUE) {
	# argument checks (R/check_args.R)
	.chk_flag(na_diag)
	if (inherits(x, "igraph")) {
		.lame_need_pkg("igraph", "to convert an igraph object")
		has_weight <- "weight" %in% igraph::edge_attr_names(x)
		if (igraph::is_bipartite(x)) {
			# a bipartite graph returns its nA x nB incidence matrix, not the square block adjacency
			bi_nm <- if ("as_biadjacency_matrix" %in% getNamespaceExports("igraph")) {
				"as_biadjacency_matrix" # igraph >= 1.6
			} else {
				"as_incidence_matrix"
			}
			m <- as.matrix(getExportedValue("igraph", bi_nm)(
				x, sparse = FALSE, attr = if (has_weight) "weight" else NULL))
			cli::cli_inform(c(
				"i" = "Bipartite {.cls igraph} converted to its {nrow(m)} x {ncol(m)} incidence matrix; fit with {.code mode = \"bipartite\"}."
			))
		} else {
			m <- as.matrix(igraph::as_adjacency_matrix(
				x,
				sparse = FALSE,
				attr = if (has_weight) "weight" else NULL
			))
			if (has_weight) {
				cli::cli_inform(c(
					"i" = "Using the {.val weight} edge attribute as tie values."
				))
			}
		}
	} else if (inherits(x, "network")) {
		.lame_need_pkg("network", "to convert a network object")
		m <- as.matrix(x)
		edge_attrs <- setdiff(network::list.edge.attributes(x), "na")
		if (length(edge_attrs) > 0L) {
			cli::cli_warn(c(
				"Returning the binary adjacency; edge attribute{?s} {.val {edge_attrs}} {?was/were} not used.",
				"i" = "For weighted ties use {.code as.matrix(x, attrname = \"<attribute>\")} directly."
			))
		}
	} else if (is.data.frame(x)) {
		if (any(!vapply(x, is.numeric, logical(1)))) {
			.lame_abort(c(
				"{.arg x} has non-numeric columns; this looks like an edgelist, not an adjacency matrix.",
				"i" = "Build the network from an edgelist with {.fn netify::netify} and pass that object to {.fn ame}/{.fn lame} directly."
			))
		}
		m <- as.matrix(x)
	} else if (is.matrix(x)) {
		m <- x
		if (!is.numeric(m)) {
			.lame_abort(c(
				"{.arg x} is a non-numeric matrix; this looks like an edgelist, not an adjacency matrix.",
				"i" = "Build the network from an edgelist with {.fn netify::netify} instead."
			))
		}
	} else {
		.lame_abort(c(
			"{.arg x} must be an {.cls igraph}, {.cls network}, {.cls matrix}, or {.cls data.frame}.",
			"i" = "Got {.cls {class(x)[1]}}."
		))
	}
	storage.mode(m) <- "double"
	m <- .lame_rows_as_cols(m)
	if (na_diag && nrow(m) == ncol(m)) diag(m) <- NA_real_
	m
}

# a square network whose rows name the actors of its columns in another order, with its rows put in the
# order of its columns: a cell is read by the names of its actors, as the fits read it, so the diagonal
# holds each actor's tie to itself. Unchanged without names on both sides, or when they name other actors
.lame_rows_as_cols <- function(m) {
	rn <- rownames(m); cn <- colnames(m)
	if (is.null(rn) || is.null(cn) || nrow(m) != ncol(m) || identical(rn, cn)) return(m)
	if (anyDuplicated(rn) || anyDuplicated(cn) || !setequal(rn, cn)) return(m)
	m[cn, , drop = FALSE]
}

#' ERGM-style covariate helpers for ame() / lame()
#'
#' \code{nodematch(x)} returns an \code{n x n} matrix with \code{1} where
#' \code{x[i] == x[j]} and \code{0} otherwise -- the AME analogue of ERGM's
#' \code{nodematch} term, suitable for \code{Xdyad} as a single
#' homophily covariate. \code{absdiff(x)} returns the absolute difference
#' \code{|x[i] - x[j]|}, the AME analogue of ERGM's \code{absdiff}.
#' \code{nodefactor(x)} returns the dyadic matrix of \code{x[i] + x[j]} for
#' a numeric \code{x} (or, for a factor / character \code{x}, a named list
#' with one matrix per level giving the dyadic co-membership count
#' \code{(x[i] == level) + (x[j] == level)}, with entries 0, 1, or 2, the
#' ERGM \code{nodefactor} semantics).
#'
#' All helpers return a matrix \emph{or} list of matrices that is ready to
#' wrap into an \code{n x n x p} \code{Xdyad} array via \code{simplify2array}
#' or \code{array()}.
#'
#' @param x a numeric, factor, or character vector of length \code{n}.
#' @param na_diag logical: set the diagonal to \code{NA}? Defaults to
#'   \code{TRUE}.
#' @return An \code{n x n} numeric matrix (or, for a factor \code{x} passed
#'   to \code{nodefactor}, a named list of such matrices). The names of a
#'   named \code{x} are the row and column names, so the fit matches the
#'   covariate to its actors by name.
#' @examples
#' \donttest{
#' n <- 12
#' grp <- sample(letters[1:3], n, replace = TRUE)
#' age <- rnorm(n, 40, 10)
#' # build a single same-group homophily covariate
#' Xdyad <- array(nodematch(grp), dim = c(n, n, 1),
#'                dimnames = list(NULL, NULL, "same_group"))
#' # combine homophily + age difference
#' Xdyad <- array(c(nodematch(grp), absdiff(age)),
#'                dim = c(n, n, 2),
#'                dimnames = list(NULL, NULL, c("same_group", "age_diff")))
#' }
#' @export
nodematch <- function(x, na_diag = TRUE) {
	# argument checks (R/check_args.R)
	.chk_flag(na_diag)
	if (!(is.atomic(x) && is.null(dim(x)))) .chk_fail("x", "a numeric, factor or character vector", x, environment())
	if (length(x) < 2L) .lame_abort("{.arg x} must have length >= 2.")
	m <- outer(x, x, FUN = function(a, b) as.integer(a == b))
	storage.mode(m) <- "double"
	if (na_diag) diag(m) <- NA_real_
	m
}

#' @rdname nodematch
#' @export
absdiff <- function(x, na_diag = TRUE) {
	# argument checks (R/check_args.R)
	.chk_flag(na_diag)
	.chk_actor_vector(x)
	if (!is.numeric(x)) .lame_abort("{.arg x} must be numeric for {.fn absdiff}.")
	m <- abs(outer(x, x, "-"))
	if (na_diag) diag(m) <- NA_real_
	m
}

#' @rdname nodematch
#' @export
nodefactor <- function(x, na_diag = TRUE) {
	# argument checks (R/check_args.R)
	.chk_flag(na_diag)
	.chk_actor_vector(x, what = "a numeric, factor or character vector with one value per actor")
	if (is.numeric(x)) {
		m <- outer(x, x, "+")
		if (na_diag) diag(m) <- NA_real_
		return(m)
	}
	if (is.factor(x) || is.character(x)) {
		levels_x <- if (is.factor(x)) levels(x) else .lame_sort_names(unique(x))
		out <- lapply(levels_x, function(lv) {
			ind <- stats::setNames(as.integer(x == lv), names(x))
			m <- outer(ind, ind, "+")
			storage.mode(m) <- "double"
			if (na_diag) diag(m) <- NA_real_
			m
		})
		names(out) <- levels_x
		return(out)
	}
	.lame_abort("{.arg x} must be numeric, factor, or character for {.fn nodefactor}.")
}
