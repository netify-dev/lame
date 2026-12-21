#' Edgelist to sociomatrix
#'
#' Construct a sociomatrix from an edgelist. Each row of \code{el} gives the
#' two endpoints of an edge and, optionally, a weight in a third column
#' (unweighted edges default to 1). Any further column is not read.
#'
#' Endpoints that are whole numbers are read as positions when at least half of
#' the numbers from \code{1} to the largest occur: the sociomatrix has rows
#' \code{1} to that number, and a number that does not occur is an actor with no
#' tie. Whole numbers of which fewer than half occur (country codes, say) are
#' ids: the rows are the ids that occur, in numeric order, and a message (class
#' \code{lame_el2sm_ids_as_names}) says how many numbers of that range do
#' not occur. Any other endpoints (text, factors, dates, other numbers)
#' are names, and the rows are the names that occur, in the package's name
#' order. A column read from a Stata or SPSS file by haven (class
#' \code{haven_labelled}) names each actor by the value label of its code, and
#' by the code where it has no label. To keep actors with no tie, or to set the
#' order of the rows, give them all in \code{actors}. A tie listed more than
#' once must carry one weight each time; ties that differ are refused (class
#' \code{lame_el2sm_repeated}), since a sum, a count or the last value could
#' each be meant: add them up first.
#'
#' @usage el2sm(el,directed=TRUE,nadiag=all(el[,1]!=el[,2]),actors=NULL)
#' @param el a matrix or data frame in which each row holds the two endpoints of an edge and possibly the weight for the edge
#' @param directed if FALSE, then a relation is placed in both entry ij and ji of the sociomatrix, for each edge ij (or ji); a list that holds both ij and ji places the value once in each
#' @param nadiag put NAs on the diagonal
#' @param actors \code{NULL} (default), or every actor of the network in the
#'   order of the rows: names or ids as they appear in \code{el} (value labels
#'   for a labelled column), or positions. Actors with no tie get a row of
#'   zeros. An actor of \code{el} not in \code{actors}, a missing value or an
#'   actor given twice is refused (class \code{lame_el2sm_actors}).
#' @return a sociomatrix
#' @author lame authors
#' @examples
#'
#' Y <- matrix(rpois(10 * 10, .5), 10, 10) ; diag(Y) <- NA
#' E <- which(!is.na(Y) & Y != 0, arr.ind = TRUE)
#' E <- cbind(E, Y[E])
#' el2sm(E, actors = 1:10) - Y
#'
#' # country codes are ids, not positions
#' el2sm(cbind(c(2, 20, 710), c(20, 710, 2)))
#'
#' @export el2sm
el2sm <- function(el, directed = TRUE, nadiag = all(el[, 1] != el[, 2]), actors = NULL) {
	.chk_flag(directed)
	if (!(is.data.frame(el) || is.matrix(el)) || ncol(el) < 2L) {
		.chk_fail("el", "an edge list: a matrix or data frame with the two actors of each tie in its first two columns", el, environment())
	}
	# the columns one by one: as.matrix() of a data frame that holds a text column writes the numbers of
	# each column at that column's width ("  1" and "1"), and one actor becomes two
	column <- function(j) {
		v <- if (is.data.frame(el)) el[[j]] else el[, j]
		# a labelled column (haven) by its codes; a factor, a date or another classed column by its text
		if (inherits(v, "haven_labelled")) as.vector(unclass(v)) else if (is.object(v)) as.character(v) else v
	}
	# a labelled column (haven) names each actor by the label of its code, by the code where it has none
	actor_column <- function(j) {
		v <- if (is.data.frame(el)) el[[j]] else el[, j]
		labs <- attr(v, "labels", exact = TRUE)
		if (!inherits(v, "haven_labelled") || !length(labs)) return(column(j))
		code <- column(j)
		hit <- match(code, as.vector(labs))
		named <- !is.na(hit) & !is.na(names(labs)[hit]) & nzchar(names(labs)[hit])
		out <- .el2sm_id_text(code)
		out[named] <- names(labs)[hit[named]]
		out
	}
	from <- actor_column(1L)
	to <- actor_column(2L)
	# edge weights from a third column if present, else 1; must be numeric
	weights <- if (ncol(el) >= 3L) {
		w <- suppressWarnings(as.numeric(column(3L)))
		if (anyNA(w)) {
			.lame_abort("el2sm(): the weight column (column 3) is not numeric.")
		}
		w
	} else {
		rep.int(1, nrow(el))
	}
	gone <- which(is.na(from) | is.na(to))
	if (length(gone)) {
		.lame_abort(c(
			"Row{?s} {as.character(gone)} of the edge list {?has/have} a missing actor.",
			"i" = "Every tie names its two actors; drop the rows of ties that are not known."
		), class = c("lame_el2sm_missing", "lame_bad_argument"), call = NULL)
	}
	# the default of `nadiag` reads the two endpoint columns
	el <- cbind(from, to)
	.chk_flag(nadiag)

	# node set from the endpoints: whole numbers at least half of 1..max of which occur are positions (a number
	# that does not occur is an actor with no tie), sparser whole numbers are ids (names in numeric order),
	# anything else is names; `actors` gives the set and its order
	endpoints <- c(from, to)
	if (!is.null(actors)) {
		nodes <- .el2sm_actors(actors, endpoints)
	} else {
		whole <- is.numeric(endpoints) && all(endpoints == round(endpoints)) && all(endpoints >= 1)
		ids <- unique(endpoints)
		if (whole && length(ids) < max(endpoints) / 2) {
			n_gap <- max(endpoints) - length(ids)
			hi <- .el2sm_id_text(max(endpoints))
			cli::cli_inform(c(
				"i" = "{n_gap} of the numbers 1 to {hi} {cli::qty(n_gap)}{?is/are} not an actor of the edge list, more than half, so the ids were read as names: the network has the {length(ids)} actors that appear.",
				"i" = "Pass {.arg actors} to keep actors with no tie, or to read the ids as positions."
			), class = "lame_el2sm_ids_as_names")
			whole <- FALSE
		}
		nodes <- if (whole) seq_len(max(endpoints)) else .lame_sort_names(ids)
	}
	n <- length(nodes)

	# each weight at its row and column position; an undirected tie at both ij and ji
	ri <- match(from, nodes)
	ci <- match(to, nodes)
	if (!directed) {
		both <- c(ri, ci)
		ci <- c(ci, ri)
		ri <- both
		weights <- c(weights, weights)
	}
	# a tie listed more than once carries one weight
	cell <- (ci - 1) * n + ri
	first <- match(cell, cell)
	clash <- which(weights != weights[first])
	if (length(clash)) {
		k <- clash[1L]
		.lame_abort(c(
			"The tie between {.val {as.character(nodes[ri[k]])}} and {.val {as.character(nodes[ci[k]])}} is listed more than once with different weights ({weights[first[k]]} and {weights[k]}).",
			"i" = "Give each tie once, or add the weights of a tie up first, as in {.code aggregate(weight ~ from + to, data, sum)}."
		), class = "lame_el2sm_repeated", call = NULL)
	}
	sm <- matrix(0, n, n, dimnames = list(.el2sm_id_text(nodes), .el2sm_id_text(nodes)))
	sm[cbind(ri, ci)] <- weights
	if (nadiag) diag(sm) <- NA
	sm
}

# text of actor ids: whole numbers in full (200000, not 2e+05)
.el2sm_id_text <- function(x) {
	if (is.numeric(x) && all(is.finite(x)) && all(x == round(x))) sprintf("%.0f", x) else as.character(x)
}

# the actors of el2sm(): a vector of names, ids or positions, each once, holding every endpoint
.el2sm_actors <- function(actors, endpoints, call = parent.frame()) {
	if (is.object(actors)) actors <- as.character(actors)
	if (!is.atomic(actors) || !length(actors) || anyNA(actors)) {
		.chk_fail("actors", "a vector of the actors of the network, with no missing value", actors, call,
			class = "lame_el2sm_actors")
	}
	twice <- unique(actors[duplicated(actors)])
	if (length(twice)) {
		.lame_abort(c(
			"{.arg actors} gives {cli::qty(length(twice))}actor{?s} {.val {as.character(twice)}} more than once.",
			"i" = "Give each actor once, in the order of the rows."
		), class = c("lame_el2sm_actors", "lame_bad_argument"), call = NULL)
	}
	gone <- unique(endpoints[is.na(match(endpoints, actors))])
	if (length(gone)) {
		.lame_abort(c(
			"{length(gone)} actor{?s} of the edge list {?is/are} not in {.arg actors}: {.val {utils::head(as.character(gone), 5L)}}.",
			"i" = "{.arg actors} holds every actor of the network, those with ties included."
		), class = c("lame_el2sm_actors", "lame_bad_argument"), call = NULL)
	}
	actors
}
