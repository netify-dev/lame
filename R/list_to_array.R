# coerce a 2d dyadic covariate into a 3d array with one slice
.as_3d_array <- function(M, name = "X1") {
	if (is.null(M)) return(NULL)
	if (length(dim(M)) == 3L) return(M)
	if (is.matrix(M)) {
		A <- array(M, dim = c(nrow(M), ncol(M), 1L))
		dn <- dimnames(M)
		dimnames(A) <- list(
			if (!is.null(dn)) dn[[1]] else NULL,
			if (!is.null(dn)) dn[[2]] else NULL,
			name
		)
		return(A)
	}
	.lame_abort("Xdyad element must be matrix or 3D array")
}

# coerce every time slice to a 3d array, naming the third dimension if missing
.coerce_Xdyad_3d <- function(Xdyad) {
	if (is.null(Xdyad)) return(NULL)
	lapply(seq_along(Xdyad), function(t) {
		x <- Xdyad[[t]]
		if (is.null(x)) return(NULL)
		if (length(dim(x)) < 3L) {
			.as_3d_array(x, name = .lame_default_cov_names(1L, "dyad"))
		} else {
			dn <- dimnames(x)
			if (length(dn) < 3L || is.null(dn[[3]])) {
				dimnames(x) <- list(dn[[1]], dn[[2]], .lame_default_cov_names(dim(x)[3], "dyad"))
			}
			x
		}
	})
}

#' Convert list to array
#'
#' @usage list_to_array(actors, Y, Xdyad, Xrow, Xcol)
#' @param actors vector of actors. Names are matched as they are written: a
#'   name in two Unicode forms (a composed accented letter, or the letter and a
#'   combining accent) is two actors. A message (class
#'   \code{lame_unicode_forms}) says so when the actor set holds both forms, and
#'   the refusal of a network name not in the set shows the code points of a
#'   set name it differs from only in Unicode form.
#' @param Y dv in list format
#' @param Xdyad dyadic covariates in list format, or \code{NULL} (the default) for none.
#'   The covariates of \code{Xdyad}, \code{Xrow} and \code{Xcol} take their names and their order from
#'   the first period. A period that names the same covariates in another order is matched by name; a
#'   period without covariate names is read by position; a period with names of its own is read by
#'   position with a warning (class \code{lame_covariate_renamed}), unless a name it shares with the
#'   first period sits at another place, which is refused (class \code{lame_covariate_names}). A
#'   covariate list named by period is matched to the periods of \code{Y} by name (names that are
#'   not its periods are refused, class \code{lame_covariate_periods}); an unnamed list is read by
#'   position
#' @param Xrow sender covariates in list format, or \code{NULL} (the default) for none
#' @param Xcol receiver covariates in list format, or \code{NULL} (the default) for none
#' @return transforms Y, Xdyad, Xrow, and Xcol to arrays, returned as a list (class \code{c("lame_panel_arrays", "lame_list")}, whose \code{$} matches names exactly)
#' @examples
#' n <- 12
#' actors <- paste0("a", 1:n)
#' Y <- lapply(1:3, function(t) {
#'   m <- matrix(rnorm(n * n), n, n)
#'   dimnames(m) <- list(actors, actors)
#'   m
#' })
#' names(Y) <- paste0("t", 1:3)
#' out <- list_to_array(actors, Y, Xdyad = NULL, Xrow = NULL, Xcol = NULL)
#' dim(out$Y)
#' @author Shahryar Minhas
#'
#' @export list_to_array

list_to_array <- function(actors, Y, Xdyad = NULL, Xrow = NULL, Xcol = NULL) {
	if (!(is.atomic(actors) || is.list(actors)) || is.null(actors)) .chk_fail("actors", "a vector of actor names", actors, environment())
	.chk_present("Y", "a list of networks, one per period")
	if (!is.list(Y) || is.data.frame(Y) || !length(Y) || !all(vapply(Y, function(y) length(dim(y)) == 2L, logical(1L)))) {
		.chk_fail("Y", "a list of networks (matrices), one per period", Y, environment())
	}
	for (a in c("Xdyad", "Xrow", "Xcol")) {
		x <- get(a)
		if (!is.null(x) && (!is.list(x) || is.data.frame(x) || length(x) != length(Y))) {
			.chk_fail(a, "{.code NULL} or a list with the covariates of each period, one element per network of {.arg Y}", x, environment())
		}
	}
	# the panel stacker shared with the two-mode form (R/support_stack.R)
	.lame_list_class(.support_stack_panel(actors, actors, Y, Xdyad, Xrow, Xcol, bip = FALSE), "lame_panel_arrays")
}
