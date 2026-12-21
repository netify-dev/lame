# memory utilities for ame fits; each n x n matrix takes 8 n^2 bytes

#' Optimize AME model output for memory efficiency
#'
#' @description
#' Optimizes AME model storage by converting matrices to sparse format.
#'
#' @param fit Fitted AME model
#' @param use_sparse_matrices Logical; whether to use sparse matrix storage (default: FALSE)
#'
#' @return Memory-optimized AME model object
#'
#' @details
#' When \code{use_sparse_matrices = TRUE}, the posterior-mean matrices
#' \code{YPM} and \code{EZ} are converted to sparse storage via the
#' \pkg{Matrix} package, but only when a matrix's nonzero density is below
#' 0.5 -- converting a dense posterior-mean matrix would \emph{grow} memory,
#' so denser matrices are left as ordinary dense matrices. For \code{lame}
#' fits, where \code{YPM}/\code{EZ} are per-period lists, the check and
#' conversion are applied per element. The additive-effect summaries
#' \code{APM}/\code{BPM} are named numeric vectors and are never converted.
#' Names and dimnames are preserved. A message says that sparse storage was
#' applied; without the \pkg{Matrix} package a warning says that dense
#' storage is kept.
#'
#' @author Cassy Dorff, Shahryar Minhas, Tosin Salau
#' @keywords internal
#' @noRd
compact_ame <- function(fit, use_sparse_matrices = FALSE) {
	# argument checks (R/check_args.R)
	.chk_flag(use_sparse_matrices)
	.chk_fit_object(fit)

	# drop NULL entries; sparse posterior-mean matrices optionally become Matrix objects
	compact_fit <- fit
	compact_fit <- compact_fit[!sapply(compact_fit, is.null)]

	if (!use_sparse_matrices) {
		# without sparse conversion, return the NULL-stripped fit
		class(compact_fit) <- class(fit)
		return(compact_fit)
	}

	# YPM and EZ (per-period lists for lame) become sparse only when their nonzero
	# density, counting NA cells, is below 0.5; APM and BPM stay numeric vectors
	sparsify_matrix <- function(m) {
		if (!is.matrix(m) || !is.numeric(m) || length(m) == 0L) return(m)
		density <- sum(m != 0 | is.na(m)) / length(m)
		if (isTRUE(density < 0.5)) Matrix::Matrix(m, sparse = TRUE) else m
	}
	sparsify <- function(x) {
		if (is.list(x) && !is.matrix(x)) lapply(x, sparsify_matrix) else sparsify_matrix(x)
	}
	for (comp in c("YPM", "EZ")) {
		if (!is.null(compact_fit[[comp]])) {
			compact_fit[[comp]] <- sparsify(compact_fit[[comp]])
		}
	}
	cli::cli_inform("Sparse storage applied to posterior-mean matrices with nonzero density below {.val {0.5}}; denser matrices kept dense.")

	class(compact_fit) <- class(fit)
	return(compact_fit)
}
