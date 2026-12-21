#' Computes the design socioarray of covariate values
#'
#' Computes the design socioarray of covariate values for an AME fit
#'
#'
#' @usage design_array_listwisedel(Xrow=NULL,Xcol=NULL,Xdyad=NULL,n)
#' @param Xrow an n x pr matrix of row covariates
#' @param Xcol an n x pc matrix of column covariates
#' @param Xdyad an n x n x pd array of dyadic covariates
#' @param n number of rows/columns
#' @return an n x n x (pr+pc+pd) 3-way array
#' @author Cassy Dorff, Shahryar Minhas, Tosin Salau
#' @keywords internal
#' @noRd
design_array_listwisedel <- function(Xrow = NULL, Xcol = NULL, Xdyad = NULL, n) {

	# covariate array
	pr <- length(Xrow) / n
	pc <- length(Xcol) / n
	pd <- length(Xdyad) / n^2
	X <- array(dim = c(n, n, pr + pc + pd))
	dnX <- NULL

	# row covariates
	if (pr > 0) {
		node <- .lame_node_layers(Xrow, n, "row")
		X[, , 1:pr] <- array(unlist(node$layers, use.names = FALSE), c(n, n, pr))
		dnX <- c(dnX, node$labels)
	}

	# column covariates
	if (pc > 0) {
		node <- .lame_node_layers(Xcol, n, "col")
		X[, , pr + 1:pc] <- array(unlist(node$layers, use.names = FALSE), c(n, n, pc))
		dnX <- c(dnX, node$labels)
	}

	# dyadic covariates
	if (pd > 0) {
		dyad_names <- dimnames(Xdyad)[[3]]
		if (pd == 1) { Xdyad <- array(Xdyad, dim = c(n, n, pd)) }
		X[, , pr + pc + 1:pd] <- Xdyad
		if (is.null(dyad_names)) dyad_names <- .lame_default_cov_names(pd, "dyad")
		dnX <- c(dnX, .lame_apply_suffix(dyad_names, "dyad"))
	}

	# set variable names
	if (dim(X)[[3]] > 1) { dimnames(X)[[3]] <- dnX }
	if (dim(X)[[3]] == 1) { dimnames(X)[[3]] <- list(dnX) }

	X
}
