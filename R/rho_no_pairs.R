# a directed one-mode network with no dyad observed in both directions (in no period of a panel) gives
# the dyadic correlation no cell pair to act on: the samplers fit it as dcor = FALSE, as the fast route
# reports it (decisions R98, R111). `Y` is a matrix, an n x n x T array or a list of period matrices
.lame_no_cell_pairs <- function(Y) {
	periods <- if (is.list(Y) && is.null(dim(Y))) Y else if (length(dim(Y)) == 3L) lapply(seq_len(dim(Y)[3L]), function(t) Y[, , t]) else list(Y)
	for (y in periods) {
		y <- as.matrix(y)
		if (nrow(y) != ncol(y)) return(FALSE)
		obs <- !is.na(y)
		diag(obs) <- FALSE
		if (any(obs & t(obs))) return(FALSE)
	}
	TRUE
}

# the notice the samplers give when they switch the correlation off for that reason
.lame_inform_rho_no_pairs <- function() {
	cli::cli_inform(c("i" = .lame_rho_no_pairs_text), class = "lame_rho_no_pairs")
}
