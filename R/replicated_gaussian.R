# design of the joint Gaussian conditional of the coefficients and additive effects (cached per
# design) and the replicated coefficient g-prior
.lame_gaussian_design_cache <- new.env(parent = emptyenv())

.lame_replicated_design <- function(mX, n, p, nt) {
	if (!p) return(replicated_gaussian_design_cpp(array(0, c(n * n, 0L, nt)), n))
	cache <- .lame_gaussian_design_cache
	if (!is.null(cache$design) && identical(cache$key, mX)) return(cache$design)
	design <- replicated_gaussian_design_cpp(array(as.numeric(mX), c(n * n, p, nt)), n)
	cache$key <- mX
	cache$design <- design
	design
}

# default coefficient prior: the replicated g-prior N(0, (sum_t X_t'X_t / (T g))^-1) over the periods that
# hold an observed cell, T their number: a period without one (`empty`, a flag per period) adds nothing to
# the fit, the prior's weight included, as on the fast routes. (its design used to enter the sum whole and
# to count in T, so a panel with a period of missing values appended had a prior of another weight.) a
# coefficient that only such a period carries keeps the prior of the whole design, which is proper
.lame_replicated_prior <- function(XX, g, p, nt, empty = NULL) {
	if (!p) return(matrix(0, 0L, 0L))
	if (!identical(dim(XX), as.integer(c(p, p, nt))) || any(!is.finite(XX)))
		stop("Invalid replicated coefficient prior statistics.")
	total <- function(k) matrix(apply(XX[, , k, drop = FALSE], c(1L, 2L), sum), p, p)
	S <- total(seq_len(nt))
	Tn <- nt
	keep <- if (length(empty) == nt) !as.logical(empty) else rep(TRUE, nt)
	if (any(keep) && !all(keep)) {
		S_seen <- total(which(keep))
		if (!any(diag(S_seen) <= 0 & diag(S) > 0)) {
			S <- S_seen
			Tn <- sum(keep)
		}
	}
	P <- S / (Tn * g)
	P / 2 + t(P) / 2
}
