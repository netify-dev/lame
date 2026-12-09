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

# default coefficient prior: the replicated g-prior N(0, (sum_t X_t'X_t / (T g))^-1)
.lame_replicated_prior <- function(mX, XX, g, p, nt) {
	if (!p) return(matrix(0, 0L, 0L))
	if (is.null(XX)) {
		XX <- array(0, c(p, p, nt))
		for (tt in seq_len(nt)) XX[, , tt] <- crossprod(matrix(mX[, , tt], ncol = p))
	}
	if (!identical(dim(XX), as.integer(c(p, p, nt))) || any(!is.finite(XX)))
		stop("Invalid replicated coefficient prior statistics.")
	P <- apply(XX, c(1L, 2L), sum) / (nt * g)
	P / 2 + t(P) / 2
}
