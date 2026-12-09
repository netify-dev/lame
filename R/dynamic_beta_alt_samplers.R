# joint Gaussian samplers for dynamic_beta paths of kind rw2 or matern32, and
# for AR(1) paths over unequal time gaps; each kind supplies a T x T prior
# precision K (.lame_beta_change_precision), and the path is drawn from its
# joint Gaussian conditional

# prior precision, in units of sigma^2 lam, of the change of an rw2 or matern32 path since its first
# period: rw2 a first increment and second differences (the first increment over gap g has variance
# sigma^2 lam g, as under rw1), matern32 the change since period 1 of a Matern 3/2 process (length scale
# as in .matern32_precision()). its null space is the constant, the level, which has its own prior
.lame_beta_change_precision <- function(kind, T_per, length_scale = NULL, time_positions = seq_len(T_per)) {
	tt <- as.numeric(time_positions)
	gaps <- diff(tt)
	if (identical(kind, "rw2")) {
		D <- matrix(0, T_per - 1L, T_per)
		D[1L, 1:2] <- c(-1, 1) / sqrt(gaps[1L])
		for (i in seq_len(T_per - 2L)) {
			weight <- sqrt(mean(gaps[i + 0:1]))
			D[i + 1L, i] <- 1 / gaps[i] / weight
			D[i + 1L, i + 1L] <- -(1 / gaps[i] + 1 / gaps[i + 1L]) / weight
			D[i + 1L, i + 2L] <- 1 / gaps[i + 1L] / weight
		}
		return(crossprod(D))
	}
	if (is.null(length_scale) || !is.finite(length_scale) || length_scale <= 0) length_scale <- max(2, T_per / 4)
	a <- sqrt(3) * abs(outer(tt, tt, "-")) / length_scale
	M <- cbind(-1, diag(T_per - 1L))
	crossprod(M, solve(M %*% ((1 + a) * exp(-a)) %*% t(M), M))
}

# unit-innovation AR(1) transition factors and variances over the time gaps;
# the first state has its own prior, independent of rho and sigma
.lame_beta_gap_transition <- function(rho, gaps) {
	if (any(!is.finite(gaps) | gaps <= 0)) stop("Coefficient time gaps must be positive.")
	if (rho < 0 && any(abs(gaps - round(gaps)) > 1e-10)) {
		stop("Negative coefficient persistence requires integer time gaps.")
	}
	f <- rho^gaps
	q <- if (abs(abs(rho) - 1) < 1e-12) gaps else (1 - rho^(2 * gaps)) / (1 - rho^2)
	if (any(!is.finite(q) | q <= 0)) stop("Invalid coefficient transition variance.")
	list(f = f, q = q)
}
