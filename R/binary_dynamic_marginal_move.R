# asymptotic Mills ratio series for z <= -10; 32 terms bound the remainder below 8e-21
.lame_normal_mills_series <- function(z) {
	inverse_square <- (1 / z)^2
	term <- rep(1, length(z)); value <- term
	for (k in seq_len(32L)) {
		term <- -term * (2 * k - 1) * inverse_square
		value <- value + term
	}
	value
}

.lame_normal_mills_ratio <- function(z) {
	answer <- numeric(length(z)); tail <- z <= -10
	answer[tail] <- -z[tail] / .lame_normal_mills_series(z[tail])
	moderate <- !tail & z <= -5
	# Laplace continued fraction with 64 levels for the moderate tail
	x <- -z[moderate]
	denominator <- x
	for (k in 64L:1L) denominator <- x + k / denominator
	answer[moderate] <- denominator
	ordinary <- !tail & !moderate
	answer[ordinary] <- exp(dnorm(z[ordinary], log = TRUE) - pnorm(z[ordinary], log.p = TRUE))
	answer
}

.lame_normal_log_cdf_shift <- function(z, displacement) {
	z <- rep(z, length.out = length(displacement)); shifted <- z + displacement
	answer <- numeric(length(displacement)); tail <- z <= -10 & shifted <= -10
	# expand the shift in the far tail rather than subtracting two log tails
	answer[tail] <- -displacement[tail] * (z[tail] + displacement[tail] / 2) -
		log1p(displacement[tail] / z[tail]) +
		log(.lame_normal_mills_series(shifted[tail])) - log(.lame_normal_mills_series(z[tail]))
	answer[!tail] <- pnorm(shifted[!tail], log.p = TRUE) - pnorm(z[!tail], log.p = TRUE)
	answer
}

.lame_binary_dynamic_bvn_log_quad <- function(a, b, rho) {
	if (rho == 0)
		return(pnorm(a, log.p = TRUE) + pnorm(b, log.p = TRUE))
	pa <- pnorm(a, log.p = TRUE)
	pb <- pnorm(b, log.p = TRUE)
	qa <- pnorm(a, lower.tail = FALSE, log.p = TRUE)
	qb <- pnorm(b, lower.tail = FALSE, log.p = TRUE)
	# return a marginal when the other tail is below machine precision
	if (qa - pb < log(4 * .Machine$double.eps)) return(pb)
	if (qb - pa < log(4 * .Machine$double.eps)) return(pa)
	sd <- sqrt((1 - rho) * (1 + rho))
	logf <- function(x) dnorm(x, log = TRUE) + pnorm((b - rho * x) / sd, log.p = TRUE)
	derivative <- function(x) {
		z <- (b - rho * x) / sd
		-x - rho / sd * .lame_normal_mills_ratio(z)
	}
	da <- derivative(a)
	if (da >= 0) mode <- a else {
		low <- min(a - 10, -abs(b) - 10, -10)
		while (derivative(low) < 0) low <- 2 * low - 10
		mode <- stats::uniroot(derivative, c(low, a), tol = 1e-11)$root
	}
	scale <- if (da >= 0) min(sd, 1 / max(1, da)) else sd
	peak <- logf(mode)
	conditional_mode <- (b - rho * mode) / sd
	logg <- function(u) {
		displacement <- scale * u
		-displacement * (mode + displacement / 2) +
			.lame_normal_log_cdf_shift(conditional_mode, (-rho / sd) * displacement)
	}
	left <- -1
	while (logg(left) > -45) left <- 2 * left
	upper <- max(0, (a - mode) / scale)
	right <- min(upper, 1)
	while (right < upper && logg(right) > -45) right <- min(upper, 2 * right)
	# integrate piecewise over geometric intervals from the peak, so both a
	# narrow transition and a broad tail near |rho| = 1 are resolved
	piecewise <- function(edge) {
		if (edge == 0) return(0)
		cuts <- sort(unique(c(
			0,
			edge,
			sign(edge) * 2^seq.int(0, max(0, ceiling(log2(abs(edge)))))
		)))
		cuts <- cuts[cuts >= min(0, edge) & cuts <= max(0, edge)]
		sum(vapply(seq_len(length(cuts) - 1L), function(k) {
			stats::integrate(
				function(u) exp(logg(u)),
				cuts[k],
				cuts[k + 1L],
				rel.tol = 1e-11,
				abs.tol = 1e-13,
				subdivisions = 300L
			)$value
		}, numeric(1)))
	}
	ans <- piecewise(left) + piecewise(right)
	stopifnot(is.finite(ans), ans > 0)
	answer <- peak + log(scale) + log(ans)
	stopifnot(answer <= 1e-8)
	min(answer, 0)
}

.lame_binary_dynamic_collapsed_rho_context <- function(Y) {
	n <- dim(Y)[1]
	nt <- dim(Y)[3]
	ij <- which(upper.tri(matrix(0, n, n)), arr.ind = TRUE)
	one <- unlist(lapply(
		seq_len(nt),
		function(t) ij[, 1] + (ij[, 2] - 1L) * n + (t - 1L) *
			n * n
	))
	two <- unlist(lapply(
		seq_len(nt),
		function(t) ij[, 2] + (ij[, 1] - 1L) * n + (t - 1L) *
			n * n
	))
	list(
		one = one,
		two = two,
		observed1 = is.finite(Y[one]),
		observed2 = is.finite(Y[two]),
		sign1 = 2 * Y[one] - 1,
		sign2 = 2 * Y[two] - 1,
		diagonal = unlist(lapply(
			seq_len(nt),
			function(t) seq_len(n) + (seq_len(n) - 1L) * n + (t - 1L) * n * n
		))
	)
}
