# integrate the Poisson-lognormal mass on a local normal scale; log concavity
# bounds both omitted tails relative to a positive lower bound on the mass
.lame_pois_marginal_loglik <- function(y_r, eta_obs, ve_s, certified = FALSE) {
	if (length(y_r) == 0L) return(numeric(0))
	if (length(ve_s) != 1L || !is.finite(ve_s) || ve_s <= 0)
		.lame_abort("Poisson marginal log likelihood requires a finite positive observation variance.")
	if (length(y_r) != length(eta_obs) || any(!is.finite(eta_obs)) ||
			any(!is.finite(y_r) | y_r < 0 | y_r != floor(y_r)))
		.lame_abort("Poisson log likelihood requires finite predictors and nonnegative integer counts.")
	# integration runs to a fixed accuracy criterion
	sd_prior <- sqrt(ve_s)
	t_mode <- (log(y_r + pmax(eta_obs, 0) / ve_s + 1e-8) - eta_obs) / sd_prior
	converged <- FALSE
	for (iteration in seq_len(200L)) {
		log_vlambda <- log(ve_s) + eta_obs + sd_prior * t_mode
		w <- stats::plogis(-log_vlambda)
		step <- t_mode * w + stats::plogis(log_vlambda) / sd_prior - sd_prior * y_r * w
		log_scale <- -.5 * (pmax(log_vlambda, 0) + log1p(exp(-abs(log_vlambda))))
		if (any(!is.finite(step)) || any(!is.finite(log_scale)))
			.lame_abort("Poisson likelihood mode cannot be resolved numerically.")
		if (all(abs(step) <= 1e-7 * exp(log_scale))) { converged <- TRUE; break }
		t_mode <- t_mode - step
	}
	if (!converged) .lame_abort("Poisson likelihood mode did not converge.")
	z_mode <- eta_obs + sd_prior * t_mode
	scale <- exp(log_scale)
	if (any(!is.finite(scale) | scale <= 0)) .lame_abort("Poisson integration scale cannot be resolved numerically.")
	remainder <- function(x) {
		out <- expm1(x) - x
		small <- abs(x) < 1e-3
		z <- x[small]
		out[small] <- z * z * (.5 + z * (1 / 6 + z * (1 / 24 + z * (1 / 120 + z * (1 / 720 + z / 5040)))))
		out
	}
	# the certified integral of one cell: adaptive quadrature between cuts that bound the tails
	exact <- function(i) {
		y <- y_r[i]; tm <- t_mode[i]; zm <- z_mode[i]; sc <- scale[i]
		lambda <- exp(zm)
		log_pois <- .poisson_log_mass(y, zm)
		peak <- log_pois + stats::dnorm(tm, log = TRUE)
		if (!is.finite(peak) || !is.finite(lambda))
			.lame_abort("Poisson marginal log mass cannot be resolved numerically.")
		log_relative <- function(x) {
			dt <- sc * x; dz <- sd_prior * dt
			value <- numeric(length(x))
			near <- abs(dz) <= .5
			value[near] <- (y - lambda) * dz[near] - lambda * remainder(dz[near])
			if (any(!near)) value[!near] <- .poisson_log_mass(rep(y, sum(!near)), zm + dz[!near]) - log_pois
			value - tm * dt - .5 * dt * dt
		}
		derivative <- function(x) {
			dt <- sc * x; z <- zm + sd_prior * dt
			(sd_prior * (y - exp(z)) - tm - dt) * sc
		}
		# concavity gives f(x) >= min(f(-1), f(1)) for -1 <= x <= 1
		log_lower <- log(2) + min(log_relative(c(-1, 1)))
		if (!is.finite(log_lower)) .lame_abort("Poisson integral lower bound cannot be resolved numerically.")
		limits <- lapply(c(-1, 1), function(sign) {
			points <- sign * c(1, 8)
			for (j in seq_len(1024L)) {
				x <- utils::tail(points, 1L)
				g <- derivative(x)
				bound <- log_relative(x) - log(abs(g))
				if (!is.na(bound) && sign * g < 0 && bound < log_lower + log(1e-12)) return(points)
				if (!is.finite(x * 2)) break
				points <- c(points, x * 2)
			}
			.lame_abort("Poisson integral tails cannot be bounded numerically.")
		})
		cuts <- sort(c(limits[[1L]], 0, limits[[2L]]))
		integral <- error <- 0
		for (j in seq_len(length(cuts) - 1L)) {
			part <- stats::integrate(
				function(x) exp(log_relative(x)),
				cuts[j],
				cuts[j + 1L],
				rel.tol = 1e-10,
				abs.tol = 1e-12 / length(cuts),
				subdivisions = 1000L
			)
			integral <- integral + part$value
			error <- error + part$abs.error
		}
		if (!is.finite(integral) || integral <= 0 || !is.finite(error) || error > 1e-9 * integral)
			.lame_abort("Poisson marginal likelihood integration did not achieve its accuracy criterion.")
		peak + log(sc) + log(integral)
	}
	# every cell first by two Gauss-Hermite rules at its mode and curvature, all cells at once; a cell the
	# two rules do not agree on (wide noise variances, above about 2) takes the certified integral
	# (`certified = TRUE` takes the certified integral for every cell: the reference of the tests)
	out <- if (isTRUE(certified)) rep(NA_real_, length(y_r)) else .lame_pois_marginal_gh(y_r, t_mode, z_mode, scale, sd_prior)
	# cells the rules leave open take the trapezoid rule over the certified cuts, all at once
	slow <- which(!is.finite(out))
	if (length(slow) && !isTRUE(certified))
		out[slow] <- .lame_pois_marginal_trap(y_r[slow], t_mode[slow], z_mode[slow], scale[slow], sd_prior)
	slow <- which(!is.finite(out))
	if (length(slow)) out[slow] <- vapply(slow, exact, numeric(1))
	out
}

# the marginal log mass of each cell by composite trapezoid rules in x = (t - t_mode) / scale, over the cuts
# the certified integral uses (the omitted tails below 1e-12 of the mass): grid points at k h from the mode,
# h = 1, 1/2, 1/4, ...; a cell takes its value when the rules at h and h / 2 agree to 1e-11, NA elsewhere.
# the integrand is smooth and negligible at the cuts, so the rule converges geometrically in 1 / h
.lame_pois_marginal_trap <- function(y_r, t_mode, z_mode, scale, sd_prior, h_min = 1 / 64, max_entries = 2^22) {
	n <- length(y_r)
	out <- rep(NA_real_, n)
	lambda <- exp(z_mode)
	log_pois <- .poisson_log_mass(y_r, z_mode)
	peak <- log_pois + stats::dnorm(t_mode, log = TRUE)
	ok <- is.finite(peak) & is.finite(lambda) & is.finite(scale) & scale > 0
	# log integrand relative to the mode, rows = cells (index i), x a matrix or vector matching i
	log_relative <- function(x, i) {
		dt <- scale[i] * x; dz <- sd_prior * dt
		v <- (y_r[i] - lambda[i]) * dz - lambda[i] * (expm1(dz) - dz) - t_mode[i] * dt - .5 * dt * dt
		v[is.nan(v)] <- -Inf
		v
	}
	derivative <- function(x, i) {
		dt <- scale[i] * x
		(sd_prior * (y_r[i] - exp(z_mode[i] + sd_prior * dt)) - t_mode[i] - dt) * scale[i]
	}
	# the cuts of the certified integral: 8, 16, 32, ... on each side until the tail bound holds
	log_lower <- log(2) + pmin(log_relative(rep(-1, n), seq_len(n)), log_relative(rep(1, n), seq_len(n)))
	ok <- ok & is.finite(log_lower)
	cut <- lapply(c(-1, 1), function(sign) {
		x <- rep(sign * 8, n)
		done <- !ok
		found <- rep(FALSE, n)
		for (j in seq_len(1024L)) {
			i <- which(!done)
			if (!length(i)) break
			g <- derivative(x[i], i)
			bound <- log_relative(x[i], i) - log(abs(g))
			hit <- !is.na(bound) & sign * g < 0 & bound < log_lower[i] + log(1e-12)
			found[i[hit]] <- TRUE
			done[i[hit]] <- TRUE
			grow <- i[!hit]
			stop_here <- !is.finite(x[grow] * 2)
			done[grow[stop_here]] <- TRUE
			x[grow[!stop_here]] <- x[grow[!stop_here]] * 2
		}
		list(x = x, found = found)
	})
	active <- which(ok & cut[[1L]]$found & cut[[2L]]$found)
	if (!length(active)) return(out)
	lo <- cut[[1L]]$x; hi <- cut[[2L]]$x
	# sum of the integrand at the grid points k h inside [lo, hi] (odd k only: the points h / 2 adds to the
	# grid of step 2 h); the omitted tails and the ends weigh below 1e-12 of the mass
	grid_sum <- function(i, h, odd) {
		k_lo <- ceiling(lo[i] / h); k_hi <- floor(hi[i] / h)
		if (odd) k_lo <- k_lo + (k_lo %% 2 == 0)
		by <- if (odd) 2 else 1
		total <- numeric(length(i))
		width <- max(k_hi - k_lo) %/% by + 1
		per <- max(1L, floor(max_entries / width))
		for (s in seq.int(1L, length(i), by = per)) {
			ix <- s:min(length(i), s + per - 1L)
			kk <- outer(k_lo[ix], by * seq.int(0, max(0, max(k_hi[ix] - k_lo[ix]) %/% by)), "+")
			f <- exp(log_relative(kk * h, i[ix]))
			f[kk > k_hi[ix]] <- 0
			total[ix] <- rowSums(f)
		}
		total
	}
	h <- 1
	sums <- grid_sum(active, h, FALSE)
	prev <- h * sums
	while (length(active) && h > h_min) {
		h <- h / 2
		sums <- sums + grid_sum(active, h, TRUE)
		cur <- h * sums
		agree <- is.finite(cur) & is.finite(prev) & cur > 0 & abs(cur - prev) <= 1e-11 * cur
		out[active[agree]] <- (peak + log(scale))[active[agree]] + log(cur[agree])
		active <- active[!agree]
		sums <- sums[!agree]
		prev <- cur[!agree]
	}
	out
}

# nodes and log weights of the K-point Gauss-Hermite rule for the weight exp(-x^2 / 2) (Golub-Welsch),
# kept for the session
.lame_gh_rules <- new.env(parent = emptyenv())
.lame_gh_rule <- function(K) {
	key <- as.character(K)
	if (is.null(.lame_gh_rules[[key]])) {
		J <- matrix(0, K, K)
		J[cbind(seq_len(K - 1L), 2:K)] <- sqrt(seq_len(K - 1L))
		e <- eigen(J + t(J), symmetric = TRUE)
		.lame_gh_rules[[key]] <- list(x = e$values, lw = log(e$vectors[1L, ]^2) + .5 * log(2 * pi))
	}
	.lame_gh_rules[[key]]
}

# the marginal log mass of each cell by Gauss-Hermite quadrature in x = (t - t_mode) / scale, where the
# integrand is close to exp(-x^2 / 2): the 80-point value where the 48-point value agrees with it to
# 1e-10, NA elsewhere. against the certified integral the agreed values differ by 1.3e-12 at most for a
# noise variance up to 2 (every one of 4,420 cells agreed) and by 2e-9 at most up to 25
.lame_pois_marginal_gh <- function(y_r, t_mode, z_mode, scale, sd_prior, block = 4096L) {
	n <- length(y_r)
	out <- rep(NA_real_, n)
	lambda <- exp(z_mode)
	peak <- .poisson_log_mass(y_r, z_mode) + stats::dnorm(t_mode, log = TRUE)
	rules <- list(.lame_gh_rule(48L), .lame_gh_rule(80L))
	for (start in seq.int(1L, n, by = block)) {
		ix <- start:min(n, start + block - 1L)
		vals <- lapply(rules, function(r) {
			dt <- outer(scale[ix], r$x)
			dz <- sd_prior * dt
			v <- (y_r[ix] - lambda[ix]) * dz - lambda[ix] * (expm1(dz) - dz) - t_mode[ix] * dt - .5 * dt * dt +
				rep(.5 * r$x^2 + r$lw, each = length(ix))
			top <- v[cbind(seq_along(ix), max.col(replace(v, !is.finite(v), -Inf), "first"))]
			top + log(rowSums(exp(v - top)))
		})
		agree <- is.finite(vals[[1L]]) & is.finite(vals[[2L]]) & abs(vals[[1L]] - vals[[2L]]) <= 1e-10
		agree <- agree & is.finite(peak[ix]) & is.finite(lambda[ix]) & scale[ix] > 0
		out[ix[agree]] <- (peak[ix] + log(scale[ix]) + vals[[2L]])[agree]
	}
	out
}
