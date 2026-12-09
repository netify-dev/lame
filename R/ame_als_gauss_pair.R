# dyadic correlation of the normal empirical-bayes fit of a directed network (dcor = TRUE)
# the pair errors are bivariate normal with variance s2 and correlation rho, so every pair quantity is closed form

# posterior mean and sd of rho from the pair statistics A = sum E[e_ij^2 + e_ji^2], B = sum E[e_ij e_ji]
# and their count P, on a grid of rho = sin(theta), refined on a rho grid when sd < 0.05
.ae_gauss_rho_post <- function(A, B, P, ve, power = .ae_rho_prior_power(), ngrid = 1201L) {
	# log density of rho up to a constant, and its grid moments
	lden <- function(r) {
		q <- 1 - r^2
		-0.5 * P * log(q) - (A - 2 * r * B) / (2 * ve * q) + .lame_rho_prior_log(r, power)
	}
	moments <- function(r, lw) {
		w <- exp(lw - max(lw))
		m <- sum(w * r) / sum(w)
		list(mean = m, sd = sqrt(sum(w * (r - m)^2) / sum(w)))
	}
	th <- (seq_len(ngrid) - 0.5) / ngrid * pi - pi / 2
	r <- sin(th)
	out <- moments(r, lden(r) + log(cos(th)))
	# a posterior narrower than the grid cells is integrated again over 12 sd about the mean
	if (out$sd < 0.05) {
		lo <- max(out$mean - 12 * out$sd, -0.99999); hi <- min(out$mean + 12 * out$sd, 0.99999)
		rg <- seq(lo, hi, length.out = ngrid)
		out <- moments(rg, lden(rg))
	}
	out
}

# start of rho: the residual correlation of the pairs, kept inside (-0.9, 0.9), or the caller's value
.ae_gauss_rho_start <- function(cx, S) {
	if (!is.null(cx$pair_rho0) && is.finite(cx$pair_rho0)) return(max(min(cx$pair_rho0, 0.9), -0.9))
	pc <- cx$pair
	if (pc$n_pairs < 3L) return(0)
	eta <- .ae_mf_predictor(cx, S)$eta
	r1 <- pc$y1 - eta[pc$one]; r2 <- pc$y2 - eta[pc$two]
	est <- suppressWarnings(stats::cor(r1, r2))
	if (!is.finite(est)) return(0)
	max(min(est, 0.9), -0.9)
}

# expected working problem of every cell when dyads are pairs: the .ae_mf_cells arrays (pair log likelihood
# and whitened second moment in the first cell), the cross weight cw, G = W y, and the statistics, score and curvature of rho
# (compiled kernel ae_gauss_pair_cells_cpp)
.ae_gauss_pair_cells <- function(cx, S, eta, V3, rho) {
	pc <- cx$pair
	ve <- S$ve
	cvv <- .ae_pair_cov(cx, S)
	pk <- ae_gauss_pair_cells_cpp(cx$y, eta, V3, pc$one, pc$two, pc$y1, pc$y2, cvv, rho, ve, .ae_threads())
	A <- pk$A
	B <- pk$B
	P <- pc$n_pairs
	q <- 1 - rho^2
	# score and curvature of rho
	N <- B * (1 + rho^2) - rho * A
	rs <- P * rho / q + N / (ve * q^2)
	rc <- P * (1 + rho^2) / q^2 + ((2 * rho * B - A) * q + 4 * rho * N) / (ve * q^3)
	post <- if (P >= 3L) .ae_gauss_rho_post(A, B, P, ve) else list(mean = 0, sd = NA_real_)
	list(
		wk = list(z = pk$z, w = pk$w, ell = pk$ell, ee = pk$ee),
		pair = list(
			cw = pk$cw,
			G = pk$G,
			rs = rs,
			rc = rc,
			rho = rho,
			cv = cvv,
			A = A,
			B = B,
			rho_next = post$mean,
			rho_sd = post$sd
		)
	)
}

# cavity weights of pair cells: the information of y ~ N(m, s2 [[1, rho], [rho, 1]] + [[v1, cv], [cv, v2]])
# returns the diagonal weights (single-cell weight when the partner is missing) and the cross weights
# (compiled kernel ae_gauss_pair_info_w_cpp)
.ae_gauss_pair_info_w <- function(cx, eta, V3, cv, rho, ve) {
	pc <- cx$pair
	ae_gauss_pair_info_w_cpp(cx$y, eta, V3, pc$one, pc$two, as.double(cv), rho, ve, .ae_threads())
}

# refuse a directed normal network whose reciprocal pairs are all exactly equal, as the sampler does
# (.ame_check_normal_reciprocity): the posterior of rho is improper once the pairs exceed the mean rank bound
.ae_gauss_check_reciprocity <- function(prep, R) {
	Y <- prep$Yarr
	n <- prep$nr
	ut <- upper.tri(matrix(0, n, n))
	pairs <- NULL
	all_equal <- TRUE
	for (tt in seq_len(prep$Tt)) {
		y <- Y[, , tt]
		pr <- which(ut & !is.na(y) & !is.na(t(y)), arr.ind = TRUE)
		if (!nrow(pr)) next
		all_equal <- all_equal && all(y[pr] == t(y)[pr])
		pairs <- rbind(pairs, cbind(pr, period = tt))
		if (!all_equal) return(invisible(NULL))
	}
	m <- if (is.null(pairs)) 0L else nrow(pairs)
	if (m == 0L || !all_equal) return(invisible(NULL))
	# rank absorbed by the mean (.lame_panel_reciprocity_bound); the static effects, coefficients and factors count once
	Xlist <- if (prep$p_dyad > 0L) lapply(
		seq_len(prep$Tt),
		function(tt) array(prep$X[, , , tt], c(n, n, prep$p_dyad))
	) else
		lapply(seq_len(prep$Tt), function(tt) array(0, c(n, n, 0L)))
	bound <- .lame_panel_reciprocity_bound(Y, Xlist, TRUE, TRUE, R)$rank
	excess <- .lame_rho_improper_dyads(.ae_rho_prior_power())
	if (m - bound >= excess) {
		cli::cli_abort(
			c(
				"This directed normal model has an improper posterior under the reciprocity prior.",
				"i" = "All {m} observed reciprocal pairs are exactly equal; the actor, regression and factor rank bound is {bound}, and the posterior is improper once the pairs exceed it by {excess}.",
				"i" = "Use {.code symmetric = TRUE} for an undirected network, or {.code dcor = FALSE} for fixed zero reciprocity."
			),
			class = "lame_improper_normal_reciprocity"
		)
	}
	invisible(NULL)
}
