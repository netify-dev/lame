# empirical-Bayes estimator for dynamic binary ALS fits,
# the dynamic counterpart of ame_als_eb.R. Poisson panels use the
# Poisson-lognormal cell (`ctx$pln`, lame_dynamic_als_eb_pln.R) and normal
# panels the exact Gaussian cell (`ctx$nrm`, lame_dynamic_als_eb_nrm.R).
#
# the additive effects are random AR(1) paths around actor levels, as in lame():
#     a_it = alpha_i + d_it,  d_it = rho d_i,t-1 + e_it,  e_it ~ N(0, sigma^2),
# with (alpha_i, gamma_i) ~ N(0, Sab). paths, levels and coefficients solve one
# block-tridiagonal system with a border (.lde_factor()); Sab, sigma and rho take
# EM updates from posterior second moments under the hyperprior of lame();
# coefficients solve the Laplace-marginal estimating equations, with the Laplace
# covariance as their standard errors. a fit that does not settle is returned at its
# last iterate with a warning of class lame_als_unsettled (.lde_warn_unsettled()).

# the AR(1) deviation law

# diagonal of Q, the vector Q 1 and the sum 1' Q 1 for a stationary AR(1) of
# length Tt >= 2 with persistence rho
.lde_ar_coefs <- function(rho, Tt) {
	cdiag <- rep(1 + rho^2, Tt)
	cdiag[1L] <- 1
	cdiag[Tt] <- 1
	f <- rep((1 - rho)^2, Tt)
	f[1L] <- 1 - rho
	f[Tt] <- 1 - rho
	list(c = cdiag, f = f, g = sum(f))
}

# the product Q d for a vector or the columns of a matrix d (Tt rows)
.lde_q_times <- function(d, rho) {
	d <- as.matrix(d)
	Tt <- nrow(d)
	out <- d
	if (Tt > 1L) {
		out[] <- 0
		out[1L, ] <- d[1L, ] - rho * d[2L, ]
		out[Tt, ] <- d[Tt, ] - rho * d[Tt - 1L, ]
		if (Tt > 2L) {
			mid <- 2:(Tt - 1L)
			out[mid, ] <- (1 + rho^2) * d[mid, , drop = FALSE] -
				rho * (d[mid - 1L, , drop = FALSE] + d[mid + 1L, , drop = FALSE])
		}
	}
	out
}

# the structured solver

# dense products of the period recursion (src/lde_kernels.cpp): the numbers of R's own product,
# which takes every input the compiled one does not (non-finite entries, dimnames)
.lde_mm <- function(a, b, threads) {
	out <- lde_mm_cpp(a, b, FALSE, FALSE, threads)
	if (is.null(out)) a %*% b else out
}
.lde_cp <- function(a, b, threads) {
	out <- lde_mm_cpp(a, b, TRUE, FALSE, threads)
	if (is.null(out)) crossprod(a, b) else out
}
.lde_cp1 <- function(a, threads) {
	out <- lde_mm_cpp(a, a, TRUE, FALSE, threads)
	if (is.null(out)) crossprod(a) else out
}
.lde_bs_t <- function(r, x, threads) {
	out <- lde_backsolve_t_cpp(r, x, threads)
	if (is.null(out)) backsolve(r, x, transpose = TRUE) else out
}

# Cholesky with a growing ridge on failure; the blocks are positive definite,
# so a failure is rounding in a near-degenerate block
.lde_chol <- function(S, unit = 1) {
	ch <- tryCatch(chol(S), error = .lame_halt_through(function(e) NULL))
	if (!is.null(ch)) return(ch)
	S <- (S + t(S)) / 2
	# ridge relative to the largest diagonal entry, floored at the unit cell information
	base <- max(abs(diag(S)), unit)
	ridge <- 1e-10 * base
	for (k in 1:12) {
		ch <- tryCatch(chol(S + diag(ridge, nrow(S))), error = .lame_halt_through(function(e) NULL))
		if (!is.null(ch)) {
			# a ridge above rounding level changes the system the standard errors and evidence come from
			if (ridge > 1e-8 * base) {
				.ae_note_failure(
					"lde_chol_ridge",
					"the exact information of a dynamic empirical-Bayes block (it was solved with a ridge)",
					paste0("the block needed a ridge of ", signif(ridge / base, 2), " of its largest diagonal entry to factor")
				)
			}
			return(ch)
		}
		ridge <- ridge * 100
	}
	.lame_abort(
		"A dynamic empirical-Bayes information block is not positive definite.",
		class = "lame_als_numerical"
	)
}

# information of a unit-variance cell: 1, or 1 / var(y) for a normal response
.lde_cunit <- function(ctx) {
	v <- ctx$prior$vunit
	if (is.numeric(v) && length(v) == 1L && is.finite(v) && v > 0) 1 / v else 1
}

# forward elimination of the block-tridiagonal period information with a border:
#   A  : the Tt diagonal blocks (prior included)
#   b  : the AR(1) coupling of neighbouring periods, -diag(b)
#   C  : the Tt blocks coupling each period with the border (levels,
#        coefficients, static factors)
#   Hzz: the information of the border
# Schur complements S_1 = A_1, S_t = A_t - (b b') * S_{t-1}^-1 (elementwise),
# and S_z = Hzz - sum_t C_t' Y_t with Y = H_ss^-1 C
.lde_forward <- function(A, b, unit = 1) {
	Tt <- length(A)
	bb <- tcrossprod(b)
	Si <- vector("list", Tt)
	logdet <- 0
	prev <- NULL
	for (t in seq_len(Tt)) {
		S <- A[[t]]
		if (t > 1L) S <- S - bb * prev
		ch <- .lde_chol(S, unit)
		logdet <- logdet + 2 * sum(log(diag(ch)))
		prev <- chol2inv(ch)
		Si[[t]] <- prev
	}
	list(Si = Si, logdet = logdet)
}

# solve H_ss Y = C for a list C of Tt blocks (dim(s_t) x r each)
.lde_xx_solve <- function(Si, C, b) {
	Tt <- length(Si)
	th <- .ae_threads()
	# compiled recursion (src/lde_kernels.cpp); the R code below takes the inputs it does not
	Y <- lde_xx_solve_cpp(Si, C, b, th)
	if (!is.null(Y)) return(Y)
	w <- vector("list", Tt)
	w[[1L]] <- C[[1L]]
	if (Tt > 1L) for (t in 2:Tt) w[[t]] <- C[[t]] + b * .lde_mm(Si[[t - 1L]], w[[t - 1L]], th)
	Y <- vector("list", Tt)
	Y[[Tt]] <- .lde_mm(Si[[Tt]], w[[Tt]], th)
	if (Tt > 1L) for (t in (Tt - 1L):1L) {
		Y[[t]] <- .lde_mm(Si[[t]], w[[t]] + b * Y[[t + 1L]], th)
	}
	Y
}

# factorise the information matrix: `qx` path rows lead each period block and
# `nl` level columns lead the border; `cdiag` holds the diagonal path-level
# coupling of each C_t, which saves those products
.lde_factor <- function(A, b, C, Hzz, qx, nl, cdiag = NULL, unit = 1) {
	Tt <- length(A)
	# compiled factorisation (src/lde_kernels.cpp); the R code below takes the other inputs and
	# every block that needs a ridge
	cf <- if (!is.null(cdiag)) lde_factor_cpp(A, b, C, Hzz, nl, cdiag, .ae_threads())
	if (!is.null(cf)) {
		return(list(
			Tt = Tt,
			qx = qx,
			nl = nl,
			r = ncol(Hzz),
			b = b,
			unit = unit,
			Si = cf$Si,
			C = C,
			Y = cf$Y,
			Sz = cf$Sz,
			Szi = cf$Szi,
			chz = cf$chz,
			chl = cf$chl,
			logdet_xx = cf$logdet_xx,
			logdet_z = cf$logdet_z,
			logdet_l = cf$logdet_l
		))
	}
	fw <- .lde_forward(A, b, unit)
	Y <- .lde_xx_solve(fw$Si, C, b)
	Sz <- Hzz
	th <- .ae_threads()
	if (is.null(cdiag)) {
		for (t in seq_len(Tt)) Sz <- Sz - .lde_cp(C[[t]], Y[[t]], th)
	} else {
		il <- seq_len(nl)
		ir <- seq_len(ncol(Hzz))[-il]
		for (t in seq_len(Tt)) {
			Sz[il, ] <- Sz[il, , drop = FALSE] - cdiag[[t]] * Y[[t]]
			if (length(ir)) Sz[ir, ] <- Sz[ir, , drop = FALSE] - .lde_cp(C[[t]][, ir, drop = FALSE], Y[[t]], th)
		}
	}
	Sz <- (Sz + t(Sz)) / 2
	chz <- .lde_chol(Sz, unit)
	Szi <- chol2inv(chz)
	il <- seq_len(nl)
	chl <- .lde_chol(Sz[il, il, drop = FALSE], unit)
	list(
		Tt = Tt,
		qx = qx,
		nl = nl,
		r = ncol(Hzz),
		b = b,
		unit = unit,
		Si = fw$Si,
		C = C,
		Y = Y,
		Sz = Sz,
		Szi = Szi,
		chz = chz,
		chl = chl,
		logdet_xx = fw$logdet,
		logdet_z = 2 * sum(log(diag(chz))),
		logdet_l = 2 * sum(log(diag(chl)))
	)
}

# posterior mode: rs the Tt period right-hand sides, rz the border's
.lde_solve <- function(fac, rs, rz) {
	Tt <- fac$Tt
	Cy <- lapply(rs, function(v) matrix(v, ncol = 1L))
	yh <- .lde_xx_solve(fac$Si, Cy, fac$b)
	rhs <- rz
	for (t in seq_len(Tt)) rhs <- rhs - as.vector(crossprod(fac$C[[t]], yh[[t]]))
	z <- as.vector(fac$Szi %*% rhs)
	s <- lapply(seq_len(Tt), function(t) as.vector(yh[[t]]) - as.vector(fac$Y[[t]] %*% z))
	list(s = s, z = z)
}

# solve for the periods and the levels with the other border unknowns held at
# zero and right-hand side (rs, 0); used by the Laplace correction
.lde_solve_cond <- function(fac, rs) {
	Tt <- fac$Tt
	il <- seq_len(fac$nl)
	Cy <- lapply(rs, function(v) matrix(v, ncol = 1L))
	yh <- .lde_xx_solve(fac$Si, Cy, fac$b)
	rhs <- numeric(fac$nl)
	for (t in seq_len(Tt)) rhs <- rhs - as.vector(crossprod(fac$C[[t]][, il, drop = FALSE], yh[[t]]))
	chl <- if (is.null(fac$chl)) .lde_chol(
		fac$Sz[il, il, drop = FALSE],
		if (is.null(fac$unit)) 1 else fac$unit
	) else fac$chl
	zl <- as.vector(backsolve(chl, backsolve(chl, rhs, transpose = TRUE)))
	s <- lapply(seq_len(Tt), function(t) {
		as.vector(yh[[t]]) - as.vector(fac$Y[[t]][, il, drop = FALSE] %*% zl)
	})
	list(s = s, lev = zl)
}

# diagonal blocks of the inverse period information (Omega_tt) and the diagonals
# of its first off-diagonal blocks, by backward recursion with Z = diag(b) Si_t
.lde_omega <- function(fac, lag = TRUE) {
	Tt <- fac$Tt; b <- fac$b
	Om <- vector("list", Tt)
	Ol <- vector("list", max(Tt - 1L, 0L))
	th <- .ae_threads()
	# compiled recursion (src/lde_kernels.cpp); the R code below takes the inputs it does not
	out <- lde_omega_cpp(fac$Si, b, lag, th)
	if (!is.null(out)) return(out)
	Om[[Tt]] <- fac$Si[[Tt]]
	if (Tt > 1L) for (t in (Tt - 1L):1L) {
		Z <- b * fac$Si[[t]]
		if (lag) Ol[[t]] <- colSums(Z * Om[[t + 1L]])
		Om[[t]] <- fac$Si[[t]] + .lde_cp(Z, .lde_mm(Om[[t + 1L]], Z, th), th)
	}
	list(diag = Om, lag = Ol)
}

# posterior moments: marginal variances and lag-one covariances of each period's
# unknowns, the path-level and border covariances (skipped with moments = FALSE),
# and with `cond` the covariance of the paths with the levels integrated out
.lde_posterior <- function(fac, cond = TRUE, moments = TRUE) {
	Tt <- fac$Tt; qx <- fac$qx
	ix <- seq_len(qx)
	il <- seq_len(fac$nl)
	om <- .lde_omega(fac, lag = moments)
	qs <- nrow(om$diag[[1L]])
	th <- .ae_threads()
	out <- list()
	if (moments) {
		# X_t' = R^-T Y_t' with Sz = R'R, so that Y_t Szi Y_s' = X_t X_s'; the compiled sums
		# (src/lde_kernels.cpp) are colSums(X_t^2) and colSums(X_t * X_t+1)
		xs <- lde_post_sums_cpp(fac$chz, fac$Y, th)
		if (is.null(xs)) {
			Xt <- lapply(seq_len(Tt), function(t) .lde_bs_t(fac$chz, t(fac$Y[[t]]), th))
			xs <- list(vs = matrix(0, qs, Tt), cl = matrix(0, qs, max(Tt - 1L, 0L)))
			for (t in seq_len(Tt)) xs$vs[, t] <- colSums(Xt[[t]]^2)
			if (Tt > 1L) for (t in seq_len(Tt - 1L)) xs$cl[, t] <- colSums(Xt[[t]] * Xt[[t + 1L]])
		}
		out$var_s <- matrix(0, qs, Tt)
		out$cov_xl <- matrix(0, qx, Tt)
		out$cov_lag <- matrix(0, qs, max(Tt - 1L, 0L))
		for (t in seq_len(Tt)) {
			out$var_s[, t] <- diag(om$diag[[t]]) + xs$vs[, t]
			out$cov_xl[, t] <- -rowSums(fac$Y[[t]][ix, , drop = FALSE] * t(fac$Szi[, il[ix], drop = FALSE]))
		}
		if (Tt > 1L) for (t in seq_len(Tt - 1L)) {
			out$cov_lag[, t] <- om$lag[[t]] + xs$cl[, t]
		}
		out$var_x <- out$var_s[ix, , drop = FALSE]
		out$cov_zz <- fac$Szi
	}
	out$om <- om
	if (cond) {
		# Y_l Sl^-1 Y_l' = X X' with X' = R_l^-T Y_l'
		chl <- fac$chl
		out$cond <- lde_cond_cpp(chl, fac$Y, om$diag, qx, fac$nl, th)
		if (is.null(out$cond)) out$cond <- lapply(seq_len(Tt), function(t) {
			Xl <- .lde_bs_t(chl, t(fac$Y[[t]][ix, il, drop = FALSE]), th)
			om$diag[[t]][ix, ix, drop = FALSE] + .lde_cp1(Xl, th)
		})
	}
	out
}

# hyperprior and state

# the unit of a variance: var(y) for a normal panel, 1 for families with a
# fixed latent scale; variance floors are fractions of it
.lde_vunit <- function(prep, nrm) {
	if (!isTRUE(nrm)) return(1)
	v <- stats::var(c(prep$Yarr), na.rm = TRUE)
	if (is.finite(v) && v > 0) v else 1
}

# hyperparameter priors of the dynamic additive effects as lame() sets them;
# `prior` overrides the defaults
.lde_prior <- function(prep, kind, prior = list(), rvar = TRUE, cvar = TRUE, pln = FALSE, nrm = FALSE, static_ab = FALSE) {
	prior <- if (is.list(prior)) prior else list()
	hp <- if (isTRUE(pln)) .lde_hyperprior_pois(prep$Yarr) else if (isTRUE(nrm)) .lde_hyperprior_nrm(prep$Yarr) else .ae_eb_hyperprior(prep$Yarr, prep$bip)
	vunit <- .lde_vunit(prep, nrm)
	Sab0 <- prior$Sab0
	if (is.null(Sab0)) Sab0 <- hp$Sab0
	Sab0 <- as.matrix(Sab0)
	eta0 <- prior$etaab
	if (is.null(eta0)) eta0 <- prior$eta0
	# the innovation scale below reads the prior mean of the level variance at the sampler's weight
	eta_s <- if (is.null(eta0)) hp$eta0 else eta0
	if (is.null(eta0) && !isTRUE(static_ab)) eta0 <- hp$eta0
	# static effects take the default weight of the static route (.ae_eb_prior, .ae_eb_hyperprior_norm),
	# whose fit this one then is (.ae_eb_prior_weight; a directed binary fit counts its actors at half). the levels of moving effects keep the sampler's weight: they share each actor's
	# cells with its ar(1) deviations, and at one actor the levels took up the deviations (binary
	# dynamic_ab, 30 actors: va covered 0.86 against 0.89, its bias +0.022 against +0.004)
	if (is.null(eta0) && isTRUE(static_ab)) {
		n_act <- min(prep$nr, prep$nc)
		eta0 <- if (isTRUE(nrm)) .ae_eb_prior_weight_normal(hp$eta0, n_act) else
			if (!isTRUE(pln) && identical(kind, "directed")) .ae_eb_prior_weight(hp$eta0, n_act / 2) else hp$eta0
	}
	rho_mean <- .ae_default(prior$rho_ab_mean, 0.8)
	rho_sd <- .ae_default(prior$rho_ab_sd, 0.15)
	shape <- .ae_default(prior$sigma_ab_shape, 2)
	scale <- prior$sigma_ab_scale
	if (is.null(scale)) {
		# pooled level variance times (1 - rho^2), so the stationary deviation
		# variance matches the level variance a priori
		mult <- if (is.finite(eta_s) && eta_s > 3) eta_s / (eta_s - 3) else 1
		v <- if (identical(kind, "symmetric")) {
			if (isTRUE(rvar)) Sab0[1L, 1L]
		} else c(if (isTRUE(rvar)) Sab0[1L, 1L], if (isTRUE(cvar)) Sab0[2L, 2L])
		v <- v[is.finite(v) & v > 0]
		scale <- if (!length(v)) vunit else max(mult * mean(v) * (1 - min(rho_mean^2, 0.9801)), 1e-6 * vunit)
	}
	out <- list(
		Sab0 = Sab0,
		eta0 = eta0,
		rho_mean = rho_mean,
		rho_sd = rho_sd,
		shape = shape,
		scale = scale,
		rho_lo = -0.99,
		rho_hi = 0.99,
		vunit = vunit,
		# shift making the EM fixed point of Sab the inverse-Wishart posterior mean
		shift = -((if (identical(kind, "directed")) 2 else 1) + 1)
	)
	# the sampler's prior of the count-cell noise variance: one degree of freedom on prior$s20
	if (isTRUE(pln)) out$ve_prior <- c(nu0 = 1, s20 = if (is.null(prior$s20)) 1 else .lame_validate_s20(prior$s20))
	# a normal residual variance: the same inverse-gamma on the sampler's default scale
	if (isTRUE(nrm)) out$ve_prior <- c(nu0 = 1, s20 = .lame_residual_prior_scale(prep$Yarr, "normal", prior$s20))
	out
}

# the working problem of a binary cell

# probit score, unfloored Fisher weight, its first and second derivatives and
# the log likelihood of complete cells
.lde_probit_raw <- function(yy, ee) {
	lp1 <- stats::pnorm(ee, log.p = TRUE)
	lp0 <- stats::pnorm(ee, lower.tail = FALSE, log.p = TRUE)
	ld <- stats::dnorm(ee, log = TRUE)
	lam1 <- exp(ld - lp1)
	lam0 <- exp(ld - lp0)
	hprime <- lam1 * lam0 * (lam0 - lam1 - 2 * ee)
	mm <- lam0 - lam1 - 2 * ee
	list(
		score = yy * lam1 - (1 - yy) * lam0,
		wraw = lam1 * lam0,
		hprime = hprime,
		hpp = hprime * mm + lam1 * lam0 * (lam0^2 + lam1^2 + ee * (lam1 - lam0) - 2),
		ell = ifelse(yy == 1, lp1, lp0)
	)
}

# score, floored Fisher weight w, working response z = eta + s / w and the
# derivatives h' and h'' of the weight (for the Laplace correction) of observed
# cells, zero elsewhere. the working shift is capped at delta_cap, with
# w = |score| / delta_cap there so w * shift stays the score; constants match
# .ae_irls_score_step()
.lde_work <- function(y, eta, link, delta_cap = 30, wfloor = 1e-8) {
	obs <- is.finite(y)
	yy <- y; yy[!obs] <- 0
	ee <- eta; ee[!obs] <- 0
	if (identical(link, "probit")) {
		pr <- .lde_probit_raw(yy, ee)
		score <- pr$score
		w <- pmax(pr$wraw, wfloor)
		hprime <- pr$hprime
		hpp <- pr$hpp
		dev <- -2 * pr$ell
	} else {
		p <- stats::plogis(ee)
		qq <- stats::plogis(-ee)
		score <- yy * qq - (1 - yy) * p
		w <- pmax(p * qq, wfloor)
		hprime <- p * qq * (1 - 2 * p)
		hpp <- p * qq * ((qq - p)^2 - 2 * p * qq)
		dev <- 2 * (log1p(exp(-abs(ee))) + pmax(-(2 * yy - 1) * ee, 0))
	}
	# the capped working shift, as for counts (.fast_pln_work_cells; the floor is taken already)
	wk <- .fast_pln_work_cells(obs, ee, score, w, hprime, hpp, NULL, delta_cap, wfloor)
	dev[!obs] <- 0
	list(z = wk$z, w = wk$w, score = wk$score, hprime = wk$hprime, hpp = wk$hpp, dev = sum(dev))
}

# the problem

# prior precision of the stacked levels (alpha, gamma): a directed pair is
# correlated, the two sides of a bipartite panel are not, a symmetric network
# has one effect per actor
.lde_level_precision <- function(sab, kind, na, nb) {
	if (identical(kind, "symmetric")) return(diag(1 / sab[1L, 1L], na))
	if (identical(kind, "bipartite")) {
		return(diag(c(rep(1 / sab[1L, 1L], na), rep(1 / sab[2L, 2L], nb))))
	}
	P <- solve(sab)
	rbind(
		cbind(P[1L, 1L] * diag(na), P[1L, 2L] * diag(na)),
		cbind(P[2L, 1L] * diag(na), P[2L, 2L] * diag(na))
	)
}

# the design of the active actors' cells: intercept, dyadic covariates and node
# covariates broadcast per period; a symmetric network adds both members' values
.lde_design <- function(prep, symmetric, ia, ib) {
	Tt <- prep$Tt
	na <- length(ia); nb <- length(ib)
	lay <- .lda_coef_layout(prep, include_nodes = TRUE)
	nm <- lay$names
	pall <- length(nm)
	X <- array(0, dim = c(na, nb, pall, Tt))
	X[, , 1L, ] <- 1
	pd <- prep$p_dyad
	if (pd > 0L) {
		for (k in seq_len(pd)) {
			xk <- prep$X[ia, ib, k, , drop = FALSE]
			xk[!is.finite(xk)] <- 0
			X[, , 1L + k, ] <- xk
		}
	}
	node_arr <- function(W, W_arr) {
		if (is.null(W) || !ncol(W)) return(NULL)
		if (!is.null(W_arr)) {
			A <- W_arr
		} else {
			A <- array(rep(W, Tt), dim = c(nrow(W), ncol(W), Tt))
		}
		A[!is.finite(A)] <- 0
		A
	}
	Wr <- node_arr(prep$W_row, prep$W_row_arr)
	Wc <- node_arr(prep$W_col, prep$W_col_arr)
	col <- 1L + pd
	one_a <- rep(1, na); one_b <- rep(1, nb)
	if (isTRUE(symmetric)) {
		for (W in list(Wr, Wc)) if (!is.null(W)) for (k in seq_len(dim(W)[2L])) {
			col <- col + 1L
			for (t in seq_len(Tt)) {
				X[, , col, t] <- outer(W[ia, k, t], one_b) + outer(one_a, W[ib, k, t])
			}
		}
	} else {
		if (!is.null(Wr)) for (k in seq_len(dim(Wr)[2L])) {
			col <- col + 1L
			for (t in seq_len(Tt)) X[, , col, t] <- outer(Wr[ia, k, t], one_b)
		}
		if (!is.null(Wc)) for (k in seq_len(dim(Wc)[2L])) {
			col <- col + 1L
			for (t in seq_len(Tt)) X[, , col, t] <- outer(one_a, Wc[ib, k, t])
		}
	}
	list(X = X, names = nm, block = lay$block)
}

# layout of the coefficient unknowns: static coefficients first, then for each
# moving coefficient its states of periods 0 to Tt (1 to Tt under rw2), grouped
# by block, then the long-run mean of each ar1 coefficient. `thidx[[t]]` gives
# each coefficient's position in period t, `pos_all(i)` all states of moving
# coefficient i and `mupos[i]` the position of its long-run mean (0 off ar1)
.lde_beta_layout <- function(names, block, mask, kind, Tt, kind_by_block = NULL) {
	if (is.null(kind_by_block)) kind_by_block <- stats::setNames(character(0), character(0))
	pall <- length(names)
	if (is.null(mask) || !any(mask)) {
		return(list(
			any = FALSE,
			mth = pall,
			ps = pall,
			pd = 0L,
			static_idx = seq_len(pall),
			dyn_idx = integer(0),
			thidx = rep(list(seq_len(pall)), Tt),
			pos0 = integer(0),
			groups = character(0),
			grp = integer(0),
			ng = 0L,
			kind = NULL
		))
	}
	static_idx <- which(!mask); dyn_idx <- which(mask)
	ps <- length(static_idx); pd <- length(dyn_idx)
	first <- if (identical(kind, "rw2")) 1L else 0L
	nst <- Tt + 1L - first
	posd <- function(i, t) ps + (i - 1L) * nst + (t - first) + 1L
	pos_all <- function(i) ps + (i - 1L) * nst + seq_len(nst)
	thidx <- lapply(seq_len(Tt), function(t) {
		v <- integer(pall)
		v[static_idx] <- seq_len(ps)
		v[dyn_idx] <- vapply(seq_len(pd), function(i) posd(i, t), integer(1))
		v
	})
	groups <- unique(block[dyn_idx])
	grp <- match(block[dyn_idx], groups)
	# kind of each group: the fit's, or rw1 for the intercept the dynamic_ab rule adds to ar1 blocks
	kind_g <- unname(ifelse(groups %in% names(kind_by_block), kind_by_block[groups], kind))
	ar1 <- identical(kind, "ar1") & kind_g[grp] == "ar1"
	mupos <- integer(pd)
	mupos[ar1] <- ps + pd * nst + seq_len(sum(ar1))
	list(
		any = TRUE,
		mth = ps + pd * nst + sum(ar1),
		ps = ps,
		pd = pd,
		static_idx = static_idx,
		dyn_idx = dyn_idx,
		thidx = thidx,
		pos0 = if (first == 0L) vapply(seq_len(pd), function(i) posd(i, 0L), integer(1)) else integer(0),
		posd = posd,
		pos_all = pos_all,
		groups = groups,
		grp = grp,
		ng = length(groups),
		kind = kind,
		kind_g = kind_g,
		ar1 = ar1,
		mupos = mupos
	)
}

# precision of the coefficient unknowns: the g-prior of the static ones and the
# AR(1) prior of lame() on moving states (or the sampler's rw2 precision). an
# ar1 path is stationary around its long-run mean mu, with mu ~ N(0, vmu): the
# joint precision of (states, mu) is [K, -K 1; -1' K, 1' K 1 + 1 / vmu]
.lde_theta_prior <- function(ctx, hyp) {
	lay <- ctx$beta
	P <- ctx$Lstat
	if (!lay$any) return(P)
	Tt <- ctx$Tt
	# an rw2 path: its change since the first period, with its level under the coefficient prior
	K2 <- if (identical(lay$kind, "rw2")) .lame_beta_change_precision("rw2", Tt)
	for (i in seq_len(lay$pd)) {
		g <- lay$grp[i]
		rho <- hyp$beta$rho[g]
		tau <- 1 / (hyp$beta$s2[g] * lay$lam[i])
		pos <- lay$pos_all(i)
		if (!is.null(K2)) {
			P[pos, pos] <- P[pos, pos] + K2 * tau
			P[pos[1L], pos[1L]] <- P[pos[1L], pos[1L]] + 1 / lay$vmu[i]
			next
		}
		first <- if (isTRUE(lay$ar1[i])) tau else 1 / lay$v0[i] + rho^2 * tau
		d <- c(first, rep((1 + rho^2) * tau, max(Tt - 1L, 0L)), tau)
		P[cbind(pos, pos)] <- P[cbind(pos, pos)] + d
		P[cbind(pos[-1L], pos[-length(pos)])] <- P[cbind(pos[-1L], pos[-length(pos)])] - rho * tau
		P[cbind(pos[-length(pos)], pos[-1L])] <- P[cbind(pos[-length(pos)], pos[-1L])] - rho * tau
		if (isTRUE(lay$ar1[i])) {
			# row sums of the stationary block couple the states with their mean
			k1 <- c((1 - rho) * tau, rep((1 - rho)^2 * tau, max(Tt - 1L, 0L)), (1 - rho) * tau)
			mp <- lay$mupos[i]
			P[pos, mp] <- P[pos, mp] - k1
			P[mp, pos] <- P[mp, pos] - k1
			P[mp, mp] <- P[mp, mp] + sum(k1) + 1 / lay$vmu[i]
		}
	}
	P
}

# the context of a fit: everything fixed across iterations.
#   coef_prior : "mcmc" places the Zellner g-prior of lame() on the coefficients; "flat" none
#   R          : latent rank; fmode "fac" (static factors) or "dynamic" (moving positions)
#   beta_mask  : the moving design columns; beta_kind "ar1", "rw1" or "rw2"
.lde_context <- function(
	prep,
	symmetric,
	link = "probit",
	prior = list(),
	coef_prior = c("mcmc", "flat"),
	R = 0L,
	beta_mask = NULL,
	beta_kind = "ar1",
	dynamic_ab = TRUE,
	rvar = TRUE,
	cvar = TRUE,
	beta_pool = "none",
	dynamic_uv = FALSE,
	dynamic_uv_kind = "ar1",
	dcor = FALSE,
	beta_kind_by_block = NULL
) {
	coef_prior <- .chk_choice(coef_prior)
	bip <- isTRUE(prep$bip)
	# count panels use the Poisson-lognormal cell and normal panels the Gaussian
	# cell, each with the noise variance as a hyperparameter
	pln <- identical(link, "log")
	nrm <- identical(link, "identity")
	vehyp <- pln || nrm
	# a constant normal response has no variation to model
	if (nrm) {
		vy <- stats::var(c(prep$Yarr), na.rm = TRUE)
		if (!is.finite(vy) || vy <= 0) {
			.lde_refuse(
				"a constant normal response", "The observed responses are all equal (or there are fewer than two), so there is no variation to model and the residual variance is not identified."
			)
		}
	}
	kind <- if (isTRUE(symmetric)) "symmetric" else if (bip) "bipartite" else "directed"
	Tt <- prep$Tt
	Y <- prep$Yarr
	if (kind == "symmetric") {
		for (t in seq_len(Tt)) Y[, , t] <- .ae_symmetrize(Y[, , t])
	}
	obs <- is.finite(Y)
	row_any <- apply(obs, 1L, any)
	col_any <- apply(obs, 2L, any)
	if (bip) {
		ia <- which(row_any); ib <- which(col_any)
	} else {
		ia <- ib <- which(row_any | col_any)
	}
	na <- length(ia); nb <- length(ib)
	sym <- identical(kind, "symmetric")
	q <- if (sym) na else na + nb
	# a disabled margin (rvar / cvar) is a point mass at zero, as in the sampler: a
	# huge prior precision and no EM update. `fzm` flags the margins, `fz` the effects
	fzm <- if (sym) rep(!isTRUE(rvar), 2L) else c(!isTRUE(rvar), !isTRUE(cvar))
	fz <- if (sym) rep(fzm[1L], q) else c(rep(fzm[1L], na), rep(fzm[2L], nb))
	R <- as.integer(R)
	# "dynamic": moving positions; "fac": static factors with the variational
	# posterior of the static estimator (lame_dynamic_als_eb_fac.R)
	fmode <- if (R == 0L) "none" else if (isTRUE(dynamic_uv)) "dynamic" else "fac"
	des <- .lde_design(prep, sym, ia, ib)
	pall <- dim(des$X)[3L]
	if (identical(beta_kind, "rw2") && !is.null(beta_mask) && any(beta_mask) && Tt < 3L) {
		.lame_abort("{.arg dynamic_beta_kind = \"rw2\"} requires at least 3 time periods.")
	}
	lay <- .lde_beta_layout(des$names, des$block, beta_mask, beta_kind, Tt, beta_kind_by_block)
	# pooled moving-coefficient hyperparameters, as dynamic_beta_pool in the
	# sampler: a shared gamma scale for the innovations, a logit-normal law for the
	# persistences (ar1 only)
	pool <- list(
		sigma = lay$any && lay$ng >= 2L && beta_pool %in% c("sigma", "both"),
		rho = lay$any && sum(lay$kind_g == "ar1") >= 2L && beta_pool %in% c("rho", "both") &&
			identical(lay$kind, "ar1")
	)
	yred <- Y[ia, ib, , drop = FALSE]
	obsr <- is.finite(yred)
	# dyadic correlation: a directed probit or normal network pairs the two cells
	# of a dyad in the iteration (lame_dynamic_als_eb_pair.R); a count panel
	# estimates it as a stage at the fitted state
	pair_stage <- pln && isTRUE(dcor) && identical(kind, "directed")
	dcor <- isTRUE(dcor) && identical(kind, "directed") && (identical(link, "probit") || nrm)
	lgy <- if (pln) { g <- yred; g[!obsr] <- 0; lgamma(g + 1) }
	cd <- .lde_coef_design(des, obsr, Tt, na, nb, pall, lay)
	Xc <- cd$Xc
	centre_v <- cd$centre
	# the panel prior counts the periods that hold an observed cell: one without adds nothing to the fit
	cp <- .lde_coef_precision(
		prep, lay, cd$XtX, cd$ms, max(sum(apply(obsr, 3L, any)), 1L), pall, coef_prior, bip, nrm, pln, prior,
		level_free = .lame_level_free(if (nrm) "normal" else if (pln) "poisson" else "binary", identical(des$names[1L], "intercept"))
	)
	lay <- cp$lay
	unit_var <- cp$unit_var
	Lth <- cp$Lth
	Lstat <- cp$Lstat
	bp <- .lde_beta_hyper(prep, prior, unit_var, pln, nrm)
	list(
		kind = kind,
		sym = sym,
		bip = bip,
		nu = if (sym) 0.5 else 1,
		static_ab = !isTRUE(dynamic_ab),
		static_s2 = 1e-4 * .lde_vunit(prep, nrm),
		nr = prep$nr,
		nc = prep$nc,
		na = na,
		nb = nb,
		q = q,
		Tt = Tt,
		ia = ia,
		ib = ib,
		y = yred,
		obs = obsr,
		Xc = Xc,
		centre = centre_v,
		scale = cd$scale,
		moved = any(centre_v != 0) || any(cd$scale != 1),
		far_zero = cd$far_zero,
		pall = pall,
		mth = lay$mth,
		beta = lay,
		thidx = lay$thidx,
		names = des$names,
		block = des$block,
		link = link,
		pln = pln,
		nrm = nrm,
		ysd = sqrt(unit_var),
		vehyp = vehyp,
		lgy = lgy,
		prior = .lde_prior(prep, kind, prior, rvar = !fzm[1L], cvar = !fzm[2L], pln = pln, nrm = nrm, static_ab = !isTRUE(dynamic_ab)),
		fzm = fzm,
		fz = fz,
		pm = ifelse(fz, 1e8, 1),
		Lth = Lth,
		Lstat = Lstat,
		coef_prior = coef_prior,
		betaprior = bp,
		pool = pool,
		beta_pool = beta_pool,
		R = R,
		fmode = fmode,
		uvp = if (fmode == "dynamic") .lde_pos_prior(
			prior,
			gaussian_bip_ar = nrm && bip && identical(dynamic_uv_kind, "ar1"),
			# positions carry the response unit here: there is no G to carry it
			scale_default = if (nrm && (bip || sym)) .lame_unit_sd(prep$Yarr, "normal") else .lame_sigma_uv_scale_default(
				prep$Yarr,
				if (nrm) "normal" else "binary",
				bip = bip,
				symmetric = sym
			),
			light = !nrm
		),
		# moving-position transition: Gaussian AR(1) ("ar1") or Student-t with
		# t_nu degrees of freedom ("t", default 4)
		uv_kind = if (fmode == "dynamic") dynamic_uv_kind else "ar1",
		t_nu = if (is.null(prior$t_nu)) 4 else prior$t_nu,
		# scale of the factor covariance prior (R/uv_prior.R)
		suv0 = .lame_uv_prior_scale(prep$Yarr, if (nrm) "normal" else if (pln) "poisson" else "binary"),
		# shared prior of the static factors of a directed panel
		uv_static = if (fmode == "fac" && identical(kind, "directed")) .lame_uv_prior(
			prep$Yarr,
			if (nrm) "normal" else if (pln) "poisson" else "binary",
			R
		),
		dcor = dcor,
		pair_stage = pair_stage,
		pc = if (dcor || pair_stage) .lde_pair_context(yred),
		# rule for the scale of the static factors' prior (options(lame.eb_scale)):
		# "cavity" (default) or "plugin"; hold_scale keeps it fixed
		fscale = if (fmode == "fac") .ae_mf_scale_rule(R) else "plugin",
		hold_scale = FALSE,
		row_names = prep$row_names,
		col_names = prep$col_names,
		time_names = prep$time_names
	)
}


# the covariate matrices of the observed cells, those with a constant coefficient measured from their
# mean in units of their standard deviation, with their cross-product and the mean square of each column
.lde_coef_design <- function(des, obsr, Tt, na, nb, pall, lay) {
	# cells-by-covariates matrix of every period (NA design entries are zero)
	Xc <- lapply(seq_len(Tt), function(t) matrix(des$X[, , , t], na * nb, pall))
	centre_v <- numeric(pall)
	scale_v <- rep(1, pall)
	far_zero <- NULL
	# a covariate with a constant coefficient is measured from its mean over the observed cells in units of
	# its standard deviation there, whether or not another coefficient moves (R/design_centre.R); one with a
	# moving coefficient is left as given, since its prior refers to the raw column
	if (pall > 1L) {
		cells <- do.call(rbind, lapply(seq_len(Tt), function(t) Xc[[t]][as.vector(obsr[, , t]), , drop = FALSE]))
		cols <- setdiff(lay$static_idx, 1L)
		if (length(cols) && nrow(cells)) {
			centre_v[cols] <- colMeans(cells)[cols]
			if (nrow(cells) > 1L) {
				sd_v <- apply(cells[, cols, drop = FALSE], 2L, stats::sd)
				scale_v[cols] <- ifelse(is.finite(sd_v) & sd_v > 0, sd_v, 1)
			}
			Xc <- lapply(Xc, function(M) sweep(sweep(M, 2L, centre_v, "-"), 2L, scale_v, "/"))
		}
		if (length(lay$dyn_idx) && nrow(cells) > 1L) {
			far_zero <- list(
				mom = cbind(mean = colMeans(cells), sd = apply(cells, 2L, stats::sd)),
				moving = seq_len(pall) %in% setdiff(lay$dyn_idx, 1L)
			)
			rownames(far_zero$mom) <- des$names
		}
	}
	# the Zellner g-prior of lame(): precision sum_t X_t' X_t / (T g) on the
	# observed cells, g = n^2 (times var(y) for a normal response)
	XtX <- matrix(0, pall, pall)
	ms <- numeric(pall); nobs <- 0
	for (t in seq_len(Tt)) {
		o <- as.vector(obsr[, , t])
		XtX <- XtX + crossprod(Xc[[t]][o, , drop = FALSE])
		nobs <- nobs + sum(o)
	}
	ms <- diag(XtX) / max(nobs, 1)
	list(Xc = Xc, centre = centre_v, scale = scale_v, XtX = XtX, ms = ms, far_zero = far_zero)
}

# the coefficient prior precisions and the prior scales of the moving coefficients, `Tt` the number of periods
# that hold an observed cell
# (level_free: the intercept of a normal or count fit, the first column, has a flat prior, static or
# moving; see .lame_level_free)
.lde_coef_precision <- function(prep, lay, XtX, ms, Tt, pall, coef_prior, bip, nrm, pln, prior, level_free = FALSE) {
	unit_var <- if (nrm) .lame_unit_var(prep$Yarr, "normal") else 1
	# a binary panel takes the sampler's prior times .ae_eb_coef_weight, the weight of the static binary fit
	gscale <- if (nrm || pln) unit_var else unit_var / .ae_eb_coef_weight
	Lth <- if (identical(coef_prior, "mcmc")) XtX / (Tt * prep$nr^2 * gscale) else matrix(0, pall, pall)
	Lstat <- matrix(0, lay$mth, lay$mth)
	# static coefficients next to paths take the sampler's prior: the marginal of the panel prior on their
	# block (unipartite) or n^2 over the mean square of each column in the unit of the response (bipartite);
	# without paths every coefficient is static and the panel prior is the prior of the block
	Lstat[seq_len(lay$ps), seq_len(lay$ps)] <- if (!lay$any || !identical(coef_prior, "mcmc") || !lay$ps) {
		Lth[lay$static_idx, lay$static_idx, drop = FALSE]
	} else if (bip) {
		ms_s <- ifelse(ms[lay$static_idx] > 0, ms[lay$static_idx], 1)
		diag(1 / (prep$nr^2 * gscale * ifelse(lay$static_idx == 1L, 1, 1 / ms_s)), lay$ps)
	} else .lame_static_panel_precision(Lth, lay$static_idx)
	# a static intercept is flat and the static coefficients beside it keep their marginal prior
	if (level_free && lay$ps && lay$static_idx[1L] == 1L) {
		Lstat[seq_len(lay$ps), seq_len(lay$ps)] <- .lame_prior_flat_first(Lstat[seq_len(lay$ps), seq_len(lay$ps), drop = FALSE])
	}
	if (lay$any) {
		# initial-state variance per unit of the covariate: the response variance
		# over the mean square of the column, unless prior$beta0_var is given
		v0 <- if (is.null(prior$beta0_var)) .lame_beta0_var_default(
			prep$Yarr,
			if (nrm) "normal" else "binary"
		) else prior$beta0_var
		lay$v0 <- if (is.null(prior$beta0_var)) v0 / ifelse(
			ms[lay$dyn_idx] > 0,
			ms[lay$dyn_idx],
			1
		) else rep(v0, length(lay$dyn_idx))
		# innovation multiplier: one over the mean square of the column
		lay$lam <- 1 / ifelse(ms[lay$dyn_idx] > 0, ms[lay$dyn_idx], 1)
		# prior variance of the long-run mean of an ar1 path (the level of an rw2 path), the sampler's static
		# coefficient prior: unipartite, the marginal of the panel prior Lth on its column; bipartite, n^2
		# over the mean square of the column (n^2 for the intercept), in the unit of the response
		lay$vmu <- if (!identical(coef_prior, "mcmc")) rep(Inf, length(lay$dyn_idx))
		else if (bip) prep$nr^2 * gscale * ifelse(lay$dyn_idx == 1L, 1, lay$lam)
		else .lame_static_panel_var(Lth, lay$dyn_idx)
		# a moving intercept: its first state and its long-run mean (ar1) or level (rw2) are flat
		if (level_free && 1L %in% lay$dyn_idx) {
			i0 <- match(1L, lay$dyn_idx)
			lay$v0[i0] <- Inf
			lay$vmu[i0] <- Inf
		}
	}
	if (level_free) Lth <- .lame_prior_flat_first(Lth)
	list(lay = lay, unit_var = unit_var, Lth = Lth, Lstat = Lstat)
}

# hyperparameters of the moving-coefficient innovations and persistences
.lde_beta_hyper <- function(prep, prior, unit_var, pln, nrm) {
	shape_b <- if (is.null(prior$sigma_beta_shape)) 2 else prior$sigma_beta_shape
	# the sampler's default innovation scale (.lame_sigma_beta_prior_scale())
	scale_b <- if (!is.null(prior$sigma_beta_scale)) prior$sigma_beta_scale else if (pln) {
		.lame_sigma_beta_prior_scale(prep$Yarr, "poisson", shape_b)
	} else if (nrm) {
		.lame_sigma_beta_prior_scale(prep$Yarr, "normal", shape_b)
	} else max((shape_b - 1) * 0.04, 1e-8)
	list(
		rho_mean = if (is.null(prior$rho_beta_mean)) 0.8 else prior$rho_beta_mean,
		rho_sd = if (is.null(prior$rho_beta_sd)) 0.15 else prior$rho_beta_sd,
		shape = shape_b,
		scale = scale_b,
		rho_lo = if (is.null(prior$rho_beta_lower)) 0 else prior$rho_beta_lower,
		rho_hi = if (is.null(prior$rho_beta_upper)) 0.999 else prior$rho_beta_upper,
		init_s2 = (if (is.null(prior$sigma_beta_init)) 0.25 * sqrt(unit_var) else prior$sigma_beta_init)^2,
		vunit = .lde_vunit(prep, nrm)
	)
}

# the level covariance with disabled margins at a point mass, as in the sampler
.lde_freeze_sab <- function(ctx, sab) {
	for (k in 1:2) if (ctx$fzm[k]) {
		sab[k, ] <- 0; sab[, k] <- 0; sab[k, k] <- 1e-8 * ctx$prior$vunit
	}
	sab
}

# initial state: pooled intercept, no effects, hyperparameters at prior means
.lde_init <- function(ctx) {
	ybar <- mean(ctx$y[ctx$obs])
	ybar <- min(max(ybar, 1e-3), 1 - 1e-3)
	theta <- numeric(ctx$mth)
	b0 <- if (isTRUE(ctx$pln)) .lde_pln_start_intercept(ctx) else if (isTRUE(ctx$nrm)) .lde_nrm_start_intercept(ctx)
	else if (identical(ctx$link, "probit")) stats::qnorm(ybar) else stats::qlogis(ybar)
	lay <- ctx$beta
	if (!lay$any) {
		theta[1L] <- b0
	} else {
		# the intercept is the first design column: static or moving
		if (1L %in% lay$static_idx) theta[match(1L, lay$static_idx)] <- b0
		else {
			i0 <- match(1L, lay$dyn_idx)
			theta[lay$pos_all(i0)] <- b0
			if (isTRUE(lay$ar1[i0])) theta[lay$mupos[i0]] <- b0
		}
	}
	pr <- ctx$prior
	sab <- .lde_freeze_sab(ctx, if (!identical(ctx$kind, "directed")) diag(diag(pr$Sab0), 2L) else pr$Sab0)
	hyp <- list(sab = sab, s2 = pr$scale, rho = pr$rho_mean)
	# static additive effects: deviation paths held at a negligible scale (sd 0.01)
	# so one layout serves both
	if (isTRUE(ctx$static_ab)) hyp <- list(sab = sab, s2 = ctx$static_s2, rho = 0)
	# the dyadic correlation starts at zero
	if (isTRUE(ctx$dcor)) hyp$rho_d <- 0
	# noise variance starts: the static count estimator's, or half var(y) for normal
	if (isTRUE(ctx$pln)) hyp$ve <- .ae_pln_ve_start
	if (isTRUE(ctx$nrm)) hyp$ve <- .lde_nrm_start_ve(ctx)
	if (lay$any) {
		bp <- ctx$betaprior
		hyp$beta <- list(
			rho = ifelse(lay$kind_g %in% c("rw1", "rw2"), 1, bp$rho_mean),
			s2 = rep(bp$scale / max(bp$shape - 1, 1), lay$ng)
		)
		# pooled hyperparameters start where the sampler starts them
		if (ctx$pool$sigma) hyp$beta$share <- bp$scale
		if (ctx$pool$rho) { hyp$beta$mu <- 0; hyp$beta$tau2 <- 1 }
	}
	list(
		theta = theta,
		x = matrix(0, ctx$q, ctx$Tt),
		lev = numeric(ctx$q),
		O = NULL,
		U = NULL,
		V = NULL,
		hyp = hyp
	)
}

# the information of the static factors (for the marginal covariance)

# index of the (actor, column) entries of the stacked position vector
# (vec(U), vec(V)), column-major within each factor
.lde_widx <- function(ctx) {
	na <- ctx$na; nb <- ctx$nb; R <- ctx$R
	list(
		u = lapply(seq_len(R), function(r) (r - 1L) * na + seq_len(na)),
		v = lapply(seq_len(R), function(r) na * R + (r - 1L) * nb + seq_len(nb))
	)
}

# Gauss-Newton information blocks of one period's static factors in the directed
# layout: with the additive paths (Kxw) and among themselves (Kww); used by
# .lde_fac_joint()
.lde_wblocks_dir <- function(ctx, Wt, Ut, Vt) {
	na <- ctx$na; nb <- ctx$nb; R <- ctx$R; q <- na + nb
	qw <- (na + nb) * R
	ix <- .lde_widx(ctx)
	Kxw <- matrix(0, q, qw)
	Kww <- matrix(0, qw, qw)
	ia <- seq_len(na); ib <- na + seq_len(nb)
	for (r in seq_len(R)) {
		iu <- ix$u[[r]]; iv <- ix$v[[r]]
		# (a_i, u_i r), (a_i, v_j r), (b_j, u_i r), (b_j, v_j r)
		Kxw[cbind(ia, iu)] <- as.vector(Wt %*% Vt[, r])
		Kxw[ia, iv] <- Wt * Ut[, r]
		Kxw[ib, iu] <- t(Wt * rep(Vt[, r], each = na))
		Kxw[cbind(ib, iv)] <- as.vector(crossprod(Wt, Ut[, r]))
		for (s in seq_len(R)) {
			ius <- ix$u[[s]]; ivs <- ix$v[[s]]
			Kww[cbind(iu, ius)] <- as.vector(Wt %*% (Vt[, r] * Vt[, s]))
			Kww[cbind(iv, ivs)] <- as.vector(crossprod(Wt, Ut[, r] * Ut[, s]))
			# (u_i r, v_j s) = w_ij v_j r u_i s
			blk <- Wt * outer(Ut[, s], Vt[, r])
			Kww[iu, ivs] <- blk
			Kww[ivs, iu] <- t(blk)
		}
	}
	list(Kxw = Kxw, Kww = Kww)
}

# map from the free positions F of a symmetric network to (U, V) = (F, F S),
# S the fixed diagonal sign pattern
.lde_tie <- function(ctx) {
	rbind(diag(ctx$na * ctx$R), kronecker(diag(ctx$sgn, ctx$R), diag(ctx$na)))
}

# (M V, M' U) as one stacked position vector
.lde_wsum <- function(ctx, M, Ut, Vt) {
	v <- c(as.vector(M %*% Vt), as.vector(crossprod(M, Ut)))
	if (ctx$sym) v <- ctx$nu * as.vector(crossprod(.lde_tie(ctx), v))
	v
}

.lde_eta <- function(ctx, st) {
	na <- ctx$na; nb <- ctx$nb; Tt <- ctx$Tt
	out <- array(0, dim = c(na, nb, Tt))
	a <- st$x[seq_len(na), , drop = FALSE]
	b <- if (ctx$sym) a else st$x[na + seq_len(nb), , drop = FALSE]
	for (t in seq_len(Tt)) {
		out[, , t] <- matrix(ctx$Xc[[t]] %*% st$theta[ctx$thidx[[t]]], na, nb) +
			outer(a[, t], b[, t], "+")
	}
	if (!is.null(st$O)) out <- out + st$O
	out
}

# the penalised normal equations

# likelihood information of the stacked paths of one period
.lde_kblock <- function(Wt, ctx, Ct = NULL) {
	na <- ctx$na; nb <- ctx$nb
	rs <- rowSums(Wt); cs <- colSums(Wt)
	if (ctx$sym) {
		K <- ctx$nu * (Wt + t(Wt))
		K[cbind(seq_len(na), seq_len(na))] <- K[cbind(seq_len(na), seq_len(na))] +
			ctx$nu * (rs + cs)
		return(K)
	}
	K <- matrix(0, ctx$q, ctx$q)
	ia <- seq_len(na); ib <- na + seq_len(nb)
	K[ia, ib] <- Wt
	K[ib, ia] <- t(Wt)
	K[cbind(ia, ia)] <- rs
	K[cbind(ib, ib)] <- cs
	if (!is.null(Ct)) {
		# cross information of the two cells of a dyad under the dyadic correlation
		K[ia, ia] <- K[ia, ia] + Ct
		K[ib, ib] <- K[ib, ib] + Ct
		d <- rowSums(Ct)
		K[cbind(ia, ib)] <- K[cbind(ia, ib)] + d
		K[cbind(ib, ia)] <- K[cbind(ib, ia)] + d
	}
	K
}

# row and column sums of a cell matrix, in the stacked effect order
.lde_stack_sums <- function(M, ctx) {
	if (ctx$sym) return(ctx$nu * (rowSums(M) + colSums(M)))
	c(rowSums(M), colSums(M))
}

# information blocks, right-hand side and score pieces at the IRLS weights `wk`;
# the multiplicative term enters in Gauss-Newton form, so the working response
# is z + O0 with O0 the term at the iterate
.lde_system <- function(ctx, st, wk) {
	Tt <- ctx$Tt; q <- ctx$q; p <- ctx$pall; m <- ctx$mth; nu <- ctx$nu
	na <- ctx$na; nb <- ctx$nb
	s <- 1 / st$hyp$s2; rho <- st$hyp$rho
	ar <- .lde_ar_coefs(rho, Tt)
	iq <- seq_len(q)
	ip <- q + seq_len(m)
	r_b <- q + m
	K <- vector("list", Tt); G <- vector("list", Tt)
	A <- vector("list", Tt); C <- vector("list", Tt)
	cdiag <- vector("list", Tt)
	rs <- vector("list", Tt)
	rx <- matrix(0, q, Tt)
	Hth <- matrix(0, m, m)
	rth <- numeric(m)
	# dyadic correlation: pair cross weights enter the information and the
	# right-hand side, with the partner's predictor (lame_dynamic_als_eb_pair.R)
	cw <- wk$cw
	eta_a <- if (!is.null(cw)) .lde_eta(ctx, st)
	for (t in seq_len(Tt)) {
		Wt <- wk$w[, , t]
		Ct <- if (is.null(cw)) NULL else cw[, , t]
		K[[t]] <- .lde_kblock(Wt, ctx, Ct)
		Xt <- ctx$Xc[[t]]
		wv <- as.vector(Wt)
		XW <- Xt * wv
		idx <- ctx$thidx[[t]]
		Hth[idx, idx] <- Hth[idx, idx] + nu * crossprod(Xt, XW)
		Gt <- matrix(0, m, q)
		for (k in seq_len(p)) Gt[idx[k], ] <- .lde_stack_sums(matrix(XW[, k], na, nb), ctx)
		if (!is.null(Ct)) {
			# pair cross terms between the coefficients and the partner's effects
			Mk <- lapply(seq_len(p), function(k) matrix(Xt[, k], na, nb) * Ct)
			for (k in seq_len(p)) Gt[idx[k], ] <- Gt[idx[k], ] + c(colSums(Mk[[k]]), rowSums(Mk[[k]]))
			Hx <- matrix(0, p, p)
			for (k in seq_len(p)) for (l in seq_len(p)) Hx[k, l] <- sum(Mk[[k]] * t(matrix(Xt[, l], na, nb)))
			Hth[idx, idx] <- Hth[idx, idx] + nu * Hx
		}
		G[[t]] <- Gt
		Ot <- if (is.null(st$O)) 0 else st$O[, , t]
		res <- Wt * (wk$z[, , t] + Ot)
		if (!is.null(Ct)) res <- res + Ct * t(eta_a[, , t])
		rx[, t] <- .lde_stack_sums(res, ctx)
		rth[idx] <- rth[idx] + nu * as.vector(crossprod(Xt, as.vector(res)))
		At <- K[[t]]
		At[cbind(iq, iq)] <- At[cbind(iq, iq)] + s * ctx$pm * ar$c[t]
		# the path-level coupling of C_t is diagonal
		cdiag[[t]] <- rep_len(-s * ctx$pm * ar$f[t], q)
		A[[t]] <- At
		Ct <- matrix(0, q, q + m)
		Ct[cbind(iq, iq)] <- cdiag[[t]]
		Ct[, ip] <- t(Gt)
		C[[t]] <- Ct
		rs[[t]] <- rx[, t]
	}
	Pth <- .lde_theta_prior(ctx, st$hyp)
	Hth <- Hth + Pth
	Lam <- .lde_level_precision(st$hyp$sab, ctx$kind, na, nb)
	Hzz <- matrix(0, r_b, r_b)
	Hzz[iq, iq] <- Lam
	Hzz[cbind(iq, iq)] <- Hzz[cbind(iq, iq)] + s * ctx$pm * ar$g
	Hzz[ip, ip] <- Hth
	b <- s * rho * ctx$pm
	list(
		K = K,
		G = G,
		Hth = Hth,
		Pth = Pth,
		rx = rx,
		rth = rth,
		A = A,
		C = C,
		rs = rs,
		b = b,
		Hzz = Hzz,
		Lam = Lam,
		s = s,
		rho = rho,
		cdiag = cdiag,
		ip = ip,
		iq = iq
	)
}

# h' v of the cells of period t, with v the variances of their predictors: a pair's
# information is a 2 x 2 matrix, so h' v becomes
#   T_m = I11,m v1 + I22,m v2 + 2 I12,m cv,   m = 1, 2 (the cell and its partner),
# with cv the covariance of the two predictors (`cv`, one per pair of wk$pair;
# lame_dynamic_als_eb_pair.R); a Gaussian pair has constant information and needs none
.lde_cell_hv <- function(wk, t, v, cv) {
	Th <- wk$hprime[, , t] * v
	pr <- wk$pair
	if (is.null(pr) || is.null(pr$I11a)) return(Th)
	ip <- which(pr$t == t)
	if (!length(ip)) return(Th)
	i <- pr$i[ip]; j <- pr$j[ip]
	v1 <- v[cbind(i, j)]
	v2 <- v[cbind(j, i)]
	cv <- cv[ip]
	Th[cbind(i, j)] <- pr$I11a[ip] * v1 + pr$I22a[ip] * v2 + 2 * pr$I12a[ip] * cv
	Th[cbind(j, i)] <- pr$I11b[ip] * v1 + pr$I22b[ip] * v2 + 2 * pr$I12b[ip] * cv
	Th
}

# Laplace-marginal correction of the coefficient equations: the derivative of
# 0.5 log|K + Lam| through the cell predictor and the mode of the paths. per cell
#     kappa = 0.5 (h' v - h (u_i + u_j)),
# v the posterior variance of the cell's additive predictor, h the weight, h' its
# derivative and u = (K + Lam)^-1 E'(h' v). `facc` factorises the additive system
# (paths first, levels leading the border); `cond` holds the conditional
# covariance blocks of the paths
.lde_laplace <- function(ctx, facc, cond, wk) {
	Tt <- ctx$Tt; na <- ctx$na; nb <- ctx$nb
	vq <- vector("list", Tt)
	vcell <- array(0, dim = c(na, nb, Tt))
	vdiag <- vector("list", Tt)
	# dyadic correlation: the covariance of the predictors of a pair's two cells (.lde_cell_hv())
	pr <- wk$pair
	Tcell <- array(0, dim = c(na, nb, Tt))
	cvpair <- if (!is.null(pr)) numeric(length(pr$one))
	for (t in seq_len(Tt)) {
		C <- cond[[t]]
		dg <- diag(C)
		vdiag[[t]] <- dg
		if (ctx$sym) {
			v <- outer(dg, dg, "+") + 2 * C
		} else {
			ia <- seq_len(na); ib <- na + seq_len(nb)
			v <- outer(dg[ia], dg[ib], "+") + 2 * C[ia, ib, drop = FALSE]
		}
		vcell[, , t] <- v
		if (!is.null(pr) && (!is.null(pr$I11a) || isTRUE(ctx$nrm))) {
			ip <- which(pr$t == t)
			if (length(ip)) {
				i <- pr$i[ip]; j <- pr$j[ip]
				cvpair[ip] <- C[cbind(i, j)] + C[cbind(i, na + i)] + C[cbind(na + j, j)] + C[cbind(na + j, na + i)]
			}
		}
		Th <- .lde_cell_hv(wk, t, v, cvpair)
		Tcell[, , t] <- Th
		vq[[t]] <- .lde_stack_sums(Th, ctx)
	}
	us <- .lde_solve_cond(facc, vq)$s
	kappa <- array(0, dim = c(na, nb, Tt))
	ucell <- array(0, dim = c(na, nb, Tt))
	for (t in seq_len(Tt)) {
		ua <- us[[t]][seq_len(na)]
		ub <- if (ctx$sym) ua else us[[t]][na + seq_len(nb)]
		uc <- outer(ua, ub, "+")
		ucell[, , t] <- uc
		kt <- 0.5 * (Tcell[, , t] - wk$w[, , t] * uc)
		if (!is.null(wk$cw)) kt <- kt - 0.5 * wk$cw[, , t] * t(uc)
		kappa[, , t] <- kt
	}
	kappa[!ctx$obs] <- 0
	# Laplace-marginal score of the dyadic correlation and its curvature `rc`
	# (lame_dynamic_als_eb_pair.R)
	rho_score <- NULL
	if (!is.null(pr) && !is.null(pr$s0)) {
		Tr <- sum(pr$I11r * vcell[pr$one] + pr$I22r * vcell[pr$two] + 2 * pr$I12r * cvpair)
		shift <- sum(ucell[pr$one] * pr$psi1r) + sum(ucell[pr$two] * pr$psi2r)
		rho_score <- list(rs = sum(pr$s0) - 0.5 * Tr - 0.5 * shift, rc = sum(pr$rc0))
	}
	# derivative of the correction in the cell predictor: the loop gain of the
	# fixed-point map
	kprime <- array(0, dim = c(na, nb, Tt))
	for (t in seq_len(Tt)) {
		ua <- us[[t]][seq_len(na)]
		ub <- if (ctx$sym) ua else us[[t]][na + seq_len(nb)]
		kprime[, , t] <- 0.5 * (wk$hpp[, , t] * vcell[, , t] - wk$hprime[, , t] * outer(ua, ub, "+"))
	}
	kprime[!ctx$obs] <- 0
	corr <- numeric(ctx$mth)
	for (t in seq_len(Tt)) {
		idx <- ctx$thidx[[t]]
		corr[idx] <- corr[idx] + ctx$nu * as.vector(crossprod(ctx$Xc[[t]], as.vector(kappa[, , t])))
	}
	list(
		kappa = kappa,
		kprime = kprime,
		corr = corr,
		vcell = vcell,
		vdiag = vdiag,
		cvpair = cvpair,
		Tcell = Tcell,
		ucell = ucell,
		rho_score = rho_score
	)
}

# the hyperparameter EM updates

# expected sums of squares and lag-one products of paths with means d, variances
# Vd (both nser x Tt) and lag-one covariances Cd (nser x Tt-1)
.lde_ar_stats_core <- function(d, Vd, Cd, w = NULL) {
	nser <- nrow(d); Tt <- ncol(d)
	E1 <- d^2 + Vd
	E2 <- d[, -1L, drop = FALSE] * d[, -Tt, drop = FALSE] + Cd
	# scale-mixture weights multiply the transition sums, not the first period
	wt <- if (is.null(w)) 1 else w[, -1L, drop = FALSE]
	list(
		S1 = sum(E1[, 1L]),
		Sn = sum(wt * E1[, -1L, drop = FALSE]),
		Sl = sum(wt * E1[, -Tt, drop = FALSE]),
		Sc = sum(wt * E2),
		nser = nser,
		Tt = Tt
	)
}

# sufficient statistics of the deviations d = x - l of the additive paths from
# their marginal posterior moments
.lde_ar_stats <- function(x, lev, post, free = seq_len(nrow(x))) {
	m <- .lde_ar_moments(x, lev, post, free)
	.lde_ar_stats_core(m$d, m$V, m$C)
}

# posterior means, variances and lag-one covariances of the deviations d = x - l of the additive paths
# (series in rows, free series only)
.lde_ar_moments <- function(x, lev, post, free = seq_len(nrow(x))) {
	q <- nrow(x); Tt <- ncol(x)
	d <- x - lev
	vl <- diag(post$cov_zz)[seq_len(q)]
	Vd <- post$var_s[seq_len(q), , drop = FALSE] + vl - 2 * post$cov_xl
	Cd <- post$cov_lag[seq_len(q), , drop = FALSE] - post$cov_xl[, -1L, drop = FALSE] -
		post$cov_xl[, -Tt, drop = FALSE] + vl
	list(d = d[free, , drop = FALSE], V = Vd[free, , drop = FALSE], C = Cd[free, , drop = FALSE])
}

# EM update of (sigma^2, rho): the pair that maximises the expected objective of the route (.lde_objective,
# whose penalty on sigma^2 is (shape - 1) log sigma^2 + scale / sigma^2). sigma^2 at a persistence is
# (A(rho) / 2 + scale) / (cnt / 2 + shape - 1), and rho maximises the objective profiled over it. (the profile
# was weighted with cnt / 2 + shape + 1, which is not the weight of that sigma^2: the persistence then moved
# with every state the data do not inform, such as a period without observed cells)
.lde_update_ar <- function(S, pr) {
	cnt <- S$nser * S$Tt
	A <- function(rho) (1 - rho^2) * S$S1 + S$Sn - 2 * rho * S$Sc + rho^2 * S$Sl
	nstar <- cnt / 2 + pr$shape - 1
	prof <- function(rho) {
		a <- A(rho)
		if (!is.finite(a) || a < 0) return(-Inf)
		-nstar * log(a / 2 + pr$scale) + 0.5 * S$nser * log(1 - rho^2) -
			(rho - pr$rho_mean)^2 / (2 * pr$rho_sd^2)
	}
	grid <- seq(pr$rho_lo, pr$rho_hi, length.out = 81L)
	pv <- vapply(grid, prof, numeric(1))
	k <- which.max(pv)
	lo <- grid[max(k - 1L, 1L)]; hi <- grid[min(k + 1L, length(grid))]
	opt <- stats::optimize(prof, c(lo, hi), maximum = TRUE, tol = 1e-10)
	rho <- opt$maximum
	s2 <- (A(rho) / 2 + pr$scale) / (cnt / 2 + pr$shape - 1)
	list(rho = rho, s2 = max(s2, 1e-10 * pr$vunit))
}

# EM update of the level covariance (inverse-Wishart or inverse-gamma posterior
# mean from the levels' second moments)
.lde_update_sab <- function(ctx, lev, post) {
	na <- ctx$na; nb <- ctx$nb; pr <- ctx$prior
	cl <- post$cov_zz[seq_len(ctx$q), seq_len(ctx$q), drop = FALSE]
	ia <- seq_len(na)
	if (ctx$sym) {
		va <- (pr$eta0 * pr$Sab0[1L, 1L] + sum(lev[ia]^2 + diag(cl)[ia])) /
			(na + pr$eta0 + pr$shift)
		return(.lde_freeze_sab(ctx, diag(max(va, 1e-8 * pr$vunit), 2L)))
	}
	ib <- na + seq_len(nb)
	if (ctx$kind == "bipartite") {
		va <- (pr$eta0 * pr$Sab0[1L, 1L] + sum(lev[ia]^2 + diag(cl)[ia])) / (na + pr$eta0 + pr$shift)
		vb <- (pr$eta0 * pr$Sab0[2L, 2L] + sum(lev[ib]^2 + diag(cl)[ib])) / (nb + pr$eta0 + pr$shift)
		return(.lde_freeze_sab(ctx, diag(c(max(va, 1e-8 * pr$vunit), max(vb, 1e-8 * pr$vunit)))))
	}
	cab <- cl[cbind(ia, ib)]
	S2 <- matrix(
		c(
			sum(lev[ia]^2 + diag(cl)[ia]),
			sum(lev[ia] * lev[ib] + cab),
			sum(lev[ia] * lev[ib] + cab),
			sum(lev[ib]^2 + diag(cl)[ib])
		),
		2L,
		2L
	)
	.lde_freeze_sab(ctx, .fast_sab_image(S2, na, pr$eta0, pr$Sab0, pr$shift, 1e-8 * pr$vunit))
}

# EM image of all hyperparameters of state `st` under posterior moments `post`
.lde_em <- function(ctx, st, post) {
	free <- which(!ctx$fz)
	ar <- if (isTRUE(ctx$static_ab) || !length(free)) list(s2 = st$hyp$s2, rho = st$hyp$rho) else
		.lde_update_ar(.lde_ar_stats(st$x, st$lev, post, free), ctx$prior)
	out <- list(sab = .lde_update_sab(ctx, st$lev, post), s2 = ar$s2, rho = ar$rho)
	# the count noise variance takes its EM image in the Laplace stage
	# (.lde_pln_ee_sum()); carry the incoming value
	if (!is.null(st$hyp$ve)) out$ve <- st$hyp$ve
	if (ctx$beta$any) out$beta <- .lde_update_beta_hyper(ctx, st, post)
	# the dyadic correlation takes a scoring step elsewhere (.lde_pair_rho_step())
	if (!is.null(st$hyp$rho_d)) out$rho_d <- st$hyp$rho_d
	out
}

# EM update of the innovation scale and persistence of the moving coefficients,
# one pair per block, from their states' second moments (scale only for random
# walks). with dynamic_beta_pool, as in the sampler: "sigma" shares a gamma
# distributed inverse-gamma scale; "rho" puts a normal law on the logit of the
# scaled persistences (mu ~ N(0, 10^2), tau^2 ~ IG(2, 0.5))
.lde_update_beta_hyper <- function(ctx, st, post) {
	lay <- ctx$beta; bp <- ctx$betaprior; Tt <- ctx$Tt
	q <- ctx$q
	h <- st$hyp$beta
	rho <- h$rho; s2 <- h$s2
	pool_s <- isTRUE(ctx$pool$sigma); pool_r <- isTRUE(ctx$pool$rho)
	share <- if (pool_s) h$share else bp$scale
	kind <- lay$kind
	K2 <- if (identical(kind, "rw2")) .lame_beta_change_precision("rw2", Tt)
	logit <- function(r) stats::qlogis((r - bp$rho_lo) / (bp$rho_hi - bp$rho_lo))
	Ag <- numeric(lay$ng); cg <- numeric(lay$ng)
	for (g in seq_len(lay$ng)) {
		members <- which(lay$grp == g)
		A0 <- 0; A1 <- 0; A2 <- 0; Aq <- 0; E0 <- 0
		n_stat <- 0L
		for (i in members) {
			pos <- lay$pos_all(i)
			m <- st$theta[pos]
			Cv <- post$cov_zz[q + pos, q + pos, drop = FALSE]
			w <- 1 / lay$lam[i]
			if (isTRUE(lay$ar1[i])) {
				# moments of the deviations from the long-run mean; the first state is stationary
				mp <- lay$mupos[i]
				cm <- post$cov_zz[q + pos, q + mp]
				m <- m - st$theta[mp]
				Cv <- Cv - outer(cm, rep(1, length(pos))) - outer(rep(1, length(pos)), cm) + post$cov_zz[q + mp, q + mp]
				E0 <- E0 + w * (m[1L]^2 + Cv[1L, 1L])
				n_stat <- n_stat + 1L
			}
			if (!is.null(K2)) {
				# expected second-difference quadratic form (with the sampler's ridge)
				Aq <- Aq + w * (sum(m * (K2 %*% m)) + sum(K2 * Cv))
			} else {
				E2 <- m^2 + diag(Cv)
				lagc <- m[-1L] * m[-(Tt + 1L)] + Cv[cbind(2:(Tt + 1L), 1:Tt)]
				A0 <- A0 + w * sum(E2[-1L]) # sum_t E b_t^2, t = 1..Tt
				A1 <- A1 + w * sum(lagc) # sum_t E b_t b_{t-1}
				A2 <- A2 + w * sum(E2[-(Tt + 1L)]) # sum_t E b_{t-1}^2
			}
		}
		# an rw2 path informs its scale through Tt - 1 changes
		cnt <- length(members) * (if (!is.null(K2)) Tt - 1L else Tt) + n_stat
		A <- if (!is.null(K2)) function(r) Aq else function(r) A0 - 2 * r * A1 + r^2 * A2 + (1 - r^2) * E0
		if (lay$kind_g[g] %in% c("rw1", "rw2")) {
			r_new <- 1
		} else {
			# the weight of the scale this update reports (.lde_update_ar)
			nstar <- cnt / 2 + bp$shape - 1
			prof <- function(r) {
				a <- A(r)
				if (!is.finite(a) || a < 0) return(-Inf)
				prior_term <- if (pool_r) {
					-(logit(r) - h$mu)^2 / (2 * h$tau2)
				} else -(r - bp$rho_mean)^2 / (2 * bp$rho_sd^2)
				v <- -nstar * log(a / 2 + share) + prior_term + n_stat / 2 * log1p(-r^2)
				if (is.finite(v)) v else -Inf
			}
			grid <- seq(bp$rho_lo, bp$rho_hi, length.out = 81L)
			k <- which.max(vapply(grid, prof, numeric(1)))
			lo <- grid[max(k - 1L, 1L)]; hi <- grid[min(k + 1L, length(grid))]
			r_new <- stats::optimize(prof, c(lo, hi), maximum = TRUE, tol = 1e-10)$maximum
		}
		rho[g] <- r_new
		s2[g] <- max((A(r_new) / 2 + share) / (cnt / 2 + bp$shape - 1), 1e-10 * bp$vunit)
		Ag[g] <- A(r_new); cg[g] <- cnt
	}
	out <- list(rho = rho, s2 = s2)
	# the shared scale that maximises the objective at the scales of this update (.lde_objective)
	if (pool_s) {
		out$share <- (bp$shape + lay$ng * bp$shape) / (bp$scale + sum(1 / s2))
	}
	if (pool_r) {
		# pool the persistences of the ar1 groups
		ar1g <- lay$kind_g == "ar1"
		th <- logit(rho[ar1g])
		prec <- 1 / 100 + sum(ar1g) / h$tau2
		out$mu <- (sum(th) / h$tau2) / prec
		out$tau2 <- (0.5 + sum((th - out$mu)^2) / 2) / (2 + sum(ar1g) / 2 - 1)
	}
	out
}

# largest relative move between two hyperparameter sets
.lde_hyper_gap <- function(ctx, h0, h1) {
	nd <- if (ctx$sym) 1L else 2L
	g <- max(
		abs(log(diag(h1$sab) / diag(h0$sab))[seq_len(nd)]),
		abs(log(h1$s2 / h0$s2)),
		abs(h1$rho - h0$rho)
	)
	if (identical(ctx$kind, "directed")) {
		g <- max(g, abs(h1$sab[1L, 2L] - h0$sab[1L, 2L]) / sqrt(prod(diag(h0$sab))))
	}
	if (!is.null(h0$ve) && !is.null(h1$ve)) g <- max(g, abs(log(h1$ve / h0$ve)))
	if (!is.null(h0$beta)) {
		g <- max(g, abs(log(h1$beta$s2 / h0$beta$s2)), abs(h1$beta$rho - h0$beta$rho))
		if (!is.null(h0$beta$share)) g <- max(g, abs(log(h1$beta$share / h0$beta$share)))
		if (!is.null(h0$beta$mu)) g <- max(g, abs(h1$beta$mu - h0$beta$mu), abs(log(h1$beta$tau2 / h0$beta$tau2)))
	}
	g
}

# one evaluation of a state

# penalised objective of a state on the deviance scale, Laplace-marginal in the
# paths and levels, with the hyperprior terms whose stationary points are the EM
# updates
.lde_objective <- function(ctx, st, wk, facc) {
	hyp <- st$hyp; pr <- ctx$prior; Tt <- ctx$Tt; q <- ctx$q
	s <- 1 / hyp$s2
	d <- st$x - st$lev
	Qd <- .lde_q_times(t(d), hyp$rho)
	pen_dev <- s * sum(t(Qd) * d)
	Lam <- .lde_level_precision(hyp$sab, ctx$kind, ctx$na, ctx$nb)
	pen_lev <- sum(st$lev * (Lam %*% st$lev))
	Pth <- .lde_theta_prior(ctx, hyp)
	pen_th <- sum(st$theta * (Pth %*% st$theta))
	if (ctx$beta$any) {
		bp <- ctx$betaprior; lay <- ctx$beta; hb <- hyp$beta
		for (i in seq_len(lay$pd)) {
			g <- lay$grp[i]
			# a flat prior (an infinite variance) adds no term
			log_fin <- function(v) if (is.finite(v)) log(v) else 0
			v0_term <- if (identical(lay$kind, "rw2")) 0 else log_fin(lay$v0[i])
			pen_th <- pen_th + if (identical(lay$kind, "rw2")) {
				# the change since the first period and the level prior
				(Tt - 1) * log(hb$s2[g] * lay$lam[i]) + log_fin(lay$vmu[i])
			} else if (isTRUE(lay$ar1[i])) {
				# stationary first state and the prior of the long-run mean
				(Tt + 1) * log(hb$s2[g] * lay$lam[i]) - log(1 - hb$rho[g]^2) + log_fin(lay$vmu[i])
			} else Tt * log(hb$s2[g] * lay$lam[i]) + v0_term
		}
		share <- if (ctx$pool$sigma) hb$share else bp$scale
		ar1g <- lay$kind_g == "ar1"
		rho_term <- if (!identical(lay$kind, "ar1")) 0 else if (ctx$pool$rho) {
			rho_unit <- (pmin(hb$rho, bp$rho_hi - 1e-12) - bp$rho_lo) / (bp$rho_hi - bp$rho_lo)
			ifelse(ar1g, (stats::qlogis(rho_unit) - hb$mu)^2 / hb$tau2, 0)
		} else ifelse(ar1g, (hb$rho - bp$rho_mean)^2 / bp$rho_sd^2, 0)
		pen_th <- pen_th + sum(2 * (bp$shape - 1) * log(hb$s2) + 2 * share / hb$s2 + rho_term)
		# hyperprior of the pooled hyperparameters
		if (ctx$pool$sigma) {
			pen_th <- pen_th + 2 * bp$scale * hb$share - 2 * (bp$shape + lay$ng * bp$shape) * log(hb$share)
		}
		if (ctx$pool$rho) {
			pen_th <- pen_th + hb$mu^2 / 100 + sum(lay$kind_g == "ar1") * log(hb$tau2) +
				2 * (2 - 1) * log(hb$tau2) + 2 * 0.5 / hb$tau2
		}
	}
	nser <- sum(!ctx$fz)
	logdet_prior <- nser * (Tt * log(hyp$s2) - log(1 - hyp$rho^2))
	sab <- hyp$sab
	fm <- !ctx$fzm
	logdet_lev <- if (ctx$sym) {
		if (fm[1L]) ctx$na * log(sab[1L, 1L]) else 0
	} else if (ctx$kind == "bipartite" || !all(fm)) {
		(if (fm[1L]) ctx$na * log(sab[1L, 1L]) else 0) + (if (fm[2L]) ctx$nb * log(sab[2L, 2L]) else 0)
	} else ctx$na * log(det(sab))
	hyper_sab <- if (ctx$sym) {
		if (fm[1L]) (pr$eta0 + pr$shift) * log(sab[1L, 1L]) + pr$eta0 * pr$Sab0[1L, 1L] / sab[1L, 1L] else 0
	} else if (ctx$kind == "bipartite" || !all(fm)) {
		k <- which(fm)
		sum((pr$eta0 + pr$shift) * log(diag(sab)[k]) + pr$eta0 * diag(pr$Sab0)[k] / diag(sab)[k])
	} else {
		(pr$eta0 + pr$shift) * log(det(sab)) + pr$eta0 * sum(diag(pr$Sab0 %*% solve(sab)))
	}
	hyper_ar <- 2 * (pr$shape - 1) * log(hyp$s2) + 2 * pr$scale / hyp$s2 +
		(hyp$rho - pr$rho_mean)^2 / pr$rho_sd^2
	# a symmetric network counts each dyad once (nu), so its penalties and log
	# determinants are divided by nu
	if (isTRUE(ctx$static_ab)) {
		# the stiff deviation block contributes a constant: q Tt log(s)
		pen_dev <- 0; logdet_prior <- 0; hyper_ar <- 0
		ldx <- facc$logdet_xx + facc$logdet_l - q * Tt * log(s)
	} else {
		ldx <- facc$logdet_xx + facc$logdet_l
	}
	# the sampler's prior of the dyadic correlation (R/rho_prior.R)
	hyper_rho <- if (isTRUE(ctx$dcor)) -2 * .lame_rho_prior_log(hyp$rho_d, .ae_rho_prior_power()) else 0
	# the sampler's inverse-gamma prior of the count noise variance
	hyper_ve <- if (!is.null(hyp$ve)) .lde_pln_ve_hyper(ctx, hyp$ve) else 0
	wk$dev + (pen_th + pen_dev + pen_lev + logdet_prior + logdet_lev +
			ldx + hyper_sab + hyper_ar + hyper_rho + hyper_ve) / ctx$nu
}

# penalised deviance of a state without log determinants: what a step of the
# reweighting loop must not raise grossly
.lde_pdev <- function(ctx, st, hyp = st$hyp, dev = NULL) {
	if (is.null(dev)) {
		eta <- .lde_eta(ctx, st)
		dev <- .lde_dev_plain(ctx, eta, hyp)
	}
	st$hyp <- hyp
	s <- 1 / hyp$s2
	d <- st$x - st$lev
	Qd <- .lde_q_times(t(d), hyp$rho)
	Lam <- .lde_level_precision(hyp$sab, ctx$kind, ctx$na, ctx$nb)
	pen <- sum(st$lev * (Lam %*% st$lev)) + sum(st$theta * (.lde_theta_prior(ctx, hyp) %*% st$theta))
	if (!isTRUE(ctx$static_ab)) pen <- pen + s * sum(t(Qd) * d)
	dev + pen / ctx$nu
}

# stationarity certificate of a state: the scaled score of every block and the
# hyperparameter move under one EM step from the state
.lde_certificate <- function(ctx, st, wk, sysm, lap, em_self, tol) {
	Tt <- ctx$Tt; q <- ctx$q; nu <- ctx$nu
	hyp <- st$hyp; s <- sysm$s; rho <- hyp$rho
	ar <- .lde_ar_coefs(rho, Tt)
	g_th <- numeric(ctx$mth)
	for (t in seq_len(Tt)) {
		idx <- ctx$thidx[[t]]
		g_th[idx] <- g_th[idx] + nu * as.vector(crossprod(
			ctx$Xc[[t]],
			as.vector(wk$score[, , t] - lap$kappa[, , t])
		))
	}
	g_th <- g_th - as.vector(sysm$Pth %*% st$theta)
	i_th <- diag(sysm$Hth)
	d <- st$x - st$lev
	Qd <- t(.lde_q_times(t(d), rho))
	g_x <- matrix(0, q, Tt)
	i_x <- matrix(0, q, Tt)
	for (t in seq_len(Tt)) {
		g_x[, t] <- .lde_stack_sums(wk$score[, , t], ctx) - s * ctx$pm * Qd[, t]
		i_x[, t] <- diag(sysm$K[[t]]) + s * ctx$pm * ar$c[t]
	}
	g_l <- -as.vector(sysm$Lam %*% st$lev) + s * ctx$pm * rowSums(Qd)
	i_l <- diag(sysm$Lam) + s * ctx$pm * ar$g
	sc <- function(g, i) sqrt(2) * abs(g) / sqrt(pmax(i, .Machine$double.xmin))
	by_block <- c(
		theta = max(sc(g_th, i_th)),
		paths = max(sc(g_x, i_x)),
		levels = max(sc(g_l, i_l))
	)
	gap <- if (is.null(em_self)) 0 else .lde_hyper_gap(ctx, hyp, em_self)
	# the dyadic correlation is held to a tenth of the tolerance
	if (!is.null(em_self) && !is.null(hyp$rho_d)) gap <- max(
		gap,
		abs(em_self$rho_d - hyp$rho_d) * sqrt(tol) / (10 * tol)
	)
	thr <- sqrt(tol)
	mx <- max(by_block)
	list(
		pass = all(is.finite(c(by_block, gap))) && mx <= thr && gap <= thr,
		max_score = mx,
		scale_change = gap,
		by_block = by_block,
		threshold = thr,
		merit = max(mx, gap)
	)
}

# the candidate state from a solve of the corrected equations
.lde_candidate <- function(ctx, st, sol, em) {
	q <- ctx$q; p <- ctx$mth
	cst <- st
	cst$x <- do.call(cbind, lapply(sol$s, function(v) v[seq_len(q)]))
	cst$lev <- sol$z[seq_len(q)]
	cst$theta <- sol$z[q + seq_len(p)]
	if (!is.null(em)) cst$hyp <- em
	cst
}

# step factorisation with a modified border information: the positive part of
# kappa' added to the coefficient weights damps the feedback of the Laplace
# correction, which otherwise makes the map cycle; the fixed point and the
# posterior moments are unchanged
.lde_step_factor <- function(ctx, fac, lap) {
	Tt <- ctx$Tt; q <- ctx$q; m <- ctx$mth; nu <- ctx$nu
	r <- fac$r
	ip <- q + seq_len(m)
	dH <- matrix(0, r, r)
	for (t in seq_len(Tt)) {
		kp <- pmax(lap$kprime[, , t], 0)
		Xt <- ctx$Xc[[t]]
		idx <- ctx$thidx[[t]]
		dH[ip[idx], ip[idx]] <- dH[ip[idx], ip[idx]] + nu * crossprod(Xt, Xt * as.vector(kp))
	}
	Sz <- fac$Sz + dH
	fac$Sz <- Sz
	fac$Szi <- chol2inv(.lde_chol((Sz + t(Sz)) / 2, if (is.null(fac$unit)) 1 else fac$unit))
	# the stored factors belong to the unmodified block
	fac$chz <- NULL
	fac$chl <- NULL
	fac$dH <- dH
	fac
}

# the factorised system of an evaluation (q level rows)
.lde_factor_sys <- function(ctx, sysm, q) {
	.lde_factor(sysm$A, sysm$b, sysm$C, sysm$Hzz, q, q, sysm$cdiag, unit = .lde_cunit(ctx))
}

# a candidate state of a count or normal panel carries the predictor variances it was formed at
.lde_cand_noise <- function(ctx, cst, lap, dshift) {
	if (isTRUE(ctx$vehyp)) { cst$vcell <- lap$vcell; cst$cvpair <- lap$cvpair; cst$dshift <- dshift }
	cst
}

# evaluate a state: working problem, factorised system, Laplace correction,
# certificate and the next state of the iteration
.lde_eval <- function(ctx, st, tol = 5e-5, candidate = TRUE, move_ve = TRUE) {
	q <- ctx$q
	eta <- .lde_eta(ctx, st)
	ve_gap <- NULL
	if (isTRUE(ctx$vehyp) && move_ve) {
		# count or normal panel: move the noise variance to its EM image first, so
		# the step solves the equations of the state it returns; the size of the
		# move is the EM residual the certificate reads
		ve_new <- .lde_ve_image_at(ctx, eta, st$vcell, st$cvpair, st$dshift, st$hyp)
		ve_gap <- abs(log(ve_new / st$hyp$ve))
		st$hyp$ve <- ve_new
	}
	wk <- .lde_work_plain(ctx, eta, st$hyp)
	sysm <- .lde_system(ctx, st, wk)
	fac <- .lde_factor_sys(ctx, sysm, q)
	post <- .lde_posterior(fac, cond = TRUE)
	lap <- .lde_laplace(ctx, fac, post$cond, wk)
	em_self <- .lde_em(ctx, st, post)
	# EM residual of a state evaluated where it stands
	dshift <- if (isTRUE(ctx$pln)) .lde_pln_dshift(ctx, st, eta, lap, fac)
	if (isTRUE(ctx$vehyp) && is.null(ve_gap)) ve_gap <- abs(
		log(.lde_ve_image_at(ctx, eta, lap$vcell, lap$cvpair, dshift, st$hyp) / st$hyp$ve)
	)
	# the dyadic correlation takes its scoring step at the state
	rstep <- .lde_pair_rho_step(ctx, st$hyp, lap, eta)
	rho_new <- rstep$rho
	if (!is.null(rho_new)) em_self$rho_d <- rho_new
	cert <- .lde_certificate(ctx, st, wk, sysm, lap, em_self, tol)
	if (isTRUE(ctx$vehyp)) cert <- .lde_cert_with_gap(cert, ve_gap)
	ev <- list(
		st = st,
		eta = eta,
		wk = wk,
		sysm = sysm,
		fac = fac,
		post = post,
		lap = lap,
		em_self = em_self,
		cert = cert,
		rho_step = rstep,
		objective = .lde_objective(ctx, st, wk, fac)
	)
	if (isTRUE(ctx$vehyp)) ev$ve_gap <- ve_gap
	if (candidate) {
		rz <- c(numeric(q), sysm$rth - lap$corr)
		facs <- .lde_step_factor(ctx, fac, lap)
		# the step solves the modified equations in absolute form
		z0 <- c(st$lev, st$theta)
		rz <- rz + as.vector(facs$dH %*% z0)
		sol <- .lde_solve(facs, sysm$rs, rz)
		cst <- .lde_candidate(ctx, st, sol, NULL)
		cst$hyp <- .lde_em(ctx, cst, post)
		if (!is.null(rho_new)) cst$hyp$rho_d <- rho_new
		cst <- .lde_cand_noise(ctx, cst, lap, dshift)
		ev$cand <- cst
	}
	ev
}

# blend two states (a damped step); positions are blended by .lde_blend_dyn()
.lde_blend <- function(s0, s1, a) {
	out <- s1
	mix <- function(x0, x1) if (is.null(x0) || is.null(x1)) x1 else (1 - a) * x0 + a * x1
	out$theta <- mix(s0$theta, s1$theta)
	out$x <- mix(s0$x, s1$x)
	out$lev <- mix(s0$lev, s1$lev)
	h0 <- s0$hyp; h1 <- s1$hyp
	hy <- list(
		sab = (1 - a) * h0$sab + a * h1$sab,
		s2 = exp((1 - a) * log(h0$s2) + a * log(h1$s2)),
		rho = (1 - a) * h0$rho + a * h1$rho
	)
	if (!is.null(h1$rho_d)) hy$rho_d <- (1 - a) * h0$rho_d + a * h1$rho_d
	if (!is.null(h1$ve) && !is.null(h0$ve)) hy$ve <- exp((1 - a) * log(h0$ve) + a * log(h1$ve))
	if (!is.null(h1$beta)) {
		hy$beta <- if (!is.null(h0$beta)) {
			b <- list(
				s2 = exp((1 - a) * log(h0$beta$s2) + a * log(h1$beta$s2)),
				rho = (1 - a) * h0$beta$rho + a * h1$beta$rho
			)
			if (!is.null(h1$beta$share)) b$share <- exp((1 - a) * log(h0$beta$share) + a * log(h1$beta$share))
			if (!is.null(h1$beta$mu)) {
				b$mu <- (1 - a) * h0$beta$mu + a * h1$beta$mu
				b$tau2 <- exp((1 - a) * log(h0$beta$tau2) + a * log(h1$beta$tau2))
			}
			b
		} else h1$beta
	}
	out$hyp <- hy
	out
}

# the continuous part of an additive state as one vector (coefficients, levels, paths and the
# hyperparameters), for the squared extrapolation of .lde_fit_core()
.lde_add_vec <- function(st) c(st$theta, st$lev, as.vector(st$x), .lde_leaves(st$hyp))

# the state with such a vector put back; NULL when a hyperparameter leaves its domain
.lde_add_put <- function(ctx, st, v) {
	n1 <- length(st$theta); n2 <- length(st$lev); n3 <- length(st$x)
	st$theta <- v[seq_len(n1)]
	st$lev <- v[n1 + seq_len(n2)]
	st$x[] <- v[n1 + n2 + seq_len(n3)]
	pos <- new.env()
	pos$i <- n1 + n2 + n3
	h <- .lde_leaves_put(st$hyp, v, pos)
	pr <- ctx$prior
	ok <- isTRUE(h$s2 > 0) && isTRUE(h$rho >= pr$rho_lo && h$rho <= pr$rho_hi) &&
		all(is.finite(h$sab)) && isTRUE(all(eigen(h$sab, symmetric = TRUE, only.values = TRUE)$values > 0))
	if (!is.null(h$rho_d)) ok <- ok && isTRUE(abs(h$rho_d) < 0.98)
	if (!is.null(h$ve)) ok <- ok && isTRUE(h$ve > 0)
	if (!is.null(h$beta)) {
		bp <- ctx$betaprior
		ok <- ok && isTRUE(all(h$beta$s2 > 0)) && isTRUE(all(h$beta$rho >= bp$rho_lo & h$beta$rho <= max(bp$rho_hi, 1)))
		if (!is.null(h$beta$share)) ok <- ok && isTRUE(h$beta$share > 0)
		if (!is.null(h$beta$tau2)) ok <- ok && isTRUE(h$beta$tau2 > 0)
	}
	if (!ok) return(NULL)
	st$hyp <- h
	st
}

# whether the coefficients have settled: from the plain passes since the last extrapolation `th`
# (a list of coefficient vectors, at least `window` + 1 of them), the movement still to come of each
# coefficient, its last change times r / (1 - r) with r the largest contraction ratio of the moves (in
# units of the standard errors `se`) over the window, is at most `bound` standard errors. the window
# lets the fast modes that follow an extrapolation die out, so r is the rate of the slow mode
.lde_coef_settled <- function(th, se, bound = .lde_coef_bound, window = .lde_coef_window) {
	n <- length(th)
	if (n < window + 1L) return(FALSE)
	d <- lapply(seq_len(window), function(k) th[[n - window + k]] - th[[n - window + k - 1L]])
	nr <- vapply(d, function(x) sqrt(sum((x / se)^2)), 0)
	if (nr[window] == 0) return(TRUE)
	ratios <- nr[-1L] / nr[-window]
	ratios[!is.finite(ratios)] <- Inf
	r <- min(max(utils::tail(ratios, window - 2L)), 0.999)
	max(abs(d[[window]]) / se) * r / (1 - r) <= bound
}

# plain passes read by .lde_coef_settled()
.lde_coef_window <- 7L

# the movement still to come that a settled coefficient may have, in standard errors
.lde_coef_bound <- 0.02

# gauge-free coordinates of a state, watched for oscillation of the iteration
.lde_hvec <- function(ctx, st) {
	h <- st$hyp
	v <- c(st$theta, st$lev, log(diag(h$sab)), log(h$s2), h$rho)
	if (!is.null(h$rho_d)) v <- c(v, h$rho_d)
	if (!is.null(h$ve)) v <- c(v, log(h$ve))
	if (identical(ctx$kind, "directed")) v <- c(v, h$sab[1L, 2L] / sqrt(prod(diag(h$sab))))
	if (!is.null(h$beta)) {
		v <- c(v, log(h$beta$s2), h$beta$rho)
		if (!is.null(h$beta$share)) v <- c(v, log(h$beta$share))
		if (!is.null(h$beta$mu)) v <- c(v, h$beta$mu, log(h$beta$tau2))
	}
	if (!is.null(h$uv)) v <- c(v, log(h$uv$s2), h$uv$rho)
	if (!is.null(h$fac)) v <- c(v, log(.lde_fac_scales(h$fac)))
	# moving-position means, so a 2-cycle of the position sweeps is seen
	if (!is.null(st$pos)) v <- c(v, as.vector(st$pos$qu$mean), as.vector(st$pos$qv$mean))
	# the mixing weights of a scale-mixture transition
	if (!is.null(st$pos$qu$lam)) v <- c(
		v,
		log(as.vector(st$pos$qu$lam[, -1L])),
		if (!ctx$sym) log(as.vector(st$pos$qv$lam[, -1L]))
	)
	v
}

# one row of a reweighting loop's trace; `jump` adds the column that marks an extrapolated pass
.lde_trace_row <- function(it, ev, step, jump = NULL) {
	cols <- list(
		iter = it,
		merit = ev$cert$merit,
		score = ev$cert$max_score,
		gap = ev$cert$scale_change,
		objective = ev$objective,
		step = step
	)
	if (!is.null(jump)) cols$jump <- jump
	do.call(data.frame, cols)
}

# an evaluation that fails returns NULL, one that diverges returns its condition
.lde_try_eval <- function(expr) {
	tryCatch(expr, error = .lame_halt_through(function(e) if (inherits(e, "lame_lde_diverged")) e else NULL))
}

# why a reweighting loop stops at an evaluation tried by .lde_try_eval(), NULL when it goes on
.lde_eval_stop <- function(evc) {
	if (inherits(evc, "lame_lde_diverged")) return("diverged predictor")
	if (is.null(evc) || !is.finite(evc$cert$merit) || !is.finite(evc$objective)) return("no improving step")
	NULL
}

# a count fit is also certified by the distance of its noise variance to the limit of its
# iteration (.lde_tail()): the EM residual times r / (1 - r), r the tail rate (NULL: none known)
.lde_ve_certified <- function(rate, ve_gap, thr) {
	r0 <- if (isTRUE(is.finite(rate))) min(rate, 0.9999) else NA_real_
	isTRUE(is.finite(r0)) && isTRUE(ve_gap * r0 / (1 - r0) <= thr / 2)
}

# the extrapolation gate of a reweighting loop: failures in a row, the plain passes an
# extrapolation waits for, the factor by which its merit may exceed the plain iterate's, and the
# merit the pending extrapolation must beat (NA: none pending)
.lde_gate_init <- function(gate, kappa) {
	list(n_fail = 0L, gate_eff = gate, kappa_eff = kappa, jump_ref = NA_real_)
}

# the last extrapolation must have lowered the merit `gate_eff` plain passes later; else later
# ones are rarer and must improve the merit outright, and three failures in a row stop them
.lde_gate_review <- function(jg, since_jump, merit, gate, kappa) {
	if (!is.na(jg$jump_ref) && since_jump >= jg$gate_eff) {
		gt <- .fast_jump_verdict(merit < jg$jump_ref, jg$n_fail, jg$gate_eff, gate, kappa)
		jg <- list(n_fail = gt$n_fail, gate_eff = gt$gate_eff, kappa_eff = gt$kappa_eff, jump_ref = NA_real_)
	}
	jg
}

# the record of failed extrapolations lapses (the pending reference stays)
.lde_gate_lapse <- function(jg, gate, kappa) {
	if (jg$n_fail > 0L || jg$kappa_eff < kappa) {
		jg$n_fail <- 0L
		jg$gate_eff <- gate
		jg$kappa_eff <- kappa
	}
	jg
}

# the state with the smallest certificate merit seen, with the record it is formed again from
.lde_keep_best <- function(best, st, ev, rec) {
	if (is.null(best) || ev$cert$merit < best$merit) best <- list(st = st, merit = ev$cert$merit, rec = rec)
	best
}

# the end of a reweighting loop: an evaluation thinned in the loop is formed again in full, a count
# fit carries its tail rate, and a loop that was not certified returns the state with the smallest
# merit seen
.lde_loop_close <- function(st, ev, rec, best, converged, pln, ve_rate) {
	# a loop left after its evaluation was thinned returns that evaluation in full
	if (isTRUE(ev$slim)) ev <- .lde_reeval(rec)
	if (pln) {
		st$ve_rate <- ve_rate
		ev$st$ve_rate <- ve_rate
	}
	if (!converged && !is.null(best) && best$merit < ev$cert$merit) { st <- best$st; ev <- .lde_reeval(best$rec) }
	list(st = st, ev = ev)
}

# the reweighting loop: each iteration evaluates the state and moves a fraction
# omega towards the next state of the fixed-point map. a step that raises the
# penalised deviance grossly is damped at once. omega is halved while successive
# moves reverse (cosine below -0.5) and grown by 1.5 while they agree (cosine
# above 0.5), with a floor of 1/64
.lde_fit_core <- function(ctx, st0, max_iter = 200L, tol = 5e-5, settle = TRUE, gate = 5L, kappa = 100, lapse = 50L) {
	st <- st0
	.lde_run_inner()
	# the record each kept evaluation is formed again from (.lde_reeval())
	rec <- .lde_ev_record(.lde_eval, list(ctx, st, tol, move_ve = !isTRUE(st$seeded)))
	ev <- .lde_eval(ctx, st, tol, move_ve = !isTRUE(st$seeded))
	st <- ev$st
	trace <- .lde_trace_row(0L, ev, NA_real_)
	converged <- isTRUE(ev$cert$pass)
	pln <- isTRUE(ctx$vehyp)
	thr <- sqrt(tol)
	if (pln) converged <- converged && .lde_ve_certified(if (isTRUE(st$seeded)) st$ve_rate, ev$ve_gap, thr)
	termination <- if (converged) "converged" else "iteration limit"
	it <- 0L
	pdev_cur <- .lde_pdev(ctx, st)
	# refuse a step that raises the penalised deviance grossly at the incoming
	# hyperparameters
	gross <- function(cand, p_ref) {
		p <- .lde_pdev(ctx, cand, st$hyp)
		is.finite(p) && p <= p_ref + max(2, 0.01 * abs(p_ref))
	}
	omega <- 1
	v_old <- .lde_hvec(ctx, st)
	move_old <- NULL
	best <- NULL
	# log noise variance at accepted iterates, whose tail is extrapolated to its
	# limit (.lde_tail())
	ve_hist <- if (pln) log(st$hyp$ve) else numeric(0)
	ve_rate <- NA_real_
	jump_from <- 0L
	# settle = TRUE: the fit also waits for its coefficients to settle (.lde_coef_settled()), read
	# from the plain passes since the last extrapolation; a slow tail is extrapolated (SQUAREM) once
	# `gate` plain passes have not halved the merit, the gate doubling after a rejected
	# extrapolation and closing after three in a row
	th_hist <- list(st$theta)
	since_jump <- 0L
	jg <- .lde_gate_init(gate, kappa)
	# the scalar hyperparameters at the accepted iterates since the last extrapolation: the fit also waits for
	# their tails to reach their limits (.lde_tail_ok)
	hs <- matrix(.lde_hyper_scalars(ctx, st), nrow = 1L)
	thr_tail <- .lde_tail_share * thr
	coef_se <- function(ev) sqrt(pmax(diag(ev$fac$Szi)[ctx$q + seq_len(ctx$mth)], .Machine$double.eps))
	# a fresh start waits for the coefficient rule; a restart from a returned fit is settled already
	if (settle && converged && !isTRUE(st$seeded) && !isTRUE(st$restart)) converged <- FALSE
	while (!converged && it < max_iter && .lde_run_left()) {
		it <- it + 1L
		g <- ev$cand
		step <- omega
		cand <- if (omega < 1) .lde_blend(st, g, omega) else g
		if (!gross(cand, pdev_cur)) {
			accepted <- FALSE
			for (k in seq_len(14L)) {
				step <- omega * 2^(-k)
				bl <- .lde_blend(st, g, step)
				if (gross(bl, pdev_cur)) { cand <- bl; accepted <- TRUE; break }
			}
			if (!accepted) {
				termination <- "no improving step"
				break
			}
		}
		# the evaluation being left keeps only what the pass reads
		merit_prev <- ev$cert$merit
		st_prev <- st
		ev <- .lde_ev_slim(ev)
		rec_c <- .lde_ev_record(.lde_eval, list(ctx, cand, tol))
		evc <- .lde_try_eval(.lde_eval(ctx, cand, tol))
		stop_why <- .lde_eval_stop(evc)
		if (!is.null(stop_why)) {
			termination <- stop_why
			break
		}
		st <- evc$st
		ev <- evc
		rec <- rec_c
		# no second reference keeps the evaluation alive through the next one
		evc <- NULL
		.lde_run_pass(ev$cert$merit, ev$objective)
		# the deviance of a count panel's state is the evaluation's own
		pdev_cur <- .lde_pdev(ctx, st, dev = if (isTRUE(ctx$vehyp)) ev$wk$dev)
		jumped <- FALSE
		jg <- .lde_gate_review(jg, since_jump, ev$cert$merit, gate, kappa)
		# once the certificate passes, an extrapolation waits for the window of plain passes that the
		# coefficient rule reads
		gate_now <- if (isTRUE(ev$cert$pass)) max(jg$gate_eff, .lde_coef_window + 1L) else jg$gate_eff
		if (settle && step == 1 && since_jump >= gate_now && ev$cert$merit > 0.5 * merit_prev && !isTRUE(ctx$nrm)) {
			# x0 the state the pass started from, x1 = F(x0) the state it evaluated, x2 = F(x1)
			xs <- .lde_squarem(.lde_add_vec(st_prev), .lde_add_vec(cand), .lde_add_vec(ev$cand))
			cx <- if (is.null(xs) || any(!is.finite(xs))) NULL else .lde_add_put(ctx, cand, xs)
			if (!is.null(cx) && gross(cx, pdev_cur)) {
				rec_x <- .lde_ev_record(.lde_eval, list(ctx, cx, tol))
				ex <- tryCatch(.lde_eval(ctx, cx, tol), error = .lame_halt_through(function(e) NULL), warning = function(w) NULL)
				room <- 10 + diff(range(trace$objective))
				if (!is.null(ex) && is.finite(ex$cert$merit) && is.finite(ex$objective) && ex$cert$merit < jg$kappa_eff * ev$cert$merit &&
						abs(ex$objective - ev$objective) <= room) {
					jg$jump_ref <- ev$cert$merit
					st <- ex$st
					ev <- ex
					rec <- rec_x
					ex <- NULL
					pdev_cur <- .lde_pdev(ctx, st, dev = if (isTRUE(ctx$vehyp)) ev$wk$dev)
					jumped <- TRUE
					v_old <- .lde_hvec(ctx, st)
					move_old <- NULL
					th_hist <- list(st$theta)
				}
			}
		}
		ex <- NULL
		# the record of failed extrapolations lapses after `lapse` plain passes
		if (!jumped && since_jump + 1L >= lapse) jg <- .lde_gate_lapse(jg, gate, kappa)
		since_jump <- if (jumped) 0L else since_jump + 1L
		if (!jumped) th_hist <- c(utils::tail(th_hist, .lde_coef_window), list(st$theta))
		settled <- !settle || .lde_coef_settled(th_hist, coef_se(ev))
		best <- .lde_keep_best(best, st, ev, rec)
		# relaxation: compare this move with the previous one
		v_new <- .lde_hvec(ctx, st)
		move <- v_new - v_old
		v_old <- v_new
		if (!jumped && !is.null(move_old)) omega <- .fast_relax_omega(omega, move, move_old)
		move_old <- move
		trace <- rbind(trace, .lde_trace_row(it, ev, step))
		hs <- if (jumped) matrix(.lde_hyper_scalars(ctx, st), nrow = 1L) else rbind(hs, .lde_hyper_scalars(ctx, st))
		at_limit <- !settle || .lde_tail_ok(hs, thr_tail)
		if (!pln) {
			if (isTRUE(ev$cert$pass) && settled && at_limit) { converged <- TRUE; termination <- "converged" }
		} else {
			ve_hist <- c(ve_hist, log(st$hyp$ve))
			tl <- .lde_tail(ve_hist)
			ve_rate <- tl$rate
			if (isTRUE(ev$cert$pass) && .lde_tail_done(tl, thr) && settled && at_limit) {
				converged <- TRUE
				termination <- "converged"
			} else if (!jumped && it >= jump_from && !isTRUE(ctx$nrm) && tl$mono && isTRUE(tl$rate > 0.9) && tl$dist > thr / 4) {
				# slow monotone tail: jump the variance towards the limit of its moves (at
				# most a factor e, or half of it) and keep the state if its EM residual is
				# smaller than the move it follows; normal panels never jump
				jump <- sign(tl$move) * min(tl$dist, 1)
				took <- FALSE
				for (frac in c(1, 0.5)) {
					stj <- st
					stj$hyp$ve <- st$hyp$ve * exp(frac * jump)
					rec_j <- .lde_ev_record(.lde_eval, list(ctx, stj, tol))
					evj <- tryCatch(.lde_eval(ctx, stj, tol), error = .lame_halt_through(function(e) NULL))
					if (!is.null(evj) && is.finite(evj$cert$merit) && is.finite(evj$objective) && isTRUE(evj$ve_gap < abs(tl$move))) {
						st <- evj$st
						ev <- evj
						rec <- rec_j
						evj <- NULL
						pdev_cur <- .lde_pdev(ctx, st, dev = ev$wk$dev)
						v_old <- .lde_hvec(ctx, st)
						move_old <- NULL
						ve_hist <- log(st$hyp$ve)
						th_hist <- list(st$theta)
						hs <- matrix(.lde_hyper_scalars(ctx, st), nrow = 1L)
						took <- TRUE
						break
					}
				}
				if (!took) jump_from <- it + 5L
			}
		}
	}
	if (!converged && termination == "iteration limit" && it < max_iter) termination <- "pass budget"
	cl <- .lde_loop_close(st, ev, rec, best, converged, pln, ve_rate)
	st <- cl$st
	ev <- cl$ev
	list(
		st = st,
		ev = ev,
		converged = converged,
		iterations = it,
		termination = termination,
		trace = trace
	)
}

# the start of a fit with moving positions (fmode "dynamic") or static factors ("fac"): without a
# state for them, the fit without them and the spectral start of the latent part; an undirected
# network's signs follow the state
.lde_latent_start <- function(ctx, st0, max_iter, tol, jitter, progress) {
	dyn <- identical(ctx$fmode, "dynamic")
	if (is.null(st0$pos)) {
		# the start ignores the dyadic correlation, which starts at zero afterwards
		fit0 <- if (dyn) {
			.fast_lde_plain_start(ctx, st0, max_iter, tol, "start fit without positions", if (progress) "Start: the fit without the positions.")
		} else {
			.fast_lde_plain_start(ctx, st0, max_iter, tol, "start fit without factors", if (progress) "Start: the fit without the factors.")
		}
		sp <- if (dyn) .lde_pos_start(ctx, fit0, jitter = jitter) else .lde_fac_start(ctx, fit0, jitter = jitter)
		if (ctx$sym) ctx$sgn <- sp$sgn
		st0 <- fit0$st
		st0$pos <- sp$pos
		if (dyn) {
			st0$hyp$uv <- sp$hp
			st0$O <- .lde_pos_product(sp$pos, ctx$Tt)
			st0$Vpos <- .lde_pos_prodvar(sp$pos, ctx$R, ctx$Tt)
		} else {
			st0$hyp$fac <- sp$prior
			st0$O <- sp$O
			st0$Vpos <- sp$Vpos
		}
	}
	if (ctx$sym && !is.null(st0$sgn)) ctx$sgn <- st0$sgn
	list(ctx = ctx, st0 = st0)
}

# a restart that is stationary where it stands, returned as it is; NULL otherwise
.lde_seeded_fit <- function(ctx, st0, tol) {
	if (!isTRUE(st0$seeded)) return(NULL)
	chk <- .lde_fit_core_dyn(ctx, st0, max_iter = 0L, tol = tol, settle = FALSE)
	if (!chk$converged) return(NULL)
	chk$ctx <- ctx
	chk
}

.lde_fit <- function(
	ctx,
	st0 = .lde_init(ctx),
	max_iter = 200L,
	tol = 5e-5,
	jitter = 0,
	progress = FALSE
) {
	if (identical(ctx$fmode, "dynamic")) {
		# moving positions: fit without them, start the mean-field iteration from the
		# spectral start and search the position scale by profile (lame_dynamic_als_eb_pos.R)
		ls <- .lde_latent_start(ctx, st0, max_iter, tol, jitter, progress)
		ctx <- ls$ctx
		st0 <- ls$st0
		# a restart that is stationary at its fitted scale is returned as it is;
		# any other restart searches the scale afresh
		chk <- .lde_seeded_fit(ctx, st0, tol)
		if (!is.null(chk)) {
			if (is.data.frame(st0$search)) chk$profile <- list(grid = st0$search)
			return(chk)
		}
		pr <- if (isTRUE(ctx$dcor) && !isTRUE(getOption("lame.dcor_full_search", FALSE))) {
			.lde_pos_profile_pair(ctx, st0, tol = tol, max_iter = max_iter, verbose = progress)
		} else {
			.lde_run_stage("position-scale search", if (progress) "Searching the position scale.")
			.lde_pos_profile(ctx, st0, tol = tol, max_iter = max_iter, verbose = progress)
		}
		out <- pr$fit
		out$profile <- pr
		# a search cut by the pass budget before the dyadic pairs returns the independent-cell fit
		out$ctx <- if (is.null(pr$ctx_used)) ctx else pr$ctx_used
		return(out)
	}
	if (identical(ctx$fmode, "fac")) {
		# static factors: fit without them, then the variational iteration from the
		# spectral start (lame_dynamic_als_eb_fac.R), with prior scales set by the
		# static estimator's rule
		ls <- .lde_latent_start(ctx, st0, max_iter, tol, jitter, progress)
		ctx <- ls$ctx
		st0 <- ls$st0
		chk <- .lde_seeded_fit(ctx, st0, tol)
		if (!is.null(chk)) return(chk)
		.lde_run_stage("static factors", if (progress) "Fitting the static factors.")
		out <- .lde_fit_core_dyn(ctx, st0, max_iter = max_iter, tol = tol)
		out <- .lde_fac_tail_retry(ctx, out, max_iter = max_iter, tol = tol)
		out$ctx <- ctx
		return(out)
	}
	.lde_run_stage("reweighting", if (progress) "Fitting the additive effects and coefficients.")
	out <- .lde_fit_core(ctx, st0, max_iter = max_iter, tol = tol)
	out$ctx <- ctx
	out
}

# refusals

# refuse a specification the estimator does not cover
.lde_refuse <- function(what, why, call = parent.frame(), .envir = parent.frame()) {
	.lame_abort(
		c(
			paste0("The empirical-Bayes estimator of a dynamic ALS fit is not available for ", what, "."),
			"x" = why,
			"i" = "{.code method = \"mcmc\"} fits the calibrated model."
		),
		class = c("lame_dynamic_eb_unsupported", "lame_als_eb"),
		call = call,
		.envir = .envir
	)
}

.lde_check_supported <- function(
	prep,
	dynamic_uv,
	dynamic_uv_kind,
	beta_dyn,
	dynamic_beta_kind,
	link
) {
	if (isTRUE(dynamic_uv) && !dynamic_uv_kind %in% c("ar1", "t")) {
		.lde_refuse(
			"{.code dynamic_uv_kind = \"{dynamic_uv_kind}\"} latent positions",
			"Only the Gaussian AR(1) and the Student-t transitions have a posterior-moment (variational) update validated against the sampler."
		)
	}
	if (isTRUE(dynamic_uv) && identical(dynamic_uv_kind, "t") && isTRUE(prep$bip)) {
		.lde_refuse(
			"{.code dynamic_uv_kind = \"t\"} latent positions of a bipartite network",
			"The interaction U G V' of a bipartite network leaves the size of the positions to G, and the transition weights then read innovations that are not on the scale of the prior; the sampler does not fit it either."
		)
	}
	if (isTRUE(dynamic_uv) && !link %in% c("probit", "log", "identity")) {
		.lde_refuse(
			"moving latent positions with a {.val {link}} link",
			"The sampler's model has a probit link, and the cell problem under the position noise is built for it only."
		)
	}
	if (isTRUE(beta_dyn$any) && !dynamic_beta_kind %in% c("ar1", "rw1", "rw2")) {
		.lde_refuse(
			"{.code dynamic_beta_kind = \"{dynamic_beta_kind}\"}",
			"Only the {.val ar1}, {.val rw1} and {.val rw2} kinds have a posterior-moment (EM) update of the state scale (and persistence) validated against the sampler."
		)
	}
	invisible(TRUE)
}

# the fitted object

# coefficient path of every period (p x Tt), written for the covariates as given
.lde_coef_path <- function(ctx, theta) {
	p <- ctx$pall; Tt <- ctx$Tt
	cp <- vapply(seq_len(Tt), function(t) theta[ctx$thidx[[t]]], numeric(p))
	cp <- matrix(cp, p, Tt)
	if (isTRUE(ctx$moved)) {
		cp <- cp / ctx$scale
		cp[1L, ] <- cp[1L, ] - colSums(ctx$centre * cp)
	}
	dimnames(cp) <- list(ctx$names, ctx$time_names)
	cp
}

# the map that writes the coefficient unknowns for the covariates as given: every slope over the unit of
# its covariate, and the intercept (the static one, or every state and the long-run mean of a moving one)
# minus the centre of each centred covariate times that slope, as .lde_coef_path() reports it; the
# identity when the design is the one given. The covariance of the reported paths is J V J'
.lde_given_map <- function(ctx) {
	m <- ctx$mth
	J <- diag(m)
	ce <- ctx$centre
	if (!isTRUE(ctx$moved)) return(J)
	for (t in seq_len(ctx$Tt)) {
		idx <- ctx$thidx[[t]]
		J[idx[1L], ] <- 0
		J[idx[1L], idx[1L]] <- 1
		J[idx[1L], idx] <- J[idx[1L], idx] - ce
	}
	lay <- ctx$beta
	if (isTRUE(lay$any) && !(1L %in% lay$static_idx)) {
		# the state before the first period and the long-run mean of a moving intercept move with its path
		i <- match(1L, lay$dyn_idx)
		seen <- vapply(ctx$thidx, function(idx) idx[1L], 1L)
		rest <- c(setdiff(lay$pos_all(i), seen), if (lay$mupos[i] > 0L) lay$mupos[i])
		idx <- ctx$thidx[[1L]]
		for (r in rest) J[r, idx[-1L]] <- J[r, idx[-1L]] - ce[-1L]
	}
	# the unit of each unknown: that of its covariate
	unit_th <- rep(1, m)
	for (t in seq_len(ctx$Tt)) unit_th[ctx$thidx[[t]]] <- ctx$scale
	sweep(J, 2L, unit_th, "/")
}

# map from the coefficient unknowns to the reported time-averaged coefficients
.lde_avg_map <- function(ctx) {
	p <- ctx$pall; m <- ctx$mth; Tt <- ctx$Tt
	A <- matrix(0, p, m)
	for (t in seq_len(Tt)) {
		idx <- ctx$thidx[[t]]
		A[cbind(seq_len(p), idx)] <- A[cbind(seq_len(p), idx)] + 1 / Tt
	}
	if (isTRUE(ctx$moved)) {
		# for the covariates as given: slopes over the unit of their covariate, the intercept less their centres
		A <- A / ctx$scale
		A[1L, ] <- A[1L, ] - colSums(ctx$centre[-1L] * A[-1L, , drop = FALSE])
	}
	A
}

.lde_report_theta <- function(ctx, theta) {
	th <- as.vector(.lde_avg_map(ctx) %*% theta)
	names(th) <- ctx$names
	th
}

# covariance of the reported coefficients from the covariance of the unknowns
.lde_report_vcov <- function(ctx, V) {
	A <- .lde_avg_map(ctx)
	out <- A %*% V %*% t(A)
	out <- (out + t(out)) / 2
	dimnames(out) <- list(ctx$names, ctx$names)
	out
}

# assemble the fit object: the fields of a dynamic ALS fit (see .lda_as_fit)
# with the empirical-Bayes record
.lde_as_fit <- function(
	prep,
	ctx,
	fit,
	call,
	mode,
	symmetric,
	link,
	tol,
	R_row = NULL,
	R_col = NULL
) {
	nr <- prep$nr; nc <- prep$nc; Tt <- prep$Tt
	na <- ctx$na; nb <- ctx$nb; q <- ctx$q; R <- ctx$R
	st <- fit$st; ev <- fit$ev
	sym <- ctx$sym
	# count panels: the noise variance is a fitted hyperparameter and the fitted
	# mean is exp(eta + ve / 2)
	pln <- isTRUE(ctx$pln)
	nrm <- isTRUE(ctx$nrm)
	ve_hat <- if (pln || nrm) st$hyp$ve else 1
	# a disabled margin is a point mass at zero
	if (any(ctx$fz)) { st$x[ctx$fz, ] <- 0; st$lev[ctx$fz] <- 0 }
	th <- .lde_report_theta(ctx, st$theta)
	p <- ctx$pall
	lay <- ctx$beta
	cpath <- .lde_coef_path(ctx, st$theta)
	Vc <- ev$fac$Szi[q + seq_len(ctx$mth), q + seq_len(ctx$mth), drop = FALSE]
	vc <- .lde_report_vcov(ctx, Vc)
	vcc <- vc
	# a binary or count panel records the combinations of its coefficients its data do not bound
	# (.ae_coef_separation; the centring of the design does not change them): a moving coefficient takes one
	# column per period, and a symmetric panel counts a dyad once
	coef_sep <- if (!nrm) .lde_coef_separation(ctx, lay, pln)
	pair <- fit$pair
	rc <- .lde_report_cov(ctx, st, ev, pair, Vc, vc)
	Vc <- rc$Vc
	vc <- rc$vc
	fac_scale <- rc$fac_scale
	fac_joint <- rc$fac_joint
	rm(rc)
	re <- .lde_report_effects(ctx, prep, st, ev, fac_joint, th, cpath, vc, vcc)
	ab <- re$ab; lv <- re$lv; th <- re$th; cpath <- re$cpath; vc <- re$vc; vcc <- re$vcc
	ve_sens <- re$ve_sens
	v_ve <- re$v_ve
	cen <- re$cen
	fold <- re$fold
	rm(re)
	eb_centre <- cen$centre
	a_mat <- ab$a; b_mat <- ab$b
	rf <- .lde_report_factors(ctx, prep, st, cen, R_row, R_col)
	Oarr <- rf$Oarr
	Rr <- rf$Rr
	Rc <- rf$Rc
	Uout <- rf$Uout
	Vout <- rf$Vout
	Lout <- rf$Lout
	U_sd <- rf$U_sd
	V_sd <- rf$V_sd
	lam_u <- rf$lam_u
	lam_v <- rf$lam_v
	Omat <- rf$Omat
	rm(rf)
	rcl <- .lde_report_cells(ctx, prep, ev, cpath, a_mat, b_mat, Oarr, ve_hat, link)
	EZ <- rcl$EZ
	fitted_list <- rcl$fitted_list
	resid_list <- rcl$resid_list
	W <- rcl$W
	rm(rcl)
	lev <- .lda_actor_levels(a_mat, b_mat, prep)
	a_bar <- lev$a
	b_bar <- lev$b
	hyp <- st$hyp
	sab <- hyp$sab
	for (k in which(ctx$fzm)) { sab[k, ] <- 0; sab[, k] <- 0 }
	# no path law with static additive effects or with every margin off
	no_ab <- isTRUE(ctx$static_ab) || all(ctx$fz)
	rho_ab <- hyp$rho
	sigma_ab <- sqrt(hyp$s2)
	va <- sab[1L, 1L]
	vb <- if (sym) NA_real_ else sab[2L, 2L]
	cab <- if (sym || prep$bip) NA_real_ else sab[1L, 2L]
	# weighted dispersion of the working response (about 1 under a correct
	# specification), a diagnostic beside ve = 1 (R/fast_assemble.R)
	r_work <- ev$wk$z - ev$eta
	r_work[!ctx$obs] <- NA_real_
	ve_working <- .fast_ve_working(r_work, ev$wk$w, if (nrm) "normal" else if (pln) "poisson" else "binary")
	# descriptive dyadic correlation of the working residuals, pooled and by period
	rr <- .lda_resid_rho(resid_list, prep, sym)
	rho <- rr$rho
	rho_path <- rr$rho_path
	# a normal fit with dcor reports the estimated pair correlation instead
	if (nrm && isTRUE(ctx$dcor)) rho <- unname(hyp$rho_d)
	VC <- c(va = va, cab = cab, vb = vb, rho = rho, ve = ve_hat)
	# effective degrees of freedom of the mean model, read by the Pearson
	# overdispersion test
	# (a count fit without the cell variances counts the static mean model, .ae_df_mean)
	df_mean <- if ((pln || nrm) && !is.null(ev$lap$vcell)) {
		sum((ev$wk$w * ev$lap$vcell)[ctx$obs]) + p
	} else if (pln) {
		(if (sym) 2L else 1L) * .ae_df_mean(p - 1L, length(ctx$ia), length(ctx$ib), R, sym)
	} else NA_real_
	# empirical variances of the level estimates over the actors with an observed cell, descriptive only
	# (R/fast_assemble.R)
	act_a <- seq_len(nr) %in% ctx$ia; act_b <- seq_len(nc) %in% ctx$ib
	mom <- .fast_vc_moments(a_bar, b_bar, as.numeric(act_a), as.numeric(act_b), sym, prep$bip)
	va_raw <- mom$va_raw
	vb_raw <- mom$vb_raw
	coef_names <- ctx$names
	coef_path <- cpath
	dimnames(coef_path) <- list(coef_names, prep$time_names)
	BETA <- if (lay$any) {
		array(coef_path, dim = c(1L, p, Tt), dimnames = list("point", coef_names, prep$time_names))
	} else {
		matrix(th, nrow = 1L, dimnames = list("point", coef_names))
	}
	beta_mask <- stats::setNames(seq_len(p) %in% lay$dyn_idx, coef_names)
	beta_groups <- stats::setNames(rep("", p), coef_names)
	if (lay$any) beta_groups[lay$dyn_idx] <- lay$groups[lay$grp]
	hb <- st$hyp$beta
	se_path <- NULL
	# the coefficient unknowns and their covariance for the covariates as given (.lde_given_map)
	Jg <- .lde_given_map(ctx)
	Vg <- if (isTRUE(ctx$moved)) Jg %*% Vc %*% t(Jg) else Vc
	if (lay$any) {
		dv <- sqrt(pmax(diag(Vg), 0))
		# keep a matrix for a single coefficient (the intercept alone)
		se_path <- matrix(vapply(seq_len(Tt), function(t) dv[ctx$thidx[[t]]], numeric(p)), p, Tt)
		dimnames(se_path) <- list(coef_names, prep$time_names)
		if (!is.null(cen$d_var_path)) se_path[1L, ] <- sqrt(se_path[1L, ]^2 + cen$d_var_path)
		if (!is.null(fold)) {
			sp2 <- se_path[1L, ]^2 + fold$v_path
			se_path[1L, ] <- sqrt(ifelse(sp2 > 0, sp2, se_path[1L, ]^2 + fold$vg))
		}
		if (!is.null(ve_sens)) se_path[] <- sqrt(se_path^2 + v_ve * ve_sens$g_path^2)
	}
	# long-run means of the ar1 coefficient paths, the intercept's with the reported centring
	mu_beta <- NULL
	mu_beta_se <- NULL
	if (lay$any && any(lay$ar1)) {
		mp <- lay$mupos[lay$ar1]
		mu_beta <- stats::setNames(as.vector(Jg %*% st$theta)[mp], coef_names[lay$dyn_idx[lay$ar1]])
		mu_beta_se <- stats::setNames(sqrt(pmax(diag(Vg)[mp], 0)), names(mu_beta))
		if ("intercept" %in% names(mu_beta)) mu_beta[["intercept"]] <- mu_beta[["intercept"]] + sum(eb_centre)
	}
	trace <- fit$trace
	# objective after each reweighting step (the start is not a step)
	obj_hist <- if (length(trace$objective) > 1L) trace$objective[-1L] else trace$objective
	obj_diff <- diff(trace$objective)
	# deviance of the reported fit, at the mean position offset when positions are fitted
	dev_final <- if (!is.null(ev$dev)) ev$dev
	else if (ctx$fmode %in% c("dynamic", "fac")) .lde_dev_plain(ctx, ev$eta, st$hyp)
	else ev$wk$dev
	dyn_uv <- identical(ctx$fmode, "dynamic")
	uvh <- if (dyn_uv) st$hyp$uv
	out <- c(
	# model, effects, multiplicative term, fitted values and residuals under the samplers' names (R/fast_assemble.R)
	.fast_fit_shared_fields(call, if (nrm) "normal" else if (pln) "poisson" else "binary", mode, symmetric,
		if (prep$bip) max(Rr, Rc) else R, Rr, Rc, TRUE, prep, a_bar, b_bar, if (dyn_uv) Oarr else Omat,
		fitted_list, resid_list),
		.lda_path_fields(th, coef_path, beta_mask, beta_groups, BETA, a_bar, b_bar, a_mat, b_mat), list(
		a_level = lv$a,
		b_level = lv$b,
		U = Uout,
		V = Vout,
		L = Lout,
		G = if (prep$bip && R > 0L) .lda_rect_identity(Rr, Rc) else NULL,
		Omat = Omat,
		Oarr = Oarr,
		coefficients = th,
		VC = VC,
		s2 = ve_hat,
		ve_working = ve_working,
		vc_raw = c(va = va_raw, vb = vb_raw),
		vc_period = c(va = NA_real_, vb = NA_real_),
		vc_noise = c(va = NA_real_, vb = NA_real_),
		df_mean = df_mean,
		pois_latent_var = if (pln) ve_hat,
		EZ = EZ,
		iterations = fit$iterations,
		converged = fit$converged,
		deviance = dev_final,
		objective = ev$objective,
		objective_label = if (dyn_uv) "empirical-Bayes profile objective (Laplace-marginal deviance, position KL, hyperprior)" else "empirical-Bayes penalized deviance (Laplace-marginal)",
		dev_history = obj_hist,
		objective_history = obj_hist,
		penalized_deviance = obj_hist,
		n_time = Tt,
		dims = list(n_row = nr, n_col = nc, p = p)
	),
	# the data fields of every fast fit (R/fast_assemble.R)
	.fast_fit_data_fields(prep, coef_names[-1L]), list(
		dynamic_uv = dyn_uv,
		dynamic_uv_kind = if (dyn_uv) ctx$uv_kind else NULL,
		dynamic_ab = !no_ab,
		dynamic_beta_pool = ctx$beta_pool,
		dynamic_beta = lay$any,
		dynamic_rho = FALSE,
		rho_path = rho_path,
		residual_rho_path = rho_path,
		rho_path_role = if (is.null(rho_path)) NULL else "residual_diagnostic",
		U_sd = U_sd,
		V_sd = V_sd,
		# expected mixing weights of a Student-t transition; small weights mark heavy steps
		lambda_u = lam_u,
		lambda_v = lam_v,
		rho_beta = if (lay$any) stats::setNames(hb$rho, lay$groups) else NULL,
		sigma_beta = if (lay$any) stats::setNames(sqrt(hb$s2), lay$groups) else NULL,
		mu_beta = mu_beta,
		lowrank_method = if (dyn_uv) "empirical-Bayes mean-field Gaussian positions" else if (R > 0L) "empirical-Bayes joint Gauss-Newton" else NULL,
		non_normal_method = if (nrm) "none" else "irls",
		# the link of the response model ("identity" for a normal fit)
		link = if (nrm) "identity" else link,
		obs_weights = W,
		irls_trace = obj_hist,
		stability = NULL,
		dynamic = list(
			uv = dyn_uv,
			uv_kind = if (dyn_uv) ctx$uv_kind else NULL,
			ab = !no_ab,
			ab_kind = if (no_ab) NULL else "ar1_eb",
			beta = lay$any,
			beta_kind = if (lay$any) lay$kind else NULL,
			beta_kind_by_block = if (lay$any) stats::setNames(lay$kind_g, lay$groups) else NULL,
			snap_model_estimated = FALSE,
			# the Student-t transitions are fitted (their mixing weights are lambda_u, lambda_v)
			t_model_estimated = dyn_uv && identical(ctx$uv_kind, "t"),
			mode = mode
		),
		diagnostics = list(
			converged = fit$converged,
			objective = obj_hist,
			convergence_trace = trace,
			objective_label = if (dyn_uv) "empirical-Bayes profile objective (Laplace-marginal deviance, position KL, hyperprior)" else "empirical-Bayes penalized deviance (Laplace-marginal)",
			objective_scope = "reweighting steps; the empirical-Bayes equations carry the Laplace correction of the incoming iterate, so a step need not lower it",
			reweight_steps = NULL,
			penalized_deviance = obj_hist,
			reported_objective = ev$objective,
			reported_objective_label = if (dyn_uv) "empirical-Bayes profile objective" else "empirical-Bayes penalized deviance",
			objective_increases = 0L,
			objective_rises = if (length(obj_diff)) sum(
				obj_diff > 1e-8 * (abs(utils::head(trace$objective, -1L)) + 1)
			) else 0L,
			max_objective_increase = 0,
			stationarity = ev$cert[c("pass", "max_score", "threshold", "by_block", "scale_change")],
			termination = fit$termination,
			convergence_tolerance = tol,
			message = if (fit$converged) "Converged" else paste0(
				"Stopped (",
				fit$termination,
				") before the convergence criteria were reached."
			)
		),
		eb = list(
			sab = sab,
			Sab0 = ctx$prior$Sab0,
			eta0 = ctx$prior$eta0,
			ab_dynamics = if (!no_ab) .lde_dynamics_record(
				rho_ab, sigma_ab, sigma_ab^2 / (1 - rho_ab^2),
				if (is.null(ev$post$var_s)) NA_real_ else .lde_ab_signal(
					.lde_ar_moments(st$x, st$lev, ev$post, which(!ctx$fz)), rho_ab, sigma_ab^2, ctx$prior$rho_sd
				),
				"ab"
			),
			rho_ab_prior = c(mean = ctx$prior$rho_mean, sd = ctx$prior$rho_sd),
			sigma_ab_prior = c(shape = ctx$prior$shape, scale = ctx$prior$scale),
			levels = list(a = lv$a, b = lv$b),
			# the fitted prior of the static factors' rows
			factor_prior = if (ctx$fmode == "fac") { fp <- hyp$fac; attr(fp, "acc") <- NULL; fp },
			# the rule for the factor prior scale and the sd of its log under the cavity rule
			factor_scale = if (ctx$fmode == "fac") list(
				rule = ctx$fscale,
				s = mean(.lde_fac_scales(hyp$fac)),
				sd_log = if (is.null(fac_scale)) NA_real_ else fac_scale$sd_log,
				# the response of each eigenvalue of an undirected product to that scale, times its sd
				L_scale = if (!is.null(fac_scale$J_L)) fac_scale$J_L * fac_scale$sd_log
			),
			uv_dynamics = if (dyn_uv) .lde_dynamics_record(uvh$rho, sqrt(uvh$s2), uvh$S, NA_real_, "uv", if (!is.null(fit$profile)) fit$profile$grid),
			uv_prior = if (dyn_uv) c(
				rho_mean = ctx$uvp$rho_mean,
				rho_sd = ctx$uvp$rho_sd,
				shape = ctx$uvp$shape,
				scale = ctx$uvp$scale
			),
			uv_kind = if (dyn_uv) ctx$uv_kind,
			t_nu = if (dyn_uv && identical(ctx$uv_kind, "t")) ctx$t_nu,
			restart = .lde_restart_record(ctx, st, if (dyn_uv) fit$profile$grid, isTRUE(fit$converged)),
			effects = c(sender = !ctx$fzm[1L], receiver = !ctx$fzm[2L]),
			beta_pool = if (lay$any) list(
				mode = ctx$beta_pool,
				sigma_share = hb$share,
				rho_mu = hb$mu,
				rho_tau = if (is.null(hb$tau2)) NULL else sqrt(hb$tau2)
			),
			gamma = NULL,
			vcov = vc,
			vcov_cond = vcc,
			centre = eb_centre,
			centre_path = cen$centre_path,
			predictive = if (!nrm) .lde_predictive_record(
				ctx,
				st,
				ev,
				Vc,
				nr,
				nc,
				Tt,
				p,
				st$hyp,
				rho_ab,
				sigma_ab
			),
			se = sqrt(diag(vc)),
			se_path = se_path,
			vcov_path = if (!lay$any) NULL else if (is.null(ve_sens)) Vg else Vg + v_ve * tcrossprod(as.vector(Jg %*% ve_sens$z)),
			# the position in vcov_path of each coefficient (rows) in each period (columns), from which
			# vcov() of a fit with coefficient paths reads the covariance of its coefficient x period cells
			path_index = if (lay$any) matrix(unlist(ctx$thidx), p, Tt, dimnames = list(coef_names, prep$time_names)),
			beta_rho = if (lay$any) stats::setNames(hb$rho, lay$groups) else NULL,
			beta_sigma = if (lay$any) stats::setNames(sqrt(hb$s2), lay$groups) else NULL,
			mu_beta_se = mu_beta_se,
			se_method = if (dyn_uv) "laplace (penalised Fisher information of the paths, levels and coefficients, at the mean-field mean of the positions with the position noise in the weights)" else if (R > 0L) "laplace (penalised Fisher information of the paths, levels, coefficients and positions)" else "laplace (penalised Fisher information of the paths, levels and coefficients)",
			# the estimated hyperparameters whose uncertainty vcov carries (.lde_fac_joint(), .lde_ve_sens());
			# an intercept reported at its variance given the factors (.lde_centre_report()) does not
			# carry the scale, so there the scale is named only when another coefficient does
			vcov_includes = c(
				if (!is.null(fac_scale) && length(fac_scale$J) == ctx$mth && isTRUE(is.finite(fac_scale$var) && fac_scale$var > 0) &&
						(!isTRUE(cen$icpt_cond) || nrow(vc) > 1L)) "factor scale",
				if (!is.null(ve_sens)) "ve",
				character(0)
			),
			coef_prior = ctx$coef_prior,
			coef_separation = coef_sep,
			hyper_gap = ev$cert$scale_change
		),
		meta = list(
			sampler = "dynamic_als",
			algorithm = if (nrm) "dynamic empirical-Bayes smoother of the Gaussian model (AR(1) deviation paths around actor levels, exact posterior given the hyperparameters, EM hyperparameters including the residual variance and the dyadic correlation)" else if (pln) "dynamic empirical-Bayes IRLS of the Poisson-lognormal model (AR(1) deviation paths around actor levels, EM hyperparameters including the variance of the noise, Laplace-marginal coefficients)" else "dynamic empirical-Bayes IRLS (AR(1) deviation paths around actor levels, EM hyperparameters, Laplace-marginal coefficients)",
			uncertainty_available = FALSE,
			approximation_note = paste0(
				"Dynamic empirical-Bayes point estimate: penalised iteratively reweighted least squares (",
				if (nrm) "Gaussian cells with the residual variance as a hyperparameter" else if (pln) "Poisson-lognormal cells with the noise variance as a hyperparameter" else paste0("binary, ", link, " link"),
				") with Gaussian priors on the actor levels and zero-mean AR(1) deviation paths, ",
				"the level covariance estimated by EM from posterior second moments (the persistence and innovation scale of the paths are reported as estimates only where the data carry enough signal to determine them: fit$eb$ab_dynamics), ",
				"and Laplace-marginal coefficients. Posterior draws come from lame() with method = \"mcmc\"."
			)
		)
	))
	# the noise variance of a count or normal fit and its prior
	if (pln || nrm) out$eb[c("ve", "ve_prior")] <- list(ve_hat, ctx$prior$ve_prior)
	# persistence and innovation sd of the moving effects and positions, estimated or held, only where the model
	# has them (the signal of each against its prior is in fit$eb$ab_dynamics, fit$eb$uv_dynamics)
	if (!no_ab) out[c("rho_ab", "sigma_ab")] <- list(rho_ab, sigma_ab)
	if (dyn_uv) out[c("rho_uv", "sigma_uv")] <- list(uvh$rho, sqrt(uvh$s2))
	# dyadic correlation of a directed probit fit (lame_dynamic_als_eb_pair.R), with
	# its score, curvature and sd; .ae_update_response_rho() reads it into VC["rho"]
	if (isTRUE(ctx$dcor)) {
		rs <- if (is.null(ev$rho_step)) 0 else ev$rho_step$rs
		rc <- if (is.null(ev$rho_step)) 0 else ev$rho_step$rc
		rho_d <- unname(hyp$rho_d)
		out$eb$pair <- list(
			rho = rho_d,
			score = rs,
			curvature = -rc,
			sd = if (ctx$pc$n_pairs > 0L) .ae_pair_rho_sd(list(rs = rs, rc = rc), rho_d) else NA_real_,
			n_pairs = ctx$pc$n_pairs,
			quad = if (is.null(ev$wk$pair$K)) NA_integer_ else max(ev$wk$pair$K)
		)
	}
	# dyadic correlation of a directed count panel at the fitted state
	# (lame_dynamic_als_eb_plnpair.R), read into VC["rho"] when overdispersed
	if (!is.null(pair)) {
		out$eb$pair <- list(
			rho = pair$rho,
			score = 0,
			curvature = pair$prec,
			sd = pair$sd,
			n_pairs = pair$n_pairs,
			quad = NA_integer_,
			method = pair$method
		)
	}
	class(out) <- c("lame_dynamic_als", "lame_als", "ame_als")
	out$intercept_level <- "observed"
	out <- .ae_update_response_rho(out, link)
	# a normal fit's dyadic correlation comes from the exact bivariate-normal pair likelihood
	if (nrm && isTRUE(ctx$dcor) && ctx$pc$n_pairs > 0L) {
		rho_d <- unname(hyp$rho_d)
		out$rho_estimation <- list(
			rho = rho_d,
			identified = TRUE,
			n_pairs = ctx$pc$n_pairs,
			boundary = abs(rho_d) >= 0.98,
			sd = out$eb$pair$sd,
			method = "exact bivariate-normal pair likelihood (EM)"
		)
	}
	if (isTRUE(ctx$dcor) && !nrm && is.list(out$rho_estimation)) out$rho_estimation$method <- "Laplace-marginal pair likelihood"
	# standard errors of the effects, their paths, the variance components, the
	# dynamic hyperparameters and the product cells (lame_dynamic_als_eb_se.R)
	out <- .lde_attach_se(out, ctx, st, ev, prep, fac_joint)
	# information about the latent product, withheld below the threshold
	out <- .lde_withhold_product(out)
	out <- .lde_uv_dynamics_signal(out)
	# a weak static product keeps the variational spread of its rows (lame_dynamic_als_eb_se.R)
	out <- .lde_widen_weak_positions(out, .lde_gauge_weights(ctx))
	out
}

# the combinations of the coefficients of a binary or count panel its data do not bound
# (.ae_coef_separation; the centring of the design does not change them): a moving coefficient
# takes one column per period, and a symmetric panel counts a dyad once
.lde_coef_separation <- function(ctx, lay, pln) {
	keep <- if (isTRUE(ctx$sym)) upper.tri(matrix(0, ctx$na, ctx$nb)) else TRUE
	cells <- lapply(seq_len(ctx$Tt), function(t) which(ctx$obs[, , t] & keep))
	dyn <- if (isTRUE(lay$any)) lay$dyn_idx else integer(0)
	stat <- setdiff(seq_len(ctx$pall), dyn)
	sep_d <- do.call(rbind, lapply(seq_len(ctx$Tt), function(t) {
		x <- ctx$Xc[[t]][cells[[t]], , drop = FALSE]
		mv <- matrix(0, nrow(x), length(dyn) * ctx$Tt)
		if (length(dyn)) mv[, (seq_along(dyn) - 1L) * ctx$Tt + t] <- x[, dyn]
		cbind(x[, stat, drop = FALSE], mv)
	}))
	colnames(sep_d) <- c(ctx$names[stat], rep(ctx$names[dyn], each = ctx$Tt))
	.ae_coef_separation(sep_d, unlist(lapply(seq_len(ctx$Tt), function(t) ctx$y[, , t][cells[[t]]])),
		if (pln) "poisson" else "binary")
}

# the coefficient covariance an EB fit reports, from the factorised system's (Vc, reported as vc):
# a directed count panel's dyadic correlation enters it (lame_dynamic_als_eb_plnpair.R), and
# static factors make it marginal over the factors (fac_scale and fac_joint record them)
.lde_report_cov <- function(ctx, st, ev, pair, Vc, vc) {
	fac_scale <- NULL
	fac_joint <- NULL
	# directed count panel: the dyadic correlation enters the coefficient
	# covariance only (lame_dynamic_als_eb_plnpair.R)
	ctx_p <- ctx
	if (!is.null(pair)) ctx_p$pair_info <- list(rho = pair$rho, cvv = pair$cvv)
	if (!is.null(pair) && !identical(ctx$fmode, "fac")) {
		Vc <- .lde_pln_pair_vcov(ctx, st, ev, pair)
		vc <- .lde_report_vcov(ctx, Vc)
	}
	if (identical(ctx$fmode, "fac")) {
		# static factors: coefficient covariance marginal over the factors, with the
		# conditional one beside it
		fv <- .lde_fac_vcov(ctx, st, ev, ctx_p)
		Vc <- fv$vcov
		vc <- .lde_report_vcov(ctx, Vc)
		fac_scale <- fv$scale
		fac_joint <- fv$joint
	}
	list(Vc = Vc, vc = vc, fac_scale = fac_scale, fac_joint = fac_joint)
}

# the additive effects an EB fit reports, on the full actor set: count and binary panels at the
# first-order Laplace posterior mean, centred to mean zero over the actors with the matching
# intercept (.lde_centre_report()), and the coefficient covariances widened by the uncertainty of
# a count panel's ve; cen is the centring's record and fold the variance a folded static product
# adds to the intercept
.lde_report_effects <- function(ctx, prep, st, ev, fac_joint, th, cpath, vc, vcc) {
	nr <- prep$nr; nc <- prep$nc; Tt <- prep$Tt
	na <- ctx$na; nb <- ctx$nb
	sym <- ctx$sym
	pln <- isTRUE(ctx$pln)
	nrm <- isTRUE(ctx$nrm)
	embed_paths <- function(x) {
		a <- matrix(0, nr, Tt, dimnames = list(prep$row_names, prep$time_names))
		b <- matrix(0, nc, Tt, dimnames = list(prep$col_names, prep$time_names))
		a[ctx$ia, ] <- x[seq_len(na), , drop = FALSE]
		b[ctx$ib, ] <- if (sym) x[seq_len(na), , drop = FALSE] else x[na + seq_len(nb), , drop = FALSE]
		list(a = a, b = b)
	}
	embed_levels <- function(l) {
		a <- structure(numeric(nr), names = prep$row_names)
		b <- structure(numeric(nc), names = prep$col_names)
		a[ctx$ia] <- l[seq_len(na)]
		b[ctx$ib] <- if (sym) l[seq_len(na)] else l[na + seq_len(nb)]
		list(a = a, b = b)
	}
	# count and binary panels report paths and levels at the first-order Laplace
	# posterior mean, mode - u / 2 (lame_dynamic_als_eb_pln.R), as the samplers report
	# posterior means; the state stays the mode
	x_rep <- st$x
	lev_rep <- st$lev
	if (!nrm && !is.null(ev$lap$Tcell)) {
		# a binary cell's predictor also carries the posterior variance of the factor product
		ms <- .lde_pln_mean_shift(ctx, ev, if (!pln) .lde_prod_cell_var(ctx, st, fac_joint))
		x_rep <- st$x - 0.5 * ms$x
		lev_rep <- st$lev - 0.5 * ms$lev
		if (any(ctx$fz)) { x_rep[ctx$fz, ] <- 0; lev_rep[ctx$fz] <- 0 }
	}
	ab <- embed_paths(x_rep)
	lv <- embed_levels(lev_rep)
	# effects reported at mean zero over the actors, with the matching intercept
	cen <- .lde_centre_report(ctx, ev, ab, lv, th, cpath, vc, vcc, st = st)
	# the folded grand mean of a directed or undirected static product adds its variance
	# to the intercept's (bipartite fits keep the covariance they had)
	fold <- if (!is.null(fac_joint) && !isTRUE(ctx$bip) && isTRUE(cen$o_shift != 0)) .lde_fold_var(ctx, fac_joint)
	if (!is.null(fold)) cen$vc <- .lde_fold_vcov(cen$vc, fold, cond = isTRUE(cen$icpt_cond), Vc = cen$vcc)
	ab <- cen$ab; lv <- cen$lv; th <- cen$th; cpath <- cen$cpath; vc <- cen$vc; vcc <- cen$vcc
	# a count panel's coefficients carry the uncertainty of ve (delta method, .lde_ve_sens())
	ve_sens <- tryCatch(.lde_ve_sens(ctx, st, ev, moving_icpt = !is.null(cen$d_var_path)), error = .lame_halt_through(function(e) NULL))
	v_ve <- if (is.null(ve_sens)) NA_real_ else tryCatch(.lde_ve_vc(ctx, st, ev, ve_sens), error = .lame_halt_through(function(e) NA_real_))
	if (isTRUE(is.finite(v_ve) && v_ve > 0)) {
		vc <- vc + v_ve * tcrossprod(ve_sens$g)
		vcc <- vcc + v_ve * tcrossprod(ve_sens$g)
	} else ve_sens <- NULL
	list(ab = ab, lv = lv, th = th, cpath = cpath, vc = vc, vcc = vcc, ve_sens = ve_sens, v_ve = v_ve, cen = cen, fold = fold)
}

# the multiplicative term an EB fit reports on the full actor set (less the constant moved into the
# intercept), its factors and their sds under the samplers' names, the time-mean product Omat and
# the reported ranks (a bipartite pair is equal: the entry fits min(R_row, R_col))
.lde_report_factors <- function(ctx, prep, st, cen, R_row, R_col) {
	nr <- prep$nr; nc <- prep$nc; Tt <- prep$Tt
	R <- ctx$R
	sym <- ctx$sym
	# the multiplicative term on the full actor set
	Oarr <- array(0, dim = c(nr, nc, Tt), dimnames = list(prep$row_names, prep$col_names, prep$time_names))
	if (!is.null(st$O)) Oarr[ctx$ia, ctx$ib, ] <- st$O
	# remove the constant moved into the intercept; the predictor is unchanged
	Oarr <- Oarr - cen$o_shift
	rp <- if (prep$bip) .lame_rank_pair(R, R_row, R_col) else c(R, R)
	Rr <- rp[1L]
	Rc <- rp[2L]
	rn_dim <- if (Rr > 0L) paste0(if (prep$bip) "row_dim" else "dim", seq_len(Rr)) else character(0)
	cn_dim <- if (Rc > 0L) paste0(if (prep$bip) "col_dim" else "dim", seq_len(Rc)) else character(0)
	Uout <- Vout <- Lout <- U_sd <- V_sd <- lam_u <- lam_v <- NULL
	if (ctx$fmode == "fac" && sym) {
		# undirected networks report the eigendecomposition of F S F'
		eg <- eigen((st$O[, , 1L] + t(st$O[, , 1L])) / 2, symmetric = TRUE)
		idx <- order(abs(eg$values), decreasing = TRUE)[seq_len(R)]
		Uout <- matrix(0, nr, R, dimnames = list(prep$row_names, rn_dim))
		Uout[ctx$ia, ] <- eg$vectors[, idx, drop = FALSE]
		Vout <- Uout
		Lout <- eg$values[idx]
	} else if (ctx$fmode == "fac") {
		# static factors: variational means in the principal-axis gauge of the product
		rp <- .lde_fac_report(ctx, st$pos)
		Uout <- matrix(0, nr, Rr, dimnames = list(prep$row_names, rn_dim))
		Vout <- matrix(0, nc, Rc, dimnames = list(prep$col_names, cn_dim))
		Uout[ctx$ia, seq_len(R)] <- rp$U; Vout[ctx$ib, seq_len(R)] <- rp$V
	} else if (ctx$fmode == "dynamic") {
		# moving positions: means in the gauge of the time-averaged product, with sds
		rp <- .lde_pos_report(ctx, st$pos)
		Uout <- array(0, dim = c(nr, Rr, Tt), dimnames = list(prep$row_names, rn_dim, prep$time_names))
		Vout <- array(0, dim = c(nc, Rc, Tt), dimnames = list(prep$col_names, cn_dim, prep$time_names))
		# unobserved actors keep the prior sd sqrt(S); bipartite padding columns are zero
		U_sd <- array(0, dim = dim(Uout), dimnames = dimnames(Uout))
		V_sd <- array(0, dim = dim(Vout), dimnames = dimnames(Vout))
		U_sd[, seq_len(R), ] <- sqrt(st$hyp$uv$S); V_sd[, seq_len(R), ] <- sqrt(st$hyp$uv$S)
		Uout[ctx$ia, seq_len(R), ] <- rp$U; Vout[ctx$ib, seq_len(R), ] <- rp$V
		U_sd[ctx$ia, seq_len(R), ] <- rp$U_sd; V_sd[ctx$ib, seq_len(R), ] <- rp$V_sd
		if (sym) Lout <- unname(ctx$sgn)
		if (identical(ctx$uv_kind, "t")) {
			lam_u <- matrix(1, nr, Tt, dimnames = list(prep$row_names, prep$time_names))
			lam_v <- matrix(1, nc, Tt, dimnames = list(prep$col_names, prep$time_names))
			lam_u[ctx$ia, ] <- st$pos$qu$lam
			lam_v[ctx$ib, ] <- st$pos$qv$lam
		}
	}
	# the factors with the samplers' names (R/fast_assemble.R)
	Uout <- .lda_uv_named(Uout, prep$row_names, prep)
	Vout <- .lda_uv_named(Vout, prep$col_names, prep)
	U_sd <- .lda_uv_named(U_sd, prep$row_names, prep)
	V_sd <- .lda_uv_named(V_sd, prep$col_names, prep)
	Omat <- if (ctx$fmode == "none") matrix(
		0,
		nr,
		nc,
		dimnames = list(prep$row_names, prep$col_names)
	) else apply(Oarr, c(1, 2), mean)
	list(
		Oarr = Oarr,
		Rr = Rr,
		Rc = Rc,
		Uout = Uout,
		Vout = Vout,
		Lout = Lout,
		U_sd = U_sd,
		V_sd = V_sd,
		lam_u = lam_u,
		lam_v = lam_v,
		Omat = Omat
	)
}

# the linear predictor, fitted values and residuals of each period on the full actor set
# (unobserved actors keep the prior mean zero; a count or binary fit's working residual is taken at
# the mode), and the working weights W
.lde_report_cells <- function(ctx, prep, ev, cpath, a_mat, b_mat, Oarr, ve_hat, link) {
	nr <- prep$nr; nc <- prep$nc; Tt <- prep$Tt
	sym <- ctx$sym
	pln <- isTRUE(ctx$pln)
	nrm <- isTRUE(ctx$nrm)
	p <- ctx$pall
	# linear predictor on the full actor set; unobserved actors keep the prior mean zero
	des <- .lde_design(prep, sym, seq_len(nr), seq_len(nc))
	EZ <- vector("list", Tt)
	fitted_list <- vector("list", Tt)
	resid_list <- vector("list", Tt)
	W <- array(0, dim = c(nr, nc, Tt))
	for (t in seq_len(Tt)) {
		xt <- matrix(des$X[, , , t], nr * nc, p) %*% cpath[, t]
		ez <- matrix(xt, nr, nc) + outer(a_mat[, t], b_mat[, t], "+") + Oarr[, , t]
		W[ctx$ia, ctx$ib, t] <- ev$wk$w[, , t]
		# a normal fit's residual is read from the data, not the working response
		zz <- if (nrm) ctx$y[, , t] else ev$wk$z[, , t]; zz[!ctx$obs[, , t]] <- NA_real_
		zt <- matrix(NA_real_, nr, nc)
		zt[ctx$ia, ctx$ib] <- zz
		fit_t <- if (nrm) ez else if (pln) exp(ez + ve_hat / 2) else if (identical(link, "probit")) stats::pnorm(ez) else stats::plogis(ez)
		if (!prep$bip && nr == nc) {
			diag(ez) <- NA_real_
			diag(fit_t) <- NA_real_
		}
		dimnames(ez) <- list(prep$row_names, prep$col_names)
		dimnames(fit_t) <- list(prep$row_names, prep$col_names)
		EZ[[t]] <- ez
		fitted_list[[t]] <- fit_t
		# a count or binary fit's working residual is taken at the mode, where it was formed
		if (!nrm) {
			et <- matrix(NA_real_, nr, nc)
			et[ctx$ia, ctx$ib] <- ev$eta[, , t]
			r <- zt - et
		} else r <- zt - ez
		dimnames(r) <- list(prep$row_names, prep$col_names)
		resid_list[[t]] <- r
	}
	names(EZ) <- names(fitted_list) <- names(resid_list) <- prep$time_names
	dimnames(W) <- list(prep$row_names, prep$col_names, prep$time_names)
	list(EZ = EZ, fitted_list = fitted_list, resid_list = resid_list, W = W)
}

# the signal per loading of the latent product of a dynamic fit (the weighted
# squared double-centred product over the noise variance and the loadings, as in
# .ae_gauss_information) in fit$eb$information; a product below its threshold is
# reported with its cell errors and noted in fit$eb$product_weak
.lde_withhold_product <- function(out) {
	R <- out$R
	P <- out$UVPM
	nrm <- identical(out$family, "normal")
	ve <- if (nrm) out$VC[["ve"]] else 1
	if (is.null(R) || R < 1L || is.null(P) || !is.finite(ve) || ve <= 0) return(out)
	Pa <- if (length(dim(P)) == 3L) P else array(P, c(dim(P), out$n_time))
	# the observed cells of each period (a residual is formed where the response is observed), and the cells that
	# count for the signal: those, and on a one-mode network the diagonal of an actor with an observed cell in
	# the period, as in a static fit (.ae_signal_periods)
	one_mode <- !identical(out$mode, "bipartite")
	rl <- out$residuals
	seen <- lapply(seq_len(dim(Pa)[3L]), function(t) {
		r <- if (is.list(rl) && length(rl) >= t) rl[[t]] else if (length(dim(rl)) == 3L && dim(rl)[3L] >= t) rl[, , t]
		if (is.null(r) || !identical(dim(r), dim(Pa)[1:2])) matrix(TRUE, dim(Pa)[1L], dim(Pa)[2L]) else is.finite(r)
	})
	# cell information: 1 / ve for a normal response, the working Fisher weight otherwise
	Wa <- if (nrm) NULL else out$obs_weights
	signal <- sum(vapply(seq_len(dim(Pa)[3L]), function(t) {
		x <- Pa[, , t]
		x <- x - rowMeans(x) - rep(colMeans(x), each = nrow(x)) + mean(x)
		if (is.null(Wa)) sum(.ae_signal_periods(seen[[t]], one_mode) * x^2) else sum(Wa[, , t] * x^2, na.rm = TRUE)
	}, 0))
	moving <- isTRUE(out$dynamic_uv)
	# the loadings the data reach: moving positions have one set for every period an actor has an observed cell
	# in (a period without data, or an actor away for a period, was counted before and lowered the signal per
	# loading of the others), static factors one set
	per_side <- function(m) vapply(seen, function(o) sum(apply(o, m, any)), 0)
	n_sets <- if (!moving) {
		if (isTRUE(out$symmetric)) nrow(Pa) else nrow(Pa) + ncol(Pa)
	} else if (isTRUE(out$symmetric)) {
		sum(vapply(seen, function(o) sum(apply(o, 1L, any) | apply(o, 2L, any)), 0))
	} else sum(per_side(1L)) + sum(per_side(2L))
	loadings <- (if (identical(out$mode, "bipartite")) max(
		.ae_default(out$R_row, R),
		.ae_default(out$R_col, R)
	) else R) * max(n_sets, 1)
	thr <- if (!nrm) .lde_glm_product_threshold else if (moving) .lde_moving_product_threshold else .ae_product_threshold
	info <- c(signal = signal, loadings = loadings, per_loading = signal / (ve * loadings), threshold = thr)
	if (!nrm) info <- c(info, signal_per_loading = signal / loadings)
	out$eb$information <- info
	out <- .lde_withhold_intercept(out, moving)
	# a product below the threshold is reported with its cell errors (product cells
	# covered 0.95 of simulated weak normal panels with moving positions and 0.92 with
	# static factors, binary ones 0.97 and 0.93, count ones with moving positions
	# 0.94)
	if (is.finite(info[["per_loading"]]) && info[["per_loading"]] < thr &&
			!isFALSE(getOption("lame.eb_withhold_product", TRUE))) {
		out$eb$product_weak <- list(per_loading = info[["per_loading"]], threshold = thr, moving = moving)
		return(out)
	}
	out
}

# signal per loading of a period below which the moving positions of a dynamic
# normal fit are reported as weak, calibrated against the products of lame()
.lde_moving_product_threshold <- 1.3

# signal per loading below which the latent product of a dynamic binary or count
# fit is reported as weak (static factors and moving positions), calibrated against lame()
.lde_glm_product_threshold <- 0.7

# signal per loading from which the static intercept of a dynamic binary fit with
# static factors is withheld: the intercept compensates the shrinkage of the
# variational posterior and sits below the sampler's
.lde_binary_intercept_threshold <- 1.5

# withhold the static intercept of a dynamic binary fit with static factors above
# the threshold; fit$eb$intercept_withheld keeps the values internal computations
# use. an intercept path (dynamic_ab or dynamic_beta) is kept: per period it stays
# within about one posterior sd of lame()'s at any signal
.lde_withhold_intercept <- function(out, moving) {
	info <- out$eb$information
	icpt_path <- isTRUE(out$beta_dynamic_mask["intercept"])
	if (isFALSE(getOption("lame.eb_withhold_intercept", TRUE)) || !identical(out$family, "binary") || isTRUE(moving) ||
			icpt_path ||
			is.null(info) || !"signal_per_loading" %in% names(info) || !isTRUE(
				is.finite(info[["signal_per_loading"]])
			) ||
			info[["signal_per_loading"]] < .lde_binary_intercept_threshold || !"intercept" %in% names(out$coefficients)) {
		return(out)
	}
	top <- c("mu", "coef_path", "beta_dynamic_per_t", "BETA", "coefficients")
	ebs <- c("vcov", "vcov_cond", "se", "se_path", "vcov_path")
	means <- list(top = out[intersect(top, names(out))], eb = out$eb[intersect(ebs, names(out$eb))])
	for (k in names(means$top)) out[[k]] <- .lde_intercept_na(out[[k]])
	for (k in names(means$eb)) out$eb[[k]] <- .lde_intercept_na(out$eb[[k]])
	out$eb$intercept_withheld <- list(
		reason = "the intercept is not reproduced by the variational posterior of the static factors at this signal",
		per_loading = info[["signal_per_loading"]],
		threshold = .lde_binary_intercept_threshold,
		family = out$family,
		means = means
	)
	out
}

# a vector, matrix or array with the intercept's elements, rows and columns set to NA;
# a coefficient array (draw x coefficient x period) has its intercept slice set to NA
.lde_intercept_na <- function(x) {
	if (is.null(x)) return(x)
	if (length(dim(x)) == 3L) {
		k <- which(dimnames(x)[[2L]] == "intercept")
		if (length(k)) x[, k, ] <- NA_real_
	} else if (is.matrix(x)) {
		r <- which(rownames(x) == "intercept"); cc <- which(colnames(x) == "intercept")
		if (length(r)) x[r, ] <- NA_real_
		if (length(cc)) x[, cc] <- NA_real_
	} else if (!is.null(names(x))) {
		x[names(x) == "intercept"] <- NA_real_
	}
	x
}

# restore the withheld intercept values for internal computations
.lde_intercept_restore <- function(object) {
	iw <- object$eb$intercept_withheld
	if (is.null(iw) || is.null(iw$means)) return(object)
	for (k in names(iw$means$top)) object[[k]] <- iw$means$top[[k]]
	for (k in names(iw$means$eb)) object$eb[[k]] <- iw$means$eb[[k]]
	object
}

# the sentence print() and summary() give for a withheld intercept
.lde_intercept_withheld_text <- function(iw) {
	paste0(
		"The intercept is withheld (NA, with its standard error and covariances, also in {.code fit$coef_path} and {.code fit$BETA}): at ",
		signif(iw$per_loading, 2),
		" units of signal per loading (the threshold is ",
		iw$threshold,
		") the variational posterior of the static factors ",
		"shrinks the linear predictor and the intercept compensates, so that it sits below the sampler's. Fitted values, predictions and residuals ",
		"carry it; the slopes are reported as usual ({.code fit$eb$intercept_withheld})."
	)
}

# the entry point

# warm start from a previous fit's trajectories: the coefficients and the active
# actors' paths, when they fit this problem
.lde_start_state <- function(ctx, start) {
	st <- .lde_init(ctx)
	if (!is.list(start)) return(st)
	cf <- start$coefficients
	if (!ctx$beta$any && is.numeric(cf) && !is.null(names(cf)) && all(ctx$names %in% names(cf)) &&
			all(is.finite(cf[ctx$names]))) {
		th <- unname(cf[ctx$names])
		# written for the covariates as given: carried to the design the fit works on
		th[1L] <- th[1L] + sum(ctx$centre[-1L] * th[-1L])
		st$theta <- th * ctx$scale
	}
	# undo the reporting centring to return to the iteration's parametrisation
	ce <- start$eb$centre
	if (!(is.numeric(ce) && length(ce) %in% 2:3 && all(is.finite(ce)))) ce <- c(a = 0, b = 0, o = 0)
	if (length(ce) == 2L) ce <- c(ce, o = 0)
	ap <- if (is.null(start$a_path)) start$a_dynamic else start$a_path
	bp <- if (is.null(start$b_path)) start$b_dynamic else start$b_path
	if (is.matrix(ap) && is.matrix(bp) && ncol(ap) == ctx$Tt && ncol(bp) == ctx$Tt &&
			nrow(ap) == ctx$nr && nrow(bp) == ctx$nc && all(is.finite(ap)) && all(is.finite(bp))) {
		# a moving intercept took each period's mean of the effects
		cp <- start$eb$centre_path
		if (!(is.matrix(cp) && ncol(cp) == ctx$Tt && all(is.finite(cp)))) cp <- matrix(0, 2L, ctx$Tt)
		st$x <- rbind(
			sweep(ap[ctx$ia, , drop = FALSE] + ce[["a"]], 2L, cp[1L, ], "+"),
			if (ctx$sym) NULL else sweep(bp[ctx$ib, , drop = FALSE] + ce[["b"]], 2L, cp[2L, ], "+")
		)
		if (!ctx$beta$any) st$theta[1L] <- st$theta[1L] - sum(ce)
		st$lev <- rowMeans(st$x)
		# the levels of an empirical-Bayes fit, when present
		la <- start$a_level; lb <- start$b_level
		if (is.numeric(la) && is.numeric(lb) && length(la) == ctx$nr && length(lb) == ctx$nc &&
				all(is.finite(la)) && all(is.finite(lb))) {
			st$lev <- c(la[ctx$ia] + ce[["a"]], if (ctx$sym) NULL else lb[ctx$ib] + ce[["b"]])
		}
		# variance components of an empirical-Bayes fit of the same kind
		eb <- start$eb
		if (!isTRUE(ctx$static_ab) && is.list(eb) && is.matrix(eb$sab) && all(dim(eb$sab) == 2L) &&
				all(is.finite(eb$sab)) && is.list(eb$ab_dynamics) && isTRUE(is.finite(eb$ab_dynamics$persistence)) &&
				abs(eb$ab_dynamics$persistence) < 0.99 && isTRUE(is.finite(eb$ab_dynamics$innovation_sd)) &&
				eb$ab_dynamics$innovation_sd > 0 && all(
					eigen(eb$sab, only.values = TRUE)$values > 0
				)) {
			st$hyp$sab <- if (identical(ctx$kind, "directed")) eb$sab else diag(diag(eb$sab), 2L)
			st$hyp$rho <- eb$ab_dynamics$persistence
			st$hyp$s2 <- eb$ab_dynamics$innovation_sd^2
		}
		# noise variance of an empirical-Bayes count fit
		if (isTRUE(ctx$vehyp) && is.list(eb) && is.numeric(eb$ve) && length(eb$ve) == 1L && is.finite(eb$ve) && eb$ve > 0) st$hyp$ve <- eb$ve
	}
	.lde_start_restart(ctx, st, start)
}

# signature of the problem a restart record belongs to
.lde_signature <- function(ctx) {
	lay <- ctx$beta
	list(
		kind = ctx$kind,
		na = ctx$na,
		nb = ctx$nb,
		Tt = ctx$Tt,
		R = ctx$R,
		fmode = ctx$fmode,
		uv_kind = ctx$uv_kind,
		t_nu = if (identical(ctx$uv_kind, "t")) ctx$t_nu,
		fscale = if (identical(ctx$fmode, "fac")) ctx$fscale,
		dcor = if (isTRUE(ctx$dcor)) TRUE,
		names = ctx$names,
		mth = ctx$mth,
		dyn_idx = lay$dyn_idx,
		beta_kind = lay$kind,
		beta_pool = ctx$beta_pool,
		link = ctx$link,
		coef_prior = ctx$coef_prior,
		static_ab = isTRUE(ctx$static_ab),
		fz = ctx$fz,
		ia = ctx$ia,
		ib = ctx$ib,
		# the unit the constant coefficients are in (.lde_coef_design)
		unit = if (isTRUE(ctx$moved)) list(ctx$centre, ctx$scale)
	)
}

# the part of the final state the reported quantities do not determine exactly
# (coefficient states, hyperparameters, the latent block in the iteration's gauge);
# a converged refit of the same problem starts at its fixed point
.lde_restart_record <- function(ctx, st, search = NULL, converged = TRUE) {
	rec <- list(signature = .lde_signature(ctx), theta = st$theta, hyp = st$hyp, converged = converged)
	# count fits keep the mode and the cell variances the next noise update reads
	if (isTRUE(ctx$vehyp)) {
		rec[c("x", "lev", "vcell", "cvpair", "dshift")] <- list(st$x, st$lev, st$vcell, st$cvpair, st$dshift)
		# and the tail rate of the noise variance iteration (.lde_tail())
		rec["ve_rate"] <- list(st$ve_rate)
	} else {
		# binary fits report the paths' posterior means: the record keeps the mode
		rec[c("x", "lev")] <- list(st$x, st$lev)
	}
	if (ctx$fmode %in% c("dynamic", "fac")) {
		slim <- function(qs) list(mean = qs$mean, sig = qs$sig, cl = qs$cl, lam = qs$lam)
		rec$pos <- list(qu = slim(st$pos$qu), qv = slim(st$pos$qv))
		rec$sgn <- ctx$sgn
		# the position-scale search that led here (a diagnostic)
		rec$search <- search
	}
	rec
}

# seed the state from a restart record of the same problem; the record wins over
# the reported fields it covers (drop `eb$restart` to edit them)
.lde_start_restart <- function(ctx, st, start) {
	rs <- if (is.list(start$eb)) start$eb$restart
	if (!is.list(rs) || !identical(rs$signature, .lde_signature(ctx))) return(st)
	# a restart from the record of a returned fit, whose coefficients settled when it was made
	st$restart <- TRUE
	fin <- function(x) is.numeric(x) && all(is.finite(x))
	if (fin(rs$theta) && length(rs$theta) == ctx$mth) st$theta <- rs$theta
	hy <- rs$hyp
	if (is.list(hy) && is.matrix(hy$sab) && all(dim(hy$sab) == 2L) && fin(hy$sab) && fin(hy$s2) && fin(hy$rho) &&
			(!isTRUE(ctx$vehyp) || (fin(hy$ve) && hy$ve > 0))) {
		st$hyp <- hy
		if (fin(rs$x) && identical(dim(rs$x), dim(st$x)) && fin(rs$lev) && length(rs$lev) == length(st$lev)) {
			st$x <- rs$x
			st$lev <- rs$lev
			if (isTRUE(ctx$vehyp)) {
				if (fin(rs$vcell) && identical(dim(rs$vcell), dim(ctx$y))) st$vcell <- rs$vcell
				if (fin(rs$cvpair)) st$cvpair <- rs$cvpair
				if (fin(rs$dshift) && identical(dim(rs$dshift), dim(ctx$y))) st$dshift <- rs$dshift
				if (fin(rs$ve_rate) && length(rs$ve_rate) == 1L) st$ve_rate <- rs$ve_rate
				# only a converged record counts as stationary
				if (!ctx$fmode %in% c("dynamic", "fac")) st$seeded <- isTRUE(rs$converged)
			}
		}
	}
	if (ctx$fmode %in% c("dynamic", "fac") && is.list(rs$pos) && is.list(
		if (ctx$fmode == "dynamic") st$hyp$uv else rs$hyp$fac
	)) {
		Tp <- if (ctx$fmode == "fac") 1L else ctx$Tt
		ok <- function(qs, n) is.list(qs) && identical(dim(qs$mean), c(n, ctx$R, Tp)) &&
			identical(dim(qs$sig), c(ctx$R, ctx$R, n, Tp)) && fin(qs$mean) && fin(qs$sig) && fin(qs$cl) &&
			(if (identical(ctx$uv_kind, "t")) is.matrix(qs$lam) && identical(dim(qs$lam), c(n, ctx$Tt)) && fin(qs$lam) && all(qs$lam > 0) else is.null(qs$lam))
		if (ok(rs$pos$qu, ctx$na) && ok(rs$pos$qv, ctx$nb)) {
			st$pos <- rs$pos
			if (ctx$fmode == "fac") {
				st$hyp$fac <- rs$hyp$fac
				if (ctx$sym) st$sgn <- rs$sgn
				if (ctx$sym) ctx$sgn <- rs$sgn
			}
			st <- .lde_pos_put_product(ctx, st)
			# only a converged record counts as stationary
			st$seeded <- isTRUE(rs$converged)
			st$search <- rs$search
			if (ctx$sym) st$sgn <- rs$sgn
		}
	}
	st
}


# the opening lines of a verbose dynamic fit
.lde_report_open <- function(prep, ctx) {
	cli::cli_h3("Dynamic empirical-Bayes ALS fit")
	shown <- .ae_orient_dims(prep$nr, prep$nc)
	cli::cli_text("Network: {shown[1]} x {shown[2]}, {prep$Tt} time slices; {ctx$q} actor effects with AR(1) deviation paths")
	if (isTRUE(ctx$dcor)) cli::cli_text("Dyadic correlation: the {ctx$pc$n_pairs} dyad-periods observed in both directions are bivariate {if (isTRUE(ctx$nrm)) 'normal' else 'probit'} pairs")
}

# the closing line of a verbose dynamic fit
.lde_report_close <- function(run, fit, finished) {
	run_text <- paste0(run$passes, " pass", if (run$passes == 1L) "" else "es", " over ", run$inner_fits, " inner fit", if (run$inner_fits == 1L) "" else "s")
	if (finished) {
		cli::cli_alert_success("Dynamic empirical-Bayes ALS converged: {run_text} (the last stage took {fit$iterations} iteration{?s}).")
	} else {
		cli::cli_alert_danger("Dynamic empirical-Bayes ALS stopped ({if (isTRUE(run$exhausted)) 'pass budget' else fit$termination}) without reaching its convergence criterion: {run_text}.")
	}
}

# the dyadic correlation of a directed count panel at the fitted state, or NULL
.lde_pair_stage_safe <- function(ctx, fit) {
	tryCatch(.lde_pln_pair_stage(ctx, fit), error = .lame_halt_through(function(e) {
		cli::cli_warn(
			c(
				"The dyadic correlation of the counts could not be computed; the cells of a dyad are treated as independent.",
				"x" = conditionMessage(e)
			),
			class = "lame_als_pair"
		)
		NULL
	}))
}

# the record of a fit certified when its passes ran out
.lde_limit_record <- function(out, fit, run) {
	tr <- out$diagnostics$convergence_trace
	nt <- if (is.data.frame(tr)) nrow(tr) else 0L
	list(
		iterations = run$passes,
		budget = run$budget,
		max_score = out$diagnostics$stationarity$max_score,
		threshold = out$diagnostics$stationarity$threshold,
		merit_fall_10 = if (nt > 10L) tr$merit[nt - 10L] / tr$merit[nt] else NA_real_,
		tail_retries = .ae_default(fit$tail_retries, 0L)
	)
}

# the record of a fit whose position-scale minimiser is at the upper edge
.lde_edge_record <- function(out, ctx, fit, run, max_iter, rg, family, link) {
	list(
		rank = ctx$R,
		stage = "position-scale search",
		termination = "scale edge",
		iterations = fit$iterations,
		passes = run$passes,
		inner_fits = run$inner_fits,
		budget = run$budget,
		max_iter = max_iter,
		range = rg,
		separated = if (identical(family, "binary")) .ae_separated_cells(out, link) else NA_integer_,
		dcor_reached = TRUE
	)
}


# a side's rank one step down: one less, never above the rank R1 of the interaction (a side at zero takes
# the interaction with it)
.lde_rank_down <- function(Rs, R1) {
	if (is.null(Rs)) return(NULL)
	min(max(as.integer(Rs) - 1L, 0L), as.integer(R1))
}

# factor columns of a dynamic fast fit that carry no product: in every period every cell of the column's part
# of the product below .ae_zero_product times `unit` (the sd of a normal response, 1 where the link fixes the
# scale), the static rule (.ae_zero_columns). Positions that move are n x R x T; a symmetric fit's L scales its
# columns; a two-mode fit's product is U G V', and a column of either side whose part is empty counts, among the
# min(R_row, R_col) pairs G joins
.lde_zero_columns <- function(out, unit) {
	U <- out$U; V <- out[["V"]]
	if (is.null(U) || is.null(V)) return(logical(0))
	cube <- function(M) if (length(dim(M)) == 3L) M else array(M, c(dim(as.matrix(M)), 1L))
	U <- cube(U); V <- cube(V)
	G <- out$G
	Tt <- dim(U)[3L]
	big <- function(x) max(abs(x), 0, na.rm = TRUE)
	if (is.null(G)) {
		mag <- vapply(seq_len(dim(U)[2L]), function(k) max(vapply(seq_len(Tt), function(t) big(U[, k, t]) * big(V[, k, t]), 0)), 0)
		if (!is.null(out$L) && length(out$L) == length(mag)) mag <- mag * abs(as.numeric(out$L))
	} else {
		G <- as.matrix(G)
		at <- function(M, t) matrix(M[, , min(t, dim(M)[3L])], dim(M)[1L])
		mag_u <- vapply(seq_len(dim(U)[2L]), function(k) max(vapply(seq_len(Tt), function(t) big(U[, k, t]) * big(at(V, t) %*% G[k, ]), 0)), 0)
		mag_v <- vapply(seq_len(dim(V)[2L]), function(k) max(vapply(seq_len(Tt), function(t) big(V[, k, t]) * big(at(U, t) %*% G[, k]), 0)), 0)
		# G pairs column k of one side with column k of the other; a side with more columns than the other
		# has columns G leaves at zero by construction, which are not judged
		m <- min(length(mag_u), length(mag_v))
		zu <- is.finite(mag_u[seq_len(m)]) & mag_u[seq_len(m)] < .ae_zero_product * unit
		zv <- is.finite(mag_v[seq_len(m)]) & mag_v[seq_len(m)] < .ae_zero_product * unit
		return(zu | zv)
	}
	is.finite(mag) & mag < .ae_zero_product * unit
}

# the dynamic empirical-Bayes fit of lame_dynamic_als(): context, reweighting
# loop and fitted object
.lde_dynamic_fit <- function(
	prep,
	family,
	mode,
	symmetric,
	link,
	prior,
	max_iter,
	tol,
	verbose,
	seed,
	call,
	call_args,
	start = NULL,
	start_jitter = 0,
	stability = "none",
	coef_prior = "mcmc",
	R = 0L,
	beta_mask = NULL,
	beta_kind = "ar1",
	dynamic_ab = TRUE,
	rvar = TRUE,
	cvar = TRUE,
	R_row = NULL,
	R_col = NULL,
	beta_pool = "none",
	dynamic_uv = FALSE,
	dynamic_uv_kind = "ar1",
	dcor = FALSE,
	beta_kind_by_block = NULL,
	retire_inform = TRUE,
	fac_start = NULL
) {
	# the pair quadrature cache belongs to one fit
	.lde_pair_reset()
	on.exit(.lde_pair_reset(), add = TRUE)
	ctx <- .lde_context(
		prep,
		symmetric,
		link,
		prior,
		coef_prior = coef_prior,
		R = R,
		beta_mask = beta_mask,
		beta_kind = beta_kind,
		dynamic_ab = dynamic_ab,
		rvar = rvar,
		cvar = cvar,
		beta_pool = beta_pool,
		dynamic_uv = dynamic_uv,
		dynamic_uv_kind = dynamic_uv_kind,
		dcor = dcor,
		beta_kind_by_block = beta_kind_by_block
	)
	if (!is.null(fac_start)) ctx$fac_start <- fac_start
	if (verbose) .lde_report_open(prep, ctx)
	# a moving coefficient whose covariate lies far from zero (R/design_centre.R), said once per fit
	if (isTRUE(retire_inform) && is.null(fac_start) && !is.null(ctx$far_zero)) .lame_inform_far_zero(ctx$far_zero$mom, ctx$far_zero$moving)
	st0 <- .lde_start_state(ctx, start)
	if (start_jitter > 0) {
		set.seed(seed)
		st0$theta <- st0$theta + stats::rnorm(length(st0$theta), 0, start_jitter / 5)
		st0$x <- st0$x + matrix(stats::rnorm(length(st0$x), 0, start_jitter), nrow(st0$x))
	}
	# every stage of the fit spends passes from one budget, .lde_budget_factor * max_iter
	run_prev <- .lde_run_open(.lde_budget_factor * max_iter, verbose)
	run <- NULL
	fit <- tryCatch(
		.lde_fit(
			ctx,
			st0,
			max_iter = max_iter,
			tol = tol,
			jitter = start_jitter,
			progress = verbose
		),
		finally = {
			run <- .lde_run_record()
			.lde_run_close(run_prev)
		}
	)
	ctx <- fit$ctx
	# a fit is finished when it converged and any position-scale search found an
	# interior minimiser; a search cut by the pass budget has no edge to report
	edge <- isTRUE(fit$profile$at_edge) && !isTRUE(run$exhausted)
	unsettled <- isTRUE(fit$profile$unsettled) || isTRUE(run$exhausted)
	finished <- isTRUE(fit$converged) && !edge && !unsettled
	if (verbose) .lde_report_close(run, fit, finished)
	# directed count panel: the dyadic correlation at the fitted state
	if (!edge && isTRUE(ctx$pair_stage)) {
		fit$pair <- .lde_pair_stage_safe(ctx, fit)
	}
	out <- .lde_as_fit(
		prep,
		ctx,
		fit,
		call,
		mode,
		symmetric,
		link,
		tol,
		R_row = R_row,
		R_col = R_col
	)
	out$als_refit <- list(
		fitter = "lame_dynamic_als",
		args = call_args[setdiff(names(call_args), c("Y", "Xdyad", "call"))],
		seed = seed
	)
	# a fit whose empirical-Bayes equations are certified when the passes run out is
	# returned: only the tail of a scalar hyperparameter was still moving
	certified <- isTRUE(out$diagnostics$stationarity$pass)
	if (!finished && !edge && !unsettled && certified) {
		out$eb$iteration_limit <- .lde_limit_record(out, fit, run)
		finished <- TRUE
	}
	out$eb$passes <- run[c("passes", "inner_fits", "budget")]
	# a search whose minimiser is at an edge of the scales searched does not identify the scale;
	# a fit that did not settle is returned at its last iterate with a warning
	# a minimiser at an edge of the scales searched (the search extends its range to fixed bounds first):
	# at the lower edge the positions carry nothing the panel resolves, and the fit retires to rank R - 1,
	# as the static route retires a column; at the upper edge they reproduce the panel, and the edge fit
	# is returned with the warning of an unsettled fit and its count of separated cells
	if (!finished && edge) {
		pr <- fit$profile
		rg <- pr$range
		lower_edge <- is.finite(pr$S) && length(rg) == 2L && pr$S < sqrt(rg[1L] * rg[2L])
		if (lower_edge) {
			R1 <- as.integer(R) - 1L
			refit <- .lde_dynamic_fit(
				prep, family, mode, symmetric, link, prior, max_iter, tol, verbose, seed, call, call_args,
				start = NULL, start_jitter = start_jitter,
				stability = stability, coef_prior = coef_prior, R = R1, beta_mask = beta_mask, beta_kind = beta_kind,
				dynamic_ab = dynamic_ab, rvar = rvar, cvar = cvar,
				R_row = .lde_rank_down(R_row, R1), R_col = .lde_rank_down(R_col, R1),
				beta_pool = beta_pool, dynamic_uv = isTRUE(dynamic_uv) && R1 > 0L, dynamic_uv_kind = dynamic_uv_kind,
				dcor = dcor, beta_kind_by_block = beta_kind_by_block, retire_inform = FALSE
			)
			prev <- refit$eb$retirement
			step <- list(rank = as.integer(R), reason = "scale edge", stage = "position-scale search", termination = "lower edge", iterations = fit$iterations)
			refit$eb$retirement <- list(
				requested_rank = as.integer(R),
				effective_rank = as.integer(.ae_default(prev$effective_rank, R1)),
				steps = c(list(step), prev$steps)
			)
			refit$R_requested <- as.integer(R)
			if (isTRUE(retire_inform)) .ae_inform_retirement(refit$eb$retirement, family)
			return(refit)
		}
	}
	# factor columns that carry no product (.lde_zero_columns): the fit is not the fit of its rank, as on the
	# static route (.ae_retire_columns). The empty columns keep a share of the factor variance and shrink the
	# columns left (a binary panel of true rank 1: the product's sd 0.55 at rank 1, 0.35 at rank 2, 0.10 at
	# rank 5), so the next rank down is fitted, one rank at a time, and a fit that keeps k columns is the
	# direct fit of rank k
	zero <- if (as.integer(R) > 0L) .lde_zero_columns(out, if (identical(family, "normal")) max(stats::sd(c(prep$Yarr), na.rm = TRUE), .Machine$double.eps) else 1)
	# static factors started at the shrunk start can fall into the null fixed point of the product on a panel
	# whose product the sampler and the static route find (a binary panel of 12 actors: product sd 0.26 by
	# both, 0 from the shrunk start, 0.25 from the unshrunk one), so such a fit is run once more from the
	# unshrunk start before a column is retired (moving positions start from their scale search instead)
	if (any(zero) && is.null(fac_start) && is.null(start) && !isTRUE(dynamic_uv)) {
		return(.lde_dynamic_fit(
			prep, family, mode, symmetric, link, prior, max_iter, tol, verbose, seed, call, call_args,
			start = NULL, start_jitter = start_jitter,
			stability = stability, coef_prior = coef_prior, R = R, beta_mask = beta_mask, beta_kind = beta_kind,
			dynamic_ab = dynamic_ab, rvar = rvar, cvar = cvar, R_row = R_row, R_col = R_col,
			beta_pool = beta_pool, dynamic_uv = dynamic_uv, dynamic_uv_kind = dynamic_uv_kind,
			dcor = dcor, beta_kind_by_block = beta_kind_by_block, retire_inform = retire_inform,
			fac_start = 2 * .lde_fac_start_scale
		))
	}
	if (any(zero)) {
		R1 <- as.integer(R) - 1L
		refit <- .lde_dynamic_fit(
			prep, family, mode, symmetric, link, prior, max_iter, tol, verbose, seed, call, call_args,
			start = NULL, start_jitter = start_jitter,
			stability = stability, coef_prior = coef_prior, R = R1, beta_mask = beta_mask, beta_kind = beta_kind,
			dynamic_ab = dynamic_ab, rvar = rvar, cvar = cvar,
			R_row = .lde_rank_down(R_row, R1), R_col = .lde_rank_down(R_col, R1),
			beta_pool = beta_pool, dynamic_uv = isTRUE(dynamic_uv) && R1 > 0L, dynamic_uv_kind = dynamic_uv_kind,
			dcor = dcor, beta_kind_by_block = beta_kind_by_block, retire_inform = FALSE
		)
		prev <- refit$eb$retirement
		step <- list(
			rank = as.integer(R), column = which(zero), share = 0, stage = "variational refinement",
			termination = if (isTRUE(fit$converged)) "converged" else "iteration limit", iterations = fit$iterations,
			to = R1, reason = "no product"
		)
		refit$eb$retirement <- list(
			requested_rank = as.integer(R),
			effective_rank = as.integer(.ae_default(prev$effective_rank, R1)),
			steps = c(list(step), prev$steps)
		)
		refit$R_requested <- as.integer(R)
		if (isTRUE(retire_inform)) .ae_inform_retirement(refit$eb$retirement, family)
		return(refit)
	}
	if (!finished && edge) {
		rg <- fit$profile$range
		out$eb$unsettled <- .lde_edge_record(out, ctx, fit, run, max_iter, rg, family, link)
		.lde_warn_unsettled(out$eb$unsettled)
		finished <- TRUE
	}
	if (!finished) {
		out$eb$unsettled <- .lde_unsettled_record(fit, ctx, run, max_iter, unsettled)
		.lde_warn_unsettled(out$eb$unsettled)
	}
	# a withheld static intercept is fitted as a path instead (rw1 among ar1
	# blocks, as the dynamic_ab rule adds it), which is reported at any signal
	if (!is.null(out$eb$intercept_withheld) && "intercept" %in% ctx$names &&
			!isTRUE(getOption("lame.eb_intercept_path_off", FALSE))) {
		# with no other moving coefficient the whole layout is rw1, as in lame()
		lone <- !isTRUE(ctx$beta$any)
		mask1 <- if (lone) ctx$names == "intercept" else as.logical(beta_mask)
		mask1[ctx$names == "intercept"] <- TRUE
		kind0 <- if (lone) "rw1" else beta_kind
		kind1 <- c(beta_kind_by_block, intercept = if (identical(kind0, "ar1")) "rw1" else kind0)
		kind1 <- kind1[!duplicated(names(kind1), fromLast = TRUE)]
		if (lone) kind1 <- NULL
		beta_kind <- kind0
		refit <- tryCatch(
			.lde_dynamic_fit(
				prep, family, mode, symmetric, link, prior, max_iter, tol, FALSE, seed, call, call_args,
				start = start, start_jitter = start_jitter,
				stability = "none", coef_prior = coef_prior, R = R, beta_mask = mask1, beta_kind = beta_kind,
				dynamic_ab = dynamic_ab, rvar = rvar, cvar = cvar, R_row = R_row, R_col = R_col,
				beta_pool = beta_pool, dynamic_uv = dynamic_uv, dynamic_uv_kind = dynamic_uv_kind,
				dcor = dcor, beta_kind_by_block = kind1, fac_start = fac_start
			),
			error = .lame_halt_through(function(e) NULL)
		)
		if (!is.null(refit) && is.null(refit$eb$intercept_withheld) && all(is.finite(refit$eb$se))) {
			refit$eb$intercept_path <- list(
				reason = "the static intercept is not reproduced by the variational posterior of the static factors at this signal",
				kind = if (is.null(kind1)) "rw1" else kind1[["intercept"]],
				per_loading = out$eb$intercept_withheld$per_loading,
				threshold = out$eb$intercept_withheld$threshold
			)
			out <- refit
		}
	}
	if (!identical(stability, "none")) {
		out$stability <- .lda_dynamic_stability(
			out,
			starts = stability,
			seed = seed,
			call_args = call_args
		)
	}
	out
}

# printing

# the lines a dynamic empirical-Bayes fit adds to print() and summary()
# the sentence on the persistence and innovation scale of an AR(1) law: the values as estimates when the
# data carry enough signal to determine them, otherwise only that they are working values
.lde_dynamics_sentence <- function(rec, what, digits = 4, name = if (identical(what, "paths")) "ab_dynamics" else "uv_dynamics") {
	if (isTRUE(rec$estimated)) {
		paste0(
			"Persistence ", round(rec$persistence, digits), " and innovation sd ", round(rec$innovation_sd, digits),
			" (stationary variance ", round(rec$stationary_variance, digits), ") of the ", what,
			" are estimates under the lame() hyperprior (fit$eb$", name,
			"); the data carry enough signal to determine them (signal ", signif(rec$signal, 3), ", from ", rec$threshold, ")."
		)
	} else {
		paste0(
			"The data carry too little signal to determine the persistence and innovation scale of the ", what,
			" (fit$eb$", name, "): working values of the fast route's search under the lame() hyperprior were used; ",
			"method = \"mcmc\" estimates them."
		)
	}
}

.lde_print_eb <- function(x, digits = 4, se_block = TRUE) {
	if (!is.null(x$eb$intercept_withheld)) cli::cli_text(.lde_intercept_withheld_text(x$eb$intercept_withheld))
	if (!is.null(x$eb$iteration_limit)) {
		il <- x$eb$iteration_limit
		cli::cli_text("The passes ran out ({il$iterations} of at most {il$budget}) with the empirical-Bayes equations certified (largest scaled residual {signif(il$max_score, 2)} against {signif(il$threshold, 2)}); the fit is returned ({.code fit$eb$iteration_limit}).")
	}
	if (!is.null(x$eb$product_weak)) {
		pw <- x$eb$product_weak
		cli::cli_text("The latent product carries little signal ({signif(pw$per_loading, 2)} per loading, below {pw$threshold}): it is shrunken towards zero and reported with its cell errors ({.code fit$UVPM_sd}).")
	}
	if (!is.null(x$eb$intercept_path)) {
		ip <- x$eb$intercept_path
		cli::cli_text("The intercept is fitted as a path ({ip$kind}): at {signif(ip$per_loading, 2)} units of signal per loading (from {ip$threshold}) the variational posterior of the static factors does not reproduce a static intercept ({.code fit$eb$intercept_path}).")
	}
	eb <- if (is.list(x$eb)) x$eb else x$diagnostics$eb
	if (!.ae_fit_eb(x) || is.null(eb)) return(invisible(NULL))
	if (!is.null(eb$ab_dynamics)) {
		ab_txt <- .lde_dynamics_sentence(eb$ab_dynamics, "paths", digits)
		cli::cli_text("Dynamic effects: AR(1) deviation paths around the actor levels; level covariance in {.code fit$eb$sab}. {ab_txt}")
	} else if (!any(eb$effects)) {
		cli::cli_text("Additive effects: none (every margin disabled).")
	} else {
		cli::cli_text("Additive effects: static levels (EM estimate of their covariance under the {.fn lame} hyperprior in {.code fit$eb$sab}).")
	}
	# a reciprocity the fit does not report (.ae_rho_not_estimated_text) is not printed here either
	if (!is.null(eb$pair) && is.null(x[["rho_note", exact = TRUE]]) && is.null(.ae_rho_not_estimated_text(x))) {
		pr <- eb$pair
		if (identical(x$family, "normal")) {
			cli::cli_text("Dyadic correlation: rho = {round(pr$rho, digits)}{if (is.finite(pr$sd)) paste0(' (posterior sd ', round(pr$sd, digits), ')') else ''}, one for all periods: the residuals of the two cells of each of the {pr$n_pairs} dyad-periods observed in both directions are one bivariate normal observation, under the {.fn lame} prior of the correlation.")
		} else if (identical(x$family, "poisson")) {
			cli::cli_text("Dyadic correlation: rho = {round(pr$rho, digits)}{if (is.finite(pr$sd)) paste0(' (posterior sd ', round(pr$sd, digits), ')') else ''}, one for all periods: the correlation of the noises of the two cells of each of the {pr$n_pairs} dyad-periods observed in both directions, a bivariate Poisson-lognormal observation, estimated at the fitted state of independent cells under the {.fn lame} prior of the correlation.")
		} else {
			cli::cli_text("Dyadic correlation: rho = {round(pr$rho, digits)}{if (is.finite(pr$sd)) paste0(' (posterior sd ', round(pr$sd, digits), ')') else ''}, one for all periods: the two cells of each of the {pr$n_pairs} dyad-periods observed in both directions are one bivariate probit observation, under the {.fn lame} prior of the correlation.")
		}
	}
	if (!is.null(eb$uv_dynamics)) {
		uv_txt <- .lde_dynamics_sentence(eb$uv_dynamics, "positions", digits)
		cli::cli_text("Moving latent positions (mean-field Gaussian posterior{if (identical(eb$uv_kind, 't')) paste0(' with Student-t transitions, nu = ', eb$t_nu)}): {uv_txt}")
	}
	if (!is.null(eb$factor_scale)) {
		fs <- eb$factor_scale
		cli::cli_text("Static latent factors (mean-field Gaussian posterior, the static estimator's): the scale of their prior is set by the {fs$rule} rule{if (identical(fs$rule, 'cavity')) ' (second moments at the cavity covariances of the rows)' else ' (second moments at the mean-field covariances)'}.")
	}
	if (!is.null(x$mu_beta)) {
		mu_txt <- paste0(names(x$mu_beta), " ", round(x$mu_beta, digits), " (se ", round(eb$mu_beta_se[names(x$mu_beta)], digits), ")", collapse = ", ")
		cli::cli_text("Long-run means of the AR(1) coefficient paths, with Laplace standard errors: {mu_txt}.")
	}
	if (!is.null(eb$se) && isTRUE(se_block)) {
		se_txt <- paste(c(paste0("coefficients, marginal over the paths, levels", if (!is.null(eb$factor_scale)) " and factors"), .ae_se_clause(eb$vcov_includes)), collapse = ", ")
		cli::cli_text("Laplace standard errors ({se_txt}):")
		cli::cli_verbatim(utils::capture.output(print(round(eb$se, digits))))
	}
	invisible(NULL)
}
