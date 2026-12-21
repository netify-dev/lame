# empirical-Bayes ALS estimator. the actor effects are random,
# (a_i, b_i) ~ N(0, Sab) under the lame() hyperprior (Sab0, eta0; a directed binary or a normal fit
# gives it the weight of .ae_eb_prior_weight), and node
# covariates enter as fixed effects gamma. (mu, beta, gamma, a, b) are solved
# jointly at each IRLS weight, Sab takes an EM update whose fixed point is the
# inverse-Wishart posterior mean (shift = -(d + 1)), and every cell score loses
# the Laplace correction kappa_c = 0.5 (h'_c v_c - h_c (u_i + u_j)) so the
# coefficients are not shrunk towards zero. a symmetric fit halves the ordered
# cells (nu = 1/2). mu is the population intercept of a cross-sectional fit, as in ame(); a
# longitudinal fit reports the effects at mean zero over the observed actors and the intercept
# takes their means, as in lame().

# BCD sweeps per reweighting step of an empirical-Bayes fit
.ae_eb_sweeps <- 5L

# the additive-effects prior lame() uses for binary data (probit-moment scale and degrees of
# freedom), read from every period of the panel, so the penalty is the MCMC prior
.ae_eb_hyperprior <- function(Yarr, bip) {
	fallback <- list(Sab0 = diag(2), eta0 = .lame_ab_prior_df(dim(Yarr)[1L], dim(Yarr)[2L]))
	ydist <- table(Yarr)
	if (!length(ydist)) return(fallback)
	ymode <- as.numeric(names(ydist)[ydist == max(ydist)])[1L]
	YB <- array(1 * (Yarr != ymode), dim(Yarr))
	ybar <- mean(YB, na.rm = TRUE)
	if (!is.finite(ybar) || ybar <= 0 || ybar >= 1) return(fallback)
	E <- (YB - ybar) / stats::dnorm(stats::qnorm(ybar))
	# the zero diagonal of the probit moments belongs to a period that holds an observed cell: a period
	# without one adds nothing to the scale
	if (!bip && dim(E)[1L] == dim(E)[2L]) for (t in seq_len(dim(E)[3L])) if (any(is.finite(E[, , t]))) diag(E[, , t]) <- 0
	a_tmp <- apply(E, 1L, mean, na.rm = TRUE); a_tmp[is.na(a_tmp)] <- 0
	b_tmp <- apply(E, 2L, mean, na.rm = TRUE); b_tmp[is.na(b_tmp)] <- 0
	vscale <- .lame_margin_var(a_tmp, b_tmp, mean(E^2, na.rm = TRUE), na.rm = FALSE)
	if (!is.finite(vscale) || vscale <= 0) vscale <- 1
	PHAT <- stats::pnorm(stats::qnorm(ybar) + outer(a_tmp, b_tmp, "+"))
	vdfmlt <- 0.25 / mean(PHAT * (1 - PHAT))
	if (!is.finite(vdfmlt) || vdfmlt < 1) vdfmlt <- 1
	list(Sab0 = diag(2) * vscale, eta0 = 4 * vdfmlt)
}

# weight of the effect-covariance hyperprior of a normal or directed binary fit, n_act the actors of
# the network (a binary network counts its actors at half an actor, the information a binary row
# carries on its effect). the scale of a normal fit (.lame_ab_scale) is read from the row and column
# means, which carry the noise and the latent product, so it lies well above the effect variance; the
# probit-moment scale of a binary fit is diagonal and its eta0 pseudo-actors are exact effects while
# the data's actors are estimated ones, so the sampler's weight eta0 pulls the variances to the scale
# and the sender-receiver covariance to zero by far more than eta0 / n. a network of more than about
# .ae_eb_weight_actors actors therefore takes about one actor; a smaller one keeps about the sampler's
# weight, the main information on the covariance there (at one actor its inverse-wishart posterior is
# barely proper and an 8-actor binary network separated). the weight moves smoothly with the size, so
# no network sits at a step, and a held-out share of the cells does not change it
.ae_eb_weight_actors <- 40
.ae_eb_prior_weight <- function(eta0, n_act) {
	1 + (eta0 - 1) / (1 + (n_act / .ae_eb_weight_actors)^4)
}

# the weight of a normal fit, whose scale overstates the effect variance at any size: one actor once the
# network has more actors than the sampler's weight round(4 + 3 n / 100), which every network of more than
# four actors on its shorter side has
.ae_eb_prior_weight_normal <- function(eta0, n_act) {
	if (n_act > eta0) 1 else eta0
}

# the least weight the effects prior can take. the EM update of Sab converges to an inverse-Wishart mean
# (shift = -(d + 1), d = 2 for a directed fit and 1 otherwise), and of the actors that hold an observed
# cell on a side one is spent on the level the intercept takes: with `m` such actors the mean exists only
# when m + eta0 > d + 2. at or below that the update has no fixed point and the variance of that side
# grows without bound (a count network of three actors, or one where all but three actors are never
# observed as receiver), so the weight is raised to leave one degree of freedom
.ae_eb_weight_floor <- function(eta0, kind, m_row, m_col) {
	d <- if (identical(kind, "directed")) 2 else 1
	m <- if (identical(kind, "symmetric")) max(m_row, m_col) else min(m_row, m_col)
	max(eta0, d + 3 - m)
}

# the state of the actor-effect prior carried through the IRLS loop
.ae_eb_prior <- function(prep, symmetric = FALSE, family = "binary", s20 = NULL, nu0 = NULL) {
	kind <- if (symmetric) "symmetric" else if (prep$bip) "bipartite" else "directed"
	hp <- if (identical(family, "poisson")) .ae_eb_hyperprior_pois(prep$Yarr) else
	if (identical(family, "normal")) .ae_eb_hyperprior_norm(prep$Yarr) else .ae_eb_hyperprior(prep$Yarr, prep$bip)
	# a directed binary fit gives its sender-receiver covariance the weight of .ae_eb_prior_weight,
	# its actors counted at half an actor each
	if (!family %in% c("poisson", "normal") && identical(kind, "directed")) {
		hp$eta0 <- .ae_eb_prior_weight(hp$eta0, min(prep$nr, prep$nc) / 2)
	}
	cells <- rowSums(!is.na(prep$Yarr), dims = 2L)
	cnt_r <- rowSums(cells); cnt_c <- colSums(cells)
	act_a <- cnt_r > 0; act_b <- cnt_c > 0
	hp$eta0 <- .ae_eb_weight_floor(hp$eta0, kind, sum(act_a), sum(act_b))
	if (kind != "bipartite") act_a <- act_b <- act_a | act_b
	centre <- function(W, active) {
		if (is.null(W) || !ncol(W)) return(list(W = NULL, mean = numeric(0)))
		m <- colMeans(W[active, , drop = FALSE])
		list(W = sweep(W, 2L, m), mean = m)
	}
	cr <- centre(prep$W_row, cnt_r > 0)
	cc <- centre(prep$W_col, cnt_c > 0)
	out <- list(
		kind = kind,
		Sab0 = hp$Sab0,
		eta0 = hp$eta0,
		shift = -((if (kind == "directed") 2 else 1) + 1),
		nu = if (symmetric) 0.5 else 1,
		nr = prep$nr,
		nc = prep$nc,
		q = if (symmetric) prep$nr else prep$nr + prep$nc,
		act_a = act_a,
		act_b = act_b,
		Wr = cr$W,
		Wc = cc$W,
		wbar_r = cr$mean,
		wbar_c = cc$mean,
		sab = hp$Sab0,
		gamma = NULL,
		sab_change = Inf,
		hprime = NULL
	)
	# a count network has Poisson-lognormal cell noise (ame_als_pln.R) whose variance has the
	# sampler's inverse-gamma prior when the user gives its scale s20, and no prior otherwise; a
	# refit passes the degrees of freedom of its fit
	if (identical(family, "poisson")) {
		out$family <- "poisson"
		out$ve_prior <- .ae_pln_ve_prior_of(s20, nu0)
	}
	# a normal network has Gaussian cell noise (ame_als_gauss.R) with the sampler's
	# variance prior on the scale s20
	if (identical(family, "normal")) {
		out$family <- "normal"
		out$ve_prior <- .ae_gauss_ve_prior(prep$Yarr, s20)
	}
	# a binary or count network takes the sampler's coefficient prior (.ae_eb_coef_prior)
	if (family %in% c("binary", "poisson")) out$coef <- .ae_eb_coef_prior(prep, out)
	out
}

# the Zellner prior of the sampler on the coefficients of a binary or count fit, .ae_eb_coef_weight of unit information:
# precision .ae_eb_coef_weight X'X / g over the observed cells of the centred design, g = nr nc cells per period
# that holds an observed cell (a period without one adds nothing to the fit, the prior's weight included),
# with the intercept flat (flat, the effects' equations still sum to the intercept's, so the effects of
# a fit sum to zero as without the prior). the centred design leaves the slopes' prior free of the
# intercept, and the node coefficients gamma take theirs from the cells their prior means reach (the
# sender's and the receiver's), apart from the dyadic block. under
# quasi-separation (a block of cells that covariates pick out without a tie) the likelihood has no finite
# optimum and this prior gives the fit one. th: precision of (mu, beta); g: of gamma.
# the weight is the sampler's strength, 1: on truth-known panels the fast fit then reproduces the sampler at
# its default prior, where a weaker prior reproduces a near-flat sampler instead
.ae_eb_coef_weight <- 1
.ae_eb_coef_prior <- function(prep, ab) {
	obs <- is.finite(prep$Yarr)
	nobs <- sum(obs)
	pa <- prep$p_dyad + 1L
	cc <- .ae_eb_coef_weight / (max(sum(apply(obs, 3L, any)), 1L) * prep$nr * prep$nc)
	S1 <- numeric(pa - 1L); S2 <- matrix(0, pa - 1L, pa - 1L)
	if (pa > 1L) {
		for (t in seq_len(prep$Tt)) {
			o <- as.vector(obs[, , t])
			x <- matrix(prep$X[, , , t], prep$nr * prep$nc, pa - 1L)[o, , drop = FALSE]
			x[!is.finite(x)] <- 0
			S1 <- S1 + colSums(x)
			S2 <- S2 + crossprod(x)
		}
	}
	xbar <- S1 / max(nobs, 1)
	Pc <- matrix(0, pa, pa)
	if (pa > 1L) Pc[-1L, -1L] <- cc * (S2 - nobs * tcrossprod(xbar))
	A <- diag(pa)
	if (pa > 1L) A[1L, -1L] <- xbar
	th <- crossprod(A, Pc %*% A)
	M <- .ae_eb_mean_design(ab)
	g <- NULL
	if (!is.null(M)) {
		N <- rowSums(obs, dims = 2L)
		Ma <- if (identical(ab$kind, "symmetric")) M else M[seq_len(ab$nr), , drop = FALSE]
		Mb <- if (identical(ab$kind, "symmetric")) M else M[ab$nr + seq_len(ab$nc), , drop = FALSE]
		g <- cc * (crossprod(Ma, rowSums(N) * Ma) + crossprod(Mb, colSums(N) * Mb) +
			crossprod(Ma, N %*% Mb) + crossprod(Mb, crossprod(N, Ma)))
	}
	list(th = (th + t(th)) / 2, g = if (!is.null(g)) (g + t(g)) / 2)
}

# the coefficient part of the penalised objective (deviance scale, true cells): theta' P theta +
# gamma' P_g gamma, 0 without a coefficient prior
.ae_eb_coef_penalty <- function(f, ab) {
	cp <- ab$coef
	if (is.null(cp)) return(0)
	th <- c(f$mu, f$beta)
	out <- if (length(th) == nrow(cp$th)) sum(th * (cp$th %*% th)) else 0
	if (!is.null(cp$g) && length(f$gamma) == nrow(cp$g)) out <- out + sum(f$gamma * (cp$g %*% f$gamma))
	out
}

# prior-mean design of the stacked effects: q x pg, or NULL
.ae_eb_mean_design <- function(ab) {
	pr <- if (is.null(ab$Wr)) 0L else ncol(ab$Wr)
	pc <- if (is.null(ab$Wc)) 0L else ncol(ab$Wc)
	if (pr + pc == 0L) return(NULL)
	if (identical(ab$kind, "symmetric")) return(cbind(ab$Wr, ab$Wc))
	M <- matrix(0, ab$q, pr + pc)
	if (pr) M[seq_len(ab$nr), seq_len(pr)] <- ab$Wr
	if (pc) M[ab$nr + seq_len(ab$nc), pr + seq_len(pc)] <- ab$Wc
	M
}
# a Cholesky factor `ch` (NULL when the factorisation failed) whose diagonal spans less than 1e6 in squares
.ae_chol_ok <- function(ch) {
	if (is.null(ch)) return(FALSE)
	d <- diag(ch)
	min(d)^2 > 1e-12 * max(d)^2
}

# inverse of a penalised information matrix: the Cholesky inverse, then the Cholesky
# inverse of the equilibrated matrix (unit diagonal, so the conditioning does not depend on
# the units of the parameters), or the minimum-norm pseudo-inverse when it is numerically
# singular, marked by attr `ae_singular`
.ae_eb_inverse <- function(H) {
	ch <- tryCatch(chol(H), error = .lame_halt_through(function(e) NULL))
	if (.ae_chol_ok(ch)) return(chol2inv(ch))
	h <- diag(H)
	if (all(is.finite(h)) && all(h > 0)) {
		sc <- outer(1 / sqrt(h), 1 / sqrt(h))
		chs <- tryCatch(chol((H + t(H)) / 2 * sc), error = .lame_halt_through(function(e) NULL))
		if (.ae_chol_ok(chs)) return(chol2inv(chs) * sc)
	}
	eg <- eigen((H + t(H)) / 2, symmetric = TRUE)
	keep <- eg$values > max(eg$values) * 1e-10
	out <- eg$vectors[, keep, drop = FALSE] %*% (t(eg$vectors[, keep, drop = FALSE]) / eg$values[keep])
	if (!all(keep)) {
		why <- paste0(sum(!keep), " of ", length(keep), " directions have no information")
		.ae_note_failure(
			"eb_inverse",
			"the variance along the singular directions of the penalised information (the pseudo-inverse leaves them out)",
			why
		)
		attr(out, "ae_singular") <- why
	}
	out
}

# inverses of `H` and of its actor-effect block `H[s, s]` through the Schur
# complement of the block; two separate inverses when either factor is singular
.ae_eb_inverse_pair <- function(H, s) {
	D <- H[s, s, drop = FALSE]
	chD <- tryCatch(chol(D), error = .lame_halt_through(function(e) NULL))
	r <- seq_len(nrow(H))[-s]
	apart <- function() list(S = .ae_eb_inverse(H), Sc = .ae_eb_inverse(D))
	if (is.null(chD) || !length(r)) return(apart())
	dD <- diag(chD)
	if (!(min(dD)^2 > 1e-12 * max(dD)^2)) return(apart())
	Dinv <- chol2inv(chD)
	B <- H[r, s, drop = FALSE]
	BD <- B %*% Dinv
	Sg <- H[r, r, drop = FALSE] - tcrossprod(BD, B)
	chS <- tryCatch(chol((Sg + t(Sg)) / 2), error = .lame_halt_through(function(e) NULL))
	if (is.null(chS)) return(apart())
	d <- c(dD, diag(chS))
	if (!(min(d)^2 > 1e-12 * max(d)^2)) return(apart())
	Srr <- chol2inv(chS)
	Srs <- -(Srr %*% BD)
	S <- matrix(0, nrow(H), ncol(H))
	S[s, s] <- Dinv + crossprod(backsolve(chS, BD, transpose = TRUE))
	S[r, r] <- Srr
	S[r, s] <- Srs
	S[s, r] <- t(Srs)
	list(S = S, Sc = Dinv)
}

# Fisher information of the stacked actor effects at the IRLS weights (nu halves
# the doubly counted cells of a symmetric network)
.ae_eb_info_s <- function(wsum, ab) {
	rs <- rowSums(wsum); cs <- colSums(wsum)
	if (identical(ab$kind, "symmetric")) {
		return(ab$nu * (diag(rs + cs, ab$nr) + wsum + t(wsum)))
	}
	rbind(cbind(diag(rs, ab$nr), wsum), cbind(t(wsum), diag(cs, ab$nc)))
}

# likelihood part of the normal equations of (mu, beta | actor effects | gamma)
# at given IRLS weights, from the BCD dyad-level sums `st`: the (mu, beta) block `Hth`, the
# block `C` of the effects against (mu, beta) and the weights `wsum` the actor block is built
# from (.ae_ak_build()); the matrix is .ae_eb_dense_H()
.ae_eb_context <- function(ab, st, wsum, p) {
	pa <- p + 1L
	M <- .ae_eb_mean_design(ab)
	pg <- if (is.null(M)) 0L else ncol(M)
	q <- ab$q
	list(
		Hth = ab$nu * st$xtx + (if (!is.null(ab$coef)) ab$coef$th else 0),
		Pg = if (!is.null(ab$coef) && pg > 0L) ab$coef$g,
		C = if (identical(ab$kind, "symmetric")) ab$nu * (st$gr + st$gc) else rbind(st$gr, st$gc),
		kind = ab$kind,
		nu = ab$nu,
		pa = pa,
		pg = pg,
		m = pa + q + pg,
		M = M,
		wsum = wsum,
		gm = st$gm,
		i_th = seq_len(pa),
		i_s = pa + seq_len(q),
		i_g = pa + q + seq_len(pg),
		nr = ab$nr,
		nc = ab$nc,
		q = q
	)
}

# d h / d eta of the Fisher weight h(eta) of one cell (probit: h' = h (lam0 - lam1 - 2 eta);
# logit: h = p (1 - p)); `terms` holds the normal log density and tail probabilities
.ae_eb_hprime <- function(eta, link, terms = NULL) {
	# a count cell (Poisson-lognormal): h' is among its terms
	if (identical(link, "log")) return(terms$hp)
	# the information of a Gaussian cell does not depend on the predictor
	if (identical(link, "identity")) return(array(0, .ae_dims(eta)))
	if (identical(link, "probit")) {
		if (is.null(terms)) terms <- .ae_probit_terms(eta, NULL)
		out <- ae_probit_hprime_cpp(eta, terms$ld, terms$lp1, terms$lp0, .ae_threads())
		dim(out) <- dim(eta)
		return(out)
	}
	p <- stats::plogis(eta)
	p * (1 - p) * (1 - 2 * p)
}

# sum_t h' [1, x] for every dyad (n_row * n_col x (p + 1)) by the compiled kernel (ae_weighted_sums_cpp)
.ae_eb_hprime_sums <- function(hprime, X, nr, nc, Tt, p) {
	hp <- hprime
	hp[!is.finite(hp)] <- 0
	ae_weighted_sums_cpp(hp, X, nr, nc, Tt, p, .ae_threads())
}

# Laplace cell correction at an iterate: the (mu, beta) and gamma score corrections
# and their dyad sum kd. `Sc` is the covariance of the actor effects given the coefficients
# (.ae_acov(), the inverse of K_w + Lam), `hpg` the time sums of h' [1, x]
.ae_eb_laplace <- function(ctx, ab, Sc, st, hpg, Lam) {
	nr <- ctx$nr; nc <- ctx$nc
	hp <- matrix(hpg[, 1L], nr, nc)
	dg <- Sc$dg
	if (identical(ab$kind, "symmetric")) {
		v <- outer(dg, dg, "+") + 2 * Sc$full
		u <- .ae_acov_mult(Sc, rowSums(hp * v))
		cell <- crossprod(hpg, as.vector(v)) -
			as.vector(crossprod(st$gr + st$gc, u))
		kd <- 0.5 * (hp * v - ctx$wsum * outer(u, u, "+"))
	} else {
		ia <- seq_len(nr); ib <- nr + seq_len(nc)
		v <- outer(dg[ia], dg[ib], "+") + 2 * Sc$cross
		u <- .ae_acov_mult(Sc, c(rowSums(hp * v), colSums(hp * v)))
		cell <- crossprod(hpg, as.vector(v)) -
			as.vector(crossprod(st$gr, u[ia]) + crossprod(st$gc, u[ib]))
		kd <- 0.5 * (hp * v - ctx$wsum * outer(u[ia], u[ib], "+"))
	}
	# the caller applies nu (a symmetric network counts each dyad once)
	list(
		corr_th = 0.5 * as.vector(cell),
		corr_g = if (ctx$pg > 0L) 0.5 * as.vector(crossprod(ctx$M, .ae_prec_mult(Lam, u))) else numeric(0),
		kd = kd
	)
}

# posterior covariance of the residual effects alpha = s - M gamma, marginal over
# the coefficients and gamma (flat prior), from the inverse `S` of the information
.ae_eb_css <- function(ctx, S) {
	s <- ctx$i_s
	Css <- S[s, s, drop = FALSE]
	if (ctx$pg > 0L) {
		MS <- ctx$M %*% S[ctx$i_g, s, drop = FALSE]
		Css <- Css - MS - t(MS) + ctx$M %*% S[ctx$i_g, ctx$i_g, drop = FALSE] %*% t(ctx$M)
	}
	Css
}

# the working response of the actor step less the multiplicative term `Omat` (NULL at R = 0), from the
# BCD dyad-level sums `st`: list(g0, rs, cs) for the coefficients, the row sums and the column sums
.ae_eb_rhs <- function(ctx, Omat, st) {
	g0 <- st$xtz; rs <- st$szr; cs <- st$szc
	if (!is.null(Omat)) {
		g0 <- g0 - ae_bcd_gtc_cpp(numeric(ctx$nr), numeric(ctx$nc), Omat, st$gm)
		wo <- ctx$wsum * Omat
		rs <- rs - rowSums(wo); cs <- cs - colSums(wo)
	}
	list(g0 = g0, rs = rs, cs = cs)
}

# one penalised linear solve plus the EM update of Sab
#   Omat : the multiplicative term (NULL at R = 0)
#   st   : the BCD dyad-level sums (sz, szr, szc, xtz, gm, gr, gc)
#   hpg  : sum_t h' [1, x] per dyad, or NULL for the plain penalised solve
.ae_eb_step <- function(ctx, ab, Omat, st, sab, hpg = NULL) {
	nr <- ctx$nr; nc <- ctx$nc; pg <- ctx$pg
	nu <- ab$nu; sym <- identical(ab$kind, "symmetric")
	Lam <- .ae_eb_precision(sab, ab)
	inv <- .ae_eb_system_inverse(ctx, Lam, schur = !is.null(hpg))
	# right-hand side: the working response less the multiplicative term
	r <- .ae_eb_rhs(ctx, Omat, st)
	g0 <- r$g0; rs <- r$rs; cs <- r$cs
	rhs_th <- nu * g0
	rhs_s <- if (sym) nu * (rs + cs) else c(rs, cs)
	s <- ctx$i_s
	lap <- NULL
	rhs <- c(rhs_th, rhs_s, numeric(pg))
	if (!is.null(hpg)) {
		# Laplace-marginal equations for (mu, beta, gamma), corrected at the incoming iterate
		lap <- .ae_eb_laplace(ctx, ab, inv$Sc, st, hpg, Lam)
		rhs <- rhs - c(nu * lap$corr_th, numeric(ctx$q), lap$corr_g)
	}
	x <- inv$solve(rhs)
	gam <- x[ctx$i_g]
	alpha <- x[s] - if (pg > 0L) as.vector(ctx$M %*% gam) else 0
	a <- x[s][seq_len(nr)]
	b <- if (sym) a else x[s][nr + seq_len(nc)]
	list(
		theta = x[ctx$i_th],
		a = a,
		b = b,
		gamma = gam,
		alpha = alpha,
		kd = lap$kd,
		sab_new = .ae_eb_update_sab(ab, alpha, inv$css)
	)
}
# the EB context (.ae_eb_context()) of the weights `Warr` (zero where a cell carries none), with the dyad
# sums `st` and the weight totals `wsum` it is formed from
.ae_eb_weighted_context <- function(prep, ab, Warr) {
	st <- ae_bcd_stats_cpp(Warr, Warr, prep$X, prep$nr, prep$nc, prep$Tt, prep$p_dyad, .ae_threads())
	wsum <- rowSums(Warr, dims = 2L)
	list(ctx = .ae_eb_context(ab, st, wsum, prep$p_dyad), st = st, wsum = wsum)
}

# Laplace correction and EM image of Sab at a fitted iterate, from its own weights
# `w` and predictor `eta`, so the equations are checked at the iterate itself
.ae_eb_at_iterate <- function(prep, fit, w, eta, terms, link, ab) {
	nr <- prep$nr; nc <- prep$nc; Tt <- prep$Tt; p <- prep$p_dyad
	observed <- is.finite(prep$Yarr)
	Warr <- w
	Warr[!observed | !is.finite(Warr)] <- 0
	wc <- .ae_eb_weighted_context(prep, ab, Warr)
	st <- wc$st; ctx <- wc$ctx
	Lam <- .ae_eb_precision(fit$sab, ab)
	if (identical(link, "identity")) {
		# a Gaussian cell: the Laplace approximation is exact and there is no correction
		inv <- .ae_eb_system_inverse(ctx, Lam, schur = FALSE)
		lap <- list(corr_th = numeric(ctx$pa), corr_g = numeric(ctx$pg), kd = matrix(0, nr, nc))
	} else {
		hprime <- .ae_eb_hprime(eta, link, terms)
		hprime[!observed | !is.finite(hprime)] <- 0
		hpg <- .ae_eb_hprime_sums(hprime, prep$X, nr, nc, Tt, p)
		inv <- .ae_eb_system_inverse(ctx, Lam)
		lap <- .ae_eb_laplace(ctx, ab, inv$Sc, st, hpg, Lam)
	}
	al <- if (identical(ab$kind, "symmetric")) fit$a else c(fit$a, fit$b)
	if (ctx$pg > 0L && length(fit$gamma) == ctx$pg) {
		al <- al - as.vector(ctx$M %*% fit$gamma)
	}
	list(
		corr_th = lap$corr_th,
		corr_g = lap$corr_g,
		kd = lap$kd,
		sab_new = .ae_eb_update_sab(ab, al, inv$css)
	)
}
# the EM image of one effect variance (entry k of the prior Sab0): the prior and the posterior second
# moments (means `al`, variances `cv`) of the actors `act`
.ae_eb_sab_var <- function(ab, k, al, act, cv) {
	(ab$eta0 * ab$Sab0[k, k] + sum(al[act]^2 + cv[act])) / (sum(act) + ab$eta0 + ab$shift)
}

# EM update of the additive-effect covariance from the posterior second moments; `css` holds
# the diagonal of the covariance of alpha and its (a_i, b_i) entries (.ae_eb_system_inverse())
.ae_eb_update_sab <- function(ab, alpha, css) {
	nr <- ab$nr; nc <- ab$nc
	al_a <- alpha[seq_len(nr)]
	ia <- ab$act_a
	ca <- css$dg[seq_len(nr)]
	if (identical(ab$kind, "symmetric")) {
		va <- .ae_eb_sab_var(ab, 1L, al_a, ia, ca)
		va <- max(va, .ae_sab_floor(ab))
		return(diag(va, 2L))
	}
	al_b <- alpha[nr + seq_len(nc)]
	ib <- ab$act_b
	cb <- css$dg[nr + seq_len(nc)]
	if (identical(ab$kind, "bipartite")) {
		va <- .ae_eb_sab_var(ab, 1L, al_a, ia, ca)
		vb <- .ae_eb_sab_var(ab, 2L, al_b, ib, cb)
		fl <- .ae_sab_floor(ab)
		return(diag(c(max(va, fl), max(vb, fl))))
	}
	cab <- css$pair
	act <- ia
	S2 <- matrix(
		c(
			sum(al_a[act]^2 + ca[act]),
			sum(al_a[act] * al_b[act] + cab[act]),
			sum(al_a[act] * al_b[act] + cab[act]),
			sum(al_b[act]^2 + cb[act])
		),
		2L,
		2L
	)
	.fast_sab_image(S2, sum(act), ab$eta0, ab$Sab0, ab$shift, .ae_sab_floor(ab))
}

# actor-effect part of the penalised objective at `sab` (deviance scale); with
# `wsum` it adds the log determinant of the actor-effect information
.ae_eb_penalty <- function(f, sab, ab, wsum = NULL) {
	nr <- ab$nr; nc <- ab$nc
	sym <- identical(ab$kind, "symmetric")
	al <- if (sym) f$a else c(f$a, f$b)
	M <- .ae_eb_mean_design(ab)
	if (!is.null(M) && length(f$gamma) == ncol(M)) al <- al - as.vector(M %*% f$gamma)
	ld <- if (is.null(wsum)) 0 else .ae_ak_logdet(.ae_ak_build(.ae_ak_ctx(wsum, ab), .ae_eb_precision(sab, ab)))
	al_a <- al[seq_len(nr)]
	if (sym) {
		quad <- sum(al_a[ab$act_a]^2) / sab[1L, 1L] + sum(ab$act_a) * log(sab[1L, 1L])
	} else if (identical(ab$kind, "bipartite")) {
		al_b <- al[nr + seq_len(nc)]
		quad <- sum(al_a[ab$act_a]^2) / sab[1L, 1L] + sum(al_b[ab$act_b]^2) / sab[2L, 2L] +
			sum(ab$act_a) * log(sab[1L, 1L]) + sum(ab$act_b) * log(sab[2L, 2L])
	} else {
		al_b <- al[nr + seq_len(nc)]
		A <- cbind(al_a, al_b)[ab$act_a, , drop = FALSE]
		quad <- sum((A %*% solve(sab)) * A) + nrow(A) * log(det(sab))
	}
	(quad + ld + .ae_eb_coef_penalty(f, ab)) / ab$nu
}

# hyperprior part of the objective at `sab`, c log|Sab| + tr(eta0 Sab0 Sab^-1) with
# c = eta0 + shift; needed to compare fits that converged at different covariances
.ae_eb_hyper <- function(sab, ab) {
	cc <- ab$eta0 + ab$shift
	h <- if (identical(ab$kind, "symmetric")) {
		cc * log(sab[1L, 1L]) + ab$eta0 * ab$Sab0[1L, 1L] / sab[1L, 1L]
	} else if (identical(ab$kind, "bipartite")) {
		sum(cc * log(diag(sab)) + ab$eta0 * diag(ab$Sab0) / diag(sab))
	} else {
		cc * log(det(sab)) + ab$eta0 * sum(diag(ab$Sab0 %*% solve(sab)))
	}
	h / ab$nu
}

# penalised Fisher information of (mu, beta, actor effects, gamma) extended by the
# factors with ridge 1 / sig2 (symmetric: F = U |L|^{1/2} with the signs of L). for
# a variational fit `vb` the factors are posterior means, a row's curvature adds
# the covariance of the other side, and the ridge is the prior precision
.ae_eb_extend <- function(ctx, ab, H0, fit, vb = NULL) {
	nr <- ctx$nr; nc <- ctx$nc; pa <- ctx$pa; m0 <- ctx$m
	wsum <- ctx$wsum; gm <- ctx$gm
	Mk <- lapply(seq_len(pa), function(k) matrix(gm[, k], nr, nc))
	i_s <- ctx$i_s
	if (identical(ab$kind, "symmetric")) {
		R <- ncol(fit$U)
		sf <- .ae_eb_sym_factors(fit, vb)
		Fm <- sf$F; sg <- sf$sg
		H <- matrix(0, m0 + R * nr, m0 + R * nr)
		H[seq_len(m0), seq_len(m0)] <- H0
		jf <- function(r) m0 + (r - 1L) * nr + seq_len(nr)
		for (r in seq_len(R)) {
			f_r <- Fm[, r]
			# (a, F_r): s_r [diag(wsum f_r) + wsum * f_r]
			blk <- sg[r] * (diag(as.vector(wsum %*% f_r), nr) + wsum * f_r)
			H[i_s, jf(r)] <- blk
			for (k in seq_len(pa)) {
				H[ctx$i_th[k], jf(r)] <- sg[r] * as.vector(Mk[[k]] %*% f_r)
			}
			for (r2 in seq_len(R)) {
				f_2 <- Fm[, r2]
				H[jf(r), jf(r2)] <- sg[r] * sg[r2] *
					(diag(as.vector(wsum %*% (f_r * f_2)), nr) + wsum * outer(f_2, f_r))
				if (!is.null(vb)) {
					H[cbind(jf(r), jf(r2))] <- H[cbind(jf(r), jf(r2))] +
						sg[r] * sg[r2] * as.vector(wsum %*% vb$S$Sig[r, r2, ])
				}
			}
			H[cbind(jf(r), jf(r))] <- H[cbind(jf(r), jf(r))] + 1 / fit$sig2_u[r]
		}
		H[lower.tri(H)] <- t(H)[lower.tri(H)]
		return(H)
	}
	U <- fit$U; V <- fit[["V"]]
	R <- ncol(U)
	mf <- R * (nr + nc)
	H <- matrix(0, m0 + mf, m0 + mf)
	H[seq_len(m0), seq_len(m0)] <- H0
	iu <- function(r) m0 + (r - 1L) * nr + seq_len(nr)
	iv <- function(r) m0 + R * nr + (r - 1L) * nc + seq_len(nc)
	ia <- i_s[seq_len(nr)]; ib <- i_s[nr + seq_len(nc)]
	pb <- if (!is.null(vb)) .ae_mf_prior_blocks(vb$S$prior, R)
	for (r in seq_len(R)) {
		wv <- as.vector(wsum %*% V[, r]); wu <- as.vector(crossprod(wsum, U[, r]))
		# (a, U), (a, V), (b, U), (b, V)
		H[cbind(ia, iu(r))] <- wv
		H[ia, iv(r)] <- wsum * U[, r]
		H[ib, iu(r)] <- t(wsum) * V[, r]
		H[cbind(ib, iv(r))] <- wu
		# (theta_k, U), (theta_k, V)
		for (k in seq_len(pa)) {
			H[ctx$i_th[k], iu(r)] <- as.vector(Mk[[k]] %*% V[, r])
			H[ctx$i_th[k], iv(r)] <- as.vector(crossprod(Mk[[k]], U[, r]))
		}
		for (r2 in seq_len(R)) {
			H[cbind(iu(r), iu(r2))] <- as.vector(wsum %*% (V[, r] * V[, r2]))
			H[cbind(iv(r), iv(r2))] <- as.vector(crossprod(wsum, U[, r] * U[, r2]))
			H[iu(r), iv(r2)] <- wsum * outer(U[, r2], V[, r])
			if (!is.null(vb)) {
				H[cbind(iu(r), iu(r2))] <- H[cbind(iu(r), iu(r2))] +
					as.vector(wsum %*% vb$S$Om[r, r2, ]) + pb$uu[r, r2]
				H[cbind(iv(r), iv(r2))] <- H[cbind(iv(r), iv(r2))] +
					as.vector(crossprod(wsum, vb$S$Sig[r, r2, ])) + pb$vv[r, r2]
				if (identical(vb$S$prior$kind, "joint")) {
					H[cbind(iu(r), iv(r2))] <- H[cbind(iu(r), iv(r2))] + pb$uv[r, r2]
				}
			}
		}
		if (is.null(vb)) {
			H[cbind(iu(r), iu(r))] <- H[cbind(iu(r), iu(r))] + 1 / fit$sig2_u[r]
			H[cbind(iv(r), iv(r))] <- H[cbind(iv(r), iv(r))] + 1 / fit$sig2_v[r]
		}
	}
	# the cross blocks were filled in the upper triangle only
	H[lower.tri(H)] <- t(H)[lower.tri(H)]
	# the pair information of a dyadic correlation couples the factors of a dyad's actors
	if (!is.null(ctx$cross)) H <- .ae_pair_extend(H, ctx, fit)
	H
}

# the joint Laplace posterior of the effects and factors: its covariance, the inverse
# of the full penalised information, is formed once at the fitted iterate

# the layout of the stacked parameter vector built by .ae_eb_extend
.ae_eb_layout <- function(ctx, ab, R) {
	nr <- ctx$nr; nc <- ctx$nc; m0 <- ctx$m
	sym <- identical(ab$kind, "symmetric")
	iu <- function(r) m0 + (r - 1L) * nr + seq_len(nr)
	iv <- if (sym) iu else function(r) m0 + R * nr + (r - 1L) * nc + seq_len(nc)
	list(
		sym = sym,
		R = R,
		nr = nr,
		nc = nc,
		m0 = m0,
		iu = iu,
		iv = iv,
		size = m0 + (if (sym) R * nr else R * (nr + nc)),
		ia = ctx$i_s[seq_len(nr)],
		ib = if (sym) ctx$i_s[seq_len(nr)] else ctx$i_s[nr + seq_len(nc)]
	)
}

# the penalised information of everything at a fitted iterate and its inverse; `w` holds the
# iterate's Fisher weights
.ae_eb_joint <- function(prep, ab, fit, w, R, cross = NULL) {
	ec <- .fast_eb_context(prep, ab, w, cross)
	ctx <- ec$ctx; st <- ec$st; wsum <- ec$wsum
	use_f <- R > 0L && !is.null(fit$U)
	sys <- .ae_jb_system(ctx, ab, fit, if (use_f) R else 0L)
	out <- list(ctx = ctx, st = st, wsum = wsum, sys = sys, lay = .ae_eb_layout(ctx, ab, if (use_f) R else 0L))
	# the covariance (.ae_ji_*()) and that of the effects and factors given the coefficients
	out$S <- .ae_jb_inverse(sys)
	out$Sz <- .ae_jb_inverse_z(sys, out$S)
	out
}

# predictive probability: the link integrated over the Gaussian Laplace posterior
# of the predictor, probit Phi(m / sqrt(1 + v)) or logit plogis(m / sqrt(1 + pi v / 8)).
# m is the mode shifted by -S q (q the gradient of half the log determinant) plus the
# factor-row covariance; v is the delta-method variance under the joint covariance

# the minimal prep, prior, fit and Fisher weights, rebuilt from a fitted object
.ae_eb_state <- function(object) {
	# the fitted state behind the report (.ae_product_restore), in the unit the estimator works in
	# whatever the units of the covariates (.ae_fit_to_work(), R/ame_als_rescale.R)
	object <- .ae_fit_to_work(.ae_product_restore(object))
	sym <- isTRUE(object$symmetric)
	prep <- .ae_prep_from_canonical(
		object$Y,
		object[["X"]],
		object$W_row,
		object$W_col,
		object$mode,
		object$row_names,
		object$col_names,
		object$time_names
	)
	ab <- .ae_eb_prior(prep, sym, object$family, s20 = object$eb$ve_prior[["s20"]], nu0 = object$eb$ve_prior[["nu0"]])
	eb <- object$eb
	R <- object$R
	fit <- list(
		mu = eb$mu_int,
		beta = unname(object$beta[seq_len(prep$p_dyad)]),
		a = unname(eb$a_raw),
		b = unname(eb$b_raw),
		gamma = unname(eb$gamma),
		sab = eb$sab,
		sig2_u = eb$sig2_u,
		sig2_v = eb$sig2_v
	)
	if (object$family %in% c("poisson", "normal")) fit$ve <- eb$ve
	if (R > 0L) {
		fit$U <- unname(object$U); fit[["V"]] <- unname(object[["V"]]); fit$L <- object$L
	}
	list(prep = prep, ab = ab, fit = fit, R = R, w = object$obs_weights, cross = object$eb$pair$cross)
}

# Laplace state of a fitted object: the joint information at the fitted iterate and
# the time sums of h' at the fitted predictor
.ae_eb_laplace_state <- function(object) {
	st <- .ae_eb_state(object)
	prep <- st$prep; ab <- st$ab; fit <- st$fit; R <- st$R
	eta0 <- simplify2array(object$EZ)
	if (length(dim(eta0)) == 2L) eta0 <- array(eta0, c(dim(eta0), 1L))
	obs <- is.finite(prep$Yarr) & is.finite(eta0)
	link <- .ae_default(object$link, "probit")
	terms <- if (identical(link, "log")) .ae_pln_terms(prep$Yarr, eta0, fit$ve) else
	if (identical(link, "identity")) NULL else
	if (identical(link, "probit")) .ae_probit_terms(eta0, NULL)
	hp3 <- .ae_eb_hprime(eta0, link, terms)
	hp3[!obs | !is.finite(hp3)] <- 0
	list(
		prep = prep,
		ab = ab,
		fit = fit,
		R = R,
		eta0 = eta0,
		obs = obs,
		link = link,
		hp = rowSums(hp3, dims = 2L),
		jp = .ae_eb_joint(prep, ab, fit, st$w, R, cross = st$cross)
	)
}

# the parameters a cell's predictor depends on (its slots: the sender and
# receiver effect and the R sender and R receiver factor entries), where they
# sit in the stacked vector, and the gradient of the predictor in each
.ae_eb_slots <- function(lp) {
	fit <- lp$fit; R <- lp$R; lay <- lp$jp$lay
	sym <- identical(lp$ab$kind, "symmetric")
	# the factors as the product uses them: F = U |L|^(1/2) with signs when symmetric
	sgn <- if (R > 0L && sym) ifelse(fit$L < 0, -1, 1) else rep(1, R)
	Fu <- Fv <- NULL
	if (R > 0L) {
		Fu <- if (sym) sweep(fit$U, 2L, sqrt(abs(fit$L)), "*") else fit$U
		Fv <- if (sym) Fu else fit[["V"]]
	}
	k <- 2L + 2L * R
	list(
		k = k,
		sgn = sgn,
		Fu = Fu,
		Fv = Fv,
		pos = function(I, J) {
			cols <- list(lay$ia[I], lay$ib[J])
			for (r in seq_len(R)) cols[[2L + r]] <- lay$iu(r)[I]
			for (r in seq_len(R)) cols[[2L + R + r]] <- lay$iv(r)[J]
			do.call(cbind, cols)
		},
		grad = function(I, J, Uc, Vc) {
			g <- matrix(1, length(I), k)
			for (r in seq_len(R)) {
				g[, 2L + r] <- sgn[r] * Vc[J, r]
				g[, 2L + R + r] <- sgn[r] * Uc[I, r]
			}
			g
		}
	)
}

# gradient q of half the log determinant of the effect and factor information
# (whose inverse is `Sz`, .ae_ji_*()), summed over observed dyads, at the stacked positions
.ae_eb_logdet_grad <- function(lp, sl, Sz, chunk = 20000L) {
	R <- lp$R; jp <- lp$jp; hp <- lp$hp; wsum <- jp$wsum
	nr <- lp$prep$nr; k <- sl$k
	q <- numeric(Sz$d)
	obs_d <- which(wsum > 0 | hp != 0)
	for (start in seq(1L, length(obs_d), by = chunk)) {
		idx <- obs_d[start:min(start + chunk - 1L, length(obs_d))]
		cells <- .fast_chunk_cells(idx, nr, sl, R, sl$Fu, sl$Fv)
		I <- cells$I; J <- cells$J; P <- cells$P; g <- cells$g
		sg <- matrix(0, length(I), k)
		for (a in seq_len(k)) for (b in seq_len(k)) sg[, a] <- sg[, a] + .ae_ji_ent(Sz, P[, a], P[, b]) * g[, b]
		v <- rowSums(sg * g)
		hv <- 0.5 * hp[idx] * v
		for (a in seq_len(k)) {
			contrib <- hv * g[, a]
			if (R > 0L && a > 2L) {
				pa_ <- if (a <= 2L + R) a + R else a - R # the partner slot
				r <- if (a <= 2L + R) a - 2L else a - 2L - R
				contrib <- contrib + wsum[idx] * sl$sgn[r] * sg[, pa_]
			}
			# the ordered cells of an undirected network count each dyad twice
			ag <- rowsum(lp$ab$nu * contrib, P[, a], reorder = FALSE)
			q[as.integer(rownames(ag))] <- q[as.integer(rownames(ag))] + ag[, 1L]
		}
	}
	q
}

# the posterior mean and variance of the linear predictor of every cell of
# the design `X` (the fit's own when NULL), as arrays [n_row, n_col, T]
.ae_eb_predictive <- function(object, X = NULL, displace = TRUE) {
	# the fitted state behind the report (.ae_product_restore)
	object <- .ae_product_restore(object)
	# a variational fit has its own posterior (ame_als_meanfield_fit.R)
	if (displace && identical(object$eb$estimator, "variational")) {
		return(.ae_mf_predictive(object, X))
	}
	# the state and the covariates asked for, in the unit the estimator works in
	object <- .ae_fit_to_work(object)
	X <- .ae_x_to_work(X, object)
	lp <- .ae_eb_laplace_state(object)
	prep <- lp$prep; ab <- lp$ab; fit <- lp$fit; R <- lp$R; jp <- lp$jp
	nr <- prep$nr; nc <- prep$nc; p <- prep$p_dyad; Tt <- prep$Tt
	sym <- identical(ab$kind, "symmetric")
	if (is.null(X)) X <- prep[["X"]]
	ctx <- jp$ctx; lay <- jp$lay; Sf <- jp$S
	pa <- ctx$pa
	sl <- .ae_eb_slots(lp)
	k <- sl$k; sgn <- sl$sgn; Fu <- sl$Fu; Fv <- sl$Fv
	chunk <- 20000L
	# shift of the integrated parameters to their posterior mean: -Sz q
	shift <- if (displace) {
		-.ae_ji_mult(jp$Sz, .ae_eb_logdet_grad(lp, sl, jp$Sz, chunk))
	} else numeric(Sf$d)
	# the posterior means of the parameters
	shift_at <- function(pos) shift[pos]
	a_t <- fit$a + shift_at(lay$ia); b_t <- fit$b + shift_at(lay$ib)
	if (R > 0L) {
		Ut <- Fu + vapply(seq_len(R), function(r) shift_at(lay$iu(r)), numeric(nr))
		Vt <- if (sym) Ut else Fv + vapply(seq_len(R), function(r) shift_at(lay$iv(r)), numeric(nc))
	}
	# the mean of the predictor apart from the coefficients' part: additive
	# effects, product and the covariance of the two factor rows
	core <- outer(a_t, b_t, "+")
	if (R > 0L) {
		for (r in seq_len(R)) {
			core <- core + sgn[r] * tcrossprod(Ut[, r], Vt[, r]) +
				sgn[r] * .ae_ji_sub(Sf, lay$iu(r), lay$iv(r))
		}
	}
	# variance: the coefficients (with their covariance with the effects and
	# factors of the dyad) and the dyad's own parameters, linearised at the mean
	Sth <- .ae_ji_sub(Sf, ctx$i_th, ctx$i_th)
	var_core <- matrix(0, nr, nc)
	cth <- array(0, c(nr, nc, pa))
	all_d <- seq_len(nr * nc)
	for (start in seq(1L, length(all_d), by = chunk)) {
		idx <- all_d[start:min(start + chunk - 1L, length(all_d))]
		cells <- .fast_chunk_cells(idx, nr, sl, R, Ut, Vt)
		I <- cells$I; J <- cells$J; P <- cells$P; g <- cells$g
		vz <- numeric(length(I))
		for (a in seq_len(k)) for (b in seq_len(k)) vz <- vz + g[, a] * g[, b] * .ae_ji_ent(Sf, P[, a], P[, b])
		var_core[idx] <- vz
		for (m in seq_len(pa)) {
			cm <- numeric(length(I))
			for (a in seq_len(k)) cm <- cm + g[, a] * .ae_ji_ent(Sf, rep(ctx$i_th[m], length(I)), P[, a])
			cth[cbind(I, J, m)] <- cm
		}
	}
	mean_a <- var_a <- array(NA_real_, c(nr, nc, Tt))
	theta <- c(fit$mu, fit$beta)
	for (t in seq_len(Tt)) {
		Xt <- cbind(rep(1, nr * nc), if (p > 0L) matrix(X[, , , t], nr * nc, p))
		mean_a[, , t] <- matrix(Xt %*% theta, nr, nc) + core
		cx <- matrix(rowSums(Xt * matrix(cth, nr * nc, pa)), nr, nc)
		var_a[, , t] <- matrix(rowSums((Xt %*% Sth) * Xt), nr, nc) + 2 * cx + var_core
	}
	list(mean = mean_a, var = pmax(var_a, 0))
}

# predictive probability from the posterior mean and variance of the predictor
.ae_eb_integrate <- function(m, v, link, ve = 0) {
	# a count: the lognormal mean exp(m + (v + ve) / 2)
	if (identical(link, "log")) return(exp(m + (v + ve) / 2))
	if (identical(link, "logit")) stats::plogis(m / sqrt(1 + pi * v / 8))
	else stats::pnorm(m / sqrt(1 + v))
}

# Laplace approximation to the marginal likelihood: effects and factors integrated,
# coefficients and scales at their estimates. `value` is minus twice its log on the
# deviance scale; the hyperpriors are left out since their constants depend on the rank.
# `ld_joint` and `ld_actor` are the log determinants of the joint and actor information
.ae_eb_evidence_core <- function(prep, ab, fit, R, eta, link, ld_joint, ld_actor) {
	y <- prep$Yarr
	if (identical(link, "log")) {
		dev <- .ae_dev_terms(.ae_pln_terms(y, eta, fit$ve))
	} else if (identical(link, "identity")) {
		dev <- .ae_dev_terms(.ae_gauss_terms(y, eta, fit$ve))
	} else {
		terms <- if (identical(link, "probit")) .ae_probit_terms(eta, which(y == 1))
		dev <- .ae_irls_deviance(y, eta, "binary", link, terms)
	}
	quad <- .ae_eb_penalty(fit, fit$sab, ab)
	nr <- prep$nr; nc <- prep$nc
	fac <- 0
	if (R > 0L) {
		if (identical(ab$kind, "symmetric")) {
			s2 <- max(fit$sig2_u[1L], 1e-12)
			fac <- 2 * sum(abs(fit$L)) / s2 + 2 * nr * R * log(s2)
		} else {
			su <- pmax(fit$sig2_u, 1e-12); sv <- pmax(fit$sig2_v, 1e-12)
			fac <- sum(colSums(fit$U^2) / su) + nr * sum(log(su)) +
				sum(colSums(fit[["V"]]^2) / sv) + nc * sum(log(sv))
		}
	}
	value <- dev + quad + fac + ld_joint / ab$nu
	list(
		value = value,
		log_marginal = -0.5 * ab$nu * value,
		deviance = dev,
		effects = quad,
		factors = fac,
		logdet_effects = ld_actor / ab$nu,
		logdet_joint = ld_joint / ab$nu
	)
}
# the factors of a symmetric fit in the coordinates of .ae_eb_extend(): F = U |L|^(1/2) with the signs `sg`
# of the eigenvalues, from the fit or from its variational state `vb`
.ae_eb_sym_factors <- function(fit, vb) {
	list(
		F = if (is.null(vb)) sweep(fit$U, 2L, sqrt(abs(fit$L)), "*") else vb$S$F,
		sg = if (is.null(vb)) ifelse(fit$L < 0, -1, 1) else vb$S$sg
	)
}

# gradient of the grand mean of the latent product in the factor coordinates of .ae_eb_extend
.ae_eb_fold_grad <- function(ab, fit, vb = NULL) {
	if (identical(ab$kind, "symmetric")) {
		sf <- .ae_eb_sym_factors(fit, vb)
		Fm <- sf$F; sg <- sf$sg
		return(rep(2 * sg * colMeans(Fm) / nrow(Fm), each = nrow(Fm)))
	}
	U <- fit$U; V <- fit[["V"]]
	c(rep(colMeans(V) / nrow(U), each = nrow(U)), rep(colMeans(U) / nrow(V), each = nrow(V)))
}

# inverse penalised Fisher information at the final IRLS weights `Wobs`: covariance
# of the reported coefficients, joint with the factors and conditional on them. `inverse` is the
# value `keep_inverse` returns for the same inputs (the conditional and joint inverses), taken as is
.ae_eb_vcov <- function(
	prep,
	fit,
	Wobs,
	ab,
	R,
	eta = NULL,
	link = NULL,
	vb = NULL,
	extra = NULL,
	evidence_only = FALSE,
	report = TRUE,
	inverse = NULL,
	keep_inverse = FALSE
) {
	nr <- prep$nr; nc <- prep$nc; p <- prep$p_dyad; Tt <- prep$Tt
	ec <- .fast_eb_context(prep, ab, Wobs, vb$cross)
	ctx <- ec$ctx; st <- ec$st; wsum <- ec$wsum; Warr <- ec$Warr
	m0 <- ctx$m
	pa <- ctx$pa; pg <- ctx$pg
	use_f <- R > 0L && !is.null(fit$U)
	# the information of the coefficients and effects, and with the factors (.ae_jb_system())
	sys0 <- .ae_jb_system(ctx, ab, fit, 0L)
	sysf <- if (use_f) .ae_jb_system(ctx, ab, fit, R, vb) else sys0
	evidence_of <- function() tryCatch(
		.ae_eb_evidence_core(
			prep,
			ab,
			fit,
			R,
			eta,
			link,
			.ae_jb_logdet_z(sysf),
			.ae_ak_logdet(.ae_ak_build(ctx, sys0$Lam))
		),
		error = .lame_halt_through(function(e) {
			.ae_note_failure("eb_evidence", "the Laplace evidence (log marginal likelihood)", e)
			NULL
		})
	)
	# the evidence alone needs the log determinants, not the inverse (.ae_gauss_evidence)
	if (isTRUE(evidence_only)) return(list(vcov = NULL, vcov_cond = NULL, evidence = evidence_of(), elbo = NULL))
	cond <- if (!is.null(inverse)) inverse$cond else .ae_jb_inverse(sys0)
	Sf <- NULL
	# the reported intercept also carries the grand mean of the product (.ae_report_fold): its
	# covariance with every element of the solve and its variance, by the delta method
	fold <- NULL
	if (use_f) {
		Sf <- if (!is.null(inverse)) inverse$Sf else .ae_jb_inverse(sysf)
		gf <- .ae_eb_fold_grad(ab, fit, vb)
		jf <- m0 + seq_along(gf)
		if (length(gf) == Sf$d - m0 && any(gf != 0)) {
			sgf <- .ae_ji_mult(Sf, c(numeric(m0), gf))
			fold <- list(cross = sgf[seq_len(m0)], var = sum(gf * sgf[jf]))
		}
	}
	joint <- if (is.null(Sf)) cond else Sf
	# the evidence, from the information already formed (a variational fit brings its bound)
	evidence <- NULL
	if (!is.null(vb)) {
		evidence <- vb$evidence
	} else if (!is.null(eta) && !is.null(link)) {
		evidence <- evidence_of()
	}
	# a count fit's noise variance is searched on the evidence with its second-order term
	# (.ae_pln_second_order)
	if (!is.null(evidence) && is.null(vb) && !is.null(Sf) && identical(ab$family, "poisson")) {
		evidence$second_order <- tryCatch(
			.ae_pln_second_order(Sf, ctx, ab, fit, R, wsum),
			error = .lame_halt_through(function(e) {
				.ae_note_failure("eb_second_order", "the second-order term of the count evidence", e)
				NULL
			})
		)
	}
	# sds of the reported effects, positions and product cells (ame_als_report_se.R)
	report_se <- if (isTRUE(report)) tryCatch(
		.ae_eb_report_se(
			joint,
			ctx,
			ab,
			fit,
			vb,
			if (is.null(Sf)) 0L else R,
			W = Warr,
			X = prep[["X"]],
			w = .ae_eb_gauge_weights(prep, ab, R)
		),
		error = .lame_halt_through(function(e) {
			.ae_note_failure("eb_report_se", "the standard errors of the actor effects and the latent product", e)
			NULL
		})
	) else NULL
	# the uncertainty of hyperparameters the coefficients respond to: `extra` is one term or a
	# list of terms, each adding var J J' with J = d coefficients / d log hyperparameter (and
	# J_s that of the effects, which the centred intercept carries); the product cells and
	# the grand mean of the product respond too
	terms <- if (is.null(extra)) list() else if (is.null(extra$var)) extra else list(extra)
	idx <- c(ctx$i_th, ctx$i_g)
	# each term as var J J' on the coefficients and effects (J of length m0); `includes` names the
	# hyperparameters whose terms enter
	added <- list()
	includes <- character(0)
	for (ex in terms) {
		if (!isTRUE(is.finite(ex$var) && ex$var > 0)) next
		if (!is.null(report_se$cells) && identical(dim(ex$J_cells), dim(report_se$cells))) {
			report_se$cells <- sqrt(report_se$cells^2 + ex$var * ex$J_cells^2)
			# and the eigenvalues of an undirected product (.ae_eb_attach_se())
			report_se$cells_scale <- c(report_se$cells_scale, list(sqrt(ex$var) * ex$J_cells))
		}
		if (length(ex$J) != length(idx)) next
		jx <- idx
		Jx <- ex$J
		if (length(ex$J_s) == length(ctx$i_s) && all(is.finite(ex$J_s))) {
			jx <- c(idx, ctx$i_s)
			Jx <- c(Jx, ex$J_s)
		}
		Jm <- numeric(m0)
		Jm[jx] <- Jx
		added[[length(added) + 1L]] <- list(J = Jm, var = ex$var)
		includes <- union(includes, ex$what)
		if (!is.null(fold) && isTRUE(is.finite(ex$J_fold))) {
			fold$cross[jx] <- fold$cross[jx] + ex$var * Jx * ex$J_fold
			fold$var <- fold$var + ex$var * ex$J_fold^2
		}
	}
	# reported parametrisation: the intercept refers to uncentred node covariates
	A <- diag(length(idx))
	if (pg > 0L) {
		wbar <- c(ab$wbar_r, ab$wbar_c)
		# a symmetric dyad carries the node part of both of its members
		A[1L, pa + seq_len(pg)] <- -(if (identical(ab$kind, "symmetric")) 2 else 1) * wbar
	}
	nm <- c(
		"intercept",
		prep$x_names_dyad,
		if (!is.null(prep$W_row)) colnames(prep$W_row),
		if (!is.null(prep$W_col)) colnames(prep$W_col)
	)
	# a longitudinal fit reports its effects at mean zero over the observed actors,
	# as lame() does, so its intercept is mu + mean(a) + mean(b): that row adds the
	# means of the effects net of their covariate part, s - M gamma. a
	# cross-sectional fit keeps mu. both add the grand mean of the product, as the
	# sampler's stored draws do; vcov_population is the covariance with mu itself
	Tm <- matrix(0, length(idx), m0)
	Tm[, idx] <- A
	ca <- numeric(ctx$q)
	if (identical(ab$kind, "symmetric")) {
		if (any(ab$act_a)) ca[ab$act_a] <- 2 / sum(ab$act_a)
	} else {
		if (any(ab$act_a)) ca[seq_len(ab$nr)][ab$act_a] <- 1 / sum(ab$act_a)
		if (any(ab$act_b)) ca[ab$nr + seq_len(ab$nc)][ab$act_b] <- 1 / sum(ab$act_b)
	}
	Tm[1L, ctx$i_s] <- ca
	if (pg > 0L) Tm[1L, ctx$i_g] <- Tm[1L, ctx$i_g] - as.vector(crossprod(ctx$M, ca))
	# Tr S Tr' over the coefficients and effects of the covariance S (.ae_ji_*()), with the added terms
	wrap <- function(S, Tr = Tm, fold = NULL, add = list()) {
		V <- Tr %*% .ae_ji_mult(S, rbind(t(Tr), matrix(0, S$d - m0, nrow(Tr))))[seq_len(m0), , drop = FALSE]
		for (a in add) V <- V + a$var * tcrossprod(as.vector(Tr %*% a$J))
		if (!is.null(fold)) {
			cr <- as.vector(Tr %*% fold$cross)
			V[1L, ] <- V[1L, ] + cr
			V[, 1L] <- V[, 1L] + cr
			V[1L, 1L] <- V[1L, 1L] + fold$var
		}
		V <- (V + t(V)) / 2
		dimnames(V) <- list(nm, nm)
		V
	}
	Tp <- matrix(0, length(idx), m0)
	Tp[, idx] <- A
	out <- list(
		vcov = wrap(joint, Tp, fold, added),
		vcov_cond = wrap(cond, Tp),
		vcov_centred = wrap(joint, Tm, fold, added),
		vcov_cond_centred = wrap(cond),
		vcov_population = wrap(joint, Tp, add = added),
		vcov_includes = includes,
		report_se = report_se,
		singular = c(attr(cond, "ae_singular"), attr(Sf, "ae_singular"))[1L],
		evidence = evidence,
		elbo = if (!is.null(vb)) vb$elbo
	)
	if (isTRUE(keep_inverse)) out$inverse <- list(cond = cond, Sf = Sf)
	out
}
