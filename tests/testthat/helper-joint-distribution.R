# joint-distribution test (geweke 2004) of the compiled sampler, restart form; a configuration lists
# side, family, R, uv, ab, kind, cf, ex, joint, dr, cap, xmean, pr (prior entries) and pattern

jd_setup = function(conf) {
	side = conf$side; family = conf$family
	two = side == "two"; sym = side == "sym"; one = side == "one"
	icpt = family != "ordinal"
	dyn_ab = isTRUE(conf$ab); dyn_uv = isTRUE(conf$uv)
	ex = isTRUE(conf$ex)
	dr = isTRUE(conf$dr)
	R = if (is.null(conf$R)) 0L else as.integer(conf$R)
	moving = identical(conf$kind, "ar1")
	has_s2 = family %in% c("normal", "poisson")
	dcor = one
	TT = if (dyn_ab || dyn_uv || moving || dr || any(conf$pattern %in% c("absent", "once", "period"))) 4L else 1L
	nr = if (two) 6L else 7L
	nc = if (two) 8L else nr
	ra = TRUE
	ca = !sym && !isTRUE(conf$cf)
	off1 = one && !ca
	# design: intercept, dyadic covariate, row and column covariates (node covariate if symmetric)
	xm = if (is.null(conf$xmean)) 0 else conf$xmean
	sl = list()
	if (icpt) sl$intercept = rep(list(matrix(1, nr, nc)), TT)
	sl$xd = lapply(seq_len(TT), function(t) {
		m = matrix(stats::rnorm(nr * nc, xm), nr, nc)
		if (sym) (m + t(m)) / 2 else m
	})
	if (!sym) {
		sl$xr = lapply(seq_len(TT), function(t) matrix(stats::rnorm(nr, xm), nr, nc))
		xcv = stats::rnorm(nc, xm)
		sl$xc = rep(list(matrix(xcv, nr, nc, byrow = TRUE)), TT)
	} else {
		sl$xn = lapply(seq_len(TT), function(t) {
			cv = stats::rnorm(nr, xm / 2)
			outer(cv, cv, "+")
		})
	}
	p = length(sl)
	X = array(0, c(nr, nc, p, TT))
	for (k in seq_len(p)) for (t in seq_len(TT)) X[, , k, t] = sl[[k]][[t]]
	one_ = as.integer(names(sl) == "intercept")
	# moving coefficients (kind ar1): the dyadic and the node coefficients, one block each
	mv = if (moving) intersect(c("xd", "xr", "xc", "xn"), names(sl)) else character(0)
	dk = match(mv, names(sl))
	sk = setdiff(seq_len(p), dk)
	nd = length(dk)
	dyn_b0 = dyn_ab && icpt && nd == 0
	skb = if (dyn_b0) setdiff(sk, which(one_ == 1L)) else sk
	grp = ifelse(mv == "xd", "dyad", "node")
	gnames = unique(grp)
	dgrp = match(grp, gnames)
	ng = length(gnames)
	lam = rep(0.5, nd)
	miss = array(FALSE, c(nr, nc, TT))
	if (!two) for (t in seq_len(TT)) diag(miss[, , t]) = TRUE
	pat = if (is.null(conf$pattern)) "none" else conf$pattern
	if (pat == "sender") miss[2, , ] = TRUE
	if (pat == "receiver") miss[, 2, ] = TRUE
	if (pat == "absent") for (t in 1:2) {
		if (conf$side == "two" && isTRUE(conf$colside)) miss[, 2, t] = TRUE else miss[2, , t] = TRUE
		if (conf$side != "two") miss[, 2, t] = TRUE
	}
	# actor 2 seen in the last period only
	if (pat == "once") for (t in 1:3) {
		miss[2, , t] = TRUE
		if (!two) miss[, 2, t] = TRUE
	}
	if (pat == "period") miss[, , 2] = TRUE
	if (pat %in% c("absent", "once", "period") && family == "ordinal") stop("pattern for normal, binary and poisson only")
	obs = !miss[, , 1]
	if (sym) obs = upper.tri(matrix(0, nr, nc))
	yc = ifelse(miss, -1L, if (family == "binary") 0L else 1L)
	yv = array(-1L, c(nr, nc, TT))
	# ordinal, data-induced cutpoints: the counts of the four categories in each period
	ord_count = rep(list(tabulate(findInterval(seq(0.5, sum(obs) - 0.5) / sum(obs), c(0.4, 0.7, 0.9)) + 1L, 4)), TT)
	dat = list(
		two = as.integer(two),
		fam = match(family, c("normal", "binary", "ordinal", "poisson")) - 1L,
		nr = nr,
		nc = nc,
		T = TT,
		p = p,
		R1 = R,
		R2 = R,
		yc = as.integer(yc),
		yv = as.integer(yv),
		X = as.numeric(X),
		one = one_,
		dyn_ab = dyn_ab,
		dyn_uv = dyn_uv,
		rvar = ra,
		cvar = ca,
		dcor = dcor,
		sym = sym,
		dyn_rho = dr
	)
	if (nd > 0) {
		dat$dk = as.integer(dk - 1L); dat$dgrp = as.integer(dgrp - 1L); dat$gkind = rep(0L, ng); dat$lam = lam
		dat$Kfix = rep(list(matrix(0, 0, 0)), nd)
	}
	# explicit cutpoints: four categories, alpha_1 = 0, (alpha_2, alpha_3) ordered
	abox = 3
	if (ex) { dat$ord_ex = TRUE; dat$alpha_box = abox }
	# proper priors, tight enough that a few sweeps move every quantity
	pr = list(
		iV0 = diag(p),
		m0 = rep(0, p),
		beta_s2 = two,
		center = icpt,
		Sab0 = diag(c(0.5, 0.5)),
		eta0 = 6,
		s20 = 1,
		nu0 = 4,
		rho_power = 0,
		rho_steps = 4L,
		Suv0 = if (one && R > 0) diag(0.5, 2 * R) else matrix(0, 0, 0),
		kappa0 = if (one && R > 0) 2 * R + 4 else 2,
		wG = 1,
		G_cap = Inf,
		rasab = FALSE,
		SS = 1L,
		sab_tiny = 1e-8,
		b0_var = 1,
		sb_shape = 2,
		sb_scale = 0.04,
		rab_mean = 0.6,
		rab_sd = 0.3,
		sab_shape = 2,
		sab_scale = 0.25,
		ab_cap = Inf,
		cap_s2 = FALSE
	)
	vcoef = 1
	if (family == "poisson") {
		pr$iV0 = diag(4, p); pr$nu0 = 10; pr$s20 = 0.25; pr$eta0 = 10; pr$Sab0 = diag(0.1, 2)
		pr$sab_shape = 3; pr$sab_scale = 0.05; pr$rab_mean = 0.5; pr$rab_sd = 0.2; pr$ab_cap = 0.5
		vcoef = 0.25
	}
	nonc = setdiff(seq_len(p), which(one_ == 1L))
	pr$iV0x = pr$iV0[nonc, nonc, drop = FALSE]
	if (nd > 0) {
		pr$iVs = diag(1 / vcoef, length(sk))
		keep = match(setdiff(sk, which(one_ == 1L)), sk)
		pr$iV0x = pr$iVs[keep, keep, drop = FALSE]
		pr$v0 = rep(vcoef, nd); pr$m0r = rep(0, nd); pr$b0r = rep(vcoef, nd); pr$v0_s2 = two
		pr$pool_sigma = FALSE; pr$pool_rho = FALSE
		pr$rb_mean = 0.6; pr$rb_sd = 0.3; pr$rb_lo = 0; pr$rb_up = 0.999
		pr$sg_shape = 3; pr$sg_scale = if (family == "poisson") 0.05 else 0.2
	}
	if (isTRUE(conf$cap)) { pr$cap_s2 = TRUE; pr$ab_cap = 0.5 }
	if (sym) { pr$Suv0 = pr$kappa0 = NULL; pr$l_var = 1; pr$shrink_after = .Machine$integer.max; pr$uv_split_sym = FALSE }
	if (one && R > 0 && !dyn_uv) pr$uv_gauge_static = TRUE
	if (family == "binary") pr$scale_every = if (dyn_ab) 0L else 1L
	if (family == "ordinal") pr$ord_every = 1L
	if (dyn_uv) {
		pr$ruv_mean = 0.7; pr$ruv_sd = 0.3; pr$uv_innov = FALSE; pr$w_shape = 2; pr$w_scale = 0.5; pr$w_cap = Inf
		pr$box = Inf; pr$sig_cap = Inf; pr$gauge_moves = TRUE
		if (family == "poisson") { pr$w_shape = 4; pr$w_scale = 0.3 }
	}
	if (!is.null(conf$pr)) pr[names(conf$pr)] = conf$pr
	ctl = list(
		burn = 0L,
		nscan = 0L,
		threads = 1L,
		blocks = 1L,
		block_seconds = 1e9,
		progress = NULL,
		store_at = 1L,
		geweke = TRUE,
		panel = TRUE,
		intercept = icpt,
		center_rep = FALSE,
		gof = FALSE,
		sum_a = FALSE,
		sum_b = FALSE,
		chain_a = FALSE,
		chain_b = FALSE,
		chain = FALSE,
		save_a = FALSE,
		save_b = FALSE,
		save_uv = FALSE,
		thin_ab = 1L,
		thin_uv = 1L,
		n_rep = 1L,
		ord_levels = 0,
		ord_cum = 0
	)
	if (ex) ctl$ord_ex_levels = c(0, 1, 2, 3)
	if (isTRUE(conf$joint)) ctl$geweke = 2L
	if (family == "ordinal") {
		ctl$ord_levels = rep(list(c(0, 1, 2, 3)), TT)
		ctl$ord_cum = lapply(ord_count, function(k) cumsum(k) / sum(k))
	}
	as.list(environment())
}

# one exact draw of the joint prior: the state (st) and the statistics (out)
jd_prior = function(e) with(e, {
	rig = function(shape, rate) 1 / stats::rgamma(1, shape, rate)
	rtn = function(m, s, lo, hi) repeat {
		x = stats::rnorm(1, m, s)
		if (x > lo && x < hi) return(x)
	}
	ar_paths = function(k, rho, w) {
		out = matrix(0, k, TT)
		out[, 1] = stats::rnorm(k, 0, sqrt(w))
		for (t in seq_len(TT)[-1]) out[, t] = rho * out[, t - 1] + stats::rnorm(k, 0, sqrt(w * (1 - rho^2)))
		out
	}
	cen = function(x) if (icpt) x - mean(x) else x
	cenc = function(m) if (icpt) sweep(m, 2, colMeans(m)) else m
	draw_s2 = function() if (!has_s2) 1 else if (dr) replicate(TT, rig(pr$nu0 / 2, pr$nu0 * pr$s20 / 2)) else
		rig(pr$nu0 / 2, pr$nu0 * pr$s20 / 2)
	s2 = draw_s2()
	beta = rep(0, p)
	Ps = if (nd > 0) pr$iVs else pr$iV0
	beta[sk] = stats::rnorm(length(sk), 0, sqrt((if (two) s2 else 1) / diag(Ps)))
	bd = matrix(0, nd, TT); mu = rep(0, nd); rg = rep(1, ng); sg = rep(0, ng)
	for (g in seq_len(ng)) {
		sg[g] = sqrt(rig(pr$sg_shape, pr$sg_scale))
		rg[g] = rtn(pr$rb_mean, pr$rb_sd, pr$rb_lo, pr$rb_up)
	}
	for (m in seq_len(nd)) {
		v = sg[dgrp[m]]^2 * lam[m]
		mu[m] = stats::rnorm(1, 0, sqrt(pr$v0[m] * (if (pr$v0_s2) s2 else 1)))
		bd[m, ] = mu[m] + ar_paths(1, rg[dgrp[m]], v / (1 - rg[dgrp[m]]^2))
	}
	b0 = rep(0, TT); sb2 = 0.01
	if (dyn_b0) {
		beta[which(one_ == 1L)] = 0
		sb2 = rig(pr$sb_shape, pr$sb_scale)
		b0 = cumsum(c(stats::rnorm(1, 0, sqrt(pr$b0_var)), stats::rnorm(TT - 1, 0, sqrt(sb2))))
	}
	rho = if (dr) stats::runif(TT, -1, 1) else if (dcor) stats::runif(1, -1, 1) else 0
	alpha = if (ex) sort(stats::runif(2, 0, abox)) else NULL
	a = rep(0, nr); b = rep(0, nc)
	Sab = diag(c(0.5, 0.5))
	if (off1) {
		v = rig(pr$eta0 / 2, pr$eta0 * pr$Sab0[1, 1] / 2)
		Sab = diag(c(v, 1e-8))
		a = stats::rnorm(nr, 0, sqrt(v))
	} else if (one) {
		Sab = solve(stats::rWishart(1, pr$eta0, solve(pr$eta0 * pr$Sab0))[, , 1])
		ab = matrix(stats::rnorm(2 * nr), nr, 2) %*% chol(Sab)
		a = ab[, 1]; b = ab[, 2]
	} else {
		Sab[1, 1] = rig(pr$eta0 / 2, pr$eta0 * pr$Sab0[1, 1] / 2)
		a = stats::rnorm(nr, 0, sqrt(Sab[1, 1]))
		if (sym) Sab[2, 2] = Sab[1, 1] else {
			Sab[2, 2] = rig(pr$eta0 / 2, pr$eta0 * pr$Sab0[2, 2] / 2)
			b = stats::rnorm(nc, 0, sqrt(Sab[2, 2]))
		}
	}
	a = cen(a); b = cen(b)
	if (sym) b = a
	rab = s2ab = NA
	da = matrix(0, nr, TT); db = matrix(0, nc, TT)
	if (dyn_ab) {
		# a cap in units of the error variance (their mean per period) bounds (s2, rho_ab, sigma_ab) jointly
		repeat {
			if (isTRUE(pr$cap_s2)) s2 = draw_s2()
			rab = rtn(pr$rab_mean, pr$rab_sd, -0.99, 0.99)
			s2ab = rig(pr$sab_shape, pr$sab_scale)
			if (s2ab / (1 - rab^2) <= pr$ab_cap * (if (isTRUE(pr$cap_s2)) mean(s2) else 1)) break
		}
		da = cenc(ar_paths(nr, rab, s2ab / (1 - rab^2)))
		db = if (sym) da else cenc(ar_paths(nc, rab, s2ab / (1 - rab^2)))
	}
	st = list(
		s2 = s2,
		beta = beta,
		bd = bd,
		mu = mu,
		rg = rg,
		sg = sg,
		rho = rho,
		alpha = alpha,
		a = a,
		b = b,
		Sab = Sab,
		rho_ab = rab,
		sig_ab = sqrt(s2ab),
		da = da,
		db = db,
		b0 = b0,
		sig_b = sqrt(sb2)
	)
	if (R > 0) {
		if (dyn_uv) {
			ruv = rtn(pr$ruv_mean, pr$ruv_sd, -0.99, 0.99)
			w = if (sym) 1 else rig(pr$w_shape, pr$w_scale)
			st$Ud = aperm(array(t(ar_paths(nr * R, ruv, w)), c(TT, nr, R)), c(2, 3, 1))
			st$Vd = if (sym) array(0, c(nr, R, TT)) else aperm(
				array(t(ar_paths(nc * R, ruv, w)), c(TT, nc, R)),
				c(2, 3, 1)
			)
			st$rho_uv = ruv; st$w_uv = w
		} else if (one) {
			Suv = solve(stats::rWishart(1, pr$kappa0, solve(pr$kappa0 * pr$Suv0))[, , 1])
			W = matrix(stats::rnorm(2 * R * nr), nr, 2 * R) %*% chol(Suv)
			st$U = W[, 1:R, drop = FALSE]; st$V = W[, R + 1:R, drop = FALSE]
		} else if (sym) {
			st$U = matrix(stats::rnorm(nr * R, 0, sqrt(nr)), nr, R)
		} else {
			st$U = matrix(stats::rnorm(nr * R), nr, R); st$V = matrix(stats::rnorm(nc * R), nc, R)
		}
		if (two) st$G = matrix(stats::rnorm(R * R, 0, sqrt(pr$wG)), R, R)
		if (sym) st$L = stats::rnorm(R, 0, sqrt(pr$l_var))
	}
	At = if (dyn_ab) a + da else NULL
	Bt = if (dyn_ab) b + db else NULL
	list(
		st = st,
		out = jd_stats(
			e,
			beta,
			bd,
			mu,
			rg,
			sg,
			c(b0[1], b0[TT], sqrt(sb2)),
			Sab,
			rho,
			alpha,
			s2,
			c(rab, sqrt(s2ab)),
			a,
			At,
			b,
			Bt,
			function(t) jd_pos(e, st, t),
			st$rho_uv,
			st$w_uv,
			st$L
		)
	)
})

# positions of period t as U M V'
jd_pos = function(e, st, t) {
	R = e$R
	U = if (e$dyn_uv) matrix(st$Ud[, , t], e$nr, R) else st$U
	V = if (e$sym) U else if (e$dyn_uv) matrix(st$Vd[, , t], e$nc, R) else st$V
	M = if (e$two) st$G else if (e$sym) diag(st$L, R) else diag(R)
	list(U = U, V = V, M = M)
}

# the statistics of a draw: coefficients, effects, variances, cutpoints and products of positions
jd_stats = function(e, beta, bd, mu, rg, sg, b0s, Sab, rho, alpha, s2, abh, a, At, b, Bt, pos, ruv, wuv, L) with(e, {
	pairs = cbind(c(1, 2, 3, 5), c(2, 4, 1, 6))
	tl = unique(c(1L, TT))
	eff = function(x, lev, M) if (dyn_ab) {
		stats::setNames(c(M[1:2, 1], M[1:2, TT]), paste0(x, c(1, 2, 1, 2), "_", rep(c(1, TT), each = 2)))
	} else stats::setNames(lev[1:2], paste0(x, 1:2))
	uv = NULL
	if (R > 0) for (t in tl) {
		q = pos(t)
		W = q$U %*% q$M
		uv = c(
			uv,
			stats::setNames(
				rowSums(W[pairs[, 1], , drop = FALSE] * q$V[pairs[, 2], , drop = FALSE]),
				paste0("uv", 1:4, "_", t)
			)
		)
	}
	vc = if (sym || off1) c(va = Sab[1, 1]) else if (one) c(va = Sab[1, 1], cab = Sab[1, 2], vb = Sab[2, 2]) else
		c(va = Sab[1, 1], vb = Sab[2, 2])
	c(
		if (length(skb)) stats::setNames(beta[skb], paste0("b_", names(sl)[skb])),
		if (nd > 0) stats::setNames(
			c(bd[, 1], bd[, TT], mu, rg, sg),
			c(
				paste0("bd_", mv, "_1"),
				paste0("bd_", mv, "_", TT),
				paste0("mu_", mv),
				paste0("rho_", gnames),
				paste0("sig_", gnames)
			)
		),
		if (dyn_b0) stats::setNames(b0s, c("b0_1", paste0("b0_", TT), "sig_b")),
		vc,
		if (dcor) if (length(rho) > 1L) stats::setNames(rho, paste0("rho_", seq_along(rho))) else c(rho = rho),
		if (ex) stats::setNames(alpha, c("alpha_2", "alpha_3")),
		if (has_s2) if (length(s2) > 1L) stats::setNames(s2, paste0("s2_", seq_along(s2))) else c(s2 = s2),
		if (dyn_ab) stats::setNames(abh, c("rho_ab", "sig_ab")),
		eff("a", a, At),
		if (ca) eff("b", b, Bt),
		uv,
		if (dyn_uv) c(rho_uv = abs(ruv), if (!sym) c(w_uv = wuv), ms_u = mean(pos(TT)$U^2)),
		if (sym && R > 0) stats::setNames(L, paste0("L", seq_len(R)))
	)
})

# the chain's statistics at stored draw s
jd_chain_stats = function(e, o, s) with(e, {
	pn = o$panel
	H = pn$hyper[s, ]
	Sab = matrix(c(H[1], H[2], H[2], H[3]), 2)
	bd = if (nd > 0) matrix(pn$bd[s, ], nd, TT) else NULL
	pos = function(t) {
		U = if (dyn_uv) matrix(pn$U[, ((t - 1) * R + 1):(t * R), s], nr, R) else matrix(pn$U[, , s], nr, R)
		if (sym) return(list(U = U, V = U, M = diag(pn$L[s, ], R)))
		V = if (dyn_uv) matrix(pn$V[, ((t - 1) * R + 1):(t * R), s], nc, R) else matrix(pn$V[, , s], nc, R)
		list(U = U, V = V, M = if (two) matrix(pn$G[, , s], R, R) else diag(R))
	}
	jd_stats(
		e,
		pn$beta[s, ],
		bd,
		if (nd > 0) pn$mu[s, ],
		if (nd > 0) pn$rho_g[s, ],
		if (nd > 0) pn$sig_g[s, ],
		if (dyn_b0) c(pn$b0[s, 1], pn$b0[s, TT], H[8]),
		Sab,
		if (dr) pn$rhot[s, ] else H[4],
		if (ex) o$ALPHA[s, -1],
		if (dr) pn$s2t[s, ] else H[5],
		H[6:7],
		pn$a[, s],
		if (dyn_ab) matrix(pn$a_t[, , s], nr, TT),
		pn$b[, s],
		if (dyn_ab) matrix(pn$b_t[, , s], nc, TT),
		pos,
		H[9],
		H[10],
		if (sym && R > 0) pn$L[s, ]
	)
})

# data and latent start of a replicate, drawn from the model given the state
jd_start = function(e, st) with(e, {
	Z = array(0, c(nr, nc, TT)); yc1 = yc; yv1 = yv
	for (t in seq_len(TT)) {
		sdz = sqrt(if (dr) st$s2[t] else st$s2)
		rt = if (dr) st$rho[t] else st$rho
		E = matrix(st$b0[t], nr, nc)
		for (k in sk) E = E + st$beta[k] * X[, , k, t]
		for (m in seq_len(nd)) E = E + st$bd[m, t] * X[, , dk[m], t]
		E = E + outer(st$a + st$da[, t], st$b + st$db[, t], "+")
		if (R > 0) {
			q = jd_pos(e, st, t)
			E = E + q$U %*% q$M %*% t(q$V)
		}
		if (two) {
			z = E + sdz * matrix(stats::rnorm(nr * nc), nr, nc)
		} else if (sym) {
			u = matrix(stats::rnorm(nr * nc), nr)
			u[lower.tri(u)] = t(u)[lower.tri(u)]
			z = E + sdz * u
			diag(z) = diag(E)
		} else {
			cc = 0.5 * (sqrt(1 + rt) + sqrt(1 - rt)); dd = 0.5 * (sqrt(1 + rt) - sqrt(1 - rt))
			e1 = matrix(stats::rnorm(nr * nc), nr); e2 = matrix(stats::rnorm(nr * nc), nr)
			u = matrix(0, nr, nc)
			up = upper.tri(u)
			u[up] = cc * e1[up] + dd * e2[up]
			u = t(u); u[up] = cc * e2[up] + dd * e1[up]; u = t(u)
			z = E + sdz * u
			diag(z) = diag(E) + sdz * sqrt(1 + rt) * stats::rnorm(nr)
		}
		Z[, , t] = z
		if (family == "binary") {
			m = 1L * (z > 0); m[miss[, , t]] = -1L
			yc1[, , t] = m
		}
		if (family %in% c("ordinal", "poisson")) {
			m = matrix(-1L, nr, nc)
			# counts on the cells observed in period t (symmetric: upper cells)
			idx = which(if (family != "poisson") obs else if (sym) obs & !miss[, , t] else !miss[, , t])
			m[idx] = if (family == "poisson") stats::rpois(length(idx), exp(z[idx])) else if (ex) findInterval(z[idx], c(0, st$alpha)) else
				rep(0:3, ord_count[[t]])[rank(z[idx], ties.method = "first")]
			if (sym) m[lower.tri(m)] = t(m)[lower.tri(m)]
			yv1[, , t] = m
		}
	}
	d1 = dat; d1$yc = as.integer(yc1)
	# counts go in as doubles, exact beyond the integer range
	if (family == "poisson") d1$yn = as.numeric(yv1) else d1$yv = as.integer(yv1)
	i1 = list(
		Z = as.numeric(Z),
		beta = st$beta,
		a = st$a,
		b = st$b,
		Sab = st$Sab,
		s2 = st$s2,
		rho = st$rho,
		U = matrix(0, nr, R),
		V = matrix(0, nc, R),
		G = if (two && R > 0) st$G else matrix(0, 0, 0)
	)
	if (ex) { i1$alpha = c(0, st$alpha); i1$tau_prop = 0.5 }
	if (dyn_ab) { i1$b0 = st$b0; i1$da = st$da; i1$db = st$db; i1$rho_ab = st$rho_ab; i1$sig_ab = st$sig_ab; i1$sig_b = st$sig_b }
	if (nd > 0) { i1$bd = st$bd; i1$mu = st$mu; i1$rho_g = st$rg; i1$sig_g = st$sg }
	if (R > 0) {
		if (dyn_uv) {
			i1$Ud = st$Ud; i1$Vd = st$Vd; i1$rho_uv = st$rho_uv; i1$w_uv = st$w_uv
			i1$U = matrix(st$Ud[, , 1], nr, R)
			i1$V = if (sym) i1$U %*% diag(st$L, R) else matrix(st$Vd[, , 1], nc, R)
		} else {
			i1$U = st$U
			i1$V = if (sym) st$U %*% diag(st$L, R) else st$V
		}
		if (sym) i1$L = st$L
	}
	list(dat = d1, init = i1)
})

# z of every series of one configuration, from reps replicates of sweeps sweeps
jd_z = function(conf, seed, reps, sweeps, thin, ncut = 1000L) {
	set.seed(seed)
	e = jd_setup(conf)
	run = lame:::.ame_core_run
	cuts = t(replicate(ncut, jd_prior(e)$out))
	fc = lapply(seq_len(ncol(cuts)), function(j) stats::ecdf(cuts[, j]))
	nm = colnames(cuts)
	tr = function(h) {
		u = vapply(seq_along(fc), function(j) fc[[j]](h[j]), numeric(1))
		c(u, (2 * u - 1)^2)
	}
	ctl = e$ctl
	ctl$nscan = as.integer(sweeps)
	ctl$store_at = as.integer(seq(thin, sweeps, by = thin))
	d = matrix(NA_real_, reps, 2 * ncol(cuts))
	for (m in seq_len(reps)) {
		d0 = jd_prior(e)
		s0 = jd_start(e, d0$st)
		o = run(s0$dat, e$pr, s0$init, ctl)
		u = rowMeans(vapply(seq_len(o$n_stored), function(s) tr(jd_chain_stats(e, o, s)), numeric(2 * ncol(cuts))))
		d[m, ] = u - tr(d0$out)
	}
	z = colMeans(d) / (apply(d, 2, stats::sd) / sqrt(reps))
	z[!is.finite(z)] = 0
	stats::setNames(z, c(paste0("u.", nm), paste0("q.", nm)))
}

# the twelve configurations of test_joint_distribution.R
jd_configs = function() list(
	normal_static = list(side = "one", family = "normal", R = 1, cf = TRUE),
	ordinal_explicit = list(side = "one", family = "ordinal", R = 1, ex = TRUE),
	binary_twomode_positions = list(side = "two", family = "binary", R = 1, uv = TRUE),
	binary_effects_positions = list(side = "one", family = "binary", R = 1, uv = TRUE, ab = TRUE),
	poisson_symmetric_positions = list(side = "sym", family = "poisson", R = 1, uv = TRUE),
	ordinal_effects_coefficients = list(side = "one", family = "ordinal", kind = "ar1", ab = TRUE),
	binary_positions_joint = list(side = "one", family = "binary", R = 1, uv = TRUE, ab = TRUE, joint = TRUE),
	normal_dynamic_rho = list(side = "one", family = "normal", R = 1, ab = TRUE, dr = TRUE, cap = TRUE),
	normal_effects_positions = list(side = "one", family = "normal", R = 2, uv = TRUE, ab = TRUE),
	normal_symmetric_positions = list(side = "sym", family = "normal", R = 1, uv = TRUE, ab = TRUE),
	normal_twomode_positions = list(side = "two", family = "normal", R = 1, uv = TRUE, ab = TRUE),
	poisson_effects_covariates = list(side = "one", family = "poisson", R = 0, ab = TRUE, xmean = 1.5)
)

# the z of every configuration, each with its own chain seed
jd_check = function(seed0) {
	cf = jd_configs()
	lapply(stats::setNames(seq_along(cf), names(cf)), function(i) jd_z(cf[[i]], seed0 + i, 500L, 150L, 5L))
}

# bound on |z| over all z values, by the union bound
jd_bound = 4.2
