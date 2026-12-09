# stored position draws of a pooled fit share one orientation

# mean over the entries of the posterior sd of an array of draws (draws on the last margin)
po_sd = function(A) mean(apply(A, seq_len(length(dim(A)) - 1L), stats::sd), na.rm = TRUE)

# the draws idx on the last margin
po_block = function(A, idx) if (length(dim(A)) == 4L) A[, , , idx, drop = FALSE] else A[, , idx, drop = FALSE]

# the mean positions of draws idx, as a vector
po_mean = function(A, idx = seq_len(utils::tail(dim(A), 1L))) {
	B = po_block(A, idx)
	as.vector(rowMeans(B, dims = length(dim(B)) - 1L, na.rm = TRUE))
}

# per-draw products U V' or U G V' (every period of a moving fit), as one long vector
po_products = function(U, V, G = NULL) {
	d = dim(U)
	S = d[length(d)]
	nt = if (length(d) == 4L) d[3L] else 1L
	out = vector('list', S * nt)
	for (s in seq_len(S)) for (t in seq_len(nt)) {
		Us = if (length(d) == 4L) matrix(U[, , t, s], d[1L]) else matrix(U[, , s], d[1L])
		Vs = if (length(d) == 4L) matrix(V[, , t, s], dim(V)[1L]) else matrix(V[, , s], dim(V)[1L])
		out[[(s - 1L) * nt + t]] = if (is.null(G)) tcrossprod(Us, Vs) else Us %*% matrix(G[, , s], dim(G)[1L]) %*% t(Vs)
	}
	unlist(out)
}

# the draws of a chain fit and of the pooled fit
po_pos = function(f) list(U = f$U_draws %||% f$U_samples, V = f$V_draws %||% f$V_samples, G = f$G_samples)

# pooled draws agree in orientation; the chains alone do not
po_check = function(fit, f1, f2) {
	p1 = po_pos(f1); p2 = po_pos(f2); p = po_pos(fit)
	S1 = utils::tail(dim(p1$U), 1L); S2 = utils::tail(dim(p2$U), 1L)
	expect_equal(utils::tail(dim(p$U), 1L), S1 + S2)
	# the pooled fit's chains are the chains run alone
	expect_equal(
		po_products(p$U, p$V, p$G),
		c(po_products(p1$U, p1$V, p1$G), po_products(p2$U, p2$V, p2$G)),
		tolerance = 1e-12
	)
	for (nm in c('U', 'V')) {
		expect_lt(stats::cor(po_mean(p1[[nm]]), po_mean(p2[[nm]])), 0.5)
		expect_gt(stats::cor(po_mean(p[[nm]], seq_len(S1)), po_mean(p[[nm]], S1 + seq_len(S2))), 0.9)
		expect_lt(po_sd(p[[nm]]), 1.1 * max(po_sd(p1[[nm]]), po_sd(p2[[nm]])))
	}
}

po_two_mode = function(nt, R, binary, seed, w) {
	set.seed(seed)
	nA = 30; nB = 40
	u = matrix(rnorm(nA * R), nA, R); v = matrix(rnorm(nB * R), nB, R)
	lapply(seq_len(nt), function(t) {
		y = u %*% (w * t(v)) + matrix(rnorm(nA * nB), nA, nB)
		y = if (binary) 1 * (y - 0.5 > 0) else y
		dimnames(y) = list(paste0('r', seq_len(nA)), paste0('c', seq_len(nB)))
		y
	})
}

test_that('two-mode binary chains drawn in mirrored orientations pool into one orientation', {
	skip_on_cran()
	Y = po_two_mode(4L, 1L, TRUE, 11L, 1.5)
	args = list(
		Y,
		mode = 'bipartite',
		family = 'binary',
		R = 1,
		dynamic_ab = TRUE,
		burn = 500,
		nscan = 2000,
		odens = 5,
		verbose = FALSE,
		prior = list(chain_extensions = 0)
	)
	fit = suppressWarnings(do.call(lame, c(args, list(seed = 6, chains = 2))))
	f1 = suppressWarnings(do.call(lame, c(args, list(seed = 6, chains = 1))))
	f2 = suppressWarnings(do.call(lame, c(args, list(seed = 1006, chains = 1))))
	expect_lt(stats::cor(po_mean(f1$U_samples), po_mean(f2$U_samples)), -0.9)
	po_check(fit, f1, f2)
	# the reflection leaves the interaction draws as they are
	expect_identical(fit$G_samples, abind::abind(f1$G_samples, f2$G_samples, along = 3L))
})

test_that('two-mode chains with moving positions pool into one orientation', {
	skip_on_cran()
	Y = po_two_mode(4L, 2L, FALSE, 13L, c(2, 1.2))
	args = list(
		Y,
		mode = 'bipartite',
		family = 'normal',
		R = 2,
		dynamic_uv = TRUE,
		burn = 500,
		nscan = 2000,
		odens = 5,
		verbose = FALSE,
		prior = list(chain_extensions = 0)
	)
	fit = suppressWarnings(do.call(lame, c(args, list(seed = 2, chains = 2))))
	f1 = suppressWarnings(do.call(lame, c(args, list(seed = 2, chains = 1))))
	f2 = suppressWarnings(do.call(lame, c(args, list(seed = 1002, chains = 1))))
	expect_equal(length(dim(fit$U_draws)), 4L)
	po_check(fit, f1, f2)
	# pooled sd of the moving positions, chains side by side
	raw_sd = po_sd(abind::abind(f1$U_draws, f2$U_draws, along = 4L))
	expect_gt(raw_sd, 1.5 * po_sd(fit$U_draws))
})

test_that('a rotation of one chain is undone at pooling (R = 2 static, one-mode and two-mode)', {
	skip_on_cran()
	set.seed(15)
	n = 20
	u = matrix(rnorm(n * 2), n, 2); v = matrix(rnorm(n * 2), n, 2)
	Yd = u %*% (c(3, 1.8) * t(v)) + 0.5 * matrix(rnorm(n * n), n, n)
	diag(Yd) = NA
	dimnames(Yd) = list(paste0('a', seq_len(n)), paste0('a', seq_len(n)))
	Yb = po_two_mode(1L, 2L, FALSE, 16L, c(3, 1.8))[[1L]]
	rot = function(a) matrix(c(cos(a), sin(a), -sin(a), cos(a)), 2L)
	turn = function(A, Q) {
		for (s in seq_len(dim(A)[3L])) A[, , s] = A[, , s] %*% Q
		A
	}
	for (mode in c('unipartite', 'bipartite')) {
		Y = if (mode == 'bipartite') Yb else Yd
		ranks = if (mode == 'bipartite') list(R_row = 2, R_col = 2) else list(R = 2)
		args = c(list(Y, mode = mode, burn = 300, nscan = 1500, odens = 5, chains = 1, verbose = FALSE), ranks)
		f1 = do.call(ame, c(args, list(seed = 1)))
		f2 = do.call(ame, c(args, list(seed = 2)))
		# chain 2 turned by a rotation (U) and a reflection (V of the two-mode fit, G turned to match)
		Q_u = rot(2.1)
		Q_v = if (mode == 'bipartite') diag(c(1, -1)) %*% rot(-0.7) else Q_u
		f2r = f2
		f2r$U_samples = turn(f2$U_samples, Q_u)
		f2r$V_samples = turn(f2$V_samples, Q_v)
		if (mode == 'bipartite') for (s in seq_len(dim(f2$G_samples)[3L])) {
			f2r$G_samples[, , s] = crossprod(Q_u, f2$G_samples[, , s]) %*% Q_v
		}
		pooled = combine_ame_chains(list(f1, f2), diagnostics = FALSE)
		pooled_r = combine_ame_chains(list(f1, f2r), diagnostics = FALSE)
		for (nm in c('U_samples', 'V_samples', 'G_samples')) expect_equal(
			pooled_r[[nm]],
			pooled[[nm]],
			tolerance = 1e-10
		)
		# the first chain is kept as drawn; every product as drawn
		S1 = dim(f1$U_samples)[3L]
		expect_identical(as.vector(pooled$U_samples[, , seq_len(S1)]), as.vector(f1$U_samples))
		p = po_pos(pooled)
		expect_equal(
			po_products(p$U, p$V, p$G),
			c(
				po_products(f1$U_samples, f1$V_samples, f1$G_samples),
				po_products(f2$U_samples, f2$V_samples, f2$G_samples)
			),
			tolerance = 1e-12
		)
		expect_lt(po_sd(p$U), 1.1 * max(po_sd(f1$U_samples), po_sd(f2$U_samples)))
		# the summaries do not read the turn
		expect_equal(pooled_r$UVPM, pooled$UVPM)
		expect_equal(pooled_r$U, pooled$U)
	}
})

test_that('symmetric chains are matched by a signed relabelling that keeps each draw\'s eigen-weights diagonal', {
	skip_on_cran()
	set.seed(17)
	n = 20
	u = matrix(rnorm(n * 2), n, 2)
	Y = u %*% diag(c(3, -2)) %*% t(u) + 0.5 * matrix(rnorm(n * n), n, n)
	Y = (Y + t(Y)) / 2
	diag(Y) = NA
	dimnames(Y) = list(paste0('a', seq_len(n)), paste0('a', seq_len(n)))
	f1 = ame(Y, R = 2, symmetric = TRUE, burn = 300, nscan = 1500, odens = 5, seed = 1, chains = 1, verbose = FALSE)
	f2 = ame(Y, R = 2, symmetric = TRUE, burn = 300, nscan = 1500, odens = 5, seed = 2, chains = 1, verbose = FALSE)
	f2r = f2
	f2r$U_samples[, 1L, ] = -f2$U_samples[, 1L, ]
	f2r$V_samples[, 1L, ] = -f2$V_samples[, 1L, ]
	pooled = combine_ame_chains(list(f1, f2), diagnostics = FALSE)
	pooled_r = combine_ame_chains(list(f1, f2r), diagnostics = FALSE)
	expect_equal(pooled_r$U_samples, pooled$U_samples)
	expect_equal(pooled_r$V_samples, pooled$V_samples)
	S = dim(pooled$U_samples)[3L]
	off = vapply(seq_len(S), function(s) {
		Us = pooled$U_samples[, , s]
		L = solve(crossprod(Us), crossprod(Us, pooled$V_samples[, , s]))
		max(abs(L[row(L) != col(L)]))
	}, numeric(1))
	expect_lt(max(off), 1e-8)
})
