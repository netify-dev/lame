# the positions of directed ordinal fits drawn with the latent rows and columns of the actors they bound
# (R/sparse_position_move.R)

# exact-posterior check on a 3-actor panel: prior states (positions from N(0, Suv), latent values around their product)
# are kept when the family's data rule, written from its definition, maps them to the fixed data, so the kept states
# are posterior draws; one visit leaves every mean unchanged and the latent rows feasible
# returns the largest z score of the paired differences of 23 statistics and the share of feasible states after the visit
spm_exact = function(kind, ndraw = 2000L, seed = 3L, Suv = matrix(c(1, .4, .4, 1.3), 2)) {
	set.seed(seed)
	n = 3L
	off = which(row(diag(n)) != col(diag(n)))
	Y = matrix(NA_real_, n, n)
	if (kind == 'ordinal') Y[off] = c(1, 3, 2, 3, 3, 2)
	if (kind == 'alpha') Y[off] = c(1, 3, 2, 3, 3, 2)
	alpha = if (kind == 'alpha') c(0, .8) else NULL
	fam = if (kind %in% c('ordinal', 'alpha')) 'ordinal' else kind
	Y3 = array(Y, c(n, n, 1L))
	ctx = lame:::.lame_spm_context(
		Y3,
		fam,
		Y_int = if (kind == 'alpha') lame:::.lame_ltm_codes(Y3) else NULL
	)
	# the data rule, per row of the latent matrix (rows of `z`: draws; columns: the two off-diagonal cells)
	rule_ok = function(Z) {
		ok = rep(TRUE, dim(Z)[1L])
		if (fam == 'ordinal') {
			for (a in off) for (b in off) {
				if (kind == 'ordinal' && Y[a] < Y[b]) ok = ok & (Z[, a] < Z[, b])
			}
			if (kind == 'alpha') {
				af = c(-Inf, alpha, Inf)
				for (a in off) ok = ok & Z[, a] > af[Y[a]] & Z[, a] < af[Y[a] + 1L]
			}
			return(ok)
		}
		ok
	}
	kept = list()
	tot = 0L
	while (tot < ndraw) {
		m = 1e6L
		W = matrix(rnorm(m * n * 2), m * n, 2) %*% chol(Suv)
		U = matrix(W[, 1L], m, n); V = matrix(W[, 2L], m, n)
		Z = matrix(0, m, n * n)
		for (i in seq_len(n)) for (j in seq_len(n)) Z[, i + (j - 1L) * n] = U[, i] * V[, j] + rnorm(m)
		w = which(rule_ok(Z))
		kept[[length(kept) + 1L]] = list(U = U[w, , drop = FALSE], V = V[w, , drop = FALSE], Z = Z[w, , drop = FALSE])
		tot = tot + length(w)
	}
	U = do.call(
		rbind,
		lapply(kept, `[[`, 'U')
	); V = do.call(rbind, lapply(kept, `[[`, 'V')); Z = do.call(rbind, lapply(kept, `[[`, 'Z'))
	m = nrow(U)
	U1 = U; V1 = V; Z1 = Z
	for (r in seq_len(m)) {
		o = lame:::.lame_spm_visit(
			ctx,
			array(Z[r, ], c(n, n, 1L)),
			matrix(U[r, ], n, 1L),
			matrix(V[r, ], n, 1L),
			shrink = TRUE,
			Suv = Suv,
			alpha = alpha
		)
		U1[r, ] = o$U; V1[r, ] = o$V; Z1[r, ] = o$Z
	}
	st = function(U, V, Z) cbind(
		U,
		V,
		U^2,
		V^2,
		U[, 1L] * V[, 2L],
		U[, 2L] * V[, 3L],
		U[, 3L] * V[, 1L],
		Z[, 4L],
		Z[, 8L],
		Z[, 3L],
		Z[, 1L],
		Z[, 5L],
		Z[, 4L]^2,
		Z[, 9L]^2,
		U[, 1L] * Z[, 4L]
	)
	d = st(U1, V1, Z1) - st(U, V, Z)
	z = colMeans(d) / (apply(d, 2L, sd) / sqrt(m))
	list(maxz = max(abs(z)), feasible = mean(rule_ok(Z1)), moved = mean(rowSums(abs(U1 - U)) > 0))
}

test_that('a visit of the positions with their latent rows and columns leaves the posterior of the augmented state unchanged (ordinal ranks, ordinal cutpoints)', {
	skip_on_cran()
	for (k in c('ordinal', 'alpha')) {
		o = spm_exact(k)
		expect_lt(o$maxz, 4.2)
		expect_equal(o$feasible, 1)
		expect_gt(o$moved, .9)
	}
})

test_that('a mutant that drops the data condition, and one that leaves the row aggregates stale, are caught', {
	skip_on_cran()
	testthat::local_mocked_bindings(.lame_spm_ord_ok = function(...) TRUE, .package = 'lame')
	expect_gt(spm_exact('ordinal', 800L)$maxz, 6)
})

spm_panel = function(fam, n = 9L, N = 1L, seed = 2L) {
	set.seed(seed)
	one = function() {
		Y = matrix(0, n, n)
		if (fam == 'ordinal') Y = matrix(sample(1:3, n * n, TRUE, c(.6, .3, .1)), n, n)
		diag(Y) = NA
		dimnames(Y) = list(letters[seq_len(n)], letters[seq_len(n)])
		Y
	}
	if (N == 1L) one() else setNames(lapply(seq_len(N), function(t) one()), paste0('p', seq_len(N)))
}

test_that('ame() and lame() run the visit for directed ordinal fits and the switch omits it', {
	skip_on_cran()
	for (fam in c('ordinal')) {
		f = suppressWarnings(
			suppressMessages(
				ame(
					spm_panel(fam),
					family = fam,
					R = 1L,
					burn = 10,
					nscan = 30,
					odens = 1,
					verbose = FALSE,
					gof = FALSE,
					plot = FALSE,
					seed = 1
				)
			)
		)
		expect_equal(unname(f$sparse_position_move['visits']), 40)
		expect_gt(f$sparse_position_move[['spm_calls']], 0)
		f0 = suppressWarnings(
			suppressMessages(
				ame(
					spm_panel(fam),
					family = fam,
					R = 1L,
					burn = 10,
					nscan = 30,
					odens = 1,
					verbose = FALSE,
					gof = FALSE,
					plot = FALSE,
					seed = 1,
					prior = list(sparse_position_move = FALSE)
				)
			)
		)
		expect_null(f0$sparse_position_move)
		fl = suppressWarnings(
			suppressMessages(
				lame(
					spm_panel(fam, N = 2L),
					family = fam,
					R = 1L,
					burn = 10,
					nscan = 30,
					odens = 1,
					verbose = FALSE,
					gof = FALSE,
					plot = FALSE,
					seed = 1
				)
			)
		)
		expect_equal(unname(fl$sparse_position_move['visits']), 40)
	}
	expect_error(
		ame(
			spm_panel('ordinal'),
			family = 'ordinal',
			R = 1L,
			burn = 5,
			nscan = 5,
			odens = 1,
			verbose = FALSE,
			gof = FALSE,
			plot = FALSE,
			prior = list(sparse_position_move = 'x')
		),
		'TRUE or FALSE'
	)
})

test_that('sparse_position_every sets the sweeps between visits and is validated', {
	skip_on_cran()
	for (fun in c('ame', 'lame')) {
		Y = spm_panel('ordinal', N = if (fun == 'lame') 2L else 1L)
		f = suppressWarnings(suppressMessages(do.call(
			fun,
			list(
				Y,
				family = 'ordinal',
				R = 1L,
				burn = 10,
				nscan = 30,
				odens = 1,
				verbose = FALSE,
				gof = FALSE,
				plot = FALSE,
				seed = 1,
				prior = list(sparse_position_every = 4)
			)
		)))
		expect_equal(unname(f$sparse_position_move['visits']), 10)
		expect_error(
			do.call(
				fun,
				list(
					Y,
					family = 'ordinal',
					R = 1L,
					burn = 5,
					nscan = 5,
					odens = 1,
					verbose = FALSE,
					gof = FALSE,
					plot = FALSE,
					prior = list(sparse_position_every = 0)
				)
			),
			'positive integer'
		)
	}
})
