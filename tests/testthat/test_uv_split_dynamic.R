# the scale split of dynamic position paths in fits: its record and its switch
skip_on_cran()

usd_still = function(fit, ...) data.frame(parameter = character(0), text = character(0))
usd_uni = function(n = 10L, N = 3L, seed = 1, family = 'normal') {
	set.seed(seed)
	nm = sprintf('a%02d', seq_len(n))
	U = matrix(rnorm(n * 2), n)
	V = matrix(rnorm(n * 2), n)
	Y = vector('list', N)
	for (t in seq_len(N)) {
		U = 0.9 * U + sqrt(0.19) * matrix(rnorm(n * 2), n)
		V = 0.9 * V + sqrt(0.19) * matrix(rnorm(n * 2), n)
		y = U %*% t(V) + matrix(rnorm(n * n), n)
		y = switch(
			family,
			normal = y,
			binary = 1 * (y > 0),
			poisson = matrix(rpois(n * n, exp(y / 2)), n),
			ordinal = matrix(as.numeric(cut(y, c(-Inf, -1, 0, 1, Inf))), n)
		)
		diag(y) = NA
		dimnames(y) = list(nm, nm)
		Y[[t]] = y
	}
	names(Y) = paste0('p', seq_len(N))
	Y
}
usd_bip = function(nA = 10L, nB = 8L, N = 3L, seed = 2) {
	set.seed(seed)
	U = matrix(rnorm(nA * 2), nA)
	V = matrix(rnorm(nB * 2), nB)
	Y = vector('list', N)
	for (t in seq_len(N)) {
		U = 0.9 * U + sqrt(0.19) * matrix(rnorm(nA * 2), nA)
		V = 0.9 * V + sqrt(0.19) * matrix(rnorm(nB * 2), nB)
		y = U %*% t(V) + matrix(rnorm(nA * nB), nA)
		dimnames(y) = list(sprintf('r%02d', seq_len(nA)), sprintf('c%02d', seq_len(nB)))
		Y[[t]] = y
	}
	names(Y) = paste0('p', seq_len(N))
	Y
}
usd_fit = function(Y, ..., bip = FALSE, prior = list(), burn = 20, nscan = 60, chains = 1) {
	args = list(
		Y = Y,
		dynamic_uv = TRUE,
		burn = burn,
		nscan = nscan,
		odens = 1,
		seed = 5,
		verbose = FALSE,
		gof = FALSE,
		plot = FALSE,
		prior = prior,
		chains = chains,
		...
	)
	rank_args = if (bip) list(mode = 'bipartite', R_row = 2L, R_col = 2L) else list(R = 2L)
	args = c(args, rank_args)
	suppressWarnings(suppressMessages(do.call(lame, args)))
}

test_that('lame() draws the gauge of dynamic paths in every mode, family and kind, records it, and the switch omits it', {
	local_mocked_bindings(.lame_chain_moving = usd_still, .package = 'lame')
	cases = list(
		list(Y = usd_bip(), bip = TRUE),
		list(Y = usd_uni()),
		list(Y = usd_uni(family = 'binary'), family = 'binary'),
		list(Y = usd_uni(family = 'poisson'), family = 'poisson'),
		list(Y = usd_uni(family = 'ordinal'), family = 'ordinal'),
		list(Y = usd_uni(), dynamic_uv_kind = 't'),
		list(Y = usd_uni(), dynamic_uv_kind = 'snap')
	)
	for (cs in cases) {
		on = do.call(usd_fit, cs)
		expect_equal(unname(on$uv_split_move['visits']), 80)
		if (!isTRUE(cs$bip)) expect_gt(unname(on$uv_split_move['moved']), 0)
		off = do.call(usd_fit, c(cs, list(prior = list(uv_split_move = FALSE))))
		expect_null(off$uv_split_move)
		# an ordinal fit has no intercept, so its variance components carry the difference
		draws = function(f) if (ncol(f$BETA)) f$BETA else f$VC
		expect_false(identical(draws(on), draws(off)))
	}
	# a symmetric fit splits each column of its paths against its weight
	Ys = lapply(usd_uni(), function(y) { y = (y + t(y)) / 2; y })
	expect_equal(unname(usd_fit(Ys, symmetric = TRUE)$uv_split_move['visits']), 80)
	expect_null(usd_fit(Ys, symmetric = TRUE, prior = list(uv_split_move = FALSE))$uv_split_move)
})

test_that('a bipartite fit with unequal ranks and absent actors runs the gauge draws', {
	local_mocked_bindings(.lame_chain_moving = usd_still, .package = 'lame')
	Y = usd_bip()
	# a row actor absent from the second period, a column actor from the third
	Y[[2]] = Y[[2]][-1, , drop = FALSE]
	Y[[3]] = Y[[3]][, -2, drop = FALSE]
	fit_bip = function(prior = list()) suppressWarnings(suppressMessages(lame(
		Y = Y,
		mode = 'bipartite',
		R_row = 2L,
		R_col = 1L,
		dynamic_uv = TRUE,
		burn = 20,
		nscan = 60,
		odens = 1,
		seed = 5,
		chains = 1,
		verbose = FALSE,
		gof = FALSE,
		plot = FALSE,
		prior = prior
	)))
	on = fit_bip()
	expect_identical(c(on$R_row, on$R_col), c(2L, 1L))
	expect_equal(unname(on$uv_split_move['visits']), 80)
	expect_true(all(is.finite(on$BETA)))
	off = fit_bip(list(uv_split_move = FALSE))
	expect_null(off$uv_split_move)
	expect_false(identical(on$BETA, off$BETA))
})

test_that('a two-chain fit keeps the record of each chain, and a resumed fit draws the gauge', {
	local_mocked_bindings(
		.lame_chain_moving = usd_still,
		.lame_gate_table = function(fits) data.frame(parameter = character(0), rhat = numeric(0)),
		.package = 'lame'
	)
	f2 = usd_fit(usd_bip(), bip = TRUE, chains = 2)
	expect_identical(f2$chains, 2L)
	rec = lapply(f2$sampler_diagnostics_by_chain, `[[`, 'uv_split_move')
	expect_length(rec, 2L)
	for (r in rec) expect_equal(unname(r['visits']), 80)
	f1 = usd_fit(usd_uni())
	r1 = suppressWarnings(suppressMessages(lame_resume(f1, nscan_more = 30)))
	expect_equal(unname(r1$uv_split_move['visits']), 30)
	expect_gt(unname(r1$uv_split_move['moved']), 0)
})

test_that('the bipartite article fit settles after at most two longer blocks', {
	Y_list = readRDS(test_path('fixtures', 'bipartite_article_Y_list.rds'))
	fit = suppressWarnings(suppressMessages(lame(
		Y = Y_list,
		mode = 'bipartite',
		R_row = 2,
		R_col = 2,
		family = 'normal',
		dynamic_uv = TRUE,
		dynamic_ab = TRUE,
		burn = 500,
		nscan = 2000,
		odens = 20,
		chains = 2,
		verbose = FALSE,
		plot = FALSE
	)))
	# the split series can take a second block of draws
	expect_lte(fit$auto_extend$extensions, 2L)
	expect_true(all(fit$rhat$informative, na.rm = TRUE))
	# every monitored series under its gate threshold (1.05, or the noise bound of a short run)
	expect_true(all(fit$rhat$rhat <= fit$rhat$threshold, na.rm = TRUE))
	expect_lt(max(fit$rhat$rhat, na.rm = TRUE), 1.06)
})
