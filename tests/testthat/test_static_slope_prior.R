# the prior of a static slope does not depend on whether another coefficient has a path

test_that('the static block keeps the marginal of the panel prior, free of s2', {
	set.seed(21)
	X = matrix(rnorm(60 * 4), 60, 4)
	X[, 1] = 1
	P = crossprod(X) / 50
	S = c(2, 4)
	P0 = lame:::.lame_static_panel_precision(P, S)
	expect_equal(P0, solve(solve(P)[S, S]), tolerance = 1e-12)
	expect_identical(lame:::.lame_static_panel_precision(P, 1:4), (P + t(P)) / 2)
})

lsp_panel = function(n = 10L, N = 3L, family = 'normal', seed = 5, scale_y = 1) {
	set.seed(seed)
	ids = sprintf('a%02d', seq_len(n))
	Y = X = vector('list', N)
	for (t in seq_len(N)) {
		x = array(rnorm(n * n), c(n, n, 1), dimnames = list(ids, ids, 'x'))
		y = 0.2 * t + 0.5 * x[, , 1] + matrix(rnorm(n * n), n, n)
		if (family == 'binary') y = 1 * (y > 0)
		diag(y) = NA
		dimnames(y) = list(ids, ids)
		Y[[t]] = scale_y * y
		X[[t]] = x
	}
	names(Y) = names(X) = paste0('t', seq_len(N))
	list(Y = Y, X = X)
}
lsp_fit = function(d, ...) suppressWarnings(suppressMessages(lame(
	d$Y,
	Xdyad = d$X,
	R = 0,
	burn = 10,
	nscan = 20,
	odens = 2,
	chains = 1,
	verbose = FALSE,
	gof = FALSE,
	plot = FALSE,
	prior = list(chain_extensions = 0),
	...
)))

test_that('a long-run mean or path level takes the prior of its coefficient when static', {
	set.seed(22)
	X = matrix(rnorm(60 * 4), 60, 4)
	X[, 1] = 1
	P = crossprod(X) / 50
	v = lame:::.lame_static_panel_var(P, c(2, 4))
	expect_equal(v, diag(solve(P))[c(2, 4)], tolerance = 1e-12)
	# the variance coefficient 2 has under the marginal of a static block holding it
	P0 = lame:::.lame_static_panel_precision(P, 1:3)
	expect_equal(solve(P0)[2, 2], v[1], tolerance = 1e-12)
})

test_that('a unipartite fit resolves the same static slope prior with and without paths', {
	skip_on_cran()
	for (family in c('normal', 'binary')) {
		d = lsp_panel(family = family)
		static = lsp_fit(d, family = family)
		dyn_ab = lsp_fit(d, family = family, dynamic_ab = TRUE)
		dyn_icpt = lsp_fit(d, family = family, dynamic_beta = 'intercept')
		expect_identical(dyn_ab$g, static$g)
		expect_identical(dyn_icpt$g, static$g)
		expect_identical(static$coefficient_prior$kind, 'panel_design')
		expect_match(dyn_ab$coefficient_prior$description, 'panel design prior')
	}
	# the default g of the normal family carries the unit of the response
	d = lsp_panel()
	d10 = lsp_panel(scale_y = 10)
	expect_equal(lsp_fit(d10, dynamic_ab = TRUE)$g, 100 * lsp_fit(d, dynamic_ab = TRUE)$g, tolerance = 1e-10)
})

test_that('a bipartite fit resolves the same static slope prior with and without paths', {
	skip_on_cran()
	set.seed(8)
	rows = sprintf('r%02d', 1:8)
	cols = sprintf('c%02d', 1:6)
	X = lapply(1:3, function(t) array(rnorm(48, 0, 3), c(8, 6, 1), dimnames = list(rows, cols, 'x')))
	Y = lapply(1:3, function(t) matrix(0.4 * X[[t]][, , 1] + rnorm(48), 8, 6, dimnames = list(rows, cols)))
	names(X) = names(Y) = paste0('t', 1:3)
	fit = function(...) suppressWarnings(suppressMessages(lame(
		Y,
		Xdyad = X,
		mode = 'bipartite',
		R_row = 0,
		R_col = 0,
		family = 'normal',
		burn = 10,
		nscan = 20,
		odens = 2,
		chains = 1,
		verbose = FALSE,
		gof = FALSE,
		plot = FALSE,
		prior = list(chain_extensions = 0),
		...
	)))
	static = fit()
	dyn = fit(dynamic_ab = TRUE)
	expect_equal(dyn$g, static$g, tolerance = 1e-12)
	# the slope's g is per unit of its covariate
	expect_lt(static$g[2], static$g[1] / 5)
})
