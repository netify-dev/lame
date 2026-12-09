# Poisson fits with dynamic_beta of every kind, a two-mode panel and a static panel stay finite
skip_on_cran()

pp_fit = function(nscan = 30, mode = 'unipartite', kind = 'ar1', ...) {
	dat = simulate_test_network(n = 8, n_time = 4, family = 'poisson', mode = mode, nA = 8, nB = 6, seed = 11)
	suppressWarnings(suppressMessages(lame(
		dat$Y,
		Xdyad = dat$Xdyad,
		family = 'poisson',
		mode = mode,
		R = 0,
		dynamic_beta = c('intercept', 'dyad'),
		dynamic_beta_kind = kind,
		nscan = nscan,
		burn = 10,
		odens = 1,
		verbose = FALSE,
		plot = FALSE,
		gof = FALSE,
		seed = 5,
		...
	)))
}

test_that('every kind, mode and a static panel run with the moves and stay finite', {
	skip_on_cran()
	for (kind in c('ar1', 'rw1', 'rw2', 'matern32')) {
		fit = pp_fit(nscan = 20, kind = kind)
		expect_true(all(is.finite(fit$BETA)))
	}
	fit = pp_fit(nscan = 20, mode = 'bipartite', kind = 'rw1')
	expect_true(all(is.finite(fit$BETA)))
	# no dynamic_beta
	dat = simulate_test_network(n = 8, n_time = 3, family = 'poisson', seed = 12)
	fit = suppressWarnings(suppressMessages(lame(
		dat$Y,
		Xdyad = dat$Xdyad,
		family = 'poisson',
		R = 0,
		nscan = 20,
		burn = 10,
		odens = 1,
		verbose = FALSE,
		plot = FALSE,
		gof = FALSE,
		seed = 5
	)))
	expect_true(all(is.finite(fit$BETA)))
})
