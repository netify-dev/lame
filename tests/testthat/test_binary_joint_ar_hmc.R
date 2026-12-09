skip_on_cran()

test_that('exact AR endpoints retain other conditional updates without a Fisher transform', {
	# the persistence is drawn on (-0.99, 0.99); a prior pinned at either end keeps it there
	set.seed(316825);n = 6L;Y = lapply(
		1:2,
		function(t) {y = matrix(
			rbinom(n * n, 1, .3),
			n,
			n,
			dimnames = list(as.character(1:n), as.character(1:n))
		);diag(y) = NA;y[1, 2] = 1;y[2, 1] = 0;y}
	)
	for (endpoint in c(-.99, .99)) {
		f = suppressMessages(lame(
			Y,
			family = 'binary',
			R = 2L,
			dynamic_uv = TRUE,
			dynamic_ab = TRUE,
			prior = list(uv_var_cap = Inf, uv_max_abs = 50, rho_uv_mean = endpoint, rho_uv_sd = 1e-4),
			burn = 10L,
			nscan = 20L,
			odens = 5L,
			seed = 28361L,
			verbose = FALSE,
			gof = FALSE,
			plot = FALSE,
			chains = 1L
		))
		# the draws are stored in the gauge rho_uv >= 0, so the negative endpoint is stored as its mirror
		expect_true(all(abs(f$rho_uv - abs(endpoint)) < 2e-3))
		expect_true(all(f$sampler_health$numerical_failures == 0));expect_gt(stats::sd(f$BETA[, 1, ]), 0)
	}
})
