.health_static_bipartite_args = function(family = "binary", rank = 2L) {
	n = 6L; m = 7L
	Y = matrix(
		rep(c(0, 1, 0, 0, 1, 1, 0), length.out = n * m),
		n,
		m,
		dimnames = list(paste0("sender", seq_len(n)), paste0("receiver", seq_len(m)))
	)
	if (family == "normal") Y = Y + matrix(seq_len(n * m) / 100, n, m)
	list(
		Y = Y,
		mode = "bipartite",
		family = family,
		R_row = rank,
		R_col = rank,
		burn = 4L,
		nscan = 16L,
		odens = 4L,
		seed = 47337821L,
		gof = FALSE,
		verbose = FALSE,
		posterior_opts = posterior_options(save_ab = TRUE, save_UV = TRUE, thin_ab = 1L, thin_UV = 1L)
	)
}

.health_static_bipartite_capture = function(expr) {
	warnings = list()
	value = withCallingHandlers(expr, warning = function(w) {
		warnings[[length(warnings) + 1L]] <<- list(message = conditionMessage(w), class = class(w))
		invokeRestart("muffleWarning")
	})
	# optional test-only capture keeps the full outputs
	sink = getOption("lame.test.static_bipartite_health_capture")
	if (is.function(sink)) sink(value, warnings)
	list(value = value, warnings = warnings)
}

test_that("static bipartite ordinary transitions report measured zero numerical failures", {
	for (family in c("binary", "normal")) for (rank in c(0L, 2L)) {
		a = .health_static_bipartite_args(family, rank); set.seed(58337821L); caller = .Random.seed
		z = .health_static_bipartite_capture(do.call(ame, a))
		f = z$value; expect_length(z$warnings, 0L); expect_identical(.Random.seed, caller)
		expect_identical(f$tryErrorChecks, list(U = 0L, V = 0L, G = 0L))
		expect_identical(f$mh_counters, f$tryErrorChecks)
		expect_identical(f$sampler_health_iterations, 20L)
		expect_identical(f$sampler_health$step, c("U", "V", "G"))
		expect_true(all(f$sampler_health$numerical_failures == 0))
		expect_true(all(f$sampler_health$prior_bound_rejections == 0))
	}
})
