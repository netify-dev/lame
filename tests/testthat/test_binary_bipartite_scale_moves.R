# a binary bipartite fit with moving positions on the compiled core

test_that("a binary bipartite AR1 fit runs without warnings, leaves the caller's RNG alone and reports clean health", {
	skip_on_cran()
	rn = paste0("row", 1:5); cn = paste0("col", 1:6)
	Y = lapply(1:3, function(t) matrix(as.numeric(sin(seq_len(30) / 4 + t) > .1), 5, 6, dimnames = list(rn, cn)))
	names(Y) = paste0("year", 1:3)
	Y[[1]][2, 4] = NA; Y[[3]][4, 1] = NA
	args = list(
		Y = Y,
		mode = "bipartite",
		family = "binary",
		R = 1L,
		dynamic_uv = TRUE,
		dynamic_uv_kind = "ar1",
		rvar = FALSE,
		cvar = FALSE,
		burn = 20L,
		nscan = 40L,
		odens = 5L,
		seed = 47335623L,
		verbose = FALSE,
		plot = FALSE,
		gof = FALSE,
		posterior_opts = list(save_UV = TRUE, thin_UV = 1L)
	)
	# a tie pattern this regular can be reported as separated on a chain this short
	fit_quiet = function(a) withCallingHandlers(
		do.call(lame, a),
		lame_separation = function(w) invokeRestart("muffleWarning")
	)
	set.seed(47335601L); caller = .Random.seed
	expect_no_warning({ fit = fit_quiet(args) })
	expect_identical(caller, .Random.seed)
	expect_true(all(fit$sampler_health$numerical_failures == 0))
	expect_equal(nrow(fit$BETA), 8L)
})
