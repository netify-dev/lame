# sign gauge of bipartite paths drawn every sweep; recorded in fit$uv_split_move
test_that("the bipartite dynamic sampler invokes the sign conditional", {
	set.seed(82819)
	Y = lapply(seq_len(3), function(tt) matrix(rnorm(30), 5, 6))
	fit_with = function(prior) lame(
		Y,
		mode = "bipartite",
		family = "normal",
		R = 1,
		dynamic_uv = TRUE,
		burn = 2,
		nscan = 4,
		odens = 1,
		seed = 994,
		verbose = FALSE,
		plot = FALSE,
		gof = FALSE,
		chains = 1,
		prior = prior
	)
	fit = fit_with(list())
	expect_equal(unname(fit$uv_split_move[["visits"]]), 6)
	expect_true(all(is.finite(fit$rho_uv)))
	expect_null(fit_with(list(uv_split_move = FALSE))$uv_split_move)
})
