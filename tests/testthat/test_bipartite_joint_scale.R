test_that("Gaussian bipartite dynamic fits report no numerical failure", {
	skip_on_cran()
	set.seed(685341)
	rn = paste0('r', 1:5);cn = paste0('c', 1:6)
	Y = lapply(1:3, function(t) matrix(rnorm(30), 5, 6, dimnames = list(rn, cn)))
	args = list(
		Y = Y,
		mode = 'bipartite',
		family = 'normal',
		R = 1,
		dynamic_uv = TRUE,
		rvar = FALSE,
		cvar = FALSE,
		burn = 500,
		nscan = 2000,
		odens = 1,
		seed = 44351,
		verbose = FALSE,
		plot = FALSE,
		gof = FALSE,
		posterior_opts = list(save_UV = TRUE, thin_UV = 1)
	)
	f = do.call(lame, args)
	expect_true(all(f$sampler_health$numerical_failures == 0))
	expect_equal(nrow(f$VC), 2000)
})
