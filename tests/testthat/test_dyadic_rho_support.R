skip_on_cran()

test_that("dyadic correlation helpers preserve the full documented support", {
	rho = c(-.9998, .9997)
	expect_identical(lame:::.lame_expand_rho(rho, 2L), rho)
	expect_identical(lame:::.lame_expand_rho(.9998, 2L), rep(.9998, 2L))
	expect_identical(lame:::.lame_rho_scalar(.9998), .9998)
	set.seed(3291)
	before = .Random.seed
	for (bad in list(NA_real_, NaN, Inf, -1, 1, numeric(0), c(.2, .3, .4))) {
		expect_error(lame:::.lame_expand_rho(bad, 2L), "Dyadic correlations")
		expect_identical(.Random.seed, before)
	}
})

test_that("ame() and lame() share the uniform reciprocity prior of the core", {
	expect_identical(lame:::.lame_rho_prior_power(), 0)
})

test_that("the count of exactly degenerate dyads that leaves the reciprocity conditional improper follows the prior power", {
	# the prior (1 - rho^2)^power leaves the conditional improper from 2 + 2 power exactly degenerate dyads
	expect_identical(lame:::.lame_rho_improper_dyads(), 2L)
	expect_identical(lame:::.lame_rho_improper_dyads(1), 4L)
	expect_identical(lame:::.lame_rho_improper_dyads(-0.5), 1L)
	expect_identical(lame:::.lame_rho_improper_dyads(0), 2L)
})
