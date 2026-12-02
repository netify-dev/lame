# the samplers' prior on the dyadic correlation is flat on (-1, 1); the fast route keeps 2 Beta(2, 2) - 1

test_that("the samplers' update of rho uses a flat prior", {
	skip_on_cran()
	expect_identical(lame:::.lame_rho_prior_power(), 0)
	# the prior's share of the log acceptance ratio between two fixed values is zero (log(0.19) under 1 - rho^2)
	expect_equal(lame:::.lame_rho_prior_log(0.9) - lame:::.lame_rho_prior_log(0), 0)
	# the compiled kernel's default exponent is the samplers'
	expect_identical(eval(formals(lame:::rrho_mh_rep_cpp)$prior_power), 0)
	# the collapsed move proposes from the prior: share beyond |0.9| is 0.1 (0.028 under 1 - rho^2)
	set.seed(6101)
	d = replicate(20000, lame:::.lame_rho_prior_draw())
	expect_equal(mean(abs(d) > 0.9), 0.1, tolerance = 0.1)
	# the fast route's prior is unchanged
	expect_identical(lame:::.ae_rho_prior_power(), 1)
})
