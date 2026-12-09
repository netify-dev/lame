# exact checks of the chain statistics, small enough to run on CRAN

test_that('the R-hat parts of fixed draws have the split layout and are rank invariant', {
	parts = lame:::.lame_rhat_parts
	set.seed(7)
	x = matrix(rnorm(400), 200, 2)
	p = parts(x)
	expect_named(p, c('rhat', 'ess', 'ess_chain', 'n', 'chains'))
	expect_identical(unname(p[c('n', 'chains')]), c(100, 4))
	expect_identical(unname(p['rhat']), lame:::.lame_rhat(x))
	expect_lte(p['ess_chain'], p['ess'])
	expect_lte(p['ess'], 100)
	expect_gt(p['ess'], 50)
	# ranks only: a rescaling and a reordering of the chains change nothing
	expect_identical(parts(4 * x), p)
	expect_identical(parts(x[, 2:1]), p)
	# persistent chains hold fewer effective draws
	y = x
	for (i in 2:200) y[i, ] = 0.9 * y[i - 1, ] + sqrt(1 - 0.81) * x[i, ]
	expect_lt(parts(y)['ess'], 0.5 * p['ess'])
	# a constant series, one chain or too few draws has no R-hat
	expect_true(all(is.na(parts(matrix(1, 50, 2)))))
	expect_true(all(is.na(parts(x[, 1, drop = FALSE]))))
	expect_true(all(is.na(parts(x[1:6, ]))))
	skip_if_not_installed('posterior')
	expect_equal(unname(p['rhat']), as.numeric(posterior::rhat(x)))
})
