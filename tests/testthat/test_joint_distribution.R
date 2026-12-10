# joint-distribution test (geweke 2004) of the compiled sampler over twelve configurations
skip_on_cran()

test_that("every step of the compiled sampler leaves the joint distribution of state and data invariant", {
	skip_on_cran()
	z = jd_check(7100L)
	for (nm in names(z)) {
		worst = names(z[[nm]])[which.max(abs(z[[nm]]))]
		expect_lt(max(abs(z[[nm]])), jd_bound, label = paste0(nm, " (", worst, ")"))
	}
})
