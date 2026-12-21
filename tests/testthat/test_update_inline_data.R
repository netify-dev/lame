# update() on a fit whose data argument was written as an expression in the call

test_that("update() refits when the data argument was an expression with names of its own", {
	skip_on_cran()
	data(YX_bin_list)
	fit = lame(lapply(YX_bin_list$Y, function(y) 1 * (y > 0)), YX_bin_list$X, family = "binary",
		burn = 5, nscan = 20, odens = 1, verbose = FALSE, chains = 1)
	fit_dyn = update(fit, dynamic_beta = "dyad")
	expect_s3_class(fit_dyn, "lame")
	expect_length(dim(fit_dyn$BETA), 3)
})
