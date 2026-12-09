test_that("nodal dynamics without an intercept preserve unconstrained actor levels", {
	set.seed(9931)
	Y = lapply(1:3, function(t) {
		y = matrix(rnorm(36), 6, 6)
		diag(y) = NA_real_
		y
	})
	Xr = lapply(
		Y,
		function(y) matrix(
			rnorm(6),
			6,
			1,
			dimnames = list(NULL, "x")
		)
	)
	f = suppressMessages(lame(
		Y,
		Xrow = Xr,
		family = "normal",
		R = 0,
		intercept = FALSE,
		dynamic_beta = "row",
		dcor = FALSE,
		nscan = 20,
		burn = 10,
		odens = 1,
		seed = 678,
		posterior_opts = list(save_ab = TRUE, thin_ab = 1),
		verbose = FALSE,
		gof = FALSE
	))
	s = f$start_vals$checkpoint_state$values
	expect_gt(abs(sum(s$a)), 1e-6)
	expect_gt(abs(sum(s$b)), 1e-6)
	expect_true(all(is.finite(f$BETA)))
})
