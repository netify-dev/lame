# a constant covariate takes the place of the intercept; node coefficients labelled as built

constant_covariate_pair = function(sym) {
	set.seed(41)
	n = 12
	x = rnorm(n)
	Y = matrix(rnorm(n * n), n, n) + outer(x, x, "+")
	if (sym) Y[lower.tri(Y)] = t(Y)[lower.tri(Y)]
	diag(Y) = NA
	Xd = array(1, c(n, n, 1), dimnames = list(NULL, NULL, "one"))
	fit_one = function(intercept) {
		suppressWarnings(ame(
			Y,
			Xrow = cbind(x = x),
			Xdyad = Xd,
			family = "normal",
			R = 1,
			symmetric = sym,
			intercept = intercept,
			burn = 10,
			nscan = 20,
			odens = 2,
			gof = FALSE,
			verbose = FALSE,
			seed = 5
		))
	}
	list(dropped = fit_one(TRUE), none = fit_one(FALSE))
}

test_that("a constant covariate in place of the intercept gives the no-intercept fit (directed)", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	pr = constant_covariate_pair(FALSE)
	expect_false("intercept" %in% colnames(pr$dropped$BETA))
	expect_identical(colnames(pr$dropped$BETA), colnames(pr$none$BETA))
	expect_identical(pr$dropped$BETA, pr$none$BETA)
	expect_identical(pr$dropped$APM, pr$none$APM)
})

test_that("a constant covariate in place of the intercept gives the no-intercept fit (symmetric)", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	pr = constant_covariate_pair(TRUE)
	expect_identical(colnames(pr$dropped$BETA), c("x_node", "one_dyad"))
	expect_identical(colnames(pr$dropped$BETA), colnames(pr$none$BETA))
	expect_identical(pr$dropped$BETA, pr$none$BETA)
})
