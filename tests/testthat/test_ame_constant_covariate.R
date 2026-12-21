# a constant covariate beside the intercept is dropped before fitting, with a message, and the fit is
# the fit without it; without an intercept it is the intercept, and the node coefficients are labelled
# as built

constant_covariate_pair = function(sym) {
	set.seed(41)
	n = 12
	x = rnorm(n)
	Y = matrix(rnorm(n * n), n, n) + outer(x, x, "+")
	if (sym) Y[lower.tri(Y)] = t(Y)[lower.tri(Y)]
	diag(Y) = NA
	Xd = array(1, c(n, n, 1), dimnames = list(NULL, NULL, "one"))
	fit_one = function(intercept, xd = Xd) {
		suppressWarnings(ame(
			Y,
			Xrow = cbind(x = x),
			Xdyad = xd,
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
	m = NULL
	dropped = withCallingHandlers(fit_one(TRUE), message = function(c) {
		if (inherits(c, "lame_constant_covariate")) m <<- c
		invokeRestart("muffleMessage")
	})
	list(dropped = dropped, message = m, without = suppressMessages(fit_one(TRUE, NULL)), none = fit_one(FALSE))
}

test_that("a constant covariate beside the intercept is dropped; without one it fits (directed)", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	pr = constant_covariate_pair(FALSE)
	expect_s3_class(pr$message, "lame_constant_covariate")
	expect_match(conditionMessage(pr$message), "one (Xdyad)", fixed = TRUE)
	expect_identical(pr$dropped$BETA, pr$without$BETA)
	expect_identical(colnames(pr$dropped$BETA), c("intercept", "x_row"))
	expect_true("one_dyad" %in% colnames(pr$none$BETA))
	expect_false("intercept" %in% colnames(pr$none$BETA))
	expect_true(all(is.finite(pr$none$BETA)))
})

test_that("a constant covariate beside the intercept is dropped; without one it fits (symmetric)", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	pr = constant_covariate_pair(TRUE)
	expect_s3_class(pr$message, "lame_constant_covariate")
	expect_identical(pr$dropped$BETA, pr$without$BETA)
	expect_identical(colnames(pr$none$BETA), c("x_node", "one_dyad"))
	expect_true(all(is.finite(pr$none$BETA)))
})
