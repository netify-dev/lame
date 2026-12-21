# repairs from the break-it harness (round 4) that the state tables cannot hold: each case is the
# harness's reproducer, its data written out

test_that("a count fit whose actor information is singular to rounding finishes (s682666b5)", {
	# four actors, one column covariate: chol() of the actor information failed at "leading minor of
	# order 8"; its log determinant is now the sum of the logs of its eigenvalues
	nm = c("x-1", "a2", "_x", "a1")
	y = matrix(c(NA, 1, 1, 1, 0, NA, 0, 0, 0, 0, NA, 0, 3, 1, 0, NA), 4, 4, dimnames = list(nm, nm))
	x = array(c(NA, -1.447, -0.259, -0.014, 0.505, 1.434, -0.543, 0.646, 0.938, -0.482, 0.093, -0.097,
		1.936, 0.636, 0.321, -0.053), c(4, 4, 1), list(nm, nm, "x1"))
	xc = matrix(c(0.678, 0.049, -0.076, -0.566), 4, 1, dimnames = list(nm, "c1"))
	said = character(0)
	f = withCallingHandlers(
		ame(y, Xdyad = x, Xcol = xc, R = 1, family = "poisson", method = "als", seed = 6216, verbose = FALSE),
		warning = function(w) { said <<- c(said, class(w)[1]); invokeRestart("muffleWarning") },
		message = function(m) invokeRestart("muffleMessage"))
	expect_s3_class(f, "ame_als")
	expect_true(all(is.finite(coef(f))))
	# six cells for eleven parameters: the fit says it did not settle and which errors it left out
	expect_true(all(said %in% c("lame_als_unsettled", "lame_als_numerical_fallback")))
	# the fallback agrees with chol() where chol() succeeds
	K = list(form = "dense", K = crossprod(matrix(rnorm(36), 6)) + diag(6))
	expect_equal(lame:::.ae_ak_logdet(K), as.numeric(determinant(K$K)$modulus), tolerance = 1e-10)
})
