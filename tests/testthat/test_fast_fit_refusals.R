# a fast fit whose observed cells do not determine a finite solution is refused in words that say so,
# before any estimate is reported

test_that("a count network too small for its effects is refused, not returned with unbounded fitted means", {
	# four actors, five observed dyads, one of them a tie: the fitted posterior mean was Inf on most cells
	Y = structure(
		c(NA, NA, 1, 0, NA, NA, 0, 0, 1, 0, NA, NA, 0, 0, NA, NA), dim = c(4L, 4L),
		dimnames = list(c("a02", "a04", "a01", "a03"), c("a02", "a04", "a01", "a03"))
	)
	Xrow = matrix(c(-0.0456, -1.4996, -1.1668, 0.7429), 4, 1, dimnames = list(rownames(Y), "r1"))
	e = tryCatch(
		suppressWarnings(ame(Y, Xrow = Xrow, R = 0, family = "poisson", symmetric = TRUE, method = "als", verbose = FALSE)),
		error = function(e) e
	)
	expect_s3_class(e, "lame_als_convergence")
	expect_match(conditionMessage(e), "do not determine a finite fast fit")
	expect_match(conditionMessage(e), "mcmc", fixed = TRUE)
})
