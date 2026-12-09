# coefficient paths under a dyadic correlation that varies by period
skip_on_cran()

test_that("dynamic_rho takes the dynamic_ab intercept path and user coefficient blocks", {
	set.seed(21)
	n = 12L; nt = 4L
	nm = sprintf("a%02d", seq_len(n))
	shift = c(-1, -.3, .3, 1)
	X = lapply(seq_len(nt), function(t) array(rnorm(n * n), c(n, n, 1L), dimnames = list(nm, nm, "x")))
	Y = lapply(seq_len(nt), function(t) {
		e = matrix(rnorm(n * n), n); e = e + .5 * t(e)
		m = shift[t] + .5 * X[[t]][, , 1] + outer(rnorm(n, 0, .3), rnorm(n, 0, .3), "+") + e
		diag(m) = NA; dimnames(m) = list(nm, nm); m
	})
	go = function(...) suppressWarnings(suppressMessages(lame(
		Y,
		Xdyad = X,
		R = 0,
		family = "normal",
		dynamic_rho = TRUE,
		burn = 100,
		nscan = 400,
		odens = 5,
		chains = 1,
		verbose = FALSE,
		gof = FALSE,
		...
	)))
	f = go(dynamic_ab = TRUE)
	expect_true(isTRUE(f$dynamic_intercept_from_ab))
	expect_length(dim(f$BETA), 3L)
	expect_identical(f$tryErrorChecks$beta, 0)
	expect_gt(stats::cor(apply(f$BETA[, 1, ], 2, mean), shift), .9)
	expect_identical(dim(f$RHO), c(80L, nt))
	g = go(dynamic_beta = "dyad")
	expect_identical(g$dynamic_beta_kind_by_block, c(dyad = "ar1"))
	expect_identical(g$tryErrorChecks$beta, 0)
	expect_identical(g$tryErrorChecks$betaAB, 0)
})
