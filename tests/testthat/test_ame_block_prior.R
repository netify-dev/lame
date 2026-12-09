# a continuation or extension block of ame() (start_vals given) samples under the same data-scaled
# effects prior (Sab0, eta0) as the first block

block_prior_pair = function(family, sym, xrow) {
	set.seed(31)
	n = 14
	Y = if (family == "binary") matrix(rbinom(n * n, 1, 0.3), n, n) else matrix(sample(0:3, n * n, TRUE), n, n)
	if (sym) Y[lower.tri(Y)] = t(Y)[lower.tri(Y)]
	diag(Y) = NA
	X = if (xrow) cbind(x = rnorm(n)) else NULL
	f1 = ame(
		Y,
		Xrow = X,
		family = family,
		R = 0,
		symmetric = sym,
		burn = 10,
		nscan = 20,
		odens = 2,
		gof = FALSE,
		verbose = FALSE,
		seed = 1
	)
	f2 = ame(
		Y,
		Xrow = X,
		family = family,
		R = 0,
		symmetric = sym,
		burn = 0,
		nscan = 20,
		odens = 2,
		gof = FALSE,
		verbose = FALSE,
		seed = 2,
		start_vals = f1$start_vals
	)
	list(f1 = f1, f2 = f2)
}

expect_same_block_prior = function(pr) {
	expect_false(is.null(pr$f1$prior$Sab0))
	expect_equal(pr$f2$prior$Sab0, pr$f1$prior$Sab0)
	expect_equal(pr$f2$prior$eta0, pr$f1$prior$eta0)
}

test_that("binary and ordinal continuation blocks keep the first block's effects prior", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	for (sym in c(FALSE, TRUE)) {
		expect_same_block_prior(block_prior_pair("binary", sym, TRUE))
		expect_same_block_prior(block_prior_pair("ordinal", sym, TRUE))
		expect_same_block_prior(block_prior_pair("ordinal", sym, FALSE))
	}
})
