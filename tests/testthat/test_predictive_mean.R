# posterior predictive mean: fitted probabilities strictly inside (0, 1), missing pattern of YPM

test_that("a short binary fit has fitted probabilities strictly inside (0, 1)", {
	skip_on_cran()
	set.seed(13)
	n = 12
	nm = sprintf("a%02d", seq_len(n))
	Y = 1 * (matrix(rnorm(n * n), n, n) + outer(rnorm(n), rnorm(n), "+") > 0)
	diag(Y) = NA
	dimnames(Y) = list(nm, nm)
	fit = suppressWarnings(ame(
		Y,
		R = 0,
		family = "binary",
		burn = 10,
		nscan = 40,
		odens = 2,
		chains = 1,
		verbose = FALSE
	))
	p = fitted(fit)[row(Y) != col(Y)]
	expect_true(all(p > 0 & p < 1))
	# 20 stored draws: a share of simulated ties would be a multiple of 1/20
	expect_true(any(abs(p * 20 - round(p * 20)) > 1e-6))
})

test_that("YPM keeps the missing-value pattern of the replicates", {
	skip_on_cran()
	set.seed(14)
	n = 10
	nm = sprintf("a%02d", seq_len(n))
	mk = function() {
		Y = 1 * (matrix(rnorm(n * n), n, n) > 0)
		diag(Y) = NA
		dimnames(Y) = list(nm, nm)
		Y
	}
	Y = mk()
	Y[2, 5] = NA
	fit = suppressWarnings(ame(
		Y,
		R = 0,
		family = "binary",
		burn = 10,
		nscan = 20,
		odens = 2,
		chains = 1,
		verbose = FALSE
	))
	expect_identical(unname(is.na(fit$YPM)), row(Y) == col(Y))

	Y_list = list(mk(), mk())
	Y_list[[2]][3, 7] = NA
	fit = suppressWarnings(lame(
		Y_list,
		R = 0,
		family = "binary",
		burn = 10,
		nscan = 20,
		odens = 2,
		chains = 1,
		verbose = FALSE
	))
	for (k in 1:2) {
		expect_identical(unname(is.na(fit$YPM[[k]])), row(Y) == col(Y))
	}
})
