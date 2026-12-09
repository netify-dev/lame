# a time budget holds whatever nscan is, and a budget past burn-in still returns draws

budget_panel = function(seed) {
	set.seed(seed)
	ids = sprintf("a%02d", 1:20)
	u = matrix(rnorm(40, sd = 0.7), 20, 2)
	lapply(1:4, function(t) {
		y = 1 * ((-0.5 + tcrossprod(u) + matrix(rnorm(400), 20, 20)) > 0)
		diag(y) = NA
		dimnames(y) = list(ids, ids)
		y
	})
}

budget_fit = function(Y, nscan, budget, dyn) {
	t0 = proc.time()[["elapsed"]]
	f = suppressWarnings(suppressMessages(lame(
		Y,
		R = 2,
		family = "binary",
		dynamic_uv = dyn,
		burn = 100,
		nscan = nscan,
		odens = 25,
		chains = 1L,
		max_seconds = budget,
		verbose = FALSE,
		seed = 3
	)))
	list(fit = f, seconds = proc.time()[["elapsed"]] - t0)
}

test_that("a budget holds with moving positions whatever nscan is", {
	skip_on_cran()
	Y = budget_panel(21)
	short = budget_fit(Y, 1e4, 1.5, TRUE)
	long = budget_fit(Y, 2e6, 1.5, TRUE)
	expect_lt(long$seconds, 1.5 + 1)
	expect_lt(abs(long$seconds - short$seconds), 0.75)
	expect_true(isTRUE(long$fit$terminated_early))
	expect_gt(nrow(long$fit$BETA), 0)
	expect_equal(nrow(long$fit$VC), nrow(long$fit$BETA))
	expect_equal(length(long$fit$rho_uv), nrow(long$fit$BETA))
	expect_true(all(is.finite(long$fit$BETA)))
})

test_that("a budget holds with fixed positions whatever nscan is, and a short run fills its stores", {
	skip_on_cran()
	Y = budget_panel(22)
	long = budget_fit(Y, 2e6, 1, FALSE)
	expect_lt(long$seconds, 1 + 1)
	expect_gt(nrow(long$fit$BETA), 0)
	expect_true(all(is.finite(long$fit$BETA)))
	expect_equal(dim(long$fit$GOF[[1]])[2], nrow(long$fit$BETA) + 1L)
	done = budget_fit(Y, 500, 60, FALSE)
	expect_false(isTRUE(done$fit$terminated_early))
	expect_equal(nrow(done$fit$BETA), 20L)
})
