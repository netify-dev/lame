# a time budget holds whatever nscan is, and a budget past burn-in still returns draws

# a wall-clock budget cannot be judged on a machine that runs more jobs than it has cores
skip_if_oversubscribed = function() {
	load = tryCatch(as.numeric(strsplit(readLines("/proc/loadavg", n = 1L, warn = FALSE), " ")[[1L]][1L]), error = function(e) NA_real_, warning = function(w) NA_real_)
	cores = tryCatch(parallel::detectCores(), error = function(e) NA_integer_)
	skip_if(isTRUE(load > cores), "machine load above the number of cores: wall-clock budgets are not judged")
}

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
	t0 = steady_seconds()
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
	list(fit = f, seconds = steady_seconds() - t0)
}

test_that("a budget holds with moving positions whatever nscan is", {
	skip_on_cran()
	skip_if_oversubscribed()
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
	skip_if_oversubscribed()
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

test_that("a budget holds when the stored draws are scored after the run, and leaves the draws as they are", {
	skip_on_cran()
	skip_if_oversubscribed()
	# wide count noise: each stored draw costs a scoring pass of the pointwise log-likelihood after the
	# sampling stops (save_log_lik); the budget keeps room for it
	set.seed(5)
	ids = sprintf("a%02d", 1:25)
	a = rnorm(25, 0, 0.7)
	Y = lapply(1:4, function(t) {
		y = matrix(rpois(625, exp(0.5 + outer(a, a, "+") + matrix(rnorm(625, 0, 2), 25, 25))), 25, 25)
		diag(y) = NA
		dimnames(y) = list(ids, ids)
		y
	})
	run = function(budget, nscan, ll) {
		t0 = steady_seconds()
		f = suppressWarnings(suppressMessages(lame(
			Y, R = 2, family = "poisson", burn = 50, nscan = nscan, odens = 5, chains = 1L,
			save_log_lik = ll, log_lik_path = if (identical(ll, "chunked")) tempfile("ll_") else NULL,
			max_seconds = budget, gof = FALSE, verbose = FALSE, seed = 4
		)))
		list(fit = f, seconds = steady_seconds() - t0)
	}
	# the budget starts with the call: it is set past the time this machine, under its load, needs to prepare
	# the fit and to leave the burn-in, so that draws are stored before it ends
	budget = run(Inf, 5, TRUE)$seconds + 3
	for (ll in list(TRUE, "chunked")) {
		long = run(budget, 2e6, ll)
		expect_lt(long$seconds, budget + 2)
		expect_true(isTRUE(long$fit$terminated_early))
		expect_gt(nrow(long$fit$BETA), 0)
		expect_equal(nrow(read_log_lik(long$fit)), nrow(long$fit$BETA))
	}
	# a budget that is not reached leaves the chain as it is
	free = run(Inf, 100, TRUE)
	held = run(600, 100, TRUE)
	expect_identical(held$fit$BETA, free$fit$BETA)
	expect_identical(held$fit$log_lik, free$fit$log_lik)
})
