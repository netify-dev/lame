# explicit ordinal cutpoints on the compiled core: calls, update, stored fields, recovery, methods

ecc_net = function(n = 16L, alpha = c(0, 0.8, 1.6), rho = 0.4, seed = 2L, sym = FALSE) {
	set.seed(seed)
	nm = sprintf("a%02d", seq_len(n))
	X = array(rnorm(n * n), c(n, n, 1L), dimnames = list(nm, nm, "x"))
	if (sym) X[, , 1] = (X[, , 1] + t(X[, , 1])) / 2
	a = rnorm(n, 0, 0.3); b = if (sym) a else rnorm(n, 0, 0.3)
	z1 = matrix(rnorm(n * n), n); z2 = matrix(rnorm(n * n), n)
	e = z1; lo = lower.tri(e)
	e[lo] = if (sym) t(z1)[lo] else rho * t(z1)[lo] + sqrt(1 - rho^2) * z2[lo]
	z = 0.6 + 0.5 * X[, , 1] + outer(a, b, "+") + e
	y = matrix(findInterval(z, alpha) + 1, n, n, dimnames = list(nm, nm))
	diag(y) = NA
	list(Y = y, X = X)
}

ecc_spy = function(env) {
	real = lame:::.ame_core_run
	function(dat, prior, init, ctl) {
		env$calls = c(env$calls, isTRUE(dat$ord_ex))
		real(dat, prior, init, ctl)
	}
}

ecc_args = function(d, ...) modifyList(
	list(
		d$Y,
		Xdyad = d$X,
		family = "ordinal",
		ordinal_cutpoints = "explicit",
		burn = 50,
		nscan = 200,
		odens = 5,
		chains = 1,
		seed = 3,
		verbose = FALSE,
		gof = FALSE,
		plot = FALSE
	),
	list(...)
)
ecc_ame = function(d, ...) suppressWarnings(suppressMessages(do.call(ame, ecc_args(d, ...))))
ecc_lame = function(d, ...) suppressWarnings(suppressMessages(do.call(lame, ecc_args(d, ...))))

test_that("explicit cutpoints of ame() run on the core for each design", {
	skip_on_cran()
	env = new.env()
	local_mocked_bindings(.ame_core_run = ecc_spy(env), .package = "lame")
	d = ecc_net()
	ds = ecc_net(sym = TRUE)
	for (case in list(
		list(d = d, a = list(R = 0), up = "conditional_gibbs"),
		list(d = d, a = list(R = 2, intercept = TRUE), up = "conditional_gibbs"),
		list(d = d, a = list(R = 1, dcor = FALSE), up = "marginal_cowles"),
		list(d = ds, a = list(R = 1, symmetric = TRUE), up = "marginal_cowles")
	)) {
		env$calls = NULL
		fit = do.call(ecc_ame, c(list(case$d), case$a))
		expect_identical(env$calls, TRUE)
		expect_identical(fit$ordinal_cutpoints, "explicit")
		expect_identical(fit$ordinal_cutpoint_update, case$up)
		expect_identical(colnames(fit$ALPHA), c("alpha_2", "alpha_3"))
		expect_identical(nrow(fit$ALPHA), nrow(fit$BETA))
		expect_true(all(fit$ALPHA[, 1] > 0 & fit$ALPHA[, 2] > fit$ALPHA[, 1]))
		expect_equal(unname(fit$alpha_post_mean), unname(c(0, colMeans(fit$ALPHA))))
		expect_identical(fit$ordinal_levels, c(1, 2, 3, 4))
	}
})

test_that("explicit cutpoints of lame() run on the core, two categories and moving positions included", {
	skip_on_cran()
	env = new.env()
	local_mocked_bindings(.ame_core_run = ecc_spy(env), .package = "lame")
	nets = lapply(1:3, function(t) ecc_net(n = 12L, seed = 10L + t))
	d = list(Y = lapply(nets, `[[`, "Y"), X = lapply(nets, `[[`, "X"))
	fit = ecc_lame(d, R = 1, dynamic_uv = TRUE)
	expect_identical(env$calls, TRUE)
	expect_identical(dim(fit$ALPHA), c(40L, 2L))
	expect_identical(fit$ordinal_cutpoint_update, "conditional_gibbs")
	env$calls = NULL
	d2 = list(Y = lapply(d$Y, function(y) 1 * (y > 2)), X = d$X)
	f2 = ecc_lame(d2, R = 0)
	expect_identical(env$calls, TRUE)
	expect_null(f2$ALPHA)
	expect_equal(unname(f2$alpha_post_mean), 0)
	# moving effects with an intercept: the intercept is an rw1 path
	env$calls = NULL
	f3 = ecc_lame(d, R = 0, dynamic_ab = TRUE, intercept = TRUE)
	expect_true(length(env$calls) >= 1L && all(env$calls))
	expect_true(all(is.finite(f3$ALPHA)))
	expect_identical(length(dim(f3$BETA)), 3L)
	expect_true(isTRUE(f3$dynamic_intercept_from_ab))
	env$calls = NULL
	f4 = ecc_lame(d, R = 0, dynamic_ab = TRUE)
	expect_identical(env$calls, TRUE)
	expect_true(all(is.finite(f4$ALPHA)))
})

test_that("known cutpoints are recovered on the core (directed with the correlation, and independent cells)", {
	skip_on_cran()
	d = ecc_net(n = 30L, alpha = c(0, 0.8, 1.6), seed = 21L)
	for (dc in c(TRUE, FALSE)) {
		fit = ecc_ame(d, R = 0, intercept = TRUE, dcor = dc, burn = 300, nscan = 2000, odens = 10)
		expect_lt(max(abs(fit$alpha_post_mean - c(0, 0.8, 1.6))), 0.3)
	}
})

test_that("methods of a core fit read the saved cutpoints", {
	skip_on_cran()
	d = ecc_net(n = 12L)
	fit = ecc_ame(d, R = 1, save_log_lik = TRUE)
	lev = fit$ordinal_levels
	sims = simulate(fit, nsim = 3, seed = 1)
	vals = unlist(lapply(sims$Y, function(s) s[!is.na(s)]))
	expect_true(all(vals %in% lev))
	p = predict(fit, newdata = d$X)
	expect_true(all(p[!is.na(p)] >= min(lev) & p[!is.na(p)] <= max(lev)))
	# pointwise log-likelihood under each saved cutpoint draw (waic for independent cells)
	ll = read_log_lik(fit)
	expect_identical(nrow(as.matrix(ll)), nrow(fit$BETA))
	expect_true(all(is.finite(as.matrix(ll)[!is.na(as.matrix(ll))])))
	f0 = ecc_ame(d, R = 1, dcor = FALSE, save_log_lik = TRUE)
	expect_true(all(is.finite(unlist(suppressWarnings(waic(f0))$estimates))))
	expect_true(all(fit$YPM[!is.na(fit$YPM)] >= min(lev) & fit$YPM[!is.na(fit$YPM)] <= max(lev)))
})
