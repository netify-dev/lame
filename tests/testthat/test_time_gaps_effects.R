# moving effects over unequal time_index gaps: ar(1) per unit of time, random-walk intercept

gfe_panel = function(n = 8, m = n, TT = 5, seed = 31, sym = FALSE) {
	set.seed(seed)
	rn = sprintf("a%d", seq_len(n))
	cn = if (m == n) rn else sprintf("b%d", seq_len(m))
	Y = lapply(seq_len(TT), function(t) {
		y = matrix(rnorm(n * m), n, m)
		if (sym) y = (y + t(y)) / 2
		if (m == n) diag(y) = NA
		dimnames(y) = list(rn, cn)
		y
	})
	names(Y) = sprintf("t%d", seq_len(TT))
	Y
}

gfe_fit = function(Y, time_index = NULL, ...) {
	args = modifyList(
		list(
			R = 0, dynamic_ab = TRUE, chains = 1, burn = 40, nscan = 120, odens = 4, seed = 5,
			verbose = FALSE, gof = FALSE, plot = FALSE
		),
		list(...)
	)
	suppressWarnings(suppressMessages(do.call(lame, c(list(Y, time_index = time_index), args))))
}

gfe_spy = function(env) {
	real = lame:::.ame_core_run
	function(dat, prior, init, ctl) {
		env$gaps = c(env$gaps, list(dat$gaps))
		real(dat, prior, init, ctl)
	}
}

test_that("moving effects on unequal gaps run on the core, which receives the gaps", {
	skip_on_cran()
	env = new.env()
	local_mocked_bindings(.ame_core_run = gfe_spy(env), .package = "lame")
	ti = c(1, 2, 5, 6, 7.5)
	Y = gfe_panel()
	for (args in list(
		list(),
		list(intercept = FALSE),
		list(R = 2, dynamic_uv = TRUE, prior = list(als_start = FALSE)),
		list(dynamic_rho = TRUE)
	)) {
		env$gaps = NULL
		f = do.call(gfe_fit, c(list(Y, time_index = ti), args))
		expect_identical(env$gaps, list(diff(ti)))
		expect_true(all(is.finite(f$rho_ab)) && all(is.finite(f$sigma_ab)) && all(is.finite(f$a_dynamic)))
	}
	env$gaps = NULL
	fb = gfe_fit(gfe_panel(n = 6, m = 9), time_index = ti, mode = "bipartite")
	fs = gfe_fit(gfe_panel(sym = TRUE), time_index = ti, symmetric = TRUE)
	expect_identical(env$gaps, list(diff(ti), diff(ti)))
	# a negative persistence is not defined over a fractional gap
	for (f in list(fb, fs)) expect_true(all(f$rho_ab >= 0) && all(is.finite(f$b_dynamic)))
})

test_that("equal time_index gaps give the draws of a call without time_index", {
	skip_on_cran()
	for (case in list(
		list(Y = gfe_panel()),
		list(Y = gfe_panel(), intercept = FALSE),
		list(Y = gfe_panel(n = 6, m = 9), mode = "bipartite"),
		list(Y = gfe_panel(sym = TRUE), symmetric = TRUE)
	)) {
		Y = case$Y
		args = case[names(case) != "Y"]
		f0 = do.call(gfe_fit, c(list(Y), args))
		for (ti in list(1:5, 11:15)) {
			f1 = do.call(gfe_fit, c(list(Y, time_index = ti), args))
			for (nm in c(
				"BETA", "VC", "a_dynamic", "b_dynamic", "rho_ab", "sigma_ab"
			)) expect_identical(f1[[nm]], f0[[nm]])
		}
	}
})

test_that("unequal gaps change the moving effects' target", {
	skip_on_cran()
	Y = gfe_panel()
	f1 = gfe_fit(Y, time_index = 1:5)
	fg = gfe_fit(Y, time_index = c(1, 2, 5, 6, 9))
	expect_false(identical(fg$rho_ab, f1$rho_ab))
	expect_false(identical(fg$a_dynamic, f1$a_dynamic))
})

test_that("the deviations over a long gap forget more: a strong ar(1) is recovered per unit of time", {
	skip_on_cran()
	set.seed(7)
	n = 25; ti = c(1, 2, 6, 7, 11, 12, 16, 17); TT = length(ti); rho = 0.8; vst = 0.6
	dev = function() {
		x = numeric(TT); x[1] = rnorm(1, 0, sqrt(vst))
		for (t in 2:TT) { f = rho^(ti[t] - ti[t - 1]); x[t] = f * x[t - 1] + rnorm(1, 0, sqrt(vst * (1 - f^2))) }
		x
	}
	A = t(replicate(n, dev())); B = t(replicate(n, dev()))
	nm = sprintf("a%02d", seq_len(n))
	Y = lapply(seq_len(TT), function(t) {
		y = outer(A[, t], B[, t], "+") + matrix(rnorm(n * n, 0, 0.5), n)
		diag(y) = NA
		dimnames(y) = list(nm, nm)
		y
	})
	fa = gfe_fit(Y, time_index = ti, burn = 200, nscan = 1000, odens = 5)
	fb = gfe_fit(Y, burn = 200, nscan = 1000, odens = 5)
	# per unit of time the gap-aware fit finds the persistence; one step per period makes it look weaker
	expect_lt(abs(mean(fa$rho_ab) - rho), 0.1)
	expect_lt(mean(fb$rho_ab), mean(fa$rho_ab) - 0.1)
})

test_that("simulate(), forecasts and summary() step the effects over the gaps", {
	skip_on_cran()
	Y = gfe_panel()
	ti = c(1, 2, 5, 6, 8)
	fg = gfe_fit(Y, time_index = ti, intercept = FALSE)
	expect_equal(lame:::.lame_ab_period_gaps(fg, 7), c(1, 3, 1, 2, 2, 2))
	real_step = getFromNamespace(".lame_uv_gap_step", "lame")
	seen = numeric(0)
	local_mocked_bindings(.lame_uv_gap_step = function(rho, d) {
		seen <<- c(seen, d)
		real_step(rho, d)
	}, .package = "lame")
	invisible(simulate(fg, nsim = 1, n_time = 7, type = "approximate", seed = 1))
	expect_equal(seen, c(1, 3, 1, 2, 2, 2))
	# a forecast period is the last fitted gap away (rows and columns, each of h = 2 steps)
	seen = numeric(0)
	invisible(predict(fg, h = 2, n_draws = 1, by_draw = TRUE, seed = 1))
	expect_equal(seen, rep(2, 4))
	# the propagation itself: coefficient rho^d, innovation sd sigma sqrt((1 - rho^(2 d)) / (1 - rho^2))
	prop = getFromNamespace(".propagate_ar1_vec", "lame")
	expect_equal(prop(c(1, -2), 0.8, 0, 2, gaps = c(3, 0.5))[2, ], c(1, -2) * 0.8^3.5)
	set.seed(2)
	z = prop(rep(0, 20000), 0.8, 0.3, 1, gaps = 3)
	expect_equal(sd(z[1, ]), 0.3 * sqrt((1 - 0.8^6) / (1 - 0.8^2)), tolerance = 0.03)
	# summary: a fractional gap puts rho_ab on [0, 0.99)
	tn = getFromNamespace(".lame_truncnorm_sd", "lame")
	ff = gfe_fit(Y, time_index = c(1, 1.5, 4, 5.7, 7))
	x = summary(ff)$persistence_prior_check
	expect_equal(x$prior_sd[x$parameter == "rho_ab"], tn(ff$prior$rho_ab_mean, ff$prior$rho_ab_sd, 0, 0.99))
	x = summary(fg)$persistence_prior_check
	expect_equal(x$prior_sd[x$parameter == "rho_ab"], tn(fg$prior$rho_ab_mean, fg$prior$rho_ab_sd, -0.99, 0.99))
})

test_that("equal gaps keep simulate(), forecasts and summary() of moving effects", {
	skip_on_cran()
	Y = gfe_panel()
	f0 = gfe_fit(Y, intercept = FALSE)
	f1 = gfe_fit(Y, time_index = 1:5, intercept = FALSE)
	expect_identical(predict(f1, h = 2, seed = 3), predict(f0, h = 2, seed = 3))
	expect_identical(
		simulate(f1, nsim = 2, n_time = 7, type = "approximate", seed = 3)$Y,
		simulate(f0, nsim = 2, n_time = 7, type = "approximate", seed = 3)$Y
	)
	expect_identical(summary(f1)$persistence_prior_check, summary(f0)$persistence_prior_check)
})

test_that("the dynamic ALS start of moving effects takes the gaps", {
	skip_on_cran()
	Y = gfe_panel(n = 10, TT = 5, seed = 8)
	start_fit = function(ti, ...) lame(
		Y,
		R = 0,
		family = "normal",
		dynamic_ab = TRUE,
		method = "als",
		time_index = ti,
		verbose = FALSE,
		prior = structure(list(), lame_als_estimator = "none"),
		...
	)
	a0 = start_fit(NULL)
	a1 = start_fit(1:5)
	expect_no_warning({
		ag = start_fit(c(1, 2, 6, 7, 9))
	})
	expect_identical(a1$a_dynamic, a0$a_dynamic)
	expect_identical(a1$b_dynamic, a0$b_dynamic)
	expect_true(isTRUE(ag$converged))
	expect_false(isTRUE(all.equal(ag$sigma_ab, a0$sigma_ab)))
	# path penalty and stationarity check follow the gap-aware ar(1) and the random-walk intercept
	pen = getFromNamespace(".lda_beta_path_penalty", "lame")
	set.seed(3)
	x = rnorm(5); gaps = c(1, 3, 0.5, 2)
	expect_equal(drop(t(x) %*% pen(5, 1.3, "ar1", 1, gaps) %*% x), 1.3 * sum(diff(x)^2 / gaps))
	expect_equal(drop(t(x) %*% pen(5, 1.3, "rw1", 1, gaps) %*% x), 1.3 * sum(diff(x)^2 / gaps))
	expect_identical(pen(5, 1.3, "ar1", 0.6, gaps), pen(5, 1.3, "ar1", 0.6, NULL))
})
