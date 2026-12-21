# moving positions of kind "snap" on unequal time gaps: resets per unit of time, drift rho_uv^d

snapg_net = function(n = 9, m = n, periods = 5, family = "normal", symmetric = FALSE, seed = 5) {
	set.seed(seed)
	two = m != n
	rn = paste0("r", seq_len(n))
	cn = if (two) paste0("c", seq_len(m)) else rn
	u = matrix(rnorm(n * 2), n, 2)
	v = if (symmetric) u else matrix(rnorm(m * 2), m, 2)
	one = function(t) {
		u <<- 0.8 * u + matrix(rnorm(n * 2, 0, 0.4), n, 2)
		if (!symmetric) v <<- 0.8 * v + matrix(rnorm(m * 2, 0, 0.4), m, 2)
		eta = 0.2 + (if (symmetric) u %*% t(u) else u %*% t(v)) + matrix(rnorm(n * m), n, m)
		if (symmetric) eta = (eta + t(eta)) / 2
		Y = if (family == "binary") 1 * (eta > 0) else eta
		if (symmetric) Y[lower.tri(Y)] = t(Y)[lower.tri(Y)]
		if (!two) diag(Y) = NA
		dimnames(Y) = list(rn, cn)
		Y
	}
	stats::setNames(lapply(seq_len(periods), one), paste0("t", seq_len(periods)))
}

snapg_fit = function(Y, ...) {
	suppressWarnings(suppressMessages(lame(
		Y,
		R = 2,
		dynamic_uv = TRUE,
		dynamic_uv_kind = "snap",
		burn = 20,
		nscan = 40,
		odens = 4,
		chains = 1,
		seed = 7,
		verbose = FALSE,
		gof = FALSE,
		plot = FALSE,
		...
	)))
}

# records the kind and the gaps of every call of the core
snapg_spy = function(env) {
	real = lame:::.ame_core_run
	function(dat, prior, init, ctl) {
		env$kinds = c(env$kinds, if (is.null(dat$uvkind)) NA_integer_ else as.integer(dat$uvkind))
		env$gaps = c(env$gaps, list(dat$gaps))
		real(dat, prior, init, ctl)
	}
}

test_that("snap positions on unequal gaps run on the core with the gaps", {
	skip_on_cran()
	env = new.env()
	local_mocked_bindings(.ame_core_run = snapg_spy(env), .package = "lame")
	cases = list(
		dir = list(Y = snapg_net(), ti = c(1, 2, 5, 6, 8), args = list()),
		dir_k = list(
			Y = snapg_net(family = "binary"),
			ti = c(1, 1.5, 4, 5, 6.7),
			args = list(
				family = "binary",
				prior = list(snap_kappa = 1)
			)
		),
		two = list(Y = snapg_net(m = 12), ti = c(0, 0.5, 3, 4, 5.7), args = list(mode = "bipartite")),
		sym = list(Y = snapg_net(symmetric = TRUE), ti = c(1, 2, 5, 6, 8), args = list(symmetric = TRUE))
	)
	for (nm in names(cases)) {
		cs = cases[[nm]]
		env$kinds = NULL; env$gaps = NULL
		fit = do.call(snapg_fit, c(list(cs$Y, time_index = cs$ti), cs$args))
		expect_identical(env$kinds, 2L, info = nm)
		expect_equal(env$gaps[[1]], diff(cs$ti), info = nm)
		expect_true(all(fit$pi_snap > 0 & fit$pi_snap < 1), info = nm)
		expect_true(all(is.finite(fit$rho_uv)) && all(is.finite(fit$sigma_uv)), info = nm)
		# a fractional gap keeps rho_uv at or above 0
		if (any(diff(cs$ti) %% 1 != 0)) expect_true(all(fit$rho_uv >= 0), info = nm)
		# the reset records: NA in the first period, probabilities after it
		expect_true(all(is.na(fit$snap_prob[, 1])), info = nm)
		expect_true(all(fit$snap_prob[, -1] >= 0 & fit$snap_prob[, -1] <= 1, na.rm = TRUE), info = nm)
		if (nm == "two") expect_identical(dim(fit$snap_prob_v), c(12L, 5L))
	}
})

test_that("snap on equal gaps gives the draws of a fit without time_index; gaps change them", {
	skip_on_cran()
	Y = snapg_net(periods = 4)
	f0 = snapg_fit(Y)
	f1 = snapg_fit(Y, time_index = 11:14)
	for (el in c("BETA", "U", "V", "rho_uv", "sigma_uv", "pi_snap", "snap_prob", "snap_prob_v", "YPM"))
		expect_identical(f1[[el]], f0[[el]], info = el)
	expect_identical(
		predict(f1, h = 2, n_draws = 5, by_draw = TRUE, type = "link", seed = 3),
		predict(f0, h = 2, n_draws = 5, by_draw = TRUE, type = "link", seed = 3)
	)
	fg = snapg_fit(Y, time_index = c(1, 2, 5, 6))
	expect_false(identical(fg$pi_snap, f0$pi_snap))
	expect_false(identical(fg$U, f0$U))
})

test_that("a forecast step resets over gap d with probability 1 - (1 - pi)^d", {
	step = lame:::.lame_forecast_uv_step
	n = 40000
	state = matrix(100, n, 1)
	set.seed(1)
	# rho 1 and a tiny sd: a reset lands near 0 (kappa tiny), a drift stays near 100
	x = step(state, 1, 1e-8, "snap", pi = 0.2, kappa = 1e-8, d = 3)
	expect_equal(mean(abs(x) < 1), 1 - 0.8^3, tolerance = 0.015)
	x = step(state, 1, 1e-8, "snap", pi = 0.2, kappa = 1e-8, d = 0.5)
	expect_equal(mean(abs(x) < 1), 1 - sqrt(0.8), tolerance = 0.015)
	# a unit gap draws with probability pi itself
	set.seed(2)
	a = step(state, 1, 1e-8, "snap", pi = 0.1, kappa = 1e-8, d = 1)
	set.seed(2)
	b = step(state, 1, 1e-8, "snap", pi = 0.1, kappa = 1e-8)
	expect_identical(a, b)
})

test_that("forecasts, simulate() and summary() of a gapped snap fit step over the gaps", {
	skip_on_cran()
	Y = snapg_net()
	ti = c(1, 2, 5, 6, 8)
	fg = snapg_fit(Y, time_index = ti)
	real_fc = lame:::.lame_forecast_uv_step
	took = list()
	local_mocked_bindings(.lame_forecast_uv_step = function(state, rho, sigma, kind, pi, kappa, nu, d) {
		took[[length(took) + 1L]] <<- c(rho = rho, sigma = sigma, pi = pi, kappa = kappa, d = d)
		real_fc(state, rho, sigma, kind, pi, kappa, nu, d)
	}, .package = "lame")
	fc = predict(fg, h = 2, n_draws = 1, by_draw = TRUE, type = "link", seed = 1)
	expect_true(all(is.finite(fc[rep(as.vector(diag(dim(fc)[1L]) == 0), length(fc) / dim(fc)[1L]^2)])))
	i = attr(fc, "draw_index")
	r = fg$rho_uv[i]; s = fg$sigma_uv[i]
	# the last fitted gap (2) into each forecast period, the linked reset scale = the stationary sd
	expect_equal(unname(took[[1]]), c(r^2, s * sqrt((1 - r^4) / (1 - r^2)), fg$pi_snap[i], s / sqrt(1 - r^2), 2))
	expect_equal(vapply(took, function(z) z[["d"]], 0), rep(2, 4))
	real_step = lame:::.lame_uv_gap_step
	seen = numeric(0)
	local_mocked_bindings(.lame_uv_gap_step = function(rho, d) {
		seen <<- c(seen, d)
		real_step(rho, d)
	}, .package = "lame")
	sm = simulate(fg, nsim = 1, type = "approximate", seed = 1)
	expect_equal(seen, c(1, 3, 1, 2))
	expect_s3_class(summary(fg), "summary.lame")
	expect_true(any(grepl("pi_snap", capture.output(print(summary(fg))))))
	tp = trace_plot(fg)
	expect_true(!is.null(tp))
})
