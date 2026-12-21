# moving positions over unequal time_index gaps: an ar(1) per unit of time_index

gap_panel = function(n = 8, TT = 4, seed = 31) {
	set.seed(seed)
	nm = sprintf("a%d", seq_len(n))
	Y = lapply(seq_len(TT), function(t) {
		m = matrix(rnorm(n * n), n, n)
		diag(m) = NA
		dimnames(m) = list(nm, nm)
		m
	})
	names(Y) = sprintf("t%d", seq_len(TT))
	Y
}

gap_fit = function(Y, time_index = NULL, family = "normal", symmetric = FALSE) {
	suppressWarnings(suppressMessages(lame(
		Y,
		R = 2,
		family = family,
		dynamic_uv = TRUE,
		symmetric = symmetric,
		time_index = time_index,
		chains = 1,
		burn = 40,
		nscan = 80,
		odens = 4,
		seed = 5,
		verbose = FALSE,
		gof = FALSE,
		plot = FALSE,
		prior = list(als_start = FALSE)
	)))
}

test_that("equal time_index gaps give the draws of a call without time_index", {
	skip_on_cran()
	Y = gap_panel()
	f0 = gap_fit(Y)
	f1 = gap_fit(Y, time_index = 1:4)
	f2 = gap_fit(Y, time_index = 11:14)
	for (f in list(f1, f2)) {
		expect_identical(f$BETA, f0$BETA)
		expect_identical(f$VC, f0$VC)
		expect_identical(f$U, f0$U)
		expect_identical(f$V, f0$V)
		expect_identical(f$rho_uv, f0$rho_uv)
	}
})

test_that("unequal time_index gaps reach the moving positions", {
	skip_on_cran()
	Y = gap_panel()
	f0 = gap_fit(Y)
	fi = gap_fit(Y, time_index = c(1, 2, 5, 6))
	ff = gap_fit(Y, time_index = c(1, 1.5, 4, 5.7))
	expect_false(identical(fi$rho_uv, f0$rho_uv))
	expect_false(identical(fi$U, f0$U))
	# a negative persistence is not defined over a fractional gap
	expect_true(all(ff$rho_uv >= 0))
	expect_true(all(is.finite(ff$rho_uv)) && all(is.finite(ff$U)))
	Ys = lapply(Y, function(m) { m = (m + t(m)) / 2; m })
	fs = gap_fit(Ys, time_index = c(1, 1.5, 4, 5.7), symmetric = TRUE)
	expect_true(all(fs$rho_uv >= 0) && all(is.finite(fs$U)))
})

test_that("the dynamic ALS path penalty follows the gap-aware ar(1)", {
	pen = getFromNamespace(".lda_path_penalty_weighted", "lame")
	set.seed(3)
	x = rnorm(5); w = runif(5, 0.5, 2)
	for (rho in c(0, 0.6, 1)) {
		gaps = c(1, 3, 0.5, 2)
		K = pen(5, 1.3, w, rho, gaps)
		f = rho^gaps
		v = if (rho == 1) gaps else (1 - f^2) / (1 - rho^2)
		expect_equal(drop(t(x) %*% K %*% x), 1.3 * sum(w[-1] * (x[-1] - f * x[-5])^2 / v))
		expect_identical(pen(5, 1.3, w, rho, c(1, 1, 1, 1)), pen(5, 1.3, w, rho, NULL))
	}
	gaps_of = getFromNamespace(".lda_time_gaps", "lame")
	expect_null(gaps_of(11:14, 4L))
	expect_equal(gaps_of(c(1, 2, 5, 6), 4L), c(1, 3, 1))
	expect_error(gaps_of(c(1, 3, 2, 4), 4L), "strictly increasing")
})

test_that("the dynamic ALS start of moving positions takes the gaps", {
	skip_on_cran()
	Y = gap_panel(n = 10, TT = 5, seed = 8)
	start_fit = function(ti) suppressWarnings(lame(
		Y,
		R = 2,
		family = "normal",
		dynamic_uv = TRUE,
		method = "als",
		time_index = ti,
		verbose = FALSE,
		prior = structure(list(), lame_als_estimator = "none")
	))
	a0 = start_fit(NULL)
	a1 = start_fit(1:5)
	ag = start_fit(c(1, 2, 6, 7, 9))
	expect_identical(a1$U, a0$U)
	expect_false(isTRUE(all.equal(ag$U, a0$U)))
	expect_true(all(is.finite(ag$U)))
	# the public dynamic ALS estimator moves its paths one step per period: unequal gaps are refused
	expect_error(
		lame(
			Y,
			R = 2,
			family = "normal",
			dynamic_uv = TRUE,
			method = "als",
			time_index = c(1, 2, 6, 7, 9),
			verbose = FALSE
		),
		class = "lame_als_model_argument"
	)
})

test_that("position transitions over a gap, and the gaps a fit's positions take", {
	step = getFromNamespace(".lame_uv_gap_step", "lame")
	expect_identical(step(0.8, 1), list(f = 0.8, q = 1))
	s3 = step(0.8, 3)
	expect_equal(s3$f, 0.8^3)
	expect_equal(s3$q, (1 - 0.8^6) / (1 - 0.8^2))
	gaps = getFromNamespace(".lame_uv_period_gaps", "lame")
	f = list(
		family = "normal",
		mode = "unipartite",
		dynamic_uv = TRUE,
		dynamic_uv_kind = "ar1",
		dynamic_ab = FALSE,
		dynamic_rho = FALSE,
		BETA = matrix(0, 2, 1),
		ordinal_cutpoints = "data_induced",
		time_index = c(1, 2, 5, 6, 8)
	)
	# the fitted gaps, then the last one past the fitted periods
	expect_equal(gaps(f, 7), c(1, 3, 1, 2, 2, 2))
	expect_equal(gaps(f, 3), c(1, 3))
	# other model classes take the gaps in their positions too
	for (chg in list(
		list(BETA = array(0, c(2, 1, 5)), beta_dynamic_groups = "dyad", beta_dynamic_mask = TRUE),
		list(dynamic_ab = TRUE),
		list(dynamic_uv_kind = "t"),
		list(dynamic_uv_kind = "snap"),
		list(dynamic_beta_per_actor = "row"),
		list(family = "ordinal", ordinal_cutpoints = "explicit"),
		list(symmetric = TRUE, beta_dynamic_groups = c("intercept", "dyad"), beta_dynamic_mask = c(TRUE, TRUE)),
		list(symmetric = TRUE, beta_dynamic_groups = c("intercept", "row"), beta_dynamic_mask = c(FALSE, TRUE))
	)) {
		g = modifyList(f, chg)
		expect_equal(gaps(g, 7), c(1, 3, 1, 2, 2, 2))
	}
	# ordinal fits with moving effects and an intercept
	for (chg in list(
		list(family = "ordinal", ordinal_cutpoints = "explicit", dynamic_ab = TRUE, intercept = TRUE),
		list(family = "ordinal", dynamic_ab = TRUE, intercept = TRUE, dynamic_uv_kind = "snap")
	)) {
		g = modifyList(f, chg)
		expect_equal(gaps(g, 7), c(1, 3, 1, 2, 2, 2))
	}
	expect_equal(gaps(modifyList(f, list(time_index = NULL)), 4), rep(1, 3))
})

test_that("simulate() and forecasts move gap-aware positions over the gaps", {
	skip_on_cran()
	Y = gap_panel(TT = 5)
	ti = c(1, 2, 5, 6, 8)
	fg = gap_fit(Y, time_index = ti)
	real_step = getFromNamespace(".lame_uv_gap_step", "lame")
	seen = numeric(0)
	local_mocked_bindings(.lame_uv_gap_step = function(rho, d) {
		seen <<- c(seen, d)
		real_step(rho, d)
	}, .package = "lame")
	invisible(simulate(fg, nsim = 1, n_time = 7, type = "approximate", seed = 1))
	expect_equal(seen, c(1, 3, 1, 2, 2, 2))
	# a forecast period is the last fitted gap away
	seen = numeric(0)
	took = list()
	local_mocked_bindings(.lame_forecast_uv_step = function(state, rho, sigma, ...) {
		took[[length(took) + 1L]] <<- c(rho = rho, sigma = sigma)
		state
	}, .package = "lame")
	fc = predict(fg, h = 2, n_draws = 1, by_draw = TRUE, seed = 1)
	expect_equal(seen, c(2, 2))
	i = attr(fc, "draw_index")
	r = fg$rho_uv[i]; s = fg$sigma_uv[i]
	expect_equal(unname(took[[1]]), c(r^2, s * sqrt((1 - r^4) / (1 - r^2))))
	# lfo() steps over the gap into the held-out period, one step per draw
	seen = numeric(0)
	invisible(suppressWarnings(suppressMessages(lfo(fg, periods = 4:5, nscan = 40, burn = 20, odens = 4))))
	expect_equal(unique(seen), c(1, 2))
	# moving effects with every margin off: their positions take the gaps
	seen = numeric(0)
	fm = suppressWarnings(suppressMessages(lame(
		Y,
		R = 2,
		dynamic_uv = TRUE,
		dynamic_ab = TRUE,
		rvar = FALSE,
		cvar = FALSE,
		time_index = ti,
		chains = 1,
		burn = 20,
		nscan = 40,
		odens = 4,
		seed = 5,
		verbose = FALSE,
		gof = FALSE,
		plot = FALSE,
		prior = list(als_start = FALSE)
	)))
	invisible(simulate(fm, nsim = 1, type = "approximate", seed = 1))
	expect_equal(seen, c(1, 3, 1, 2))
})

test_that("summary() states the rho_uv prior a gapped fit used; equal gaps keep the methods' output", {
	skip_on_cran()
	Y = gap_panel(TT = 5)
	tn = getFromNamespace(".lame_truncnorm_sd", "lame")
	fo = getFromNamespace(".lame_folded_truncnorm_sd", "lame")
	prior_sd = function(f) { x = summary(f)$persistence_prior_check; x$prior_sd[x$parameter == "rho_uv"] }
	ff = gap_fit(Y, time_index = c(1, 1.5, 4, 5.7, 7))
	fi = gap_fit(Y, time_index = c(1, 2, 5, 6, 8))
	m = ff$prior$rho_uv_mean; s = ff$prior$rho_uv_sd
	# a fractional gap: rho_uv on [0, 0.99), no mirror; integer gaps: folded onto |rho_uv|
	expect_equal(prior_sd(ff), tn(m, s, 0, 0.99))
	expect_equal(prior_sd(fi), fo(m, s, -0.99, 0.99))
	f0 = gap_fit(Y)
	f1 = gap_fit(Y, time_index = 1:5)
	expect_equal(prior_sd(f1), prior_sd(f0))
	expect_identical(predict(f1, h = 2, seed = 3), predict(f0, h = 2, seed = 3))
	expect_identical(
		simulate(f1, nsim = 2, n_time = 7, type = "approximate", seed = 3)$Y,
		simulate(f0, nsim = 2, n_time = 7, type = "approximate", seed = 3)$Y
	)
})
