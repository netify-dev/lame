# moving coefficients and actor-specific slopes on the compiled core, all kinds and families

dbc_net = function(n = 10, m = n, periods = 5, family = "normal", symmetric = FALSE, seed = 3) {
	set.seed(seed)
	two = m != n
	rn = paste0("r", seq_len(n))
	cn = if (two) paste0("c", seq_len(m)) else rn
	a = rnorm(n, 0, 0.5)
	b = rnorm(m, 0, 0.5)
	one = function(t) {
		x = matrix(rnorm(n * m), n, m, dimnames = list(rn, cn))
		eta = 0.2 + 0.1 * t + (0.5 + 0.1 * t) * x + outer(a, b, "+") + matrix(rnorm(n * m), n, m)
		if (symmetric) { eta = (eta + t(eta)) / 2; x = (x + t(x)) / 2 }
		Y = switch(
			family,
			binary = 1 * (eta > 0),
			ordinal = (eta > -0.5) + (eta > 0.5) + (eta > 1.2),
			poisson = matrix(rpois(n * m, exp(eta / 3)), n, m),
			eta
		)
		if (symmetric) Y[lower.tri(Y)] = t(Y)[lower.tri(Y)]
		if (!two) diag(Y) = NA
		dimnames(Y) = list(rn, cn)
		list(Y = Y, X = array(x, c(n, m, 1), dimnames = list(rn, cn, "x")))
	}
	d = lapply(seq_len(periods), one)
	nm = paste0("t", seq_len(periods))
	list(Y = stats::setNames(lapply(d, `[[`, "Y"), nm), X = stats::setNames(lapply(d, `[[`, "X"), nm))
}

# records the calls of the core: whether they carry moving coefficients and actor-specific slopes
dbc_core_spy = function(env) {
	real = lame:::.ame_core_run
	function(dat, prior, init, ctl) {
		env$calls = c(env$calls, paste0(if (length(dat$dk)) "beta", if (!is.null(dat$pa)) "actor"))
		real(dat, prior, init, ctl)
	}
}

dbc_cases = list(
	dir_ar1 = list(net = list(), args = list(R = 0, dynamic_beta = TRUE), want = "beta"),
	dir_rw1_dyad = list(
		net = list(),
		args = list(R = 0, dynamic_beta = "dyad", dynamic_beta_kind = "rw1"),
		want = "beta"
	),
	dir_rw2 = list(net = list(), args = list(R = 0, dynamic_beta = TRUE, dynamic_beta_kind = "rw2"), want = "beta"),
	dir_m32_gaps = list(
		net = list(),
		args = list(
			R = 0,
			dynamic_beta = TRUE,
			dynamic_beta_kind = "matern32",
			time_index = c(1, 2, 4, 5, 8)
		),
		want = "beta"
	),
	dir_pool_gaps_uv = list(
		net = list(),
		args = list(
			R = 1,
			dynamic_uv = TRUE,
			dynamic_beta = TRUE,
			dynamic_beta_pool = "both",
			time_index = c(1, 2, 4, 5, 8)
		),
		want = "beta"
	),
	dir_bin_ab = list(
		net = list(family = "binary"),
		args = list(
			family = "binary", R = 0, dynamic_ab = TRUE,
			dynamic_beta = TRUE
		),
		want = "beta"
	),
	dir_ord = list(
		net = list(family = "ordinal"),
		args = list(family = "ordinal", R = 0, dynamic_beta = TRUE),
		want = "beta"
	),
	dir_poi_uv = list(
		net = list(family = "poisson"),
		args = list(
			family = "poisson", R = 1, dynamic_uv = TRUE,
			dynamic_beta = "intercept", dynamic_beta_kind = "rw1"
		),
		want = "beta"
	),
	bip_bin_uv = list(
		net = list(m = 13, family = "binary"),
		args = list(
			mode = "bipartite", family = "binary", R = 1,
			dynamic_uv = TRUE, dynamic_beta = TRUE
		),
		want = "beta"
	),
	bip_poi_ab = list(
		net = list(m = 13, family = "poisson"),
		args = list(
			mode = "bipartite", family = "poisson", R = 0,
			dynamic_ab = TRUE, dynamic_beta = "dyad"
		),
		want = "beta"
	),
	sym_nrm = list(
		net = list(symmetric = TRUE),
		args = list(symmetric = TRUE, R = 0, dynamic_beta = TRUE),
		want = "beta"
	),
	sym_bin_uv = list(
		net = list(family = "binary", symmetric = TRUE),
		args = list(
			family = "binary", symmetric = TRUE, R = 1,
			dynamic_uv = TRUE, dynamic_beta = TRUE, dynamic_beta_kind = "rw2"
		),
		want = "beta"
	),
	pa_row = list(net = list(), args = list(R = 0, dynamic_beta_per_actor = "row"), want = "actor"),
	pa_col_bin = list(
		net = list(family = "binary"),
		args = list(family = "binary", R = 0, dynamic_beta_per_actor = "col"),
		want = "actor"
	),
	pa_bip_beta = list(
		net = list(m = 13),
		args = list(
			mode = "bipartite", R = 1, dynamic_beta = "intercept",
			dynamic_beta_per_actor = "row"
		),
		want = "betaactor"
	)
)

dbc_fit = function(case, ...) {
	d = do.call(dbc_net, case$net)
	do.call(
		lame,
		c(
			list(d$Y, Xdyad = d$X, burn = 20, nscan = 40, odens = 4, verbose = FALSE, gof = FALSE),
			case$args,
			list(...)
		)
	)
}

test_that("moving coefficients and actor-specific slopes run on the core", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	env = new.env()
	local_mocked_bindings(.ame_core_run = dbc_core_spy(env), .package = "lame")
	for (nm in names(dbc_cases)) {
		env$calls = NULL
		case = dbc_cases[[nm]]
		fit = dbc_fit(case)
		expect_identical(env$calls, case$want, info = nm)
		expect_true(all(is.finite(fit$BETA)), info = nm)
		if (grepl("beta", case$want)) {
			expect_identical(length(dim(fit$BETA)), 3L, info = nm)
			expect_true(all(is.finite(fit$SIGMA_BETA)) && all(fit$SIGMA_BETA > 0), info = nm)
			expect_true(all(is.finite(fit$RHO_BETA)), info = nm)
		}
		if (grepl("actor", case$want)) {
			# the slopes sum to zero over actors in every stored draw and period
			expect_lt(max(abs(apply(fit$THETA_ACTOR, c(1, 3), sum))), 1e-8)
			expect_true(all(fit$SIGMA_ACTOR > 0) && all(abs(fit$RHO_ACTOR) < 1), info = nm)
		}
	}
})

test_that("a symmetric fit with a moving node coefficient runs on the core", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	env = new.env()
	local_mocked_bindings(.ame_core_run = dbc_core_spy(env), .package = "lame")
	d = dbc_net(symmetric = TRUE)
	xr = lapply(d$Y, function(y) matrix(rowSums(y, na.rm = TRUE), nrow(y), 1, dimnames = list(rownames(y), "deg")))
	fit = lame(
		d$Y,
		Xdyad = d$X,
		Xrow = xr,
		symmetric = TRUE,
		R = 0,
		dynamic_beta = TRUE,
		burn = 10,
		nscan = 20,
		odens = 2,
		verbose = FALSE,
		gof = FALSE
	)
	# one path per node covariate on x_i + x_j
	expect_identical(env$calls, "beta")
	expect_s3_class(fit, "lame")
	# a moving intercept and dyadic slope beside a static node coefficient run on the core
	env$calls = NULL
	fit = lame(
		d$Y,
		Xdyad = d$X,
		Xrow = xr,
		symmetric = TRUE,
		R = 0,
		dynamic_beta = c("intercept", "dyad"),
		burn = 10,
		nscan = 20,
		odens = 2,
		verbose = FALSE,
		gof = FALSE
	)
	expect_identical(env$calls, "beta")
})

test_that("forecasts and plots run on moving coefficients from the core", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	for (nm in c("dir_rw2", "dir_bin_ab", "bip_bin_uv")) {
		case = dbc_cases[[nm]]
		fit = dbc_fit(case)
		expect_no_error(capture.output(print(summary(fit))))
		fc = predict(fit, h = 2, seed = 1)
		expect_length(fc, 2L)
		expect_true(all(vapply(fc, function(m) all(is.finite(m[!is.na(m)])), TRUE)), info = nm)
		expect_no_error(predict(fit, h = 1, interval = "prediction", seed = 1))
		y_next = do.call(dbc_net, c(case$net, list(periods = 6)))$Y[6]
		expect_no_error(forecast_pit(fit, y_future = y_next, h = 1))
		grDevices::pdf(NULL)
		expect_no_error(print(trace_plot(fit, params = "dynamic")))
		expect_no_error(print(trace_plot(fit, params = "beta")))
		grDevices::dev.off()
	}
	# actor-specific slopes are forecast by their centred ar(1) from the last fitted period
	fit = dbc_fit(dbc_cases$pa_bip_beta)
	expect_equal(dim(fit$forecast_state$theta), c(nrow(fit$theta_actor_mean), nrow(fit$BETA)))
	fc = predict(fit, h = 2, seed = 1)
	expect_length(fc, 2L)
	expect_true(all(vapply(fc, function(m) all(is.finite(m)), TRUE)))
	expect_no_error(predict(fit, h = 1, interval = "prediction", seed = 1))
	y_next = do.call(dbc_net, c(dbc_cases$pa_bip_beta$net, list(periods = 6)))$Y[6]
	expect_no_error(forecast_pit(fit, y_future = y_next, h = 1))
	# coefficient forecasts over unequal gaps move over the last fitted gap
	fit = dbc_fit(dbc_cases$dir_m32_gaps)
	fc = predict(fit, h = 2, seed = 1)
	expect_true(all(vapply(fc, function(m) all(is.finite(m[!is.na(m)])), TRUE)))
	y_next = dbc_net(periods = 6)$Y[6]
	expect_no_error(forecast_pit(fit, y_future = y_next, h = 1))
	grDevices::pdf(NULL)
	expect_no_error(print(trace_plot(fit, params = "dynamic")))
	grDevices::dev.off()
})

test_that("moving positions of a dynamic_beta fit on unequal gaps step by the gaps", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	fit = dbc_fit(dbc_cases$dir_pool_gaps_uv)
	expect_identical(lame:::.lame_uv_period_gaps(fit, 5L), c(1, 2, 1, 3))
})
