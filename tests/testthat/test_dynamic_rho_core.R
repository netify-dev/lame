# period-specific reciprocity (dynamic_rho) on the compiled core: calls, storage, recovery, refusals

drc_panel = function(n = 14L, rho_t = c(-0.5, 0.6, 0.6, -0.5), seed = 5L, gaps = FALSE) {
	set.seed(seed)
	nm = sprintf("a%02d", seq_len(n))
	a = rnorm(n, 0, 0.4); b = rnorm(n, 0, 0.4)
	X = lapply(seq_along(rho_t), function(t) array(rnorm(n * n), c(n, n, 1L), dimnames = list(nm, nm, "x")))
	Y = lapply(seq_along(rho_t), function(t) {
		z1 = matrix(rnorm(n * n), n); z2 = matrix(rnorm(n * n), n)
		e = z1; lo = lower.tri(e)
		e[lo] = rho_t[t] * t(z1)[lo] + sqrt(1 - rho_t[t]^2) * z2[lo]
		y = 0.3 + 0.5 * X[[t]][, , 1] + outer(a, b, "+") + e
		diag(y) = NA; dimnames(y) = list(nm, nm); y
	})
	names(Y) = names(X) = paste0("p", seq_along(rho_t))
	list(Y = Y, X = X)
}

drc_spy = function(env) {
	real = lame:::.ame_core_run
	function(dat, prior, init, ctl) {
		env$calls = c(env$calls, isTRUE(dat$dyn_rho))
		real(dat, prior, init, ctl)
	}
}

drc_fit = function(d, ...) suppressWarnings(suppressMessages(do.call(
	lame,
	modifyList(
		list(
			d$Y,
			Xdyad = d$X,
			family = "normal",
			dynamic_rho = TRUE,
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
)))

test_that("dynamic_rho fits run on the core and store a correlation per period", {
	skip_on_cran()
	d = drc_panel()
	env = new.env()
	local_mocked_bindings(.ame_core_run = drc_spy(env), .package = "lame")
	for (args in list(
		list(R = 0),
		list(R = 2),
		list(R = 0, dynamic_ab = TRUE),
		list(R = 1, dynamic_beta = TRUE),
		list(R = 0, dynamic_beta_per_actor = "row")
	)) {
		env$calls = NULL
		fit = do.call(drc_fit, c(list(d), args))
		expect_identical(env$calls, TRUE)
		expect_true(isTRUE(fit$dynamic_rho))
		expect_identical(dim(fit$RHO), c(40L, 4L))
		expect_identical(colnames(fit$RHO), names(d$Y))
		expect_true(all(abs(fit$RHO) < 1))
		expect_equal(unname(fit$VC[, "rho"]), unname(rowMeans(fit$RHO)))
		expect_equal(unname(fit$rho_path), unname(colMeans(fit$RHO)))
	}
})

test_that("a correlation that changes sign over the periods is recovered on the core", {
	skip_on_cran()
	d = drc_panel(n = 20L, rho_t = c(-0.6, 0.6, 0.6, -0.6), seed = 11L)
	fit = drc_fit(d, R = 0, burn = 200, nscan = 1000)
	expect_true(all(sign(fit$rho_path) == c(-1, 1, 1, -1)))
	expect_lt(max(abs(fit$rho_path - c(-0.6, 0.6, 0.6, -0.6))), 0.25)
})

test_that("dynamic_rho with moving effects runs on the core and the refusals stay", {
	d = drc_panel(n = 8L)
	env = new.env()
	local_mocked_bindings(.ame_core_run = drc_spy(env), .package = "lame")
	# moving effects, also over unequal gaps, with a correlation per period
	for (ti in list(NULL, c(1, 2, 4, 5))) {
		env$calls = NULL
		fit = drc_fit(d, R = 0, dynamic_ab = TRUE, time_index = ti, burn = 10, nscan = 40)
		expect_identical(env$calls, TRUE)
		expect_true(isTRUE(fit$dynamic_ab))
		expect_identical(dim(fit$RHO), c(8L, 4L))
		expect_true(all(abs(fit$RHO) < 1))
	}
	# every margin of effects off runs the call without moving effects
	env$calls = NULL
	fit = drc_fit(d, R = 0, dynamic_ab = TRUE, rvar = FALSE, cvar = FALSE, burn = 10, nscan = 40)
	expect_identical(env$calls, TRUE)
	expect_false(isTRUE(fit$dynamic_ab))
	expect_identical(dim(fit$RHO), c(8L, 4L))
	expect_error(drc_fit(d, R = 1, dynamic_uv = TRUE), "not available with")
	expect_error(drc_fit(d, R = 0, dcor = FALSE), "dcor = TRUE")
})

test_that("a dynamic_rho fit on the core keeps the refused outcome forecast and its other methods", {
	skip_on_cran()
	fit = drc_fit(drc_panel(n = 10L), R = 1)
	# a fit whose only period-varying part is rho forecasts a constant mean
	expect_error(
		suppressWarnings(predict(fit, h = 1, interval = "prediction", seed = 1)),
		class = "lame_forecast_model"
	)
	expect_length(suppressWarnings(predict(fit, h = 1, seed = 1)), 1L)
	sims = simulate(fit, nsim = 2, seed = 1)
	expect_length(sims$Y, 2L)
	expect_true(all(is.finite(unlist(lapply(sims$Y, function(s) unlist(s)[!is.na(unlist(s))])))))
	dr = posterior::as_draws_df(as_draws(fit))
	expect_true(all(sprintf("RHO[%s]", names(fit$Y)) %in% names(dr)) || any(grepl("^RHO", names(dr))))
})
