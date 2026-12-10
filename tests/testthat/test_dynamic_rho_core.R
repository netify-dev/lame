# period-specific reciprocity and error variance (dynamic_rho) on the compiled core: calls, storage,
# recovery, refusals

drc_panel = function(n = 14L, rho_t = c(-0.5, 0.6, 0.6, -0.5), seed = 5L, gaps = FALSE, s2_t = rep(1, length(rho_t))) {
	set.seed(seed)
	nm = sprintf("a%02d", seq_len(n))
	a = rnorm(n, 0, 0.4); b = rnorm(n, 0, 0.4)
	X = lapply(seq_along(rho_t), function(t) array(rnorm(n * n), c(n, n, 1L), dimnames = list(nm, nm, "x")))
	Y = lapply(seq_along(rho_t), function(t) {
		z1 = matrix(rnorm(n * n), n); z2 = matrix(rnorm(n * n), n)
		e = z1; lo = lower.tri(e)
		e[lo] = rho_t[t] * t(z1)[lo] + sqrt(1 - rho_t[t]^2) * z2[lo]
		y = 0.3 + 0.5 * X[[t]][, , 1] + outer(a, b, "+") + sqrt(s2_t[t]) * e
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
		expect_identical(dim(fit$VE), c(40L, 4L))
		expect_identical(colnames(fit$VE), names(d$Y))
		expect_true(all(fit$VE > 0))
		expect_equal(unname(fit$VC[, "ve"]), unname(rowMeans(fit$VE)))
		expect_equal(unname(fit$ve_path), unname(colMeans(fit$VE)))
	}
})

test_that("each period's error variance is drawn, so a period with small residuals keeps its reciprocity", {
	d = drc_panel(n = 20L, rho_t = rep(0.1, 4), seed = 21L, s2_t = c(0.2, 1, 1, 4))
	fit = drc_fit(d, R = 0, burn = 100, nscan = 1000)
	expect_lt(max(abs(log(fit$ve_path / c(0.2, 1, 1, 4)))), log(1.4))
	expect_lt(max(abs(fit$rho_path - 0.1)), 0.2)
	# replicates and held-out scores use each period's own variance
	sims = simulate(fit, nsim = 10, seed = 1)
	fv = fitted(fit)
	sv = sapply(1:4, function(t) mean(sapply(sims$Y, function(s) mean((s[[t]] - fv[[t]])^2, na.rm = TRUE))))
	expect_gt(sv[4] / sv[1], 8)
	mask = lapply(d$Y, function(y) !is.na(y) & row(y) < col(y) & row(y) <= 3)
	ev = evaluate_heldout(d$Y, predict(fit), mask, family = "normal", fit = fit)
	expect_true(is.finite(ev$mean_logdens))
	expect_error(
		evaluate_heldout(d$Y[[1]], predict(fit)[[1]], mask[[1]], family = "normal", fit = fit),
		class = "lame_heldout_fit"
	)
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

test_that("a dynamic_rho period with no observed cell is reported as NA and left out of the pooled checks", {
	skip_on_cran()
	d = drc_panel(n = 10L)
	d$Y[[3]][] = NA
	w = character()
	fit = withCallingHandlers(
		suppressMessages(lame(d$Y, Xdyad = d$X, family = "normal", dynamic_rho = TRUE, R = 1, burn = 50, nscan = 300,
			odens = 5, chains = 2, seed = 3, verbose = FALSE, gof = FALSE, plot = FALSE)),
		warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") }
	)
	expect_identical(w, character())
	# the chains are compared without the empty period
	expect_true(all(c("rho[p1]", "rho[p4]", "ve[p2]") %in% fit$rhat$parameter))
	expect_false(any(c("rho[p3]", "ve[p3]") %in% fit$rhat$parameter))
	expect_false(anyNA(fit$rhat$rhat))
	expect_true(all(is.na(fit$RHO[, 3])))
	expect_true(all(is.na(fit$VE[, 3])))
	expect_false(anyNA(fit$RHO[, -3]))
	expect_false(anyNA(fit$VE[, -3]))
	expect_true(is.na(fit$rho_path[3]) && is.na(fit$ve_path[3]))
	expect_identical(names(fit$rho_path), names(d$Y))
	# the pooled values are the means over the periods with data
	expect_equal(unname(fit$VC[, "rho"]), unname(rowMeans(fit$RHO[, -3])))
	expect_equal(unname(fit$VC[, "ve"]), unname(rowMeans(fit$VE[, -3])))
	expect_false(anyNA(fit$VC))
	# draws and trace plots carry only the periods with data
	dr = posterior::as_draws_df(as_draws(fit, include = c("beta", "vc", "rho_path", "ve_path")))
	expect_true(all(c("rho[1]", "rho[2]", "rho[4]", "ve[4]") %in% names(dr)))
	expect_false(any(c("rho[3]", "ve[3]") %in% names(dr)))
	tp = expect_no_warning(trace_plot(fit))
	expect_no_warning(print(fit)); expect_no_warning(summary(fit)); expect_no_warning(coef(fit))
	# a simulated panel has no values in the empty period
	sims = expect_no_warning(simulate(fit, nsim = 2, seed = 1))
	expect_true(all(is.na(sims$Y[[1]][[3]])))
	expect_true(all(is.finite(sims$Y[[1]][[4]][!is.na(d$Y[[4]])])))
})
