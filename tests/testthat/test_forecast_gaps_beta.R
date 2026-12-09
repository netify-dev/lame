# coefficient forecasts over unequal time_index gaps use the transition the core samples

fgb_net = function(n = 10, periods = 6, family = "normal", seed = 3) {
	set.seed(seed)
	rn = paste0("r", seq_len(n))
	a = rnorm(n, 0, 0.5)
	one = function(t) {
		x = matrix(rnorm(n * n), n, n, dimnames = list(rn, rn))
		eta = 0.1 * t + (0.5 + 0.1 * t) * x + outer(a, a, "+") + matrix(rnorm(n * n), n, n)
		Y = if (family == "binary") 1 * (eta > 0) else eta
		diag(Y) = NA
		dimnames(Y) = list(rn, rn)
		list(Y = Y, X = array(x, c(n, n, 1), dimnames = list(rn, rn, "x")))
	}
	d = lapply(seq_len(periods), one)
	nm = paste0("t", seq_len(periods))
	list(Y = stats::setNames(lapply(d, `[[`, "Y"), nm), X = stats::setNames(lapply(d, `[[`, "X"), nm))
}
fgb_fit = function(d, ...) {
	suppressWarnings(
		lame(d$Y, Xdyad = d$X, burn = 100, nscan = 400, odens = 4, chains = 1, seed = 5, verbose = FALSE, ...)
	)
}

# forecast of coefficient k per draw depends on slice k of the design alone
fgb_coef_forecast = function(fit, k, h, seed, future_gaps = NULL) {
	X0 = utils::tail(fit$Xlist, 1L)[[1L]] * 0
	X1 = X0
	X1[, , k] = 1
	f1 = suppressWarnings(lame:::.forecast_lame(
		fit,
		h = h,
		type = "link",
		by_draw = TRUE,
		seed = seed,
		newdesign = rep(list(X1), h),
		future_gaps = future_gaps
	))
	f0 = suppressWarnings(lame:::.forecast_lame(
		fit,
		h = h,
		type = "link",
		by_draw = TRUE,
		seed = seed,
		newdesign = rep(list(X0), h),
		future_gaps = future_gaps
	))
	list(b = matrix(f1[1, 2, , ] - f0[1, 2, , ], h), idx = attr(f1, "draw_index"))
}

test_that("a coefficient step over a gap is the ar1 / rw1 transition, and a unit gap the unit step", {
	rho = c(0.6, 1, 1)
	sig = c(0.3, 0.2, 0)
	st = c(0.5, -1, 2)
	set.seed(1)
	a = lame:::.propagate_per_coef(st, rho, sig, 3)
	set.seed(1)
	ref = matrix(NA_real_, 3, 3)
	cur = st
	for (k in 1:3) {
		cur = rho * cur + rnorm(3, 0, sig)
		ref[k, ] = cur
	}
	expect_identical(a, ref)
	set.seed(1)
	expect_identical(lame:::.propagate_per_coef(st, rho, sig, 3, rep(1, 3)), ref)
	# a gap of 2.5: the moments of 20000 one-step draws
	set.seed(2)
	x = replicate(20000, lame:::.propagate_per_coef(st, rho, sig, 1, 2.5)[1, ])
	expect_equal(rowMeans(x)[1:2], c(0.5 * 0.6^2.5, -1), tolerance = 0.03)
	expect_equal(apply(x, 1, stats::var)[1:2], c(0.09 * (1 - 0.6^5) / (1 - 0.36), 0.04 * 2.5), tolerance = 0.05)
	expect_true(all(x[3, ] == 2))
})

test_that("rw2 and matern32 forecasts condition on the time line extended by the forecast gaps", {
	ti = c(1, 2, 4, 5, 8)
	fake = list(
		BETA = array(0, c(1, 1, 5), dimnames = list(NULL, "x", NULL)),
		beta_dynamic_mask = TRUE,
		beta_dynamic_groups = "dyad",
		RHO_BETA = matrix(1, 1, 1, dimnames = list(NULL, "dyad")),
		dynamic_beta_kind = "rw2",
		time_index = ti
	)
	path = c(0.1, -0.2, 0.4, 0.3, 0.9)
	# rw2 forecast, sequentially, per unit sigma^2 lam
	m = lame:::.lame_beta_smooth_forecast_map(fake, 2, c(3, 0.5))$rw2
	C = m$L %*% t(m$L)
	m1 = path[5] + (3 / 3) * (path[5] - path[4])
	v1 = 3^2 * (3 + 3) / 2
	m2 = m1 + (0.5 / 3) * (m1 - path[5])
	expect_equal(drop(m$A %*% path), c(m1, m2))
	expect_equal(C[1, 1], v1)
	expect_equal(C[2, 2], (1 + 0.5 / 3)^2 * v1 + 0.5^2 * (3 + 0.5) / 2)
	# the default: every future gap the last fitted gap
	expect_equal(
		lame:::.lame_beta_smooth_forecast_map(fake, 2)$rw2,
		lame:::.lame_beta_smooth_forecast_map(fake, 2, c(3, 3))$rw2
	)
	# matern32: the gaussian conditional of the change since period 1 under the matern 3/2 covariance
	fake$dynamic_beta_kind = "matern32"
	m = lame:::.lame_beta_smooth_forecast_map(fake, 2, c(3, 0.5))$matern32
	tt = c(ti, 11, 11.5)
	a = sqrt(3) * abs(outer(tt, tt, "-")) / 2
	M = cbind(-1, diag(6))
	S = M %*% ((1 + a) * exp(-a)) %*% t(M)
	W = S[5:6, 1:4] %*% solve(S[1:4, 1:4])
	expect_equal(drop(m$A %*% path), drop(path[1] + W %*% (path[2:5] - path[1])))
	expect_equal(m$L %*% t(m$L), S[5:6, 5:6] - W %*% S[1:4, 5:6], tolerance = 1e-8)
})

test_that("forecasts of gapped fits follow the fitted transitions over the gap", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	ti = c(1, 2, 4, 5, 8, 9)
	d = fgb_net()
	# an ar1 coefficient: PITs of the forecast under the law, against the unit-step law, over a gap of 3
	fit = fgb_fit(d, R = 0, dynamic_beta = "dyad", time_index = ti)
	k = which(dimnames(fit$BETA)[[2L]] == "x_dyad")
	lam = mean(
		vapply(fit$Xlist, function(x) prod(dim(x)[1:2]), 1)
	) / mean(vapply(fit$Xlist, function(x) sum(x[, , k]^2), 1))
	u = uw = numeric(0)
	for (s in 1:15) {
		fc = fgb_coef_forecast(fit, k, 1, s, future_gaps = 3)
		rho = fit$RHO_BETA[fc$idx, "dyad"]
		sig = fit$SIGMA_BETA[fc$idx, "dyad"]
		mu = fit$MU_BETA[fc$idx, "x_dyad"]
		prev = fit$BETA[fc$idx, k, 6]
		u = c(u, stats::pnorm(fc$b[1, ], mu + rho^3 * (prev - mu), sig * sqrt(lam * (1 - rho^6) / (1 - rho^2))))
		uw = c(uw, stats::pnorm(fc$b[1, ], mu + rho * (prev - mu), sig * sqrt(lam)))
	}
	expect_gt(stats::ks.test(u, "punif")$p.value, 1e-3)
	expect_lt(stats::ks.test(uw, "punif")$p.value, 1e-6)
	# dynamic_ab intercept path and moving effects, binary, over gaps 1 and a fractional gap
	db = fgb_net(family = "binary", seed = 4)
	fit = fgb_fit(db, R = 0, family = "binary", dynamic_ab = TRUE, time_index = c(1, 2, 4, 5, 8, 10))
	expect_identical(fit$beta_dynamic_groups[1], "intercept")
	for (g in list(NULL, 0.5)) {
		u = numeric(0)
		for (s in 1:15) {
			fc = fgb_coef_forecast(fit, 1, 2, s, future_gaps = g)
			gap = g %||% 2
			sig = fit$SIGMA_BETA[fc$idx, "intercept"]
			u = c(
				u,
				stats::pnorm(fc$b[1, ], fit$BETA[fc$idx, 1, 6], sig * sqrt(gap)),
				stats::pnorm(fc$b[2, ], fc$b[1, ], sig * sqrt(gap))
			)
		}
		expect_gt(stats::ks.test(u, "punif")$p.value, 1e-3)
	}
})

test_that("gapped coefficient forecasts run through predict, forecast_pit and lfo; unit gaps keep their draws", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	ti = c(1, 2, 4, 5, 8, 9)
	d = fgb_net(periods = 7)
	d6 = list(Y = d$Y[1:6], X = d$X[1:6])
	for (kind in c("ar1", "rw1", "rw2", "matern32")) {
		fit = fgb_fit(d6, R = 0, dynamic_beta = TRUE, dynamic_beta_kind = kind, dynamic_ab = TRUE, time_index = ti)
		fc = predict(fit, h = 2, interval = "prediction", seed = 1)
		expect_true(all(is.finite(fc[[2]]$upper[!is.na(fc[[2]]$upper)])), info = kind)
		pit = forecast_pit(fit, y_future = d$Y[7], newdata = d$X[7])
		expect_true(all(pit$pit >= 0 & pit$pit <= 1), info = kind)
	}
	fit = fgb_fit(d6, R = 0, dynamic_beta = "dyad", time_index = ti)
	res = suppressMessages(lfo(fit, periods = 5:6, nscan = 100, burn = 50, odens = 2))
	expect_true(all(is.finite(res$per_period$elpd)))
	# a negative persistence has no transition over a fractional gap and is refused
	neg = fit
	neg$RHO_BETA[, "dyad"] = -0.5
	expect_error(lame:::.forecast_lame(neg, h = 1, future_gaps = 0.5), class = "lame_beta_transition")
	expect_no_error(lame:::.forecast_lame(neg, h = 1, future_gaps = 2))
	# the change-point reference keeps one step per period
	expect_error(detect_change_point(fit), "equally spaced")
	# unit gaps (a unit-spaced time_index) give the draws of a fit without time_index
	f0 = fgb_fit(d6, R = 0, dynamic_beta = TRUE, dynamic_ab = TRUE)
	f1 = fgb_fit(d6, R = 0, dynamic_beta = TRUE, dynamic_ab = TRUE, time_index = 2001:2006)
	expect_identical(predict(f1, h = 2, by_draw = TRUE, seed = 3), predict(f0, h = 2, by_draw = TRUE, seed = 3))
})
