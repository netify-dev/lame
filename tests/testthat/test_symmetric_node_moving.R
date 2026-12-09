# moving node coefficients in symmetric fits: one path per node covariate on the design x_i + x_j

snm_net = function(n = 12, periods = 5, family = "normal", beta_node = function(t) 0.5, seed = 5, two = FALSE) {
	set.seed(seed)
	act = sprintf("a%02d", seq_len(n))
	x = rnorm(n)
	z2 = rnorm(n)
	a = rnorm(n, 0, 0.3)
	Y = list(); Xd = list(); Xr = list()
	for (t in seq_len(periods)) {
		xd = matrix(rnorm(n * n), n); xd = (xd + t(xd)) / 2
		e = matrix(rnorm(n * n), n); e[lower.tri(e)] = t(e)[lower.tri(e)]
		eta = 0.2 + beta_node(t) * outer(x, x, "+") + 0.4 * xd + outer(a, a, "+") + e
		y = switch(family, binary = 1 * (eta > 0), poisson = matrix(rpois(n * n, exp(eta / 3)), n), eta)
		y[lower.tri(y)] = t(y)[lower.tri(y)]
		diag(y) = NA
		dimnames(y) = list(act, act)
		Y[[t]] = y
		Xd[[t]] = array(xd, c(n, n, 1), dimnames = list(act, act, "xd"))
		Xr[[t]] = if (two) cbind(x = x, z = z2) else matrix(x, n, 1, dimnames = list(act, "x"))
		rownames(Xr[[t]]) = act
	}
	names(Y) = names(Xd) = names(Xr) = paste0("t", seq_len(periods))
	list(Y = Y, Xd = Xd, Xr = Xr, x = x)
}

snm_fit = function(d, ..., burn = 20, nscan = 60, odens = 3) {
	lame(
		d$Y,
		Xdyad = d$Xd,
		Xrow = d$Xr,
		symmetric = TRUE,
		R = 0,
		burn = burn,
		nscan = nscan,
		odens = odens,
		verbose = FALSE,
		gof = FALSE,
		...
	)
}

test_that("a moving node coefficient runs on the core as one path on x_i + x_j", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	seen = new.env()
	real = lame:::.ame_core_run
	local_mocked_bindings(.ame_core_run = function(dat, prior, init, ctl) {
		seen$dat = dat
		seen$init = init
		seen$ctl = ctl
		real(dat, prior, init, ctl)
	}, .package = "lame")
	d = snm_net(two = TRUE)
	for (fam in c("normal", "binary", "poisson")) {
		dd = d
		if (fam != "normal") dd = snm_net(family = fam, two = TRUE)
		seen$dat = NULL
		fit = snm_fit(dd, family = fam, dynamic_beta = c("intercept", "x_node"))
		expect_false(is.null(seen$dat), info = fam)
		# design layout: intercept, x_row, z_row, x_col, z_col, xd
		# the core sees: intercept, x_i + x_j, z_row, z_col, xd
		expect_identical(seen$dat$p, 5L, info = fam)
		X = array(seen$dat$X, c(12, 12, 5, 5))
		expect_equal(X[, , 2, 1], outer(dd$x, dd$x, "+"), ignore_attr = TRUE, info = fam)
		expect_identical(as.integer(seen$dat$dk), c(0L, 1L), info = fam)
		# the static node covariate z keeps its two slots, tied
		expect_identical(as.integer(seen$ctl$tie_r), 2L, info = fam)
		expect_identical(as.integer(seen$ctl$tie_c), 3L, info = fam)
		expect_identical(dim(fit$BETA), c(20L, 4L, 5L), info = fam)
		expect_identical(dimnames(fit$BETA)[[2]], c("intercept", "x_node", "z_node", "xd_dyad"), info = fam)
		expect_identical(fit$beta_dynamic_mask, c(TRUE, TRUE, FALSE, FALSE), info = fam)
		expect_identical(colnames(fit$RHO_BETA), c("intercept", "row"), info = fam)
		expect_true(all(is.finite(fit$BETA)) && all(fit$SIGMA_BETA > 0), info = fam)
		# the static node coefficient is constant over periods, the moving one is not
		expect_lt(max(abs(apply(fit$BETA[, "z_node", ], 1, sd))), 1e-12)
		expect_gt(max(apply(fit$BETA[, "x_node", ], 1, sd)), 0)
		expect_identical(colnames(fit$MU_BETA), c("intercept", "x_node"), info = fam)
	}
	# two moving node covariates share the block row, one path each
	seen$dat = NULL
	fit = snm_fit(d, dynamic_beta = "row")
	expect_identical(seen$dat$p, 4L)
	expect_identical(as.integer(seen$dat$dk), c(1L, 2L))
	expect_identical(as.integer(seen$dat$dgrp), c(0L, 0L))
	expect_identical(colnames(fit$RHO_BETA), "row")
	expect_identical(dim(fit$BETA), c(20L, 4L, 5L))
})

test_that("calls without a moving node coefficient give the core both slots of every node covariate", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	seen = new.env()
	real = lame:::.ame_core_run
	local_mocked_bindings(.ame_core_run = function(dat, prior, init, ctl) {
		seen$dat = dat
		seen$ctl = ctl
		real(dat, prior, init, ctl)
	}, .package = "lame")
	d = snm_net()
	for (db in list(FALSE, "intercept", "dyad")) {
		seen$dat = NULL
		fit = snm_fit(d, dynamic_beta = db)
		expect_identical(seen$dat$p, 4L, info = paste(db))
		expect_identical(as.integer(seen$ctl$tie_r), 1L, info = paste(db))
		expect_identical(as.integer(seen$ctl$tie_c), 2L, info = paste(db))
	}
})

test_that("the moving node coefficient has the scale of the static one", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	d = snm_net(n = 25, periods = 4, seed = 8)
	ctl = list(burn = 300, nscan = 4000, odens = 4, seed = 2)
	st = do.call(snm_fit, c(list(d), ctl))
	pin = list(sigma_beta_shape = 1e4, sigma_beta_scale = 1e4 * 1e-6)
	for (kind in c("ar1", "rw1")) {
		mv = do.call(snm_fit, c(list(d, dynamic_beta = "x_node", dynamic_beta_kind = kind, prior = pin), ctl))
		path = colMeans(mv$BETA[, "x_node", ])
		# a pinned innovation variance holds the path flat at the static coefficient
		expect_lt(diff(range(path)), 0.005)
		expect_lt(abs(mean(path) - mean(st$BETA[, "x_node"])), 0.03)
		expect_lt(abs(mean(path) - 0.5), 0.1)
	}
})

test_that("forecasts move a symmetric node path with the innovation scale of x_i + x_j", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	d = snm_net()
	fit = snm_fit(d, dynamic_beta = "x_node", dynamic_beta_kind = "rw1")
	X1 = fit$Xlist[[1]]
	xm = X1[, , "x_row"] + X1[, , "x_col"]
	lam = length(xm) / sum(xm^2)
	s = lame:::.lame_beta_transition_scale(fit, c("ar1", "rw1", "rw2", "matern32"))$sd
	expect_equal(unname(s["x_node"]), sqrt(lam), tolerance = 1e-12)
	fc = predict(fit, h = 2, seed = 1)
	expect_length(fc, 2L)
	expect_true(all(vapply(fc, function(m) all(is.finite(m[!is.na(m)])), TRUE)))
	expect_no_error(capture.output(print(summary(fit))))
	expect_no_error(simulate(fit, nsim = 2))
	grDevices::pdf(NULL)
	on.exit(grDevices::dev.off(), add = TRUE)
	expect_no_error(print(trace_plot(fit, params = "dynamic")))
})

test_that("checkpoints and continued runs keep the node path in both slots", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	d = snm_net()
	ck = tempfile(fileext = ".rds")
	on.exit(unlink(ck), add = TRUE)
	fit = snm_fit(d, dynamic_beta = TRUE, checkpoint_path = ck, checkpoint_every = 20)
	cp = readRDS(ck)
	cs = cp$start_vals$checkpoint_state$values
	expect_false(is.null(cs$beta_dyn_path))
	# design layout: intercept, x_row, x_col, xd, all moving; the row and column paths are one path
	expect_identical(dim(cs$beta_dyn_path), c(5L, 4L))
	expect_identical(cs$beta_dyn_path[, 2], cs$beta_dyn_path[, 3])
	fit2 = lame(
		d$Y,
		Xdyad = d$Xd,
		Xrow = d$Xr,
		symmetric = TRUE,
		R = 0,
		dynamic_beta = TRUE,
		burn = 0,
		nscan = 30,
		odens = 3,
		verbose = FALSE,
		gof = FALSE,
		start_vals = fit$start_vals
	)
	expect_true(all(is.finite(fit2$BETA)))
	expect_identical(dim(fit2$BETA), c(10L, 3L, 5L))
})
