# symmetric one-mode fits on the compiled core

sym_core_net = function(n = 12, family = "binary", periods = 0, seed = 5) {
	set.seed(seed)
	x = rnorm(n)
	U = matrix(rnorm(n * 2), n, 2)
	one = function() {
		eta = -0.3 + 0.4 * outer(x, x, "+") + U %*% diag(c(0.8, -0.5)) %*% t(U) + matrix(rnorm(n * n), n)
		eta = (eta + t(eta)) / 2
		Y = switch(
			family,
			binary = 1 * (eta > 0),
			ordinal = (eta > -0.5) + (eta > 0.5),
			poisson = matrix(rpois(n * n, exp(eta / 3)), n),
			eta
		)
		Y[lower.tri(Y)] = t(Y)[lower.tri(Y)]
		diag(Y) = NA
		dimnames(Y) = list(paste0("v", seq_len(n)), paste0("v", seq_len(n)))
		Y
	}
	Xr = matrix(x, n, 1, dimnames = list(paste0("v", seq_len(n)), "x"))
	if (periods == 0) return(list(Y = one(), Xrow = Xr))
	list(
		Y = stats::setNames(lapply(seq_len(periods), function(t) one()), paste0("t", seq_len(periods))),
		Xrow = stats::setNames(rep(list(Xr), periods), paste0("t", seq_len(periods)))
	)
}

# records whether the core ran and with which data flags
sym_core_spy = function(env) {
	real = lame:::.ame_core_run
	function(dat, prior, init, ctl) {
		env$calls = c(env$calls, isTRUE(dat$sym))
		real(dat, prior, init, ctl)
	}
}

test_that("symmetric ame() and lame() fits run on the core", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	env = new.env()
	local_mocked_bindings(.ame_core_run = sym_core_spy(env), .package = "lame")
	d = sym_core_net()
	for (fam in c("normal", "binary", "ordinal", "poisson")) {
		dd = sym_core_net(family = fam)
		for (R in c(0, 1)) {
			env$calls = NULL
			fit = ame(
				dd$Y,
				Xrow = dd$Xrow,
				family = fam,
				R = R,
				symmetric = TRUE,
				burn = 20,
				nscan = 40,
				odens = 4,
				verbose = FALSE,
				gof = FALSE
			)
			expect_identical(env$calls, TRUE)
			expect_true(isTRUE(fit$symmetric))
		}
	}
	p = sym_core_net(periods = 3)
	for (args in list(list(R = 1), list(R = 1, dynamic_uv = TRUE), list(R = 0, dynamic_ab = TRUE))) {
		env$calls = NULL
		fit = do.call(
			lame,
			c(
				list(
					p$Y,
					Xrow = p$Xrow,
					family = "binary",
					symmetric = TRUE,
					burn = 20,
					nscan = 40,
					odens = 4,
					verbose = FALSE,
					gof = FALSE
				),
				args
			)
		)
		expect_identical(env$calls, TRUE)
	}
})

test_that("explicit ordinal cutpoints run a symmetric fit on the core", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	env = new.env()
	local_mocked_bindings(.ame_core_run = sym_core_spy(env), .package = "lame")
	d = sym_core_net(family = "ordinal")
	fit = ame(
		d$Y,
		family = "ordinal",
		R = 0,
		symmetric = TRUE,
		ordinal_cutpoints = "explicit",
		burn = 10,
		nscan = 20,
		odens = 2,
		verbose = FALSE,
		gof = FALSE
	)
	expect_identical(env$calls, TRUE)
	expect_s3_class(fit, "ame")
	expect_identical(fit$ordinal_cutpoint_update, "marginal_cowles")
	expect_identical(nrow(fit$ALPHA), nrow(fit$BETA))
	expect_true(all(apply(cbind(0, fit$ALPHA), 1, function(a) all(diff(a) > 0))))
})

test_that("the core stores the two coefficients of a node covariate tied, for every family", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	for (fam in c("normal", "binary", "ordinal", "poisson")) {
		p = sym_core_net(family = fam, periods = 2)
		f = lame(
			p$Y,
			Xrow = p$Xrow,
			family = fam,
			R = 0,
			symmetric = TRUE,
			burn = 10,
			nscan = 20,
			odens = 2,
			verbose = FALSE,
			gof = FALSE
		)
		# coefficients of the last state: (intercept,) row slice, column slice
		b = f$start_vals$beta
		k = if (fam == "ordinal") 1L else 2L
		expect_identical(b[k], b[k + 1L], info = fam)
		expect_identical(colnames(f$BETA)[k], "x_node", info = fam)
	}
})

test_that("a symmetric pair observed in one cell only is read from that cell", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	d = sym_core_net(family = "ordinal")
	Y = d$Y
	# the lower cells of the first rows only, the upper ones missing: the pairs are observed
	Y[1, 2:6] = NA
	fit = ame(
		Y,
		family = "ordinal",
		R = 0,
		symmetric = TRUE,
		burn = 20,
		nscan = 40,
		odens = 4,
		verbose = FALSE,
		gof = FALSE
	)
	expect_s3_class(fit, "ame")
	expect_equal(fit$YPM, t(fit$YPM))
	# a binary pair seen only below the diagonal pulls its fitted probability toward the observed tie
	b = sym_core_net(family = "binary")$Y
	b[1, 2] = NA
	b[2, 1] = 1
	fit = ame(
		b,
		family = "binary",
		R = 0,
		symmetric = TRUE,
		burn = 100,
		nscan = 400,
		odens = 4,
		verbose = FALSE,
		gof = FALSE
	)
	expect_identical(fit$YPM[1, 2], fit$YPM[2, 1])
})

test_that("missing cells, changing composition and covariates run on the symmetric core", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	p = sym_core_net(family = "binary", periods = 3)
	Y = p$Y
	Y[[1]][3, 5] = Y[[1]][5, 3] = NA
	# an actor absent from the last period
	Y[[3]] = Y[[3]][-1, -1]
	Xd = lapply(
		Y,
		function(y) { m = matrix(rnorm(nrow(y)^2), nrow(y)); m = (m + t(m)) / 2; array(
			m,
			c(dim(m), 1),
			list(rownames(y), colnames(y), "w")
		) }
	)
	fit = lame(
		Y,
		Xdyad = Xd,
		family = "binary",
		R = 1,
		symmetric = TRUE,
		burn = 20,
		nscan = 40,
		odens = 4,
		verbose = FALSE
	)
	expect_s3_class(fit, "lame")
	expect_true(all(is.finite(fit$BETA)))
})

test_that("the methods run on a symmetric fit from the core", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	d = sym_core_net()
	fit = ame(
		d$Y,
		Xrow = d$Xrow,
		family = "binary",
		R = 2,
		symmetric = TRUE,
		burn = 20,
		nscan = 40,
		odens = 4,
		verbose = FALSE
	)
	expect_no_error(capture.output(print(fit)))
	expect_no_error(capture.output(print(summary(fit))))
	expect_true(all(is.finite(coef(fit))))
	expect_no_error(vcov(fit))
	expect_no_error(confint(fit))
	expect_no_error(predict(fit))
	expect_no_error(fitted(fit))
	expect_no_error(residuals(fit))
	expect_no_error(simulate(fit, nsim = 2))
	pdf(NULL)
	on.exit(grDevices::dev.off(), add = TRUE)
	expect_no_error(suppressMessages(plot(fit)))
	p = sym_core_net(periods = 3)
	fl = lame(
		p$Y,
		Xrow = p$Xrow,
		family = "binary",
		R = 1,
		dynamic_uv = TRUE,
		symmetric = TRUE,
		burn = 20,
		nscan = 40,
		odens = 4,
		verbose = FALSE
	)
	expect_no_error(capture.output(print(summary(fl))))
	expect_no_error(predict(fl))
	expect_no_error(simulate(fl, nsim = 2))
	expect_no_error(suppressMessages(plot(fl)))
})

test_that("start_vals continuation of a symmetric core fit stays on the core", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	env = new.env()
	local_mocked_bindings(.ame_core_run = sym_core_spy(env), .package = "lame")
	d = sym_core_net(family = "normal")
	f1 = ame(
		d$Y,
		family = "normal",
		R = 1,
		symmetric = TRUE,
		burn = 10,
		nscan = 20,
		odens = 2,
		verbose = FALSE,
		gof = FALSE
	)
	f2 = ame(
		d$Y,
		family = "normal",
		R = 1,
		symmetric = TRUE,
		burn = 0,
		nscan = 20,
		odens = 2,
		verbose = FALSE,
		gof = FALSE,
		start_vals = f1$start_vals
	)
	expect_identical(env$calls, c(TRUE, TRUE))
	expect_true(all(is.finite(f2$BETA)))
})
