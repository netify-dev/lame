# dynamic_ab with every margin of effects off runs as a moving intercept or a static fit

nm_net = function(n = 9, m = n, periods = 4, family = "normal", symmetric = FALSE, seed = 11) {
	set.seed(seed)
	two = m != n
	rn = paste0("r", seq_len(n))
	cn = if (two) paste0("c", seq_len(m)) else rn
	one = function(t) {
		x = matrix(rnorm(n * m), n, m, dimnames = list(rn, cn))
		if (symmetric) x = (x + t(x)) / 2
		eta = 0.2 * t + 0.5 * x + matrix(rnorm(n * m), n, m)
		if (symmetric) eta = (eta + t(eta)) / 2
		Y = switch(family, binary = 1 * (eta > 0.3), poisson = matrix(rpois(n * m, exp(eta / 3)), n, m), eta)
		if (symmetric) Y[lower.tri(Y)] = t(Y)[lower.tri(Y)]
		if (!two) diag(Y) = NA
		dimnames(Y) = list(rn, cn)
		list(Y = Y, X = array(x, c(n, m, 1), dimnames = list(rn, cn, "x")))
	}
	d = lapply(seq_len(periods), one)
	tn = paste0("t", seq_len(periods))
	list(Y = stats::setNames(lapply(d, `[[`, "Y"), tn), X = stats::setNames(lapply(d, `[[`, "X"), tn))
}

nm_fit = function(d, ...) {
	suppressWarnings(suppressMessages(lame(
		d$Y,
		Xdyad = d$X,
		chains = 1,
		burn = 30,
		nscan = 60,
		odens = 3,
		seed = 4,
		verbose = FALSE,
		plot = FALSE,
		...
	)))
}

nm_same = c("BETA", "VC", "YPM", "GOF", "U", "V", "UVPM", "rho_uv", "sigma_uv", "SIGMA_BETA", "RHO_BETA", "RHO")

test_that("every margin off: the draws are those of the fit without moving effects", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	icpt = list(dynamic_beta = "intercept", dynamic_beta_kind = "rw1")
	cases = list(
		directed = list(net = list(), off = list(rvar = FALSE, cvar = FALSE), twin = icpt),
		binary_positions = list(
			net = list(family = "binary"),
			off = list(
				rvar = FALSE,
				cvar = FALSE,
				family = "binary",
				R = 1,
				dynamic_uv = TRUE,
				prior = list(als_start = FALSE)
			),
			twin = icpt
		),
		no_intercept = list(net = list(), off = list(rvar = FALSE, cvar = FALSE, intercept = FALSE), twin = list()),
		named_block = list(
			net = list(),
			off = list(rvar = FALSE, cvar = FALSE, dynamic_beta = "dyad", dynamic_beta_kind = "rw1"),
			twin = list(dynamic_beta = c("intercept", "dyad"), dynamic_beta_kind = "rw1")
		),
		dynamic_rho = list(net = list(), off = list(rvar = FALSE, cvar = FALSE, dynamic_rho = TRUE), twin = icpt),
		gaps = list(net = list(), off = list(rvar = FALSE, cvar = FALSE, time_index = c(1, 2, 5, 6)), twin = icpt),
		two_mode = list(net = list(m = 12), off = list(rvar = FALSE, cvar = FALSE, mode = "bipartite"), twin = icpt),
		symmetric = list(net = list(symmetric = TRUE), off = list(symmetric = TRUE, nvar = FALSE), twin = icpt),
		poisson_symmetric = list(
			net = list(symmetric = TRUE, family = "poisson"),
			off = list(
				symmetric = TRUE,
				nvar = FALSE, family = "poisson"
			),
			twin = icpt
		)
	)
	for (nm in names(cases)) {
		cs = cases[[nm]]
		d = do.call(nm_net, cs$net)
		args = modifyList(list(R = 0), cs$off)
		f = do.call(nm_fit, c(list(d, dynamic_ab = TRUE), args))
		g = do.call(nm_fit, c(list(d), modifyList(args, cs$twin)))
		for (el in nm_same) expect_identical(f[[el]], g[[el]], info = paste(nm, el))
		# no moving effects on the fit
		expect_false(f$dynamic_ab, info = nm)
		for (el in c("rho_ab", "sigma_ab", "a_dynamic", "b_dynamic", "sigma_ab_prior_scale")) {
			expect_null(f[[el]], info = paste(nm, el))
		}
		# the intercept moves when there is one, the record of the rule stays
		has_icpt = !isFALSE(cs$off$intercept)
		expect_identical(length(dim(f$BETA)) == 3L, has_icpt, info = nm)
		expect_identical(isTRUE(f$dynamic_intercept_from_ab), has_icpt, info = nm)
	}
})

test_that("every margin off: the methods run on the resolved fit", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	d = nm_net()
	fits = list(
		icpt = nm_fit(d, R = 0, dynamic_ab = TRUE, rvar = FALSE, cvar = FALSE),
		positions = nm_fit(d, R = 1, dynamic_uv = TRUE, dynamic_ab = TRUE, rvar = FALSE, cvar = FALSE),
		static = nm_fit(d, R = 0, dynamic_ab = TRUE, rvar = FALSE, cvar = FALSE, intercept = FALSE)
	)
	# the warm start of moving positions is computed without the moving effects
	expect_true(fits$positions$als_start)
	pdf(NULL)
	on.exit(grDevices::dev.off(), add = TRUE)
	for (nm in names(fits)) {
		f = fits[[nm]]
		out = capture.output(print(f), print(summary(f)))
		expect_false(any(grepl("rho_ab|sigma_ab", out)), info = nm)
		expect_no_error(coef(f))
		expect_no_error(confint(f))
		expect_no_error(fitted(f))
		expect_no_error(residuals(f))
		expect_no_error(print(trace_plot(f)))
		expect_no_error(plot(f))
		expect_no_error(simulate(f, nsim = 1, seed = 1))
		expect_no_error(simulate(f, nsim = 1, type = "approximate", seed = 1))
		if (nm == "static") {
			# a fit with no moving term forecasts the fitted values, silently
			expect_no_warning({
				p = predict(f, h = 2, seed = 1)
			})
		} else p = predict(f, h = 2, seed = 1)
		expect_true(all(is.finite(unlist(lapply(p, function(m) m[row(m) != col(m)])))), info = nm)
	}
	# the moving intercept forecast holds the last level (rw1)
	expect_identical(fits$icpt$dynamic_beta_kind_by_block[["intercept"]], "rw1")
})

test_that("every margin off: the refusal is kept; ordinal fits resolve as every family", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	d = nm_net(periods = 1)
	expect_error(nm_fit(d, R = 0, dynamic_ab = TRUE, rvar = FALSE, cvar = FALSE), "at least 2 time periods")
	# ordinal fits with either kind of cutpoints
	d = nm_net(periods = 3)
	d$Y = lapply(d$Y, function(y) { o = (y > -0.5) + (y > 0.5) + 1; o[is.na(y)] = NA; o })
	for (cut in c("data_induced", "explicit")) {
		f = nm_fit(
			d,
			R = 0,
			family = "ordinal",
			ordinal_cutpoints = cut,
			intercept = TRUE,
			dynamic_ab = TRUE,
			rvar = FALSE,
			cvar = FALSE
		)
		expect_false(f$dynamic_ab, info = cut)
		expect_null(f$rho_ab)
		# explicit cutpoints keep the moving intercept; data-induced cutpoints leave the intercept out
		explicit = identical(cut, "explicit")
		expect_identical(isTRUE(f$dynamic_intercept_from_ab), explicit, info = cut)
		if (explicit) expect_identical(f$dynamic_beta_kind_by_block[["intercept"]], "rw1", info = cut)
		expect_identical(length(dim(f$BETA)), if (explicit) 3L else 2L, info = cut)
		g = nm_fit(
			d,
			R = 0,
			family = "ordinal",
			ordinal_cutpoints = cut,
			intercept = FALSE,
			dynamic_ab = TRUE,
			rvar = FALSE,
			cvar = FALSE
		)
		expect_false(g$dynamic_ab, info = cut)
		expect_identical(length(dim(g$BETA)), 2L, info = cut)
	}
})
