# dynamic_ab on the compiled core: two-mode panels, ordinal and poisson, no intercept, margins off

dab_net = function(n = 10, m = n, periods = 4, family = "normal", symmetric = FALSE, seed = 3) {
	set.seed(seed)
	two = m != n
	rn = paste0("r", seq_len(n))
	cn = if (two) paste0("c", seq_len(m)) else rn
	a = rnorm(n, 0, 0.5)
	b = rnorm(m, 0, 0.5)
	one = function(t) {
		x = matrix(rnorm(n * m), n, m, dimnames = list(rn, cn))
		eta = 0.2 + 0.5 * x + outer(a + 0.2 * t, b, "+") + matrix(rnorm(n * m), n, m)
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

# records the calls of the core
dab_core_spy = function(env) {
	real = lame:::.ame_core_run
	function(dat, prior, init, ctl) {
		env$calls = c(env$calls, isTRUE(dat$dyn_ab))
		real(dat, prior, init, ctl)
	}
}

dab_cases = list(
	bip_nrm = list(net = list(m = 13), args = list(mode = "bipartite", R = 0)),
	bip_bin_uv = list(
		net = list(m = 13, family = "binary"),
		args = list(mode = "bipartite", family = "binary", R = 1, dynamic_uv = TRUE)
	),
	bip_ord = list(net = list(m = 13, family = "ordinal"), args = list(mode = "bipartite", family = "ordinal", R = 0)),
	bip_poi_fix = list(
		net = list(m = 13, family = "poisson"),
		args = list(mode = "bipartite", family = "poisson", R = 1)
	),
	bip_nrm_noicpt = list(net = list(m = 13), args = list(mode = "bipartite", R = 0, intercept = FALSE)),
	bip_nrm_norvar = list(net = list(m = 13), args = list(mode = "bipartite", R = 0, rvar = FALSE)),
	dir_ord_uv = list(net = list(family = "ordinal"), args = list(family = "ordinal", R = 1, dynamic_uv = TRUE)),
	dir_poi = list(net = list(family = "poisson"), args = list(family = "poisson", R = 0)),
	dir_bin_noicpt = list(net = list(family = "binary"), args = list(family = "binary", R = 0, intercept = FALSE)),
	dir_nrm_nocvar_uv = list(net = list(), args = list(R = 1, dynamic_uv = TRUE, cvar = FALSE)),
	dir_nrm_norvar_noicpt = list(net = list(), args = list(R = 0, rvar = FALSE, intercept = FALSE)),
	sym_ord = list(
		net = list(family = "ordinal", symmetric = TRUE),
		args = list(family = "ordinal", symmetric = TRUE, R = 0)
	),
	sym_poi = list(
		net = list(family = "poisson", symmetric = TRUE),
		args = list(family = "poisson", symmetric = TRUE, R = 0)
	),
	sym_bin_noicpt_uv = list(
		net = list(family = "binary", symmetric = TRUE),
		args = list(family = "binary", symmetric = TRUE, R = 1, dynamic_uv = TRUE, intercept = FALSE)
	)
)

dab_fit = function(case, ...) {
	d = do.call(dab_net, case$net)
	do.call(
		lame,
		c(
			list(d$Y, Xdyad = d$X, dynamic_ab = TRUE, burn = 20, nscan = 40, odens = 4, verbose = FALSE, gof = FALSE),
			case$args,
			list(...)
		)
	)
}

test_that("moving effects run on the core: two-mode, ordinal, poisson, no intercept, a margin off", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	env = new.env()
	local_mocked_bindings(.ame_core_run = dab_core_spy(env), .package = "lame")
	for (nm in names(dab_cases)) {
		env$calls = NULL
		fit = dab_fit(dab_cases[[nm]])
		expect_identical(env$calls, TRUE, info = nm)
		expect_true(all(is.finite(fit$BETA)), info = nm)
		expect_true(all(is.finite(fit$rho_ab)) && all(is.finite(fit$sigma_ab)), info = nm)
		args = dab_cases[[nm]]$args
		# a margin switched off is zero in every period
		if (isFALSE(args$rvar)) expect_true(all(fit$a_dynamic == 0), info = nm)
		if (isFALSE(args$cvar)) expect_true(all(fit$b_dynamic == 0), info = nm)
		# two-mode: rows and columns have their own actors
		if (identical(args$mode, "bipartite")) {
			expect_identical(nrow(fit$a_dynamic), 10L, info = nm)
			expect_identical(nrow(fit$b_dynamic), 13L, info = nm)
		}
	}
})

test_that("moving effects with every margin switched off run on the core without moving effects", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	env = new.env()
	local_mocked_bindings(.ame_core_run = dab_core_spy(env), .package = "lame")
	for (args in list(list(rvar = FALSE, cvar = FALSE), list(symmetric = TRUE, nvar = FALSE))) {
		env$calls = NULL
		d = dab_net(symmetric = isTRUE(args$symmetric))
		fit = do.call(
			lame,
			c(
				list(
					d$Y,
					Xdyad = d$X,
					R = 0,
					dynamic_ab = TRUE,
					burn = 10,
					nscan = 20,
					odens = 2,
					verbose = FALSE,
					gof = FALSE
				),
				args
			)
		)
		# the core runs once, without moving effects; the intercept path of the dynamic_ab rule remains
		expect_identical(env$calls, FALSE)
		expect_s3_class(fit, "lame")
		expect_false(fit$dynamic_ab)
		expect_null(fit$rho_ab)
		expect_identical(length(dim(fit$BETA)), 3L)
	}
})

test_that("the methods run on a two-mode fit with moving effects from the core", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	fit = dab_fit(dab_cases$bip_bin_uv)
	expect_no_error(capture.output(print(summary(fit))))
	expect_true(all(is.finite(as.matrix(confint(fit)[, 1:2]))))
	expect_no_error(predict(fit))
	expect_no_error(simulate(fit, nsim = 2))
	grDevices::pdf(NULL)
	on.exit(grDevices::dev.off(), add = TRUE)
	expect_no_error(print(ab_plot(fit)))
	expect_no_error(print(trace_plot(fit)))
})

test_that("ordinal moving effects with an intercept run on the core with the moving intercept", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	env = new.env()
	local_mocked_bindings(.ame_core_run = dab_core_spy(env), .package = "lame")
	d = dab_net(family = "ordinal")
	# explicit cutpoints: the intercept is an rw1 path; data-induced cutpoints take its place
	expect_warning(
		{
			fit = lame(d$Y, Xdyad = d$X, family = "ordinal", intercept = TRUE, dynamic_ab = TRUE, R = 0, burn = 20, nscan = 40, odens = 2, verbose = FALSE, seed = 1)
		},
		class = "lame_ordinal_intercept"
	)
	expect_identical(dimnames(fit$BETA)[[2]], "x_dyad")
	for (cut in "explicit") {
		env$calls = NULL
		fit = suppressWarnings(lame(
			d$Y,
			Xdyad = d$X,
			family = "ordinal",
			ordinal_cutpoints = cut,
			intercept = TRUE,
			dynamic_ab = TRUE,
			R = 0,
			burn = 20,
			nscan = 40,
			odens = 2,
			verbose = FALSE,
			seed = 1
		))
		expect_identical(env$calls, TRUE, info = cut)
		expect_identical(dim(fit$BETA), c(20L, 2L, 4L), info = cut)
		expect_identical(dimnames(fit$BETA)[[2]], c("intercept", "x_dyad"), info = cut)
		expect_true(isTRUE(fit$dynamic_intercept_from_ab), info = cut)
		expect_identical(fit$dynamic_beta_kind_by_block[["intercept"]], "rw1", info = cut)
		expect_true(all(fit$RHO_BETA == 1), info = cut)
		expect_true(all(is.finite(fit$BETA)) && all(is.finite(fit$SIGMA_BETA)), info = cut)
		expect_true(all(is.finite(fit$a_dynamic)), info = cut)
		# the path moves between periods; the dyadic coefficient is static
		expect_gt(sd(fit$BETA[, "intercept", 4] - fit$BETA[, "intercept", 1]), 0)
		expect_true(all(fit$BETA[, "x_dyad", 1] == fit$BETA[, "x_dyad", 4]), info = cut)
	}
	# dynamic_beta can name the intercept of an explicit-cutpoint fit, which moves as any coefficient;
	# a data-induced fit has none, refused before any warning whatever intercept says
	refuse = function(...) lame(d$Y, Xdyad = d$X, family = "ordinal", dynamic_ab = TRUE, dynamic_beta = "intercept", R = 0, burn = 20, nscan = 40, odens = 2, verbose = FALSE, seed = 1, ...)
	for (icpt in list(TRUE, FALSE, NULL)) {
		args = c(list(ordinal_cutpoints = "data_induced"), if (!is.null(icpt)) list(intercept = icpt))
		expect_no_warning(expect_error(do.call(refuse, args), "cannot include the intercept for family \"ordinal\"", class = "rlang_error"))
	}
	fit = suppressWarnings(refuse(ordinal_cutpoints = "explicit"))
	expect_true(isTRUE(fit$beta_dynamic_mask[1]))
	expect_true(all(is.finite(fit$BETA)))
	# an explicit fit without an intercept has nothing to name: the request selects no coefficient
	expect_error(suppressWarnings(refuse(ordinal_cutpoints = "explicit", intercept = FALSE)), "selected zero coefficients")
})
