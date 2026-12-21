# the fields a fast fit shares with the samplers: one shape and one meaning on every route

test_that("the effects prior degrees of freedom follow the larger mode on both orientations", {
	skip_on_cran()
	set.seed(68)
	Y = matrix(rnorm(12 * 60), 12, 60, dimnames = list(sprintf("r%02d", 1:12), sprintf("c%02d", 1:60)))
	eta_mcmc = function(y) {
		ame(y, mode = "bipartite", family = "normal", R = 0, burn = 5, nscan = 10, odens = 5,
			gof = FALSE, verbose = FALSE)$prior$eta0
	}
	eta_fast = function(y) {
		suppressMessages(ame(y, mode = "bipartite", family = "normal", R = 0, method = "als", verbose = FALSE))$eb$eta0
	}
	expect_identical(eta_mcmc(Y), eta_mcmc(t(Y)))
	expect_equal(eta_mcmc(Y), round(4 + 3 * 60 / 100))
	expect_identical(eta_fast(Y), eta_fast(t(Y)))
	# the dynamic normal estimator reads the same rule
	Yl = list(t1 = Y, t2 = Y + rnorm(length(Y)))
	eta_dyn = function(yl) {
		suppressMessages(suppressWarnings(lame(yl, mode = "bipartite", family = "normal", R = 0, method = "als",
			dynamic_ab = TRUE, verbose = FALSE)))$eb$eta0
	}
	expect_identical(eta_dyn(Yl), eta_dyn(lapply(Yl, t)))
	expect_equal(eta_dyn(Yl), round(4 + 3 * 60 / 100))
})

# the three fast routes on one panel: the static estimator (lame(method = "als")), the block solver
# (bias_correct = "none") and the dynamic empirical-Bayes estimator
contract_fits = function(family = "normal", symmetric = FALSE, ...) {
	d = sdy_panel(n = 12, Tt = 4, family = family, seed = 7, symmetric = symmetric)
	q = function(e) suppressMessages(suppressWarnings(e))
	list(
		static = q(lame(d$Y, d$X, family = family, R = 1, symmetric = symmetric, method = "als", verbose = FALSE)),
		block = q(lame:::lame_dynamic_als(d$Y, d$X, family = family, R = 1, symmetric = symmetric, dynamic_ab = TRUE,
			bias_correct = "none", verbose = FALSE, ...)),
		eb = q(lame:::lame_dynamic_als(d$Y, d$X, family = family, R = 1, symmetric = symmetric, dynamic_ab = TRUE,
			verbose = FALSE, ...)),
		d = d
	)
}

test_that("the block solver stores the plain deviance of its fitted values", {
	skip_on_cran()
	dev_of = function(y, mu, family) {
		ok = is.finite(y)
		y = y[ok]; mu = mu[ok]
		switch(family,
			normal = sum((y - mu)^2),
			binary = -2 * sum(y * log(mu) + (1 - y) * log(1 - mu)),
			poisson = 2 * sum(ifelse(y > 0, y * log(y / mu), 0) - (y - mu)))
	}
	for (family in c("normal", "binary", "poisson")) {
		d = sdy_panel(n = 12, Tt = 4, family = family, seed = 3)
		fit = suppressMessages(suppressWarnings(lame:::lame_dynamic_als(d$Y, d$X, family = family, dynamic_ab = TRUE,
			bias_correct = "none", verbose = FALSE)))
		dev = sum(vapply(seq_along(d$Y), function(t) dev_of(d$Y[[t]], fit$fitted[[t]], family), 0))
		expect_equal(fit$deviance, dev, tolerance = 1e-8, info = family)
		# the penalised objective is kept beside it
		expect_true(is.finite(fit$objective))
	}
})

test_that("the shared fields of a fast fit have one shape on every route", {
	skip_on_cran()
	fits = contract_fits("normal")
	tn = names(fits$d$Y)
	for (route in c("static", "block", "eb")) {
		fit = fits[[route]]
		# R72: the coefficients with the intercept
		expect_identical(fit$dims$p, length(fit$coefficients), info = route)
		# R76: named effects, and the samplers' APM and BPM
		expect_identical(names(fit$a), fit$row_names, info = route)
		expect_identical(fit$APM, fit$a, info = route)
		expect_identical(fit$BPM, fit$b, info = route)
		# R77: no labels on the dimensions of the factors, as the samplers store them
		expect_null(dimnames(fit$U)[[2L]], info = route)
		# R79: the residuals are the data less the fitted values, by period, with an NA diagonal
		expect_identical(names(fit$residuals), tn, info = route)
		for (t in seq_along(tn)) {
			r = fits$d$Y[[t]] - fit$fitted[[t]]
			diag(r) = NA
			expect_equal(fit$residuals[[t]], r, info = route)
			expect_true(all(is.na(diag(fit$residuals[[t]]))), info = route)
		}
		expect_identical(names(residuals(fit)), tn, info = route)
		expect_identical(fit$link, "identity", info = route)
		expect_true("R_row" %in% names(fit) && "R_col" %in% names(fit), info = route)
		# R78: node covariates given per period are kept per period (none here: the arrays are NULL)
		expect_true(all(c("W_row_arr", "W_col_arr") %in% names(fit)), info = route)
	}
	# R73: the law of the moving effects is named where the effects move, absent where they do not
	expect_identical(fits$block$dynamic$ab_kind, "ar1_penalty")
	expect_identical(fits$eb$dynamic$ab_kind, "ar1_eb")
	expect_null(fits$static$dynamic$ab_kind)
	expect_true("ab_kind" %in% names(fits$static$dynamic))
	# R74: the moving effects carry their persistence and innovation sd on both dynamic routes
	for (route in c("block", "eb")) {
		expect_true(is.numeric(fits[[route]]$rho_ab) && length(fits[[route]]$rho_ab) == 1L, info = route)
		expect_true(is.numeric(fits[[route]]$sigma_ab) && length(fits[[route]]$sigma_ab) == 1L, info = route)
	}
	expect_equal(fits$eb$rho_ab, fits$eb$eb$ab_dynamics$persistence)
	# R79: the dynamic empirical-Bayes fit shows its variance-component errors under the static names
	expect_identical(names(fits$eb$VC_se), names(fits$eb$VC))
	expect_identical(rownames(fits$eb$VC_ci), names(fits$eb$VC))
})

test_that("moving coefficients carry one persistence and one innovation sd per block on both routes", {
	skip_on_cran()
	d = sdy_panel(n = 12, Tt = 5, seed = 4)
	q = function(e) suppressMessages(suppressWarnings(e))
	block = q(lame:::lame_dynamic_als(d$Y, d$X, family = "normal", dynamic_beta = "dyad", bias_correct = "none",
		verbose = FALSE))
	eb = q(lame:::lame_dynamic_als(d$Y, d$X, family = "normal", dynamic_beta = "dyad", verbose = FALSE))
	expect_identical(names(block$rho_beta), names(eb$rho_beta))
	expect_identical(names(block$sigma_beta), names(eb$sigma_beta))
	expect_identical(names(block$rho_beta), "dyad")
})

test_that("panel fast fits keep node covariates given per period", {
	skip_on_cran()
	d = sdy_panel(n = 12, Tt = 3, seed = 5)
	xr = lapply(d$Y, function(y) matrix(rnorm(nrow(y)), nrow(y), 1, dimnames = list(rownames(y), "w")))
	fit = suppressMessages(suppressWarnings(lame(d$Y, d$X, Xrow = xr, family = "normal", R = 0, method = "als",
		verbose = FALSE)))
	expect_identical(dim(fit$W_row_arr), c(12L, 1L, 3L))
})

test_that("a block-solver fit with changing actors reports the moment variance over the actors present", {
	skip_on_cran()
	d = sdy_changing(sdy_panel(n = 12, Tt = 3, seed = 1))
	fit = suppressMessages(suppressWarnings(lame:::lame_dynamic_als(d$Y, d$X, family = "normal", R = 1,
		dynamic_uv = TRUE, bias_correct = "none", verbose = FALSE)))
	present = Reduce(union, lapply(d$Y, function(y) rownames(y)[rowSums(!is.na(y)) > 0]))
	expect_equal(fit$vc_raw[["va"]], var(fit$a[present]))
	expect_equal(fit$VC[["va"]], max(var(fit$a[present]) - fit$vc_noise[["va"]], 0))
})

test_that("U L U' reproduces the stored latent term of every symmetric fast fit", {
	skip_on_cran()
	fits = contract_fits("normal", symmetric = TRUE)
	for (route in c("static", "block", "eb")) {
		fit = fits[[route]]
		o = if (is.null(fit$eb$centre)) 0 else unname(fit$eb$centre[["o"]])
		U = fit$U
		# the constant the intercept carries, as the samplers' positions factor UVPM plus that average
		expect_equal(U %*% (fit$L * t(U)) - o, fit$UVPM, ignore_attr = TRUE, tolerance = 1e-8, info = route)
		expect_identical(fit$ULUPM, fit$UVPM, info = route)
		expect_null(dim(fit$L), info = route)
	}
	d = sdy_panel(n = 12, Tt = 3, seed = 6, symmetric = TRUE)
	dyn = suppressMessages(suppressWarnings(lame:::lame_dynamic_als(d$Y, d$X, family = "normal", R = 1,
		symmetric = TRUE, dynamic_uv = TRUE, verbose = FALSE)))
	o = unname(dyn$eb$centre[["o"]])
	for (t in seq_along(d$Y)) {
		expect_equal(dyn$U[, , t] %*% (dyn$L * t(dyn$U[, , t])) - o, dyn$UVPM[, , t], ignore_attr = TRUE,
			tolerance = 1e-8)
	}
})

test_that("the factors of a two-mode fit carry the samplers' labels on every route", {
	skip_on_cran()
	d = sdy_panel(n = 10, Tt = 3, seed = 8, mode = "bipartite")
	q = function(e) suppressMessages(suppressWarnings(e))
	mc = q(ame(d$Y[[1]], mode = "bipartite", R_row = 1, R_col = 1, burn = 5, nscan = 10, odens = 5, gof = FALSE,
		verbose = FALSE))
	fast = list(
		q(lame(d$Y, d$X, mode = "bipartite", family = "normal", R = 1, method = "als", verbose = FALSE)),
		q(lame:::lame_dynamic_als(d$Y, d$X, mode = "bipartite", family = "normal", R = 1, dynamic_ab = TRUE,
			bias_correct = "none", verbose = FALSE)),
		q(lame:::lame_dynamic_als(d$Y, d$X, mode = "bipartite", family = "normal", R = 1, dynamic_ab = TRUE,
			verbose = FALSE))
	)
	for (fit in fast) {
		expect_identical(dimnames(fit$U)[[2L]], dimnames(mc$U)[[2L]])
		expect_identical(dimnames(fit[["V"]])[[2L]], dimnames(mc[["V"]])[[2L]])
		expect_identical(fit$R_row, 1L)
	}
})

test_that("a fit without factors stores the zero product, as the samplers do", {
	skip_on_cran()
	d = sdy_panel(n = 10, Tt = 2, seed = 9)
	fit = suppressMessages(suppressWarnings(ame(d$Y[[1]], family = "normal", R = 0, method = "als", verbose = FALSE)))
	expect_identical(dim(fit$UVPM), c(10L, 10L))
	expect_true(all(fit$UVPM == 0))
})

test_that("the restarts of a stability check record the function by name", {
	skip_on_cran()
	d = sdy_panel(n = 12, Tt = 3, seed = 1)
	fit = suppressMessages(suppressWarnings(lame(d$Y, d$X, family = "normal", dynamic_ab = TRUE, method = "als",
		als_stability = "quick", verbose = FALSE)))
	expect_true(is.name(fit$stability$refits[[1]]$call[[1L]]))
})
