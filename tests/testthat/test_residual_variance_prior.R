skip_on_cran()

test_that("residual prior scale is fixed in observed units and validates overrides", {
	scale = lame:::.lame_residual_prior_scale
	Y = matrix(c(-2, 0.3, 0.8, 1.7, NA, 0.2), 2, 3)
	expect_equal(scale(Y, "normal"), var(c(Y), na.rm = TRUE))
	expect_equal(scale(100 * Y, "normal"), 10000 * scale(Y, "normal"))
	expect_equal(scale(Y, "normal", 0.7), 0.7)
	expect_equal(scale(Y, "poisson"), 1)
	expect_equal(scale(matrix(0, 2, 3), "normal"), 1)
	expect_equal(scale(matrix(2, 2, 3), "normal"), 4)
	expect_null(scale(Y, "binary"))
	for (bad in list(0, -1, NA_real_, Inf, c(1, 2), "1")) {
		expect_error(scale(Y, "normal", bad), "s20.*finite positive scalar")
	}
})

test_that("model paths report and honor a residual prior set before sampling", {
	set.seed(171)
	Y = matrix(
		rnorm(30, sd = 0.3),
		5,
		6,
		dimnames = list(paste0("r", 1:5), paste0("c", 1:6))
	)
	common = list(
		family = "normal", R = 0, rvar = FALSE, cvar = FALSE,
		nscan = 40, burn = 10, odens = 2, gof = FALSE, verbose = FALSE
	)
	for (panel in c(FALSE, TRUE)) for (mode in c("unipartite", "bipartite")) {
		y = if (mode == "bipartite") Y else Y[, 1:5]
		if (mode == "unipartite") {
			colnames(y) = rownames(y)
			diag(y) = NA
		}
		if (panel) y = list(y, y + 0.1)
		fn = if (panel) lame else ame
		a = c(list(Y = y, mode = mode, dcor = FALSE), common)
		f = do.call(fn, a)
		expect_equal(f$s2_prior_scale, var(as.numeric(unlist(y)), na.rm = TRUE))
		a$prior = list(s20 = 0.6)
		f = do.call(fn, a)
		expect_equal(f$s2_prior_scale, 0.6)
		expect_true(all(is.finite(f$VC[, "ve"]) & f$VC[, "ve"] > 0))
		a$prior = list(s20 = -1)
		expect_error(do.call(fn, a), "s20.*finite positive scalar")
	}
	S = Y[, 1:5]; colnames(S) = rownames(S); S = (S + t(S)) / 2; diag(S) = NA
	for (panel in c(FALSE, TRUE)) {
		y = if (panel) list(S, S + 0.1) else S
		f = do.call(
			if (panel) lame else ame,
			c(list(Y = y, symmetric = TRUE, dcor = FALSE, nvar = FALSE, prior = list(s20 = 0.4)), common)
		)
		expect_equal(f$s2_prior_scale, 0.4)
		expect_true(all(is.finite(f$VC[, "ve"]) & f$VC[, "ve"] > 0))
	}
})

test_that("variance-scaled coefficient priors contribute their density", {
	expect_equal(lame:::.lame_static_g_scale(4, 2L), 4)
	expect_equal(lame:::.lame_static_g_scale(c(2, 4, 6), c(2L, 3L)), c(4, 6))
})

test_that("one static coefficient with scalar g is sampled in dynamic-beta fits", {
	set.seed(932)
	Y = lapply(
		1:3,
		function(t) {z = matrix(rnorm(36), 6); diag(z) = NA; dimnames(z) = list(letters[1:6], letters[1:6]); z}
	)
	X = lapply(
		1:3,
		function(t) array(
			rnorm(36),
			c(6, 6, 1),
			dimnames = list(letters[1:6], letters[1:6], "x")
		)
	)
	f = lame(
		Y,
		Xdyad = X,
		R = 0,
		rvar = FALSE,
		cvar = FALSE,
		dcor = FALSE,
		dynamic_beta = "intercept",
		g = 5,
		prior = list(s20 = 0.7),
		burn = 10,
		nscan = 60,
		odens = 2,
		gof = FALSE,
		verbose = FALSE
	)
	expect_true(all(is.finite(f$BETA)))
	expect_length(dim(f$BETA), 3L)
	expect_gt(sd(f$BETA[, "x_dyad", 1L]), 0)
	for (t in 2:3) expect_identical(f$BETA[, "x_dyad", t], f$BETA[, "x_dyad", 1L])
	expect_equal(f$tryErrorChecks$beta_static, 0)
})
