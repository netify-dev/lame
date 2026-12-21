# the level of the response enters no prior. A normal response moved by a constant, or a count response
# whose exposure is written in another unit, is the same network, and its fit moves the intercept and
# nothing else. The samplers held the intercept near zero (a zero-centred prior of about the variance of
# the response, on the static intercept, on the first state and the long-run mean of a moving one, and
# on the intercept path of moving effects), and so did the dynamic fast route:
# - a normal response at level 1000 with unit spread was fitted with an intercept near 0 and a noise
#   variance near 1e6, settled and without a word; two-mode fits kept the intercept and inflated the noise;
# - a count fit with period_exposure = 1e5 had its intercept pulled by about one posterior sd;
# - a dynamic fast fit with moving positions put the level in the actor effects and reported effect
#   variances of the size of the squared level (4505 at level 64 where the fit of the centred response
#   gives 0.47).
# The law is checked mechanically: with the same seed, the chain of y + c is the chain of y, moved.

# the panels and the model switches come from helper-laws.R
ll_fit = function(fn, cfg, family = "normal", shift = 0, exposure = 1, fast = FALSE, tight = FALSE) {
	sp = ll_spec[[cfg]]
	mode = if (isTRUE(sp$symmetric)) "sym" else if (identical(sp$mode, "bipartite")) "bip" else "dir"
	P = ll_panel(shift, mode, family); X = sp$X; sp$X = NULL
	args = c(list(P$Y, family = family, seed = 2, verbose = FALSE), sp)
	args = c(args, if (fast) list(method = "als") else list(burn = 10, nscan = 30, odens = 1, chains = 1, gof = FALSE, plot = FALSE))
	if (fast && tight) args = c(args, list(als_tol = 1e-10, als_max_iter = 20000L))
	if (is.null(args$R)) args$R = 0
	if (!is.null(X)) {
		if (grepl("d", X)) args$Xdyad = P$Xd
		if (grepl("r", X)) args$Xrow = P$Xr
		if (grepl("c", X) && mode != "sym") args$Xcol = P$Xc
	}
	if (fn == "ame") {
		args[[1]] = P$Y[[1]]
		for (k in c("Xdyad", "Xrow", "Xcol")) if (!is.null(args[[k]])) args[[k]] = args[[k]][[1]]
	} else if (!fast) {
		args$prior = list(chain_extensions = 0)
		if (exposure != 1) args$period_exposure = rep(exposure, length(P$Y))
	}
	suppressWarnings(suppressMessages(do.call(fn, args)))
}
# the largest distance of the second fit from the first: `same` holds what the level leaves alone,
# `moved` what is either left alone or moved by the shift (the intercept among the coefficients, the
# linear predictor, the fitted response of a normal fit)
ll_gap = function(f0, f1, shift) {
	same = c("VC", "APM", "BPM", "UVPM", "ULUPM", "U", "V", "L", "RHO_BETA", "SIGMA_BETA", "a_dynamic", "b_dynamic", "rho_ab", "sigma_ab", "rho_uv", "sigma_uv")
	moved = c("BETA", "MU_BETA", "EZ", "YPM", "fitted", "mu", "coef_path")
	num = function(v) as.numeric(unlist(v))
	gap = 0; n_moved = 0
	for (nm in intersect(c(same, moved), names(f0))) {
		v0 = f0[[nm]]; v1 = f1[[nm]]
		if (is.list(v0)) { v0 = unlist(v0); v1 = unlist(v1) }
		if (!is.numeric(v0)) next
		d = num(v1) - num(v0); ok = is.finite(d)
		if (length(num(v1)) != length(num(v0)) || any(is.finite(num(v0)) != is.finite(num(v1)))) return(c(gap = Inf, moved = 0))
		if (!any(ok)) next
		away = if (nm %in% moved) pmin(abs(d[ok]), abs(d[ok] - shift)) else abs(d[ok])
		gap = max(gap, away / (1 + abs(num(v0)[ok])))
		if (nm %in% moved) n_moved = n_moved + sum(abs(d[ok] - shift) < abs(d[ok]))
	}
	c(gap = gap, moved = n_moved)
}

test_that("the prior helpers leave the level of the response free", {
	set.seed(1); X = cbind(1, matrix(rnorm(60, 2), 20, 3)); P = crossprod(X) / 7
	Pf = lame:::.lame_prior_flat_first(P)
	# the intercept is flat and the others keep the marginal prior of the joint one
	expect_equal(Pf[1, ], rep(0, 4)); expect_equal(Pf[, 1], rep(0, 4))
	expect_equal(solve(Pf[-1, -1]), solve(P)[-1, -1])
	# that marginal prior is the one of the centred covariates
	expect_equal(Pf[-1, -1], crossprod(scale(X[, -1], scale = FALSE)) / 7, ignore_attr = TRUE)
	expect_equal(lame:::.lame_prior_flat_first(matrix(3, 1, 1)), matrix(0, 1, 1))
	expect_true(lame:::.lame_level_free("normal", TRUE)); expect_true(lame:::.lame_level_free("poisson", TRUE))
	expect_false(lame:::.lame_level_free("normal", FALSE)); expect_false(lame:::.lame_level_free("binary", TRUE))
	expect_false(lame:::.lame_level_free("ordinal", TRUE))
	# the level: the mean of a normal response, the log rate per unit of exposure of a count response
	Y = array(c(1, NA, 3, 4, 5, 6, NA, 8), c(2, 2, 2))
	expect_equal(lame:::.lame_response_level(Y, "normal"), mean(Y, na.rm = TRUE))
	expect_equal(lame:::.lame_response_level(Y, "poisson"), log(sum(Y, na.rm = TRUE) / 6))
	expect_equal(lame:::.lame_response_level(Y, "poisson", log(c(10, 1000))), log(sum(Y, na.rm = TRUE) / (3 * 10 + 3 * 1000)))
	# a period without exposure holds no cell of the rate
	Y0 = Y; Y0[, , 1] = c(0, NA, 0, 0)
	expect_equal(lame:::.lame_response_level(Y0, "poisson", log(c(0, 1000))), log(sum(Y[, , 2], na.rm = TRUE) / (3 * 1000)))
})

test_that("lame(): the chain of a normal response moved by a constant is the same chain, moved", {
	skip_on_cran()
	for (cfg in names(ll_spec)) {
		f0 = ll_fit("lame", cfg)
		for (shift in c(1000, -1e4)) {
			g = ll_gap(f0, ll_fit("lame", cfg, shift = shift), shift)
			expect_lt(g[["gap"]], 1e-4, label = paste("lame", cfg, "shift", shift, "gap"))
			expect_gt(g[["moved"]], 0, label = paste("lame", cfg, "shift", shift, "numbers moved"))
		}
	}
})

test_that("ame(): the chain of a normal response moved by a constant is the same chain, moved", {
	skip_on_cran()
	for (cfg in c("base", "sym", "nod", "bip", "norv", "cov", "covsym", "covbip", "r2", "r2sym", "r1bip")) {
		f0 = ll_fit("ame", cfg)
		for (shift in c(1000, -1e4)) {
			g = ll_gap(f0, ll_fit("ame", cfg, shift = shift), shift)
			expect_lt(g[["gap"]], 1e-4, label = paste("ame", cfg, "shift", shift, "gap"))
			expect_gt(g[["moved"]], 0, label = paste("ame", cfg, "shift", shift, "numbers moved"))
		}
	}
	# read as the reviewer's case: level 1000, the intercept at the level and the noise variance of the response
	f0 = ll_fit("ame", "base"); f1 = ll_fit("ame", "base", shift = 1000)
	expect_equal(mean(f1$BETA[, "intercept"]) - 1000, mean(f0$BETA[, "intercept"]), tolerance = 1e-6)
	expect_equal(colMeans(f1$VC), colMeans(f0$VC), tolerance = 1e-6)
})

test_that("lame(): a count exposure in another unit moves the intercept by its log and nothing else", {
	skip_on_cran()
	for (cfg in c("base", "sym", "bip", "cov", "covbip", "r2", "r1bip", "dab", "dabbip", "dbar1", "dbrw1", "dbbip", "duv")) {
		f0 = ll_fit("lame", cfg, family = "poisson")
		for (e in c(1e-3, 1e5)) {
			f1 = ll_fit("lame", cfg, family = "poisson", exposure = e)
			# the expected counts are those of the fit without the exposure
			expect_equal(unlist(f1$YPM), unlist(f0$YPM), tolerance = 1e-5, label = paste("count", cfg, "exposure", e, "fitted counts"))
			g0 = f0; g0$YPM = f1$YPM = NULL
			g = ll_gap(g0, f1, -log(e))
			expect_lt(g[["gap"]], 1e-4, label = paste("count", cfg, "exposure", e, "gap"))
			expect_gt(g[["moved"]], 0, label = paste("count", cfg, "exposure", e, "numbers moved"))
		}
	}
})

test_that("the fast routes fit a normal response moved by a constant as the same network", {
	skip_on_cran()
	# the static routes solve to their own tolerance, the factor fits to about 1e-3 of a coordinate. a fit with
	# moving effects or coefficients stands within 1e-4 of its limit at the default tolerance, and two fits of one
	# network at two levels can stop an iteration apart: the law is read on fits run to the end
	for (cfg in c("base", "sym", "bip", "cov", "covsym", "covbip", "dab", "dabcov", "dabbip", "dabsym", "dbar1", "dbbip", "duv")) {
		tight = grepl("^da|^db", cfg)
		f0 = ll_fit("lame", cfg, fast = TRUE, tight = tight)
		for (shift in c(1000, -1e4)) {
			g = ll_gap(f0, ll_fit("lame", cfg, shift = shift, fast = TRUE, tight = tight), shift)
			expect_lt(g[["gap"]], 1e-5, label = paste("fast lame", cfg, "shift", shift, "gap"))
			expect_gt(g[["moved"]], 0, label = paste("fast lame", cfg, "shift", shift, "numbers moved"))
		}
	}
	for (cfg in c("base", "sym", "bip", "cov")) {
		f0 = ll_fit("ame", cfg, fast = TRUE)
		g = ll_gap(f0, ll_fit("ame", cfg, shift = 1000, fast = TRUE), 1000)
		expect_lt(g[["gap"]], 1e-5, label = paste("fast ame", cfg, "gap"))
	}
	# the reviewer's reading of the dynamic fit with moving positions: effect variances of the response's own size
	f1 = ll_fit("lame", "duv", shift = 64, fast = TRUE)
	expect_lt(max(unlist(f1$VC)[c("va", "vb")]), 5)
})
