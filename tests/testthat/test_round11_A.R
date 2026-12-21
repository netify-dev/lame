# round 11, lane A: fast route

# the parts of a fit that must agree to the last digit
r11a_core = function(f) {
	list(coef = unname(coef(f)), VC = unname(unlist(f$VC)), EZ = unname(unlist(f$EZ)))
}

test_that("a one-mode network named on one side fits as the network named on both sides, on every route", {
	skip_on_cran()
	set.seed(4); n = 12; nm = paste0("a", 1:n)
	x = array(rnorm(n * n), c(n, n, 1), dimnames = list(nm, nm, "d"))
	y = x[, , 1] + matrix(rnorm(n * n), n); diag(y) = NA
	y2 = y; dimnames(y2) = list(nm, nm)
	y_row = y; dimnames(y_row) = list(nm, NULL)
	y_col = y; dimnames(y_col) = list(NULL, nm)
	q = function(Y, ...) suppressMessages(ame(Y, Xdyad = x, R = 1, verbose = FALSE, ...))
	ref = r11a_core(q(y2, method = "als"))
	expect_no_warning(f_row <- q(y_row, method = "als"))
	expect_identical(r11a_core(f_row), ref)
	expect_identical(r11a_core(q(y_col, method = "als")), ref)
	expect_identical(r11a_core(suppressMessages(ame_als(y_row, Xdyad = x, R = 1, verbose = FALSE))), r11a_core(suppressMessages(ame_als(y2, Xdyad = x, R = 1, verbose = FALSE))))
	expect_identical(r11a_core(q(y_row, nscan = 60, burn = 10, odens = 10, gof = FALSE)), r11a_core(q(y2, nscan = 60, burn = 10, odens = 10, gof = FALSE)))
	# a panel: one period named on both sides, the other on one side only
	xl = list(p1 = x, p2 = x)
	ql = function(Y, ...) suppressMessages(lame(Y, Xdyad = xl, R = 1, verbose = FALSE, method = "als", ...))
	yl2 = list(p1 = y2, p2 = y2); yl1 = list(p1 = y2, p2 = y_row)
	expect_no_warning(g1 <- ql(yl1))
	expect_identical(r11a_core(g1), r11a_core(ql(yl2)))
	expect_identical(r11a_core(ql(yl1, dynamic_beta = TRUE)), r11a_core(ql(yl2, dynamic_beta = TRUE)))
	expect_identical(r11a_core(suppressMessages(lame_als(yl1, Xdyad = xl, R = 1, verbose = FALSE))), r11a_core(suppressMessages(lame_als(yl2, Xdyad = xl, R = 1, verbose = FALSE))))
	expect_identical(r11a_core(suppressMessages(lame:::lame_dynamic_als(yl1, Xdyad = xl, R = 1, dynamic_ab = TRUE, verbose = FALSE))),
		r11a_core(suppressMessages(lame:::lame_dynamic_als(yl2, Xdyad = xl, R = 1, dynamic_ab = TRUE, verbose = FALSE))))
})

test_that("symmetric and binary networks and covariates named on one side read the one set of names", {
	skip_on_cran()
	set.seed(5); n = 12; nm = paste0("a", 1:n)
	x = array(rnorm(n * n), c(n, n, 1), dimnames = list(nm, nm, "d")); x[, , 1] = x[, , 1] + t(x[, , 1])
	ys = x[, , 1] + matrix(rnorm(n * n), n); ys = ys + t(ys); diag(ys) = NA
	ys2 = ys; dimnames(ys2) = list(nm, nm); ys1 = ys; dimnames(ys1) = list(nm, NULL)
	qs = function(Y) suppressMessages(ame(Y, Xdyad = x, R = 1, symmetric = TRUE, method = "als", verbose = FALSE))
	expect_identical(r11a_core(qs(ys1)), r11a_core(qs(ys2)))
	yb = 1 * (x[, , 1] + matrix(rnorm(n * n), n) > 0); diag(yb) = NA
	yb2 = yb; dimnames(yb2) = list(nm, nm); yb1 = yb; dimnames(yb1) = list(NULL, nm)
	qb = function(Y) suppressMessages(ame(Y, Xdyad = x, R = 1, family = "binary", method = "als", verbose = FALSE))
	expect_identical(r11a_core(qb(yb1)), r11a_core(qb(yb2)))
	# Xdyad named on its rows only, Xrow named, Xcol unnamed
	y = x[, , 1] + matrix(rnorm(n * n), n); diag(y) = NA
	y2 = y; dimnames(y2) = list(nm, nm); y1 = y; dimnames(y1) = list(nm, NULL)
	xr = x; dimnames(xr) = list(nm, NULL, "d")
	Xr = matrix(rnorm(n), n, 1, dimnames = list(nm, "r")); Xc = matrix(rnorm(n), n, 1, dimnames = list(NULL, "c"))
	qc = function(Y, X, ...) suppressMessages(ame(Y, Xdyad = X, Xrow = Xr, Xcol = Xc, R = 1, verbose = FALSE, ...))
	expect_no_warning(f1 <- qc(y1, xr, method = "als"))
	expect_identical(r11a_core(f1), r11a_core(qc(y2, x, method = "als")))
	expect_identical(r11a_core(qc(y1, xr, nscan = 60, burn = 10, odens = 10, gof = FALSE)), r11a_core(qc(y2, x, nscan = 60, burn = 10, odens = 10, gof = FALSE)))
	# a covariate named on one side, in another order: its one set of names places rows and columns
	o = rev(seq_len(n)); xo = x[o, o, , drop = FALSE]; dimnames(xo) = list(nm[o], NULL, "d")
	expect_identical(r11a_core(qc(y2, xo, method = "als")), r11a_core(qc(y2, x, method = "als")))
})

test_that("simulate() of a fast fit draws at the predictions of newdata and refuses what predict() refuses", {
	skip_on_cran()
	set.seed(6); n = 10; nm = paste0("a", 1:n)
	x = array(rnorm(n * n), c(n, n, 1), dimnames = list(nm, nm, "d"))
	y = 2 * x[, , 1] + matrix(rnorm(n * n), n); diag(y) = NA
	f = suppressMessages(ame(y, Xdyad = x, R = 1, method = "als", verbose = FALSE))
	xn = x; xn[] = rnorm(n * n)
	# the same noise (same seed) around the predictor predict(newdata, type = "link") gives
	d_sim = simulate(f, seed = 1, newdata = xn)$Y[[1]] - simulate(f, seed = 1)$Y[[1]]
	d_pred = predict(f, newdata = xn, type = "link") - predict(f, type = "link")
	expect_equal(unname(d_sim), unname(d_pred))
	expect_false(isTRUE(all.equal(simulate(f, seed = 1, newdata = xn, posterior = TRUE)$Y, simulate(f, seed = 1, posterior = TRUE)$Y)))
	# a panel, and a fit with moving effects
	yl = list(p1 = y, p2 = y + matrix(rnorm(n * n), n)); xl = list(p1 = x, p2 = x); xnl = list(p1 = xn, p2 = x)
	for (g in list(suppressMessages(lame(yl, Xdyad = xl, R = 1, method = "als", verbose = FALSE)),
			suppressMessages(lame(yl, Xdyad = xl, R = 1, method = "als", dynamic_ab = TRUE, verbose = FALSE)))) {
		d_sim = Map(`-`, simulate(g, seed = 2, newdata = xnl)$Y[[1]], simulate(g, seed = 2)$Y[[1]])
		d_pred = Map(`-`, predict(g, newdata = xnl, type = "link"), predict(g, type = "link"))
		expect_equal(unname(lapply(d_sim, unname)), unname(lapply(d_pred, unname)))
		expect_error(simulate(g, newdata = list(xn)), class = class(tryCatch(predict(g, newdata = list(xn)), error = function(e) e))[1])
	}
	# binary: replicates at the estimates use the probability of predict(newdata)
	yb = 1 * (y > 0)
	fb = suppressMessages(ame(yb, Xdyad = x, R = 0, family = "binary", method = "als", verbose = FALSE))
	sb = simulate(fb, nsim = 400, seed = 3, newdata = xn)
	expect_lt(abs(mean(sapply(sb$Y, mean, na.rm = TRUE)) - mean(predict(fb, newdata = xn), na.rm = TRUE)), 0.02)
	# the refusals of predict(), with their classes
	xb = xn; dimnames(xb)[[3]] = "zz"
	cls = function(e) class(tryCatch(e, error = function(e) e))[1]
	expect_identical(cls(simulate(f, newdata = xb)), cls(predict(f, newdata = xb)))
	expect_identical(cls(simulate(f, newdata = list(Xdyad = xn, other = xn))), cls(predict(f, newdata = list(Xdyad = xn, other = xn))))
	expect_identical(cls(simulate(f, newdata = "a")), cls(predict(f, newdata = "a")))
	expect_error(simulate(f, newdata = xn, h = 3), class = "lame_unused_argument")
	expect_error(simulate(f, nsmi = 2), class = "lame_unused_argument")
})

test_that("methods of fast fits refuse an argument they do not take", {
	skip_on_cran()
	set.seed(7); n = 10
	y = matrix(rnorm(n * n), n); diag(y) = NA
	f = suppressMessages(ame(y, R = 1, method = "als", verbose = FALSE))
	yl = list(y, y + matrix(rnorm(n * n), n))
	g = suppressMessages(lame(yl, R = 1, method = "als", verbose = FALSE))
	d = suppressMessages(lame(yl, R = 1, method = "als", dynamic_ab = TRUE, verbose = FALSE))
	for (o in list(f, g, d)) {
		for (fn in c("coef", "fitted", "residuals", "vcov", "confint", "summary", "print", "nobs", "prior_summary", "tidy", "glance", "latent_positions", "predict")) {
			expect_error(suppressMessages(do.call(fn, list(o, zz = 1))), class = "lame_unused_argument")
		}
		expect_error(print(summary(o), zz = 1), class = "lame_unused_argument")
		expect_error(ggplot2::autoplot(o, zz = 1), class = "lame_plot_argument")
		expect_error(gof_plot(o, zz = 1), class = "lame_plot_argument")
	}
	expect_error(ab_plot.ame_als(f, zz = 1), class = "lame_plot_argument")
	expect_no_error(suppressWarnings(predict(f, h = 0, interval = "none")))
})

test_that("every argument the fast route does not take is a setting of the sampler or a refused part of the model", {
	skip_on_cran()
	set.seed(2); n = 10
	y = matrix(rnorm(n * n), n); diag(y) = NA; yl = list(p1 = y, p2 = y + matrix(rnorm(n * n), n))
	lists = c(lame:::.core_als_sampler_settings, lame:::.core_als_model_parts, "...")
	expect_length(setdiff(names(formals(ame)), c(lame:::.core_als_forwarded_ame, lists)), 0L)
	expect_length(setdiff(names(formals(lame)), c(lame:::.core_als_forwarded_lame, lists)), 0L)
	expect_length(intersect(lame:::.core_als_sampler_settings, lame:::.core_als_model_parts), 0L)
	# g is a part of the model: refused on every fast route; its default given by name changes nothing
	cls = "lame_als_model_argument"
	expect_error(ame(y, R = 0, method = "als", g = 1e-4, verbose = FALSE), class = cls)
	expect_error(lame(yl, R = 0, method = "als", g = 1e-4, verbose = FALSE), class = cls)
	expect_error(lame(yl, R = 0, method = "als", dynamic_ab = TRUE, g = 1e-4, verbose = FALSE), class = cls)
	expect_s3_class(suppressMessages(ame(y, R = 0, method = "als", g = NA, verbose = FALSE)), "ame_als")
	expect_message(ame(y, R = 0, method = "als", nscan = 10, verbose = FALSE), class = "lame_als_ignored_args")
	# the refusals of intercept = FALSE and dynamic_rho = TRUE carry the class, and keep their own
	expect_error(ame(y, method = "als", intercept = FALSE, verbose = FALSE), class = cls)
	expect_error(lame(yl, method = "als", intercept = FALSE, verbose = FALSE), class = cls)
	e = expect_error(lame(yl, method = "als", dynamic_rho = TRUE, verbose = FALSE), class = cls)
	expect_s3_class(e, "lame_als_dynamic_rho")
	expect_error(ame(round(abs(y)), family = "ordinal", method = "als", verbose = FALSE), class = cls)
})

test_that("dcor = FALSE fits no dyadic correlation on every fast route and family", {
	skip_on_cran()
	set.seed(2); n = 15
	e = matrix(rnorm(n * n), n); e = e + 0.8 * t(e); diag(e) = NA
	x = array(rnorm(n * n), c(n, n, 1)); eta = 0.5 * x[, , 1] + e
	ys = list(normal = eta, binary = 1 * (eta > 0), poisson = matrix(rpois(n * n, exp(0.3 * replace(eta, is.na(eta), 0))), n))
	ys$poisson[is.na(eta)] = NA
	pair_cor = function(m) { r = m[upper.tri(m)]; s = t(m)[upper.tri(m)]; ok = is.finite(r) & is.finite(s); stats::cor(r[ok], s[ok]) }
	for (fam in names(ys)) {
		y = ys[[fam]]; diag(y) = NA
		yl = list(p1 = y, p2 = y)
		fits = suppressMessages(suppressWarnings(list(
			ame = ame(y, Xdyad = x, R = 0, family = fam, method = "als", dcor = FALSE, verbose = FALSE),
			lame = lame(yl, R = 0, family = fam, method = "als", dcor = FALSE, verbose = FALSE),
			dynamic = lame(yl, R = 0, family = fam, method = "als", dynamic_ab = TRUE, dcor = FALSE, verbose = FALSE)
		)))
		for (r in names(fits)) {
			f = fits[[r]]
			info = paste(fam, r)
			expect_identical(unname(f$VC[["rho"]]), 0, info = info)
			expect_false(f$dcor, info = info)
			expect_true(is.finite(f$rho_working), info = info)
			out = capture.output(print(summary(f)), print(f))
			expect_false(any(grepl("^\\s*rho\\s|rho = ", out)), info = info)
			expect_false("rho" %in% rownames(confint(f)), info = info)
			expect_false("rho" %in% generics::tidy(f)$term, info = info)
		}
		# replicates draw the two cells of a dyad independently
		if (fam == "normal") {
			f = fits$ame
			s = simulate(f, nsim = 1, seed = 1)$Y[[1]] - f$EZ[[1]]
			expect_lt(abs(pair_cor(s)), 0.3)
			g = suppressMessages(ame(y, Xdyad = x, R = 0, method = "als", verbose = FALSE))
			expect_gt(g$VC[["rho"]], 0.5)
			expect_gt(pair_cor(simulate(g, nsim = 1, seed = 1)$Y[[1]] - g$EZ[[1]]), 0.5)
		}
	}
	# a logit fit, whose default dcor has no pair model, reports the correlation of its pairs as before
	yb = ys$binary; diag(yb) = NA
	fl = suppressMessages(suppressWarnings(ame_als(yb, Xdyad = x, R = 0, family = "binary", link = "logit", verbose = FALSE)))
	expect_gt(abs(fl$VC[["rho"]]), 0.1)
})

test_that("simulate() of a fast fit takes the samplers' newdata list and reads its Xdyad as the bare array", {
	skip_on_cran()
	set.seed(11); n = 10; nm = paste0("a", 1:n)
	x = array(rnorm(n * n), c(n, n, 1), dimnames = list(nm, nm, "d"))
	y = 2 * x[, , 1] + matrix(rnorm(n * n), n); diag(y) = NA
	xr = matrix(rnorm(n), n, 1, dimnames = list(nm, "r"))
	xn = x; xn[] = rnorm(n * n)
	same = function(g, nd_list, nd_bare, ...) {
		expect_identical(simulate(g, seed = 4, newdata = nd_list, ...)$Y, simulate(g, seed = 4, newdata = nd_bare, ...)$Y)
	}
	f = suppressMessages(ame(y, Xdyad = x, Xrow = xr, R = 1, method = "als", verbose = FALSE))
	fa = suppressMessages(ame_als(y, Xdyad = x, R = 1, verbose = FALSE))
	for (g in list(f, fa)) {
		same(g, list(Xdyad = xn), xn)
		same(g, list(Xdyad = xn), xn, posterior = TRUE)
		# the shift of the replicates is the dyadic coefficient times the shift of the covariate
		d_sim = simulate(g, seed = 1, newdata = list(Xdyad = xn))$Y[[1]] - simulate(g, seed = 1)$Y[[1]]
		b = coef(g)[grep("_dyad$", names(coef(g)))]
		d_hand = b * (xn[, , 1] - x[, , 1]); diag(d_hand) = NA
		expect_equal(unname(d_sim), unname(d_hand))
		expect_identical(simulate(g, seed = 4, newdata = list(Xdyad = NULL))$Y, simulate(g, seed = 4)$Y)
	}
	# new node covariates are refused, with or without Xdyad
	expect_error(simulate(f, newdata = list(Xrow = xr)), class = "lame_newdata_covariates")
	expect_error(simulate(f, newdata = list(Xdyad = xn, Xcol = xr)), class = "lame_newdata_covariates")
	# panels: static, moving effects (lame_dynamic_als) and lame_als
	yl = list(p1 = y, p2 = y + matrix(rnorm(n * n), n)); xl = list(p1 = x, p2 = x); xnl = list(p1 = xn, p2 = x)
	for (g in list(suppressMessages(lame(yl, Xdyad = xl, R = 1, method = "als", verbose = FALSE)),
			suppressMessages(lame(yl, Xdyad = xl, R = 1, method = "als", dynamic_ab = TRUE, verbose = FALSE)),
			suppressMessages(lame_als(yl, Xdyad = xl, R = 1, verbose = FALSE)))) {
		same(g, list(Xdyad = xnl), xnl)
		expect_error(simulate(g, newdata = list(Xdyad = xnl, Xrow = list(xr, xr))), class = "lame_newdata_covariates")
	}
})

test_that("the dynamic fast route refuses unequal gaps of time_index and fits evenly spaced times per period", {
	skip_on_cran()
	set.seed(12); n = 10; Tt = 3; nm = paste0("a", 1:n)
	yl = lapply(seq_len(Tt), function(t) { y = matrix(rnorm(n * n), n, dimnames = list(nm, nm)); diag(y) = NA; y })
	names(yl) = paste0("p", seq_len(Tt))
	yb = lapply(yl, function(y) 1 * (y > 0))
	fit = function(...) lame(yl, method = "als", verbose = FALSE, ...)
	# unequal gaps: a model the empirical-Bayes route does not fit, for every family and moving part
	expect_error(fit(dynamic_ab = TRUE, time_index = c(1, 2, 4)), class = "lame_als_model_argument")
	expect_error(lame(yb, method = "als", verbose = FALSE, family = "binary", R = 1, dynamic_uv = TRUE, time_index = c(1, 3, 4)), class = "lame_als_model_argument")
	expect_error(lame(lapply(yb, function(y) 2 * y), method = "als", verbose = FALSE, family = "poisson", dynamic_ab = TRUE, time_index = c(0, 1, 3)), class = "lame_als_model_argument")
	# evenly spaced times: the fit of unit steps, with one classed message and no warning
	f1 = suppressMessages(fit(dynamic_ab = TRUE))
	expect_no_warning(expect_message(f2 <- fit(dynamic_ab = TRUE, time_index = c(2, 4, 6)), class = "lame_als_time_steps"))
	expect_identical(f2$coefficients, f1$coefficients)
	expect_identical(f2$a_dynamic, f1$a_dynamic)
	expect_no_message(fit(dynamic_ab = TRUE, time_index = 5:7), class = "lame_als_time_steps")
	# the penalised route takes the gaps for moving effects (left as it is) and refuses them for an ar1
	# coefficient path, which moves one step per period
	x = lapply(seq_len(Tt), function(t) array(rnorm(n * n), c(n, n, 1), dimnames = list(nm, nm, "d")))
	pen = function(...) suppressMessages(lame:::lame_dynamic_als(yl, Xdyad = x, verbose = FALSE, bias_correct = "none", ...))
	expect_no_warning(pen(dynamic_ab = TRUE, time_index = c(1, 2, 4)))
	expect_error(pen(dynamic_beta = "dyad", dynamic_beta_kind = "ar1", time_index = c(1, 2, 4)), class = "lame_als_model_argument")
	expect_message(lame:::lame_dynamic_als(yl, Xdyad = x, verbose = FALSE, bias_correct = "none", dynamic_beta = "dyad",
		dynamic_beta_kind = "ar1", time_index = c(1, 3, 5)), class = "lame_als_time_steps")
	# the sampler's start from the penalised fit takes the gaps: an uneven panel still starts from it
	g = suppressWarnings(suppressMessages(lame(yl, R = 1, dynamic_uv = TRUE, time_index = c(1, 2, 4), nscan = 40, burn = 10, odens = 10, gof = FALSE, plot = FALSE, verbose = FALSE)))
	expect_true(g$als_start)
})

test_that("the penalised dynamic route and its static fit refuse effects switched off and pooled paths", {
	skip_on_cran()
	set.seed(13); n = 10; Tt = 3; nm = paste0("a", 1:n)
	yl = lapply(seq_len(Tt), function(t) { y = matrix(rnorm(n * n), n, dimnames = list(nm, nm)); diag(y) = NA; y })
	ys = lapply(yl, function(y) { y[lower.tri(y)] = t(y)[lower.tri(y)]; y })
	pen = function(y, ...) lame:::lame_dynamic_als(y, verbose = FALSE, bias_correct = "none", ...)
	expect_error(pen(yl, dynamic_ab = TRUE, rvar = FALSE), class = "lame_als_model_argument")
	expect_error(pen(yl, dynamic_ab = TRUE, cvar = FALSE), class = "lame_als_model_argument")
	expect_error(pen(ys, symmetric = TRUE, dynamic_ab = TRUE, nvar = FALSE), class = "lame_als_model_argument")
	expect_error(pen(yl, dynamic_beta = "intercept", dynamic_beta_pool = "rho"), class = "lame_als_model_argument")
	# switches at their defaults change nothing: the fit without them, and no notice
	f0 = suppressMessages(pen(yl, dynamic_ab = TRUE))
	expect_no_message(f1 <- pen(yl, dynamic_ab = TRUE, rvar = TRUE, cvar = TRUE), class = "lame_als_ignored_args")
	expect_identical(f1$coefficients, f0$coefficients)
	# the static fit of a call with no moving part refuses them as the static route of lame() does
	expect_error(lame(yl, method = "als", dynamic_beta = character(0), rvar = FALSE, verbose = FALSE), class = "lame_als_model_argument")
	# the sampler's start from the penalised fit fits every effect; the chain switches them off
	g = suppressWarnings(suppressMessages(lame(yl, R = 1, dynamic_uv = TRUE, rvar = FALSE, nscan = 40, burn = 10, odens = 10, gof = FALSE, plot = FALSE, verbose = FALSE)))
	expect_true(g$als_start)
	expect_true(is.null(g$APM) || all(g$APM == 0, na.rm = TRUE))
})
