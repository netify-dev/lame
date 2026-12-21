# round 10, lane S: sampler entry, chain extension, several panels

r10s_net = function(n = 10, seed = 1, sym = FALSE) {
	set.seed(seed)
	y = matrix(rnorm(n * n), n, n)
	if (sym) y = (y + t(y)) / 2
	diag(y) = NA
	nm = sprintf("a%02d", seq_len(n))
	dimnames(y) = list(nm, nm)
	y
}

r10s_cli = function(expr) paste(c(capture.output(m <- testthat::capture_messages(expr)), m), collapse = "\n")

test_that("S1: one set of actor names names both sides of a one-mode network", {
	skip_on_cran()
	y = r10s_net()
	nm = colnames(y)
	yc = y; rownames(yc) = NULL
	yr = y; colnames(yr) = NULL
	ref = ame(y, R = 0, nscan = 20, burn = 5, odens = 5, verbose = FALSE, chains = 1, gof = FALSE)
	for (yy in list(yc, yr)) {
		f = ame(yy, R = 0, nscan = 20, burn = 5, odens = 5, verbose = FALSE, chains = 1, gof = FALSE)
		expect_identical(rownames(f$YPM), nm)
		expect_identical(colnames(f$YPM), nm)
		expect_identical(names(f$APM), nm)
		expect_equal(f$BETA, ref$BETA)
	}
	ys = list(t1 = yc, t2 = yc, t3 = yc)
	fl = lame(ys, R = 0, nscan = 20, burn = 5, odens = 5, verbose = FALSE, chains = 1, gof = FALSE)
	expect_identical(names(fl$APM), nm)
	fa = suppressWarnings(ame_als(yc, R = 0))
	fr = suppressWarnings(ame_als(y, R = 0))
	expect_identical(names(fa$APM), names(fr$APM))
	expect_identical(dimnames(fa$YPM), dimnames(fr$YPM))
	expect_length(fa$APM, 10L)
})

test_that("S2: a netify panel keeps its family and symmetry in every chain", {
	skip_on_cran()
	skip_if_not_installed("netify")
	set.seed(3); n = 12; u = rnorm(n)
	dd = do.call(rbind, lapply(1:3, function(t) {
		e = t(combn(n, 2)); z = 2 * u[e[, 1]] * u[e[, 2]] + rnorm(nrow(e))
		data.frame(i = sprintf("a%02d", e[, 1]), j = sprintf("a%02d", e[, 2]), year = 2000 + t, tie = 1 * (z > 0))
	}))
	net = suppressMessages(netify::netify(dd, actor1 = "i", actor2 = "j", time = "year", symmetric = TRUE, weight = "tie"))
	fit = suppressMessages(suppressWarnings(lame(net, R = 0, nscan = 40, burn = 10, odens = 5, chains = 2, cores = 1,
		seed = 1, verbose = FALSE, gof = FALSE)))
	expect_identical(fit$family, "binary")
	expect_true(isTRUE(fit$symmetric))
})

test_that("S3: a time budget that runs out during an extension keeps the last complete block", {
	skip_on_cran()
	fit = lame(list(t1 = r10s_net(seed = 1), t2 = r10s_net(seed = 2)), R = 0, nscan = 20, burn = 5, odens = 5,
		verbose = FALSE, chains = 1, gof = FALSE)
	n0 = nrow(fit$BETA)
	spec = list(K = 2L, nscan = 20, seed = 1, burn = 5, verbose = FALSE, call_env = environment(), resume_args = list(),
		sampler = "lame", max_seconds = 5, elapsed = 0, t0 = 0)
	# the extension block is cut short before its first stored draw
	cut = function(prev, k, seed_k, max_seconds_k) {
		f = prev
		f$BETA = f$BETA[0, , drop = FALSE]
		f$terminated_early = TRUE
		f
	}
	expect_warning(
		out <- lame:::.lame_chain_extend(fit, list("beta"), spec, cut, identity),
		"ran out during extension 1",
		class = "lame_chain_unsettled"
	)
	expect_identical(nrow(out$BETA), n0)
	expect_equal(coef(out), coef(fit))
	# the run was stopped by the time limit, and says so (R242)
	expect_true(out$terminated_early)
	expect_false(out$auto_extend$settled)
	expect_identical(out$auto_extend$extensions, 0L)
})

test_that("S4: lame_multi() refuses moving coefficients over panels of different lengths before fitting", {
	skip_on_cran()
	p3 = list(r10s_net(seed = 1), r10s_net(seed = 2), r10s_net(seed = 3))
	p2 = list(r10s_net(seed = 4), r10s_net(seed = 5))
	local_mocked_bindings(lame = function(...) stop("a panel was fitted"), .package = "lame")
	expect_error(
		lame_multi(list(p3, p2), R = 0, dynamic_beta = TRUE, nscan = 20, burn = 5, odens = 5, verbose = FALSE, chains = 1),
		class = "lame_multi_periods"
	)
	expect_error(
		lame_multi(list(simplify2array(p3), p2), R = 0, dynamic_beta = "intercept", nscan = 20, burn = 5, odens = 5,
			verbose = FALSE, chains = 1),
		class = "lame_multi_periods"
	)
})

test_that("S4: lame_multi() refuses panels that hold different coefficients instead of pooling them by position", {
	skip_on_cran()
	ys = list(r10s_net(seed = 1), r10s_net(seed = 2))
	x1 = array(rnorm(100), c(10, 10, 1), dimnames = list(NULL, NULL, "x1"))
	expect_error(
		lame_multi(list(ys, ys), Xdyad_list = list(x1, NULL), R = 0, nscan = 10, burn = 5, odens = 5, verbose = FALSE,
			chains = 1, gof = FALSE),
		class = "lame_multi_coefficients"
	)
	m = lame_multi(list(ys, ys), R = 0, nscan = 10, burn = 5, odens = 5, verbose = FALSE, chains = 1, gof = FALSE)
	expect_length(m$beta_shared, 1L)
})

test_that("S5: start values that are not finite are refused for every slot taken", {
	skip_on_cran()
	y = r10s_net()
	run = function(sv, fun = ame, yy = y) fun(yy, R = 1, nscan = 10, burn = 5, odens = 5, verbose = FALSE, chains = 1,
		gof = FALSE, start_vals = sv)
	na = rep(NA_real_, 10)
	expect_error(run(list(a = na, b = na)), class = "lame_start_vals_invalid")
	expect_error(run(list(beta = NA_real_)), class = "lame_start_vals_invalid")
	expect_error(run(list(U = matrix(NA_real_, 10, 1))), class = "lame_start_vals_invalid")
	expect_error(run(list(s2 = Inf)), class = "lame_start_vals_invalid")
	expect_error(run(list(Sab = matrix(NaN, 2, 2))), class = "lame_start_vals_invalid")
	expect_error(run(list(rho = "0")), class = "lame_start_vals_invalid")
	expect_error(run(list(Z = y + Inf)), class = "lame_start_vals_invalid")
	expect_error(run(list(a = na), lame, list(y, y)), class = "lame_start_vals_invalid")
	expect_error(run(list(a = na), ame, y[, 1:8]), class = "lame_start_vals_invalid")
	# Z may mark cells with NA; a fit's own start values pass
	f = run(list(Z = y))
	expect_s3_class(f, "ame")
	expect_s3_class(run(f$start_vals), "ame")
	fl = run(NULL, lame, list(y, y))
	expect_s3_class(run(fl$start_vals, lame, list(y, y)), "lame")
})

test_that("S6: print reports a changing composition from what the fit stores", {
	skip_on_cran()
	y = r10s_net(12)
	ys = list(t1 = y, t2 = y[-1, -1], t3 = y)
	fit = lame(ys, R = 0, nscan = 10, burn = 5, odens = 5, verbose = FALSE, chains = 1, gof = FALSE)
	out = r10s_cli(print(fit))
	expect_match(out, "12 x 12 actors in all")
	expect_match(out, "Actors per period: 11 to 12")
	expect_no_match(out, "Total unique nodes")
	fit2 = lame(list(t1 = y, t2 = y), R = 0, nscan = 10, burn = 5, odens = 5, verbose = FALSE, chains = 1, gof = FALSE)
	out2 = r10s_cli(print(fit2))
	expect_match(out2, "12 x 12 per period")
	expect_no_match(out2, "Actors per period")
})

test_that("S7: a symmetric network given as one triangle fits on every route as the full matrix", {
	skip_on_cran()
	y = r10s_net(sym = TRUE)
	yu = y; yu[lower.tri(yu)] = NA
	yl = y; yl[upper.tri(yl)] = NA
	a = function(yy) ame(yy, symmetric = TRUE, R = 1, nscan = 20, burn = 5, odens = 5, verbose = FALSE, chains = 1, gof = FALSE)
	ref = a(y)
	expect_equal(a(yu)$BETA, ref$BETA)
	expect_equal(a(yl)$VC, ref$VC)
	l = function(yy) lame(yy, symmetric = TRUE, R = 1, nscan = 20, burn = 5, odens = 5, verbose = FALSE, chains = 1, gof = FALSE)
	expect_equal(l(list(t1 = yu, t2 = yl))$BETA, l(list(t1 = y, t2 = y))$BETA)
	fa = function(yy) suppressWarnings(suppressMessages(ame_als(yy, symmetric = TRUE, R = 1, verbose = FALSE)))
	expect_equal(coef(fa(yu)), coef(fa(y)))
	expect_equal(coef(fa(yl)), coef(fa(y)))
	fd = function(yy) suppressWarnings(suppressMessages(lame(yy, symmetric = TRUE, R = 1, method = "als", verbose = FALSE)))
	expect_equal(coef(fd(list(t1 = yu, t2 = yl, t3 = yu))), coef(fd(list(t1 = y, t2 = y, t3 = y))))
	# two observed cells that differ are refused on every route
	yb = y; yb[1, 2] = yb[2, 1] + 1
	expect_error(a(yb), class = "lame_not_symmetric")
	expect_error(l(list(yb, y)), class = "lame_not_symmetric")
	expect_error(ame_als(yb, symmetric = TRUE, R = 1), class = "lame_not_symmetric")
})

test_that("S8: a prior Sab0 that is not a 2 x 2 matrix is refused by the prior check", {
	skip_on_cran()
	y = r10s_net()
	run = function(S0, fun = ame, yy = y) fun(yy, R = 0, nscan = 10, burn = 5, odens = 5, verbose = FALSE, chains = 1,
		gof = FALSE, prior = list(Sab0 = S0))
	expect_error(run(c(1, 1)), "2 x 2 matrix", class = "lame_prior_invalid")
	expect_error(run(diag(3)), class = "lame_prior_invalid")
	expect_error(run(matrix(NA_real_, 2, 2)), class = "lame_prior_invalid")
	expect_error(run(c(1, 1), lame, list(y, y)), class = "lame_prior_invalid")
	expect_s3_class(run(diag(2)), "ame")
})
