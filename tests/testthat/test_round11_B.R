r11b_quiet = function(expr) suppressWarnings(suppressMessages(expr))
r11b_text = function(expr) gsub("\\s+", " ", paste(capture.output(expr), collapse = " "))

test_that("covariates of a fit with default names are placed by position whatever newdata calls them (R107)", {
	skip_on_cran()
	idx = lame:::.lame_dyad_slice_index
	expect_identical(idx("d1", "Xdyad1_dyad"), 1L)
	expect_identical(idx(c("p", "q"), c("Xdyad1_dyad", "Xdyad2_dyad")), 1:2)
	expect_identical(idx(c("Xdyad2", "Xdyad1"), c("Xdyad1_dyad", "Xdyad2_dyad")), 2:1)
	expect_identical(idx(c("u", "v"), c("Xrow1_row", "Xrow2_row"), role = "row"), 1:2)
	expect_error(idx("d1", "x1_dyad"), class = "lame_newdata_covariates")
	expect_error(lame:::.lame_newdata_cov_index("d1", 1L, c("Xdyad1_dyad", "Xdyad2_dyad")), class = "lame_newdata_covariates")
	set.seed(22); n = 9; nm = paste0("a", 1:n)
	X = array(rnorm(n * n), c(n, n, 1), dimnames = list(nm, nm, "d1")); Y = 1 + X[, , 1] + matrix(rnorm(n * n), n); diag(Y) = NA
	for (meth in c("mcmc", "als")) {
		f = r11b_quiet(ame(Y, Xdyad = X[, , "d1"], R = 0, method = meth, verbose = FALSE, nscan = 300, burn = 50, odens = 5, gof = FALSE))
		expect_true("Xdyad1_dyad" %in% names(coef(f)), info = meth)
		expect_equal(predict(f, newdata = X[, , "d1", drop = FALSE]), predict(f, newdata = unname(X)), tolerance = 1e-12, info = meth)
	}
	Yl = lapply(1:3, function(t) { y = 1 + X[, , 1] + matrix(rnorm(n * n), n); diag(y) = NA; dimnames(y) = list(nm, nm); y })
	Xl = lapply(1:3, function(t) unname(X))
	for (meth in c("mcmc", "als")) {
		g = r11b_quiet(lame(Yl, Xdyad = Xl, R = 0, method = meth, verbose = FALSE, nscan = 200, burn = 20, odens = 5, gof = FALSE))
		named = lapply(1:3, function(t) X)
		expect_equal(predict(g, newdata = named), predict(g, newdata = Xl), tolerance = 1e-12, info = meth)
	}
	# a fit whose covariates the user named keeps refusing other names
	h = r11b_quiet(ame(Y, Xdyad = X, R = 0, verbose = FALSE, nscan = 200, burn = 20, odens = 5, gof = FALSE))
	Xz = X; dimnames(Xz)[[3]] = "other"
	expect_error(predict(h, newdata = Xz), class = "lame_newdata_covariates")
})

test_that("simulate() of a sampler fit reads newdata as predict() does (R106)", {
	skip_on_cran()
	set.seed(6); n = 10; nm = paste0("a", 1:n)
	x = array(rnorm(n * n * 2), c(n, n, 2), dimnames = list(nm, nm, c("d1", "d2")))
	xr = matrix(rnorm(n * 2), n, 2, dimnames = list(nm, c("r1", "r2")))
	y = x[, , 1] - x[, , 2] + xr[, 1] + matrix(rnorm(n * n), n); diag(y) = NA
	f = r11b_quiet(ame(y, Xdyad = x, Xrow = xr, R = 0, nscan = 200, burn = 20, odens = 10, verbose = FALSE, gof = FALSE))
	bad = x; dimnames(bad)[[3]] = c("d1", "typo")
	sim = function(nd, type = "posterior") unlist(simulate(f, nsim = 2, seed = 1, type = type, newdata = nd)$Y)
	for (type in c("posterior", "approximate")) {
		expect_error(sim(list(Xdyad = bad), type), class = "lame_newdata_covariates", info = type)
		expect_error(sim(list(Xdyad = x[, , "d1", drop = FALSE]), type), class = "lame_newdata_covariates", info = type)
		expect_identical(sim(list(Xdyad = x[, , 2:1]), type), sim(list(Xdyad = x), type), info = type)
		xb = xr; colnames(xb) = c("r1", "oops")
		expect_error(sim(list(Xrow = xb), type), class = "lame_newdata_covariates", info = type)
		expect_error(sim(list(Xrow = xr[, 1, drop = FALSE]), type), class = "lame_newdata_covariates", info = type)
		expect_identical(sim(list(Xrow = xr[, 2:1]), type), sim(list(Xrow = xr), type), info = type)
		# a kind of covariate not given keeps its fitted design
		expect_identical(sim(list(Xdyad = x), type), sim(list(Xdyad = x, Xrow = xr), type), info = type)
	}
	expect_error(predict(f, newdata = bad), class = "lame_newdata_covariates")
	expect_error(predict(f, newdata = x[, , "d1", drop = FALSE]), class = "lame_newdata_covariates")
	# a panel fit
	Yl = lapply(1:3, function(t) { yy = x[, , 1] - x[, , 2] + matrix(rnorm(n * n), n); diag(yy) = NA; yy })
	g = r11b_quiet(lame(Yl, Xdyad = lapply(1:3, function(t) x), R = 0, nscan = 200, burn = 20, odens = 10, verbose = FALSE, gof = FALSE))
	expect_error(simulate(g, nsim = 1, seed = 1, newdata = list(Xdyad = lapply(1:3, function(t) bad))), class = "lame_newdata_covariates")
	expect_error(predict(g, newdata = lapply(1:3, function(t) bad)), class = "lame_newdata_covariates")
})

test_that("lame_multi() pools coefficients by name and refuses different sets before any fit (R109)", {
	skip_on_cran()
	set.seed(11); n = 10; nm = paste0("a", 1:n)
	panel = function(cov) { X = lapply(1:3, function(t) array(rnorm(n * n * 2), c(n, n, 2), dimnames = list(nm, nm, cov)))
		Y = lapply(X, function(x) { y = 0.5 * x[, , "d1"] + matrix(rnorm(n * n), n); diag(y) = NA; y }); list(Y = Y, X = X) }
	p1 = panel(c("d1", "d2")); p2 = panel(c("d2", "d1"))
	m = r11b_quiet(lame_multi(list(p1$Y, p2$Y), list(p1$X, p2$X), R = 0, nscan = 200, burn = 20, odens = 5, verbose = FALSE, gof = FALSE, chains = 1))
	expect_identical(names(m$beta_shared), c("intercept", "d1_dyad", "d2_dyad"))
	prec = sapply(m$fits, function(f) 1 / apply(f$BETA[, names(m$beta_shared)], 2, var))
	mu = sapply(m$fits, function(f) colMeans(f$BETA[, names(m$beta_shared)]))
	expect_equal(m$beta_shared, rowSums(prec * mu) / rowSums(prec), tolerance = 1e-10)
	expect_gt(m$beta_shared[["d1_dyad"]], 0.3)
	# a different set is refused before any panel is fitted (the first panel could not be fitted)
	p3 = panel(c("d1", "d3")); bad_y = lapply(p1$Y, function(y) matrix("x", n, n))
	expect_error(lame_multi(list(bad_y, p3$Y), list(p1$X, p3$X), R = 0, nscan = 200, burn = 20, odens = 5, verbose = FALSE, gof = FALSE),
		class = "lame_multi_coefficients")
	expect_error(lame_multi(list(bad_y, p3$Y), list(p1$X, NULL), R = 0, nscan = 200, burn = 20, odens = 5, verbose = FALSE, gof = FALSE),
		class = "lame_multi_coefficients")
})

test_that("the samplers fit a network with no dyad observed both ways as dcor = FALSE, with one notice (R111)", {
	skip_on_cran()
	set.seed(13); n = 12; y = matrix(rnorm(n * n), n); y[lower.tri(y, diag = TRUE)] = NA
	notices = 0
	fit = withCallingHandlers(suppressWarnings(ame(y, R = 0, verbose = FALSE, nscan = 200, burn = 20, odens = 5, gof = FALSE)),
		lame_rho_no_pairs = function(m) notices <<- notices + 1, message = function(m) invokeRestart("muffleMessage"))
	expect_identical(notices, 1)
	text = lame:::.lame_rho_no_pairs_text
	expect_false(fit$dcor)
	expect_true(fit$rho_no_pairs)
	expect_true(all(fit$VC[, "rho"] == 0))
	s = summary(fit)
	expect_false("rho" %in% rownames(lame:::.lame_vc_print(s)$table))
	expect_match(r11b_text(print(s)), text, fixed = TRUE)
	expect_match(r11b_text(print(fit)), text, fixed = TRUE)
	expect_true(r11b_quiet(update(fit, nscan = 100))$rho_no_pairs)
	# the same sentence as the fast route
	a = r11b_quiet(ame(y, R = 0, method = "als", verbose = FALSE))
	expect_identical(lame:::.ae_rho_not_estimated_text(a), text)
	# a panel: no dyad observed both ways in any period
	nm = paste0("a", 1:n); dimnames(y) = list(nm, nm)
	Yl = lapply(1:3, function(t) { z = y; z[!is.na(z)] = rnorm(sum(!is.na(z))); z })
	expect_message(g <- suppressWarnings(lame(Yl, R = 0, verbose = FALSE, nscan = 200, burn = 20, odens = 5, gof = FALSE, dynamic_rho = TRUE)), class = "lame_rho_no_pairs")
	expect_false(g$dcor)
	expect_true(all(g$VC[, "rho"] == 0))
	expect_match(r11b_text(print(summary(g))), text, fixed = TRUE)
	ck = tempfile(fileext = ".rds")
	g1 = r11b_quiet(lame(Yl, R = 0, verbose = FALSE, nscan = 100, burn = 20, odens = 5, gof = FALSE, chains = 1, checkpoint_path = ck))
	g2 = r11b_quiet(lame_resume(ck, nscan_more = 50))
	expect_true(g2$rho_no_pairs)
	expect_true(all(g2$VC[, "rho"] == 0))
	unlink(ck)
	# one period with a pair: the correlation is fitted
	Yl[[2]][2, 1] = 0.5
	h = r11b_quiet(lame(Yl, R = 0, verbose = FALSE, nscan = 100, burn = 20, odens = 5, gof = FALSE, chains = 1))
	expect_true(h$dcor)
	expect_null(h$rho_no_pairs)
})

test_that("a panel the model reproduces exactly does not stop the samplers (R113)", {
	skip_on_cran()
	for (n in 3:4) for (s in 1:4) {
		set.seed(s); y = matrix(rnorm(n * n), n, dimnames = list(letters[1:n], letters[1:n])); diag(y) = NA
		f = r11b_quiet(lame(list(p1 = y, p2 = y, p3 = y), R = 1, nscan = 200, burn = 20, odens = 5, verbose = FALSE, gof = FALSE))
		expect_true(all(is.finite(f$BETA)) && all(is.finite(f$VC)), info = paste(n, s))
		expect_true(all(abs(f$VC[, "rho"]) < 1), info = paste(n, s))
	}
})

test_that("start values and the prior are checked against the model before the sampler runs (R108)", {
	skip_on_cran()
	set.seed(5); n = 12; y = matrix(rnorm(n * n), n); diag(y) = NA
	fit_a = function(...) r11b_quiet(ame(y, nscan = 100, burn = 10, odens = 5, verbose = FALSE, gof = FALSE, chains = 1, ...))
	f1 = fit_a(R = 1); sv = f1$start_vals
	# positions of another rank keep their leading columns
	expect_identical(ncol(fit_a(R = 2, start_vals = sv)$U), 2L)
	expect_s3_class(fit_a(R = 0, start_vals = sv), "ame")
	# the start values of a fit start the same model, also through update()
	expect_s3_class(fit_a(R = 1, start_vals = sv), "ame")
	expect_s3_class(r11b_quiet(update(f1, nscan = 50)), "ame")
	bad = list(a = sv$a[-1], s2 = -1, rho = 1.5, Sab = matrix(c(1, 2, 2, 1), 2), beta = c(1, 2), Z = sv$Z[-1, ], rho_uv = 2, sigma_ab = 0)
	for (nm in names(bad)) {
		e = expect_error(fit_a(R = 1, start_vals = modifyList(sv, bad[nm])), class = "lame_start_vals_invalid", info = nm)
		expect_match(conditionMessage(e), paste0("start_vals$", nm), fixed = TRUE, info = nm)
	}
	expect_match(conditionMessage(expect_error(fit_a(R = 1, start_vals = modifyList(sv, list(a = sv$a[-1]))))), "size 11; the model needs length 12")
	for (pr in list(list(Sab0 = matrix(c(1, 2, 2, 1), 2)), list(Sab0 = -diag(2)), list(eta0 = -1), list(etaab = 0), list(s20 = -1))) {
		expect_error(fit_a(R = 1, prior = pr), class = "lame_prior_invalid", info = names(pr)[1])
	}
	# a panel: the start values of a fit, also through lame_resume()
	nm = paste0("a", 1:n); dimnames(y) = list(nm, nm)
	Yl = lapply(1:3, function(t) { z = y + rnorm(n * n); diag(z) = NA; z })
	# the entries of the parts that move, on a panel that has the part
	fit_p = function(...) r11b_quiet(lame(Yl, nscan = 100, burn = 10, odens = 5, verbose = FALSE, gof = FALSE, chains = 1, ...))
	expect_error(fit_p(R = 0, dynamic_ab = TRUE, prior = list(rho_ab_mean = 1)), class = "lame_prior_invalid")
	expect_error(fit_p(R = 1, dynamic_uv = TRUE, prior = list(sigma_uv_scale = -2)), class = "lame_prior_invalid")
	expect_error(fit_p(R = 0, dynamic_beta = TRUE, prior = list(rho_beta_lower = 0.5, rho_beta_upper = 0.2)), class = "lame_prior_invalid")
	for (args in list(list(R = 1), list(R = 1, dynamic_ab = TRUE), list(R = 1, dynamic_uv = TRUE), list(R = 0, dynamic_rho = TRUE))) {
		fit_l = function(...) r11b_quiet(do.call(lame, c(list(Yl, nscan = 100, burn = 10, odens = 5, verbose = FALSE, gof = FALSE, chains = 1), args, list(...))))
		g = fit_l()
		expect_s3_class(fit_l(start_vals = g$start_vals), "lame")
		expect_error(fit_l(start_vals = modifyList(g$start_vals, list(b = 1:3))), class = "lame_start_vals_invalid")
	}
	g1 = r11b_quiet(lame(Yl, R = 1, nscan = 100, burn = 10, odens = 5, verbose = FALSE, gof = FALSE, chains = 1))
	expect_identical(ncol(r11b_quiet(lame(Yl, R = 2, start_vals = g1$start_vals, nscan = 100, burn = 10, odens = 5, verbose = FALSE, gof = FALSE, chains = 1))$U), 2L)
	ck = tempfile(fileext = ".rds")
	r11b_quiet(lame(Yl, R = 1, nscan = 60, burn = 10, odens = 5, verbose = FALSE, gof = FALSE, chains = 1, checkpoint_path = ck))
	expect_s3_class(r11b_quiet(lame_resume(ck, nscan_more = 30)), "lame")
	unlink(ck)
	# two-mode
	yb = matrix(rnorm(n * 7), n, 7)
	h = r11b_quiet(ame(yb, R = 1, mode = "bipartite", nscan = 100, burn = 10, odens = 5, verbose = FALSE, gof = FALSE, chains = 1))
	expect_s3_class(r11b_quiet(ame(yb, R = 2, mode = "bipartite", start_vals = h$start_vals, nscan = 100, burn = 10, odens = 5, verbose = FALSE, gof = FALSE, chains = 1)), "ame")
	expect_error(r11b_quiet(ame(yb, R = 1, mode = "bipartite", start_vals = modifyList(h$start_vals, list(b = 1:3)), nscan = 100, burn = 10, odens = 5, verbose = FALSE, gof = FALSE, chains = 1)), class = "lame_start_vals_invalid")
})

test_that("forecast designs and choice arguments are refused with the package's classes", {
	skip_on_cran()
	set.seed(1)
	n = 6
	act = letters[1:n]
	Y = lapply(1:4, function(t) { m = matrix(rnorm(n * n), n, n, dimnames = list(act, act)); diag(m) = NA; m })
	names(Y) = paste0("t", 1:4)
	X = lapply(1:4, function(t) array(rnorm(n * n), c(n, n, 1), dimnames = list(act, act, "x")))
	fit = r11b_quiet(lame(Y, Xdyad = X, R = 0, burn = 20, nscan = 40, odens = 2, verbose = FALSE, dynamic_beta = TRUE))
	bn = dimnames(fit$BETA)[[2]]
	D = array(1, c(n, n, length(bn)), dimnames = list(act, act, bn))
	D[, , 2] = X[[4]][, , 1]
	yf = list(Y[[4]])
	expect_s3_class(forecast_pit(fit, yf, newdesign = list(D)), "forecast_pit")
	expect_s3_class(forecast_pit(fit, yf, newdesign = D), "forecast_pit")
	D2 = D
	dimnames(D2)[[3]] = NULL
	expect_s3_class(forecast_pit(fit, yf, newdesign = list(D2)), "forecast_pit")
	expect_error(forecast_pit(fit, yf, newdesign = list(D2[, , 1, drop = FALSE])), class = "lame_newdata_covariates")
	D3 = D
	dimnames(D3)[[3]][2] = "zz"
	expect_error(forecast_pit(fit, yf, newdesign = list(D3)), class = "lame_newdata_covariates")
	expect_error(forecast_pit(fit, yf, newdesign = list(D[1:5, 1:5, , drop = FALSE])), class = "lame_newdata_actors")
	expect_error(forecast_pit(fit, yf, newdesign = list("a")), class = "lame_newdata_form")
	expect_error(predict(fit, type = "zz"), class = "lame_bad_argument")
	expect_error(gof_stats(Y[[1]], mode = "zz"), class = "lame_bad_argument")
	expect_error(uv_plot(fit, layout = "zz"), class = "lame_bad_argument")
	expect_error(trace_plot(fit, params = "zz"), class = "lame_bad_argument")
})

test_that("fits saved with the default names of earlier builds place newdata by position", {
	skip_on_cran()
	idx = lame:::.lame_dyad_slice_index
	expect_identical(idx("d1", "Xdyad_dyad"), 1L)
	expect_identical(idx(c("p", "q"), c("dyad1_dyad", "dyad2_dyad")), 1:2)
	expect_identical(idx(c("p", "q"), c("X1_dyad", "X2_dyad")), 1:2)
	expect_identical(idx(c("u", "v"), c("row1_row", "row2_row"), role = "row"), 1:2)
	expect_identical(idx("w", "col1_col", role = "col"), 1L)
	expect_error(idx(c("p", "q"), c("Xdyad_dyad", "Xdyad2_dyad")), class = "lame_newdata_covariates")
	set.seed(22); n = 9; nm = paste0("a", 1:n)
	X = array(rnorm(n * n), c(n, n, 1), dimnames = list(nm, nm, "d1")); Y = 1 + X[, , 1] + matrix(rnorm(n * n), n); diag(Y) = NA
	ren = function(x) {
		sw = function(v) { if (is.character(v)) v[v == "Xdyad1_dyad"] = "Xdyad_dyad"; if (is.character(v)) v[v == "Xdyad1"] = "Xdyad"; v }
		if (is.list(x) && !is.data.frame(x)) { a = attributes(x); x = lapply(x, ren); attributes(x) = a }
		if (is.character(x) && is.null(dim(x))) x = sw(x)
		if (!is.null(names(x))) names(x) = sw(names(x))
		if (!is.null(dimnames(x))) dimnames(x) = lapply(dimnames(x), sw)
		x
	}
	f = r11b_quiet(ame(Y, Xdyad = X[, , "d1"], R = 0, method = "als", verbose = FALSE, gof = FALSE))
	g = ren(unclass(f)); class(g) = class(f)
	expect_identical(names(coef(g)), c("intercept", "Xdyad_dyad"))
	expect_equal(predict(g, newdata = X), predict(f, newdata = X), tolerance = 1e-12)
})

test_that("the two-mode sampler takes start values as checked, and a panel fit's start values start one network", {
	skip_on_cran()
	set.seed(5); nA = 7; nB = 9
	Yl = lapply(1:3, function(t) matrix(rnorm(nA * nB), nA, nB, dimnames = list(paste0("r", 1:nA), paste0("c", 1:nB))))
	g = r11b_quiet(lame(Yl, R = 1, mode = "bipartite", dynamic_ab = TRUE, nscan = 100, burn = 10, odens = 5, verbose = FALSE, gof = FALSE, chains = 1))
	expect_equal(dim(g$start_vals$Z), c(nA, nB, 3))
	expect_no_warning(f <- suppressMessages(ame(Yl[[3]], R = 1, mode = "bipartite", start_vals = g$start_vals, nscan = 100, burn = 10, odens = 5, verbose = FALSE, gof = FALSE, chains = 1)))
	expect_s3_class(f, "ame")
	n = 7
	Yu = lapply(1:3, function(t) { m = matrix(rnorm(n * n), n, n, dimnames = list(letters[1:n], letters[1:n])); diag(m) = NA; m })
	gu = r11b_quiet(lame(Yu, R = 1, dynamic_uv = TRUE, nscan = 100, burn = 10, odens = 5, verbose = FALSE, gof = FALSE, chains = 1))
	expect_s3_class(r11b_quiet(ame(Yu[[3]], R = 1, start_vals = gu$start_vals, nscan = 100, burn = 10, odens = 5, verbose = FALSE, gof = FALSE, chains = 1)), "ame")
	sv = lame:::.lame_start_vals_model(list(a = matrix(1:6, 3, 2), Z = array(1, c(3, 3, 2)), U = array(2, c(3, 1, 2))), 3, 3, 0, 1)
	expect_identical(sv$a, c(2.5, 3.5, 4.5))
	expect_identical(dim(sv$Z), c(3L, 3L))
	expect_identical(dim(sv$U), c(3L, 1L))
	expect_no_warning(h <- suppressMessages(ame(Yl[[1]], R = 1, mode = "bipartite", start_vals = list(Sab = matrix(0, 2, 2)), nscan = 100, burn = 10, odens = 5, verbose = FALSE, gof = FALSE, chains = 1)))
	expect_s3_class(h, "ame")
})

test_that("one size check for start values, its refusals carry the older class too", {
	skip_on_cran()
	chk = lame:::.lame_start_vals_model
	e = tryCatch(chk(list(a = rnorm(3)), 8, 8, 1, 0, 0, 3), error = function(e) e)
	expect_identical(class(e)[1:3], c("lame_start_vals_shape", "lame_start_vals_invalid", "lame_bad_argument"))
	expect_s3_class(tryCatch(chk(list(s2 = -1), 8, 8, 1, 0), error = function(e) e), "lame_start_vals_invalid")
	expect_false(inherits(tryCatch(chk(list(s2 = -1), 8, 8, 1, 0), error = function(e) e), "lame_start_vals_shape"))
	expect_identical(chk(list(a = matrix(1:8, 8, 1)), 8, 8, 1, 0, 0, 3)$a, as.numeric(1:8))
	expect_identical(chk(list(s2 = c(1, 2, 3)), 8, 8, 1, 0, 0, 3)$s2, 2)
	set.seed(5); nA = 5; nB = 6
	Yb = lapply(1:3, function(t) matrix(rnorm(nA * nB), nA, nB))
	fit = function(sv) suppressMessages(lame(Yb, R = 1, mode = "bipartite", start_vals = sv, nscan = 40, burn = 5, odens = 5, verbose = FALSE, gof = FALSE, chains = 1))
	expect_no_warning(fit(list(Sab = diag(c(1, 0)), s2 = c(1, 1, 1))))
	expect_error(fit(list(Z = matrix(0, nA, nB))), class = "lame_start_vals_shape")
	expect_no_warning(suppressMessages(lame(Yb[1], R = 1, mode = "bipartite", start_vals = list(Z = matrix(0, nA, nB)), nscan = 40, burn = 5, odens = 5, verbose = FALSE, gof = FALSE, chains = 1)))
})
