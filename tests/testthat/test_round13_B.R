# round 13, lane B: inputs and refusals found by the third review of the 1.4.5 candidate

r13b_panel = function(n = 10, T = 3, seed = 1) {
	set.seed(seed); ids = sprintf("r%02d", 1:n)
	Y = lapply(1:T, function(t) { y = matrix(rnorm(n * n), n, n, dimnames = list(ids, ids)); diag(y) = NA; y })
	X = lapply(1:T, function(t) array(rnorm(n * n), c(n, n, 1), dimnames = list(ids, ids, "x")))
	names(Y) = names(X) = paste0("t", 1:T)
	list(Y = Y, X = X, ids = ids)
}

test_that("simulate() reads newdata as predict() does on every route (B1)", {
	skip_on_cran()
	d = r13b_panel()
	f = suppressMessages(lame(d$Y, Xdyad = d$X, R = 1, nscan = 60, burn = 10, odens = 2, verbose = FALSE, plot = FALSE, chains = 1))
	Xs = lapply(d$X, function(x) x[-3, -3, , drop = FALSE])
	expect_error(predict(f, newdata = Xs), class = "lame_covariate_actors")
	expect_error(simulate(f, nsim = 1, newdata = list(Xdyad = Xs), seed = 1), class = "lame_covariate_actors")
	# a covariate given once is checked against every period
	expect_error(simulate(f, nsim = 1, newdata = list(Xdyad = Xs[[1]]), seed = 1), class = "lame_covariate_actors")
	# the whole set, in another order, is read by name
	o = rev(d$ids)
	s1 = simulate(f, nsim = 1, seed = 2, newdata = list(Xdyad = lapply(d$X, function(x) x[o, o, , drop = FALSE])))
	s0 = simulate(f, nsim = 1, seed = 2, newdata = list(Xdyad = d$X))
	expect_equal(s1$Y[[1]], s0$Y[[1]])
	# a panel whose actors change: each period's newdata covers that period's actors only
	Y2 = d$Y; X2 = d$X
	Y2$t2 = Y2$t2[-2, -2]; X2$t2 = X2$t2[-2, -2, , drop = FALSE]
	f2 = suppressMessages(lame(Y2, Xdyad = X2, R = 0, nscan = 60, burn = 10, odens = 2, verbose = FALSE, plot = FALSE, chains = 1))
	expect_s3_class(simulate(f2, nsim = 1, seed = 1, newdata = list(Xdyad = X2)), "lame.sim")
	X3 = X2; X3$t2 = X3$t2[-4, -4, , drop = FALSE]
	expect_error(simulate(f2, nsim = 1, seed = 1, newdata = list(Xdyad = X3)), class = "lame_covariate_actors")
	expect_error(predict(f2, newdata = X3), class = "lame_covariate_actors")
	# one network: a dyadic array that lacks an actor is named as dyadic, never as row covariates
	fa = suppressMessages(ame(d$Y[[1]], Xdyad = d$X[[1]], R = 0, nscan = 60, burn = 10, odens = 2, verbose = FALSE, plot = FALSE, gof = FALSE, chains = 1))
	e = tryCatch(simulate(fa, nsim = 1, newdata = list(Xdyad = d$X[[1]][-3, -3, , drop = FALSE])), error = function(e) e)
	expect_s3_class(e, "lame_covariate_actors")
	expect_false(grepl("row covariates", conditionMessage(e)))
	expect_match(conditionMessage(e), "Xdyad", fixed = TRUE)
	# the fast panel fit refuses with the same class
	fl = suppressMessages(lame(d$Y, Xdyad = d$X, R = 1, method = "als", verbose = FALSE))
	expect_error(simulate(fl, nsim = 1, newdata = list(Xdyad = Xs)), class = "lame_covariate_actors")
})

test_that("a constant covariate beside the intercept is dropped and a collinear set refused, on every route (B2)", {
	skip_on_cran()
	set.seed(2); n = 12; ids = sprintf("r%02d", 1:n)
	Y = matrix(rnorm(n * n), n, n, dimnames = list(ids, ids)); diag(Y) = NA
	age = setNames(rnorm(n), ids)
	Ys = (Y + t(Y)) / 2
	Yb = matrix(rnorm(n * 8), n, 8, dimnames = list(ids, paste0("c", 1:8)))
	const = cbind(c1 = 1, age = age); rownames(const) = ids
	coll = cbind(a = age, b = 2 * age); rownames(coll) = ids
	d = r13b_panel(n = n)
	mc = list(R = 0, nscan = 40, burn = 5, odens = 2, verbose = FALSE, plot = FALSE, chains = 1)
	calls = list(
		ame = function(X) do.call(ame, c(list(Y, Xrow = X, gof = FALSE), mc)),
		ame_als = function(X) ame(Y, Xrow = X, R = 0, method = "als", verbose = FALSE),
		ame_sym = function(X) do.call(ame, c(list(Ys, Xrow = X, symmetric = TRUE, gof = FALSE), mc)),
		ame_sym_als = function(X) ame(Ys, Xrow = X, symmetric = TRUE, R = 0, method = "als", verbose = FALSE),
		ame_bip = function(X) do.call(ame, c(list(Yb, Xrow = X, mode = "bipartite", gof = FALSE), mc)),
		ame_bip_als = function(X) ame(Yb, Xrow = X, mode = "bipartite", R = 0, method = "als", verbose = FALSE),
		lame = function(X) do.call(lame, c(list(d$Y, Xrow = lapply(d$Y, function(y) X)), mc)),
		lame_als = function(X) lame(d$Y, Xrow = lapply(d$Y, function(y) X), R = 0, method = "als", verbose = FALSE),
		lame_dyn_als = function(X) lame(d$Y, Xrow = lapply(d$Y, function(y) X), R = 0, method = "als", dynamic_ab = TRUE, verbose = FALSE)
	)
	for (nm in names(calls)) {
		# the constant column is the intercept's: dropped with one message, and the fit is the fit without it
		m = list()
		f1 = withCallingHandlers(calls[[nm]](const), message = function(c) {
			if (inherits(c, "lame_constant_covariate")) m[[length(m) + 1L]] <<- c
			invokeRestart("muffleMessage")
		})
		f0 = suppressMessages(calls[[nm]](const[, "age", drop = FALSE]))
		expect_length(m, 1L)
		expect_match(conditionMessage(m[[1L]]), "c1 (Xrow)", fixed = TRUE, info = nm)
		expect_equal(coef(f1), coef(f0), info = nm)
		expect_identical(f1$dropped_covariates$names, "c1_row", info = nm)
		e = tryCatch(suppressMessages(calls[[nm]](coll)), error = function(e) e)
		expect_s3_class(e, "lame_design_rank")
		expect_match(conditionMessage(e), "Drop `b_(row|node)`, or one of `a_(row|node)`", info = nm)
	}
})

test_that("a covariate that changes only over periods keeps fitting; intercept = FALSE takes a constant (B2)", {
	skip_on_cran()
	d = r13b_panel(n = 12)
	per_d = lapply(seq_along(d$Y), function(t) array(t, c(12, 12, 1), dimnames = list(d$ids, d$ids, "per")))
	names(per_d) = names(d$Y)
	per_r = lapply(seq_along(d$Y), function(t) { set.seed(t); cbind(per = t, age = rnorm(12)) })
	per_r = lapply(per_r, function(x) { rownames(x) = d$ids; x }); names(per_r) = names(d$Y)
	mc = list(R = 0, nscan = 40, burn = 5, odens = 2, verbose = FALSE, plot = FALSE, chains = 1)
	f1 = suppressMessages(do.call(lame, c(list(d$Y, Xdyad = per_d), mc)))
	expect_true(all(c("intercept", "per_dyad") %in% colnames(f1$BETA)))
	f2 = suppressMessages(lame(d$Y, Xdyad = per_d, R = 0, method = "als", verbose = FALSE))
	expect_true(all(is.finite(coef(f2))))
	f3 = suppressMessages(do.call(lame, c(list(d$Y, Xrow = per_r), mc)))
	expect_true("per_row" %in% colnames(f3$BETA))
	f4 = suppressMessages(lame(d$Y, Xrow = per_r, R = 0, method = "als", dynamic_ab = TRUE, verbose = FALSE))
	expect_true(all(is.finite(coef(f4))))
	# the static fast route enters a node covariate by its per-actor means: refused before fitting, with
	# the cure that keeps its period values
	e = tryCatch(suppressMessages(lame(d$Y, Xrow = per_r, R = 0, method = "als", verbose = FALSE)), error = function(e) e)
	expect_s3_class(e, "lame_design_rank")
	expect_match(conditionMessage(e), "`per_row` changes over periods", fixed = TRUE)
	expect_match(conditionMessage(e), "Xdyad", fixed = TRUE)
	# intercept = FALSE: a constant covariate is the intercept, on the samplers
	set.seed(2); Y = d$Y[[1]]
	const = cbind(c1 = 1, age = rnorm(12)); rownames(const) = d$ids
	f5 = suppressMessages(do.call(ame, c(list(Y, Xrow = const, intercept = FALSE, gof = FALSE), mc)))
	expect_identical(colnames(f5$BETA)[1:2], c("c1_row", "age_row"))
	f6 = suppressMessages(do.call(lame, c(list(d$Y, Xrow = lapply(d$Y, function(y) const), intercept = FALSE), mc)))
	expect_true(all(c("c1_row", "age_row") %in% colnames(f6$BETA)))
})

test_that("the example data's constant slice is dropped: the fit and its newdata as without it (B2)", {
	skip_on_cran()
	data(YX_bin, envir = environment())
	Y = YX_bin$Y; X = YX_bin$X; X0 = X[, , -1]
	mc = list(R = 1, nscan = 40, burn = 10, odens = 2, family = "binary", verbose = FALSE, gof = FALSE, seed = 11)
	# a slice named `intercept` that equals one is the intercept by its own name: no message; under
	# another name the message says where its effect went
	expect_no_message(f1 <- do.call(ame, c(list(Y, Xdyad = X), mc)), class = "lame_constant_covariate")
	Xk = X; dimnames(Xk)[[3]][1] = "k"
	expect_message(fk <- do.call(ame, c(list(Y, Xdyad = Xk), mc)), class = "lame_constant_covariate")
	expect_identical(unname(fk$BETA), unname(f1$BETA))
	f0 = do.call(ame, c(list(Y, Xdyad = X0), mc))
	expect_identical(colnames(f1$BETA), colnames(f0$BETA))
	expect_identical(colnames(f1$BETA)[1], "intercept")
	expect_identical(f1$BETA, f0$BETA)
	expect_identical(f1$dropped_covariates$names, "intercept_dyad")
	# the fast route's density warning on this sparse network is not this test's
	g1 = suppressWarnings(suppressMessages(ame(Y, Xdyad = X, R = 1, family = "binary", method = "als", verbose = FALSE)))
	g0 = suppressWarnings(suppressMessages(ame(Y, Xdyad = X0, R = 1, family = "binary", method = "als", verbose = FALSE)))
	expect_identical(coef(g1), coef(g0))
	g2 = suppressWarnings(suppressMessages(ame_als(Y, Xdyad = X, R = 1, family = "binary", verbose = FALSE)))
	expect_identical(coef(g2), coef(g0))
	# newdata with the slice or without it
	expect_equal(predict(f1, newdata = X), predict(f1, newdata = X0))
	expect_equal(predict(g1, newdata = X), predict(g1, newdata = X0))
	expect_equal(simulate(f1, nsim = 2, seed = 3, newdata = list(Xdyad = X))$Y, simulate(f1, nsim = 2, seed = 3, newdata = list(Xdyad = X0))$Y)
	expect_equal(simulate(g1, nsim = 2, seed = 3, newdata = list(Xdyad = X))$Y, simulate(g1, nsim = 2, seed = 3, newdata = list(Xdyad = X0))$Y)
	# intercept = FALSE keeps it as the intercept under its own name
	f4 = suppressMessages(do.call(ame, c(list(Y, Xdyad = X, intercept = FALSE), mc)))
	expect_identical(colnames(f4$BETA)[1], "intercept_dyad")
	expect_equal(dim(predict(f4, newdata = X)), dim(Y))
	# a panel, on the sampler, the fast route and the dynamic fast route
	d = r13b_panel(n = 12)
	Xp = lapply(d$X, function(x) { y = array(c(x, rep(3, 144)), c(12, 12, 2), dimnames = list(d$ids, d$ids, c("x", "k"))); y })
	pc = list(R = 0, nscan = 40, burn = 5, odens = 2, verbose = FALSE, plot = FALSE, chains = 1, seed = 5)
	l1 = suppressMessages(do.call(lame, c(list(d$Y, Xdyad = Xp), pc)))
	l0 = suppressMessages(do.call(lame, c(list(d$Y, Xdyad = d$X), pc)))
	expect_identical(l1$BETA, l0$BETA)
	expect_equal(predict(l1, newdata = Xp), predict(l0, newdata = d$X))
	a1 = suppressMessages(lame(d$Y, Xdyad = Xp, R = 0, method = "als", verbose = FALSE))
	a0 = suppressMessages(lame(d$Y, Xdyad = d$X, R = 0, method = "als", verbose = FALSE))
	expect_identical(coef(a1), coef(a0))
	expect_equal(predict(a1, newdata = Xp), predict(a0, newdata = d$X))
	y1 = suppressMessages(lame(d$Y, Xdyad = Xp, R = 0, method = "als", dynamic_ab = TRUE, verbose = FALSE))
	y0 = suppressMessages(lame(d$Y, Xdyad = d$X, R = 0, method = "als", dynamic_ab = TRUE, verbose = FALSE))
	expect_identical(coef(y1), coef(y0))
	expect_identical(y1$dropped_covariates$names, "k_dyad")
})

test_that("a bootstrap takes the replicates its interval ends need (B3)", {
	skip_on_cran()
	set.seed(5); n = 14; Y = matrix(rpois(n * n, 2), n, n); diag(Y) = NA
	e = tryCatch(ame(Y, R = 0, family = "poisson", method = "als", bootstrap = 39, verbose = FALSE), error = function(e) e)
	expect_s3_class(e, "lame_als_bootstrap_replicates")
	expect_match(conditionMessage(e), "below B = 39 they are the smallest and largest", fixed = TRUE)
	f0 = suppressMessages(ame(Y, R = 0, family = "poisson", method = "als", verbose = FALSE))
	expect_error(ame_als_bootstrap(f0, R = 20, verbose = FALSE), class = "lame_als_bootstrap_replicates")
	f = suppressMessages(ame(Y, R = 0, family = "poisson", method = "als", bootstrap = 40, bootstrap_seed = 1, verbose = FALSE))
	b = f$bootstrap
	expect_gte(b$n_valid, 39L)
	# at 95% the ends are interior replicates, not the extremes
	B = b$coefs[, 1]
	expect_true(b$ci_lo[1] > min(B) && b$ci_hi[1] < max(B))
	# a level the replicates cannot support is refused, with the number it needs
	for (call in list(quote(confint(f, level = 0.99)), quote(confint(b, level = 0.99)), quote(tidy(f, conf.level = 0.99)), quote(tidy(b, conf.level = 0.99)))) {
		e = tryCatch(eval(call), error = function(e) e)
		expect_s3_class(e, "lame_als_bootstrap_replicates")
		expect_match(conditionMessage(e), "needs at least 199", fixed = TRUE)
	}
	expect_match(conditionMessage(tryCatch(tidy(f, conf.level = 0.99), error = function(e) e)), "conf.level", fixed = TRUE)
	expect_true(all(is.finite(confint(f, level = 0.9))))
	expect_s3_class(summary(b), "summary.boot_ame")
	# a bootstrap object of fewer valid replicates (saved before the rule) has no 95% summary
	b30 = b; b30$n_valid = 30L
	expect_error(summary(b30), class = "lame_als_bootstrap_replicates")
	expect_error(confint(b30), class = "lame_als_bootstrap_replicates")
	f30 = f; f30$bootstrap = b30
	expect_error(summary(f30), class = "lame_als_bootstrap_replicates")
})

test_that("two dropped replicates of forty are replaced, so the interval keeps the 39 it needs (B3)", {
	skip_on_cran()
	withr::local_options(lame.cores = 1L)
	d = r13b_panel(n = 12)
	f = suppressMessages(ame_als(d$Y[[1]], Xdyad = d$X[[1]], R = 0, verbose = FALSE))
	k = 0L
	real = lame:::.ae_boot_refit
	local_mocked_bindings(
		.ae_boot_refit = function(object, Y_b, X_b, max_iter, tol) {
			k <<- k + 1L
			if (k %in% c(4L, 17L)) return(list(fit = NULL, attempts = 3L, iterations = 4L * max_iter, start = NA_character_, error = NULL, last_fit = object))
			real(object, Y_b, X_b, max_iter, tol)
		},
		.package = "lame"
	)
	b = ame_als_bootstrap(f, R = 40, seed = 3, verbose = FALSE)
	expect_equal(c(b$n_valid, b$n_failed, b$n_total), c(39, 2, 41))
	expect_identical(which(nzchar(b$fail_reason)), c(4L, 17L))
	expect_true(all(is.finite(confint(b))))
})

test_that("a dynamic fast fit refuses the arguments it does not act on, before fitting (B4)", {
	skip_on_cran()
	set.seed(7); n = 12
	Y = lapply(1:4, function(t) { y = matrix(rpois(n * n, 2), n, n); diag(y) = NA; y }); names(Y) = paste0("t", 1:4)
	base = list(Y, R = 0, family = "poisson", method = "als", dynamic_ab = TRUE, verbose = FALSE)
	for (extra in list(list(bootstrap = 40), list(bootstrap = 5), list(bootstrap_type = "block"), list(bootstrap_block_length = 2), list(bootstrap_seed = 1))) {
		e = tryCatch(do.call(lame, c(base, extra)), error = function(e) e)
		expect_s3_class(e, "lame_als_unused_argument")
		expect_match(conditionMessage(e), names(extra), fixed = TRUE)
		expect_match(conditionMessage(e), "confint", fixed = TRUE)
	}
	e = tryCatch(do.call(lame, c(base, list(multistart = "cheap"))), error = function(e) e)
	expect_s3_class(e, "lame_als_unused_argument")
	expect_match(conditionMessage(e), "als_stability", fixed = TRUE)
	# bootstrap = 0 asks for nothing and fits
	expect_s3_class(suppressMessages(do.call(lame, c(base, list(bootstrap = 0)))), "lame_dynamic_als")
	# a block bootstrap of too few blocks on the static route: refused before fitting
	e = tryCatch(lame(Y, R = 0, family = "poisson", method = "als", bootstrap = 40, bootstrap_type = "block", verbose = FALSE), error = function(e) e)
	expect_s3_class(e, "lame_als_bootstrap_block_short")
})

test_that("a refusal names the class of what was passed, and dates in time_index get their cure (B5)", {
	skip_on_cran()
	d = r13b_panel(n = 8)
	dates = as.Date(c("2020-01-01", "2021-01-01", "2022-01-01"))
	for (m in c("mcmc", "als")) {
		e = tryCatch(lame(d$Y, R = 0, time_index = dates, method = m, nscan = 40, burn = 5, odens = 2, verbose = FALSE, plot = FALSE), error = function(e) e)
		expect_s3_class(e, "lame_bad_argument")
		expect_match(conditionMessage(e), "a Date vector of 3 values", fixed = TRUE)
		expect_match(conditionMessage(e), "seq_along(d)", fixed = TRUE)
		expect_match(conditionMessage(e), "difftime", fixed = TRUE)
	}
	e = tryCatch(lame(d$Y, R = 0, time_index = as.POSIXct(dates), verbose = FALSE, plot = FALSE), error = function(e) e)
	expect_match(conditionMessage(e), "a POSIXct vector of 3 values", fixed = TRUE)
	describe = lame:::.chk_describe
	expect_identical(describe(factor(c("a", "b", "a"))), "a factor of 3 values with 2 levels")
	expect_match(describe(as.difftime(c(1, 2), units = "days")), "a difftime vector of 2 values", fixed = TRUE)
	expect_identical(describe(data.frame(a = 1:2)), "a data frame with 2 rows")
	expect_identical(describe(c(1.5, 2)), "a double vector of length 2")
})

test_that("one reciprocity bound and sentence on both routes; a factor covariate is refused with its cure (B6)", {
	skip_on_cran()
	set.seed(1); n = 16; x = matrix(rnorm(n * n), n); a = rnorm(n)
	Y = outer(a, a, "+") + (x + t(x)) / 2; diag(Y) = NA
	flat = function(e) gsub("[[:space:]]+", " ", conditionMessage(e))
	es = tryCatch(ame(Y, R = 1, symmetric = FALSE, nscan = 40, burn = 5, odens = 2, verbose = FALSE, plot = FALSE, gof = FALSE, chains = 1), error = function(e) e)
	ef = tryCatch(ame(Y, R = 1, method = "als", verbose = FALSE), error = function(e) e)
	for (e in list(es, ef)) {
		expect_s3_class(e, "lame_improper_normal_reciprocity")
		expect_match(flat(e), "absorb at most 31 of their contrasts (15 for the actor effects, 0 for the coefficients, 16 for the latent factors)", fixed = TRUE)
	}
	# the routes differ only in their prior of rho, which the sentence names
	expect_match(flat(es), "flat prior of rho the posterior is improper once the pairs exceed that bound by 2", fixed = TRUE)
	expect_match(flat(ef), "(1 - rho^2)^1 the posterior is improper once the pairs exceed that bound by 4", fixed = TRUE)
	# a node covariate counts on the fast route as on the sampler
	w = cbind(w = rnorm(n))
	ef2 = tryCatch(ame(Y, Xrow = w, R = 1, method = "als", verbose = FALSE), error = function(e) e)
	es2 = tryCatch(ame(Y, Xrow = w, R = 1, nscan = 40, burn = 5, odens = 2, verbose = FALSE, plot = FALSE, gof = FALSE, chains = 1), error = function(e) e)
	for (e in list(es2, ef2)) expect_match(flat(e), "1 for the coefficients", fixed = TRUE)
	# a factor or text column in a covariate: the column and the cure, on every route and argument
	d = r13b_panel(n = 10)
	df = data.frame(grp = factor(rep(c("a", "b"), 5)), age = rnorm(10)); rownames(df) = d$ids
	calls = list(
		quote(ame(d$Y[[1]], Xrow = df, R = 0, verbose = FALSE, plot = FALSE, gof = FALSE)),
		quote(ame(d$Y[[1]], Xcol = df, R = 0, method = "als", verbose = FALSE)),
		quote(ame(d$Y[[1]], Xrow = df$grp, R = 0, verbose = FALSE, plot = FALSE, gof = FALSE)),
		quote(lame(d$Y, Xrow = list(t1 = df, t2 = df, t3 = df), R = 0, verbose = FALSE, plot = FALSE)),
		quote(lame(d$Y, Xrow = list(t1 = df, t2 = df, t3 = df), R = 0, method = "als", verbose = FALSE)),
		quote(lame(d$Y, Xcol = list(t1 = df, t2 = df, t3 = df), R = 0, method = "als", dynamic_ab = TRUE, verbose = FALSE)),
		quote(ame_als(d$Y[[1]], Xrow = df, R = 0, verbose = FALSE))
	)
	for (cl in calls) {
		e = tryCatch(eval(cl), error = function(e) e)
		expect_s3_class(e, "lame_covariate_type")
		expect_match(flat(e), "model.matrix", fixed = TRUE, info = paste(deparse(cl), collapse = ""))
		if (!grepl("df$grp", paste(deparse(cl), collapse = ""), fixed = TRUE)) expect_match(flat(e), "grp (factor)", fixed = TRUE)
	}
	e = tryCatch(ame(d$Y[[1]], Xdyad = list(k = matrix(as.character(round(d$X[[1]][, , 1])), 10, 10)), R = 0, verbose = FALSE, plot = FALSE, gof = FALSE), error = function(e) e)
	expect_s3_class(e, "lame_covariate_type")
	expect_match(flat(e), "0/1 slices", fixed = TRUE)
})
