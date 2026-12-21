skip_on_cran()

library(lame)

# round 7, lane F: fits and their methods

r7_quiet = function(expr) suppressWarnings(suppressMessages(expr))
r7_net = function(n = 8, nc = n, Tt = 1, seed = 1, named = FALSE, two_mode = FALSE) {
	set.seed(seed)
	one = function(t) {
		y = matrix(rnorm(n * nc), n, nc)
		if (!two_mode) diag(y) = NA
		if (named) dimnames(y) = list(sprintf("r%02d", n:1), if (two_mode) sprintf("c%02d", nc:1) else sprintf("r%02d", n:1))
		y
	}
	if (Tt == 1) one(1) else lapply(seq_len(Tt), one)
}

# R33 -------------------------------------------------------------------------------------------
# the suite runs one chain (setup-chains.R); these tests restore the package default of two

test_that("update() and lame_resume() take a default two-chain fit on an unnamed network", {
	withr::local_options(lame.chains = NULL)
	Y = r7_net()
	f = r7_quiet(ame(Y, nscan = 20, burn = 5, odens = 1, verbose = FALSE, gof = FALSE))
	expect_identical(f$chains, 2L)
	# the fingerprint is of the data as given: no default names
	expect_null(f$data_print$Y$dimnames)
	expect_s3_class(r7_quiet(update(f)), "ame")
	YL = r7_net(Tt = 3)
	g = r7_quiet(lame(YL, nscan = 20, burn = 5, odens = 1, verbose = FALSE, gof = FALSE))
	expect_s3_class(r7_quiet(update(g)), "lame")
	r = r7_quiet(lame_resume(g, nscan_more = 10))
	expect_s3_class(r, "lame")
	# the continuation keeps the fingerprint, so it is updated and continued again
	expect_identical(r$data_print, g$data_print)
	expect_s3_class(r7_quiet(lame_resume(r, nscan_more = 10)), "lame")
	expect_s3_class(r7_quiet(update(r)), "lame")
	B = r7_net(8, 6, two_mode = TRUE)
	h = r7_quiet(ame(B, mode = "bipartite", nscan = 20, burn = 5, odens = 1, verbose = FALSE, gof = FALSE))
	expect_s3_class(r7_quiet(update(h)), "ame")
})

test_that("one chain's checkpoint of a default fit on an unnamed network continues", {
	withr::local_options(lame.chains = NULL)
	ck = tempfile(fileext = ".rds")
	on.exit(unlink(Sys.glob(sub("[.]rds$", "*", ck))), add = TRUE)
	YL = r7_net(Tt = 3)
	f = r7_quiet(lame(YL, R = 1, nscan = 20, burn = 5, odens = 1, verbose = FALSE, gof = FALSE, checkpoint_path = ck))
	expect_s3_class(r7_quiet(lame_resume(sub("[.]rds$", "_chain1.rds", ck), nscan_more = 10)), "lame")
})

test_that("a saved data name the session no longer holds is named as missing", {
	env = new.env()
	env$Ygone = r7_net()
	f = r7_quiet(eval(quote(ame(Ygone, nscan = 20, burn = 5, odens = 1, chains = 1, verbose = FALSE, gof = FALSE)), env))
	# a fit that carries its arguments refits on them (R49); one saved by an earlier version did not carry them
	rm("Ygone", envir = env)
	expect_identical(r7_quiet(eval(quote(update(f)), env))$BETA, f$BETA)
	f$call_values = NULL
	e = tryCatch(eval(quote(update(f)), env), error = function(e) e)
	expect_s3_class(e, "lame_update_missing_object")
	expect_identical(e$objects, "Ygone")
	expect_match(conditionMessage(e), "refers to")
	# data that changed keep their own words
	env$Ygone = r7_net(seed = 2)
	expect_error(eval(quote(update(f)), env), class = "lame_update_data_changed")
})

test_that("lame_resume() continues a freeze_call fit on its snapshot, as update() refits on it", {
	env = new.env()
	env$Yf = r7_net(Tt = 3)
	f = r7_quiet(eval(quote(lame(Yf, freeze_call = TRUE, nscan = 20, burn = 5, odens = 1, chains = 1, verbose = FALSE, gof = FALSE)), env))
	rm("Yf", envir = env)
	r = r7_quiet(lame_resume(f, nscan_more = 10, .envir = env))
	expect_s3_class(r, "lame")
	expect_identical(dim(r$Y), dim(f$Y))
	expect_s3_class(r7_quiet(eval(quote(update(f)), env)), "lame")
})

# R35 -------------------------------------------------------------------------------------------

test_that("update() of a fast fit reproduces it exactly, and evaluate = FALSE returns the call", {
	Y = r7_net(Tt = 3)
	f = r7_quiet(lame_als(Y, R = 2, verbose = FALSE))
	expect_identical(coef(f), coef(r7_quiet(update(f))))
	cl = update(f, evaluate = FALSE)
	expect_true(is.call(cl))
	expect_identical(coef(f), coef(r7_quiet(eval(cl))))
	g = r7_quiet(ame_als(r7_net(), R = 1, multistart = "cheap", seed = NULL, verbose = FALSE))
	expect_identical(coef(g), coef(r7_quiet(update(g))))
})

test_that("a bootstrap without its own seed follows the fit's seed and records it", {
	Y = r7_net()
	f = r7_quiet(ame_als(Y, R = 1, bootstrap = 40, seed = 5, verbose = FALSE))
	expect_identical(f$meta$bootstrap_seed, 5)
	f2 = r7_quiet(ame_als(Y, R = 1, bootstrap = 40, seed = 5, verbose = FALSE))
	expect_identical(vcov(f), vcov(f2))
	expect_identical(vcov(f), vcov(r7_quiet(update(f))))
	h = r7_quiet(ame_als(Y, R = 1, bootstrap = 40, seed = NULL, verbose = FALSE))
	expect_true(is.numeric(h$call$seed))
	expect_identical(h$meta$bootstrap_seed, h$call$seed)
	expect_identical(vcov(h), vcov(r7_quiet(update(h))))
})

test_that("lame_parallel() and ame_parallel() with seed = NULL record the seed they draw", {
	Y = r7_net(Tt = 3)
	p = r7_quiet(lame_parallel(Y, n_chains = 2, cores = 1, R = 1, burn = 5, nscan = 20, odens = 1, verbose = FALSE, seed = NULL))
	expect_true(is.numeric(p$call$seed))
	expect_identical(coef(p), coef(r7_quiet(update(p))))
	a = r7_quiet(ame_parallel(r7_net(), n_chains = 2, cores = 1, R = 1, burn = 5, nscan = 20, odens = 1, verbose = FALSE, seed = NULL))
	expect_true(is.numeric(a$call$seed))
	expect_identical(coef(a), coef(r7_quiet(update(a))))
})

# R34 -------------------------------------------------------------------------------------------

r7_panel = function(family = "binary", Tt = 4, empty = 1, bip = FALSE, seed = 5) {
	set.seed(seed); nr = 10; nc = if (bip) 8 else 10
	Y = lapply(seq_len(Tt), function(t) {
		eta = matrix(rnorm(nr * nc), nr, nc)
		m = switch(family, normal = eta, binary = 1 * (eta > .3), poisson = matrix(rpois(nr * nc, exp(.3 * eta)), nr, nc))
		if (!bip) diag(m) = NA
		if (t %in% empty) m[] = NA
		m
	})
	setNames(Y, paste0("t", seq_len(Tt)))
}

test_that("a binary panel whose first period has no observed cell fits on the sampler", {
	for (bip in c(FALSE, TRUE)) {
		Y = r7_panel(empty = 1, bip = bip)
		f = r7_quiet(lame(Y, family = "binary", mode = if (bip) "bipartite" else "unipartite", R = 1, burn = 5, nscan = 20,
			odens = 1, verbose = FALSE, gof = FALSE))
		expect_s3_class(f, "lame")
		expect_true(all(is.finite(f$BETA)))
		expect_true(all(is.finite(r7_quiet(gof(f, nsim = 5, verbose = FALSE)))))
	}
})

test_that("the event rate of a sparse panel counts only the periods with an observed cell", {
	Y = r7_panel(empty = c(1, 2, 4), Tt = 4)
	f = r7_quiet(lame(Y, family = "binary", R = 1, burn = 5, nscan = 20, odens = 1, verbose = FALSE, gof = FALSE))
	expect_true(is.finite(coef(f)[["intercept"]]))
	obs = Y[[3]]
	expect_equal(f$events_per_actor_period, sum(obs > 0, na.rm = TRUE) / nrow(obs))
})

test_that("the fast route fits a panel with several periods without an observed cell", {
	for (bip in c(FALSE, TRUE)) {
		Y = r7_panel("normal", empty = c(1, 3), bip = bip)
		expect_message(f <- lame_als(Y, mode = if (bip) "bipartite" else "unipartite", R = 1, verbose = FALSE),
			"Time slices .*t1.* and .*t3.* have no observed entries", class = "lame_als_empty_period")
		expect_s3_class(f, "lame_als")
		g = r7_quiet(lame(Y, mode = if (bip) "bipartite" else "unipartite", R = 0, method = "als", verbose = FALSE))
		expect_s3_class(g, "lame_als")
		expect_true(all(is.finite(r7_quiet(gof(f, nsim = 5, verbose = FALSE)))))
	}
})

# R36 -------------------------------------------------------------------------------------------

test_that("a coefficient summary() withholds is NA in vcov() and tidy(), its draws kept", {
	set.seed(4); n = 20; nm = sprintf("a%02d", 1:n)
	YL = lapply(1:4, function(t) {m = matrix(rbinom(n * n, 1, .02), n, n, dimnames = list(nm, nm)); diag(m) = NA; m})
	f = r7_quiet(lame(YL, family = "binary", nscan = 60, burn = 10, odens = 1, verbose = FALSE, gof = FALSE))
	expect_true(is.na(summary(f)$coefficients["intercept", 1]))
	v = vcov(f)
	expect_true(all(is.na(v["intercept", ])) && all(is.na(v[, "intercept"])))
	expect_true(all(is.na(tidy(f)$estimate[tidy(f)$term == "intercept"])))
	expect_true(all(is.finite(f$BETA[, "intercept"])))
	X = lapply(1:4, function(t) array(rnorm(n * n), c(n, n, 1), dimnames = list(nm, nm, "x")))
	g = r7_quiet(lame(YL, Xdyad = X, family = "binary", nscan = 60, burn = 10, odens = 1, verbose = FALSE, gof = FALSE))
	expect_true(is.finite(vcov(g)["x_dyad", "x_dyad"]))
	expect_true(all(is.na(vcov(g)["intercept", ])))
})

# R37 -------------------------------------------------------------------------------------------

test_that("autoplot() of a default ordinal fit draws the panels the fit has", {
	pdf(NULL); on.exit(dev.off(), add = TRUE)
	set.seed(9); n = 10
	Y = matrix(sample(1:4, n * n, TRUE), n, n); diag(Y) = NA
	f = r7_quiet(ame(Y, family = "ordinal", burn = 5, nscan = 20, odens = 1, verbose = FALSE))
	expect_s3_class(r7_quiet(ggplot2::autoplot(f)), "ggplot")
	expect_error(ggplot2::autoplot(f, which = "beta"), "no regression coefficients")
	g = r7_quiet(ame(Y, family = "ordinal", rvar = FALSE, cvar = FALSE, R = 1, burn = 5, nscan = 20, odens = 1, verbose = FALSE))
	expect_no_error(r7_quiet(print(ggplot2::autoplot(g))))
})

# R38 -------------------------------------------------------------------------------------------

test_that("plot() on the package's result objects draws, confint() and update() work on lame_multi", {
	pdf(NULL); on.exit(dev.off(), add = TRUE)
	set.seed(7); n = 10; nm = letters[1:n]
	Yn = lapply(1:3, function(t) {m = matrix(rnorm(n * n), n, n, dimnames = list(nm, nm)); diag(m) = NA; m})
	X = lapply(1:3, function(t) array(rnorm(n * n), c(n, n, 1), dimnames = list(nm, nm, "d")))
	bt = r7_quiet(ame_als_bootstrap(ame_als(Yn[[1]], R = 1, verbose = FALSE), R = 40, seed = 1, verbose = FALSE))
	expect_s3_class(r7_quiet(plot(bt)), "ggplot")
	lm_ = r7_quiet(lame_multi(list(Yn, Yn), Xdyad_list = list(X, X), R = 1, burn = 5, nscan = 30, odens = 1, verbose = FALSE))
	ci = confint(lm_)
	expect_identical(rownames(ci), c("intercept", "d_dyad"))
	expect_true(all(ci[, 1] < ci[, 2]))
	expect_equal(nrow(confint(lm_, parm = "d_dyad")), 1L)
	expect_error(confint(lm_, parm = "nope"), class = "lame_confint_parm")
	expect_s3_class(r7_quiet(plot(lm_)), "ggplot")
	u = r7_quiet(update(lm_, nscan = 10))
	expect_s3_class(u, "lame_multi")
	expect_identical(dim(u$BETA_joint)[1], 10L)
	expect_true(is.call(update(lm_, nscan = 10, evaluate = FALSE)))
	old = lm_; old$call = NULL
	expect_error(update(old), class = "lame_no_method")
	g = r7_quiet(lame(Yn[1:2], R = 1, burn = 5, nscan = 30, odens = 1, verbose = FALSE))
	lf = r7_quiet(lfo(g, periods = 2, refit = FALSE))
	expect_s3_class(r7_quiet(plot(lf)), "ggplot")
})
