# What a fit prints while it runs must neither stop it nor change it. A verbose run without burn-in used to
# update a progress bar that was never opened, which stopped every verbose run of one chain that lasted more
# than one reporting block: ame(burn = 0), and lame_resume() of any verbose fit of one chain.
# The sampler reports after every block of .ame_core_block_seconds; set to 0 it reports after every sweep, so
# the reporting code runs whatever the speed of the machine.

vp_quiet = function(expr) suppressWarnings(suppressMessages(expr))
vp_data = function(n = 8, periods = 3, seed = 1) {
	set.seed(seed)
	nm = paste0("a", seq_len(n))
	X = setNames(lapply(seq_len(periods), function(t) matrix(rnorm(n * n), n, n, dimnames = list(nm, nm))), paste0("t", seq_len(periods)))
	Z = lapply(X, function(x) {
		m = 0.5 * x + matrix(rnorm(n * n), n, n, dimnames = list(nm, nm))
		diag(m) = NA
		m
	})
	list(
		X = X,
		normal = Z,
		binary = lapply(Z, function(m) 1 * (m > 0)),
		poisson = lapply(Z, function(m) round(exp(m / 2))),
		ordinal = lapply(Z, function(m) {
			k = m
			k[] = findInterval(m, c(-0.5, 0.5))
			diag(k) = NA
			k
		})
	)
}
vp_fields = c("BETA", "VC", "APM", "BPM", "U", "V", "YPM", "EZ")
vp_same = function(loud, quiet, what) {
	for (f in vp_fields) expect_identical(loud[[f]], quiet[[f]], info = paste(what, f))
}
vp_every_sweep = function(env = parent.frame()) {
	local_mocked_bindings(.ame_core_block_seconds = 0, .package = "lame", .env = env)
}

test_that("the progress reporter opens the bar it updates, with and without burn-in", {
	for (burn in c(0, 20)) {
		e = new.env()
		if (burn > 0) cli::cli_progress_bar("Burn-in", total = burn, clear = TRUE, .envir = e)
		report = .ame_core_progress(e, burn, 100, TRUE)
		for (s in c(5, 20, 21, 60, 120)) expect_true(vp_quiet(report(s)), info = paste("burn", burn, "sweep", s))
		expect_no_error(cli::cli_progress_done(.envir = e))
	}
	expect_null(.ame_core_progress(new.env(), 0, 100, FALSE))
})

test_that("ame() with verbose = TRUE runs and gives the fit of verbose = FALSE, with and without burn-in", {
	vp_every_sweep()
	d = vp_data()
	run = function(family, verbose, burn, ...) vp_quiet(ame(
		d[[family]][[1]], Xdyad = d$X[[1]], R = 1, family = family, burn = burn, nscan = 60, odens = 2, seed = 3,
		verbose = verbose, gof = FALSE, plot = FALSE, chains = 1, ...
	))
	for (family in c("normal", "binary", "poisson", "ordinal")) for (burn in c(0, 10)) {
		loud = run(family, TRUE, burn)
		expect_s3_class(loud, "ame")
		vp_same(loud, run(family, FALSE, burn), paste("ame", family, "burn", burn))
	}
	Ys = (d$normal[[1]] + t(d$normal[[1]])) / 2
	sym = function(verbose) vp_quiet(ame(Ys, R = 1, symmetric = TRUE, burn = 0, nscan = 60, odens = 2, seed = 3, verbose = verbose, gof = FALSE,
		plot = FALSE, chains = 1))
	vp_same(sym(TRUE), sym(FALSE), "ame symmetric")
	# a rectangular network
	Yb = d$binary[[1]][1:5, ]
	dimnames(Yb) = list(paste0("r", 1:5), paste0("c", 1:8))
	bip = function(verbose) vp_quiet(ame(Yb, R_row = 1, R_col = 1, family = "binary", mode = "bipartite", burn = 0, nscan = 60, odens = 2,
		seed = 3, verbose = verbose, gof = FALSE, plot = FALSE, chains = 1))
	vp_same(bip(TRUE), bip(FALSE), "ame bipartite")
})

test_that("lame() with verbose = TRUE runs and gives the fit of verbose = FALSE, with and without burn-in", {
	vp_every_sweep()
	d = vp_data()
	run = function(family, verbose, burn, ...) vp_quiet(lame(
		d[[family]], Xdyad = d$X, R = 1, family = family, burn = burn, nscan = 60, odens = 2, seed = 3,
		verbose = verbose, gof = FALSE, chains = 1, ...
	))
	for (family in c("normal", "binary", "poisson", "ordinal")) for (burn in c(0, 10)) {
		loud = run(family, TRUE, burn)
		expect_s3_class(loud, "lame")
		vp_same(loud, run(family, FALSE, burn), paste("lame", family, "burn", burn))
	}
	for (dyn in list(list(dynamic_uv = TRUE), list(dynamic_ab = TRUE), list(dynamic_beta = TRUE))) {
		loud = do.call(run, c(list("binary", TRUE, 0), dyn))
		vp_same(loud, do.call(run, c(list("binary", FALSE, 0), dyn)), paste("lame", names(dyn)))
	}
})

test_that("a verbose fit of one chain is continued by lame_resume()", {
	vp_every_sweep()
	d = vp_data()
	for (fn in c("ame", "lame")) {
		fit = function(verbose) vp_quiet(if (fn == "ame") {
			ame(d$normal[[1]], Xdyad = d$X[[1]], R = 1, burn = 10, nscan = 60, odens = 2, seed = 3, verbose = verbose, gof = FALSE, plot = FALSE, chains = 1)
		} else {
			lame(d$normal, Xdyad = d$X, R = 1, burn = 10, nscan = 60, odens = 2, seed = 3, verbose = verbose, gof = FALSE, chains = 1)
		})
		loud = fit(TRUE); quiet = fit(FALSE)
		more = vp_quiet(lame_resume(loud, nscan_more = 40))
		expect_equal(nrow(more$BETA), 20L, info = fn)
		vp_same(more, vp_quiet(lame_resume(quiet, nscan_more = 40)), paste("resume", fn))
	}
})

test_that("a verbose run under a time limit with a checkpoint, and a verbose fit of two chains, run", {
	vp_every_sweep()
	d = vp_data()
	dir = withr::local_tempdir()
	watched = function(verbose, tag) vp_quiet(lame(d$binary, Xdyad = d$X, R = 1, family = "binary", burn = 0, nscan = 60, odens = 2, seed = 3,
		verbose = verbose, gof = FALSE, chains = 1, max_seconds = 1e6, checkpoint_path = file.path(dir, paste0(tag, ".rds")), checkpoint_every = 20))
	vp_same(watched(TRUE, "loud"), watched(FALSE, "quiet"), "watched")
	two = function(verbose) vp_quiet(lame(d$normal, Xdyad = d$X, R = 1, burn = 0, nscan = 60, odens = 2, seed = 3, verbose = verbose, gof = FALSE, chains = 2))
	loud = two(TRUE)
	expect_identical(loud$chains, 2L)
	vp_same(loud, two(FALSE), "two chains")
})

test_that("the fast routes, their bootstrap and gof() with verbose = TRUE give what they give without", {
	d = vp_data(n = 10)
	fast = function(verbose) vp_quiet(ame_als(d$binary[[1]], Xdyad = d$X[[1]], R = 1, family = "binary", verbose = verbose))
	expect_identical(coef(fast(TRUE)), coef(fast(FALSE)))
	panel = function(verbose) vp_quiet(lame_als(d$normal, Xdyad = d$X, R = 1, family = "normal", verbose = verbose))
	expect_identical(coef(panel(TRUE)), coef(panel(FALSE)))
	boot = function(verbose) vp_quiet(ame_als_bootstrap(fast(FALSE), R = 40, seed = 1, verbose = verbose))
	refit = function(verbose) vp_quiet(ame_als_refit(fast(FALSE), verbose = verbose))
	expect_identical(coef(refit(TRUE)), coef(refit(FALSE)))
	expect_identical(coef(boot(TRUE)), coef(boot(FALSE)))
	f = vp_quiet(ame(d$normal[[1]], Xdyad = d$X[[1]], R = 1, burn = 10, nscan = 60, odens = 2, seed = 3, verbose = FALSE, gof = FALSE, plot = FALSE, chains = 1))
	g = function(verbose) {
		set.seed(2)
		vp_quiet(gof(f, nsim = 10, verbose = verbose))
	}
	expect_equal(unclass(g(TRUE)), unclass(g(FALSE)))
})

test_that("lame_multi() and update() of a verbose fit run without burn-in", {
	vp_every_sweep()
	d = vp_data()
	multi = function(verbose) vp_quiet(lame_multi(list(p1 = d$normal, p2 = d$normal), R = 1, burn = 0, nscan = 60, odens = 2, seed = 3,
		verbose = verbose, gof = FALSE, chains = 1))
	loud = multi(TRUE); quiet = multi(FALSE)
	for (k in names(quiet$fits %||% quiet)) vp_same((loud$fits %||% loud)[[k]], (quiet$fits %||% quiet)[[k]], paste("lame_multi", k))
	f = vp_quiet(ame(d$normal[[1]], Xdyad = d$X[[1]], R = 1, burn = 0, nscan = 60, odens = 2, seed = 3, verbose = TRUE, gof = FALSE, plot = FALSE, chains = 1))
	u = vp_quiet(update(f, seed = 4))
	expect_s3_class(u, "ame")
	expect_equal(nrow(u$BETA), 30L)
})
