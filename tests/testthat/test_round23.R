# round 23: the warning of failed custom statistics after an extension, a checkpoint continued beside
# the chunks of its run, lame_multi() panels paired with their covariates by name, update() of a
# refit and of a bootstrap, saved arguments read from the fit, methods for every kind of fit, and
# node covariates of a panel as an array

r23_net = function(n = 10, seed = 5) {
	set.seed(seed)
	y = matrix(rnorm(n * n), n, n, dimnames = list(paste0("n", seq_len(n)), paste0("n", seq_len(n))))
	diag(y) = NA
	y
}
r23_panel = function(shift = 0, n = 10) lapply(c(t1 = 1, t2 = 2, t3 = 3), function(t) r23_net(n, seed = t) + shift)
r23_x = function(seed, n = 10, names = "d") {
	set.seed(seed)
	lapply(c(t1 = 1, t2 = 2, t3 = 3), function(t) array(rnorm(n * n * length(names)), c(n, n, length(names)),
		dimnames = list(paste0("n", seq_len(n)), paste0("n", seq_len(n)), names)))
}
r23_conditions = function(expr) {
	w = list()
	v = withCallingHandlers(expr, warning = function(c) { w[[length(w) + 1L]] <<- c; invokeRestart("muffleWarning") })
	list(value = v, warnings = w)
}
r23_quiet = function(expr) suppressWarnings(suppressMessages(expr))

test_that("a fit returned after an extension warns once, with its own count of failed statistics", {
	skip_on_cran()
	y = r23_net()
	s0 = sum(y, na.rm = TRUE)
	stat = function(Y) {
		s = sum(Y, na.rm = TRUE)
		if (s != s0 && as.integer(abs(s) * 10) %% 2 == 0) stop("boom")
		c(mys = s)
	}
	calls = 0L
	moving = function(fit, ...) {
		calls <<- calls + 1L
		if (calls <= 1L) data.frame(parameter = "intercept", mean_first = 0, mean_last = 1, z = 9, shift = 3,
			text = "intercept (0 to 1)", stringsAsFactors = FALSE) else data.frame(parameter = character(0), text = character(0))
	}
	res = r23_conditions(suppressMessages(testthat::with_mocked_bindings(
		ame(y, R = 1, nscan = 60, burn = 10, odens = 2, chains = 1, custom_gof = stat, verbose = FALSE, plot = FALSE),
		.lame_chain_moving = moving, .package = "lame"
	)))
	fit = res$value
	expect_identical(as.integer(fit$auto_extend$extensions), 1L)
	failed = Filter(function(w) inherits(w, "lame_custom_gof_failed"), res$warnings)
	expect_length(failed, 1L)
	expect_identical(as.integer(failed[[1]]$count), sum(is.na(fit$GOF[, "mys"])))
	expect_null(attr(fit, "lame_custom_gof_failed"))
})

test_that("a checkpoint is continued beside the likelihood chunks of the run that wrote it", {
	skip_on_cran()
	d = tempfile("r23_ck_"); dir.create(d)
	on.exit(unlink(d, recursive = TRUE), add = TRUE)
	ck = file.path(d, "ck.rds")
	fit = r23_quiet(lame(r23_panel(), R = 0, nscan = 40, burn = 10, odens = 2, chains = 1, seed = 1, save_log_lik = "chunked",
		log_lik_path = file.path(d, "ll"), checkpoint_path = ck, checkpoint_every = 20, verbose = FALSE, plot = FALSE))
	before = read_log_lik(fit)
	more = r23_quiet(lame_resume(ck, nscan_more = 20))
	expect_identical(read_log_lik(fit), before)
	expect_true(dir.exists(file.path(d, "ll_resume1")))
	expect_identical(nrow(read_log_lik(more)), dim(more$BETA)[1])
	# a second continuation takes the next directory, and a path given anew is used as given
	again = r23_quiet(lame_resume(ck, nscan_more = 20))
	expect_true(dir.exists(file.path(d, "ll_resume2")))
	given = r23_quiet(lame_resume(ck, nscan_more = 20, log_lik_path = file.path(d, "mine")))
	expect_true(dir.exists(file.path(d, "mine")))
	expect_identical(read_log_lik(fit), before)
	expect_identical(nrow(read_log_lik(again)), nrow(read_log_lik(given)))
})

test_that("one panel of lame_multi() that stored no draws has no shared coefficients", {
	skip_on_cran()
	panels = list(big = r23_panel())
	res = r23_conditions(suppressMessages(lame_multi(panels, R = 0, nscan = 60, burn = 10, odens = 2, chains = 1, verbose = FALSE, plot = FALSE,
		seed = 3, max_seconds = 1e-6)))
	none = res$value
	expect_true(any(vapply(res$warnings, inherits, logical(1), "lame_multi_not_pooled")))
	expect_identical(none$pooled, c(big = FALSE))
	expect_true(all(is.na(none$beta_shared)) && is.na(none$var_shrinkage) && all(is.na(none$beta_deviations$big)))
	out = paste(capture.output(print(none)), collapse = " ")
	expect_match(out, "No panel stored two draws")
	expect_false(grepl("NaN", out, fixed = TRUE))
	expect_error(coef(none), class = "lame_multi_not_pooled")
	one = suppressMessages(lame_multi(panels, R = 0, nscan = 60, burn = 10, odens = 2, chains = 1, verbose = FALSE, plot = FALSE, seed = 3))
	expect_identical(one$pooled, c(big = TRUE))
	expect_identical(one$var_shrinkage, 1)
})

test_that("lame_multi() pairs panels and covariates by name where both carry the same names", {
	skip_on_cran()
	panels = list(p1 = r23_panel(), p2 = r23_panel(2), p3 = r23_panel(-1))
	xs = list(p1 = r23_x(11), p2 = r23_x(12), p3 = r23_x(13))
	multi = function(Y_list, Xdyad_list) suppressMessages(lame_multi(Y_list, Xdyad_list, R = 0, nscan = 60, burn = 10, odens = 2, chains = 1,
		verbose = FALSE, plot = FALSE, seed = 3))
	slope = function(m) vapply(m$fits, function(f) mean(f$BETA[, "d_dyad"]), 0)
	ref = multi(panels, xs)
	expect_identical(names(ref$pooled), names(panels))
	# covariates in another order: each panel still takes those of its name
	expect_equal(slope(multi(panels, xs[c(2, 3, 1)])), slope(ref))
	expect_equal(slope(multi(panels[c(3, 1, 2)], xs))[names(panels)], slope(ref))
	# no name in common, or no names on one side: by position
	expect_equal(unname(slope(multi(panels, unname(xs)))), unname(slope(ref)))
	expect_equal(unname(slope(multi(panels, stats::setNames(xs, c("a", "b", "c"))))), unname(slope(ref)))
	expect_equal(unname(slope(multi(unname(panels), xs))), unname(slope(ref)))
	# names that agree in part, and repeated panel names, are refused before any fit
	expect_error(multi(panels, stats::setNames(xs, c("p1", "p2", "q"))), class = "lame_multi_panel_names")
	expect_error(multi(stats::setNames(panels, c("x", "x", "z")), NULL), class = "lame_multi_panel_names")
	expect_error(multi(stats::setNames(panels, c("x", "x", "z")), NULL), class = "lame_bad_argument")
})

test_that("update() of a refit fits the call of the fit on the refit's data", {
	skip_on_cran()
	y = r23_net(12, 1); y2 = r23_net(12, 2)
	x = array(rnorm(12 * 12 * 2), c(12, 12, 2), dimnames = list(rownames(y), colnames(y), c("x1", "x2")))
	x_new = x + 0.1
	same = function(a, b, tolerance = 1e-6) expect_equal(coef(a)[names(coef(b))], coef(b), tolerance = tolerance)
	# one network, with and without covariates, the new data in each form a refit takes
	fit = ame_als(y, R = 1, verbose = FALSE)
	for (y_new in list(y2, list(y2), array(y2, c(dim(y2), 1L), dimnames = c(dimnames(y2), list(NULL))))) {
		up = update(ame_als_refit(fit, Y_new = y_new))
		same(up, ame_als(y2, R = 1, verbose = FALSE))
		expect_identical(up$call, fit$call)
	}
	fit_x = ame_als(y, Xdyad = x, R = 1, verbose = FALSE)
	fresh = ame_als(y2, Xdyad = x_new, R = 1, verbose = FALSE)
	# the covariates under the names the fit was given, the names it reports, and in another order
	reported = x_new; dimnames(reported)[[3]] = paste0(dimnames(x)[[3]], "_dyad")
	for (x_form in list(x_new, list(x_new), x_new[, , 2:1], reported)) {
		refit = ame_als_refit(fit_x, Y_new = y2, X_new = x_form)
		# the refit starts from the estimates of the fit, the update from the default starting values
		same(refit, fresh, tolerance = 1e-2)
		same(update(refit), fresh)
		expect_setequal(names(coef(update(refit))), names(coef(fresh)))
	}
	expect_error(ame_als_refit(fit_x, X_new = array(x_new, dim(x_new), dimnames = list(rownames(y), colnames(y), c("x1", "other")))),
		class = "lame_refit_form")
	# a panel, and update() with a further change
	panel = r23_panel(); panel2 = r23_panel(1)
	fit_p = lame(panel, R = 1, method = "als", verbose = FALSE)
	refit_p = ame_als_refit(fit_p, Y_new = panel2)
	same(update(refit_p), lame(panel2, R = 1, method = "als", verbose = FALSE))
	expect_identical(r23_quiet(update(refit_p, R = 2))$call$R, 2)
	# two-mode, as given and transposed
	set.seed(4)
	b = matrix(rnorm(8 * 12), 8, 12, dimnames = list(paste0("r", 1:8), paste0("c", 1:12)))
	b2 = b + matrix(rnorm(8 * 12, sd = 0.3), 8, 12)
	for (yy in list(list(b, b2), list(t(b), t(b2)))) {
		fit_b = ame_als(yy[[1]], R = 1, mode = "bipartite", verbose = FALSE)
		same(update(ame_als_refit(fit_b, Y_new = yy[[2]])), ame_als(yy[[2]], R = 1, mode = "bipartite", verbose = FALSE))
	}
})

test_that("update() of a bootstrap reruns it on its own fit only", {
	skip_on_cran()
	fa = ame_als(r23_net(12, 1), R = 1, verbose = FALSE)
	boot = ame_als_bootstrap(fa, R = 40, seed = 1, verbose = FALSE)
	more = update(boot, R = 45)
	expect_identical(as.numeric(more$n_total), 45)
	expect_identical(more$call$R, 45)
	expect_equal(update(more, R = 40, seed = 1)$coefs, boot$coefs)
	# an argument given as NULL returns to its default
	expect_null(update(boot, seed = 2, evaluate = FALSE)$block_length)
	expect_null(update(update(boot, block_length = 1, evaluate = TRUE), block_length = NULL, evaluate = FALSE)$block_length)
	# the name now holds another fit
	fa = ame_als(r23_net(12, 2), R = 1, verbose = FALSE)
	expect_error(update(boot, R = 45), class = "lame_update_bootstrap")
	expect_error(update(boot, R = 45), "another fit")
})

test_that("an argument of update() given as NULL returns to its default, and an unknown one is refused", {
	skip_on_cran()
	y = r23_net()
	fit = ame(y, R = 0, nscan = 40, burn = 10, odens = 2, chains = 1, seed = 5, verbose = FALSE, plot = FALSE)
	# absent from the call, and present in it
	expect_identical(update(fit, gof = NULL, evaluate = FALSE), fit$call)
	expect_null(update(fit, odens = NULL, evaluate = FALSE)$odens)
	expect_equal(update(fit, Xdyad = NULL)$BETA, fit$BETA)
	# seed = NULL is a value of its own: a seed is drawn and recorded
	drawn = update(fit, seed = NULL)
	expect_true(is.numeric(drawn$call$seed) && !identical(drawn$call$seed, fit$call$seed))
	fast = ame_als(y, R = 1, verbose = FALSE)
	expect_null(update(fast, R = NULL, evaluate = FALSE)$R)
	expect_equal(coef(update(fast, max_iter = NULL)), coef(fast))
	expect_identical(update(update(fast, R = 0), R = 1)$call, fast$call)
	expect_error(update(fast, nscan = 40), class = "lame_unused_argument")
	expect_error(update(fast, max_it = 40), class = "lame_unused_argument")
	panels = list(p1 = r23_panel(), p2 = r23_panel(2))
	multi = suppressMessages(lame_multi(panels, R = 0, nscan = 40, burn = 10, odens = 2, chains = 1, verbose = FALSE, plot = FALSE, seed = 3,
		max_seconds = 600))
	lifted = suppressMessages(update(multi, max_seconds = NULL))
	expect_null(lifted$call$max_seconds)
	expect_equal(lifted$beta_shared, multi$beta_shared)
})

test_that("update() and lame_resume() run lame's own functions and read from the fit what the session does not hold", {
	skip_on_cran()
	y = r23_net()
	fit = ame(y, R = 0, nscan = 40, burn = 10, odens = 2, chains = 1, seed = 5, verbose = FALSE, plot = FALSE)
	# another function under the name of the fitting function, as an attached package would give
	local({
		ame = function(...) stop("not lame's ame()")
		lame = function(...) stop("not lame's lame()")
		expect_equal(update(fit, seed = 5)$BETA, fit$BETA)
		expect_identical(update(fit, seed = 5)$call[[1]], quote(ame))
	})
	# a saved argument whose name only base R or a package holds: the value the fit carries
	d = tempfile("r23_D_"); dir.create(d)
	on.exit(unlink(d, recursive = TRUE), add = TRUE)
	make = function() {
		D = file.path(d, "ll")
		r23_quiet(lame(r23_panel(), R = 0, nscan = 40, burn = 10, odens = 2, chains = 1, seed = 1, save_log_lik = "chunked", log_lik_path = D,
			verbose = FALSE, plot = FALSE))
	}
	kept = make()
	expect_identical(kept$call$log_lik_path, quote(D))
	expect_true(is.function(get("D")))
	expect_equal(r23_quiet(update(kept))$BETA, kept$BETA)
	expect_s3_class(r23_quiet(lame_resume(kept, nscan_more = 20)), "lame")
	expect_true(lame:::.lame_names_held(quote(y), environment()))
	expect_false(lame:::.lame_names_held(quote(D), environment()))
	expect_false(lame:::.lame_names_held(quote(r23_none_such), environment()))
	# a function made inside a function is stored with the objects its code names, not with the whole frame
	in_frame = function(kind = "plain") {
		big = rnorm(2e5); shift = 2; helper = function(v) mean(v, na.rm = TRUE) + shift
		stat = switch(kind,
			plain = function(Y) c(m = helper(Y)),
			lookup = function(Y) c(m = mean(Y, na.rm = TRUE) + get("shift")),
			big = function(Y) c(m = mean(Y, na.rm = TRUE) + 0 * big[1]))
		ame(y, R = 0, nscan = 40, burn = 10, odens = 2, chains = 1, seed = 5, verbose = FALSE, plot = FALSE, custom_gof = stat)
	}
	framed = in_frame()
	expect_true(is.function(framed$call_values$custom_gof))
	expect_lt(length(serialize(framed, NULL)), 1e6)
	# the function and the helper it calls were made in one frame and share the light one: `big` is not in it
	expect_setequal(ls(environment(framed$call_values$custom_gof)), c("helper", "shift"))
	# update() and lame_resume() run it outside the function, with the statistic of the fit
	u = r23_quiet(update(framed))
	expect_identical(colnames(u$GOF), colnames(framed$GOF))
	expect_true("m" %in% colnames(u$GOF))
	expect_equal(u$GOF, framed$GOF)
	expect_true("m" %in% colnames(r23_quiet(lame_resume(framed, nscan_more = 20))$GOF))
	# the refit of a fit whose seed was an expression of the function keeps the seed's value, and is updated again
	seeded = function() { vals = list(seed = 11); ame(y, R = 0, nscan = 40, burn = 10, odens = 2, chains = 1, seed = vals[["seed"]], verbose = FALSE, plot = FALSE) }
	s0 = seeded(); s1 = r23_quiet(update(s0)); s2 = r23_quiet(update(s1))
	expect_identical(s1$call_values$seed, 11)
	expect_equal(s1$BETA, s0$BETA); expect_equal(s2$BETA, s0$BETA)
	expect_true(is.numeric(r23_quiet(update(s0, seed = NULL))$call_values$seed))
	# a function that looks a name up while it runs is stored as it is, and runs
	looked = in_frame("lookup")
	expect_true("big" %in% ls(environment(looked$call_values$custom_gof)))
	expect_equal(r23_quiet(update(looked))$GOF, looked$GOF)
	# what the code names is kept, also when it is large
	expect_gt(length(serialize(in_frame("big"), NULL)), 1e6)
	# functions of the workspace, of a package and primitives are stored untouched; a list is read through
	stat = function(Y) c(m = mean(Y, na.rm = TRUE))
	expect_identical(lame:::.lame_light_function(mean), mean)
	expect_identical(lame:::.lame_light_function(sum), sum)
	expect_identical(lame:::.lame_light_function(list(a = 1, b = "x")), list(a = 1, b = "x"))
	fac = function() { k = 3; again = function(n) if (n <= 0) k else again(n - 1); list(a = again, b = mean) }
	l = lame:::.lame_light_function(fac())
	expect_identical(names(l), c("a", "b"))
	expect_identical(l$a(4), 3)
	expect_setequal(ls(environment(l$a)), c("again", "k"))
	expect_identical(lame:::.lame_code_names(quote(f(x[1, ], "nm"))), c("f", "[", "x", "nm"))
})

test_that("every kind of fit answers the summaries, or says by class what it does not hold", {
	skip_on_cran()
	panels = list(p1 = r23_panel(), p2 = r23_panel(2))
	multi = suppressMessages(lame_multi(panels, R = 0, nscan = 40, burn = 10, odens = 2, chains = 1, verbose = FALSE, plot = FALSE, seed = 3))
	expect_equal(unname(colMeans(unclass(as.matrix(as_draws(multi))))), unname(coef(multi)))
	for (f in list(loo, waic)) expect_error(f(multi), class = "lame_multi_per_panel")
	expect_error(latent_positions(1:3), class = "lame_no_method")
	expect_error(latent_positions(lm(mpg ~ wt, mtcars)), class = "lame_no_method")
})

test_that("the generics lame shares with other packages still reach the objects of those packages", {
	skip_on_cran()
	skip_if_not_installed("generics")
	# a class of another package, with its methods registered on the shared generics as broom registers its own
	registerS3method("tidy", "r23_foreign", function(x, ...) "their tidy", envir = asNamespace("generics"))
	registerS3method("glance", "r23_foreign", function(x, ...) "their glance", envir = asNamespace("generics"))
	theirs = structure(list(), class = "r23_foreign")
	expect_identical(lame::tidy(theirs), "their tidy")
	expect_identical(lame::glance(theirs), "their glance")
	# an object no package has a method for: the other package's refusal, not an endless loop
	expect_error(lame::tidy(structure(list(), class = "r23_none")))
	skip_if_not_installed("posterior")
	z = matrix(rnorm(20), 10, 2, dimnames = list(NULL, c("a", "b")))
	expect_equal(lame::as_draws(z), posterior::as_draws(z))
	skip_if_not_installed("loo")
	ll = matrix(rnorm(200, -1, 0.1), 20, 10)
	expect_equal(suppressWarnings(lame::waic(ll))$estimates, suppressWarnings(loo::waic(ll))$estimates)
	expect_equal(suppressWarnings(lame::loo(ll))$estimates, suppressWarnings(loo::loo(ll))$estimates)
})

test_that("one string or flag with a dimension is read as the value, as one number is", {
	y = r23_net()
	fit = ame(y, R = array(0), family = array("normal"), nscan = 40, burn = 10, odens = 2, chains = 1, seed = 5, verbose = array(FALSE),
		plot = matrix(FALSE, 1, 1))
	ref = ame(y, R = 0, family = "normal", nscan = 40, burn = 10, odens = 2, chains = 1, seed = 5, verbose = FALSE, plot = FALSE)
	expect_equal(fit$BETA, ref$BETA)
	expect_identical(fit$family, ref$family)
	f = function(type = c("a", "b"), flag = TRUE, text = "x") {
		type = lame:::.chk_choice(type)
		lame:::.chk_flag(flag)
		lame:::.chk_string(text)
		list(type, flag, text)
	}
	expect_identical(f(array("b"), array(FALSE), matrix("z", 1, 1)), list("b", FALSE, "z"))
	expect_error(f(array(c("a", "b"))), class = "lame_bad_argument")
	expect_error(f(flag = array(c(TRUE, FALSE))), class = "lame_bad_argument")
	expect_error(f(text = array(c("x", "y"))), class = "lame_bad_argument")
})

test_that("the node covariates of a panel are read from an actors by covariates by periods array", {
	skip_on_cran()
	panel = r23_panel()
	n = 10; actors = rownames(panel[[1]])
	set.seed(9)
	xr = array(rnorm(n * 2 * 3), c(n, 2, 3), dimnames = list(actors, c("r1", "r2"), names(panel)))
	xc = array(rnorm(n * 1 * 3), c(n, 1, 3), dimnames = list(actors, "c1", names(panel)))
	as_list = function(a) stats::setNames(lapply(seq_len(dim(a)[3]), function(t) matrix(a[, , t], dim(a)[1], dim(a)[2], dimnames = dimnames(a)[1:2])),
		dimnames(a)[[3]])
	fit = function(Xrow, Xcol, ...) r23_quiet(lame(panel, Xrow = Xrow, Xcol = Xcol, R = 0, nscan = 40, burn = 10, odens = 2, chains = 1, seed = 5,
		verbose = FALSE, plot = FALSE, ...))
	ref = fit(as_list(xr), as_list(xc))
	arr = fit(xr, xc)
	expect_identical(dimnames(arr$BETA), dimnames(ref$BETA))
	expect_equal(arr$BETA, ref$BETA)
	# periods by name, in any order; unnamed, by position; the array form of Y beside it
	expect_equal(fit(xr[, , 3:1], xc)$BETA, ref$BETA)
	expect_equal(fit(unname(xr), unname(xc))$BETA, unname(ref$BETA), ignore_attr = TRUE)
	y_arr = array(unlist(panel), c(n, n, 3), dimnames = list(actors, actors, names(panel)))
	expect_equal(r23_quiet(lame(y_arr, Xrow = xr, Xcol = xc, R = 0, nscan = 40, burn = 10, odens = 2, chains = 1, seed = 5, verbose = FALSE,
		plot = FALSE))$BETA, ref$BETA)
	# the fast route, and update() on the array
	fast = r23_quiet(lame(panel, Xrow = xr, Xcol = xc, R = 1, method = "als", verbose = FALSE))
	fast_ref = r23_quiet(lame(panel, Xrow = as_list(xr), Xcol = as_list(xc), R = 1, method = "als", verbose = FALSE))
	expect_equal(coef(fast), coef(fast_ref))
	expect_equal(update(arr)$BETA, ref$BETA)
	# another number of periods, and one network, are refused
	expect_error(fit(xr[, , 1:2], xc), class = "lame_bad_argument")
	expect_error(ame(panel[[1]], Xrow = xr, R = 0, nscan = 20, burn = 5, odens = 1, chains = 1, verbose = FALSE, plot = FALSE), class = "lame_bad_argument")
})

# R238: the exported helpers check every argument, not only the first
test_that("the data helpers refuse a value of the wrong kind in any argument by class", {
	n = 6; nm = paste0("a", 1:n)
	set.seed(4); Y = matrix(rnorm(n * n), n, n, dimnames = list(nm, nm)); diag(Y) = NA
	el = data.frame(i = c("a1", "a2"), j = c("a2", "a3"), w = c(1, 2))
	bad = function(expr) expect_error(expr, class = "lame_error")
	bad(el2sm(el, directed = "yes")); bad(el2sm(el, nadiag = NA)); bad(el2sm(el, directed = NULL))
	bad(gof_stats_bipartite(Y[, 1:4], warn_square = NULL)); bad(gof_stats_bipartite(Y[, 1:4], warn_square = "a"))
	bad(list_to_array(nm, Y = 1)); bad(list_to_array(nm, Y = list(Y), Xdyad = "a")); bad(list_to_array(nm, Y = list(Y), Xrow = mean))
	bad(list_to_array(nm)); bad(evaluate_heldout(1:3, 1:3, rep(TRUE, 3), family = "zzz"))
	# covariates left out are none
	expect_identical(dim(list_to_array(nm, list(t1 = Y, t2 = Y))$Y), c(6L, 6L, 2L))
	expect_equal(el2sm(el, directed = 1, nadiag = 0), el2sm(el, directed = TRUE, nadiag = FALSE))
	# a checkpoint path is still a first argument of lame_resume(): only what is neither a fit nor a path is refused
	expect_error(lame_resume(1), class = "lame_error")
})

test_that("a forecast score prints with digits = 0", {
	skip_on_cran()
	n = 10; nm = paste0("a", 1:n)
	Yl = lapply(c(t1 = 1, t2 = 2, t3 = 3, t4 = 4), function(s) { set.seed(s); Y = matrix(rnorm(n * n), n, n, dimnames = list(nm, nm)); diag(Y) = NA; Y })
	fit = r23_quiet(lame(Yl, R = 0, nscan = 60, burn = 20, odens = 1, chains = 1, verbose = FALSE, plot = FALSE))
	sc = r23_quiet(lfo(fit, periods = 4))
	expect_output(print(sc, digits = 0), "elpd_lfo")
})

# R242: a several-chain run the time limit stops in a later round returns the last complete round; it is flagged
# as stopped all the same (before: terminated_early FALSE, as if the run had ended on its own)
test_that("a several-chain fit stopped by max_seconds after a complete round is flagged terminated_early", {
	skip_on_cran()
	set.seed(5); n = 10
	Y = lapply(1:3, function(t) {
		m = matrix(rbinom(n * n, 1, 0.3), n, dimnames = list(sprintf("a%02d", 1:n), sprintf("a%02d", 1:n)))
		diag(m) = NA
		m
	})
	# no clock is read: every chain of the rounds after the first is handed a budget that is already spent
	real = lame:::.lame_chain_worker
	testthat::local_mocked_bindings(
		.lame_chain_worker = function(fun, args) {
			if (isTRUE(attr(args$prior, "lame_chain_block")$k >= 1L)) args$max_seconds = 1e-9
			real(fun, args)
		},
		.package = "lame"
	)
	f = suppressWarnings(suppressMessages(lame(
		Y,
		family = "binary",
		R = 1,
		dynamic_uv = TRUE,
		burn = 20,
		nscan = 240,
		odens = 1,
		seed = 2,
		chains = 2,
		cores = 1,
		max_seconds = 1e6,
		gof = FALSE,
		verbose = FALSE,
		plot = FALSE
	)))
	# the first round (60 sweeps a chain) is the one returned
	expect_identical(nrow(f$BETA), 120L)
	expect_true(f$terminated_early)
	expect_false(f$auto_extend$settled)
	expect_match(lame:::.lame_chain_unsettled_line(f$auto_extend), "max_seconds", fixed = TRUE)
	expect_match(paste(capture.output(print(f)), collapse = " "), "stopped", fixed = TRUE)
})

# R247: a check that reassigns its value must have read the argument's name first, or the message shows the
# value in place of the name (`NA` must be TRUE or FALSE). Every check of the package, on every kind of bad value.
test_that("every argument check names the caller's argument, whatever the value", {
	ns = asNamespace("lame")
	chk = Filter(function(nm) {
		f = get(nm, ns)
		is.function(f) && identical(names(formals(f))[1], "x") && identical(deparse(formals(f)$arg), "deparse(substitute(x))")
	}, ls(ns, all.names = TRUE, pattern = "^\\.chk_"))
	expect_gt(length(chk), 15L)
	bad = list(NA, list(), "zz", -1.5, c(TRUE, FALSE), function() 1, matrix(NA, 1, 1), structure(1, class = "zzz"),
		NA_character_, 1i, c("a", NA), numeric(0))
	seen = 0L
	for (nm in chk) for (my_arg_name in bad) {
		e = tryCatch({ get(nm, ns)(my_arg_name); NULL }, lame_bad_argument = function(e) e, error = function(e) NULL)
		if (is.null(e)) next
		seen = seen + 1L
		expect_match(conditionMessage(e), "my_arg_name", fixed = TRUE, label = paste(nm, "on", class(my_arg_name)[1]))
	}
	expect_gt(seen, 100L)
})

# R249: after an extension the fit of several chains described its last block (no burn-in, a moved seed,
# the block's length) where a refit reads the call
test_that("an extended fit of several chains keeps the call's refit record", {
	skip_on_cran()
	set.seed(3); n = 24; rn = sprintf("a%02d", 1:n)
	U = matrix(rnorm(n * 2, 0, .8), n); V = matrix(rnorm(n * 2, 0, .8), n)
	Y = lapply(1:3, function(t) { y = U %*% t(V) + matrix(rnorm(n * n), n); diag(y) = NA; dimnames(y) = list(rn, rn); y })
	f = suppressWarnings(suppressMessages(lame(Y, family = "normal", R = 2, burn = 20, nscan = 60, odens = 1, seed = 5, gof = FALSE,
		verbose = FALSE, plot = FALSE, chains = 2, cores = 1)))
	expect_gte(f$auto_extend$extensions, 1L)
	expect_equal(unlist(f$refit_options[c("seed", "burn", "nscan")]), c(seed = 5, burn = 20, nscan = 60))
	a = lame:::.lfo_refit_args(f, Y[1:2], 3L, list())
	expect_equal(unlist(a[c("seed", "burn", "nscan")]), c(seed = 5, burn = 20, nscan = 60))
})

# R251: the note of a family alias is said once per session, also when the chains run in other processes
test_that("the family alias note is said once per session with forked chains", {
	skip_on_cran()
	skip_on_os("windows")
	st = lame:::.lame_state
	was = st$family_alias_msg_shown
	on.exit(st$family_alias_msg_shown <- was, add = TRUE)
	st$family_alias_msg_shown = FALSE
	set.seed(8); Y = matrix(rnorm(100), 10, dimnames = list(letters[1:10], letters[1:10])); diag(Y) = NA
	said = function() {
		n = 0L
		withCallingHandlers(
			suppressWarnings(ame(Y, family = "nrm", R = 0, burn = 5, nscan = 20, odens = 1, verbose = FALSE, plot = FALSE, gof = FALSE,
				chains = 2, cores = 2)),
			message = function(m) { if (grepl("alias", conditionMessage(m))) n <<- n + 1L; invokeRestart("muffleMessage") }
		)
		n
	}
	expect_identical(c(said(), said(), said()), c(1L, 0L, 0L))
})

# R252: an error raised inside a chain arrives with its cause, as on one chain
test_that("an error of a chain keeps its cause and says it once", {
	skip_on_cran()
	Y4 = matrix(c(NA, .4, NA, 1.1, .4, NA, 1.2, NA, NA, 1.2, NA, .6, 1.1, NA, .6, NA), 4L, 4L, dimnames = list(letters[1:4], letters[1:4]))
	Y4[1, 3] = Y4[3, 1] = .8
	err = function(ch) tryCatch(suppressWarnings(lame(list(t1 = Y4), family = "normal", R = 0, g = 4, nscan = 30, burn = 5, odens = 1,
		verbose = FALSE, gof = FALSE, plot = FALSE, chains = ch)), error = function(e) e)
	e1 = err(1); e2 = err(2)
	expect_s3_class(e1$parent, "condition")
	expect_s3_class(e2$parent, "condition")
	expect_identical(class(e2), class(e1))
	expect_identical(class(e2$parent), class(e1$parent))
	expect_identical(conditionMessage(e2), conditionMessage(e1))
	expect_identical(conditionMessage(e2$parent), conditionMessage(e1$parent))
	expect_identical(lengths(regmatches(conditionMessage(e2), gregexpr("Caused by", conditionMessage(e2)))), lengths(regmatches(conditionMessage(e1), gregexpr("Caused by", conditionMessage(e1)))))
})

# R256: summary() of a fit of several chains too short to be compared printed a Threshold column of NA and
# an NA R-hat for a coefficient path; and the note under the paths spoke of R-hat and ESS on one chain
test_that("the chain columns of summary() hold no NA, compared or not, and one chain is not told of them", {
	skip_on_cran()
	set.seed(210); n = 12; rn = sprintf("a%02d", 1:n)
	Y = lapply(1:3, function(t) { z = outer(rnorm(n), rnorm(n)) * 0.6 + matrix(rnorm(n * n), n); diag(z) = NA; dimnames(z) = list(rn, rn); z })
	X = lapply(Y, function(y) array(rnorm(length(y)), c(dim(y), 1), dimnames = c(dimnames(y), list("x"))))
	fit = function(nscan, chains) suppressWarnings(suppressMessages(lame(Y, Xdyad = X, family = "normal", R = 1, dynamic_beta = TRUE,
		burn = 20, nscan = nscan, odens = 2, seed = 7, verbose = FALSE, plot = FALSE, gof = FALSE, chains = chains, cores = 1)))
	short = summary(fit(80, 2)); long = summary(fit(400, 2)); one = summary(fit(80, 1))
	for (tab in list(short$beta, short$variance)) {
		expect_false("Threshold" %in% colnames(tab))
		expect_true(all(c("Rhat", "ESS") %in% colnames(tab)))
		expect_false(anyNA(tab[, c("Rhat", "ESS")]))
	}
	for (tab in list(long$beta, long$variance)) {
		expect_true(all(c("Rhat", "Threshold", "ESS") %in% colnames(tab)))
		expect_false(anyNA(tab[, c("Rhat", "Threshold", "ESS")]))
	}
	expect_false(any(c("Rhat", "Threshold", "ESS") %in% colnames(one$beta)))
	said = function(s) paste(suppressMessages(utils::capture.output(print(s), type = "message")), utils::capture.output(suppressMessages(print(s))), collapse = " ")
	expect_no_match(said(one), "R-hat", fixed = TRUE)
	expect_match(said(long), "R-hat is the largest", fixed = TRUE)
})
