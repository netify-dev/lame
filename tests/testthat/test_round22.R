# round 22: one count of failed custom statistics over the chains, arguments of lame_multi() evaluated
# once, the files of another run left alone, chunked log-likelihoods read only by the fit that wrote
# them, a session without a seed left without one, and a lame_multi() whose panels stored no draws

r22_net = function(n = 12, seed = 5) {
	set.seed(seed)
	y = matrix(rnorm(n * n), n, n, dimnames = list(paste0("n", seq_len(n)), paste0("n", seq_len(n))))
	diag(y) = NA
	y
}
r22_panel = function(shift = 0) lapply(c(t1 = 1, t2 = 2, t3 = 3), function(t) r22_net(10, seed = t) + shift)
r22_conditions = function(expr) {
	w = list()
	v = withCallingHandlers(expr, warning = function(c) { w[[length(w) + 1L]] <<- c; invokeRestart("muffleWarning") })
	list(value = v, warnings = w)
}
r22_multi = function(panels, ...) lame_multi(panels, R = 0, nscan = 60, burn = 10, odens = 2, chains = 1, verbose = FALSE, plot = FALSE, seed = 3, ...)

test_that("the chains of a fit give one warning with the total of the failed custom statistics", {
	skip_on_cran()
	y = r22_net()
	observed = function(Y) isTRUE(all.equal(Y, y, check.attributes = FALSE))
	every = function(Y) if (observed(Y)) c(a = 1) else "x"
	some = function(Y) if (observed(Y) || runif(1) < 0.5) c(a = 1) else "x"
	for (cores in c(1, 2)) for (stat in list(every, some)) {
		res = r22_conditions(ame(y, R = 1, nscan = 40, burn = 10, odens = 2, chains = 2, cores = cores, seed = 1, verbose = FALSE, plot = FALSE, custom_gof = stat))
		failed = Filter(function(w) inherits(w, "lame_custom_gof_failed"), res$warnings)
		expect_length(failed, 1L)
		n_na = sum(is.na(res$value$GOF[-1, "a"]))
		expect_gt(n_na, 0)
		expect_identical(as.integer(failed[[1]]$count), n_na)
		expect_match(conditionMessage(failed[[1]]), paste0("failed on .*", n_na, " "))
	}
	# one chain: the same warning, with its class
	res = r22_conditions(ame(y, R = 0, nscan = 40, burn = 10, odens = 2, chains = 1, seed = 1, verbose = FALSE, plot = FALSE, custom_gof = every))
	expect_s3_class(res$warnings[[1]], "lame_custom_gof_failed")
	expect_identical(as.integer(res$warnings[[1]]$count), sum(is.na(res$value$GOF[-1, "a"])))
})

test_that("a value with one dimension is described as what it is", {
	expect_identical(lame:::.chk_describe(table(1)), "a table of 1 value")
	expect_identical(lame:::.chk_describe(table(c(1, 1, 2))), "a table of 2 values")
	expect_identical(lame:::.chk_describe(array(1:3)), "a one-dimensional integer array of 3 values")
	expect_identical(lame:::.chk_describe(1), "the number 1")
	err = tryCatch(gof_stats(r22_net(), custom_gof = function(Y) table(1)), error = function(e) e)
	expect_s3_class(err, "lame_bad_argument")
	expect_match(conditionMessage(err), "a table of 1 value", fixed = TRUE)
})

test_that("lame_multi() evaluates each of its arguments once", {
	skip_on_cran()
	panels = list(r22_panel(), r22_panel(2))
	n = 0
	count = function(v) { n <<- n + 1; v }
	full = r22_multi(count(panels))
	expect_identical(n, 1)
	# an argument of lame() under a shortened name
	n = 0
	short = lame_multi(count(panels), R = 0, nsc = count(60), burn = 10, odens = 2, chains = 1, verb = FALSE, plot = FALSE, seed = count(3))
	expect_identical(n, 3)
	expect_equal(short$beta_shared, full$beta_shared)
	expect_identical(names(short$call)[-1], names(full$call)[-1])
	# seed = NULL: one seed is drawn and recorded
	n = 0
	drawn = lame_multi(count(panels), R = 0, nscan = count(60), burn = 10, odens = 2, chains = 1, verbose = FALSE, plot = FALSE, seed = count(NULL))
	expect_identical(n, 3)
	expect_true(is.numeric(drawn$call$seed))
	expect_equal(update(drawn)$beta_shared, drawn$beta_shared)
	# both at once, and through a function that passes its arguments on
	n = 0
	pass = function(...) lame_multi(...)
	both = pass(count(panels), R = 0, nsc = count(60), burn = 10, odens = 2, chains = 1, verbose = FALSE, plot = FALSE, se = count(NULL))
	expect_identical(n, 3)
	expect_true(is.numeric(both$call$seed))
})

test_that("a chunked log-likelihood is read only by the fit that wrote it", {
	skip_on_cran()
	yl = r22_panel()
	d = tempfile("r22_ll_"); dir.create(d)
	on.exit(unlink(d, recursive = TRUE), add = TRUE)
	fit_ll = function(path, seed = 1, chains = 1) lame(yl, R = 0, dcor = FALSE, nscan = 60, burn = 10, odens = 5, verbose = FALSE, plot = FALSE,
		seed = seed, chains = chains, cores = 1, save_log_lik = "chunked", log_lik_path = path)
	for (chains in c(1, 2)) {
		path = file.path(d, paste0("ll", chains))
		f1 = fit_ll(path, chains = chains)
		own = read_log_lik(f1)
		expect_identical(dim(own)[1], dim(f1$BETA)[1])
		expect_true(all(is.finite(own)))
		expect_identical(read_log_lik(f1), own)
		# a later fit given the same directory writes over the chunks: its values are its own, and the
		# earlier fit is refused
		f2 = fit_ll(path, seed = 2, chains = chains)
		expect_false(isTRUE(all.equal(read_log_lik(f2), own)))
		expect_error(read_log_lik(f1), class = "lame_log_lik_overwritten")
		expect_error(loo::waic(f1), class = "lame_log_lik_overwritten")
		expect_s3_class(suppressWarnings(loo::waic(f2)), "waic")
		# the first seed again writes the first fit's values: both read them, and the second fit is refused
		f3 = fit_ll(path, seed = 1, chains = chains)
		expect_equal(read_log_lik(f3), own)
		expect_identical(read_log_lik(f1), own)
		expect_error(read_log_lik(f2), class = "lame_log_lik_overwritten")
		# update() writes beside the fit it starts from: both stay readable
		u = update(f1, seed = 2)
		expect_identical(read_log_lik(f1), own)
		expect_false(isTRUE(all.equal(read_log_lik(u), own)))
	}
	# the same call again writes the same values: both fits read them, and the two fits are equal
	f1 = fit_ll(file.path(d, "same")); f1b = fit_ll(file.path(d, "same"))
	expect_identical(f1$log_lik_chunks, f1b$log_lik_chunks)
	expect_identical(read_log_lik(f1), read_log_lik(f1b))
	# a file changed by hand no longer holds the fit's values
	chunk = f1$log_lik_chunks$files[1]
	bytes = readBin(chunk, "raw", n = file.size(chunk)); bytes[9:16] = rev(bytes[9:16])
	writeBin(bytes, chunk)
	expect_error(read_log_lik(f1), class = "lame_log_lik_overwritten")
	# a fit of an earlier version carries no checksum and is read as before
	f4 = fit_ll(file.path(d, "old"))
	own = read_log_lik(f4)
	f4$log_lik_chunks$md5 = NULL
	expect_identical(read_log_lik(f4), own)
	# files that are gone are said to be gone
	unlink(f4$log_lik_chunks$files)
	expect_error(read_log_lik(f4), "not found")
	# the default directory is the fit's own
	f5 = fit_ll(NULL); f6 = fit_ll(NULL, seed = 2)
	expect_false(identical(f5$log_lik_chunks$path, f6$log_lik_chunks$path))
	expect_equal(read_log_lik(f5), read_log_lik(fit_ll(file.path(d, "five"))))
})

test_that("a session without a seed is left without one", {
	skip_on_cran()
	y = r22_net(); yl = r22_panel(); panels = list(yl, r22_panel(1))
	had = exists(".Random.seed", envir = globalenv(), inherits = FALSE)
	old = if (had) get(".Random.seed", envir = globalenv())
	on.exit(if (had) assign(".Random.seed", old, envir = globalenv()) else suppressWarnings(rm(".Random.seed", envir = globalenv())), add = TRUE)
	seedless = function(expr) {
		if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv())
		value = suppressWarnings(suppressMessages(expr))
		expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
		value
	}
	f = seedless(ame(y, R = 1, nscan = 40, burn = 10, odens = 2, chains = 2, cores = 1, verbose = FALSE, plot = FALSE))
	seedless(ame(y, R = 1, nscan = 40, burn = 10, odens = 2, chains = 2, cores = 2, verbose = FALSE, plot = FALSE))
	seedless(ame(y, R = 2, nscan = 40, burn = 10, odens = 2, chains = 1, family = "binary", verbose = FALSE, plot = FALSE))
	l = seedless(lame(yl, R = 1, nscan = 40, burn = 10, odens = 2, chains = 2, cores = 1, dynamic_uv = TRUE, verbose = FALSE, plot = FALSE))
	a = seedless(ame_als(y, R = 1, verbose = FALSE))
	la = seedless(lame_als(yl, R = 1, verbose = FALSE))
	seedless(ame(y, R = 1, method = "als", verbose = FALSE))
	seedless(r22_multi(panels))
	for (fit in list(f, l, a, la)) {
		seedless(gof(fit))
		seedless(summary(fit))
		seedless(predict(fit))
		seedless(update(fit))
		seedless(latent_positions(fit))
	}
	# with a seed, the stream is left as it was
	set.seed(11); before = get(".Random.seed", envir = globalenv())
	suppressMessages(ame_als(y, R = 1, verbose = FALSE)); gof(f)
	expect_identical(get(".Random.seed", envir = globalenv()), before)
})

test_that("update() of a bootstrap says where its fit is read", {
	skip_on_cran()
	y = r22_net()
	fit = suppressMessages(ame_als(y, R = 1, seed = 1, verbose = FALSE))
	boot = suppressWarnings(ame_als_bootstrap(fit, R = 40, seed = 2, verbose = FALSE))
	again = suppressWarnings(update(boot))
	again$call = boot$call
	expect_equal(again, boot)
	made = function() { inner = fit; suppressWarnings(ame_als_bootstrap(inner, R = 40, seed = 2, verbose = FALSE)) }
	lost = made()
	err = tryCatch(update(lost, R = 41), error = function(e) e)
	expect_s3_class(err, "lame_update_bootstrap")
	expect_match(conditionMessage(err), "inner", fixed = TRUE)
	expect_true(is.call(update(lost, R = 41, evaluate = FALSE)))
})

test_that("lame_multi() pools the panels that stored draws and names the others", {
	skip_on_cran()
	panels = list(p1 = r22_panel(), p2 = r22_panel(2), p3 = r22_panel(-1))
	all3 = r22_conditions(r22_multi(panels))
	expect_length(all3$warnings, 0L)
	expect_identical(all3$value$pooled, c(p1 = TRUE, p2 = TRUE, p3 = TRUE))
	expect_identical(names(all3$value$fits), names(panels))
	expect_identical(names(all3$value$beta_deviations), names(panels))
	expect_null(names(r22_multi(unname(panels))$fits))
	expect_identical(names(r22_multi(panels[1])$fits), "p1")
	# the second panel reaches its time limit before a draw is stored
	real_lame = lame::lame
	k = 0
	res = r22_conditions(testthat::with_mocked_bindings(
		r22_multi(panels),
		lame = function(...) { k <<- k + 1; if (k == 2) real_lame(..., max_seconds = 1e-6) else real_lame(...) },
		.package = "lame"
	))
	part = res$value
	classes = vapply(res$warnings, function(w) class(w)[1], "")
	expect_identical(classes, c("lame_multi_panel_warning", "lame_multi_not_pooled"))
	expect_match(conditionMessage(res$warnings[[2]]), "pool 2 of the 3 panels: panel .*p2")
	expect_identical(part$pooled, c(p1 = TRUE, p2 = FALSE, p3 = TRUE))
	two = r22_multi(panels[c(1, 3)])
	expect_equal(part$beta_shared, two$beta_shared)
	expect_equal(part$beta_shared_se, two$beta_shared_se)
	expect_equal(part$var_shrinkage, two$var_shrinkage)
	expect_equal(part$BETA_joint, two$BETA_joint)
	expect_true(all(is.na(part$beta_deviations$p2)))
	expect_equal(unname(part$beta_deviations[c(1, 3)]), unname(two$beta_deviations))
	expect_match(paste(capture.output(print(part)), collapse = " "), "pool 2 of the 3 panels")
	expect_s3_class(summary(part), "summary.lame_multi")
	# no panel stored draws: no shared coefficients, said by the fit and by its summaries
	res = r22_conditions(suppressMessages(r22_multi(panels[1:2], max_seconds = 1e-6)))
	none = res$value
	expect_s3_class(res$warnings[[length(res$warnings)]], "lame_multi_not_pooled")
	expect_identical(none$pooled, c(p1 = FALSE, p2 = FALSE))
	expect_true(all(is.na(none$beta_shared)) && is.na(none$var_shrinkage))
	out = paste(capture.output(print(none)), collapse = " ")
	expect_match(out, "No panel stored two draws")
	expect_false(grepl("NaN", out, fixed = TRUE))
	for (method in list(summary, coef, vcov, confint, generics::tidy, generics::glance)) expect_error(method(none), class = "lame_multi_not_pooled")
	expect_length(none$fits, 2L)
})

test_that("lame_multi() leaves a file argument that names a directory to lame()", {
	skip_on_cran()
	panels = list(r22_panel(), r22_panel(2))
	d = tempfile("r22_dir_"); dir.create(d)
	on.exit(unlink(d, recursive = TRUE), add = TRUE)
	# not written: accepted, as lame() accepts it
	expect_s3_class(r22_multi(panels, out_file = d), "lame_multi")
	expect_s3_class(lame(panels[[1]], R = 0, nscan = 60, burn = 10, odens = 2, chains = 1, verbose = FALSE, plot = FALSE, out_file = d), "lame")
	# written: refused before any panel is fitted
	expect_error(r22_multi(panels, out_file = d, periodic_save = TRUE), class = "lame_bad_argument")
	expect_error(r22_multi(panels, checkpoint_path = d), class = "lame_bad_argument")
	expect_identical(list.files(d), character(0))
})

test_that("update() and lame_resume() evaluate each new argument once", {
	skip_on_cran()
	y = r22_net(); yl = r22_panel()
	n = 0
	count = function(v) { n <<- n + 1; v }
	once = function(want, expr) {
		n <<- 0
		value = suppressWarnings(suppressMessages(expr))
		expect_identical(n, want)
		value
	}
	f = ame(y, R = 0, nscan = 40, burn = 10, odens = 2, chains = 1, seed = 1, verbose = FALSE, plot = FALSE)
	l = lame(yl, R = 0, nscan = 40, burn = 10, odens = 2, chains = 1, seed = 1, verbose = FALSE, plot = FALSE)
	a = suppressMessages(ame_als(y, R = 1, seed = 1, verbose = FALSE))
	la = suppressMessages(lame_als(yl, R = 1, verbose = FALSE))
	b = suppressWarnings(ame_als_bootstrap(a, R = 40, seed = 2, verbose = FALSE))
	m = r22_multi(list(yl, r22_panel(2)))
	once(2, update(f, nscan = count(50), seed = count(3)))
	once(2, update(l, nscan = count(50), seed = count(3)))
	once(2, update(m, nscan = count(50), seed = count(4)))
	once(1, update(b, R = count(41)))
	once(1, lame_resume(l, nscan_more = count(20)))
	once(0, update(a, R = count(0), evaluate = FALSE))
	# a fast fit: the value the refit is given is the one it uses and records
	k = 0
	other = function() { k <<- k + 1; k }
	u = once(1, update(a, R = count(0), seed = other()))
	expect_identical(k, 1)
	expect_equal(u$call_values$seed, 1)
	direct = suppressMessages(ame_als(y, R = 0, seed = 1, verbose = FALSE))
	u$call = direct$call
	expect_equal(u, direct, ignore_function_env = TRUE, ignore_formula_env = TRUE)
	k = 0
	once(1, update(la, R = count(0), seed = other()))
	expect_identical(k, 1)
})
