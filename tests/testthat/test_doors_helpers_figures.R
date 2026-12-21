# helpers, figures and the doors of the fitting functions (round 38, items H1-H9)

x_labels = function(p) {
	b = ggplot2::ggplot_build(p)
	b$layout$panel_params[[1L]]$x$get_labels()
}
quiet = function(e) suppressMessages(suppressWarnings(e))
rfh_panel = function(n = 8, periods = c("y1990", "y1995", "y2000", "y2005"), seed = 1) {
	set.seed(seed)
	nm = paste0("a", seq_len(n))
	Y = lapply(periods, function(t) {
		m = matrix(rnorm(n * n), n, n, dimnames = list(nm, nm))
		diag(m) = NA
		m
	})
	names(Y) = periods
	Y
}

test_that("the time axes of the fit checks and of lfo() show the period names", {
	Y = rfh_panel()
	fit = quiet(lame(Y, R = 0, nscan = 200, burn = 50, odens = 5, verbose = FALSE))
	expect_identical(x_labels(gof_plot(fit, type = "longitudinal")), names(Y))
	gt = gof_temporal(fit, n_rep = 20, seed = 1)
	expect_identical(colnames(gt$stat_rep_by_t), names(Y))
	lf = quiet(lfo(fit, periods = 3:4))
	expect_identical(lf$per_period$name, c("y2000", "y2005"))
	expect_identical(lf$per_period$period, 3:4)
	expect_identical(x_labels(autoplot(lf)), c("y2000", "y2005"))
	# the fast route's check over time
	fa = quiet(lame(Y, R = 0, method = "als"))
	expect_identical(x_labels(gof_plot(fa, nsim = 20, seed = 1)), names(Y))
	# periods without names keep the numbers
	Y0 = unname(Y)
	f0 = quiet(lame(Y0, R = 0, nscan = 100, burn = 20, odens = 5, verbose = FALSE))
	expect_true(all(x_labels(gof_plot(f0, type = "longitudinal")) %in% as.character(1:4)))
})

test_that("el2sm() names the actors of a labelled column by their value labels", {
	lab = c(USA = 2, Canada = 20, Russia = 365)
	from = structure(c(2, 20, 365, 710), labels = lab, class = c("haven_labelled", "vctrs_vctr", "double"))
	to = structure(c(20, 365, 2, 2), labels = lab, class = c("haven_labelled", "vctrs_vctr", "double"))
	el = data.frame(from = 1:4, to = 1:4, w = c(1, 2, 3, 4))
	el$from = from; el$to = to
	m = el2sm(el)
	expect_setequal(rownames(m), c("USA", "Canada", "Russia", "710"))
	expect_equal(c(m["USA", "Canada"], m["Canada", "Russia"], m["Russia", "USA"], m["710", "USA"]), c(1, 2, 3, 4))
	expect_equal(sum(m, na.rm = TRUE), 10)
	# a labelled weight column is read by its codes, a labelled column without labels by its codes too
	el$w = structure(c(1, 2, 3, 4), labels = c(low = 1), class = c("haven_labelled", "vctrs_vctr", "double"))
	expect_equal(sum(el2sm(el), na.rm = TRUE), 10)
	bare = structure(c(1, 2, 3), class = c("haven_labelled", "vctrs_vctr", "double"))
	el3 = data.frame(i = 1:3, j = c(2L, 3L, 1L)); el3$i = bare
	expect_identical(dim(el2sm(el3)), c(3L, 3L))
})

test_that("el2sm() reads whole-number ids with gaps as names and keeps every actor given", {
	el = cbind(c(2, 20, 200, 710), c(20, 200, 710, 2), c(1, 2, 3, 4))
	expect_message(m <- el2sm(el), class = "lame_el2sm_ids_as_names")
	expect_identical(dimnames(m), list(c("2", "20", "200", "710"), c("2", "20", "200", "710")))
	expect_equal(c(m["2", "20"], m["20", "200"], m["200", "710"], m["710", "2"]), c(1, 2, 3, 4))
	# ids that fill 1..max are positions, without a message
	expect_no_message(p <- el2sm(cbind(c(1, 2, 3), c(2, 3, 1))))
	expect_identical(dim(p), c(3L, 3L))
	# `actors`: every actor in the order given, those with no tie as zeros
	a = el2sm(el, actors = c(710, 200, 20, 2, 900))
	expect_identical(rownames(a), c("710", "200", "20", "2", "900"))
	expect_equal(sum(a["900", ], na.rm = TRUE), 0)
	expect_equal(a["710", "2"], 4)
	ch = el2sm(data.frame(i = c("b", "a"), j = c("a", "c")), actors = c("c", "b", "a", "d"))
	expect_identical(rownames(ch), c("c", "b", "a", "d"))
	expect_equal(ch["b", "a"], 1)
	expect_error(el2sm(el, actors = c(2, 20, 200)), class = "lame_el2sm_actors")
	expect_error(el2sm(el, actors = c(2, 20, 200, 710, 2)), class = "lame_el2sm_actors")
	expect_error(el2sm(el, actors = c(2, 20, 200, NA)), class = "lame_el2sm_actors")
})

test_that("plot() and trace_plot() of a fit with many parameters draw nine panels to a page", {
	set.seed(2); n = 12; k = 9
	X = array(rnorm(n * n * k), c(n, n, k), dimnames = list(NULL, NULL, paste0("cov", 1:k)))
	Y = matrix(rnorm(n * n), n, n); diag(Y) = NA
	fit = quiet(ame(Y, Xdyad = X, R = 0, nscan = 100, burn = 10, odens = 5, verbose = FALSE))
	pages = trace_plot(fit)
	expect_s3_class(pages, "lame_figure_pages")
	expect_length(pages, 2L)
	n_panels = vapply(pages, function(p) length(unique(ggplot2::ggplot_build(p[[1L]])$data[[1L]]$PANEL)), 1L)
	expect_identical(n_panels, c(9L, 6L))
	pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE)
	# the pages print one after another, without list indices, and take a theme on every page
	expect_false(any(grepl("[[", capture.output(print(pages)), fixed = TRUE)))
	if (getRversion() >= "4.3.0") {
		themed = pages + ggplot2::theme_bw()
		expect_s3_class(themed, "lame_figure_pages")
		expect_length(themed, 2L)
		expect_identical(themed[[2L]]$theme, (pages[[2L]] + ggplot2::theme_bw())$theme)
		whole = pages & ggplot2::theme_bw()
		expect_identical(whole[[1L]][[1L]]$theme, (pages[[1L]] & ggplot2::theme_bw())[[1L]]$theme)
	}
	expect_identical(length(plot(fit)), 2L)
	# a short selection is one figure, as before
	expect_s3_class(trace_plot(fit, params = "variance"), "patchwork")
})

test_that("list_to_array() says when names differ only in Unicode form", {
	a = "José"; b = "José"
	nm1 = c(a, "Ann", "Bo"); nm2 = c(b, "Ann", "Bo")
	set.seed(1)
	Y1 = matrix(rnorm(9), 3, 3, dimnames = list(nm1, nm1))
	Y2 = matrix(rnorm(9), 3, 3, dimnames = list(nm2, nm2))
	expect_message(r <- list_to_array(c(nm1, b), list(t1 = Y1, t2 = Y2)), "U\\+0301", class = "lame_unicode_forms")
	expect_identical(dim(r$Y), c(4L, 4L, 2L))
	err = tryCatch(list_to_array(nm1, list(t1 = Y1, t2 = Y2)), error = function(e) e)
	expect_s3_class(err, "lame_bad_actor_names")
	expect_match(conditionMessage(err), "differ only in Unicode form")
	expect_match(conditionMessage(err), "U+0065 U+0301", fixed = TRUE)
	expect_match(conditionMessage(err), "U+00E9", fixed = TRUE)
	# names that differ in more than form are not paired
	expect_no_message(list_to_array(c("José", "Jose", "Ann"), list(t1 = matrix(0, 3, 3, dimnames = list(c("José", "Jose", "Ann"), c("José", "Jose", "Ann"))))))
})

test_that("a covariate with an empty or missing name takes the default name of its place on every route", {
	set.seed(3); n = 10; nm = paste0("a", 1:n)
	mk = function() { m = matrix(rnorm(n * n), n, n, dimnames = list(nm, nm)); diag(m) = NA; m }
	X = array(rnorm(n * n * 2), c(n, n, 2), dimnames = list(nm, nm, c("dist", "")))
	Xr = matrix(rnorm(n * 2), n, 2, dimnames = list(nm, c(NA, "gdp")))
	Xc = matrix(rnorm(n * 2), n, 2, dimnames = list(nm, c("pop", "")))
	Y = mk(); YL = list(t1 = mk(), t2 = mk(), t3 = mk())
	XL = list(t1 = X, t2 = X, t3 = X); XrL = list(t1 = Xr, t2 = Xr, t3 = Xr); XcL = list(t1 = Xc, t2 = Xc, t3 = Xc)
	want = c("Xrow1_row", "gdp_row", "pop_col", "Xcol2_col", "dist_dyad", "Xdyad2_dyad")
	fits = list(
		quiet(ame(Y, Xdyad = X, Xrow = Xr, Xcol = Xc, R = 0, nscan = 20, burn = 5, odens = 1, verbose = FALSE)),
		quiet(lame(YL, Xdyad = XL, Xrow = XrL, Xcol = XcL, R = 0, nscan = 20, burn = 5, odens = 1, verbose = FALSE)),
		quiet(ame(Y, Xdyad = X, Xrow = Xr, Xcol = Xc, R = 0, method = "als")),
		quiet(lame(YL, Xdyad = XL, Xrow = XrL, Xcol = XcL, R = 0, method = "als"))
	)
	for (f in fits) expect_setequal(setdiff(names(coef(f)), "intercept"), want)
})

test_that("lame_als() refuses an unnamed rectangular one-mode panel without a warning first", {
	set.seed(1); YL = lapply(1:3, function(t) matrix(rnorm(48), 6, 8))
	expect_no_warning(expect_error(lame_als(YL, mode = "unipartite", R = 0), "rectangular"))
})

test_that("every fitting function refuses an argument it does not take in the package's words", {
	set.seed(1); n = 8; nm = paste0("a", 1:n)
	Y = matrix(rnorm(n * n), n, n, dimnames = list(nm, nm)); diag(Y) = NA
	YL = list(t1 = Y, t2 = Y, t3 = Y)
	fa = quiet(ame(Y, R = 0, method = "als"))
	for (cl in list(
		quote(lame(YL, foo = 1)), quote(ame_als(Y, foo = 1)), quote(lame_als(YL, foo = 1)),
		quote(ame_als_refit(fa, foo = 1)), quote(ame_als_bootstrap(fa, foo = 1)), quote(lame_parallel(YL, foo = 1)),
		quote(ame(Y, foo = 1)), quote(lame_multi(list(g1 = YL, g2 = YL), foo = 1))
	)) expect_error(eval(cl), "does not take", class = "lame_unused_argument")
	# shortened names still reach the argument they start
	f = quiet(lame(YL, R = 0, nsc = 20, burn = 5, odens = 1, chains = 1L, verbose = FALSE))
	expect_identical(dim(f$BETA)[1L], 20L)
})

test_that("print() of a fit stopped at max_seconds suggests a call that runs as printed", {
	set.seed(1); n = 8; nm = paste0("a", 1:n)
	Y = matrix(rnorm(n * n), n, n, dimnames = list(nm, nm)); diag(Y) = NA
	fit = quiet(lame(list(t1 = Y, t2 = Y, t3 = Y), R = 0, nscan = 60, burn = 10, odens = 1, verbose = FALSE, chains = 2))
	# the state of a run stopped with 20 of its 60 sweeps left in the chain that ran least
	fit$auto_extend$settled = FALSE
	fit$auto_extend$moving = lame:::.lame_chain_stopped_text
	ch = fit[["record"]][["chains"]]
	ch$draws = c(45L, 40L); ch$stopped = TRUE
	fit[["record"]][["chains"]] = ch
	line = grep("lame_resume", capture.output(print(fit)), value = TRUE)
	expect_length(line, 1L)
	cl = regmatches(line, regexpr("lame_resume\\([^)]*\\)", line))
	expect_identical(cl, "lame_resume(fit, nscan_more = 20, max_seconds = Inf)")
	res = quiet(eval(parse(text = cl)))
	expect_s3_class(res, "lame")
})
