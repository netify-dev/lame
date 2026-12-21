# round 12: what the second break-it review of the frozen candidate found

test_that("extra arguments are refused by every function that takes dots", {
	skip_on_cran()
	# a function that takes `...` reads it: it forwards the arguments, or refuses them
	ns = asNamespace("lame")
	uses = function(b, what) {
		if (is.symbol(b)) return(identical(b, what))
		if (is.call(b) || is.pairlist(b) || is.expression(b)) return(any(vapply(as.list(b), function(z) if (missing(z)) FALSE else uses(z, what), logical(1))))
		FALSE
	}
	s3 = getNamespaceInfo(ns, "S3methods")
	pub = union(getNamespaceExports(ns), paste0(s3[, 1], ".", s3[, 2]))
	silent = character()
	for (nm in sort(pub)) {
		f = get0(nm, envir = ns, inherits = FALSE)
		if (!is.function(f) || !"..." %in% names(formals(f))) next
		# a method that refuses every call (what belongs to one panel of a multi-panel fit) takes nothing
		if (uses(body(f), quote(.lame_multi_per_panel))) next
		if (!uses(body(f), quote(...)) && !uses(body(f), quote(UseMethod))) silent = c(silent, nm)
	}
	expect_identical(silent, character())
	set.seed(3); n = 12; Y = matrix(rnorm(n * n), n); diag(Y) = NA
	fm = suppressMessages(ame(Y, R = 1, nscan = 200, burn = 20, odens = 2, verbose = FALSE, chains = 1))
	for (call in list(quote(predict(fm, foo = 1)), quote(simulate(fm, foo = 1)), quote(vcov(fm, foo = 1)), quote(coef(fm, foo = 1)),
		quote(fitted(fm, foo = 1)), quote(residuals(fm, foo = 1)), quote(confint(fm, foo = 1)), quote(tidy(fm, foo = 1)),
		quote(print(fm, foo = 1)), quote(ame(Y, foo = 1)))) {
		e = tryCatch(eval(call), error = function(e) e)
		expect_s3_class(e, "lame_unused_argument")
		expect_s3_class(e, "lame_error")
		# the refusal is reported from the function the user called
		expect_identical(as.character(conditionCall(e)[[1L]]), as.character(call[[1L]]), info = deparse(call))
	}
	expect_error(gof_plot(fm, foo = 1), class = "lame_plot_argument")
	expect_error(ame(Y, dynamic_ab = TRUE), "lame\\(\\)")
})

test_that("the print line of extended chains says whether the kept draws are settled", {
	skip_on_cran()
	rec = list(extensions = 1L, discarded_sweeps = 1000, triggers = list("chain 1: uv_rms 1.2"), settled = TRUE)
	ln = lame:::.lame_chain_print_line(rec)
	expect_match(ln[1], "extended 1 time .* while uv_rms was still moving; the kept draws are settled\\.")
	expect_false(any(grepl("not settled", ln, ignore.case = TRUE)))
	rec$settled = FALSE; rec$moving = "uv_rms"
	ln = lame:::.lame_chain_print_line(rec)
	expect_match(ln[1], "while uv_rms was still moving\\. Not settled")
})

test_that("an exactly symmetric network under the directed model", {
	skip_on_cran()
	set.seed(1); n = 14; Y = matrix(rnorm(n * n), n); Y[lower.tri(Y)] = t(Y)[lower.tri(Y)]; diag(Y) = NA
	# normal with a dyadic correlation: refused with the cure, and no message announces a fit first
	msgs = character()
	e = tryCatch(withCallingHandlers(ame(Y, nscan = 100, burn = 10, odens = 2, verbose = FALSE, chains = 1),
		message = function(m) {msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage")}), error = function(e) e)
	expect_s3_class(e, "lame_improper_normal_reciprocity")
	expect_match(conditionMessage(e), "symmetric = TRUE")
	expect_false(any(grepl("exactly symmetric", msgs)))
	# binary, and normal without the correlation: fitted, with the message
	expect_message(fb <- ame((Y > 0) * 1, family = "binary", nscan = 100, burn = 10, odens = 2, verbose = FALSE, chains = 1), "exactly symmetric")
	expect_s3_class(fb, "ame")
	expect_message(fn <- ame(Y, dcor = FALSE, nscan = 100, burn = 10, odens = 2, verbose = FALSE, chains = 1), "exactly symmetric")
	expect_s3_class(fn, "ame")
})

test_that("etaab is read by the one-mode sampler", {
	skip_on_cran()
	set.seed(1); n = 14; Y = matrix(rnorm(n * n), n); diag(Y) = NA
	f = function(p) suppressMessages(ame(Y, prior = p, nscan = 200, burn = 20, odens = 2, verbose = FALSE, chains = 1))$VC
	a = f(list()); b = f(list(etaab = 500)); cc = f(list(eta0 = 500))
	expect_false(identical(a, b))
	expect_identical(b, cc)
	# with both given, etaab is the one used
	expect_identical(f(list(eta0 = 3, etaab = 500)), b)
})

test_that("simulate() and predict() of one network ask for every fitted actor", {
	skip_on_cran()
	set.seed(1); n = 14; ids = sprintf("a%02d", 1:n)
	Y = matrix(rnorm(n * n), n, dimnames = list(ids, ids)); diag(Y) = NA
	Xd = array(rnorm(n * n), c(n, n, 1), dimnames = list(ids, ids, "x"))
	f = suppressMessages(ame(Y, Xdyad = Xd, nscan = 200, burn = 20, odens = 2, verbose = FALSE, chains = 1))
	Xm = Xd[-1, -1, , drop = FALSE]
	expect_error(predict(f, newdata = Xm), class = "lame_covariate_actors")
	expect_error(simulate(f, nsim = 1, newdata = list(Xdyad = Xm)), class = "lame_covariate_actors")
	# the whole set in another order is read by name
	o = rev(ids); s1 = simulate(f, nsim = 1, seed = 4, newdata = list(Xdyad = Xd[o, o, , drop = FALSE])); s0 = simulate(f, nsim = 1, seed = 4, newdata = list(Xdyad = Xd))
	expect_equal(s1$Y[[1]], s0$Y[[1]])
	# covariates of another size without names
	Xu = Xm; dimnames(Xu) = NULL
	expect_error(predict(f, newdata = Xu), class = "lame_covariate_actors")
	expect_error(simulate(f, nsim = 1, newdata = list(Xdyad = Xu)), class = "lame_newdata_actors")
	# the fast route gives the same class
	fa = suppressMessages(ame(Y, Xdyad = Xd, method = "als", verbose = FALSE))
	expect_error(predict(fa, newdata = Xu), class = "lame_covariate_actors")
	# a matrix is read as one dyadic covariate
	f2 = suppressMessages(ame(Y, Xdyad = Xd[, , 1], nscan = 100, burn = 10, odens = 2, verbose = FALSE, chains = 1))
	expect_length(grep("_dyad$", colnames(f2$BETA)), 1L)
})

test_that("a reciprocity the fast fit does not report has no interval and one statement", {
	skip_on_cran()
	set.seed(44); n = 16; Y = matrix(rpois(n * n, exp(0.3)), n); diag(Y) = NA
	f = suppressMessages(suppressWarnings(ame_als(Y, R = 0, family = "poisson", verbose = FALSE, bootstrap = 40, bootstrap_seed = 1)))
	note = lame:::.ae_rho_not_estimated_text(f)
	expect_false(is.null(note))
	expect_null(f$rho)
	ci = confint(f, which = "vc")
	if ("rho" %in% rownames(ci)) expect_true(all(is.na(ci["rho", ])))
	expect_true("rho" %in% f$bootstrap$withheld$parameter)
	out = capture.output(summary(f), type = "message"); out = c(out, capture.output(summary(f)))
	expect_true(any(grepl("rho is not reported", out)))
	# a panel with moving effects: the summary does not print the correlation it withholds
	set.seed(22); N = 14; Yp = lapply(1:4, function(t) {y = matrix(rpois(N * N, exp(0.2)), N); diag(y) = NA; y})
	fd = suppressMessages(suppressWarnings(lame(Yp, family = "poisson", R = 0, method = "als", dynamic_ab = TRUE, verbose = FALSE)))
	s = c(capture.output(summary(fd), type = "message"), capture.output(summary(fd)))
	if (!is.null(lame:::.ae_rho_not_estimated_text(fd))) expect_false(any(grepl("Dyadic correlation: rho =", s)))
	else expect_false(any(grepl("rho is not reported", s)))
})

test_that("the summary of a panel fit says what its intercept is", {
	skip_on_cran()
	set.seed(5); n = 12; Y = lapply(1:2, function(t) {y = matrix(rnorm(n * n), n); diag(y) = NA; y})
	f = suppressMessages(lame(Y, R = 0, nscan = 200, burn = 20, odens = 2, verbose = FALSE, chains = 1))
	s = c(capture.output(summary(f), type = "message"), capture.output(summary(f)))
	expect_true(any(grepl("mean zero over the observed actors", s)))
})

test_that("messages of a fast fit name one objective and the right authors", {
	skip_on_cran()
	set.seed(3); n = 14; Y = matrix(rnorm(n * n), n); diag(Y) = NA
	msgs = character()
	f = withCallingHandlers(ame_als(Y, R = 1, verbose = TRUE), message = function(m) {msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage")})
	expect_false(any(grepl("objective =", msgs)))
	s = c(capture.output(print(f), type = "message"), capture.output(print(f)), capture.output(summary(f), type = "message"), capture.output(summary(f)))
	expect_false(any(grepl("Hoff & Minhas", s)))
})

test_that("the sampler's compiled entry stops on a start of the wrong size", {
	skip_on_cran()
	set.seed(3); n = 12; Y = matrix(rnorm(n * n), n); diag(Y) = NA
	fl = suppressMessages(lame(list(Y, Y), R = 0, nscan = 100, burn = 10, odens = 2, verbose = FALSE, chains = 1))
	# with the check of the start values in r taken away, the size reaches the compiled entry, which stops
	testthat::local_mocked_bindings(.lame_start_vals_model = function(sv, ...) sv, .package = "lame")
	expect_error(ame(Y, nscan = 100, burn = 10, odens = 2, verbose = FALSE, chains = 1, start_vals = fl$start_vals), "size of the model")
})

test_that("a missing step given as an all-NA network is fitted by the dynamic fast route", {
	skip_on_cran()
	set.seed(3); n = 14; ids = sprintf("a%02d", 1:n)
	mk = function() {y = matrix(rnorm(n * n), n, dimnames = list(ids, ids)); diag(y) = NA; y}
	Y = list(t1 = mk(), t2 = mk(), t4 = mk(), t5 = mk())
	e = tryCatch(lame(Y, R = 0, method = "als", dynamic_ab = TRUE, time_index = c(1, 2, 4, 5), verbose = FALSE), error = function(e) e)
	expect_s3_class(e, "lame_als_model_argument")
	expect_match(conditionMessage(e), "at each missing step", fixed = TRUE)
	Yg = c(Y[1:2], list(t3 = matrix(NA_real_, n, n, dimnames = list(ids, ids))), Y[3:4])
	f = suppressMessages(lame(Yg, R = 0, method = "als", dynamic_ab = TRUE, verbose = FALSE))
	expect_s3_class(f, "lame_als")
	expect_length(f$YPM, 5L)
	expect_true(all(is.finite(unlist(coef(f)))))
})
