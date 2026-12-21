# round 13, lane A: what the third review of the candidate found in the methods and the printed text

r13a_q = function(e) suppressWarnings(suppressMessages(e))
r13a_out = function(e) gsub("[[:space:]]+", " ", paste(utils::capture.output(e), collapse = " "))
r13a_fits = local({
	cache = NULL
	function() {
		if (!is.null(cache)) return(cache)
		set.seed(13); n = 14
		Y = matrix(rnorm(n * n), n, dimnames = list(paste0("a", 1:n), paste0("a", 1:n))); diag(Y) = NA
		X = array(rnorm(n * n), c(n, n, 1), dimnames = list(rownames(Y), colnames(Y), "x"))
		Yl = lapply(1:3, function(t) { y = Y + matrix(rnorm(n * n, sd = 0.5), n); diag(y) = NA; y })
		names(Yl) = paste0("t", 1:3)
		Xl = setNames(rep(list(X), 3), names(Yl))
		Yp = matrix(rpois(n * n, 2), n, dimnames = dimnames(Y)); diag(Yp) = NA
		cache <<- list(
			Y = Y, X = X, Yl = Yl, Xl = Xl,
			mc = r13a_q(ame(Y, Xdyad = X, R = 1, nscan = 200, burn = 20, odens = 2, verbose = FALSE, plot = FALSE, gof = FALSE, chains = 1)),
			als = r13a_q(ame(Y, Xdyad = X, R = 1, method = "als", verbose = FALSE)),
			dyn = r13a_q(lame(Yl, Xdyad = Xl, R = 1, method = "als", dynamic_ab = TRUE, verbose = FALSE)),
			pan = r13a_q(lame(Yl, Xdyad = Xl, R = 1, nscan = 200, burn = 20, odens = 2, verbose = FALSE, plot = FALSE, chains = 1)),
			fl = r13a_q(lame(Yl, Xdyad = Xl, R = 1, method = "als", verbose = FALSE)),
			boot = r13a_q(ame(Yp, R = 1, family = "poisson", method = "als", bootstrap = 40, verbose = FALSE))$bootstrap
		)
		cache
	}
})

test_that("print and summary take digits, tidy takes conf.int and conf.level, fit prints take compact", {
	skip_on_cran()
	s3 = getNamespaceInfo(asNamespace("lame"), "S3methods")
	fun = function(i) get(s3[i, 3], envir = asNamespace("lame"))
	fit_classes = c("ame", "lame", "ame_als", "lame_als", "lame_dynamic_als", "lame_multi")
	for (i in seq_len(nrow(s3))) {
		g = s3[i, 1]; cls = s3[i, 2]; fm = names(formals(fun(i)))
		# a list of figure pages prints figures, no numbers
		if (g %in% c("print", "summary") && cls != "lame_figure_pages") expect_true("digits" %in% fm, info = s3[i, 3])
		# the default hands an object of another package to that package's generic
		if (g == "tidy" && cls != "default") expect_true(all(c("conf.int", "conf.level") %in% fm), info = s3[i, 3])
		# a fit class without a print method of its own inherits one that takes compact
		if (g == "print" && cls %in% fit_classes) expect_true("compact" %in% fm, info = s3[i, 3])
	}
	# lame_als fits print through the ame_als method
	expect_true("compact" %in% names(formals(getS3method("print", "ame_als"))))
})

test_that("the ordinary idioms work and change the output on every kind of fit", {
	skip_on_cran()
	f = r13a_fits()
	for (k in c("mc", "als", "dyn", "pan", "fl")) {
		x = f[[k]]
		# digits changes the printed numbers, in print, in summary and carried by summary to its print
		expect_false(identical(r13a_out(print(x, digits = 2)), r13a_out(print(x, digits = 6))), info = k)
		expect_false(identical(r13a_out(print(summary(x, digits = 2))), r13a_out(print(summary(x, digits = 6)))), info = k)
		expect_identical(r13a_out(print(summary(x, digits = 2))), r13a_out(print(summary(x), digits = 2)), info = k)
		# compact is taken; a fit with one form prints it under both values
		expect_no_error(r13a_out(print(x, compact = TRUE)))
		if (k != "pan") expect_identical(r13a_out(print(x, compact = TRUE)), r13a_out(print(x, compact = FALSE)), info = k)
		# tidy: conf.int drops the interval, conf.level moves it
		t95 = tidy(x); t90 = tidy(x, conf.int = TRUE, conf.level = 0.9); t0 = tidy(x, conf.int = FALSE)
		expect_false("conf.low" %in% names(t0), info = k)
		expect_true(all(t90$conf.low >= t95$conf.low - 1e-12) && any(t90$conf.low > t95$conf.low), info = k)
		# any other argument is refused, and the refusal says what the method takes
		e = tryCatch(tidy(x, effects = "fixed"), error = function(e) e)
		expect_s3_class(e, "lame_unused_argument")
		expect_match(conditionMessage(e), "conf.int", fixed = TRUE, info = k)
		e = tryCatch(print(x, foo = 1), error = function(e) e)
		expect_s3_class(e, "lame_unused_argument")
		expect_match(conditionMessage(e), "digits", fixed = TRUE, info = k)
	}
	b = f$boot
	expect_false(identical(r13a_out(print(summary(b), digits = 2)), r13a_out(print(summary(b), digits = 6))))
	expect_identical(r13a_out(print(summary(b, digits = 2))), r13a_out(print(summary(b), digits = 2)))
	expect_false(identical(r13a_out(print(b, digits = 2)), r13a_out(print(b, digits = 6))))
	t95 = tidy(b); t90 = tidy(b, conf.int = TRUE, conf.level = 0.9)
	expect_true(any(t90$conf.low != t95$conf.low))
	expect_false("conf.low" %in% names(tidy(b, conf.int = FALSE)))
	e = tryCatch(summary(b, foo = 1), error = function(e) e)
	expect_s3_class(e, "lame_unused_argument")
	expect_match(conditionMessage(e), "digits", fixed = TRUE)
})

test_that("print and summary say the same of the intercept on every route", {
	skip_on_cran()
	f = r13a_fits()
	obs = "mean zero over the observed actors"
	for (k in c("pan", "fl", "dyn")) {
		expect_match(r13a_out(print(f[[k]])), obs, fixed = TRUE, info = k)
		expect_match(r13a_out(print(summary(f[[k]]))), obs, fixed = TRUE, info = k)
		expect_identical(summary(f[[k]])$intercept_level, "observed")
	}
	for (k in c("mc", "als")) {
		p = r13a_out(print(f[[k]])); s = r13a_out(print(summary(f[[k]])))
		expect_false(grepl(obs, p, fixed = TRUE) || grepl(obs, s, fixed = TRUE), info = k)
		expect_identical(summary(f[[k]])$intercept_level, "population")
		expect_identical(f[[k]]$intercept_level, "population")
	}
	# the sentence comes from the one helper, for the fit and its summary alike
	for (k in c("mc", "als", "pan", "fl", "dyn")) {
		expect_identical(lame:::.lame_intercept_sentence(f[[k]]), lame:::.lame_intercept_sentence(summary(f[[k]])), info = k)
	}
})

test_that("a sampler fit reports the posterior mean of its hyperparameter draws in print, summary and fields", {
	skip_on_cran()
	f = r13a_fits()
	fit = r13a_q(lame(f$Yl, Xdyad = f$Xl, R = 0, dynamic_beta = TRUE, nscan = 200, burn = 20, odens = 2, verbose = FALSE, plot = FALSE, chains = 1))
	expect_equal(fit$rho_beta, colMeans(fit$RHO_BETA))
	expect_equal(fit$sigma_beta, colMeans(fit$SIGMA_BETA))
	expect_equal(fit$mu_beta, colMeans(fit$MU_BETA))
	p = r13a_out(print(fit))
	# each coefficient block by name, as summary() and the field give them
	rb = colMeans(lame:::.lame_rho_beta_ar1(fit))
	expect_true(length(rb) > 1L)
	for (k in names(rb)) expect_match(p, sprintf("%s %.3f [", k, rb[[k]]), fixed = TRUE)
	for (k in colnames(fit$MU_BETA)) expect_match(p, sprintf("mu_beta[%s]: %.3f", k, mean(fit$MU_BETA[, k])), fixed = TRUE)
	s = summary(fit)
	expect_equal(unname(s$rho_beta), unname(colMeans(lame:::.lame_rho_beta_ar1(fit))))
	expect_equal(unname(s$mu_beta[, "mean"]), unname(colMeans(fit$MU_BETA)))
})

r13a_more = local({
	cache = NULL
	function() {
		if (!is.null(cache)) return(cache)
		f = r13a_fits(); set.seed(31); n = 14; m = 10
		S = matrix(rnorm(n * n), n); S = (S + t(S)) / 2; diag(S) = NA; dimnames(S) = dimnames(f$Y)
		XS = f$X; XS[, , 1] = (XS[, , 1] + t(XS[, , 1])) / 2
		Sl = lapply(1:2, function(t) { s = S + 0; s[upper.tri(s)] = s[upper.tri(s)] + rnorm(sum(upper.tri(s)), sd = 0.3); s[lower.tri(s)] = t(s)[lower.tri(s)]; s })
		names(Sl) = c("t1", "t2")
		B = matrix(rnorm(n * m), n, m, dimnames = list(paste0("r", 1:n), paste0("c", 1:m)))
		XB = array(rnorm(n * m), c(n, m, 1), dimnames = list(rownames(B), colnames(B), "x"))
		mc = function(...) r13a_q(ame(..., nscan = 100, burn = 20, odens = 2, verbose = FALSE, plot = FALSE, gof = FALSE, chains = 1))
		cache <<- list(
			sym_mc = mc(S, Xdyad = XS, R = 1, symmetric = TRUE),
			sym_als = r13a_q(ame(S, Xdyad = XS, R = 1, symmetric = TRUE, method = "als")),
			sym_pan = r13a_q(lame(Sl, Xdyad = list(t1 = XS, t2 = XS), R = 1, symmetric = TRUE, nscan = 100, burn = 20, odens = 2, verbose = FALSE, plot = FALSE, chains = 1)),
			sym_fl = r13a_q(lame(Sl, Xdyad = list(t1 = XS, t2 = XS), R = 1, symmetric = TRUE, method = "als", verbose = FALSE)),
			bip_mc = mc(B, Xdyad = XB, R = 1, mode = "bipartite"),
			bip_als = r13a_q(ame(B, Xdyad = XB, R = 1, mode = "bipartite", method = "als")),
			noint = mc(f$Y, Xdyad = f$X, R = 0, intercept = FALSE)
		)
		cache
	}
})

test_that("the model line of summary() lists exactly the terms of the fit", {
	skip_on_cran()
	fits = c(r13a_fits()[c("mc", "als", "dyn", "pan", "fl")], r13a_more())
	for (k in names(fits)) {
		x = fits[[k]]
		cn = if (length(dim(x$BETA)) >= 2L) dimnames(x$BETA)[[2L]] else names(x$coefficients)
		line = lame:::format_ame_call(x)
		expect_match(r13a_out(print(summary(x))), substr(line, 1, 30), fixed = TRUE, info = k)
		rhs = sub(", family = '.*'$", "", sub("^Y ~ ", "", line))
		terms = strsplit(rhs, " + ", fixed = TRUE)[[1]]
		expect_identical("intercept" %in% terms, "intercept" %in% cn, info = k)
		for (v in grep("_dyad$", cn, value = TRUE)) expect_true(paste0("dyad(", sub("_dyad$", "", v), ")") %in% terms, info = k)
		expect_false(grepl("'", rhs, fixed = TRUE), info = k)
		sym = isTRUE(x$symmetric)
		expect_identical(any(c("b[j]", "b[j,t]") %in% terms), !sym, info = k)
		expect_identical(any(grepl("rho", terms)), !sym && !identical(x$mode, "bipartite"), info = k)
	}
})

test_that("a symmetric fit names its nodal effects in every text", {
	skip_on_cran()
	m = r13a_more()
	for (k in c("sym_mc", "sym_als", "sym_pan", "sym_fl")) {
		out = paste(r13a_out(print(m[[k]])), r13a_out(print(summary(m[[k]]))))
		expect_false(grepl("sender|receiver|Row/|Column/", out), info = k)
	}
	expect_match(r13a_out(print(m$sym_mc)), "Nodal effects: enabled", fixed = TRUE)
	expect_false(grepl("Dyadic correlation", r13a_out(print(m$sym_mc)), fixed = TRUE))
	p = ab_plot(m$sym_als)
	expect_identical(unique(as.character(p$data$effect)), "Actor")
	# a directed fit keeps its sender and receiver effects
	expect_match(r13a_out(print(r13a_fits()$mc)), "Row/sender effects: enabled", fixed = TRUE)
})

test_that("update() reruns a bootstrap, or names the cure for one made inside its fit", {
	skip_on_cran()
	set.seed(1); n = 14; Yp = matrix(rpois(n * n, 2), n); diag(Yp) = NA
	fit = r13a_q(ame(Yp, R = 0, family = "poisson", method = "als", verbose = FALSE))
	b = r13a_q(ame_als_bootstrap(fit, R = 40, seed = 1, verbose = FALSE))
	b2 = r13a_q(update(b, R = 41, seed = 2))
	expect_s3_class(b2, "boot_ame")
	expect_identical(b2$n_total, 41L)
	cl = update(b, type = "block", evaluate = FALSE)
	expect_identical(cl$type, "block")
	expect_identical(cl$R, 40)
	# a bootstrap made inside a function is rerun there
	g = function() { fit2 = fit; bb = r13a_q(ame_als_bootstrap(fit2, R = 40, verbose = FALSE)); r13a_q(update(bb, R = 42)) }
	expect_identical(g()$n_total, 42L)
	expect_error(update(b, foo = 1), class = "lame_unused_argument")
	fb = r13a_q(ame(Yp, R = 0, family = "poisson", method = "als", bootstrap = 40, verbose = FALSE))
	e = tryCatch(update(fb$bootstrap, R = 50), error = function(e) e)
	expect_s3_class(e, "lame_update_bootstrap")
	expect_match(conditionMessage(e), "update(fit, bootstrap = N)", fixed = TRUE)
	# R238: what a bootstrap does not hold is refused by class, naming the fit; its replicates are its draws
	for (g in list(nobs, predict, simulate, logLik, latent_positions)) {
		expect_error(g(b), class = "lame_boot_no_fitted")
	}
	expect_identical(dim(as_draws(b)), dim(b$coefs))
})
