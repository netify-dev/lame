# round 10: defects found by driving code that no test had run (entry points and the fast routes)

r10_quiet = function(expr) suppressWarnings(suppressMessages(expr))
r10_print = function(x) {
	out = utils::capture.output(msg <- utils::capture.output(print(x), type = "message"))
	gsub("\\s+", " ", paste(c(out, msg), collapse = " "))
}
# every actor with the same row and column totals
r10_circulant = function() {
	n = 12; v = c(0, 1, 3, 0, 2, 5, 1, 0, 4, 2, 1, 0)
	Y = t(sapply(0:(n - 1), function(i) v[(seq_len(n) - 1 - i) %% n + 1]))
	diag(Y) = NA
	Y
}

test_that("margins that are equal carry no variance in any copy of the prior-scale rule", {
	skip_on_cran()
	Y = r10_circulant()
	expect_identical(lame:::.fast_margin_var(log1p(Y)), 0)
	expect_identical(lame:::.lame_margin_var(c(1, 2, 3), c(1, 2, 3)), 1)
	expect_equal(lame:::.lame_ab_scale(Y + 0.5), lame:::.lame_unit_var(Y + 0.5, "normal"))
	expect_gt(lame:::.ae_uv_prior_scale(Y, "poisson"), 1e-3)
})

test_that("a network whose actors all have the same margins is fitted on every route", {
	skip_on_cran()
	Yc = r10_circulant(); Yn = Yc + 0.5; Yb = 1 * (Yc > 1); diag(Yb) = NA
	an = letters[1:12]
	Yl = lapply(list(Yn, Yn[c(2:12, 1), c(2:12, 1)], Yn), function(y) { dimnames(y) = list(an, an); y })
	# the sampler stopped with "inv(): matrix is singular"
	fl = r10_quiet(lame(Yl, R = 1, nscan = 200, burn = 100, odens = 2, verbose = FALSE, gof = FALSE))
	expect_true(all(is.finite(fl$BETA)))
	# the fast routes pinned the actor variances at 1e-08 and did not settle
	fb = r10_quiet(ame(Yb, family = "binary", R = 0, method = "als", verbose = FALSE))
	expect_gt(fb$VC[["va"]], 0.05)
	fn = suppressMessages(expect_no_warning(ame(Yn, R = 0, method = "als", verbose = FALSE)))
	expect_true(isTRUE(fn$converged))
	fd = r10_quiet(lame(Yl, R = 0, dynamic_ab = TRUE, method = "als", verbose = FALSE))
	expect_gt(fd$VC[["va"]], 0.05)
})

test_that("a directed fast fit with no dyad observed in both directions reports no rho", {
	skip_on_cran()
	n = 20
	for (fam in c("binary", "normal", "poisson")) {
		set.seed(13)
		Y = switch(fam, binary = matrix(rbinom(n * n, 1, 0.3), n), normal = matrix(rnorm(n * n), n), poisson = matrix(rpois(n * n, 2), n))
		Y[lower.tri(Y)] = NA; diag(Y) = NA
		f = r10_quiet(ame(Y, family = fam, R = 0, method = "als", verbose = FALSE))
		expect_true(is.na(f$VC[["rho"]]), info = fam)
		expect_false(isTRUE(f$rho_estimation$identified), info = fam)
		expect_identical(f$rho_estimation$n_pairs, 0L, info = fam)
		expect_identical(f$rho_estimation$reason, "no dyad is observed in both directions", info = fam)
		txt = r10_print(f)
		expect_match(txt, "rho is not reported: no dyad is observed in both directions; simulations draw the two cells of a dyad independently", info = fam)
		expect_no_match(txt, "post hoc moment estimate", info = fam)
		expect_no_error(r10_quiet(summary(f)))
		expect_no_error(r10_quiet(confint(f)))
		# the two cells of a dyad are drawn independently, in every family (R98)
		sim = r10_quiet(simulate(f, nsim = 40, seed = 1))$Y
		expect_length(sim, 40L)
		up = unlist(lapply(sim, function(y) y[upper.tri(y)])); lo = unlist(lapply(sim, function(y) t(y)[upper.tri(y)]))
		expect_true(all(is.finite(up)) && all(is.finite(lo)), info = fam)
		expect_no_error(r10_quiet(gof(f)))
	}
})

test_that("the record of a fast fit whose passes ran out counts the passes of the whole run", {
	skip_on_cran()
	set.seed(19); n = 12; Tt = 4; u = rnorm(n)
	Y = lapply(1:Tt, function(t) { y = outer(u, u) * (1 + t / 4) + matrix(rnorm(n * n), n); diag(y) = NA; y })
	f = r10_quiet(lame(Y, R = 1, dynamic_uv = TRUE, method = "als", als_max_iter = 20, verbose = FALSE))
	il = f$eb$iteration_limit
	expect_false(is.null(il))
	expect_identical(il$iterations, f$eb$passes$passes)
	expect_identical(il$budget, f$eb$passes$budget)
	expect_match(r10_print(f), sprintf("passes ran out \\(%d of at most %d\\)", il$iterations, il$budget))
})

test_that("a fast-route call for a model the route does not fit is refused", {
	skip_on_cran()
	set.seed(2); n = 12
	Y = matrix(rnorm(n * n), n); diag(Y) = NA
	Ys = (Y + t(Y)) / 2
	Yl = lapply(1:3, function(t) { y = matrix(rpois(n * n, 2), n); diag(y) = NA; y })
	cls = "lame_als_model_argument"
	expect_error(ame(Y, rvar = FALSE, method = "als", verbose = FALSE), class = cls)
	expect_error(ame(Y, cvar = FALSE, R = 1, method = "als", verbose = FALSE), class = cls)
	expect_error(ame(Ys, symmetric = TRUE, nvar = FALSE, method = "als", verbose = FALSE), class = cls)
	expect_error(lame(Yl, family = "poisson", cvar = FALSE, method = "als", verbose = FALSE), class = cls)
	expect_error(lame(Yl, family = "poisson", period_exposure = c(1, 2, 1), method = "als", verbose = FALSE), class = cls)
	expect_error(lame(Yl, family = "poisson", dynamic_ab = TRUE, period_exposure = c(1, 2, 1), method = "als", verbose = FALSE), class = cls)
	X = lapply(1:3, function(t) array(rnorm(n * n), c(n, n, 1), dimnames = list(NULL, NULL, "x")))
	expect_error(lame(Yl, Xdyad = X, family = "poisson", dynamic_beta = TRUE, dynamic_beta_per_actor = "row", method = "als", verbose = FALSE), class = cls)
	# the switch that does not belong to the model asked for, and the defaults given by name, change nothing
	notes = character(0)
	f = withCallingHandlers(
		ame(Y, rvar = TRUE, cvar = TRUE, nvar = FALSE, R = 0, method = "als", verbose = FALSE),
		lame_als_ignored_args = function(m) { notes <<- c(notes, conditionMessage(m)); invokeRestart("muffleMessage") },
		message = function(m) invokeRestart("muffleMessage")
	)
	expect_length(notes, 0L)
	expect_s3_class(f, "ame_als")
	expect_identical(lame(Yl, family = "poisson", period_exposure = c(1, 1, 1), R = 0, method = "als", verbose = FALSE)$family, "poisson") |> suppressMessages() |> suppressWarnings()
})

test_that("the notice of sampler settings a fast fit does not use is one sentence in the singular or the plural", {
	skip_on_cran()
	set.seed(2); n = 12
	Y = matrix(rnorm(n * n), n); diag(Y) = NA
	note = function(...) {
		got = NULL
		withCallingHandlers(
			ame(Y, R = 0, method = "als", verbose = FALSE, ...),
			lame_als_ignored_args = function(m) { got <<- gsub("\\s+", " ", conditionMessage(m)); invokeRestart("muffleMessage") },
			message = function(m) invokeRestart("muffleMessage")
		)
		got
	}
	expect_match(note(nscan = 10), "nscan.* is a setting of the sampler and is not used")
	expect_match(note(nscan = 10, burn = 5), "are settings of the sampler and are not used")
	Yl = list(Y, Y + 0.1, Y - 0.1)
	got = NULL
	r10_quiet(withCallingHandlers(
		lame(Yl, R = 0, dynamic_ab = TRUE, method = "als", nscan = 10, verbose = FALSE),
		lame_als_ignored_args = function(m) { got <<- gsub("\\s+", " ", conditionMessage(m)); invokeRestart("muffleMessage") }
	))
	expect_match(got, "nscan.* is a setting of the sampler and is not used")
})

test_that("the dyadic covariates of a newdata are placed by name, with or without the suffix", {
	skip_on_cran()
	want = c("x1_dyad", "x2_dyad")
	expect_identical(lame:::.lame_dyad_slice_index(c("x2", "x1"), want), c(2L, 1L))
	expect_identical(lame:::.lame_dyad_slice_index(c("x2_dyad", "x1_dyad"), want), c(2L, 1L))
	expect_identical(lame:::.lame_dyad_slice_index(NULL, want), 1:2)
	expect_error(lame:::.lame_dyad_slice_index(c("z", "x1"), want), class = "lame_newdata_covariates")
	expect_error(lame:::.lame_dyad_slice_index(c("x1", "x1"), want), class = "lame_newdata_covariates")
	set.seed(6); n = 12; an = paste0("a", 1:n)
	X = array(rnorm(n * n * 2), c(n, n, 2), dimnames = list(an, an, c("x1", "x2")))
	Y = 1 + 2 * X[, , 1] - X[, , 2] + matrix(rnorm(n * n), n); diag(Y) = NA; dimnames(Y) = list(an, an)
	for (route in c("als", "mcmc")) {
		fit = r10_quiet(if (route == "als") ame(Y, Xdyad = X, R = 0, method = "als", verbose = FALSE) else ame(Y, Xdyad = X, R = 0, nscan = 200, burn = 100, odens = 2, verbose = FALSE, gof = FALSE))
		p0 = predict(fit, newdata = X)
		expect_equal(predict(fit, newdata = X[, , 2:1]), p0, tolerance = 1e-12, info = route)
		expect_equal(predict(fit, newdata = unname(X)), p0, tolerance = 1e-12, info = route)
		Xz = X; dimnames(Xz)[[3]] = c("x1", "other")
		expect_error(predict(fit, newdata = Xz), class = "lame_newdata_covariates", info = route)
	}
})

test_that("messages name functions a user can call", {
	skip_on_cran()
	ns = asNamespace("lame")
	named = character(0)
	for (nm in ls(ns, all.names = TRUE)) {
		f = get(nm, envir = ns)
		if (!is.function(f)) next
		txt = paste(deparse(f, width.cutoff = 500L), collapse = "\n")
		named = c(named, regmatches(txt, gregexpr("\\{\\.fn [A-Za-z.][A-Za-z0-9_.]*\\}", txt))[[1]])
	}
	named = unique(sub("^\\{\\.fn ", "", sub("\\}$", "", named)))
	known = function(f) f %in% getNamespaceExports("lame") || exists(f, envir = baseenv()) ||
		exists(f, envir = asNamespace("stats")) || exists(f, envir = asNamespace("utils")) ||
		f %in% c("autoplot", "tidy", "glance", "augment", "loo", "waic", "as_draws", "ggsave", "netify")
	unknown = named[!vapply(named, known, logical(1))]
	expect_identical(unknown, character(0))
	expect_no_match(r10_print(prior_summary(r10_quiet(ame(matrix(c(NA, rnorm(99)), 10), R = 0, nscan = 40, burn = 10, odens = 5, verbose = FALSE, gof = FALSE)))), "rbeta_ab_fc")
})

test_that("every list the package returns reads `$` by the whole name", {
	# the S3 methods the namespace registers (base generics are not in its own methods table)
	s3 = getNamespaceInfo(asNamespace("lame"), "S3methods")
	printed = s3[s3[, 1] == "print", 2]
	exact = s3[s3[, 1] == "$", 2]
	expect_true(length(exact) > 0L && length(printed) > 0L)
	# a class that sits on top of one with the method reads through it
	parent = c(lame = "ame", lame_dynamic_als = "ame_als")
	lacking = setdiff(printed, c(exact, names(parent)[parent %in% exact]))
	expect_identical(lacking, character(0))
	for (k in exact) {
		x = structure(list(alpha_long = 1, beta = 2), class = k)
		expect_null(x$alpha, info = k)
		expect_identical(x$alpha_long, 1, info = k)
	}
})

test_that("the lists the exported functions return read `$` by the whole name", {
	skip_on_cran()
	s3 = getNamespaceInfo(asNamespace("lame"), "S3methods")
	exact = s3[s3[, 1] == "$", 2]
	# the lists the exported functions return carry such a class (R112)
	set.seed(1); y = matrix(rnorm(100), 10); diag(y) = NA
	m = r10_quiet(ame(y, R = 1, nscan = 200, burn = 20, odens = 5, verbose = FALSE, gof = FALSE, chains = 2))
	a = r10_quiet(ame(y, R = 1, method = "als", verbose = FALSE))
	ab = letters[1:3]; yy = matrix(1, 3, 3, dimnames = list(ab, ab)); diag(yy) = NA
	got = list(
		als_start_vals = als_start_vals(a),
		compute_mcmc_diagnostics = r10_quiet(compute_mcmc_diagnostics(m)),
		posterior_options = posterior_options(),
		dynamic_beta_prior_summary = dynamic_beta_prior_summary(4, ndraws = 50, seed = 1),
		procrustes_align = r10_quiet(procrustes_align(NULL, U = array(rnorm(60), c(10, 2, 3)))),
		list_to_array = list_to_array(ab, list(p = yy, q = yy), NULL, NULL, NULL)
	)
	for (f in names(got)) {
		x = got[[f]]
		expect_true(is.list(x) && any(class(x) %in% exact), info = f)
		long = names(unclass(x))[nchar(names(unclass(x))) >= 3L][1]
		short = substr(long, 1L, 2L)
		if (!short %in% names(unclass(x))) expect_null(do.call(`$`, list(x, short)), info = f)
		expect_identical(do.call(`$`, list(x, long)), unclass(x)[[long]], info = f)
	}
	expect_null(got$compute_mcmc_diagnostics$e)
	expect_null(got$als_start_vals$be)
	# a start-value list with its class is taken as start values, as the plain list is
	fs = function(sv) r10_quiet(ame(y, R = 1, start_vals = sv, nscan = 100, burn = 10, odens = 5, verbose = FALSE, gof = FALSE, chains = 1))
	expect_identical(fs(got$als_start_vals)$BETA, fs(unclass(got$als_start_vals))$BETA)
	expect_output(print(got$posterior_options), "save_UV")
})

test_that("the eigenvalue interval of a symmetric fast fit is the gamma one at every rank", {
	skip_on_cran()
	n = 30; set.seed(41)
	u = rnorm(n) * 1.2; u = u - mean(u); v = rnorm(n) * 0.8; v = v - mean(v); v = v - u * sum(u * v) / sum(u^2)
	e = matrix(rnorm(n * n), n); e = (e + t(e)) / sqrt(2)
	Y = -0.3 + outer(u, u) + outer(v, v) + e; diag(Y) = NA; dimnames(Y) = list(paste0("n", 1:n), paste0("n", 1:n))
	fit = r10_quiet(ame(Y, R = 2, symmetric = TRUE, method = "als", verbose = FALSE))
	expect_identical(dim(fit$L_ci), c(2L, 2L))
	expect_true(all(fit$L_ci[, 1] < fit$L & fit$L < fit$L_ci[, 2]))
	for (k in 1:2) {
		# a gamma with the stored sd and upper end point has the stored lower end point
		far = max(abs(fit$L_ci[k, ])); near = min(abs(fit$L_ci[k, ])); s = fit$L_sd[k]
		shape = uniroot(function(a) qgamma(0.975, a) / sqrt(a) - far / s, c(1e-6, 1e10), tol = 1e-12)$root
		expect_equal(qgamma(0.025, shape) * s / sqrt(shape), near, tolerance = 1e-6, info = k)
	}
	lv = lame:::.ae_eigen_interval_level
	q = qgamma(c(0.025, 0.975), shape = 25, scale = 0.2)
	expect_equal(lv(q[1], q[2], 1, 0.8), qgamma(c(0.1, 0.9), shape = 25, scale = 0.2), tolerance = 1e-7)
	expect_equal(lv(-q[2], -q[1], 1, 0.8), -rev(qgamma(c(0.1, 0.9), shape = 25, scale = 0.2)), tolerance = 1e-7)
	expect_identical(lv(q[1], q[2], 1, 0.95), q)
	expect_equal(lv(-1, 3, 1, 0.5), 1 + c(-2, 2) * qnorm(0.75) / qnorm(0.975))
})

test_that("a bootstrap reports the fit's errors for the actor effects and the eigenvalues", {
	skip_on_cran()
	n = 16; set.seed(43)
	a = rnorm(n) * 0.7; u = rnorm(n); u = u - mean(u)
	e = matrix(rnorm(n * n), n); es = (e + t(e)) / sqrt(2)
	nm = paste0("n", 1:n)
	Ys = outer(a, a, "+") + outer(u, u) + es; diag(Ys) = NA; dimnames(Ys) = list(nm, nm)
	Yd = outer(a, rev(a), "+") + e; diag(Yd) = NA; dimnames(Yd) = list(nm, nm)
	fs = r10_quiet(ame(Ys, R = 1, symmetric = TRUE, method = "als", verbose = FALSE))
	fd = r10_quiet(ame(Yd, R = 0, method = "als", verbose = FALSE))
	bs = r10_quiet(ame_als_bootstrap(fs, R = 40, type = "parametric", seed = 1, verbose = FALSE))
	bd = r10_quiet(ame_als_bootstrap(fd, R = 40, type = "parametric", seed = 1, verbose = FALSE))
	z = qnorm(0.975)
	# eigenvalues: the interval and sd of the fit, at the level asked
	expect_equal(unname(confint(bs, which = "L")), unname(fs$L_ci), tolerance = 1e-12)
	expect_equal(as.numeric(bs$se_L), as.numeric(fs$L_sd), tolerance = 1e-12)
	half = confint(bs, which = "L", level = 0.5)
	expect_true(all(fs$L_ci[, 1] < half[, 1] & half[, 1] < half[, 2] & half[, 2] < fs$L_ci[, 2]))
	# actor effects: centred on the estimate with the fit's sd, although every replicate drew its own effects
	for (case in list(list(bs, fs, "a"), list(bd, fd, "a"), list(bd, fd, "b"))) {
		ci = confint(case[[1]], which = case[[3]]); est = as.numeric(case[[2]][[case[[3]]]]); s = as.numeric(case[[2]][[paste0(case[[3]], "_sd")]])
		expect_equal(unname(rowMeans(ci)), est, tolerance = 1e-10, info = case[[3]])
		expect_equal(unname(ci[, 2] - ci[, 1]) / 2, z * s, tolerance = 1e-10, info = case[[3]])
		expect_equal(as.numeric(case[[1]][[paste0("se_", case[[3]])]]), s, tolerance = 1e-12, info = case[[3]])
	}
	src = bs$se_source
	expect_true(all(c("a", "L") %in% src$parameter[src$kind == "effects" & src$source == "analytic"]))
	expect_true(all(c("a", "b") %in% bd$se_source$parameter[bd$se_source$kind == "effects"]))
	expect_match(r10_print(summary(bs)), "draws the actor effects afresh")
	expect_no_match(r10_print(summary(bs)), "boot SE")
})
