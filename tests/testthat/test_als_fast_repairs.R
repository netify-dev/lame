skip_on_cran()

library(lame)

# the fast route's multistart, effect-covariance hyperprior and coefficient prior

# a directed binary network with a node covariate f and the dyadic covariate same_f, effects and
# an optional product; `empty_ff` removes every tie among the actors with f = 1 (a covariate block
# without a tie, quasi-separation of the coefficients)
repair_net = function(n = 30, seed = 1, mu = -1.2, R = 0, empty_ff = FALSE) {
	set.seed(seed)
	nm = sprintf("a%02d", seq_len(n))
	f = rep(0:1, length.out = n)
	same = outer(f, f, "==") * 1
	a = rnorm(n, 0, 0.5); b = rnorm(n, 0, 0.5)
	O = if (R > 0) tcrossprod(matrix(rnorm(n * R, 0, 0.7), n), matrix(rnorm(n * R, 0, 0.7), n)) else 0
	eta = mu + 0.4 * same - 0.3 * outer(f, rep(1, n)) + outer(a, b, "+") + O
	Y = 1 * (eta + matrix(rnorm(n * n), n) > 0)
	diag(Y) = NA
	if (empty_ff) Y[f == 1, f == 1][is.finite(Y[f == 1, f == 1])] = 0
	dimnames(Y) = dimnames(same) = list(nm, nm)
	X = array(same, c(n, n, 1), dimnames = list(nm, nm, "same_f"))
	W = matrix(f, n, 1, dimnames = list(nm, "f"))
	list(Y = Y, Xdyad = X, Xrow = W, Xcol = W)
}

test_that("a full multistart compares the starts at their modes and refines only the kept one", {
	d = repair_net(n = 24, seed = 3, mu = -0.6, R = 1)
	cnt = new.env(); cnt$n = 0L
	bump = function() cnt$n = cnt$n + 1L
	trace(".ae_mf_stage", tracer = bquote(.(bump)()), where = asNamespace("lame"), print = FALSE)
	on.exit(untrace(".ae_mf_stage", where = asNamespace("lame")), add = TRUE)
	fit = suppressWarnings(
		ame_als(d$Y, Xdyad = d$Xdyad, family = "binary", R = 1, multistart = "full", verbose = FALSE, seed = 11)
	)
	expect_true(fit$converged)
	expect_identical(cnt$n, 1L)
	# the kept start has the best criterion among the converged modes and reports the fit's coefficients;
	# the other starts report their modes, which here are one optimum
	v = fit$multistart_sse
	sel = fit$multistart_selected
	expect_identical(sel, which.min(ifelse(fit$multistart_converged, v, Inf)))
	expect_equal(unname(fit$multistart_coefficients[sel, ]), unname(coef(fit)))
	expect_equal(fit$multistart_distance[sel], 0)
	expect_lt(max(apply(fit$multistart_coefficients[-sel, , drop = FALSE], 2, function(z) diff(range(z)))), 1e-3)
})

test_that("the hyperprior weight moves smoothly with the size of the network", {
	w = function(eta0, n) lame:::.ae_eb_prior_weight(eta0, n)
	for (eta0 in c(5, 20, 60)) {
		v = vapply(seq(1, 120, by = 0.25), w, numeric(1), eta0 = eta0)
		expect_true(all(diff(v) <= 1e-12))
		expect_true(all(v >= 1 & v <= eta0))
		# no step: neighbouring sizes a quarter actor apart differ by little
		expect_lt(max(abs(diff(v))), 0.06 * (eta0 - 1))
	}
	# a small network keeps about the sampler's weight, a large one takes about one actor
	expect_gt(w(20, 4), 0.9 * 20)
	expect_gt(w(20, 16), 0.9 * 20)
	expect_lt(w(60, 85), 0.1 * 60)
	expect_lt(w(60, 170), 1.3)
})

test_that("the hyperprior is read from every period and a held-out share of the cells barely moves its weight", {
	set.seed(5)
	n = 60; Tt = 3
	Y = array(rbinom(n * n * Tt, 1, rep(c(0.02, 0.08, 0.15), each = n * n)), c(n, n, Tt))
	for (t in seq_len(Tt)) diag(Y[, , t]) = NA
	h = lame:::.ae_eb_hyperprior(Y, FALSE)
	h1 = lame:::.ae_eb_hyperprior(Y[, , 1, drop = FALSE], FALSE)
	expect_false(isTRUE(all.equal(h$eta0, h1$eta0)))
	Ym = Y
	idx = sample(which(is.finite(Y)), round(0.15 * sum(is.finite(Y))))
	Ym[idx] = NA
	hm = lame:::.ae_eb_hyperprior(Ym, FALSE)
	w = lame:::.ae_eb_prior_weight(h$eta0, n / 2); wm = lame:::.ae_eb_prior_weight(hm$eta0, n / 2)
	expect_lt(abs(w - wm), 0.05 * w)
})

test_that("8-actor binary networks keep a proper effect covariance and fit", {
	for (s in 1:8) {
		set.seed(100 + s)
		n = 8
		Y = matrix(rbinom(n * n, 1, 0.3), n, n); diag(Y) = NA
		dimnames(Y) = list(letters[1:n], letters[1:n])
		fit = suppressWarnings(ame_als(Y, family = "binary", R = 0, verbose = FALSE))
		expect_true(fit$converged)
		expect_true(all(is.finite(coef(fit))))
		vc = fit$VC[c("va", "vb")]
		expect_true(all(is.finite(vc) & vc > 0))
		expect_gt(fit$eb$eta0, 2)
	}
})

test_that("a covariate block without a tie gives finite coefficients under the coefficient prior", {
	for (R in c(0, 2)) {
		d = repair_net(n = 30, seed = 8, mu = -1.5, empty_ff = TRUE)
		fit = suppressWarnings(ame_als(
			d$Y,
			Xdyad = d$Xdyad,
			Xrow = d$Xrow,
			Xcol = d$Xcol,
			family = "binary",
			R = R,
			multistart = if (R > 0) "full" else "none",
			verbose = FALSE,
			seed = 7886
		))
		expect_true(fit$converged)
		expect_true(all(is.finite(coef(fit))))
		expect_true(all(is.finite(sqrt(diag(vcov(fit))))))
	}
})

test_that("the coefficient prior is the sampler's Zellner prior of unit information and moves a well-informed slope by little", {
	d = repair_net(n = 40, seed = 2, mu = -0.3)
	fit = suppressWarnings(ame_als(d$Y, Xdyad = d$Xdyad, family = "binary", R = 0, verbose = FALSE))
	cp = fit$eb$coef_prior
	expect_true(is.list(cp) && is.matrix(cp$th))
	# slope: precision X'X / (T n^2) of the centred design (weight 1); the intercept flat
	x = d$Xdyad[, , 1][is.finite(d$Y)]
	A = matrix(c(1, 0, -mean(x), 1), 2)
	Pc = crossprod(A, cp$th %*% A)
	expect_equal(lame:::.ae_eb_coef_weight, 1)
	expect_equal(Pc[2, 2], sum((x - mean(x))^2) / 40^2, tolerance = 1e-8)
	expect_equal(Pc[1, 1], 0, tolerance = 1e-12)
	se = sqrt(diag(vcov(fit)))[2]
	expect_lt(abs(coef(fit)[2]) * se^2 * cp$th[2, 2], se)
})

test_that("a coefficient held finite only by the prior is reported as separated, and an identified one is not", {
	skip_on_cran()
	set.seed(112)
	Xd = matrix(rnorm(900), 30, 30)
	Y = 1 * (Xd > 0); diag(Y) = NA
	w = NULL
	fit = withCallingHandlers(
		ame_als(Y, Xdyad = Xd, R = 0, family = "binary", link = "logit", verbose = FALSE),
		lame_als_separation = function(e) { w <<- e; invokeRestart("muffleWarning") },
		warning = function(e) invokeRestart("muffleWarning")
	)
	expect_s3_class(w, "lame_als_separation")
	expect_match(conditionMessage(w), "Xd_dyad")
	expect_true(fit$eb$coef_separation$separated)
	expect_lt(fit$eb$coef_separation$cells, 1)
	# a well-identified slope carries many cells of information and does not warn
	d = repair_net(n = 40, seed = 2, mu = -0.3)
	expect_no_warning(
		{
			fit2 = withCallingHandlers(
				ame_als(d$Y, Xdyad = d$Xdyad, family = "binary", R = 0, verbose = FALSE),
				lame_fast_binary_density = function(e) invokeRestart("muffleWarning")
			)
		},
		class = "lame_als_separation"
	)
	expect_false(fit2$eb$coef_separation$separated)
	expect_gt(fit2$eb$coef_separation$cells, 1)
})

test_that("the reweighting loop detects a two-cycle of the objective", {
	expect_true(lame:::.ae_irls_two_cycle(c(0.5, -0.02, 0.019, -0.018, 0.0185)))
	expect_false(lame:::.ae_irls_two_cycle(c(-0.5, -0.2, -0.1, -0.05)))
	expect_false(lame:::.ae_irls_two_cycle(c(0.02, -0.02, 0.019)))
	expect_false(lame:::.ae_irls_two_cycle(c(0.2, -0.001, 0.2, -0.001)))
})

test_that("a panel whose dyadic correlation cycles near the bound converges once its steps are relaxed", {
	# a simulated 40-actor, 10-period network (tests/testthat/fixtures/panel_rho_cycle.rds) on which the variational
	# refinement cycled through five correlation values (-0.85 to -0.95, then back) and stopped at its budget;
	# the cycle is now seen after three reversals and the steps relaxed then, well inside the budget of 400
	fx = readRDS(test_path("fixtures", "panel_rho_cycle.rds"))
	Y = lapply(fx$Y, function(y) { storage.mode(y) = "double"; y })
	fit = suppressWarnings(lame_als(Y = Y, Xdyad = fx$Xdyad, family = "binary", R = 0, verbose = FALSE))
	expect_true(fit$converged)
	v = fit$eb$variational
	expect_identical(v$termination, "converged")
	expect_lt(v$iterations, 400L)
	expect_true(is.finite(fit$VC[["rho"]]) && abs(fit$VC[["rho"]]) < 0.98)
	# the relaxed phase reaches the same fixed point with the budget doubled
	fit2 = suppressWarnings(
		lame_als(Y = Y, Xdyad = fx$Xdyad, family = "binary", R = 0, verbose = FALSE, max_iter = 400)
	)
	expect_lt(max(abs(coef(fit2) - coef(fit)) / sqrt(diag(vcov(fit)))), 0.01)
})

test_that("the variance-component term is J Sigma J' from finite differences of the refits and the bound", {
	skip_on_cran()
	set.seed(3); n = 20
	a = rnorm(n, 0, 0.6); b = rnorm(n, 0, 0.4); x = matrix(rnorm(n * n), n, n)
	Y = 1 * (outer(a, b, "+") - 0.8 + 0.5 * x + matrix(rnorm(n * n), n, n) > 0); diag(Y) = NA
	nm = paste0("v", sprintf("%02d", 1:n)); dimnames(Y) = list(nm, nm); X = array(
		x,
		c(n, n, 1),
		dimnames = list(nm, nm, "x")
	)
	ns = asNamespace("lame"); orig = get(".ae_mf_vc_term", ns); cap = new.env()
	local_mocked_bindings(
		.ae_mf_vc_term = function(...) { cap$args = list(...); cap$out = orig(...); cap$out },
		.package = "lame"
	)
	f1 = suppressWarnings(ame_als(Y, Xdyad = X, family = "binary", R = 0, verbose = FALSE, seed = 1))
	withr::local_options(lame.eb_scale_uncertainty = FALSE)
	f0 = suppressWarnings(ame_als(Y, Xdyad = X, family = "binary", R = 0, verbose = FALSE, seed = 1))
	expect_identical(c(f1$mu, f1$beta), c(f0$mu, f0$beta))
	expect_false(is.null(cap$out))
	# J and the precision of (va, cab, vb, rho) by central differences at a step of 0.05 of each size; the
	# score is that of the bound (the evidence lower bound plus the log hyperpriors) by differences at fixed q
	g = cap$args; prep = g[[1]]; ab = g[[2]]; res = g[[6]]; S = res$S; cx = res$cx
	bound = function(S1) {
		ev = get(".ae_mf_evaluate", ns)(cx, S1)
		Sg = S1$sab
		lp = -0.5 * ((ab$eta0 + ab$shift) * log(det(Sg)) + ab$eta0 * sum(diag(solve(Sg, ab$Sab0))))
		get(".ae_mf_elbo", ns)(cx, S1, ev)$elbo + lp + get(".lame_rho_prior_log", ns)(S1$rho, get(".ae_rho_prior_power", ns)())
	}
	put = function(S1, k, d) { if (k == 4) S1$rho = S1$rho + d else if (k == 2) S1$sab[1, 2] = S1$sab[2, 1] = S1$sab[1, 2] + d else S1$sab[k / 3 + 1, k / 3 + 1] = S1$sab[k / 3 + 1, k / 3 + 1] + d; S1 }
	score = function(S1) vapply(
		1:4,
		function(k) { e = 1e-4 * (if (k == 4) 1 else sqrt(S$sab[1, 1] * S$sab[2, 2])); (bound(put(S1, k, e)) - bound(put(S1, k, -e))) / (2 * e) },
		0
	)
	r_ab = S$sab[1, 2] / sqrt(S$sab[1, 1] * S$sab[2, 2]); h = 0.05
	d = c(h * S$sab[1, 1], h * sqrt(S$sab[1, 1] * S$sab[2, 2]) * (1 - r_ab^2), h * S$sab[2, 2], h * (1 - S$rho^2))
	refit = function(S1) get(".ae_mf_fit", ns)(prep, NULL, ab, 0L, g[[5]], NULL, max_iter = 200L, tol = 1e-6, start = S1, scale = "fixed",
		pair = list(rho = S1$rho, quad = cx$pair_quad, update = FALSE), sab_fixed = TRUE)
	J = matrix(0, 2, 4); Q = matrix(0, 4, 4)
	for (k in 1:4) { up = refit(put(S, k, d[k])); dn = refit(put(S, k, -d[k])); expect_true(up$converged && dn$converged)
		J[, k] = (c(up$S$mu, up$S$beta) - c(dn$S$mu, dn$S$beta)) / (2 * d[k]); Q[, k] = -(score(up$S) - score(dn$S)) / (2 * d[k]) }
	Q = (Q + t(Q)) / 2; Q[4, 4] = 1 / get(".ae_pair_rho_sd", ns)(res$ev$pair, S$rho)^2
	added = J %*% solve(Q) %*% t(J)
	term = Reduce(`+`, lapply(cap$out, function(t) t$var * tcrossprod(t$J)))
	expect_equal(term, added, tolerance = 0.05)
	expect_equal(unname(vcov(f1) - vcov(f0)), unname(added), tolerance = 0.05)
})

# a refit term of the standard errors whose refits fail is tried once more at half the step with four times the
# budget; the planted failures stand in for refits that do not converge
retry_fit = function(fn, fail, R, d) {
	ns = asNamespace("lame"); orig = get(fn, ns); cap = new.env(); cap$calls = list(); w = character()
	mock = function(..., h, max_iter) {
		cap$calls[[length(cap$calls) + 1L]] = c(h = h, max_iter = max_iter)
		failed = fail == "both" || (fail == "first" && length(cap$calls) == 1L)
		if (fn == ".ae_mf_vc_term") return(if (failed) NULL else orig(..., h = h, max_iter = max_iter))
		out = orig(..., h = h, max_iter = max_iter)
		if (failed) out$ok = FALSE
		out
	}
	args = list(mock); names(args) = fn
	do.call(local_mocked_bindings, c(args, list(.package = "lame", .env = environment())))
	fit = withCallingHandlers(
		ame_als(d$Y, Xdyad = d$Xdyad, family = "binary", R = R, verbose = FALSE, seed = 1),
		warning = function(x) { w <<- c(w, class(x)); invokeRestart("muffleWarning") }
	)
	list(fit = fit, calls = cap$calls, warnings = w)
}

test_that("a refit term whose first refits fail is kept from the retry, and dropped with the warning when both fail", {
	skip_on_cran()
	set.seed(3); n = 20
	a = rnorm(n, 0, 0.6); b = rnorm(n, 0, 0.4); x = matrix(rnorm(n * n), n, n)
	Y = 1 * (outer(a, b, "+") - 0.8 + 0.5 * x + matrix(rnorm(n * n), n, n) > 0); diag(Y) = NA
	nm = paste0("v", sprintf("%02d", 1:n)); dimnames(Y) = list(nm, nm)
	d0 = list(Y = Y, Xdyad = array(x, c(n, n, 1), dimnames = list(nm, nm, "x")))
	d1 = repair_net(n = 24, seed = 3, mu = -0.6, R = 1)
	for (cs in list(
		list(fn = ".ae_mf_vc_term", term = "components", site = "mf_vc_uncertainty", R = 0, d = d0),
		list(fn = ".ae_mf_scale_uncertainty", term = "scale", site = "mf_scale_uncertainty", R = 1, d = d1)
	)) {
		ok = retry_fit(cs$fn, "none", cs$R, cs$d)
		expect_identical(unname(ok$fit$eb$variational$uncertainty_terms[cs$term]), "first try")
		expect_length(ok$calls, 1L)
		re = retry_fit(cs$fn, "first", cs$R, cs$d)
		bo = retry_fit(cs$fn, "both", cs$R, cs$d)
		# the retry runs at half the step with four times the budget
		expect_equal(re$calls[[1]], c(h = 0.15, max_iter = 200))
		expect_equal(re$calls[[2]], c(h = 0.075, max_iter = 800))
		expect_identical(unname(re$fit$eb$variational$uncertainty_terms[cs$term]), "retry")
		expect_false("lame_als_numerical_fallback" %in% re$warnings)
		expect_null(re$fit$numerical_failures[[cs$site]])
		expect_identical(unname(bo$fit$eb$variational$uncertainty_terms[cs$term]), "dropped")
		expect_true("lame_als_numerical_fallback" %in% bo$warnings)
		expect_false(is.null(bo$fit$numerical_failures[[cs$site]]))
		# the estimates do not move; the term the retry keeps is about the term of the first try, and the
		# dropped term is missing from the covariance
		expect_identical(coef(re$fit), coef(ok$fit))
		expect_identical(coef(bo$fit), coef(ok$fit))
		v_ok = diag(vcov(ok$fit)); v_re = diag(vcov(re$fit)); v_bo = diag(vcov(bo$fit))
		expect_true(all(v_ok > v_bo))
		expect_equal(v_re - v_bo, v_ok - v_bo, tolerance = 0.1)
	}
})

test_that("an unsettled binary fit whose factors alone fit cells with certainty is reported as separated", {
	nm = c("a", "b", "c")
	y = matrix(c(NA, 1, 0, 1, NA, 0, 0, 1, NA), 3, 3, dimnames = list(nm, nm))
	z = matrix(c(0, 10, -10, 0.5, 0, -1, -0.2, 9, 0), 3, 3, dimnames = list(nm, nm))
	uv = matrix(c(0, 9, 0, 0, 0, 0, 0, 0.5, 0), 3, 3, dimnames = list(nm, nm))
	# the tie (b, a) is certain only through the product; (c, a) and (b, c) are certain without it
	expect_identical(lame:::.ae_separated_cells(list(Y = y, EZ = z, UVPM = uv), "probit"), 1L)
	expect_identical(lame:::.ae_separated_cells(list(Y = y, EZ = z, UVPM = NULL), "probit"), 0L)
	un = list(
		rank = 2L, stage = "variational refinement", termination = "no improving step", iterations = 262L, elbo_lower = -200, separated = 1L
	)
	expect_match(lame:::.ae_unsettled_text(un), "latent factors separate ties from non-ties")
	w = tryCatch(lame:::.ae_warn_unsettled(un, FALSE), warning = function(x) x)
	expect_s3_class(w, "lame_als_unsettled")
	expect_match(conditionMessage(w), "lower rank, or the sampler")
	un$separated = 0L
	expect_match(lame:::.ae_unsettled_text(un), "found no step that improves its objective after 262 iterations")
})

# round 5: default names of unnamed data (R13), unnamed newdata on the data's grid (R14), a refit on
# a list of periods, and confint() of a fit with a bootstrap

test_that("unnamed two-mode data take row01 and col1 names on the fast routes (padded to the width of each count)", {
	set.seed(5)
	Yl = lapply(1:3, function(t) matrix(rnorm(12 * 9), 12, 9))
	f = suppressMessages(lame(Yl, R = 0, family = "normal", mode = "bipartite", method = "als", verbose = FALSE))
	expect_identical(rownames(f$Y), sprintf("row%02d", 1:12))
	expect_identical(colnames(f$Y), sprintf("col%d", 1:9))
	g = suppressMessages(lame(Yl, R = 0, family = "normal", mode = "bipartite", method = "als", dynamic_ab = TRUE, verbose = FALSE))
	expect_identical(rownames(fitted(g)[[1]]), sprintf("row%02d", 1:12))
})

test_that("unnamed newdata after a dropped actor is placed on the data's grid on the moving route", {
	set.seed(1)
	n = 12
	Yl = lapply(1:3, function(t) { y = matrix(rbinom(n * n, 1, 0.3), n, n); diag(y) = NA; y[3, ] = NA; y[, 3] = NA; y })
	Xl = lapply(1:3, function(t) array(rnorm(n * n), c(n, n, 1)))
	f = suppressMessages(lame(Yl, Xdyad = Xl, R = 1, family = "binary", method = "als", dynamic_ab = TRUE, verbose = FALSE))
	expect_identical(f$dropped_actors, "a03")
	expect_lt(max(abs(unlist(predict(f, newdata = Xl, type = "link")) - unlist(predict(f, type = "link"))), na.rm = TRUE), 1e-10)
})

test_that("actors named by numbers: unnamed newdata is never read as positions", {
	set.seed(3)
	nm = c("7", "20", "31", "9", "2", "40", "41", "42", "51", "52")
	y = matrix(rnorm(100), 10, 10, dimnames = list(nm, nm)); diag(y) = NA; y["2", ] = NA; y[, "2"] = NA
	x = array(rnorm(100), c(10, 10, 1), dimnames = list(nm, nm, "x"))
	f = suppressMessages(ame(y, Xdyad = x, R = 0, family = "normal", method = "als", verbose = FALSE))
	expect_identical(f$dropped_actors, "2")
	xu = x; dimnames(xu) = list(NULL, NULL, "x")
	expect_lt(max(abs(predict(f, newdata = xu) - predict(f, newdata = x)), na.rm = TRUE), 1e-10)
})

test_that("a refit takes Y_new as a list of periods, placed by period name", {
	set.seed(4)
	Yl = setNames(lapply(1:3, function(t) { y = matrix(rbinom(144, 1, 0.3), 12, 12); diag(y) = NA; y }), c("t1", "t2", "t3"))
	f = suppressMessages(lame(Yl, R = 0, family = "binary", method = "als", verbose = FALSE))
	a = suppressMessages(ame_als_refit(f, Y_new = Yl))
	b = suppressMessages(update(f, Y_new = rev(Yl)))
	expect_lt(max(abs(coef(a) - coef(suppressMessages(ame_als_refit(f))))), 1e-8)
	# update() is the evaluation of its call, lame() on the periods in another order: the fit's numbers
	expect_lt(max(abs(coef(b) - coef(f))), 1e-8)
	expect_error(ame_als_refit(f, Y_new = Yl[1:2]), class = "lame_refit_periods")
})

test_that("confint() of a fit with a bootstrap reads which = and gives a variance's interval by name", {
	set.seed(6)
	y = matrix(rnorm(144), 12, 12); diag(y) = NA
	f = suppressMessages(ame_als(y, R = 0, family = "normal", bootstrap = 40, bootstrap_seed = 1, verbose = FALSE))
	expect_identical(confint(f, which = "vc"), confint(f$bootstrap, which = "vc"))
	expect_identical(rownames(confint(f, parm = "va")), "va")
	g = suppressMessages(ame_als(y, R = 0, family = "normal", verbose = FALSE))
	expect_error(confint(g, parm = "va"), class = "lame_confint_parm")
	expect_error(confint(g, which = "vc"), class = "lame_confint_which")
})
