# round 14: what the fourth review of the candidate found (sequences, reductions, sessions)

r14_panel = function(n = 12, T = 4, seed = 1) {
	set.seed(seed)
	rn = paste0("a", seq_len(n))
	Y = lapply(seq_len(T), function(t) { y = matrix(rnorm(n * n), n, n, dimnames = list(rn, rn)); diag(y) = NA; y })
	X = lapply(seq_len(T), function(t) array(rnorm(n * n), c(n, n, 1), list(rn, rn, "x")))
	names(Y) = names(X) = paste0("t", seq_len(T))
	list(Y = Y, X = X)
}

test_that("time_index is strictly increasing on every route and kept by the static fast fit", {
	d = r14_panel()
	for (ti in list(4:1, c(2020, 2020, 2020, 2020), c(1, 1, 2, 3))) {
		expect_error(lame(d$Y, d$X, method = "als", time_index = ti, verbose = FALSE), class = "lame_time_index")
		expect_error(lame(d$Y, d$X, time_index = ti, nscan = 20, burn = 5, odens = 5, chains = 1, verbose = FALSE), class = "lame_time_index")
		expect_error(lame(d$Y, d$X, method = "als", dynamic_ab = TRUE, time_index = ti, verbose = FALSE), class = "lame_time_index")
	}
	expect_error(lame(d$Y, d$X, method = "als", time_index = 1:3, verbose = FALSE), "one entry per period")
	f = lame(d$Y, d$X, method = "als", time_index = c(2001, 2002, 2003, 2004), verbose = FALSE)
	expect_identical(f$time_index, c(2001, 2002, 2003, 2004))
	f0 = lame(d$Y, d$X, method = "als", verbose = FALSE)
	expect_equal(coef(f), coef(f0))
})

test_that("the cure for dates as time_index gives period numbers that are accepted", {
	d = r14_panel()
	dates = as.Date("2020-01-06") + 7 * 0:3
	e = tryCatch(lame(d$Y, d$X, method = "als", time_index = dates, verbose = FALSE), error = function(e) e)
	expect_s3_class(e, "lame_bad_argument")
	msg = paste(conditionMessage(e), collapse = " ")
	expect_match(msg, "seq_along(d)", fixed = TRUE)
	expect_match(msg, "difftime", fixed = TRUE)
	wk = as.numeric(difftime(dates, dates[1], units = "weeks"))
	expect_equal(wk, 0:3)
	expect_s3_class(lame(d$Y, d$X, method = "als", time_index = wk, verbose = FALSE), "ame_als")
})

test_that("a multi-panel fit has the methods of its shared coefficients and asks a panel for the rest", {
	d1 = r14_panel(10, 3, 2); d2 = r14_panel(10, 3, 3)
	m = suppressWarnings(suppressMessages(lame_multi(list(p1 = d1$Y, p2 = d2$Y), list(p1 = d1$X, p2 = d2$X), nscan = 200, burn = 50, odens = 5, verbose = FALSE)))
	ci = confint(m)
	expect_identical(names(coef(m)), rownames(ci))
	expect_true(all(coef(m) > ci[, 1] & coef(m) < ci[, 2]))
	V = vcov(m)
	expect_identical(dimnames(V), list(rownames(ci), rownames(ci)))
	s = summary(m)
	expect_s3_class(s, "summary.lame_multi")
	expect_equal(unname(s$coefficients[, c("CI_lower", "CI_upper")]), unname(ci))
	expect_equal(unname(s$coefficients[, "StdError"]), unname(sqrt(diag(V))))
	expect_output(print(s), "shared coefficients")
	td = tidy(m)
	expect_identical(td$term, rownames(ci))
	expect_equal(td$conf.low, unname(ci[, 1]))
	expect_identical(nrow(glance(m)), 1L)
	for (g in list(fitted, residuals, predict, simulate, latent_positions, gof, logLik, nobs)) {
		expect_error(g(m), class = "lame_multi_per_panel")
	}
	expect_true(is.matrix(fitted(m$fits[[1]])) || is.array(fitted(m$fits[[1]])) || is.list(fitted(m$fits[[1]])))
})

test_that("a fit with a bootstrap shows one interval per variance row, the one confint() gives", {
	set.seed(4); n = 25; rn = paste0("a", seq_len(n))
	Y = matrix(rnorm(n * n), n, n, dimnames = list(rn, rn)) + outer(rnorm(n), rnorm(n), "+"); diag(Y) = NA
	f = ame(Y, method = "als", R = 0, bootstrap = 40, bootstrap_seed = 1, verbose = FALSE)
	s = summary(f)
	ci = confint(f, which = "vc")
	r = intersect(rownames(s$VC_table), rownames(ci)[is.finite(ci[, 1])])
	expect_true(length(r) >= 3L)
	expect_equal(unname(s$VC_table[r, 3:4]), unname(ci[r, 1:2]))
	expect_identical(attr(s$VC_table, "boot_rows"), r)
	expect_output(print(s), "bootstrap standard errors and intervals")
	f0 = ame(Y, method = "als", R = 0, verbose = FALSE)
	s0 = summary(f0)
	expect_null(attr(s0$VC_table, "boot_rows"))
	expect_equal(unname(s0$VC_table[, 3:4]), unname(f0$VC_ci[rownames(s0$VC_table), ]))
	g = glance(ame_als_bootstrap(f0, R = 40, seed = 2, verbose = FALSE))
	expect_identical(nrow(g), 1L)
	expect_identical(g$valid, 40L)
})

test_that("print gives the persistence of each coefficient block, as summary and the fit do", {
	d = r14_panel(12, 5, 5)
	f = suppressWarnings(suppressMessages(lame(d$Y, d$X, dynamic_beta = TRUE, nscan = 300, burn = 100, odens = 5, chains = 1, verbose = FALSE)))
	skip_if(!is.matrix(f$RHO_BETA) || ncol(f$RHO_BETA) < 2L)
	out = paste(capture.output(print(f)), collapse = " ")
	for (b in colnames(f$RHO_BETA)) {
		expect_match(out, sprintf("%s %.3f", b, mean(f$RHO_BETA[, b])), fixed = TRUE)
	}
})

test_that("a chain without draws is reported for what the fit holds", {
	none = list(no_draws_stored = TRUE); some = list(BETA = matrix(0, 2, 1))
	seen = new.env(); seen$no_draws = simpleWarning("no posterior draws")
	expect_silent(lame:::.lame_chains_no_draws(list(some, some), seen))
	expect_warning(lame:::.lame_chains_no_draws(list(some, none), seen), class = "lame_chain_no_draws")
	expect_warning(lame:::.lame_chains_no_draws(list(some, none), seen), "chain 2 stored a draw; the fit holds the draws of chain 1")
	expect_warning(lame:::.lame_chains_no_draws(list(none, none), seen), "no posterior draws")
})

test_that("lame_resume() tells a saved fit and a stray file from a checkpoint", {
	d = r14_panel(10, 3, 6)
	f = suppressWarnings(suppressMessages(lame(d$Y, d$X, nscan = 40, burn = 10, odens = 5, chains = 1, verbose = FALSE)))
	p = tempfile(fileext = ".rds"); on.exit(unlink(p), add = TRUE)
	saveRDS(f, p)
	expect_error(lame_resume(p, nscan_more = 10), class = "lame_resume_fit_file")
	saveRDS(list(a = 1), p)
	expect_error(lame_resume(p, nscan_more = 10), class = "lame_resume_not_checkpoint")
})

test_that("chains run one after another each sample for an equal share of the time budget", {
	d = r14_panel(10, 3, 7)
	seen = list()
	worker = lame:::.lame_chain_worker
	testthat::local_mocked_bindings(
		.lame_chain_worker = function(fun, args) { seen[[length(seen) + 1L]] <<- args$max_seconds; worker(fun, args) },
		.package = "lame"
	)
	f = suppressWarnings(suppressMessages(lame(d$Y, d$X, nscan = 40, burn = 10, odens = 5, chains = 2, cores = 1, max_seconds = 1000, verbose = FALSE)))
	expect_true(length(seen) >= 2L)
	first = unlist(seen[1:2])
	expect_true(all(first > 499 & first < 530))
	expect_identical(f$max_seconds, 1000)
	# chains that run side by side keep the whole budget each
	seen = list()
	f2 = suppressWarnings(suppressMessages(lame(d$Y, d$X, nscan = 40, burn = 10, odens = 5, chains = 1, max_seconds = 1000, verbose = FALSE)))
	expect_identical(f2$max_seconds, 1000)
})

test_that("a prior entry the model does not read is refused on the samplers, and taken where it is read (R156)", {
	skip_on_cran()
	set.seed(9); n = 10; nm = paste0("a", 1:n)
	Y = lapply(1:3, function(t) { y = matrix(rnorm(n * n), n, dimnames = list(nm, nm)); diag(y) = NA; y }); names(Y) = paste0("t", 1:3)
	Yb = lapply(Y, function(y) 1 * (y > 0))
	q = function(e) suppressWarnings(suppressMessages(e))
	fl = function(Y, ...) q(lame(Y, nscan = 30, burn = 10, odens = 5, verbose = FALSE, gof = FALSE, chains = 1, ...))
	fa = function(y, ...) q(ame(y, nscan = 30, burn = 10, odens = 5, verbose = FALSE, gof = FALSE, chains = 1, ...))
	unread = list(
		list(function(p) fl(Y, R = 0, prior = p), list(rho_uv_mean = 0.5), "no moving latent positions"),
		list(function(p) fl(Y, R = 0, prior = p), list(rho_ab_mean = 0.5, sigma_ab_shape = 3), "no moving additive effects"),
		list(function(p) fl(Y, R = 0, prior = p), list(rho_beta_mean = 0.5), "no moving coefficient of the ar1 kind"),
		list(function(p) fl(Y, R = 0, dynamic_ab = TRUE, prior = p), list(rho_beta_mean = 0.5), "no moving coefficient of the ar1 kind"),
		list(function(p) fl(Y, R = 2, dynamic_uv = TRUE, prior = p), list(t_nu = 5), "t kind"),
		list(function(p) fl(Y, R = 2, dynamic_uv = TRUE, prior = p), list(snap_pi_a = 2), "snap kind"),
		list(function(p) fl(Y, R = 0, prior = p), list(G_max = 3), "no interaction matrix"),
		list(function(p) fl(Y, R = 0, prior = p), list(sigma_actor_shape = 3), "no per-actor slopes"),
		list(function(p) fl(Y, R = 0, prior = p), list(binary_scale_every = 2), "no binary scale draw"),
		list(function(p) fl(Y, R = 0, prior = p), list(uv_split_move = TRUE), "no gauge draws"),
		list(function(p) fl(Y, R = 0, prior = p), list(als_start = TRUE), "no fast start"),
		list(function(p) fl(Y, R = 0, rvar = FALSE, cvar = FALSE, prior = p), list(eta0 = 9), "no additive effects"),
		list(function(p) fl(Yb, R = 0, family = "binary", prior = p), list(s20 = 2), "no residual variance"),
		list(function(p) fa(Yb[[1]], R = 0, family = "binary", prior = p), list(s20 = 2), "no residual variance"),
		list(function(p) fa(Y[[1]], R = 0, prior = p), list(ordinal_scale_move = TRUE), "no ordinal scale draw"),
		list(function(p) fa(Y[[1]], R = 0, prior = p), list(uv_split_move = TRUE), "no gauge draws"),
		list(function(p) fa(Y[[1]], R = 0, rvar = FALSE, cvar = FALSE, prior = p), list(Sab0 = diag(2)), "no additive effects")
	)
	for (u in unread) {
		e = expect_error(u[[1]](u[[2]]), class = "lame_prior_unused", info = names(u[[2]])[1])
		expect_match(conditionMessage(e), u[[3]], fixed = TRUE, info = names(u[[2]])[1])
		expect_identical(e$given, names(u[[2]]))
	}
	# an entry that switches a move off asks for nothing: a fit that does not make the move takes it
	expect_s3_class(fl(Y, R = 0, prior = list(als_start = FALSE, uv_split_move = FALSE, binary_scale_move = FALSE)), "lame")
	expect_s3_class(fa(Y[[1]], R = 0, prior = list(uv_split_move = FALSE, ordinal_scale_move = FALSE)), "ame")
	# the names of moving parts are not entries of ame()
	expect_error(fa(Y[[1]], R = 0, prior = list(rho_ab_mean = 0.5)), class = "lame_prior_unknown")
	# where the model has the part the entry is taken, and it changes the draws
	base = fl(Y, R = 0, dynamic_ab = TRUE)
	set = fl(Y, R = 0, dynamic_ab = TRUE, prior = list(rho_ab_mean = 0.3, rho_ab_sd = 0.05, sigma_beta_shape = 6))
	expect_false(identical(base$BETA, set$BETA))
	expect_s3_class(fl(Y, R = 2, dynamic_uv = TRUE, dynamic_uv_kind = "t", prior = list(t_nu = 9, rho_uv_mean = 0.4, als_start = FALSE)), "lame")
	expect_s3_class(fa(Y[[1]], R = 1, prior = list(uv_split_move = FALSE, s20 = 2, eta0 = 6)), "ame")
	# a continued fit carries the entries its model reads
	expect_s3_class(q(lame_resume(set, nscan_more = 10)), "lame")
})

test_that("the sampler refuses the work of the fast route, and ame() the two ranks of a two-mode fit on a one-mode network (R157)", {
	skip_on_cran()
	set.seed(10); n = 10; nm = paste0("a", 1:n)
	Y = lapply(1:3, function(t) { y = matrix(rnorm(n * n), n, dimnames = list(nm, nm)); diag(y) = NA; y }); names(Y) = paste0("t", 1:3)
	q = function(e) suppressWarnings(suppressMessages(e))
	fl = function(...) q(lame(Y, R = 0, nscan = 30, burn = 10, odens = 5, verbose = FALSE, gof = FALSE, ...))
	fa = function(...) q(ame(Y[[1]], R = 0, nscan = 30, burn = 10, odens = 5, verbose = FALSE, gof = FALSE, ...))
	asks = list(list(bootstrap = 40), list(bootstrap_type = "block"), list(bootstrap_block_length = 2), list(bootstrap_seed = 1), list(multistart = "cheap"))
	for (a in asks) for (f in list(fl, fa)) {
		e = expect_error(do.call(f, a), class = "lame_unused_argument", info = names(a))
		expect_match(conditionMessage(e), "method = \"als\"", fixed = TRUE, info = names(a))
		expect_identical(e$given, names(a))
	}
	expect_error(fl(als_stability = "quick"), class = "lame_unused_argument")
	# the stability refits belong to the dynamic fast route: a static fast fit refuses them and names multistart
	e = expect_error(q(lame(Y, R = 0, method = "als", als_stability = "quick", verbose = FALSE)), class = "lame_als_unused_argument")
	expect_match(conditionMessage(e), "multistart", fixed = TRUE)
	expect_false(is.null(q(lame(Y, R = 0, method = "als", dynamic_ab = TRUE, als_stability = "quick", verbose = FALSE))$stability))
	# what asks for nothing is taken, with one chain or several
	expect_s3_class(fl(bootstrap = 0, bootstrap_type = "parametric", multistart = "none", als_stability = "none", chains = 1), "lame")
	expect_s3_class(fa(bootstrap = 0L, multistart = "none", chains = 2), "ame")
	# one rank for a one-mode network, in ame() as in lame()
	for (a in list(list(R_row = 2), list(R_col = 1))) {
		expect_error(do.call(fa, a), "set the two ranks of a bipartite network", class = "lame_bad_argument")
		expect_error(do.call(fl, a), "set the two ranks of a bipartite network", class = "lame_bad_argument")
	}
})

test_that("a fit of an earlier release continues: what its call was allowed to carry is not judged again (R158)", {
	skip_on_cran()
	set.seed(9); n = 10; nm = paste0("a", 1:n)
	Y = lapply(1:3, function(t) { y = matrix(rnorm(n * n), n, dimnames = list(nm, nm)); diag(y) = NA; y }); names(Y) = paste0("t", 1:3)
	yb = 1 * (Y[[1]] > 0)
	q = function(e) suppressWarnings(suppressMessages(e))
	fit = q(lame(Y, R = 0, nscan = 30, burn = 10, odens = 5, verbose = FALSE, gof = FALSE, chains = 1))
	# as an earlier release left it: an entry the model does not read, a misspelled one, a bootstrap asked of the sampler
	old = fit; stray = list(rho_uv_mean = 0.5, rho_uv_meen = 0.5)
	old$call$prior = stray; old$refit_options$prior = stray; old$prior[names(stray)] = stray
	if (!is.null(old$call_values)) old$call_values$prior = stray
	old$call$bootstrap = 40L; old$call$multistart = "cheap"
	expect_error(q(update(old, nscan = 30)), class = "lame_unused_argument")
	a = q(lame_resume(fit, nscan_more = 20)); b = q(lame_resume(old, nscan_more = 20))
	expect_identical(b$BETA, a$BETA)
	# the same from a checkpoint
	ck = tempfile(fileext = ".rds"); withr::defer(unlink(ck))
	q(lame(Y, R = 0, nscan = 30, burn = 0, odens = 5, verbose = FALSE, gof = FALSE, chains = 1, checkpoint_path = ck, max_seconds = 1e-12))
	saved = readRDS(ck); saved$requested_prior = stray; saved$resolved_prior[names(stray)] = stray; saved$call_args$bootstrap = 40L
	ck2 = tempfile(fileext = ".rds"); withr::defer(unlink(ck2)); saveRDS(saved, ck2)
	expect_identical(q(lame_resume(ck2, nscan_more = 20))$BETA, q(lame_resume(ck, nscan_more = 20))$BETA)
	# a fit an earlier release continued from a checkpoint kept the name of the continuing frame as start_vals
	oldr = fit; oldr$call$start_vals = as.name(".lame_resume_state")
	expect_identical(q(update(oldr, nscan = 30))$BETA, q(update(fit, nscan = 30))$BETA)
	expect_identical(q(lame_resume(oldr, nscan_more = 20))$BETA, a$BETA)
	# ame(): an unread entry and the two ranks of a bipartite network
	fa = q(ame(yb, R = 0, family = "binary", nscan = 30, burn = 10, odens = 5, verbose = FALSE, gof = FALSE, chains = 1))
	olda = fa; olda$call$prior = list(s20 = 2, etaa = 1); olda$call$R_row = 2; olda$call$R_col = 2; olda$call$not_an_argument = 1
	if (!is.null(olda$call_values)) olda$call_values[c("prior", "R_row", "R_col")] = list(list(s20 = 2, etaa = 1), 2, 2)
	expect_identical(q(lame_resume(olda, nscan_more = 20))$BETA, q(lame_resume(fa, nscan_more = 20))$BETA)
	# what is asked of lame_resume() itself is judged as in a new call
	expect_error(q(lame_resume(fit, nscan_more = 20, bootstrap = 40L)), class = "lame_unused_argument")
	expect_error(q(lame_resume(fit, nscan_more = 20, prior = list(rho_uv_mean = 0.5))), class = "lame_prior_unused")
	expect_error(q(lame_resume(fa, nscan_more = 20, prior = list(s20 = 2))), class = "lame_prior_unused")
	expect_error(q(lame_resume(fa, nscan_more = 20, R_row = 2, R_col = 2)), class = "lame_bad_argument")
	expect_error(q(lame_resume(fa, nscan_more = 20, not_an_argument = 1)), class = "lame_unused_argument")
})

test_that("a chain begun under the names and the family of an earlier release continues under them (R159)", {
	skip_on_cran()
	set.seed(11); n = 12
	Y0 = lapply(1:3, function(t) { y = matrix(rnorm(n * n), n); diag(y) = NA; y })
	q = function(e) suppressWarnings(suppressMessages(e))
	# releases before 1.4.5 named unnamed actors a1, ..., a12 and kept the chain in the order of those names
	Y1 = lapply(Y0, function(y) { dimnames(y) = list(paste0("a", 1:n), paste0("a", 1:n)); y })
	named = q(lame(Y1, R = 1, nscan = 30, burn = 10, odens = 5, verbose = FALSE, gof = FALSE, chains = 1))
	old = named; old$call$Y = quote(Y0); old$data_print = NULL; old$call_values = NULL
	expect_identical(dimnames(named$start_vals$checkpoint_state$layout$names_y[[1]]), NULL)
	expect_identical(named$start_vals$checkpoint_state$layout$names_y[[1]][1:3], c("a1", "a10", "a11"))
	cont = q(lame_resume(old, nscan_more = 20))
	expect_identical(cont$BETA, q(lame_resume(named, nscan_more = 20))$BETA)
	expect_identical(names(cont$APM)[1:3], c("a1", "a10", "a11"))
	# the names of a new fit are not touched by a continuation that came before it
	expect_identical(names(q(lame(Y0, R = 0, nscan = 20, burn = 5, odens = 5, verbose = FALSE, gof = FALSE, chains = 1))$APM)[1:2], c("a01", "a02"))
	# and from a checkpoint
	ck = tempfile(fileext = ".rds"); withr::defer(unlink(ck))
	q(lame(Y1, R = 1, nscan = 30, burn = 0, odens = 5, verbose = FALSE, gof = FALSE, chains = 1, checkpoint_path = ck, max_seconds = 1e-12))
	saved = readRDS(ck); saved$call_args$Y = quote(Y0); saved$data_print = NULL
	ck2 = tempfile(fileext = ".rds"); withr::defer(unlink(ck2)); saveRDS(saved, ck2)
	expect_identical(q(lame_resume(ck2, nscan_more = 20))$BETA, q(lame_resume(ck, nscan_more = 20))$BETA)
	# they fitted a logical network as normal where no family was given: the chain keeps its family
	Yn = lapply(Y1, function(y) 1 * (y > 0)); Yl = lapply(Y1, function(y) y > 0)
	asnormal = q(lame(Yn, R = 0, family = "normal", nscan = 30, burn = 10, odens = 5, verbose = FALSE, gof = FALSE, chains = 1))
	oldl = asnormal; oldl$call$Y = quote(Yl); oldl$call$family = NULL; oldl$data_print = NULL; oldl$call_values = NULL
	contl = q(lame_resume(oldl, nscan_more = 20))
	expect_identical(contl$family, "normal")
	expect_identical(contl$BETA, q(lame_resume(asnormal, nscan_more = 20))$BETA)
	# a family given to lame_resume() is the user's and is judged against the chain
	expect_error(q(lame_resume(oldl, nscan_more = 20, family = "binary")), class = "lame_checkpoint_layout")
})

test_that("a fast fit whose every dyadic covariate was left out takes the newdata of its data (R160)", {
	skip_on_cran()
	set.seed(4); n = 8; nm = paste0("a", 1:n); q = function(e) suppressWarnings(suppressMessages(e))
	y = matrix(rnorm(n * n), n, dimnames = list(nm, nm)); diag(y) = NA
	x1 = array(1, c(n, n, 1), list(nm, nm, "const"))
	f = q(ame(y, Xdyad = x1, R = 0, method = "als", verbose = FALSE))
	expect_identical(names(coef(f)), "intercept")
	expect_equal(q(predict(f, newdata = x1)), q(predict(f)))
	expect_equal(q(predict(f, newdata = x1, type = "link")), q(predict(f, type = "link")))
	expect_no_error(q(simulate(f, nsim = 2, newdata = x1)))
	# the sampler's fit of the same call does
	fm = q(ame(y, Xdyad = x1, R = 0, nscan = 60, burn = 20, odens = 5, verbose = FALSE, gof = FALSE, plot = FALSE, chains = 1))
	expect_equal(q(predict(fm, newdata = x1)), q(predict(fm)))
	# a panel, static and moving
	Y = lapply(1:3, function(t) { z = matrix(rnorm(n * n), n, dimnames = list(nm, nm)); diag(z) = NA; z }); names(Y) = paste0("t", 1:3)
	X = lapply(Y, function(z) x1)
	for (dyn in c(FALSE, TRUE)) {
		fp = q(lame(Y, Xdyad = X, R = 0, method = "als", dynamic_ab = dyn, verbose = FALSE))
		expect_equal(q(predict(fp, newdata = X)), q(predict(fp)))
	}
	# a fit that never had a dyadic covariate has no newdata to take
	expect_error(q(predict(q(ame(y, R = 0, method = "als", verbose = FALSE)), newdata = x1)), "no dyadic covariates")
})

test_that("trace_plot() draws no panel for the variance of effects the fit was made without, and names what is missing", {
	skip_on_cran()
	set.seed(5); n = 10; nm = paste0("a", 1:n); q = function(e) suppressWarnings(suppressMessages(e))
	panels = function(p) unique(unlist(lapply(if (inherits(p, "patchwork")) c(p$patches$plots, list(p)) else list(p), function(g) as.character(unique(g$data$parameter)))))
	Yd = lapply(1:2, function(t) { y = matrix(rnorm(n * n), n, dimnames = list(nm, nm)); diag(y) = NA; y }); names(Yd) = c("t1", "t2")
	Ys = lapply(Yd, function(y) { y = (y + t(y)) / 2; diag(y) = NA; y })
	fit = function(...) q(lame(..., R = 0, nscan = 60, burn = 20, odens = 5, verbose = FALSE, gof = FALSE, chains = 1))
	grDevices::pdf(NULL); withr::defer(grDevices::dev.off())
	expect_setequal(panels(q(trace_plot(fit(Yd, rvar = FALSE), params = "variance"))), c("Receiver variance", "Dyadic correlation", "Error variance"))
	expect_setequal(panels(q(trace_plot(fit(Yd, rvar = FALSE, cvar = FALSE), params = "variance"))), c("Dyadic correlation", "Error variance"))
	expect_setequal(panels(q(trace_plot(fit(Ys, symmetric = TRUE, nvar = FALSE), params = "variance"))), "Error variance")
	expect_setequal(panels(q(trace_plot(fit(Ys, symmetric = TRUE), params = "variance"))), c("Nodal variance", "Error variance"))
	# nothing estimated: the stop says so, and does not speak of include and exclude
	fb = fit(lapply(Ys, function(y) 1 * (y > 0)), family = "binary", symmetric = TRUE, nvar = FALSE)
	expect_error(q(trace_plot(fb, params = "variance")), "estimates no variance component")
	# so does the stop of a coefficient trace when the one coefficient is not estimated (a sparse binary panel)
	set.seed(5)
	Yb = lapply(1:2, function(t) { y = matrix(0, n, n, dimnames = list(nm, nm)); y[sample(n * n, 4)] = 1; diag(y) = NA; y }); names(Yb) = c("t1", "t2")
	fsp = q(lame(Yb, family = "binary", R = 1, nscan = 60, burn = 20, odens = 5, verbose = FALSE, gof = FALSE, chains = 1))
	expect_true(is.na(summary(fsp)$beta["intercept", "Estimate"]))
	expect_error(q(trace_plot(fsp, params = "beta")), "estimates no regression coefficient")
	expect_no_error(q(trace_plot(fsp)))
	# nothing at all to trace: the stop says so, and the default plot() draws the panel the fit has
	fn = q(ame(1 * (Ys[[1]] > 0), family = "binary", symmetric = TRUE, nvar = FALSE, intercept = FALSE, R = 2, nscan = 60, burn = 20, odens = 5, verbose = FALSE, gof = FALSE, chains = 1))
	expect_error(q(trace_plot(fn)), class = "lame_no_trace")
	expect_no_error(q(plot(fn)))
	expect_error(q(plot(fn, which = "trace")), class = "lame_no_trace")
	# a symmetric fit with snap positions has one side
	fs = q(lame(c(Ys, list(t3 = Ys[[1]])), R = 1, symmetric = TRUE, dynamic_uv = TRUE, dynamic_uv_kind = "snap", nscan = 60, burn = 20, odens = 5, verbose = FALSE, gof = FALSE, chains = 1))
	expect_error(q(snap_index_summary(fs, side = "v")), class = "lame_bad_argument")
	expect_s3_class(q(snap_index_summary(fs, side = "u")), "data.frame")
})

test_that("a fit of an earlier release on a panel whose actors change takes its own data as newdata in simulate()", {
	skip_on_cran()
	set.seed(9); q = function(e) suppressWarnings(suppressMessages(e))
	mk = function(nm) { y = matrix(rnorm(length(nm)^2), length(nm), dimnames = list(nm, nm)); diag(y) = NA; y }
	who = list(t1 = paste0("a", 1:9), t2 = paste0("a", 1:10), t3 = paste0("a", 1:9))
	Y = lapply(who, mk); X = lapply(who, function(nm) array(mk(nm), c(length(nm), length(nm), 1), list(nm, nm, "x")))
	fit = q(lame(Y, Xdyad = X, R = 0, nscan = 60, burn = 20, odens = 5, verbose = FALSE, gof = FALSE, chains = 1))
	# an earlier release kept no fingerprint of the data, only the outcome on the grid of every actor
	old = fit; old$data_print = NULL
	a = q(simulate(fit, nsim = 1, seed = 3, type = "approximate", newdata = list(Xdyad = X)))
	b = q(simulate(old, nsim = 1, seed = 3, type = "approximate", newdata = list(Xdyad = X)))
	expect_equal(b$Y, a$Y)
})

test_that("the names of an earlier chain follow it into update() and into new data given to the continued fit (R161)", {
	skip_on_cran()
	set.seed(12); n = 12; q = function(e) suppressWarnings(suppressMessages(e))
	Y0 = lapply(1:3, function(t) { y = matrix(rnorm(n * n), n); diag(y) = NA; y })
	X0 = lapply(1:3, function(t) array(rnorm(n * n), c(n, n, 1), list(NULL, NULL, "x")))
	nm = paste0("a", 1:n)
	Y1 = lapply(Y0, function(y) { dimnames(y) = list(nm, nm); y }); X1 = lapply(X0, function(x) { dimnames(x) = list(nm, nm, "x"); x })
	named = q(lame(Y1, Xdyad = X1, R = 1, nscan = 30, burn = 10, odens = 5, verbose = FALSE, gof = FALSE, chains = 1))
	old = named; old$call$Y = quote(Y0); old$call$Xdyad = quote(X0); old$data_print = NULL; old$call_values = NULL
	cont = q(lame_resume(old, nscan_more = 20))
	expect_identical(names(cont$APM)[1:3], c("a1", "a10", "a11"))
	# update() starts from the chain's state and names the unnamed data as the chain did
	up = q(update(cont, nscan = 20, burn = 5, odens = 5))
	expect_identical(names(up$APM)[1:3], c("a1", "a10", "a11"))
	# unnamed new data are read in the order the data were given, under the chain's names
	Xn = lapply(X0, function(x) x + 1); Xnn = lapply(X1, function(x) x + 1)
	expect_equal(q(predict(cont, newdata = Xn)), q(predict(cont, newdata = Xnn)))
	a = q(simulate(cont, nsim = 1, seed = 3, type = "approximate", newdata = list(Xdyad = Xn)))
	b = q(simulate(cont, nsim = 1, seed = 3, type = "approximate", newdata = list(Xdyad = Xnn)))
	expect_equal(a$Y, b$Y)
	# the names of a new fit stay the padded ones
	expect_identical(names(q(lame(Y0, R = 0, nscan = 20, burn = 5, odens = 5, verbose = FALSE, gof = FALSE, chains = 1))$APM)[1:2], c("a01", "a02"))
	# the one chain that is refitted: unnamed actors numbered after an empty one was left out
	ly = named$start_vals$checkpoint_state$layout; ch = ly; ch$names_y[[1]] = ch$names_y[[2]] = sort(paste0("a", 1:11)); cl = ly; cl$names_y[[1]] = cl$names_y[[2]] = sort(paste0("a", c(1:6, 8:12)))
	expect_true(lame:::.lame_checkpoint_renumbered(ch, cl))
	expect_false(lame:::.lame_checkpoint_renumbered(ly, cl))
	expect_false(lame:::.lame_checkpoint_renumbered(ch, ly))
})

test_that("the bootstrap refusal says what stopped the first replicate it dropped", {
	fe = list(replicate = 1L, fit = NULL, error = simpleError("the data do not determine the product at rank 1"))
	e = tryCatch(lame:::.ae_boot_abort_failed(c("error", "error", "error", ""), 40, 2, fe, 200, 4), error = function(e) e)
	expect_s3_class(e, "lame_als_bootstrap_convergence")
	expect_match(conditionMessage(e), "first one dropped stopped with: the data do not determine")
	fe$error = NULL
	e = tryCatch(lame:::.ae_boot_abort_failed(c("nonconverged", "nonconverged", "nonconverged", ""), 40, 2, fe, 200, 4), error = function(e) e)
	expect_false(grepl("first one dropped", conditionMessage(e)))
})

