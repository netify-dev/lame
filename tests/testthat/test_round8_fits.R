skip_on_cran()

library(lame)

# round 8, lane F: a fit carries its own call (R49), update() is the evaluation of the call it
# returns (R50), lame_multi() draws and withheld coefficients (R51), plot() and autoplot() (R52)

r8_quiet = function(expr) suppressWarnings(suppressMessages(expr))
r8_net = function(seed, Tt, mode) {
	set.seed(seed)
	nr = 8; nc = if (mode == "bipartite") 6 else 8
	nm = function(p, n) sprintf("%s%02d", p, seq_len(n))
	Y = lapply(seq_len(Tt), function(t) {
		m = matrix(rnorm(nr * nc), nr, nc)
		if (mode != "bipartite") diag(m) = NA
		dimnames(m) = list(nm("r", nr), if (mode == "bipartite") nm("c", nc) else nm("r", nr))
		m
	})
	names(Y) = paste0("t", seq_len(Tt))
	if (Tt == 1) Y[[1]] else Y
}
r8_numbers = function(f) {
	if (inherits(f, "lame_multi")) return(unlist(lapply(f$fits, r8_numbers)))
	b = f[["BETA", exact = TRUE]]
	v = if (!is.null(b) && !inherits(f, "ame_als")) as.numeric(b) else as.numeric(unlist(coef(f)))
	c(v, as.numeric(f[["UVPM", exact = TRUE]] %||% 0))
}
r8_same = function(a, b) isTRUE(all.equal(r8_numbers(a), r8_numbers(b), tolerance = 1e-10))
r8_try = function(expr) tryCatch(r8_quiet(expr), error = function(e) e)

# the routes, as a fitting function and its arguments (`data` names the data argument)
r8_smp = list(nscan = 40, burn = 10, odens = 5, verbose = FALSE, gof = FALSE)
r8_routes = function(mode) list(
	ame = list(fn = "ame", Tt = 1, a = c(list(R = 1, mode = mode), r8_smp)),
	ame_two_chains = list(fn = "ame", Tt = 1, a = c(list(R = 1, mode = mode, chains = 2), r8_smp)),
	lame = list(fn = "lame", Tt = 3, a = c(list(R = 1, mode = mode), r8_smp)),
	lame_two_chains = list(fn = "lame", Tt = 3, a = c(list(R = 1, mode = mode, chains = 2), r8_smp)),
	ame_als = list(fn = "ame_als", Tt = 1, a = list(R = 1, mode = mode)),
	lame_als = list(fn = "lame_als", Tt = 3, a = list(R = 1, mode = mode)),
	ame_method_als = list(fn = "ame", Tt = 1, a = list(R = 1, mode = mode, method = "als", verbose = FALSE)),
	lame_method_als = list(fn = "lame", Tt = 3, a = list(R = 1, mode = mode, method = "als", verbose = FALSE)),
	dynamic_fast = list(fn = "lame", Tt = 3, a = list(R = 1, mode = mode, method = "als", dynamic_uv = TRUE, verbose = FALSE)),
	ame_parallel = list(fn = "ame_parallel", Tt = 1, a = c(list(n_chains = 2, cores = 1, R = 1, mode = mode), r8_smp)),
	lame_parallel = list(fn = "lame_parallel", Tt = 3, a = c(list(n_chains = 2, cores = 1, R = 1, mode = mode), r8_smp)),
	lame_multi = list(fn = "lame_multi", Tt = 3, data = "Y_list", a = c(list(R = 1, mode = mode), r8_smp))
)

# one route in one mode: every context x {update, update with R changed, lame_resume}, and the guard
r8_grid_route = function(rt, route, mode) {
	data_arg = rt$data %||% "Y"
	Ya = r8_net(1, rt$Tt, mode); Yb = r8_net(2, rt$Tt, mode)
	if (route == "lame_multi") { Ya = list(p1 = Ya, p2 = r8_net(3, rt$Tt, mode)); Yb = list(p1 = Yb, p2 = r8_net(4, rt$Tt, mode)) }
	call_at = function(env, dexpr, extra = list()) {
		cl = as.call(c(list(call("::", quote(lame), as.name(rt$fn))), stats::setNames(list(dexpr), data_arg), utils::modifyList(rt$a, extra)))
		r8_quiet(eval(cl, env))
	}
	in_env = function(expr, f, env) r8_try(eval(expr, list2env(list(f = f), parent = env)))
	top = new.env(parent = globalenv()); top$Dat_x = Ya
	ref = call_at(top, quote(Dat_x)); ref_r2 = call_at(top, quote(Dat_x), list(R = 2))
	sampler = inherits(ref, "ame") && !inherits(ref, "ame_als")
	ref_res = if (sampler) r8_try(lame_resume(ref, nscan_more = 20))
	ctx = list(
		top = function() { e = new.env(parent = globalenv()); e$Dat_x = Ya; list(fit = call_at(e, quote(Dat_x)), env = e) },
		in_function = function() { g = function(DD) call_at(environment(), quote(DD)); list(fit = g(Ya), env = new.env(parent = globalenv())) },
		lapply_index = function() {
			e = new.env(parent = globalenv()); e$L = list(Ya, Yb)
			fits = lapply(1:2, function(k) { ee = new.env(parent = e); ee$k = k; call_at(ee, quote(L[[k]])) })
			e$L = list(Yb, Ya)
			list(fit = fits[[1]], env = e)
		},
		list_element = function() { e = new.env(parent = globalenv()); e$L = list(a = Ya, b = Yb); list(fit = call_at(e, quote(L$a)), env = e) },
		loop = function() {
			e = new.env(parent = globalenv()); e$L = list(Ya, Yb); out = list()
			for (i in 1:2) { e$i = i; out[[i]] = call_at(e, quote(L[[i]])) }
			list(fit = out[[1]], env = e)
		}
	)
	if (route == "lame") ctx$lame_multi_element = function() {
		cl = as.call(c(list(quote(lame::lame_multi)), list(Y_list = list(p1 = Ya, p2 = Yb)), rt$a))
		list(fit = r8_quiet(eval(cl, new.env(parent = globalenv())))$fits[[1]], env = new.env(parent = globalenv()))
	}
	cells = list()
	add = function(cn, action, ok, note = "") cells[[length(cells) + 1L]] <<- data.frame(route = route, mode = mode, context = cn, action = action, ok = isTRUE(ok), note = note)
	why = function(x) if (inherits(x, "error")) paste(class(x)[1], conditionMessage(x)) else ""
	for (cn in names(ctx)) {
		k = r8_try(ctx[[cn]]())
		if (inherits(k, "error")) { add(cn, "fit", FALSE, why(k)); next }
		f = k$fit
		add(cn, "carries call_values", is.list(f[["call_values", exact = TRUE]]) && length(f$call_values) > 0)
		u = in_env(quote(update(f)), f, k$env)
		add(cn, "update", !inherits(u, "error") && r8_same(u, ref), why(u))
		u2 = in_env(quote(update(f, R = 2)), f, k$env)
		add(cn, "update R = 2", !inherits(u2, "error") && r8_same(u2, ref_r2), why(u2))
		if (cn == "top") {
			ce = in_env(quote(eval(update(f, R = 2, evaluate = FALSE))), f, k$env)
			add(cn, "update is eval(update(evaluate = FALSE))", !inherits(ce, "error") && !inherits(u2, "error") && r8_same(u2, ce), why(ce))
		}
		if (sampler) {
			r = in_env(quote(lame_resume(f, nscan_more = 20)), f, k$env)
			add(cn, "lame_resume", !inherits(r, "error") && !inherits(ref_res, "error") && r8_same(r, ref_res), why(r))
		}
	}
	# the data name of the saved call now holds other data: the refit is on the data the fit carries
	g = new.env(parent = globalenv()); g$Dat_x = Ya; g$gf = call_at(g, quote(Dat_x)); g$Dat_x = Yb
	u = r8_try(eval(quote(update(gf)), g))
	add("top, data name now other data", "update refits on the fit's data", !inherits(u, "error") && r8_same(u, ref), why(u))
	if (sampler) {
		u = r8_try(eval(quote(lame_resume(gf, nscan_more = 20)), g))
		add("top, data name now other data", "lame_resume continues on the fit's data", !inherits(u, "error") && !inherits(ref_res, "error") && r8_same(u, ref_res), why(u))
	} else if (!inherits(ref, "ame_als")) {
		add("top", "lame_resume refused, class lame_resume_not_a_chain", inherits(r8_try(lame_resume(ref, nscan_more = 20)), "lame_resume_not_a_chain"))
	}
	do.call(rbind, cells)
}

test_that("R49/R50: every route updates and resumes a fit made anywhere, with the fit's numbers", {
	grid = list()
	for (mode in c("unipartite", "bipartite")) {
		rts = Filter(Negate(is.null), r8_routes(mode))
		for (route in names(rts)) grid[[length(grid) + 1L]] = r8_grid_route(rts[[route]], route, mode)
	}
	grid = do.call(rbind, grid)
	bad = grid[!grid$ok, ]
	expect_identical(nrow(bad), 0L, info = paste(utils::capture.output(print(bad[, c("route", "mode", "context", "action", "note")])), collapse = "\n"))
	message(sprintf("R49/R50 grid: %d / %d cells", sum(grid$ok), nrow(grid)))
})

test_that("R49: a pooled fit carries one copy of the arguments, its chains none", {
	withr::local_options(lame.chains = NULL)
	Y = r8_net(1, 1, "unipartite")
	f = r8_quiet(ame(Y, R = 1, nscan = 20, burn = 5, odens = 1, verbose = FALSE, gof = FALSE))
	expect_identical(f$chains, 2L)
	expect_setequal(names(f$call_values), c("Y", "R", "nscan", "burn", "odens", "verbose", "gof"))
	expect_identical(f$call_values$Y, Y)
})

# R51 -------------------------------------------------------------------------------------------

test_that("R51: lame_multi() joint draws follow seed, not the session, and update() reproduces them", {
	Y = list(r8_net(1, 3, "unipartite"), r8_net(2, 3, "unipartite"))
	fit = function(...) r8_quiet(lame_multi(Y, R = 0, nscan = 40, burn = 10, odens = 5, verbose = FALSE, gof = FALSE, ...))
	set.seed(1); a = fit(seed = 5)
	set.seed(2); b = fit(seed = 5)
	expect_identical(a$BETA_joint, b$BETA_joint)
	c5 = fit(seed = 6)
	expect_false(identical(a$BETA_joint, c5$BETA_joint))
	expect_identical(r8_quiet(update(a))$BETA_joint, a$BETA_joint)
	# seed = NULL: a seed is drawn and recorded, so update() reproduces the fit
	set.seed(3); n = fit(seed = NULL)
	expect_true(is.numeric(n$call$seed))
	expect_identical(r8_quiet(update(n))$BETA_joint, n$BETA_joint)
	# the session's random numbers are left as they were
	set.seed(4); r1 = runif(1); set.seed(4); invisible(fit(seed = 5)); expect_identical(runif(1), r1)
})

# R52 -------------------------------------------------------------------------------------------

test_that("R52: plot() takes which with the fit's panels and refuses other arguments; autoplot() on every class", {
	pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE)
	cells = list()
	add = function(mode, cls, action, ok) cells[[length(cells) + 1L]] <<- data.frame(mode = mode, class = cls, action = action, ok = isTRUE(ok))
	for (mode in c("unipartite", "bipartite")) {
		Y1 = r8_net(1, 1, mode); YL = r8_net(1, 3, mode)
		smp = list(nscan = 40, burn = 10, odens = 5, verbose = FALSE, gof = TRUE, mode = mode, R = 1)
		fits = list(
			ame = r8_quiet(do.call(ame, c(list(Y1), smp))),
			lame = r8_quiet(do.call(lame, c(list(YL), smp))),
			ame_als = r8_quiet(ame_als(Y1, R = 1, mode = mode)),
			lame_als = r8_quiet(lame_als(YL, R = 1, mode = mode)),
			dynamic_fast = r8_quiet(lame(YL, R = 1, mode = mode, method = "als", dynamic_uv = TRUE, verbose = FALSE)),
			lame_multi = r8_quiet(do.call(lame_multi, c(list(list(p1 = YL, p2 = r8_net(2, 3, mode))), smp)))
		)
		fits$boot_ame = r8_quiet(ame_als_bootstrap(fits$ame_als, R = 40, verbose = FALSE))
		fits$lfo = r8_quiet(lfo(fits$lame, periods = 3))
		panels = list(ame = c("trace", "density", "gof", "effects"), lame = 1:4, ame_als = c("convergence", "gof", "effects", "positions"))
		for (k in names(fits)) {
			f = fits[[k]]
			pn = if (inherits(f, "ame_als")) panels$ame_als else if (inherits(f, "lame")) panels$lame else if (inherits(f, "ame")) panels$ame
			# a panel the fit lacks (a fast fit whose factor columns were dropped has no positions) is refused with its class
			for (w in pn) { r = r8_try(plot(f, which = w)); add(mode, k, paste("plot which", w), !inherits(r, "error") || inherits(r, "lame_plot_panel")) }
			add(mode, k, "plot(cex =) refused, class lame_plot_argument", inherits(r8_try(plot(f, cex = 2)), "lame_plot_argument"))
			if (!is.null(pn)) add(mode, k, "plot(which = bad) refused, class lame_bad_argument", inherits(r8_try(plot(f, which = "nonsense")), "lame_bad_argument"))
			a = r8_try(ggplot2::autoplot(f))
			add(mode, k, "autoplot is a ggplot", inherits(a, "ggplot"))
			if (is.null(pn)) {
				p = r8_try(plot(f))
				add(mode, k, "plot is the autoplot", inherits(p, "ggplot") && inherits(a, "ggplot") && identical(p$data, a$data))
			}
		}
	}
	grid = do.call(rbind, cells)
	expect_identical(grid[!grid$ok, c("mode", "class", "action")], grid[0, c("mode", "class", "action")])
	message(sprintf("R52 grid: %d / %d cells", sum(grid$ok), nrow(grid)))
})

test_that("R52: plot(<ame fit>, which =) refuses a panel the fit does not have, with its class", {
	Y = r8_net(1, 1, "unipartite")
	f = r8_quiet(ame(Y, R = 0, rvar = FALSE, cvar = FALSE, nscan = 20, burn = 5, odens = 1, verbose = FALSE, gof = FALSE))
	expect_error(plot(f, which = "effects"), class = "lame_plot_panel")
	g = r8_quiet(ame_als(Y, R = 0))
	expect_error(plot(g, which = "positions"), class = "lame_plot_panel")
	expect_error(plot(g, col = "red"), class = "lame_plot_argument")
})

test_that("R52: autoplot() of a fit with no coefficient, sender effect or position draws the traces plot() draws", {
	Y = r8_net(1, 1, "unipartite")
	Yo = matrix(findInterval(Y, stats::quantile(Y, c(0.25, 0.5, 0.75), na.rm = TRUE)), nrow(Y), dimnames = dimnames(Y)); diag(Yo) = NA
	f = r8_quiet(ame(Yo, family = "ordinal", R = 0, rvar = FALSE, cvar = FALSE, nscan = 20, burn = 5, odens = 1, verbose = FALSE, gof = FALSE))
	expect_identical(dim(f$BETA)[2], 0L)
	a = ggplot2::autoplot(f)
	expect_true(inherits(a, "ggplot"))
	expect_identical(class(a), class(trace_plot(f)))
	expect_error(ggplot2::autoplot(f, which = "beta"), class = "lame_plot_panel")
})
