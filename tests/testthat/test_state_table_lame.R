library(lame)

# the state-by-method table of lame() sampler fits of panels (helper-state-table.R, helper-state-table-lame.R)

test_that("the table holds every method registered for the classes of lame() panel fits", {
	# the S3 methods NAMESPACE registers for these classes, against the names of the table
	classes = c("lame", "ame", "summary.lame", "lame.sim", "lame_multi", "gof_temporal", "lfo_lame",
		"forecast_pit")
	reg = as.data.frame(getNamespaceInfo("lame", "S3methods")[, 1:2, drop = FALSE], stringsAsFactors = FALSE)
	names(reg) = c("generic", "class")
	reg = reg[reg$class %in% classes, , drop = FALSE]
	reg$generic = sub("^.*::", "", reg$generic)
	# the exact `$` of the lists the panel methods return is one shared function, tested class by class in
	# test_round10_entry.R; the table holds the one of the fits and of their summary
	reg = reg[!(reg$generic == "$" & reg$class %in% c("lame.sim", "gof_temporal", "lfo_lame", "forecast_pit")), , drop = FALSE]
	# a generic registered for ame and for lame dispatches to the lame method on a lame fit
	lame_gen = reg$generic[reg$class == "lame"]
	reg = reg[!(reg$class == "ame" & reg$generic %in% lame_gen), , drop = FALSE]
	reg$method = paste(reg$generic, sub("^ame$", "lame", reg$class), sep = ".")
	covered = unique(unlist(lapply(stt_methods_lame(), `[[`, "covers")))
	expect_identical(setdiff(unique(reg$method), covered), character(0))
})

test_that("states a release has broken run through every method but the plots (the CRAN subset)", {
	# a fit that dropped an actor, one with missing cells, a two-mode fit and a moving-terms fit; the
	# plots, which take most of a state's time, run with the whole table off CRAN
	keep = c("actor with no observed cell", "cells missing at random", "normal bipartite, rank 2",
		"dynamic_uv ar1, normal directed, rank 2")
	sts = Filter(function(s) s$name %in% keep, stt_states_lame())
	ms = Filter(function(m) !grepl("^(plot|autoplot|trace_plot|gof_plot|ab_plot|uv_plot)", m$name), stt_methods_lame())
	bad = stt_failures(stt_run(sts, ms, stt_refusals_lame()))
	expect_identical(bad, character(0), info = paste(bad, collapse = "\n"))
})

for (st in stt_states_lame()) {
	test_that(paste0("lame fit, ", st$name), {
		skip_on_cran()
		bad = stt_failures(stt_run(list(st), stt_methods_lame(), stt_refusals_lame()))
		expect_identical(bad, character(0), info = paste(bad, collapse = "\n"))
	})
}

# sharper statements of the causes the table found, each failing on 1.4.5 as released

lm_panel = function(n = 10, n_time = 3, family = "normal", nm = sprintf("a%02d", seq_len(n)), seed = 1) {
	set.seed(seed)
	X = lapply(seq_len(n_time), function(t) array(rnorm(n * n), c(n, n, 1), dimnames = list(nm, nm, "x1")))
	Y = lapply(X, function(x) {
		z = 0.5 * x[, , 1] + matrix(rnorm(n * n), n, n)
		y = z
		y[] = switch(family, normal = z, binary = 1 * (z > 0), ordinal = 1 + findInterval(z, c(-1, 0, 1)))
		diag(y) = NA; y
	})
	names(Y) = names(X) = paste0("t", seq_len(n_time))
	list(Y = Y, X = X)
}

test_that("a panel without names comes back in the order of the input", {
	skip_on_cran()
	d = lm_panel(n = 12)
	Y = lapply(d$Y, unname); Y[[1]][10, ] = Y[[1]][10, ] + 10
	fit = lame(unname(Y), R = 0, burn = 20, nscan = 100, odens = 5, chains = 1, verbose = FALSE)
	f = fitted(fit)[[1]]
	expect_identical(rownames(f), sprintf("a%02d", 1:12))
	expect_identical(unname(which.max(rowMeans(f, na.rm = TRUE))), 10L)
})

test_that("changing composition: predictions, temporal check, lfo refit and simulate(newdata) run on the period's actors", {
	skip_on_cran()
	set.seed(1); nm = sprintf("a%02d", 1:12)
	mk = function(a) { k = length(a); x = array(rnorm(k * k), c(k, k, 1), dimnames = list(a, a, "x1")); y = x[, , 1] + matrix(rnorm(k * k), k, k); diag(y) = NA; list(y = y, x = x) }
	d = list(mk(nm[-11]), mk(nm[-12]), mk(nm[-12]))
	Y = lapply(d, `[[`, "y"); X = lapply(d, `[[`, "x"); names(Y) = names(X) = c("t1", "t2", "t3")
	fit = lame(Y, Xdyad = X, R = 1, burn = 20, nscan = 100, odens = 5, chains = 1, verbose = FALSE)
	# each period's predictions hold the actors of that period, with no self-tie
	p = predict(fit, type = "link")
	expect_identical(lapply(p, dimnames), lapply(fit$YPM, dimnames))
	expect_false("a11" %in% rownames(p[[1]]))
	expect_true(all(vapply(p, function(m) all(is.na(diag(m))), logical(1))))
	expect_s3_class(gof_temporal(fit, n_rep = 10, seed = 1), "gof_temporal")
	expect_true(is.finite(lfo(fit, periods = 3, refit = TRUE, nscan = 40, burn = 10, odens = 5)$elpd_lfo))
	s = simulate(fit, nsim = 1, seed = 1, newdata = list(Xdyad = X))
	expect_identical(lapply(s$Y[[1]], dimnames), lapply(fit$YPM, dimnames))
})

test_that("simulate(newdata) places the user's covariates by name and keeps the fitted design elsewhere", {
	skip_on_cran()
	d = lm_panel()
	xr = lapply(d$X, function(x) matrix(rnorm(10), 10, 1, dimnames = list(dimnames(x)[[1]], "r1")))
	y = d$Y; y[[1]]["a04", ] = NA; y[[1]][, "a04"] = NA; y[[2]]["a04", ] = NA; y[[2]][, "a04"] = NA; y[[3]]["a04", ] = NA; y[[3]][, "a04"] = NA
	for (sym in c(FALSE, TRUE)) {
		yy = if (sym) lapply(y, function(m) { m[lower.tri(m)] = t(m)[lower.tri(m)]; m }) else y
		xx = if (sym) lapply(d$X, function(x) { x[, , 1] = (x[, , 1] + t(x[, , 1])) / 2; x }) else d$X
		fit = suppressMessages(lame(yy, Xdyad = xx, Xrow = xr, R = 1, symmetric = sym, burn = 20, nscan = 100, odens = 5, chains = 1, verbose = FALSE))
		expect_identical(fit$dropped_actors, "a04")
		ns = asNamespace("lame"); ord = ns$.fit_actor_order(fit); bn = dimnames(fit$BETA)[[2]]
		for (t in 1:3) {
			a = ns$.joint_new_design(fit, list(Xdyad = xx, Xrow = xr), t)
			b = ns$.lame_forecast_design(fit$Xlist[[t]], bn, ord$rows, ord$cols, length(ord$rows), length(ord$cols))
			off = array(row(b[, , 1]) != col(b[, , 1]), dim(b))
			expect_lt(max(abs(a - b)[off]), 1e-12)
		}
		# only the dyadic covariate given: the node covariate keeps its fitted design
		a = ns$.joint_new_design(fit, list(Xdyad = xx), 1)
		expect_lt(max(abs(a - ns$.lame_forecast_design(fit$Xlist[[1]], bn, ord$rows, ord$cols, 9, 9))[off]), 1e-12)
	}
})

test_that("a fit resumed from a checkpoint can be continued and updated", {
	skip_on_cran()
	d = lm_panel()
	ck = tempfile(fileext = ".rds")
	f1 = lame(d$Y, R = 1, burn = 20, nscan = 100, odens = 5, chains = 1, verbose = FALSE, checkpoint_path = ck, checkpoint_every = 20L)
	f2 = lame_resume(ck, nscan_more = 40L)
	unlink(ck)
	expect_null(f2$call$start_vals)
	expect_s3_class(lame_resume(f2, nscan_more = 20L), "lame")
	expect_s3_class(update(f2, nscan = 20, burn = 5), "lame")
})

test_that("residuals, simulate and predict(newdata) carry the data's period and actor names", {
	skip_on_cran()
	d = lm_panel()
	fit = lame(d$Y, Xdyad = d$X, R = 1, burn = 20, nscan = 100, odens = 5, chains = 1, verbose = FALSE)
	expect_identical(names(residuals(fit)), names(d$Y))
	expect_identical(names(residuals(fit, type = "pearson")), names(d$Y))
	for (ty in c("posterior", "approximate")) {
		s = simulate(fit, nsim = 1, seed = 1, type = ty)
		expect_identical(names(s$Y[[1]]), names(d$Y))
		expect_identical(dimnames(s$Y[[1]][[1]]), dimnames(d$Y[[1]]))
	}
	p = predict(fit, newdata = d$X)
	expect_identical(names(p), names(d$Y))
	expect_true(all(is.na(diag(p[[1]]))))
})

test_that("binary predict(newdata) at the fit's own covariates equals predict()", {
	skip_on_cran()
	d = lm_panel(family = "binary", n = 14)
	fit = lame(d$Y, Xdyad = d$X, R = 1, family = "binary", burn = 20, nscan = 100, odens = 5, chains = 1, verbose = FALSE)
	a = predict(fit, newdata = d$X); b = predict(fit)
	expect_lt(max(abs(unlist(a) - unlist(b)), na.rm = TRUE), 1e-12)
})

test_that("nobs(), glance() and read_log_lik() count each observed undirected dyad once", {
	skip_on_cran()
	set.seed(1); n = 12; nm = sprintf("a%02d", 1:n)
	Y = lapply(1:3, function(t) { y = 1 * (matrix(rnorm(n * n), n, n) > 0); y[lower.tri(y)] = t(y)[lower.tri(y)]; diag(y) = NA; dimnames(y) = list(nm, nm); y })
	f1 = lame(Y, R = 1, family = "binary", symmetric = TRUE, save_log_lik = TRUE, burn = 20, nscan = 100, odens = 5, chains = 1, verbose = FALSE)
	expect_identical(nobs(f1), as.integer(3 * n * (n - 1) / 2))
	expect_identical(glance(f1)$nobs, nobs(f1))
	expect_identical(ncol(read_log_lik(f1)), nobs(f1))
	f2 = lame(Y, R = 1, family = "binary", symmetric = TRUE, dynamic_ab = TRUE, sampler = "tempered", burn = 20, nscan = 100, odens = 5,
		chains = 1, verbose = FALSE)
	expect_identical(nobs(f2), nobs(f1))
	expect_identical(glance(f2)$nobs, nobs(f2))
	# the tempered default keeps the draws simulate() replicates from
	expect_s3_class(simulate(f2, nsim = 1, seed = 1), "lame.sim")
})

test_that("actor-specific slopes enter the joint replicates: the mean draw predictor is the fit's EZ", {
	skip_on_cran()
	d = lm_panel()
	fit = suppressWarnings(lame(d$Y, Xdyad = d$X, dynamic_beta_per_actor = "row", burn = 20, nscan = 100, odens = 5, chains = 1, verbose = FALSE))
	ns = asNamespace("lame"); st = ns$.joint_predictive_state(fit)
	for (t in 1:3) {
		m = Reduce(`+`, lapply(st$index, function(s) ns$.joint_predictor(fit, st, s, t))) / length(st$index)
		e = fit$EZ[[t]]; k = row(e) != col(e)
		expect_lt(max(abs(m[k] - e[k])), 1e-10)
	}
	expect_s3_class(simulate(fit, nsim = 1, seed = 1), "lame.sim")
})

test_that("a fit without moving terms forecasts its last fitted values without a warning", {
	skip_on_cran()
	d = lm_panel()
	fit = lame(d$Y, R = 0, burn = 20, nscan = 100, odens = 5, chains = 1, verbose = FALSE)
	expect_no_warning(p <- predict(fit, h = 1L, seed = 1))
	expect_length(p, 1L)
})

test_that("gof_temporal picks a statistic that varies for data-induced ordinal fits; undefined periods are NA", {
	skip_on_cran()
	d = lm_panel(family = "ordinal")
	fit = lame(d$Y, R = 1, family = "ordinal", burn = 20, nscan = 100, odens = 5, chains = 1, verbose = FALSE)
	expect_no_warning(g <- gof_temporal(fit, n_rep = 20, seed = 1))
	expect_identical(g$stat, "reciprocity")
	expect_false(g$degenerate)
	b = lm_panel(family = "binary"); b$Y$t2[] = 0; diag(b$Y$t2) = NA
	fb = lame(b$Y, R = 0, family = "binary", burn = 20, nscan = 100, odens = 5, chains = 1, verbose = FALSE)
	expect_no_warning(g <- gof_temporal(fb, stat = "reciprocity", n_rep = 20, seed = 1))
	expect_true(is.na(g$stat_obs_by_t[2]))
	expect_true(is.finite(g$slope_obs))
})

test_that("lfo refuses before refitting a moving fit on one period", {
	skip_on_cran()
	d = lm_panel(n_time = 2)
	fit = lame(d$Y, R = 1, dynamic_ab = TRUE, burn = 20, nscan = 100, odens = 5, chains = 1, verbose = FALSE)
	expect_error(lfo(fit, periods = 2, refit = TRUE), class = "lame_lfo_periods")
})
