# rulings on the methods that two copies did differently: each behaviour has one rule now

.mr_quiet = function(expr) suppressWarnings(suppressMessages(expr))

.mr_panel = function(n = 8, TT = 3, seed = 2, scale = 1) {
	set.seed(seed)
	nm = sprintf("a%02d", seq_len(n))
	lapply(seq_len(TT), function(t) {
		m = scale * matrix(rnorm(n * n), n); diag(m) = NA; dimnames(m) = list(nm, nm); m
	})
}

test_that("the fit-check panel of plot.lame() is gof_plot(), with facet strip text of size 9", {
	skip_on_cran()
	fit = .mr_quiet(lame(.mr_panel(), R = 1, burn = 10, nscan = 40, odens = 2, seed = 1, verbose = FALSE, plot = FALSE, chains = 1, gof = TRUE))
	grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE)
	p = .mr_quiet(plot(fit, which = "gof"))
	expect_s3_class(p, "ggplot")
	expect_identical(p$theme$strip.text$size, 9)
	expect_identical(lame:::gof_theme()$strip.text$size, 9)
})

test_that("held-out PIT cells follow one rule by mode", {
	skip_on_cran()
	nm = c("a", "b", "c")
	fc = array(0, c(3, 3, 1, 2), dimnames = list(nm, nm, NULL, NULL))
	y = matrix(1, 3, 3, dimnames = list(nm, nm))
	held = function(fit) lame:::.lame_pit_heldout(y, fc, dim(fc), 1L, fit)
	expect_length(held(list(mode = "unipartite"))$ix, 6L)
	expect_length(held(list(mode = "unipartite", symmetric = TRUE))$ix, 3L)
	expect_length(held(list(mode = "bipartite"))$ix, 9L)
	fc2 = array(0, c(3, 2, 1, 2), dimnames = list(nm, nm[1:2], NULL, NULL))
	expect_error(lame:::.lame_pit_heldout(y[, 1:2], fc2, dim(fc2), 1L, list(mode = "unipartite")), "must be square")
})

test_that("approximate simulate() draws effects from a variance far below 0.01 at its own scale", {
	skip_on_cran()
	set.seed(2)
	Y = 1e-3 * matrix(rnorm(15 * 12), 15, 12, dimnames = list(sprintf("r%02d", 1:15), sprintf("c%02d", 1:12)))
	fit = .mr_quiet(ame(Y, R = 0, family = "normal", mode = "bipartite", burn = 50, nscan = 200, odens = 2, seed = 1,
		verbose = FALSE, plot = FALSE, chains = 1))
	va = mean(fit$VC[, "va"]); ve = mean(fit$VC[, "ve"])
	expect_lt(va, 1e-4)
	# no stored effects: every replicate draws its effects from the drawn va and vb
	f2 = fit
	for (nm in c("APM", "BPM", "a_samples", "b_samples")) f2[nm] = list(NULL)
	sims = simulate(f2, nsim = 200, seed = 4, type = "approximate")
	row_sd = sqrt(mean(vapply(sims$Y, function(y) stats::var(rowMeans(y)), 0)))
	expected = sqrt(va + ve / 12)
	expect_gt(row_sd, expected / 2)
	expect_lt(row_sd, expected * 2)
	# the noise of a normal replicate is on the data's scale as well
	expect_lt(stats::sd(unlist(sims$Y)), 0.01)
})

test_that("static additive effects of an approximate draw follow one per-side rule on both methods", {
	skip_on_cran()
	draw = lame:::.sim_effect_draw
	set.seed(1)
	smp = matrix(c(10, 20, 30), 3, 1)
	expect_identical(draw(smp, c(1, 2, 3), c(1, 1, 1), 3L, 1), c(10, 20, 30))
	expect_identical(draw(NULL, c(1, 2, 3), NULL, 3L, 1), c(1, 2, 3))
	jit = draw(NULL, c(1, 2, 3), c(1, 1, 1), 3L, 1)
	expect_false(identical(jit, c(1, 2, 3)))
	expect_length(draw(NULL, c(1, 2), c(1, 1), 3L, 1), 3L)
	# simulate.lame takes each side through the same function: a receiver without saved draws
	# still gets its posterior spread when the sender has saved draws
	fit = .mr_quiet(lame(.mr_panel(), R = 0, burn = 10, nscan = 40, odens = 2, seed = 1, verbose = FALSE, plot = FALSE,
		chains = 1, posterior_opts = posterior_options(save_ab = TRUE, thin_ab = 1)))
	expect_false(is.null(fit$a_samples))
	fit$b_samples = NULL
	seen = list()
	testthat::local_mocked_bindings(.sim_effect_draw = function(samples, pm, pm_sd, n_len, var) {
		seen[[length(seen) + 1L]] <<- c(saved = !is.null(samples), sd = !is.null(pm_sd))
		draw(samples, pm, pm_sd, n_len, var)
	}, .package = "lame")
	sims = simulate(fit, nsim = 1, seed = 2, type = "approximate")
	expect_length(seen, 2L)
	expect_identical(unname(seen[[1]]["saved"]), TRUE)
	expect_identical(unname(seen[[2]]), c(FALSE, !is.null(fit$BPM_sd)))
})

test_that("the approximate linear predictor tests the coefficients mapped onto the design", {
	skip_on_cran()
	X = array(1, c(3, 3, 2), dimnames = list(NULL, NULL, c("intercept", "x1")))
	X[1, 2, 2] = NA
	# the only nonzero coefficient has no design slice: nothing enters the sum, not 0 * NA
	EZ = lame:::.sim_linear_predictor(c(intercept = 0, x1 = 0, other = 2), X, 3L, 3L)
	expect_identical(EZ, matrix(0, 3, 3))
	EZ = lame:::.sim_linear_predictor(c(intercept = 0.5, x1 = 2), X, 3L, 3L)
	expect_equal(EZ[2, 1], 2.5)
	expect_true(is.na(EZ[1, 2]))
})

test_that("an ordinal approximate draw takes its categories from the fitted network on both methods", {
	skip_on_cran()
	ord = function(m) { y = matrix(as.numeric(cut(m, c(-Inf, -0.5, 0.5, Inf))), nrow(m), dimnames = dimnames(m)); diag(y) = NA; y }
	Yl = lapply(.mr_panel(n = 10, TT = 2), ord)
	fa = .mr_quiet(ame(Yl[[1]], R = 0, family = "ordinal", burn = 10, nscan = 40, odens = 2, seed = 1, verbose = FALSE,
		plot = FALSE, chains = 1))
	fl = .mr_quiet(lame(Yl, R = 0, family = "ordinal", burn = 10, nscan = 40, odens = 2, seed = 1, verbose = FALSE,
		plot = FALSE, chains = 1))
	expect_identical(lame:::.sim_ord_template(fa, 1L), fa$Y)
	sa = simulate(fa, nsim = 2, seed = 1, type = "approximate")
	expect_true(all(unlist(sa$Y) %in% c(NA, 1, 2, 3)))
	sl = simulate(fl, nsim = 2, seed = 1, type = "approximate")
	expect_true(all(unlist(sl$Y) %in% c(NA, 1, 2, 3)))
	# no network, no categories: the same refusal on both, with no fitted-mean stand-in
	fa$Y = NULL; fl$Y = NULL
	expect_error(simulate(fa, nsim = 1, seed = 1, type = "approximate"), class = "lame_simulate_no_network")
	expect_error(simulate(fl, nsim = 1, seed = 1, type = "approximate"), class = "lame_simulate_no_network")
})

test_that("data-induced ordinal cuts count a symmetric pair once in the replicate and the mean", {
	skip_on_cran()
	cuts = lame:::.predictive_ordinal_cuts
	set.seed(4)
	Z = matrix(rnorm(60), 20, 3); keep = rep(c(TRUE, FALSE), 10); p = c(0.3, 0.7)
	for (s in 1:3) expect_equal(cuts(Z, p, keep)[, s], unname(stats::quantile(Z[keep, s], p)))
	n = 7; Y = matrix(sample(1:3, n * n, TRUE), n); Y[lower.tri(Y)] = t(Y)[lower.tri(Y)]; diag(Y) = NA
	fit = list(family = "ordinal", mode = "unipartite", symmetric = TRUE, Y = Y,
		VC = matrix(c(1, 0), 1, dimnames = list(NULL, c("ve", "rho"))), BETA = array(0, c(1, 1)))
	eta = matrix(rnorm(n * n), n)
	calls = 0
	real = cuts
	testthat::local_mocked_bindings(.predictive_ordinal_cuts = function(Z, probs, keep) {
		calls <<- calls + 1; real(Z, probs, keep)
	}, .package = "lame")
	set.seed(5)
	rep1 = lame:::.predictive_observation(eta, fit, 1L)
	Zu = rep1$Z[upper.tri(rep1$Z)]
	cnt = tabulate(Y, 3)
	q = stats::quantile(Zu, cumsum(cnt / sum(cnt))[-3])
	expect_equal(rep1$Y[upper.tri(rep1$Y)], (1:3)[findInterval(Zu, q, left.open = TRUE) + 1L])
	lame:::.predictive_mean_draws(matrix(as.vector(eta)), fit, 1L, 1L, n, n)
	expect_equal(calls, 2)
})

test_that("ab_plot() snapshots of moving effects use the lollipop rules of static effects", {
	skip_on_cran()
	Y = .mr_panel(8, 3, seed = 6)
	fd = .mr_quiet(lame(Y, R = 0, dynamic_ab = TRUE, burn = 20, nscan = 100, odens = 5,
		chains = 1, verbose = FALSE, gof = FALSE))
	fs = .mr_quiet(lame(Y, R = 0, burn = 20, nscan = 100, odens = 5, chains = 1, verbose = FALSE, gof = FALSE))
	ps = list(
		static = ab_plot(fs, effect = "sender", sorted = TRUE),
		period = ab_plot(fd, effect = "sender", plot_type = "snapshot", time_point = 3, sorted = TRUE),
		average = ab_plot(fd, effect = "sender", plot_type = "snapshot", time_point = "average", sorted = TRUE)
	)
	for (p in ps) {
		expect_identical(ggplot2::as_label(p$mapping$x), "key")
		expect_match(p$labels$title, "\\(sorted\\)$")
		expect_equal(p$theme$axis.text.x$size, 10)
		expect_equal(p$theme$axis.text.x$angle, 45)
	}
	expect_match(ps$average$labels$title, "- average across time \\(sorted\\)$")
})

test_that("summary.ame() has one dynamic_ab field, a logical", {
	skip_on_cran()
	fa = .mr_quiet(ame(.mr_panel(8, 1, seed = 7)[[1]], R = 0, burn = 20, nscan = 100, odens = 5,
		verbose = FALSE, gof = FALSE))
	s = summary(fa)
	expect_equal(sum(names(s) == "dynamic_ab"), 1)
	expect_identical(s$dynamic_ab, FALSE)
})

test_that("the dropped-actor and unsettled-chain lines print before the coefficients on both methods", {
	skip_on_cran()
	Y = .mr_panel(8, 2, seed = 8)
	fits = list(
		ame = .mr_quiet(ame(Y[[1]], R = 0, burn = 20, nscan = 100, odens = 5, verbose = FALSE, gof = FALSE)),
		lame = .mr_quiet(lame(Y, R = 0, burn = 20, nscan = 100, odens = 5, chains = 1, verbose = FALSE, gof = FALSE))
	)
	for (f in fits) {
		s = summary(f)
		s$dropped_line = "DROPPEDLINE"; s$unsettled_line = "UNSETTLEDLINE"
		out = utils::capture.output(print(s))
		at = function(p) grep(p, out)[1]
		expect_lt(at("DROPPEDLINE"), at("Regression coefficients"))
		expect_lt(at("UNSETTLEDLINE"), at("Regression coefficients"))
		expect_lt(at("DROPPEDLINE"), at("UNSETTLEDLINE"))
	}
})
