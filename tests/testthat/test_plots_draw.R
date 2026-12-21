# plot() of every class draws its panels itself. A method that builds a ggplot and returns it
# invisibly shows nothing at the console and nothing in a script, so the pages are counted where
# grid and base graphics start one (stt_pages, helper-state-table.R); the state tables count the
# same on every state of ame(), lame(), ame_als() and the dynamic fast fits.

pd_quiet = function(x) suppressWarnings(suppressMessages(x))
pd_pages = function(expr) stt_pages(function() pd_quiet(expr))
pd_data = function() {
	set.seed(7); n = 10; nm = letters[1:n]
	Y = lapply(1:4, function(t) {m = matrix(rnorm(n * n), n, n, dimnames = list(nm, nm)); diag(m) = NA; m})
	X = lapply(1:4, function(t) array(rnorm(n * n), c(n, n, 1), dimnames = list(nm, nm, "d")))
	list(Y = Y, X = X)
}

test_that("plot() of an ame fit draws every panel it names", {
	pdf(NULL); on.exit(dev.off(), add = TRUE)
	d = pd_data()
	fit = pd_quiet(ame(d$Y[[1]], Xdyad = d$X[[1]], R = 1, burn = 5, nscan = 40, odens = 1, gof = TRUE, verbose = FALSE, chains = 1))
	expect_identical(pd_pages(plot(fit)), 1L)
	expect_identical(pd_pages(plot(fit, which = "trace")), 1L)
	expect_identical(pd_pages(plot(fit, which = "density")), 1L)
	expect_identical(pd_pages(plot(fit, which = 1, params = "beta")), 1L)
	expect_identical(pd_pages(plot(fit, which = "gof")), 1L)
	# additive effects and latent positions are one page each
	expect_identical(pd_pages(plot(fit, which = "effects")), 2L)
	expect_identical(pd_pages(plot(fit, which = 1:4)), 4L)
	# the panel is still returned, invisibly
	v = withVisible(pd_quiet(plot(fit)))
	expect_false(v$visible)
	expect_s3_class(v$value, "ggplot")
	# two chains, the default of ame()
	two = pd_quiet(ame(d$Y[[1]], Xdyad = d$X[[1]], R = 0, burn = 5, nscan = 40, odens = 1, gof = FALSE, verbose = FALSE))
	expect_identical(pd_pages(plot(two)), 1L)
	# plot = TRUE of the fitting call draws the same page
	expect_identical(pd_pages(ame(d$Y[[1]], R = 0, burn = 5, nscan = 40, odens = 1, gof = FALSE, verbose = FALSE, plot = TRUE, chains = 2)), 1L)
	expect_identical(pd_pages(ame(d$Y[[1]], R = 0, burn = 5, nscan = 40, odens = 1, gof = FALSE, verbose = FALSE, plot = TRUE, chains = 1)), 1L)
	expect_identical(pd_pages(ame(d$Y[[1]], R = 0, burn = 5, nscan = 40, odens = 1, gof = FALSE, verbose = FALSE, plot = FALSE, chains = 1)), 0L)
	# a fit with nothing to trace draws the panel it has
	bare = pd_quiet(ame(d$Y[[1]], R = 0, rvar = FALSE, cvar = FALSE, dcor = FALSE, intercept = FALSE, family = "binary",
		burn = 5, nscan = 40, odens = 1, gof = TRUE, verbose = FALSE, chains = 1))
	expect_gte(pd_pages(plot(bare)), 1L)
})

test_that("plot() of a lame fit draws every panel it names", {
	pdf(NULL); on.exit(dev.off(), add = TRUE)
	d = pd_data()
	fit = pd_quiet(lame(d$Y[1:3], Xdyad = d$X[1:3], R = 1, family = "normal", burn = 5, nscan = 40, odens = 1,
		verbose = FALSE, plot = FALSE, chains = 1, gof = TRUE))
	# each panel a page of its own: traces with densities, fit checks, additive effects, positions
	expect_identical(pd_pages(plot(fit)), 4L)
	expect_identical(pd_pages(plot(fit, which = 1)), 1L)
	expect_identical(pd_pages(plot(fit, which = 1:2)), 1L)
	expect_identical(pd_pages(plot(fit, which = c("trace", "density"))), 1L)
	expect_identical(pd_pages(plot(fit, which = "gof")), 1L)
	expect_identical(pd_pages(plot(fit, which = 4)), 2L)
	expect_identical(pd_pages(plot(fit, ask = FALSE)), 4L)
	# the panels are the figures of the functions that draw them alone, two chains as two lines
	two = pd_quiet(lame(d$Y[1:3], Xdyad = d$X[1:3], R = 1, family = "normal", burn = 5, nscan = 40, odens = 1,
		verbose = FALSE, plot = FALSE, chains = 2, gof = TRUE))
	built = function(p) ggplot2::ggplot_build(p)$data
	got = pd_quiet(plot(two))
	expect_named(got, c("trace", "gof", "effects", "positions"))
	expect_equal(built(got$trace[[1]]), built(pd_quiet(trace_plot(two))[[1]]))
	expect_equal(built(got$gof), built(pd_quiet(gof_plot(two))))
	# senders and receivers side by side: both sets of effects are on the page
	expect_equal(built(got$effects), built(pd_quiet(ab_plot(two, effect = "both"))))
	expect_setequal(as.character(unique(got$effects$data$margin)), c("Sender effects (a)", "Receiver effects (b)"))
	expect_equal(built(got$positions), built(pd_quiet(uv_plot(two))))
	# a single page of every panel cannot be read and is gone, with its argument
	expect_error(plot(fit, pages = "multiple"), class = "lame_plot_argument")
	# a panel the fit cannot supply is left out with a word; none left, no page
	bare = pd_quiet(lame(d$Y[1:3], R = 0, family = "normal", burn = 5, nscan = 40, odens = 1, verbose = FALSE, plot = FALSE, chains = 1, gof = FALSE))
	expect_message(expect_identical(stt_pages(function() plot(bare, which = "gof")), 0L), "No plots generated")
	expect_identical(pd_pages(plot(bare)), 2L)
	expect_gte(pd_pages(lame(d$Y[1:3], R = 0, family = "normal", burn = 5, nscan = 40, odens = 1, verbose = FALSE, plot = TRUE, chains = 2)), 1L)
	expect_gte(pd_pages(lame(d$Y[1:3], R = 0, family = "normal", burn = 5, nscan = 40, odens = 1, verbose = FALSE, plot = TRUE, chains = 1)), 1L)
	expect_identical(pd_pages(lame(d$Y[1:3], R = 0, family = "normal", burn = 5, nscan = 40, odens = 1, verbose = FALSE, plot = FALSE, chains = 1)), 0L)
})

test_that("plot() of the fast fits draws every panel it names", {
	pdf(NULL); on.exit(dev.off(), add = TRUE)
	d = pd_data()
	fits = list(
		ame_als = pd_quiet(ame_als(d$Y[[1]], Xdyad = d$X[[1]], R = 1, verbose = FALSE)),
		lame_als = pd_quiet(lame_als(d$Y[1:3], Xdyad = d$X[1:3], R = 1, verbose = FALSE)),
		dynamic = pd_quiet(lame(d$Y[1:3], Xdyad = d$X[1:3], R = 1, dynamic_uv = TRUE, method = "als", verbose = FALSE, plot = FALSE))
	)
	for (nm in names(fits)) {
		expect_identical(pd_pages(plot(fits[[nm]])), 1L, label = paste(nm, "default"))
		for (w in c("convergence", "gof", "effects", "positions")) {
			expect_gte(pd_pages(plot(fits[[nm]], which = w)), 1L, label = paste(nm, w))
		}
		expect_gte(pd_pages(plot(fits[[nm]], which = 1:4)), 4L, label = paste(nm, "all panels"))
	}
})

test_that("plot() of a bootstrap, a pooled multi-panel fit, a leave-future-out table and a PIT check draws its figure", {
	pdf(NULL); on.exit(dev.off(), add = TRUE)
	d = pd_data()
	bt = pd_quiet(ame_als_bootstrap(ame_als(d$Y[[1]], R = 1, verbose = FALSE), R = 40, seed = 1, verbose = FALSE))
	expect_identical(pd_pages(plot(bt)), 1L)
	multi = pd_quiet(lame_multi(list(d$Y[1:3], d$Y[1:3]), Xdyad_list = list(d$X[1:3], d$X[1:3]), R = 1, burn = 5, nscan = 30, odens = 1, verbose = FALSE))
	expect_identical(pd_pages(plot(multi)), 1L)
	fit = pd_quiet(lame(d$Y[1:3], R = 0, family = "normal", dynamic_ab = TRUE, burn = 5, nscan = 40, odens = 1,
		verbose = FALSE, plot = FALSE, chains = 1))
	expect_identical(pd_pages(plot(lfo(fit, periods = 3, refit = FALSE))), 1L)
	pit = pd_quiet(forecast_pit(fit, y_future = d$Y[4]))
	expect_identical(pd_pages(plot(pit)), 1L)
	v = withVisible(plot(pit))
	expect_false(v$visible)
	expect_s3_class(v$value, "ggplot")
	# autoplot() of the same objects only builds the figure
	expect_identical(pd_pages(ggplot2::autoplot(pit)), 0L)
	expect_identical(pd_pages(ggplot2::autoplot(bt)), 0L)
})

test_that("a map of moving positions names its period, and each panel of the effects is sorted on its own", {
	pdf(NULL); on.exit(dev.off(), add = TRUE)
	d = pd_data()
	Y = stats::setNames(d$Y[1:3], c("2001", "2002", "2003"))
	g = pd_quiet(lame(Y, R = 1, family = "normal", dynamic_uv = TRUE, burn = 5, nscan = 40, odens = 1, verbose = FALSE, plot = FALSE, chains = 1))
	expect_match(pd_quiet(uv_plot(g))$labels$caption, "Positions at period 2003.", fixed = TRUE)
	expect_match(pd_quiet(uv_plot(g, time_point = 1))$labels$caption, "Positions at period 2001.", fixed = TRUE)
	expect_match(pd_quiet(uv_plot(g, time_point = "average"))$labels$caption, "Positions averaged over the periods.", fixed = TRUE)
	expect_match(pd_quiet(plot(g, which = "effects"))$positions$labels$caption, "Positions at period 2003.", fixed = TRUE)
	# the average of an actor absent from a period is over the periods it is present in
	U = array(c(1, 2, 3, NA, 5, 9), c(2, 1, 3), dimnames = list(c("a", "b"), NULL, c("t1", "t2", "t3")))
	avg = pd_quiet(lame:::.uv_snapshot_period(U, NULL, "average"))$U
	expect_equal(unname(avg[, 1]), c(mean(c(1, 3, 5)), mean(c(2, 9))))
	# fast fit, both sides: each panel in the order of its own effects, each value under its own actor
	f = pd_quiet(ame_als(d$Y[[1]], R = 1, verbose = FALSE))
	b = ab_plot(f, effect = "both")$data
	expect_setequal(as.character(unique(b$effect)), c("Sender", "Receiver"))
	for (side in unique(b$effect)) {
		k = b[b$effect == side, ]
		shown = levels(b$key)[levels(b$key) %in% as.character(k$key)]
		expect_identical(sub("^.*\r", "", shown), as.character(k$actor[order(k$value)]), label = paste("order of the", side, "panel"))
	}
	expect_equal(b$value[b$effect == "Sender"], unname(f$a[as.character(b$actor[b$effect == "Sender"])]))
	expect_equal(b$value[b$effect == "Receiver"], unname(f$b[as.character(b$actor[b$effect == "Receiver"])]))
})

test_that("the effects pages of plot() hold every side the fit has", {
	pdf(NULL); on.exit(dev.off(), add = TRUE)
	d = pd_data()
	built = function(p) ggplot2::ggplot_build(p)$data
	args = list(R = 0, family = "normal", burn = 5, nscan = 40, odens = 1, verbose = FALSE, plot = FALSE, chains = 1, gof = FALSE)
	# effects that move over the periods: the trajectories of the senders, then of the receivers
	mov = pd_quiet(do.call(lame, c(list(d$Y[1:3], dynamic_ab = TRUE), args)))
	expect_identical(pd_pages(plot(mov, which = "effects")), 2L)
	got = pd_quiet(plot(mov, which = "effects"))
	expect_named(got, c("effects", "effects_receiver"))
	expect_equal(built(got$effects), built(pd_quiet(ab_plot(mov, effect = "sender", plot_type = "trajectory"))))
	expect_equal(built(got$effects_receiver), built(pd_quiet(ab_plot(mov, effect = "receiver", plot_type = "trajectory"))))
	# one side fitted: that side alone
	one = pd_quiet(do.call(lame, c(list(d$Y[1:3], rvar = FALSE), args)))
	expect_equal(built(pd_quiet(plot(one, which = "effects"))), built(pd_quiet(ab_plot(one, effect = "receiver"))))
	# two-mode: row and column effects side by side
	yb = lapply(d$Y[1:3], function(y) y[1:5, 6:nrow(y)])
	bip = pd_quiet(do.call(lame, c(list(yb, mode = "bipartite"), args)))
	expect_equal(built(pd_quiet(plot(bip, which = "effects"))), built(pd_quiet(ab_plot(bip, effect = "both"))))
	# ame and the fast fits draw both sides too
	am = pd_quiet(do.call(ame, c(list(d$Y[[1]]), args)))
	expect_equal(built(pd_quiet(plot(am, which = "effects"))), built(pd_quiet(ab_plot(am, effect = "both"))))
	fa = pd_quiet(ame_als(d$Y[[1]], R = 0, verbose = FALSE))
	expect_equal(built(pd_quiet(plot(fa, which = "effects"))), built(pd_quiet(ab_plot(fa, effect = "both"))))
})
