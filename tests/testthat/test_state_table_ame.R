library(lame)

# the state-by-method table of ame() sampler fits of one network (helper-state-table.R, helper-state-table-ame.R)

test_that("the table holds every method registered for ame, summary.ame and ame.sim", {
	# the S3 methods NAMESPACE registers for these classes, against the names of the table
	s3 = getNamespaceInfo("lame", "S3methods")
	mine = s3[s3[, 2] %in% c("ame", "summary.ame", "ame.sim"), , drop = FALSE]
	registered = unique(paste(sub(".*::", "", mine[, 1]), mine[, 2], sep = "."))
	# the exact `$` of a simulation is the shared function of every list, tested class by class in test_round10_entry.R
	registered = setdiff(registered, "$.ame.sim")
	# the entry of the table that calls each registered method
	in_table = c(
		"$.ame" = "$ exact", "$.summary.ame" = "$ exact of the summary",
		as_draws.ame = "as_draws", coef.ame = "coef", confint.ame = "confint", fitted.ame = "fitted",
		formula.ame = "formula", glance.ame = "glance", tidy.ame = "tidy", autoplot.ame = "autoplot beta",
		latent_positions.ame = "latent_positions", logLik.ame = "logLik", loo.ame = "loo", waic.ame = "waic",
		nobs.ame = "nobs", plot.ame = "plot", predict.ame = "predict response", print.ame = "print",
		prior_summary.ame = "prior_summary", residuals.ame = "residuals",
		simulate.ame = "simulate seeded twice", summary.ame = "summary printed", update.ame = "update",
		vcov.ame = "vcov", print.summary.ame = "summary printed", print.ame.sim = "print and summary of a simulation",
		summary.ame.sim = "print and summary of a simulation"
	)
	expect_identical(setdiff(registered, names(in_table)), character(0))
	table_names = vapply(stt_methods_ame(), `[[`, "", "name")
	expect_identical(setdiff(unname(in_table), table_names), character(0))
})

for (st in stt_states_ame()) {
	test_that(paste0("ame fit, ", st$name), {
		skip_on_cran()
		bad = stt_failures(stt_run(list(st), stt_methods_ame(), stt_refusals_ame()))
		expect_identical(bad, character(0), info = paste(bad, collapse = "\n"))
	})
}

# focused tests of the causes closed in the table (each failed on 1.4.5 as released for review)

test_that("ame fit of one network: link predictions hold NA on the one-mode diagonal and carry the actor names", {
	skip_on_cran()
	d = stt_ame_data$nrm
	fit = stt_ame_fit(d$Y, Xdyad = d$Xdyad, R = 1, nscan = 100, burn = 20)
	for (v in list(predict(fit, type = "link"), reconstruct_EZ(fit), predict(fit, newdata = d$Xdyad, type = "link"))) {
		expect_true(all(is.na(diag(v))))
		expect_false(anyNA(v[row(v) != col(v)]))
		expect_identical(dimnames(v), dimnames(fitted(fit)))
	}
	expect_equal(predict(fit, newdata = d$Xdyad, type = "link"), predict(fit, type = "link"), tolerance = 1e-8)
})

test_that("ame fit with no coefficient: link, intervals and tidy table", {
	skip_on_cran()
	fit = stt_ame_fit(stt_ame_data$bip_ord$Y, R = 1, mode = "bipartite", family = "ordinal", nscan = 100, burn = 20)
	expect_identical(ncol(fit$BETA), 0L)
	expect_false(anyNA(predict(fit, type = "link")))
	expect_false(anyNA(reconstruct_EZ(fit)))
	expect_identical(colnames(confint(fit)), c("2.5%", "97.5%"))
	ci = confint(fit, parm = c("va", "ve"), level = 0.9)
	expect_identical(rownames(ci), c("va", "ve"))
	expect_equal(unname(ci), unname(t(apply(fit$VC[, c("va", "ve")], 2, quantile, c(0.05, 0.95)))))
	expect_false(any(c("conf.low", "conf.high") %in% names(tidy(fit, conf.int = FALSE))))
	expect_silent(residuals(fit, type = "pearson"))
})

test_that("data-induced ordinal ame fit: a newdata response is an expected category by the rule of YPM", {
	skip_on_cran()
	d = stt_ame_data$ord
	fit = stt_ame_fit(d$Y, Xdyad = d$Xdyad, R = 1, family = "ordinal", nscan = 100, burn = 20)
	set.seed(3); before = .Random.seed
	p1 = predict(fit, newdata = d$Xdyad, type = "response")
	expect_identical(.Random.seed, before)
	expect_identical(predict(fit, newdata = d$Xdyad, type = "response"), p1)
	y = fit$Y[!is.na(fit$Y)]
	expect_true(all(p1[!is.na(p1)] >= min(y) & p1[!is.na(p1)] <= max(y)))
	# the fitted design reproduces fitted() up to the Monte Carlo error of one replicate per draw
	expect_true(stt_ame_newdata_same(p1, fitted(fit), fit))
	# and a shift of a tenth of a category is caught
	expect_false(stt_ame_newdata_same(p1 + 0.1, fitted(fit), fit))
	expect_identical(is.na(p1), is.na(fitted(fit)))
})

test_that("ame fit: approximate replicates carry the actor names", {
	skip_on_cran()
	fit = stt_ame_fit(stt_ame_data$nrm_sym$Y, R = 1, symmetric = TRUE, nscan = 100, burn = 20)
	nm = rownames(fit$Y)
	s = simulate(fit, nsim = 1, seed = 1, type = "approximate", return_latent = TRUE)
	expect_identical(dimnames(s$Y[[1]]), dimnames(fit$YPM))
	expect_identical(dimnames(s$Z[[1]]), dimnames(fit$YPM))
})

test_that("ame_parallel and lame_parallel fits record a call that update() and lame_resume() evaluate", {
	skip_on_cran()
	d = stt_ame_data$bin
	fit = ame_parallel(d$Y, n_chains = 2, cores = 1, R = 1, family = "binary", nscan = 60, burn = 10, odens = 5, seed = 1, verbose = FALSE)
	expect_identical(fit$call[[1]], as.name("ame"))
	expect_identical(fit$call$chains, 2)
	expect_s3_class(suppressWarnings(update(fit, nscan = 40)), "ame")
	expect_s3_class(suppressWarnings(lame_resume(fit, nscan_more = 20)), "ame")
	ys = list(t1 = d$Y, t2 = d$Y)
	fl = suppressWarnings(lame_parallel(ys, n_chains = 2, cores = 1, family = "binary", nscan = 60, burn = 10, odens = 5, verbose = FALSE))
	expect_identical(fl$call[[1]], as.name("lame"))
	expect_s3_class(suppressWarnings(update(fl, nscan = 40)), "lame")
})

test_that("refusals of ame fits say what the fit lacks and what to call instead", {
	skip_on_cran()
	f0 = stt_ame_fit(stt_ame_data$nrm$Y, R = 0, nscan = 60, burn = 10, gof = FALSE)
	refit = "Refit with `R >= 1`"
	expect_error(uv_plot(f0), refit, fixed = TRUE)
	expect_error(latent_similarity(f0, "row"), refit, fixed = TRUE)
	expect_error(gof_plot(f0), "gof(fit)", fixed = TRUE)
	fo = stt_ame_fit(stt_ame_data$ord_sym$Y, R = 1, family = "ordinal", symmetric = TRUE, nscan = 60, burn = 10)
	expect_error(trace_plot(fo, params = "beta"), "params = \"variance\"", fixed = TRUE)
	wrap = function(...) ame(..., nscan = 60, burn = 10, odens = 5, chains = 1, seed = 1, verbose = FALSE)
	fw = wrap(stt_ame_data$nrm$Y, R = 1)
	# the arguments passed on through `...` are among those the fit carries (R49); a fit without them is refused
	expect_identical(NROW(update(fw, nscan = 20)$BETA), 4L)
	fw$call_values = NULL
	expect_error(update(fw, nscan = 20), "update(fit, Y = ...)", fixed = TRUE)
})

test_that("reconstruct_UVPM of a two-mode lame fit with moving positions carries actor and period names", {
	skip_on_cran()
	d = stt_ame_data$bip_bin
	ys = list(t1 = d$Y, t2 = d$Y, t3 = d$Y)
	fit = suppressWarnings(lame(ys, R_row = 1, R_col = 1, mode = "bipartite", family = "binary", dynamic_uv = TRUE,
		nscan = 60, burn = 10, odens = 5, chains = 1, seed = 1, verbose = FALSE))
	v = reconstruct_UVPM(fit)
	expect_identical(dimnames(v), list(rownames(d$Y), colnames(d$Y), c("t1", "t2", "t3")))
})

# the one test of the table that runs on CRAN: a state of the kinds a release has broken (a two-mode
# fit, an actor left out, cells missing, no regression coefficient) through every method of the table
test_that("ame fit on CRAN: two-mode ordinal fit with an actor left out and cells missing, every method", {
	st = Filter(function(s) s$name == "two-mode ordinal R1, a row actor with no observed cell and cells missing", stt_states_ame())
	expect_length(st, 1L)
	bad = stt_failures(stt_run(st, stt_methods_ame(), stt_refusals_ame()))
	expect_identical(bad, character(0), info = paste(bad, collapse = "\n"))
})
