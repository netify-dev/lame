library(lame)

# the state-by-method table of fast fits with moving terms, lame(..., method = "als") with dynamic_ab,
# dynamic_uv or dynamic_beta (helper-state-table.R, helper-state-table-dynamic_als.R)

test_that("the table holds every method registered for lame_dynamic_als, lame_als and ame_als", {
	# the S3 methods NAMESPACE registers for these classes, against the names of the table
	reg = stt_registry_dynamic_als(system.file("NAMESPACE", package = "lame"))
	gen = gsub('"', "", sub(" .*$", "", reg), fixed = TRUE)
	cls = sub("^[^ ]+ ", "", reg)
	# the print method of the summary class is the entry that prints a summary
	gen[cls == "summary.lame_dynamic_als"] = "summary"
	table_gen = unique(sub(" .*$", "", vapply(stt_methods_dynamic_als(), `[[`, "", "name")))
	missing = reg[!gen %in% table_gen]
	expect_identical(missing, character(0), info = paste(missing, collapse = ", "))
	expect_true(length(reg) > 20L)
})

for (st in stt_states_dynamic_als()) {
	test_that(paste0("dynamic_als fit, ", st$name), {
		skip_on_cran()
		bad = stt_failures(stt_run(list(st), stt_methods_dynamic_als(), stt_refusals_dynamic_als()))
		expect_identical(bad, character(0), info = paste(bad, collapse = "\n"))
	})
}

# focused checks of the causes the table found

sdy_small = function(seed = 1, n = 10, Tt = 3, family = "normal") {
	set.seed(seed)
	rn = sprintf("a%02d", seq_len(n)); u = rnorm(n); v = rnorm(n)
	Y = lapply(seq_len(Tt), function(t) {
		eta = 1.5 * outer(u, v) + matrix(rnorm(n * n), n, n)
		y = if (family == "binary") 1 * (eta > 0) else eta
		dimnames(y) = list(rn, rn); diag(y) = NA; y
	})
	names(Y) = paste0("y", seq_len(Tt))
	Y
}

test_that("predict(newdata) with node covariates that change by period gives the fitted predictor", {
	skip_on_cran()
	Y = sdy_small()
	rn = rownames(Y[[1]])
	X = lapply(Y, function(y) array(rnorm(100), c(10, 10, 1), list(rn, rn, "x")))
	Xr = lapply(Y, function(y) matrix(rnorm(10), 10, 1, dimnames = list(rn, "w")))
	for (db in list(FALSE, "row")) {
		fit = lame(Y, Xdyad = X, Xrow = Xr, family = "normal", dynamic_ab = TRUE, dynamic_beta = db, method = "als", verbose = FALSE)
		expect_lt(stt_gap(stats::predict(fit, newdata = fit$X, type = "link"), stats::predict(fit, type = "link")), 1e-10)
	}
})

test_that("procrustes_align keeps each period's product of rank-1 moving positions", {
	skip_on_cran()
	Y = sdy_small()
	fit = lame(Y, R = 1, family = "normal", dynamic_uv = TRUE, method = "als", verbose = FALSE)
	al = procrustes_align(fit)
	gap = max(sapply(1:3, function(t) max(abs(tcrossprod(al$U[, , t], al$V[, , t]) - tcrossprod(fit$U[, , t], fit$V[, , t])))))
	expect_lt(gap, 1e-10)
	Ys = lapply(Y, function(y) { y[lower.tri(y)] = t(y)[lower.tri(y)]; y })
	fs = lame(Ys, R = 1, family = "normal", dynamic_uv = TRUE, symmetric = TRUE, method = "als", verbose = FALSE)
	as = procrustes_align(fs)
	gap = max(sapply(1:3, function(t) max(abs(fs$L * tcrossprod(as$U[, , t]) - fs$L * tcrossprod(fs$U[, , t])))))
	expect_lt(gap, 1e-10)
})

test_that("procrustes_align(per_draw = TRUE) of static positions is refused, naming the call that applies", {
	skip_on_cran()
	y = sdy_small(Tt = 1)[[1]]
	fit = ame(y, R = 2, nscan = 40, burn = 10, odens = 2, chains = 1, seed = 1, verbose = FALSE)
	expect_error(procrustes_align(fit, per_draw = TRUE), "procrustes_align\\(fit\\)", class = "lame_procrustes_per_draw")
})

test_that("predict(plug_in = TRUE) of a binary fit gives the plug-in values of fitted()", {
	skip_on_cran()
	fit = lame(sdy_small(family = "binary"), family = "binary", dynamic_ab = TRUE, method = "als", verbose = FALSE)
	expect_lt(stt_gap(stats::predict(fit, plug_in = TRUE), stats::fitted(fit, plug_in = TRUE)), 1e-12)
	expect_lt(stt_gap(stats::predict(fit), stats::fitted(fit)), 1e-12)
})

test_that("residuals() names the periods", {
	skip_on_cran()
	fit = lame(sdy_small(), family = "normal", dynamic_ab = TRUE, method = "als", verbose = FALSE)
	expect_identical(names(stats::residuals(fit)), paste0("y", 1:3))
	expect_identical(names(stats::residuals(fit, plug_in = TRUE)), paste0("y", 1:3))
})

test_that("sampler-only functions refuse fast fits of every class with one message", {
	skip_on_cran()
	Y = sdy_small()
	fits = list(
		dynamic = lame(Y, R = 1, family = "normal", dynamic_ab = TRUE, method = "als", verbose = FALSE),
		panel = lame(Y, R = 1, family = "normal", method = "als", verbose = FALSE),
		one = ame(Y[[1]], R = 1, family = "normal", method = "als", verbose = FALSE)
	)
	calls = list(
		function(f) lfo(f), function(f) forecast_pit(f, y_future = Y[[1]]),
		function(f) trace_plot(f), function(f) detect_change_point(f),
		function(f) read_log_lik(f), function(f) snap_index_summary(f), function(f) lame_resume(f),
		function(f) compute_mcmc_diagnostics(list(f, f)), function(f) combine_ame_chains(list(f, f)))
	for (f in fits) for (cl in calls) {
		e = tryCatch(cl(f), error = function(e) e)
		expect_s3_class(e, "lame_fast_fit_refused")
		expect_match(conditionMessage(e), "this is a fast fit, which has none")
	}
})

test_that("positions the data do not support are retired, and uv_plot of the rank-0 fit says it has none", {
	skip_on_cran()
	set.seed(1); n = 12; rn = sprintf("a%02d", 1:n)
	al = rnorm(n, 0, 0.5); be = rnorm(n, 0, 0.5); u = rnorm(n); v = rnorm(n); Y = list()
	for (t in 1:3) {
		al = al + rnorm(n, 0, 0.2); be = be + rnorm(n, 0, 0.2); x = matrix(rnorm(n * n), n); e = rnorm(n * n)
		y = matrix(rpois(n * n, exp(0.4 * (0.2 + outer(al, be, "+") + 0.5 * x + 0.8 * outer(u, v)))), n, n, dimnames = list(rn, rn))
		diag(y) = NA; Y[[t]] = y
	}
	names(Y) = paste0("y", 1:3)
	expect_message(fit <- lame(Y, R = 1, family = "poisson", dynamic_uv = TRUE, method = "als", verbose = FALSE), class = "lame_als_retirement")
	expect_equal(fit$R, 0)
	expect_error(uv_plot(fit, plot_type = "trajectory"), class = "lame_no_positions")
})
