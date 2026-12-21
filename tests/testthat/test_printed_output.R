# printed summaries: no NA cell for a fitted quantity, one definition of effective sample size, and the
# helpers that report on a fit (held-out scores, chain diagnostics)
skip_on_cran()

po_quiet = function(expr) suppressMessages(suppressWarnings(expr))
po_panel = function(n = 10L, nt = 3L, seed = 5, family = "normal") {
	set.seed(seed)
	nm = sprintf("a%02d", seq_len(n))
	X = lapply(seq_len(nt), function(t) array(rnorm(n * n), c(n, n, 1L), dimnames = list(nm, nm, "x")))
	Y = lapply(seq_len(nt), function(t) {
		z = 0.5 * X[[t]][, , 1] + outer(rnorm(n, 0, 0.4), rnorm(n, 0, 0.4), "+") + matrix(rnorm(n * n), n)
		m = if (family == "binary") 1 * (z > 0) else z
		diag(m) = NA; dimnames(m) = list(nm, nm); m
	})
	list(Y = Y, X = X)
}
po_text = function(x) paste(capture.output(print(x)), collapse = "\n")
# the lines of a printed summary between two headings
po_section = function(txt, from, to) {
	lines = strsplit(txt, "\n")[[1L]]
	i = grep(from, lines)[1L]
	j = grep(to, lines)
	j = j[j > i][1L]
	paste(lines[seq(i, j - 1L)], collapse = "\n")
}

test_that("a dynamic intercept prints its mean level, interval, R-hat and ESS with no NA cell", {
	d = po_panel(family = "binary")
	fit = po_quiet(lame(
		d$Y, Xdyad = d$X, family = "binary", R = 1, dynamic_ab = TRUE, burn = 50, nscan = 400, odens = 4,
		seed = 1, chains = 2, verbose = FALSE, gof = FALSE, prior = list(chain_extensions = 0)
	))
	txt = po_text(summary(fit))
	coefs = po_section(txt, "Regression coefficients", "Variance components")
	expect_false(grepl("NA", coefs))
	expect_match(coefs, "Coefficient paths")
	paths = po_section(coefs, "Coefficient paths", "by period|Dynamic coefficients per period")
	expect_match(paths, "intercept")
	expect_match(paths, "Rhat")
	expect_match(paths, "ESS")
	expect_false(grepl("z_value|p_value", paths))
	# the stored table keeps its z and p-value columns, NA for a path
	expect_true(is.na(summary(fit)$beta["intercept", "z_value"]))
	expect_true(is.finite(summary(fit)$beta["intercept", "ESS"]))
})

test_that("the ESS of a summary is the total over the chains, the fewest over the periods of a path", {
	d = po_panel(family = "binary")
	fit = po_quiet(lame(
		d$Y, Xdyad = d$X, family = "binary", R = 1, dynamic_ab = TRUE, burn = 50, nscan = 400, odens = 4,
		seed = 1, chains = 2, verbose = FALSE, gof = FALSE, prior = list(chain_extensions = 0)
	))
	s = summary(fit)
	g = fit$rhat
	ess = fit$diagnostics$ess
	expect_equal(unname(s$variance["va", "ESS"]), unname(ess["va"]))
	per = grep("^intercept\\[", names(ess))
	expect_equal(unname(s$beta["intercept", "ESS"]), min(ess[per]))
	# R-hat of the path stays the largest over the periods
	gp = which(startsWith(g$parameter, "intercept["))
	expect_equal(unname(s$beta["intercept", "Rhat"]), max(g$rhat[gp]))
	# fit$rhat counts effective draws per split chain, the summary the total over the chains
	expect_true(s$variance["va", "ESS"] > g$ess[g$parameter == "va"])
})

test_that("a fit of one chain has no ESS column", {
	d = po_panel()
	fit = po_quiet(ame(d$Y[[1L]], Xdyad = d$X[[1L]], R = 1, burn = 50, nscan = 400, odens = 2, seed = 3, verbose = FALSE,
		plot = FALSE, gof = FALSE, chains = 1))
	expect_false(any(c("ESS", "Rhat") %in% colnames(summary(fit)$beta)))
})

test_that("a fit does not monitor or print a quantity that is not in the model", {
	d = po_panel(family = "binary")
	fit = po_quiet(ame(d$Y[[1L]], family = "binary", R = 0, burn = 50, nscan = 300, odens = 2, seed = 2, verbose = FALSE,
		plot = FALSE, gof = FALSE, chains = 2, dcor = FALSE, prior = list(chain_extensions = 0)))
	expect_false(any(c("ve", "rho") %in% fit$rhat$parameter))
	expect_false(any(c("ve", "rho") %in% names(fit$diagnostics$ess)))
	expect_false(anyNA(fit$rhat$rhat))
	s = summary(fit)
	vc = po_section(po_text(s), "Variance components", "va = ")
	expect_false(grepl("\nrho|\nve", vc))
	expect_false(grepl("rho =", po_text(s)))
	expect_true("rho" %in% rownames(s$variance))
})

test_that("a sampler fit with reciprocity keeps its rho row", {
	d = po_panel()
	fit = po_quiet(ame(d$Y[[1L]], R = 0, burn = 50, nscan = 200, odens = 2, seed = 2, verbose = FALSE, plot = FALSE,
		gof = FALSE, chains = 1))
	expect_match(po_section(po_text(summary(fit)), "Variance components", "va = "), "\nrho")
})

test_that("the fast route prints no NA row and says in one line why a quantity is missing", {
	data(addhealthc3)
	X = addhealthc3$X
	f = po_quiet(ame_als(addhealthc3$Y, Xrow = X, Xcol = X, R = 2, family = "poisson", seed = 1))
	for (txt in c(po_text(f), po_text(summary(f)))) {
		vc = po_section(txt, "Variance components", "va/vb")
		expect_false(grepl("NA", vc))
		expect_false(grepl("\nrho +[-0-9]", vc))
		expect_match(gsub("[[:space:]|]+", " ", vc), "rho is not reported: the dispersion test does not confirm the latent noise it describes \\(p = 0\\.78")
		expect_false(grepl("not estimated", txt))
	}
	# the stored numbers are as before: rho is NA, and the standard errors are kept
	expect_true(is.na(f$VC[["rho"]]))
	expect_true(is.finite(f$VC_se[["ve"]]))
})

test_that("a symmetric fit, a fit without a dyadic correlation and a missing estimate print no NA row", {
	set.seed(4)
	n = 20L
	nm = sprintf("a%02d", seq_len(n))
	x = matrix(rnorm(n * n), n); x = (x + t(x)) / 2
	y = 0.5 * x + outer(rnorm(n, 0, 0.5), rnorm(n, 0, 0.5), "+") + matrix(rnorm(n * n), n)
	y = (y + t(y)) / 2; diag(y) = NA; dimnames(y) = dimnames(x) = list(nm, nm)
	f = po_quiet(ame_als(y, Xdyad = array(x, c(n, n, 1L), dimnames = list(nm, nm, "x")), R = 1, family = "normal", symmetric = TRUE, seed = 1))
	vc = po_section(po_text(f), "Variance components", "va")
	expect_false(grepl("NA", vc))
	expect_match(gsub("[[:space:]]+", " ", po_text(f)), "cab, vb and rho are not parameters of a symmetric model")
	g = po_quiet(ame_als(y, Xdyad = array(x, c(n, n, 1L), dimnames = list(nm, nm, "x")), R = 1, family = "normal", dcor = FALSE, seed = 1))
	vc = po_section(po_text(g), "Variance components", "va/vb")
	expect_false(grepl("NA", vc))
	expect_false(grepl("\nrho +[-0-9]", vc))
	# dcor = FALSE: no dyadic correlation in the model, so no rho and no note about it, as the sampler prints it
	expect_false(grepl("rho = ", gsub("[[:space:]]+", " ", po_text(g))))
	# the table helper drops a row without estimate and says so
	tab = cbind(Estimate = c(va = 1, cab = 0.1, vb = 1, rho = NA, ve = 1), Std.Error = c(0.1, 0.1, 0.1, NA, 0.1))
	out = .ae_vc_print(list(family = "binary", mode = "unipartite", symmetric = FALSE), tab, "rho is not reported: no reciprocal pairs.")
	expect_identical(rownames(out$table), c("va", "cab", "vb"))
	expect_identical(out$notes, "rho is not reported: no reciprocal pairs.")
	expect_false(grepl("rho", out$legend))
})

test_that("evaluate_heldout thresholds a non-0/1 binary outcome at zero with the fitters' warning", {
	y = c(-2, 3, 0.5, -1); p = c(.2, .9, .7, .4)
	expect_warning(r <- evaluate_heldout(y, p, rep(TRUE, 4), family = "binary"), class = "lame_als_thresholded")
	expect_equal(r$brier, mean((p - c(0, 1, 1, 0))^2))
	expect_no_warning(evaluate_heldout(c(0, 1, 1, 0), p, rep(TRUE, 4), family = "binary"))
})

test_that("evaluate_heldout refuses held-out cells of a single class", {
	y = c(0, 0, 0, 1); p = c(.2, .3, .1, .9)
	expect_error(evaluate_heldout(y, p, c(TRUE, TRUE, TRUE, FALSE), family = "binary"), "single class")
	expect_warning(
		expect_error(evaluate_heldout(c(-1, -2, 3, 4), p, c(TRUE, TRUE, FALSE, FALSE), family = "binary"), "single class"),
		class = "lame_als_thresholded"
	)
})

test_that("compute_mcmc_diagnostics accepts a fit of several chains and refuses one of a single chain", {
	d = po_panel()
	fit = po_quiet(ame(d$Y[[1L]], R = 0, burn = 50, nscan = 300, odens = 2, seed = 2, verbose = FALSE, plot = FALSE,
		gof = FALSE, chains = 2, prior = list(chain_extensions = 0)))
	expect_identical(compute_mcmc_diagnostics(fit), fit$diagnostics)
	one = po_quiet(ame(d$Y[[1L]], R = 0, burn = 50, nscan = 100, odens = 2, seed = 2, verbose = FALSE, plot = FALSE,
		gof = FALSE, chains = 1))
	expect_error(compute_mcmc_diagnostics(one), "fit of one chain")
	# a list of per-chain fits still works and agrees with the pooled fit on the shared quantities
	l = po_quiet(compute_mcmc_diagnostics(list(
		ame(d$Y[[1L]], R = 0, burn = 50, nscan = 300, odens = 2, seed = 11, verbose = FALSE, plot = FALSE, gof = FALSE, chains = 1),
		ame(d$Y[[1L]], R = 0, burn = 50, nscan = 300, odens = 2, seed = 12, verbose = FALSE, plot = FALSE, gof = FALSE, chains = 1)
	)))
	expect_true(all(c("intercept", "va") %in% names(l$ess)))
})

test_that("the lame and lfo examples run without a cautionary note", {
	data(YX_bin_list)
	Yb = lapply(YX_bin_list$Y, function(y) 1 * (y > 0))
	msg = character()
	fit = withCallingHandlers(
		lame(Yb, YX_bin_list$X, family = "binary", R = 0, nscan = 60, burn = 15, odens = 5,
			dynamic_beta = "dyad", dynamic_beta_kind = "rw1", chains = 1, verbose = FALSE),
		message = function(m) { msg <<- c(msg, conditionMessage(m)); invokeRestart("muffleMessage") },
		warning = function(w) { msg <<- c(msg, conditionMessage(w)); invokeRestart("muffleWarning") }
	)
	txt = paste(c(msg, capture.output(print(summary(fit)))), collapse = "\n")
	expect_false(grepl("weakly informed|unit root|concentrated near 1", txt))
	res = withCallingHandlers(
		lfo(fit, periods = 4L, refit = TRUE, nscan = 50, burn = 10, odens = 5, verbose = FALSE),
		message = function(m) { msg <<- c(msg, conditionMessage(m)); invokeRestart("muffleMessage") },
		warning = function(w) { msg <<- c(msg, conditionMessage(w)); invokeRestart("muffleWarning") }
	)
	txt = paste(c(msg, capture.output(print(res))), collapse = "\n")
	expect_false(grepl("unit root|rho_beta", txt))
})
