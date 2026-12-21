# actor names read from a file: accented letters whose encoding is not declared (read.csv() on a UTF-8
# machine marks nothing). R's radix order stops on such a name when it is the first one, so no fit,
# method or figure may order the names that way; the fit is the one the declared names give.

ne_quiet = function(x) suppressWarnings(suppressMessages(x))
ne_undeclared = function(x) vapply(enc2utf8(x), function(s) rawToChar(charToRaw(s)), "", USE.NAMES = FALSE)
# the first name of the package's order is an accented one
ne_names = c("Ägypten", "São Tomé", "Chad", "Mali", "Togo", "Benin", "Niger", "Åland")
ne_data = function(nm, bip = FALSE) {
	set.seed(3); n = length(nm)
	cn = if (bip) paste0(nm[1:6], " c") else nm
	Y = lapply(1:3, function(t) {
		m = matrix(rnorm(n * length(cn)), n, length(cn), dimnames = list(nm, cn))
		if (!bip) diag(m) = NA
		m
	})
	names(Y) = paste0("t", 1:3)
	Y
}
# every call a figure or a table of the fit takes; a refusal of the package (class lame_error) stands,
# an error of R does not
ne_calls = function(fit) {
	calls = list(
		print = function() utils::capture.output(print(fit)),
		summary = function() utils::capture.output(print(summary(fit))),
		coef = function() stats::coef(fit),
		tidy = function() tidy(fit),
		glance = function() glance(fit),
		fitted = function() stats::fitted(fit),
		residuals = function() stats::residuals(fit),
		predict = function() stats::predict(fit),
		simulate = function() stats::simulate(fit, nsim = 1, seed = 1),
		latent_positions = function() latent_positions(fit),
		plot = function() plot(fit),
		gof_plot = function() print(gof_plot(fit)),
		trace_plot = function() print(trace_plot(fit))
	)
	for (w in c("beta", "ab", "uv")) local({ w = w; calls[[paste("autoplot", w)]] <<- function() print(ggplot2::autoplot(fit, which = w)) })
	for (v in eval(formals(uv_plot)$plot_type)) local({ v = v; calls[[paste("uv_plot", v)]] <<- function() print(uv_plot(fit, plot_type = v)) })
	for (v in eval(formals(uv_plot)$layout)) local({ v = v; calls[[paste("uv_plot", v)]] <<- function() print(uv_plot(fit, layout = v)) })
	for (v in eval(formals(ab_plot)$plot_type)) for (e in eval(formals(ab_plot)$effect)) local({
		v = v; e = e
		calls[[paste("ab_plot", v, e)]] <<- function() print(ab_plot(fit, plot_type = v, effect = e))
	})
	calls
}
ne_r_errors = function(fit) {
	out = character(0)
	calls = ne_calls(fit)
	for (nm in names(calls)) {
		e = tryCatch({ne_quiet(calls[[nm]]()); NULL}, error = function(e) e)
		if (!is.null(e) && !inherits(e, "lame_error")) out = c(out, paste0(nm, ": ", conditionMessage(e)))
	}
	out
}

test_that("fits, tables and figures take accented names whose encoding is not declared", {
	skip_if_not(isTRUE(l10n_info()[["UTF-8"]]), "not a UTF-8 session")
	pdf(NULL); on.exit(dev.off(), add = TRUE)
	raw = ne_undeclared(ne_names)
	expect_identical(unique(Encoding(raw)), "unknown")
	# R's own radix order stops on them: the reason the package may not use it on names
	expect_error(order(raw, method = "radix"), "encoding")
	expect_identical(lame:::.lame_sort_names(raw)[1:2], raw[c(1, 8)])
	fits = function(nm) list(
		ame = ne_quiet(ame(ne_data(nm)[[1]], R = 1, nscan = 60, burn = 20, odens = 2, gof = TRUE, verbose = FALSE, chains = 1, seed = 1)),
		lame_dynamic = ne_quiet(lame(ne_data(nm), R = 1, dynamic_uv = TRUE, dynamic_ab = TRUE, nscan = 60, burn = 20, odens = 2,
			verbose = FALSE, plot = FALSE, chains = 1, seed = 1)),
		lame_bipartite = ne_quiet(lame(ne_data(nm, bip = TRUE), R = 1, mode = "bipartite", dynamic_uv = TRUE, nscan = 60, burn = 20, odens = 2,
			verbose = FALSE, plot = FALSE, chains = 1, seed = 1)),
		ame_als = ne_quiet(ame_als(ne_data(nm)[[1]], R = 1, verbose = FALSE)),
		lame_als = ne_quiet(lame_als(ne_data(nm), R = 1, verbose = FALSE)),
		lame_als_dynamic = ne_quiet(lame(ne_data(nm), R = 1, dynamic_uv = TRUE, dynamic_ab = TRUE, method = "als", verbose = FALSE, plot = FALSE))
	)
	undeclared = fits(raw)
	declared = fits(ne_names)
	for (nm in names(undeclared)) {
		expect_identical(ne_r_errors(undeclared[[nm]]), character(0), label = paste("errors of R on the", nm, "fit"))
		# the same fit as with the names declared
		expect_equal(unname(stats::coef(undeclared[[nm]])), unname(stats::coef(declared[[nm]])), label = paste("coefficients of the", nm, "fit"))
		expect_true(all(dimnames(undeclared[[nm]]$U)[[1]] == dimnames(declared[[nm]]$U)[[1]]), label = paste("actor order of the", nm, "fit"))
	}
})
