# paths no test reached before round 9 (found by the never-run list of the coverage pass)

dyn_panel = function(n = 12, n_t = 5, sym = FALSE, seed = 1) {
	set.seed(seed)
	Y = lapply(seq_len(n_t), function(t) {
		m = matrix(rnorm(n * n), n, n, dimnames = list(letters[1:n], letters[1:n]))
		if (sym) m = (m + t(m)) / 2
		diag(m) = NA
		m
	})
	names(Y) = paste0("t", seq_len(n_t))
	Y
}

test_that("plot() shows the additive effects of a fit whose effects move over time", {
	grDevices::pdf(NULL)
	on.exit(grDevices::dev.off())
	for (sym in c(FALSE, TRUE)) {
		fit = lame(dyn_panel(sym = sym), R = 0, symmetric = sym, dynamic_ab = TRUE, burn = 20, nscan = 60, odens = 2,
			verbose = FALSE, gof = FALSE)
		msg = character()
		withCallingHandlers(plot(fit, which = "effects"), message = function(m) {
			msg <<- c(msg, conditionMessage(m))
			invokeRestart("muffleMessage")
		})
		expect_false(any(grepl("No plots generated", msg)))
		p = ab_plot(fit, effect = "sender", plot_type = "trajectory")
		expect_s3_class(p, "ggplot")
		expect_identical(nrow(ggplot2::ggplot_build(p)$data[[1]]), 12L * 5L)
		# a symmetric network has actors, not senders
		if (sym) expect_false(grepl("sender", paste(unlist(p$labels), collapse = " "), ignore.case = TRUE))
	}
})

test_that("a symmetric fit's static effects plot does not speak of senders", {
	data(YX_nrm)
	k = 1:20
	Y = (YX_nrm$Y[k, k] + t(YX_nrm$Y[k, k])) / 2
	fit = ame(Y, R = 0, symmetric = TRUE, burn = 20, nscan = 60, odens = 2, verbose = FALSE, gof = FALSE)
	p = ab_plot(fit, effect = "sender")
	expect_false(grepl("sender", paste(unlist(p$labels), collapse = " "), ignore.case = TRUE))
})

test_that("a custom GOF function that fails during sampling is reported once, with its count", {
	data(YX_nrm)
	k = 1:20
	n_call = 0L
	shaky = function(Y) {
		n_call <<- n_call + 1L
		if (n_call > 3L) stop("boom")
		c(stat = mean(Y, na.rm = TRUE))
	}
	expect_warning(
		fit <- ame(YX_nrm$Y[k, k], R = 0, burn = 20, nscan = 60, odens = 2, verbose = FALSE, chains = 1, custom_gof = shaky),
		"failed on [0-9]+ GOF calls;"
	)
	expect_true(all(is.finite(fit$BETA)))
	expect_true("stat" %in% colnames(fit$GOF))
})

test_that("progress output leaves a one-chain fit unchanged", {
	data(YX_nrm)
	k = 1:20
	run = function(verbose) ame(YX_nrm$Y[k, k], R = 0, burn = 20, nscan = 60, odens = 2, verbose = verbose, gof = FALSE, chains = 1)
	utils::capture.output(loud <- suppressMessages(run(TRUE)), type = "message")
	quiet = run(FALSE)
	expect_equal(loud$BETA, quiet$BETA)
	expect_equal(loud$VC, quiet$VC)
})

test_that("a simulation that keeps the latent networks prints", {
	data(YX_nrm)
	k = 1:20
	fit = ame(YX_nrm$Y[k, k], R = 0, burn = 20, nscan = 60, odens = 2, verbose = FALSE, gof = FALSE, chains = 1)
	sims = simulate(fit, nsim = 2, return_latent = TRUE, seed = 1)
	expect_length(sims$Z, 2L)
	expect_no_error(utils::capture.output(suppressMessages(print(sims)), type = "message"))
})
