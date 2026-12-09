# symmetric fits: the symmetric position prior (Suv0 and kappa0 are refused and not stored),
# and nvar = FALSE reports no prior-drawn nodal variance

sym_conv_data = function(n = 10, periods = 0) {
	set.seed(17)
	one = function() {
		Y = matrix(rnorm(n * n), n, n)
		Y[lower.tri(Y)] = t(Y)[lower.tri(Y)]
		diag(Y) = NA
		dimnames(Y) = list(letters[1:n], letters[1:n])
		Y
	}
	if (periods == 0) one() else stats::setNames(
		lapply(seq_len(periods), function(t) one()),
		paste0("t", seq_len(periods))
	)
}

test_that("Suv0 and kappa0 are refused for a symmetric network, naming its position prior", {
	Y = sym_conv_data()
	for (pr in list(list(Suv0 = diag(2)), list(kappa0 = 6))) {
		err = expect_error(
			ame(Y, R = 1, symmetric = TRUE, prior = pr, burn = 2, nscan = 2, odens = 1, gof = FALSE, verbose = FALSE),
			class = "lame_prior_unused"
		)
		expect_match(conditionMessage(err), "symmetric position prior")
		expect_error(
			lame(
				sym_conv_data(periods = 2),
				R = 1,
				symmetric = TRUE,
				prior = pr,
				burn = 2,
				nscan = 2,
				odens = 1,
				gof = FALSE,
				verbose = FALSE
			),
			class = "lame_prior_unused"
		)
	}
})

test_that("a symmetric fit does not store a Suv0 or kappa0 it does not use", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	fit = ame(
		sym_conv_data(),
		R = 1,
		symmetric = TRUE,
		burn = 10,
		nscan = 20,
		odens = 2,
		gof = FALSE,
		verbose = FALSE
	)
	expect_false(any(c("Suv0", "kappa0") %in% names(fit$prior)))
})

test_that("symmetric nvar = FALSE reports no prior-drawn nodal variance", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	Y = sym_conv_data()
	for (fam in c("normal", "binary")) {
		Yf = if (fam == "binary") 1 * (Y > 0) else Y
		fit = ame(
			Yf,
			family = fam,
			R = 0,
			symmetric = TRUE,
			nvar = FALSE,
			burn = 10,
			nscan = 20,
			odens = 2,
			gof = FALSE,
			verbose = FALSE
		)
		expect_true(all(fit$VC[, "va"] < 1e-6 * max(1, stats::var(c(Yf), na.rm = TRUE))))
		expect_true(all(fit$APM == 0))
	}
	fit = lame(
		sym_conv_data(periods = 3),
		family = "normal",
		R = 0,
		symmetric = TRUE,
		nvar = FALSE,
		burn = 10,
		nscan = 20,
		odens = 2,
		gof = FALSE,
		verbose = FALSE
	)
	expect_true(all(fit$VC[, "va"] < 1e-6))
})
