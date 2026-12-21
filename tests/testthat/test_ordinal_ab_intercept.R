# ordinal fits with moving effects and an intercept: an rw1 path under explicit cutpoints, while
# data-induced cutpoints take the place of the intercept

oai_net = function(
	n = 12,
	periods = 4,
	b0 = seq(-0.4, 0.5, length.out = periods),
	cuts = c(0, 0.8, 1.6),
	two = FALSE,
	symmetric = FALSE,
	seed = 7
) {
	set.seed(seed)
	m = if (two) n + 3L else n
	rn = paste0("r", seq_len(n))
	cn = if (two) paste0("c", seq_len(m)) else rn
	a = rnorm(n, 0, 0.4)
	b = rnorm(m, 0, 0.4)
	one = function(t) {
		x = matrix(rnorm(n * m), n, m)
		if (symmetric) x = (x + t(x)) / 2
		e = matrix(rnorm(n * m), n, m)
		if (symmetric) e = (e + t(e)) / sqrt(2)
		z = b0[t] + 0.5 * x + (if (symmetric) outer(a, a, "+") else outer(a, b, "+")) + e
		y = findInterval(z, cuts) + 1
		y = matrix(y, n, m, dimnames = list(rn, cn))
		if (symmetric) y[lower.tri(y)] = t(y)[lower.tri(y)]
		if (!two) diag(y) = NA
		list(Y = y, X = array(x, c(n, m, 1), dimnames = list(rn, cn, "x")))
	}
	d = lapply(seq_len(periods), one)
	tn = paste0("t", seq_len(periods))
	list(Y = stats::setNames(lapply(d, `[[`, "Y"), tn), X = stats::setNames(lapply(d, `[[`, "X"), tn))
}

oai_fit = function(d, R = 0, ...) {
	suppressWarnings(suppressMessages(lame(
		d$Y,
		Xdyad = d$X,
		family = "ordinal",
		intercept = TRUE,
		dynamic_ab = TRUE,
		R = R,
		chains = 1,
		verbose = FALSE,
		plot = FALSE,
		seed = 3,
		...
	)))
}

test_that("the ordinal intercept moves under dynamic_ab, stored as in a binary fit", {
	skip_on_cran()
	d = oai_net()
	db = d
	db$Y = lapply(d$Y, function(y) 1 * (y > 2))
	fb = suppressWarnings(suppressMessages(lame(
		db$Y,
		Xdyad = db$X,
		family = "binary",
		dynamic_ab = TRUE,
		R = 0,
		chains = 1,
		burn = 20,
		nscan = 60,
		odens = 3,
		verbose = FALSE,
		seed = 3
	)))
	for (cut in "explicit") {
		f = oai_fit(d, ordinal_cutpoints = cut, burn = 20, nscan = 60, odens = 3)
		for (el in c(
			"BETA", "RHO_BETA", "SIGMA_BETA", "beta_path", "beta_dynamic_mask", "beta_dynamic_groups",
			"dynamic_beta_kind", "dynamic_beta_kind_by_block", "dynamic_intercept_from_ab", "a_dynamic", "rho_ab"
		)) {
			expect_identical(dim(f[[el]]), dim(fb[[el]]), info = paste(cut, el))
			expect_identical(dimnames(f[[el]]), dimnames(fb[[el]]), info = paste(cut, el))
			expect_identical(class(f[[el]]), class(fb[[el]]), info = paste(cut, el))
		}
		expect_true(isTRUE(f$dynamic_intercept_from_ab))
		expect_identical(f$dynamic_beta_kind, "rw1")
		expect_true(all(f$RHO_BETA == 1))
	}
})

test_that("data-induced cutpoints leave an intercept asked for out, with one warning", {
	skip_on_cran()
	d = oai_net(n = 10, periods = 4)
	fits = list(
		lame_moving = function(i) lame(d$Y, Xdyad = d$X, family = "ordinal", intercept = i, dynamic_ab = TRUE, R = 0, burn = 20, nscan = 40, odens = 2, chains = 1, verbose = FALSE, seed = 3),
		lame_static = function(i) lame(d$Y, Xdyad = d$X, family = "ordinal", intercept = i, R = 1, burn = 20, nscan = 40, odens = 2, chains = 2, cores = 1, verbose = FALSE, seed = 3),
		ame_static = function(i) ame(d$Y[[1]], Xdyad = d$X[[1]], family = "ordinal", intercept = i, R = 1, burn = 20, nscan = 40, odens = 2, chains = 1, verbose = FALSE, seed = 3)
	)
	for (nm in names(fits)) {
		expect_warning(
			{
				with = fits[[nm]](TRUE)
			},
			class = "lame_ordinal_intercept"
		)
		without = fits[[nm]](FALSE)
		expect_false("intercept" %in% dimnames(with$BETA)[[2]], info = nm)
		# the call and the arguments as given differ only in what was asked
		with$call = without$call = NULL
		with$call_values = without$call_values = NULL
		expect_identical(with, without, info = nm)
	}
})

test_that("explicit cutpoints identify the intercept path", {
	skip_on_cran()
	b0 = c(-0.5, 0, 0.4, 0.9)
	d = oai_net(n = 25, periods = 4, b0 = b0, seed = 17)
	f = oai_fit(d, ordinal_cutpoints = "explicit", burn = 300, nscan = 3000, odens = 5)
	est = colMeans(f$BETA[, "intercept", ])
	expect_lt(max(abs(est - b0)), 0.3)
	expect_lt(max(abs(f$alpha_post_mean - c(0, 0.8, 1.6))), 0.3)
	# the coefficient of the dyadic covariate
	expect_lt(abs(mean(f$BETA[, "x_dyad", 1]) - 0.5), 0.15)
})

test_that("symmetric and two-mode ordinal fits with a moving intercept run on the core; methods run", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	env = new.env()
	real = lame:::.ame_core_run
	local_mocked_bindings(.ame_core_run = function(dat, prior, init, ctl) {
		env$calls = c(env$calls, isTRUE(dat$dyn_ab))
		real(dat, prior, init, ctl)
	}, .package = "lame")
	grDevices::pdf(NULL)
	on.exit(grDevices::dev.off(), add = TRUE)
	cells = list(
		sym = list(d = oai_net(symmetric = TRUE), a = list(symmetric = TRUE)),
		sym_ex = list(d = oai_net(symmetric = TRUE), a = list(symmetric = TRUE, ordinal_cutpoints = "explicit")),
		two = list(d = oai_net(two = TRUE), a = list(mode = "bipartite")),
		dir_uv = list(d = oai_net(), a = list(R = 1, dynamic_uv = TRUE, ordinal_cutpoints = "explicit"))
	)
	for (nm in names(cells)) {
		env$calls = NULL
		cl = cells[[nm]]
		f = do.call(oai_fit, c(list(cl$d), cl$a, list(burn = 20, nscan = 60, odens = 3)))
		expect_identical(env$calls, TRUE, info = nm)
		# data-induced cutpoints leave the intercept out, and with it the moving coefficient
		expect_identical(length(dim(f$BETA)), if (identical(cl$a$ordinal_cutpoints, "explicit")) 3L else 2L, info = nm)
		expect_true(all(is.finite(f$BETA)), info = nm)
		expect_no_error(capture.output(print(f), summary(f)))
		expect_no_error(coef(f))
		expect_no_error(confint(f))
		expect_no_error(predict(f))
		expect_no_error(fitted(f))
		expect_no_error(residuals(f))
		expect_no_error(simulate(f, nsim = 1, seed = 1))
		expect_no_error(predict(f, h = 1, seed = 1))
		expect_no_error(print(trace_plot(f, params = "dynamic")))
		if (isTRUE(f$R > 0)) expect_no_error(latent_positions(f))
	}
})

test_that("a default ordinal call has no intercept and no warning, under either name and chain count", {
	skip_on_cran()
	d = oai_net(n = 10, periods = 3)
	strip = function(f) { f$call = NULL; f$call_values = NULL; f }
	for (fn in c("ame", "lame")) {
		Y = if (fn == "ame") d$Y[[1]] else d$Y
		X = if (fn == "ame") d$X[[1]] else d$X
		fits = list()
		for (fam in c("ordinal", "ord")) for (ch in 1:2) {
			expect_no_warning(suppressMessages({
				f = do.call(fn, list(Y, Xdyad = X, family = fam, R = 0, burn = 20, nscan = 40, odens = 2, chains = ch, cores = 1, verbose = FALSE, seed = 3))
			}))
			expect_false("intercept" %in% dimnames(f$BETA)[[2]], info = paste(fn, fam, ch))
			fits[[paste(fam, ch)]] = strip(f)
		}
		expect_identical(fits[["ord 1"]], fits[["ordinal 1"]], info = fn)
		expect_identical(fits[["ord 2"]], fits[["ordinal 2"]], info = fn)
	}
})
