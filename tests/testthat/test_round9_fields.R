# fields of a rank-0 fit on every route, exact `$` on the package's objects, name order independent of
# the locale, and the default thread count

r9_quiet = function(expr) suppressWarnings(suppressMessages(expr))
r9_data = function() {
	set.seed(1)
	n = 11
	Y2 = matrix(rnorm(n * 4), n, 4, dimnames = list(paste0("r", 1:n), paste0("c", 1:4)))
	Y1 = matrix(rnorm(n * n), n, n, dimnames = list(paste0("a", 1:n), paste0("a", 1:n)))
	diag(Y1) = NA
	list(Y1 = Y1, Y2 = Y2, Ys = (Y1 + t(Y1)) / 2)
}
r9_mcmc = list(nscan = 200, burn = 50, odens = 5, verbose = FALSE)

test_that("a rank-0 fit stores no positions on every route and mode, and its readers say so", {
	skip_on_cran()
	d = r9_data()
	fits = r9_quiet(list(
		"ame one-mode" = do.call(ame, c(list(d$Y1, R = 0), r9_mcmc)),
		"ame symmetric" = do.call(ame, c(list(d$Ys, R = 0, symmetric = TRUE), r9_mcmc)),
		"ame two-mode" = do.call(ame, c(list(d$Y2, R = 0, mode = "bipartite"), r9_mcmc)),
		"ame two-mode, one side dropped" = do.call(ame, c(list(d$Y2, R_row = 2, R_col = 0, mode = "bipartite"), r9_mcmc)),
		"lame one-mode" = do.call(lame, c(list(list(d$Y1, d$Y1), R = 0), r9_mcmc)),
		"lame symmetric" = do.call(lame, c(list(list(d$Ys, d$Ys), R = 0, symmetric = TRUE), r9_mcmc)),
		"lame two-mode" = do.call(lame, c(list(list(d$Y2, d$Y2), R = 0, mode = "bipartite"), r9_mcmc)),
		"lame two-mode, one side dropped" = do.call(lame, c(list(list(d$Y2, d$Y2), R_row = 2, R_col = 0, mode = "bipartite"), r9_mcmc)),
		"ame_als one-mode" = ame_als(d$Y1, R = 0, verbose = FALSE),
		"ame_als symmetric" = ame_als(d$Ys, R = 0, symmetric = TRUE, verbose = FALSE),
		"ame_als two-mode" = ame_als(d$Y2, R = 0, mode = "bipartite", verbose = FALSE),
		"ame_als one-mode, rank 1 retired to 0" = ame_als(d$Y1, R = 1, verbose = FALSE),
		"lame_als one-mode" = lame_als(list(d$Y1, d$Y1), R = 0, verbose = FALSE),
		"lame_als two-mode" = lame_als(list(d$Y2, d$Y2), R = 0, mode = "bipartite", verbose = FALSE),
		"lame fast moving effects" = lame(list(d$Y1, d$Y1, d$Y1), R = 0, method = "als", dynamic_ab = TRUE, verbose = FALSE)
	))
	for (lab in names(fits)) {
		f = fits[[lab]]
		for (k in c("U", "V", "L", "G")) {
			expect_null(f[[k]], label = paste(lab, k))
			expect_null(f$U_sd, label = paste(lab, "U_sd"))
		}
		# the product stays: UVPM, and ULUPM on a symmetric fit
		prod = if (isTRUE(f$symmetric)) f$ULUPM else f$UVPM
		expect_true(is.matrix(prod), label = paste(lab, "product"))
		lp = r9_quiet(latent_positions(f))
		expect_true(is.data.frame(lp) && nrow(lp) == 0L, label = paste(lab, "latent_positions"))
		expect_error(uv_plot(f), class = "lame_no_positions", label = paste(lab, "uv_plot"))
	}
})

test_that("`$` on the package's objects matches names exactly", {
	skip_on_cran()
	d = r9_data()
	sym = r9_quiet(do.call(lame, c(list(list(d$Ys, d$Ys), R = 0, symmetric = TRUE), r9_mcmc)))
	expect_false(is.null(sym$VC))
	expect_null(sym$V)
	expect_null(sym$BET)
	expect_null(sym$G)
	expect_identical(sym$BETA, sym[["BETA"]])
	fa = r9_quiet(do.call(ame, c(list(d$Y1, R = 1), r9_mcmc)))
	expect_null(fa$BET)
	expect_null(fa$G)
	expect_identical(fa$GOF, unclass(fa)[["GOF"]])
	fx = ame_als(d$Y1, R = 1, verbose = FALSE)
	expect_null(fx$BET)
	expect_null(summary(fx)$coef)
	expect_false(is.null(summary(fx)$coefficients))
	# the methods are registered for the fit, summary and companion classes
	for (cl in c("ame", "ame_als", "lame_multi", "boot_ame", "summary.ame", "summary.lame",
			"summary.ame_als", "summary.lame_dynamic_als", "summary.boot_ame")) {
		expect_false(is.null(utils::getS3method("$", cl, optional = TRUE)), label = cl)
	}
})

test_that("the summary of a tempered fit shows no prior scale as the fitted sigma_beta", {
	skip_on_cran()
	set.seed(2)
	n = 10
	nm = sprintf("a%02d", 1:n)
	Ys = lapply(1:3, function(t) {
		y = matrix(rbinom(n * n, 1, 0.3), n, n, dimnames = list(nm, nm))
		y[lower.tri(y)] = t(y)[lower.tri(y)]
		diag(y) = NA
		y
	})
	f = r9_quiet(lame(Ys, R = 1, family = "binary", symmetric = TRUE, sampler = "tempered", dynamic_ab = TRUE,
		burn = 20, nscan = 100, odens = 5, verbose = FALSE))
	expect_false(is.null(f$sigma_beta_prior_scale))
	s = r9_quiet(summary(f))
	expect_identical(s$sigma_beta, unclass(f)[["sigma_beta", exact = TRUE]])
	expect_false(identical(s$sigma_beta, f$sigma_beta_prior_scale))
})

test_that("node covariates on a symmetric fit and fast intervals read no argument or field by a prefix", {
	skip_on_cran()
	d = r9_data()
	xr = matrix(rnorm(11), 11, 1, dimnames = list(rownames(d$Ys), "x1"))
	partial = function(expr) {
		w = character(0)
		withCallingHandlers(suppressMessages(expr), warning = function(cnd) {
			w <<- c(w, conditionMessage(cnd))
			invokeRestart("muffleWarning")
		})
		grep("^partial (argument )?match", w, value = TRUE)
	}
	withr::local_options(list(warnPartialMatchArgs = TRUE, warnPartialMatchDollar = TRUE))
	expect_identical(partial(do.call(ame, c(list(d$Ys, Xrow = xr, R = 1, symmetric = TRUE), r9_mcmc))), character(0))
	expect_identical(partial(fx <- ame_als(d$Y1 + outer(1:11, 1:11) / 20, R = 1, verbose = FALSE)), character(0))
	expect_identical(partial(confint(fx)), character(0))
})

test_that("names are ordered the same way under every collation", {
	# punctuation, digits, then letters without regard to case or accent; lower case first on a tie
	nm = c("b", "A", "a10", "B2", "_x", "\u00c91", "a2", "Zed", "a1", "c 3", "x-1", "Ab", "aB", "e\u00e9", "Q")
	want = c("_x", "A", "a1", "a10", "a2", "aB", "Ab", "b", "B2", "c 3", "\u00c91", "e\u00e9", "Q", "x-1", "Zed")
	expect_identical(lame:::.lame_sort_names(nm), want)
	withr::with_locale(c(LC_COLLATE = "C"), expect_identical(lame:::.lame_sort_names(nm), want))
	expect_identical(levels(lame:::.lame_name_factor(rev(nm))), want)
	# the order a standard installation gives: case and accents do not move a name
	expect_identical(lame:::.lame_sort_names(c("USSR", "United States", "Uruguay", "United Kingdom", "UK")),
		c("UK", "United Kingdom", "United States", "Uruguay", "USSR"))
	expect_identical(lame:::.lame_sort_names(c("Sarbanes", "S\u00e1nchez", "Sanders", "DeWine", "Dean", "de Leon", "D'Amato")),
		c("D'Amato", "de Leon", "Dean", "DeWine", "S\u00e1nchez", "Sanders", "Sarbanes"))
	expect_identical(lame:::.lame_sort_names(c("a2", "a10", "a_1", "a1", "a 1", NA)), c("a 1", "a_1", "a1", "a10", "a2"))
	expect_null(lame:::.lame_sort_names(NULL))
	expect_identical(lame:::.lame_sort_names(c(10, 2, 1)), c(1, 2, 10))
})

test_that("a fit is the same under LC_COLLATE C and the session's collation", {
	skip_on_cran()
	set.seed(4)
	nm = c("b", "A", "a10", "B2", "_x", "\u00c91", "a2", "Zed")
	n = length(nm)
	Ys = lapply(1:3, function(t) {
		y = matrix(rnorm(n * n), n, n, dimnames = list(nm, nm))
		diag(y) = NA
		y
	})
	fit_all = function() r9_quiet(list(
		ame = ame(Ys[[1]], R = 1, nscan = 100, burn = 20, odens = 5, verbose = FALSE),
		lame = lame(Ys, R = 1, nscan = 100, burn = 20, odens = 5, verbose = FALSE),
		ame_als = ame_als(Ys[[1]], R = 1, verbose = FALSE),
		lame_als = lame(Ys, R = 1, method = "als", verbose = FALSE)
	))
	here = fit_all()
	in_c = withr::with_locale(c(LC_COLLATE = "C"), fit_all())
	for (k in names(here)) expect_identical(unclass(in_c[[k]]), unclass(here[[k]]), label = k)
	expect_identical(rownames(here$lame$UVPM), lame:::.lame_sort_names(nm))
})

test_that("OMP_NUM_THREADS caps the default thread count, and a lame option still decides", {
	skip_on_cran()
	skip_on_os("windows")
	withr::local_envvar(c("_R_CHECK_LIMIT_CORES_" = NA, "_R_CHECK_PACKAGE_NAME_" = NA, OMP_THREAD_LIMIT = NA, OMP_NUM_THREADS = NA))
	withr::local_options(list(lame.cores = NULL, lame.als_threads = NULL))
	free = max(1L, parallel::detectCores(logical = TRUE) - 1L)
	expect_equal(lame:::.ame_core_cores_free(), free)
	withr::with_envvar(c(OMP_NUM_THREADS = "1"), {
		expect_equal(lame:::.ame_core_cores_free(), 1)
		expect_identical(lame:::.ae_threads(), 1L)
		expect_identical(lame:::.ame_core_workers(8L), 1L)
	})
	withr::with_envvar(c(OMP_NUM_THREADS = "2"), expect_equal(lame:::.ame_core_cores_free(), min(2, free)))
	# a value that is not a positive whole number is not a cap
	for (v in c("0", "2.5", "4,2", "many")) {
		withr::with_envvar(c(OMP_NUM_THREADS = v), expect_equal(lame:::.ame_core_cores_free(), free, info = v))
	}
	# an explicit option wins, up to the hard caps
	withr::with_envvar(c(OMP_NUM_THREADS = "1"), {
		withr::with_options(list(lame.cores = 3), expect_equal(lame:::.ame_core_cores_free(), 3))
		withr::with_options(list(lame.als_threads = 3), expect_identical(lame:::.ae_threads(), 3L))
		withr::with_envvar(c(OMP_THREAD_LIMIT = "2"), withr::with_options(list(lame.cores = 3), expect_equal(lame:::.ame_core_cores_free(), 2)))
	})
})

test_that("a fast fit is identical on one and on four kernel threads", {
	skip_on_cran()
	withr::local_envvar(c(OMP_THREAD_LIMIT = NA))
	set.seed(9)
	n = 40
	nm = sprintf("a%02d", 1:n)
	eta = outer(rnorm(n), rnorm(n), "+") / 2
	one_mode = function(y) {
		y = matrix(y, n, n, dimnames = list(nm, nm))
		diag(y) = NA
		y
	}
	two_mode = function(y) matrix(y[seq_len(n * 12)], n, 12, dimnames = list(nm, sprintf("c%02d", 1:12)))
	ys = list(
		normal = rnorm(n * n, eta),
		binary = rbinom(n * n, 1, stats::pnorm(eta - 0.5)),
		poisson = rpois(n * n, exp(eta / 2))
	)
	fit_with = function(threads, fam, mode) withr::with_options(list(lame.als_threads = threads), r9_quiet(
		if (mode == "one-mode") ame_als(one_mode(ys[[fam]]), family = fam, R = 1, verbose = FALSE)
		else ame_als(two_mode(ys[[fam]]), family = fam, R = 1, mode = "bipartite", verbose = FALSE)
	))
	for (fam in names(ys)) for (mode in c("one-mode", "two-mode")) {
		expect_identical(unclass(fit_with(4L, fam, mode)), unclass(fit_with(1L, fam, mode)), label = paste(fam, mode))
	}
})
