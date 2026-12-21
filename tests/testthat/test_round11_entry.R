# round 11: what the break-it review of the frozen candidate found outside the two lanes

test_that("a two-mode bootstrap reports the variances its model has", {
	skip_on_cran()
	set.seed(8); y = matrix(rnorm(15 * 8), 15, 8, dimnames = list(paste0("r", 1:15), paste0("c", 1:8)))
	f = suppressMessages(ame(y, R = 1, mode = "bipartite", method = "als", verbose = FALSE, bootstrap = 40, bootstrap_seed = 1))
	bt = f$bootstrap
	expect_identical(colnames(bt$vc_coefs), c("va", "vb", "ve"))
	expect_identical(names(bt$vc_se), c("va", "vb", "ve"))
	ci = confint(bt)
	expect_false(any(c("cab", "rho") %in% rownames(ci)))
	expect_true(all(is.finite(ci[c("va", "vb", "ve"), ])))
	expect_identical(rownames(confint(bt, which = "vc")), c("va", "vb", "ve"))
	expect_false(any(c("cab", "rho") %in% rownames(confint(f, which = "all"))))
})

test_that("one rule names the variance components a model does not have", {
	skip_on_cran()
	ab = lame:::.lame_vc_absent
	expect_setequal(ab(list(family = "normal", mode = "unipartite", symmetric = TRUE, dcor = FALSE)), c("cab", "vb", "rho"))
	expect_setequal(ab(list(family = "binary", mode = "bipartite", symmetric = FALSE)), c("ve", "cab", "rho"))
	expect_identical(ab(list(family = "normal", mode = "unipartite", symmetric = FALSE, dcor = FALSE)), "rho")
	expect_length(ab(list(family = "poisson", mode = "unipartite", symmetric = FALSE, dcor = TRUE)), 0L)
	# a directed fit without a dyadic correlation: no rho row in the fit's or the bootstrap's report
	set.seed(2); n = 14; y = matrix(rnorm(n * n), n); diag(y) = NA
	f = suppressMessages(ame(y, R = 0, method = "als", dcor = FALSE, verbose = FALSE, bootstrap = 40, bootstrap_seed = 1))
	expect_false("rho" %in% colnames(f$bootstrap$vc_coefs))
	expect_false("rho" %in% rownames(confint(f$bootstrap)))
	expect_false("rho" %in% rownames(confint(f, which = "all")))
	expect_true(all(c("va", "cab", "vb", "ve") %in% rownames(confint(f$bootstrap, which = "vc"))))
})

test_that("the methods of a bootstrap refuse an argument they do not take", {
	skip_on_cran()
	set.seed(4); n = 12; y = matrix(rnorm(n * n), n); diag(y) = NA
	f = suppressMessages(ame(y, R = 0, method = "als", verbose = FALSE, bootstrap = 40, bootstrap_seed = 1))
	bt = f$bootstrap
	expect_error(coef(bt, digits = 2), class = "lame_unused_argument")
	expect_error(vcov(bt, complete = TRUE), class = "lame_unused_argument")
	expect_error(summary(bt, level = 0.9), class = "lame_unused_argument")
	expect_error(confint(bt, levle = 0.9), class = "lame_unused_argument")
	expect_error(print(bt, nonsense = 1), class = "lame_unused_argument")
	expect_error(print(summary(bt), nonsense = 1), class = "lame_unused_argument")
	expect_type(coef(bt), "double")
	expect_true(is.matrix(confint(bt, level = 0.9, which = "beta", ci_type = "basic")))
	expect_true(is.matrix(confint(f, ci_type = "basic")))
})

test_that("a refusal is reported from the function the user called", {
	skip_on_cran()
	fn_of = function(expr) {
		e = tryCatch(expr, lame_error = function(e) e)
		expect_s3_class(e, "lame_error")
		cl = conditionCall(e)
		if (is.null(cl)) NA_character_ else as.character(cl[[1]])[1]
	}
	set.seed(4); n = 10; y = matrix(rnorm(n * n), n); diag(y) = NA
	# a check made three helpers deep in the fast route
	expect_identical(fn_of(ame(y, R = 0, method = "als", verbose = FALSE, bootstrap = 5)), "ame")
	expect_identical(fn_of(ame(y, R = -1)), "ame")
	expect_identical(fn_of(lame(list(y, y), R = 0, nscan = -5)), "lame")
	f = suppressMessages(ame(y, R = 0, method = "als", verbose = FALSE))
	expect_identical(fn_of(predict(f, newdata = array(0, c(3, 3, 1)))), "predict")
	expect_identical(fn_of(ame_als_bootstrap(f, R = 5)), "ame_als_bootstrap")
})

test_that("a cutpoint start for another number of categories is refused, and the fit's own is taken", {
	skip_on_cran()
	set.seed(6); n = 12; y = matrix(sample(1:4, n * n, replace = TRUE), n); diag(y) = NA
	run = function(...) ame(y, family = "ordinal", ordinal_cutpoints = "explicit", R = 0, nscan = 60, burn = 10, odens = 5,
		verbose = FALSE, gof = FALSE, ...)
	f = run()
	expect_s3_class(run(start_vals = f$start_vals), "ame")
	sv = f$start_vals; sv$alpha = c(sv$alpha, max(sv$alpha) + 1)
	expect_error(run(start_vals = sv), class = "lame_start_vals_invalid")
	sv$alpha = rev(f$start_vals$alpha)
	if (length(sv$alpha) > 1) expect_error(run(start_vals = sv), class = "lame_start_vals_invalid")
})

test_that("the choices of a bootstrap are read with the package's choice check", {
	skip_on_cran()
	set.seed(4); n = 12; y = matrix(rnorm(n * n), n); diag(y) = NA
	f = suppressMessages(ame(y, R = 0, method = "als", verbose = FALSE))
	expect_error(ame_als_bootstrap(f, R = 40, type = "jackknife", verbose = FALSE), class = "lame_bad_argument")
	bt = ame_als_bootstrap(f, R = 40, type = "param", seed = 1, verbose = FALSE)
	expect_identical(bt$type, "parametric")
	expect_error(confint(bt, ci_type = "bca"), class = "lame_bad_argument")
	expect_error(confint(bt, which = "sigma"), class = "lame_bad_argument")
	expect_identical(confint(bt, which = "be"), confint(bt, which = "beta"))
})
