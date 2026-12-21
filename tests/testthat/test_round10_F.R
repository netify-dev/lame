# round 10, lane F: the bootstrap of a symmetric fast fit holds and reports one effect per actor (a),
# va, ve, U and the eigenvalues L, with interval rows for L

r10f_sym_net = function(n = 12, seed = 8) {
	set.seed(seed)
	an = paste0("n", seq_len(n))
	u = rnorm(n)
	function() {
		e = matrix(rnorm(n * n), n)
		y = outer(u, u) + (e + t(e)) / 2
		diag(y) = NA
		dimnames(y) = list(an, an)
		y
	}
}

r10f_quiet = function(e) suppressWarnings(suppressMessages(e))

r10f_check_sym = function(b) {
	# the object holds exactly the symmetric model's quantities
	expect_null(b$b_coefs); expect_null(b$se_b); expect_null(b$point_b)
	expect_null(b$V_aligned); expect_null(b$V_raw); expect_null(b$se_V); expect_null(b$point_V)
	expect_false(any(c("cab", "vb", "rho") %in% c(colnames(b$vc_coefs), names(b$vc_point_est), names(b$vc_se))))
	expect_equal(rownames(b$subspace$largest), "U")
	# every channel of confint() is one the model has, with interval rows for L
	ci = confint(b)
	kinds = unique(sub("_.*$", "", rownames(ci)))
	expect_setequal(setdiff(kinds, "intercept"), c("va", "ve", "a", "U", "L"))
	L_rows = ci[grep("^L_d", rownames(ci)), , drop = FALSE]
	expect_equal(nrow(L_rows), length(b$point_L))
	expect_true(all(is.finite(L_rows)))
	expect_equal(unname(L_rows[, 1]), unname(b$ci_L_lo), tolerance = 1e-10)
	expect_equal(unname(L_rows[, 2]), unname(b$ci_L_hi), tolerance = 1e-10)
	expect_true(all(is.finite(b$se_L)))
	expect_equal(confint(b, which = "L"), L_rows)
	expect_error(confint(b, which = "b"), class = "lame_bad_argument")
	expect_error(confint(b, which = "V"), class = "lame_bad_argument")
	# summary and print name one effect per actor and no V
	s = capture.output(print(summary(b)))
	expect_false(any(grepl("Sender|Receiver|; V ", s)))
	expect_true(any(grepl("Actor a", s)))
	expect_true(any(grepl("Eigenvalues L +95% interval", s)))
	p = capture.output(print(b))
	expect_false(any(grepl("U/V", p)))
	invisible(ci)
}

test_that("parametric bootstrap of a symmetric fit, one network and a panel, reports a, va, ve, U and L", {
	skip_on_cran()
	mk = r10f_sym_net()
	f1 = r10f_quiet(ame(mk(), R = 1, symmetric = TRUE, method = "als", verbose = FALSE))
	b1 = r10f_quiet(ame_als_bootstrap(f1, R = 40, type = "parametric", seed = 1, verbose = FALSE))
	r10f_check_sym(b1)
	Yl = lapply(1:10, function(t) mk()); names(Yl) = paste0("t", 1:10)
	f2 = r10f_quiet(lame(Yl, R = 1, symmetric = TRUE, method = "als", verbose = FALSE))
	b2 = r10f_quiet(ame_als_bootstrap(f2, R = 40, type = "parametric", seed = 1, verbose = FALSE))
	r10f_check_sym(b2)
	# the coefficient methods are those of the coefficients
	expect_equal(names(coef(b2)), "intercept")
	expect_equal(dim(vcov(b2)), c(1L, 1L))
	expect_equal(nrow(tidy(b2)), 1L)
})

test_that("block bootstrap of a symmetric panel gives L the analytic interval it announces", {
	skip_on_cran()
	mk = r10f_sym_net(seed = 9)
	Yl = lapply(1:10, function(t) mk()); names(Yl) = paste0("t", 1:10)
	f = r10f_quiet(lame(Yl, R = 1, symmetric = TRUE, method = "als", verbose = FALSE))
	b = r10f_quiet(ame_als_bootstrap(f, R = 40, type = "block", seed = 1, verbose = FALSE))
	expect_equal(b$type, "block")
	expect_true("L" %in% b$se_source$parameter)
	expect_false(any(c("b", "V") %in% c(b$withheld$parameter, b$se_source$parameter)))
	ci = r10f_check_sym(b)
	# the interval of the fit (fit$L_ci), which is not symmetric about the eigenvalue
	expect_equal(unname(ci["L_d1", ]), unname(f$L_ci[1, ]), tolerance = 1e-10)
	expect_equal(unname(b$se_L), unname(as.vector(f$L_sd)), tolerance = 1e-10)
})

test_that("a symmetric fit with an attached bootstrap reports a, U and L through the fit's methods", {
	skip_on_cran()
	mk = r10f_sym_net(seed = 10)
	f = r10f_quiet(ame(mk(), R = 1, symmetric = TRUE, method = "als", bootstrap = 40, verbose = FALSE))
	r10f_check_sym(f$bootstrap)
	ci = confint(f, which = "all")
	expect_true("L_d1" %in% rownames(ci))
	expect_equal(confint(f, parm = "L_d1"), ci["L_d1", , drop = FALSE])
	# a symmetric fit has one set of actor effects: ab_plot() draws them as the sender panel and
	# refuses the receiver panel, as the sampler route does
	expect_s3_class(ab_plot(f, effect = "sender"), "ggplot")
	expect_error(ab_plot(f, effect = "receiver"), class = "lame_ab_no_receiver")
})

test_that("a directed bootstrap has no L channel", {
	skip_on_cran()
	set.seed(3)
	n = 10
	Y = matrix(rnorm(n * n), n) + outer(rnorm(n), rnorm(n)); diag(Y) = NA
	f = r10f_quiet(ame(Y, R = 1, method = "als", verbose = FALSE))
	b = r10f_quiet(ame_als_bootstrap(f, R = 40, seed = 1, verbose = FALSE))
	expect_error(confint(b, which = "L"), class = "lame_bad_argument")
	expect_false(any(grepl("^L_", rownames(confint(b)))))
})
