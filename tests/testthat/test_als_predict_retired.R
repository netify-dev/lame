# predict() and fitted() of a fast fit that dropped factor columns carrying no product (and fitted the rank that
# is left): the predictive mean is the fitted predictor and the product enters its mean and variance once

pr_net = function(n = 15, s = 0.4, seed = 702, sym = TRUE) {
	set.seed(seed)
	u = rnorm(n); v = if (sym) u else rnorm(n)
	a = rnorm(n, 0, .5); b = if (sym) a else rnorm(n, 0, .5)
	x = matrix(rnorm(n * n), n, n); if (sym) x = (x + t(x)) / sqrt(2)
	e = matrix(rnorm(n * n), n, n); if (sym) e = (e + t(e)) / sqrt(2)
	y = 1 * (-0.5 + 0.5 * x + outer(a, b, "+") + s * outer(u, v) + e > 0)
	if (sym) y[lower.tri(y)] = t(y)[lower.tri(y)]
	diag(y) = diag(x) = NA
	rn = sprintf("r%02d", 1:n)
	dimnames(y) = dimnames(x) = list(rn, rn)
	list(Y = y, X = x)
}
pr_fit = function(R, sym = TRUE, ...) {
	d = pr_net(sym = sym, ...)
	suppressWarnings(suppressMessages(ame_als(d$Y, Xdyad = d$X, R = R, family = "binary", symmetric = sym, verbose = FALSE)))
}
# predictive mean and variance against the fitted predictor and the transform
pr_check = function(f) {
	EZ = f$EZ[[1]]
	off = row(EZ) != col(EZ)
	pr = lame:::.ae_eb_predictive(f)
	expect_equal(predict(f, type = "link")[off], EZ[off], tolerance = 1e-10)
	expect_equal(fitted(f)[off], pnorm(EZ / sqrt(1 + pr$var[, , 1]))[off], tolerance = 1e-10)
	expect_equal(predict(f, type = "response")[off], fitted(f)[off], tolerance = 0)
	pr
}

test_that("a fit that drops factor columns predicts its fitted predictor, with the product's variance counted once", {
	f = pr_fit(3)
	ret = f$eb$retirement
	expect_identical(ret$steps[[1L]]$reason, "no product")
	expect_gt(f$R, 0L); expect_lt(f$R, 3L)
	expect_identical(as.integer(ret$effective_rank), f$R)
	pr = pr_check(f)
	# the variance of the predictor drawn from the fit's approximate posterior (simulate(posterior = TRUE))
	pd = lame:::.ae_sim_posterior(f)
	EZ = list(f$EZ[[1]])
	set.seed(5)
	B = 1500
	s1 = s2 = 0 * EZ[[1]]
	for (b in seq_len(B)) {
		d = lame:::.ae_sim_predictor_draw(pd, EZ)[[1]] - EZ[[1]]
		s1 = s1 + d; s2 = s2 + d^2
	}
	v = pr$var[, , 1]
	cell = row(v) != col(v)
	expect_lt(max(abs((s1 / B)[cell] / sqrt(v[cell] / B))), 5.5)
	ratio = ((s2 / B - (s1 / B)^2) / v)[cell]
	expect_gt(median(ratio), 0.9)
	expect_lt(median(ratio), 1.1)
})

test_that("a fit that drops every factor column and a fit that drops none predict their fitted predictor", {
	f0 = pr_fit(3, sym = FALSE, seed = 701)
	expect_identical(f0$R, 0L)
	expect_identical(f0$eb$retirement$requested_rank, 3L)
	expect_identical(f0$eb$retirement$steps[[1L]]$reason, "no product")
	pr_check(f0)
	f1 = pr_fit(1, sym = FALSE, s = 1.5, seed = 3)
	expect_null(f1$eb$retirement)
	pr_check(f1)
})

test_that("a bootstrap of a fit that drops factor columns reports the kept columns, and confint() labels them", {
	d = pr_net()
	f = suppressWarnings(suppressMessages(ame_als(d$Y, Xdyad = d$X, R = 3, family = "binary", symmetric = TRUE,
		bootstrap = 40, bootstrap_seed = 1, verbose = FALSE)))
	ret = f$eb$retirement
	expect_identical(ret$steps[[1L]]$reason, "no product")
	expect_gt(f$R, 0L); expect_lt(f$R, 3L)
	b = f$bootstrap
	n = nrow(f$U)
	expect_identical(dim(b$point_U), c(n, as.integer(f$R)))
	expect_identical(ncol(b$U_aligned), n * as.integer(f$R))
	expect_identical(ncol(b$U_raw), n * as.integer(f$R))
	expect_length(b$se_U, n * f$R)
	expect_length(b$sv_separation$resolved, f$R)
	ci = confint(f$bootstrap, which = "U")
	expect_identical(nrow(ci), n * as.integer(f$R))
	expect_identical(rownames(ci), as.vector(outer(rownames(f$U), paste0("d", seq_len(f$R)), function(a, k) paste0("U_", k, "_", a))))
	expect_no_error(confint(f))
	expect_no_error(confint(f$bootstrap))
})
