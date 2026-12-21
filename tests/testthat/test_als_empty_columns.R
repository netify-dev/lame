# a fast fit that keeps k factor columns is the rank-k fit: columns that carry no product are dropped and the
# rank that is left is fitted, in fits, in refits and in bootstrap replicates. (a settled fit used to keep the
# estimates of the rank it stopped at and to drop the empty columns from its report only; those estimates
# carried a factor variance that no column supported, at a point that depended on the order of the actors)

q = function(e) suppressWarnings(suppressMessages(e))
two_mode = function(seed, n = 10, nc = 6, uv = 0, family = "poisson") {
	set.seed(seed)
	rn = sprintf("a%02d", 1:n); cn = sprintf("b%02d", 1:nc)
	X = matrix(rnorm(n * nc), n, nc, dimnames = list(rn, cn))
	eta = -0.3 + 0.6 * X + outer(rnorm(n, 0, 0.5), rnorm(nc, 0, 0.5), "+") +
		uv * matrix(rnorm(n * 2), n) %*% t(matrix(rnorm(nc * 2), nc))
	Y = if (family == "poisson") matrix(rpois(n * nc, exp(pmin(eta * 0.6, 3))), n, nc) else 1 * (eta + rnorm(n * nc) > 0)
	dimnames(Y) = list(rn, cn)
	list(Y = Y, X = X)
}
fast = function(d, R, family = "poisson") q(ame_als(d$Y, Xdyad = d$X, family = family, R = R, mode = "bipartite", verbose = FALSE))

test_that("a fit whose requested columns carry no product is the fit of the rank that is left", {
	skip_on_cran()
	d = two_mode(1018)
	f2 = fast(d, 2); f0 = fast(d, 0)
	expect_identical(f2$R, 0L)
	expect_identical(f2$R_requested, 2L)
	expect_null(f2$U)
	# every estimate is the rank-0 fit's
	expect_equal(coef(f2), coef(f0), tolerance = 1e-10)
	expect_equal(vcov(f2), vcov(f0), tolerance = 1e-10)
	expect_equal(f2$VC, f0$VC, tolerance = 1e-10)
	expect_equal(fitted(f2), fitted(f0), tolerance = 1e-10)
	expect_equal(fitted(f2, plug_in = FALSE), fitted(f0, plug_in = FALSE), tolerance = 1e-10)
	expect_equal(simulate(f2, nsim = 3, seed = 4)$Y, simulate(f0, nsim = 3, seed = 4)$Y)
	# the fitted mean of the counts is near the data's (it was six times the data's mean)
	expect_lt(abs(mean(fitted(f2, plug_in = FALSE)) / mean(d$Y) - 1), 0.25)
	# the record: the steps down, and none of the entries of a report with columns left out
	ret = f2$eb$retirement
	expect_identical(ret$requested_rank, 2L)
	expect_identical(as.integer(ret$effective_rank), 0L)
	expect_true(all(vapply(ret$steps, function(st) identical(st$reason, "no product"), TRUE)))
	expect_null(ret$empty_columns); expect_null(ret$fitted_rank); expect_null(ret$dropped)
	expect_message(suppressWarnings(ame_als(d$Y, Xdyad = d$X, family = "poisson", R = 2, mode = "bipartite", verbose = FALSE)),
		class = "lame_als_retirement")
	expect_output(print(f2), "rank 0 was fitted")
})

test_that("the fit of a requested rank the data do not support does not depend on the order of the actors", {
	skip_on_cran()
	d = two_mode(1018)
	set.seed(3); pr = sample(10); pc = sample(6)
	f = fast(d, 2)
	fp = fast(list(Y = d$Y[pr, pc], X = d$X[pr, pc]), 2)
	expect_equal(coef(fp), coef(f), tolerance = 1e-8)
	expect_equal(fitted(fp)[rownames(d$Y), colnames(d$Y)], fitted(f), tolerance = 1e-8)
})

test_that("a refit follows the rule of a fit: columns without product on the new data leave, and the rank left is fitted", {
	skip_on_cran()
	# on its own data the refit is the fit
	d = two_mode(1018)
	f2 = fast(d, 2)
	r = q(ame_als_refit(f2))
	expect_identical(r$R, 0L); expect_identical(r$R_requested, 2L)
	expect_equal(coef(r), coef(f2), tolerance = 1e-5)
	# a rank-1 fit refitted on a network without multiplicative structure: the refit is the rank-0 fit of that network
	ds = two_mode(1, n = 16, nc = 12, uv = 1.2, family = "binary")
	fs = fast(ds, 1, "binary")
	expect_identical(fs$R, 1L)
	dn = two_mode(501, n = 16, nc = 12, uv = 0, family = "binary")
	# the covariate as the matrix the fit took
	rn = q(ame_als_refit(fs, Y_new = dn$Y, X_new = dn$X))
	f0 = fast(dn, 0, "binary")
	expect_identical(rn$R, 0L); expect_identical(rn$R_requested, 1L)
	expect_null(rn$U)
	expect_equal(coef(rn), coef(f0), tolerance = 1e-4)
	expect_equal(fitted(rn), fitted(f0), tolerance = 1e-4)
	ret = rn$eb$retirement
	expect_identical(as.integer(ret$requested_rank), 1L); expect_identical(as.integer(ret$effective_rank), 0L)
	expect_identical(ret$steps[[1]]$reason, "no product")
	expect_true(all(is.finite(stats::confint(rn))))
	expect_true(all(is.finite(stats::predict(rn))))
})

test_that("a bootstrap replicate that loses the fit's column is summarised at the fit's rank, and the angles of a rank-1 fit are those of every replicate", {
	skip_on_cran()
	ds = two_mode(1, n = 16, nc = 12, uv = 1.2, family = "binary")
	fs = fast(ds, 1, "binary")
	b = q(ame_als_bootstrap(fs, R = 60, seed = 3, verbose = FALSE))
	expect_identical(b$n_valid, 60L)
	# some replicates kept no column: their positions are zero and their direction is absent
	lost = rowSums(abs(b$U_raw)) == 0
	expect_gt(sum(lost), 0L)
	expect_lt(sum(lost), 30L)
	expect_equal(dim(b$subspace$U), c(60L, 1L))
	expect_true(all(b$subspace$U[lost, 1L] == 90))
	expect_true(all(b$subspace$U[!lost, 1L] < 90))
	expect_equal(unname(b$subspace$largest["U", "median"]), stats::median(b$subspace$U[, 1L]))
	expect_equal(unname(b$subspace$largest["U", "q95"]), unname(stats::quantile(b$subspace$U[, 1L], 0.95)))
	expect_true(all(is.finite(b$se)) && all(is.finite(b$se_U)) && all(is.finite(b$se_V)))
})

test_that("a rank above what the data support returns the fit of the highest rank that holds its columns", {
	skip_on_cran()
	# a binary network of 25 actors with a clear rank-2 product: at ranks 3 and 4 the iteration loses every
	# column, and the fit went to the number of columns left, rank 0, where rank 2 keeps both
	set.seed(1); n = 25
	P = tcrossprod(matrix(rnorm(n * 2), n), matrix(rnorm(n * 2), n))
	Y = 1 * (matrix(rnorm(n * n), n) + P > 0.5); diag(Y) = NA; dimnames(Y) = list(paste0("r", 1:n), paste0("r", 1:n))
	f2 = ame_als(Y, family = "binary", R = 2, verbose = FALSE)
	expect_identical(f2$R, 2L)
	off = row(P) != col(P)
	expect_gt(cor(f2$UVPM[off], P[off]), 0.7)
	for (R in 3:4) {
		expect_message(f <- ame_als(Y, family = "binary", R = R, verbose = FALSE), class = "lame_als_retirement")
		expect_identical(f$R, 2L)
		expect_identical(f$R_requested, as.integer(R))
		expect_equal(coef(f), coef(f2), tolerance = 1e-10)
		expect_equal(fitted(f), fitted(f2), tolerance = 1e-10)
		expect_equal(vcov(f), vcov(f2), tolerance = 1e-10)
		st = f$eb$retirement$steps
		expect_identical(vapply(st, function(s) s$rank, 1L), rev(seq.int(3L, R)))
		expect_identical(vapply(st, function(s) s$to, 1L), rev(seq.int(2L, R - 1L)))
		expect_true(all(vapply(st, function(s) identical(s$reason, "no product"), TRUE)))
	}
})
