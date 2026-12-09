# a binary rank of a directed one-mode fit starts from the rank-0 mode with its factors at the leading singular pairs
# of the weighted working residual (.ae_spectral_start); the cold start shrank a product of moderate strength to an
# exact zero, which the iteration keeps, and the fit then reported the rank asked for. a settled column that keeps no
# product (every cell below 1e-4 on the predictor scale, .ae_zero_columns) leaves the report only: the estimates are
# those of the rank asked for, with no refit (.ae_retire_columns, .ae_drop_empty_columns)

# a directed binary panel of n actors and Tt periods: sender and receiver effects (variance 0.5, correlation 0.5), one
# dyadic covariate (slope 3, so the cells carry little information each) and a rank-2 product scaled to the off-diagonal sd `sd_uv` (0 for none)
spec_sim = function(n, Tt, sd_uv, seed) {
	set.seed(seed)
	nm = sprintf("a%02d", seq_len(n))
	ab = matrix(rnorm(2 * n), n, 2) %*% chol(0.5 * matrix(c(1, 0.5, 0.5, 1), 2))
	P = tcrossprod(matrix(rnorm(2 * n), n), matrix(rnorm(2 * n), n))
	P = if (sd_uv > 0) sd_uv * P / sd(P[row(P) != col(P)]) else 0 * P
	Y = X = list()
	for (t in seq_len(Tt)) {
		x = matrix(rnorm(n * n), n)
		y = 1 * (0.2 + 3 * x + outer(ab[, 1], ab[, 2], "+") + P + matrix(rnorm(n * n), n) > 0)
		diag(y) = NA
		dimnames(y) = list(nm, nm)
		Y[[t]] = y
		X[[t]] = array(x, c(n, n, 1), dimnames = list(nm, nm, "x"))
	}
	names(Y) = names(X) = paste0("t", seq_len(Tt))
	dimnames(P) = list(nm, nm)
	list(Y = Y, X = X, P = P)
}

test_that("the spectral start takes the rank-0 mode and the singular pairs of its weighted working residual", {
	set.seed(4101)
	nr = 9L; Tt = 3L; R = 2L
	W = array(runif(nr * nr * Tt, 0.1, 1), c(nr, nr, Tt)); Z = array(rnorm(nr * nr * Tt), c(nr, nr, Tt)); eta = array(rnorm(nr * nr * Tt), c(nr, nr, Tt))
	W[1, 2, 1] = NA; Z[1, 2, 1] = NA
	ir0 = list(fit = list(mu = 0.3, beta = 1.2, a = rnorm(nr), b = rnorm(nr), sab = diag(2), gamma = NULL), W = W, Z = Z, eta = eta)
	got = lame:::.ae_spectral_start(ir0, R)
	w = W; r = Z - eta; w[is.na(w) | is.na(r)] = 0; r[is.na(r)] = 0
	rbar = apply(w * r, 1:2, sum) / apply(w, 1:2, sum); diag(rbar) = 0
	s = svd(rbar)
	expect_equal(tcrossprod(got$U, got[["V"]]), s$u[, 1:2] %*% diag(s$d[1:2]) %*% t(s$v[, 1:2]), tolerance = 1e-10)
	expect_equal(colSums(got$U^2), colSums(got[["V"]]^2), tolerance = 1e-10)
	expect_identical(got[c("mu", "beta", "a", "b", "sab")], ir0$fit[c("mu", "beta", "a", "b", "sab")])
	# a multistart start keeps its own factors
	st = list(U = matrix(1, nr, R), V = matrix(2, nr, R))
	got2 = lame:::.ae_spectral_start(ir0, R, st)
	expect_identical(got2$U, st$U); expect_identical(got2[["V"]], st$V); expect_identical(got2$mu, 0.3)
})

test_that("a settled column without product is recorded and dropped from the report, with no refit", {
	mk = function(Rr, zero) {
		U = matrix(1, 6, Rr); if (length(zero)) U[, zero] = 0
		list(
			fit = list(U = U, V = U, eb_mf = list(record = list(converged = TRUE, termination = "converged", iterations = 3L))),
			stationarity = list(pass = TRUE, termination = "converged"),
			retained = Rr
		)
	}
	expect_identical(lame:::.ae_zero_columns(mk(3L, 2L)$fit, FALSE), c(FALSE, TRUE, FALSE))
	expect_identical(lame:::.ae_zero_columns(list(U = matrix(1e-3, 4, 1), V = matrix(1e-2, 4, 1)), FALSE), TRUE)
	expect_identical(lame:::.ae_zero_columns(list(U = matrix(0.1, 4, 1), V = matrix(0.1, 4, 1)), FALSE), FALSE)
	seen = integer(0)
	run = function(init, Rr) { seen <<- c(seen, Rr); mk(Rr, if (Rr == 3L) c(1L, 3L) else integer(0)) }
	ir = lame:::.ae_retire_columns(run, NULL, 3L, FALSE, TRUE)
	# the rank asked for is the only one fitted
	expect_identical(seen, 3L); expect_identical(ir$retained, 3L)
	ret = ir$retirement
	expect_identical(ret$requested_rank, 3L); expect_identical(ret$fitted_rank, 3L); expect_identical(ret$effective_rank, 1L)
	expect_identical(ret$empty_columns, c(1L, 3L)); expect_true(ret$settled)
	expect_identical(ret$steps[[1L]]$reason, "no product"); expect_false(ret$steps[[1L]]$refit)
	tx = lame:::.ae_retirement_text(ret, "binary")
	expect_match(tx$head, "Rank 3 was requested; 2 of its factor columns retained no product, so the fit reports rank 1")
	expect_match(tx$why, "no refit at a lower rank")
	# the report drops the empty columns; the fitted state keeps them
	out = list(U = cbind(0, 1:4, 0), V = cbind(0, 4:1, 0), U_sd = matrix(1, 4, 3), V_sd = matrix(1, 4, 3), UVPM = tcrossprod(1:4, 4:1), R = 3L, eb = list(retirement = ret))
	rep = lame:::.ae_drop_empty_columns(out, c(1L, 3L))
	expect_identical(rep$R, 1L); expect_identical(dim(rep$U), c(4L, 1L)); expect_identical(dim(rep$V_sd), c(4L, 1L))
	back = lame:::.ae_product_restore(rep, state = FALSE)
	expect_identical(back$U, out$U); expect_identical(back$R, 3L)
	none = lame:::.ae_drop_empty_columns(out, 1:3)
	expect_identical(none$R, 0L); expect_null(none$U); expect_null(none$UVPM)
})

test_that("a binary rank-2 product of moderate strength is kept by the fast route", {
	skip_on_cran()
	# the cold start returned this product as an exact zero at rank 2, with the slope at 2.64
	d = spec_sim(40L, 3L, 0.45, 101L)
	fit = lame_als(d$Y, Xdyad = d$X, R = 2, family = "binary", verbose = FALSE)
	expect_identical(fit$R, 2L); expect_null(fit$eb$retirement)
	M = as.matrix(fit$UVPM)[rownames(d$P), colnames(d$P)]; off = row(M) != col(M)
	expect_gt(max(abs(M[off])), 0.2)
	expect_gt(cor(M[off], d$P[off]), 0.5)
	expect_equal(unname(coef(fit)[2]), 3, tolerance = 0.1)
})

test_that("a binary rank-2 fit of a network without a product reports rank 0 and keeps the rank-2 estimates", {
	skip_on_cran()
	d = spec_sim(40L, 3L, 0, 101L)
	w = NULL
	fit2 = withCallingHandlers(lame_als(d$Y, Xdyad = d$X, R = 2, family = "binary", verbose = FALSE),
		lame_als_retirement = function(x) { w <<- x; invokeRestart("muffleWarning") })
	# a warning that says how many dimensions were requested and kept, and that a weaker product may remain
	expect_s3_class(w, "warning")
	expect_match(conditionMessage(w), "Rank 2 was requested; the fit kept 0 multiplicative dimensions.", fixed = TRUE)
	expect_match(conditionMessage(w), "standard errors do not account for it", fixed = TRUE)
	expect_match(conditionMessage(w), "method = \"mcmc\" resolves weaker structure", fixed = TRUE)
	pr = paste(capture.output(print(fit2)), collapse = " ")
	expect_match(pr, "the fit kept 0 multiplicative dimensions", fixed = TRUE)
	expect_match(pr, "resolves weaker structure", fixed = TRUE)
	expect_identical(fit2$R, 0L); expect_identical(fit2$R_requested, 2L)
	ret = fit2$eb$retirement
	expect_identical(ret$fitted_rank, 2L); expect_identical(ret$steps[[1L]]$reason, "no product"); expect_false(ret$steps[[1L]]$refit)
	expect_null(fit2$U); expect_null(fit2$UVPM)
	# the estimates are those of the rank-2 fit: its state has two columns, without product
	st = lame:::.ae_product_restore(fit2)
	expect_identical(st$R, 2L); expect_lt(max(abs(tcrossprod(st$U, st[["V"]]))), 1e-4)
	expect_true(all(is.finite(stats::confint(fit2)))); expect_true(lame:::.ae_fit_formed(fit2))
	expect_false(any(grepl("latent factors: the fitted product", utils::capture.output(print(summary(fit2))))))
})

test_that("the statement of a fit that kept fewer dimensions has the weak-structure sentence for binary fits only", {
	ret = list(requested_rank = 2L, effective_rank = 1L, fitted_rank = 2L, steps = list(list(reason = "no product", column = 2L, rank = 2L)))
	b = lame:::.ae_retirement_statement(ret, "binary")
	expect_identical(b$head, "Rank 2 was requested; the fit kept 1 multiplicative dimension.")
	expect_match(b$why[1L], "^One of its factor columns retained no product")
	expect_match(b$binary, "too weak for the fast route to resolve may remain; the standard errors do not account for it")
	for (fam in c("normal", "poisson")) {
		s = lame:::.ae_retirement_statement(ret, fam)
		expect_identical(s$head, b$head)
		expect_null(s$binary)
		w = tryCatch(lame:::.ae_inform_retirement(ret, fam), warning = function(x) x)
		expect_s3_class(w, "lame_als_retirement")
		expect_false(grepl("mcmc", conditionMessage(w), fixed = TRUE))
	}
	w = tryCatch(lame:::.ae_inform_retirement(ret, "binary"), warning = function(x) x)
	expect_s3_class(w, "lame_als_retirement")
	expect_match(conditionMessage(w), "resolves weaker structure", fixed = TRUE)
})
