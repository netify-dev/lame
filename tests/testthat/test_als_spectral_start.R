# a binary rank of a directed one-mode fit starts from the rank-0 mode with its factors at the leading singular pairs
# of the weighted working residual (.ae_spectral_start); the cold start shrank a product of moderate strength to an
# exact zero, which the iteration keeps, and the fit then reported the rank asked for. a settled column that keeps no
# product (every cell below 1e-4 on the predictor scale, .ae_zero_columns) is dropped and the rank that is left is
# fitted (.ae_retire_columns)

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

test_that("a settled rank with a column without product is recorded and the next rank down is fitted", {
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
	seen = integer(0); starts = list()
	run = function(init, Rr) { seen <<- c(seen, Rr); starts[[length(starts) + 1L]] <<- init; mk(Rr, if (Rr == 3L) c(1L, 3L) else integer(0)) }
	init = list(U = matrix(1:18, 6, 3), V = matrix(19:36, 6, 3))
	ir = lame:::.ae_retire_columns(run, init, 3L, FALSE, TRUE)
	# the rank asked for, then the next rank down (not the number of columns left: a rank above what the data
	# support can lose columns a lower rank holds), started from the strongest columns of the start given
	expect_identical(seen, c(3L, 2L)); expect_identical(ir$retained, 2L)
	expect_identical(starts[[2L]]$U, init$U[, 1:2, drop = FALSE]); expect_identical(starts[[2L]][["V"]], init[["V"]][, 1:2, drop = FALSE])
	ret = ir$retirement
	expect_identical(ret$requested_rank, 3L); expect_identical(ret$effective_rank, 2L); expect_true(ret$settled)
	expect_null(ret$fitted_rank); expect_null(ret$empty_columns); expect_null(ret$dropped)
	expect_length(ret$steps, 1L)
	expect_identical(ret$steps[[1L]]$reason, "no product"); expect_identical(ret$steps[[1L]]$column, c(1L, 3L))
	expect_identical(ret$steps[[1L]]$rank, 3L); expect_identical(ret$steps[[1L]]$to, 2L); expect_null(ret$steps[[1L]]$refit)
	tx = lame:::.ae_retirement_text(ret, "binary")
	expect_match(tx$head, "Rank 3 was requested; the data support 2. 1 factor column not supported by the data was retired, and the fit is the rank-2 fit.", fixed = TRUE)
	expect_match(tx$why, "At rank 3, 2 factor columns retained no product", fixed = TRUE)
	expect_match(tx$why, "so rank 2 was fitted.", fixed = TRUE)
	expect_false(any(grepl("no refit|dropped from the report", c(tx$head, tx$why))))
	# every column empty at every rank: one rank down at a time to the rank-0 fit, from the cold start
	seen = integer(0); cold = logical(0)
	run0 = function(init, Rr) { seen <<- c(seen, Rr); cold <<- c(cold, is.null(init)); mk(Rr, seq_len(Rr)) }
	ir0 = lame:::.ae_retire_columns(run0, init, 2L, FALSE, TRUE)
	expect_identical(seen, c(2L, 1L, 0L)); expect_identical(cold, c(FALSE, FALSE, TRUE))
	expect_identical(ir0$retirement$effective_rank, 0L)
	why0 = lame:::.ae_retirement_text(ir0$retirement, "poisson")$why
	expect_length(why0, 2L)
	expect_match(why0[1L], "At rank 2, 2 factor columns retained no product", fixed = TRUE); expect_match(why0[1L], "so rank 1 was fitted.", fixed = TRUE)
	expect_match(why0[2L], "At rank 1, one factor column retained no product", fixed = TRUE)
	expect_match(why0[2L], "so rank 0 was fitted (no latent factors).", fixed = TRUE)
	# a lower rank that holds its columns ends the steps: asking for more never returns fewer factors
	seen = integer(0)
	run2 = function(init, Rr) { seen <<- c(seen, Rr); mk(Rr, if (Rr > 2L) seq_len(Rr) else integer(0)) }
	ir2 = lame:::.ae_retire_columns(run2, NULL, 4L, FALSE, TRUE)
	expect_identical(seen, c(4L, 3L, 2L)); expect_identical(ir2$retirement$effective_rank, 2L)
	expect_identical(vapply(ir2$retirement$steps, function(z) z$to, 1L), c(3L, 2L))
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

test_that("a binary rank-2 fit of a network without a product is the rank-0 fit", {
	skip_on_cran()
	d = spec_sim(40L, 3L, 0, 101L)
	w = NULL
	fit2 = withCallingHandlers(lame_als(d$Y, Xdyad = d$X, R = 2, family = "binary", verbose = FALSE),
		lame_als_retirement = function(x) { w <<- x; invokeRestart("muffleMessage") })
	# a message that says how many dimensions were requested and kept, and that a weaker product may remain
	expect_s3_class(w, "message")
	expect_match(conditionMessage(w), "Rank 2 was requested; the fit kept 0 multiplicative dimensions.", fixed = TRUE)
	expect_match(conditionMessage(w), "standard errors do not account for it", fixed = TRUE)
	expect_match(conditionMessage(w), "method = \"mcmc\" resolves weaker structure", fixed = TRUE)
	pr = paste(capture.output(print(fit2)), collapse = " ")
	expect_match(pr, "the fit kept 0 multiplicative dimensions", fixed = TRUE)
	expect_match(pr, "resolves weaker structure", fixed = TRUE)
	expect_identical(fit2$R, 0L); expect_identical(fit2$R_requested, 2L)
	ret = fit2$eb$retirement
	expect_identical(as.integer(ret$effective_rank), 0L); expect_null(ret$fitted_rank)
	expect_identical(ret$steps[[1L]]$reason, "no product"); expect_null(ret$steps[[1L]]$refit)
	expect_null(fit2$U); expect_true(all(fit2$UVPM == 0))
	# the estimates are those of the rank-0 fit
	fit0 = suppressMessages(lame_als(d$Y, Xdyad = d$X, R = 0, family = "binary", verbose = FALSE))
	expect_equal(coef(fit2), coef(fit0), tolerance = 1e-10)
	expect_equal(vcov(fit2), vcov(fit0), tolerance = 1e-10)
	st = lame:::.ae_product_restore(fit2)
	expect_identical(st$R, 0L); expect_null(st$U)
	expect_true(all(is.finite(stats::confint(fit2)))); expect_true(lame:::.ae_fit_formed(fit2))
	expect_false(any(grepl("latent factors: the fitted product", utils::capture.output(print(summary(fit2))))))
})

test_that("the statement of a fit that kept fewer dimensions has the weak-structure sentence for binary fits only", {
	ret = list(requested_rank = 2L, effective_rank = 1L, steps = list(list(reason = "no product", column = 2L, rank = 2L)))
	b = lame:::.ae_retirement_statement(ret, "binary")
	expect_identical(b$head, "Rank 2 was requested; the fit kept 1 multiplicative dimension.")
	expect_match(b$why[1L], "^The data support 1\\. 1 factor column not supported by the data was retired, and the fit is the rank-1 fit\\.$")
	expect_match(b$why[2L], "^At rank 2, one factor column retained no product .*, so rank 1 was fitted\\.$")
	expect_match(b$binary, "too weak for the fast route to resolve may remain; the standard errors do not account for it")
	for (fam in c("normal", "poisson")) {
		s = lame:::.ae_retirement_statement(ret, fam)
		expect_identical(s$head, b$head)
		expect_null(s$binary)
		w = tryCatch(lame:::.ae_inform_retirement(ret, fam), message = function(x) x)
		expect_s3_class(w, "lame_als_retirement")
		expect_false(grepl("mcmc", conditionMessage(w), fixed = TRUE))
	}
	w = tryCatch(lame:::.ae_inform_retirement(ret, "binary"), message = function(x) x)
	expect_s3_class(w, "lame_als_retirement")
	expect_match(conditionMessage(w), "resolves weaker structure", fixed = TRUE)
})
