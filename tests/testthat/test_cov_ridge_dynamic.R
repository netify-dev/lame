# node covariate coefficients under moving effects have most of their draws effective

ridge_ess = function(fit, cols) {
	B = fit$BETA
	ic = if (length(dim(B)) == 3L) B[, 1L, 1L] else B[, 1L]
	c(
		intercept = unname(coda::effectiveSize(ic)),
		vapply(cols, function(k) {
			x = if (length(dim(B)) == 3L) B[, k, 1L] else B[, k]
			unname(coda::effectiveSize(x))
		}, numeric(1))
	)
}

test_that('a directed panel with uncentred node covariates and moving effects mixes its intercept path and coefficients', {
	skip_on_cran()
	data('dutchcollege', package = 'lame')
	actors = sprintf('S%02d', seq_len(nrow(dutchcollege$Y)))
	Y = lapply(2:7, function(t) {
		Yt = (dutchcollege$Y[, , t] > 0) * 1
		diag(Yt) = NA
		dimnames(Yt) = list(actors, actors)
		Yt
	})
	X_node = dutchcollege$X[, 'program', drop = FALSE]
	rownames(X_node) = actors
	Xn = lapply(Y, function(y) X_node)
	fit = suppressWarnings(lame::lame(
		Y,
		Xrow = Xn,
		Xcol = Xn,
		family = 'binary',
		R = 0,
		dynamic_ab = TRUE,
		burn = 200,
		nscan = 2000,
		odens = 5,
		chains = 1L,
		seed = 11,
		verbose = FALSE,
		gof = FALSE
	))
	ess = ridge_ess(fit, c('program_row', 'program_col'))
	expect_true(all(ess > 100))
})

test_that('a symmetric panel with an uncentred node covariate and moving effects mixes its intercept path', {
	skip_on_cran()
	set.seed(5)
	n = 25L; TT = 4L
	nm = sprintf('a%02d', seq_len(n))
	x = matrix(sample(2:4, n, TRUE), n, 1, dimnames = list(nm, 'grade'))
	a = rnorm(n, 0, 0.5)
	Y = lapply(seq_len(TT), function(t) {
		e = matrix(rnorm(n * n), n); e = (e + t(e)) / sqrt(2)
		y = -1 + 0.3 * outer(x[, 1], x[, 1], '+') + outer(a, a, '+') + e
		diag(y) = NA
		dimnames(y) = list(nm, nm)
		y
	})
	fit = suppressWarnings(lame::lame(
		Y,
		Xrow = lapply(Y, function(y) x),
		symmetric = TRUE,
		family = 'normal',
		R = 0,
		dynamic_ab = TRUE,
		burn = 200,
		nscan = 2000,
		odens = 5,
		chains = 1L,
		seed = 3,
		verbose = FALSE,
		gof = FALSE
	))
	cn = colnames(fit$BETA)
	ess = ridge_ess(fit, cn[grepl('grade', cn)])
	expect_true(all(ess > 100))
})

test_that('a two-mode panel with uncentred row and column covariates and moving effects mixes its intercept path', {
	skip_on_cran()
	set.seed(9)
	nr = 20L; nc = 15L; TT = 4L
	rn = sprintf('r%02d', seq_len(nr)); cn = sprintf('c%02d', seq_len(nc))
	xr = matrix(sample(2:4, nr, TRUE), nr, 1, dimnames = list(rn, 'level'))
	xc = matrix(sample(2:4, nc, TRUE), nc, 1, dimnames = list(cn, 'size'))
	Y = lapply(seq_len(TT), function(t) {
		y = -2 + 0.4 * outer(xr[, 1], rep(1, nc)) + 0.3 * outer(rep(1, nr), xc[, 1]) +
			outer(rnorm(nr, 0, 0.5), rnorm(nc, 0, 0.5), '+') + matrix(rnorm(nr * nc), nr, nc)
		dimnames(y) = list(rn, cn)
		y
	})
	fit = suppressWarnings(lame::lame(
		Y,
		Xrow = lapply(Y, function(y) xr),
		Xcol = lapply(Y, function(y) xc),
		mode = 'bipartite',
		family = 'normal',
		R = 0,
		dynamic_ab = TRUE,
		burn = 200,
		nscan = 2000,
		odens = 5,
		chains = 1L,
		seed = 4,
		verbose = FALSE,
		gof = FALSE
	))
	cnm = colnames(fit$BETA)
	ess = ridge_ess(fit, cnm[grepl('level|size', cnm)])
	expect_true(all(ess > 100))
})

test_that('moving coefficients of time-constant node covariates mix with fixed effects (dynamic_beta)', {
	# with fixed effects a node coefficient's whole path trades with the effects of its margin
	skip_on_cran()
	set.seed(12)
	n = 25L; TT = 5L
	nm = sprintf('a%02d', seq_len(n))
	xr = matrix(sample(2:4, n, TRUE), n, 1, dimnames = list(nm, 'level'))
	xc = matrix(sample(2:4, n, TRUE), n, 1, dimnames = list(nm, 'size'))
	a = rnorm(n, 0, 0.5); b = rnorm(n, 0, 0.5)
	Y = lapply(seq_len(TT), function(t) {
		z = 0.3 * outer(xr[, 1], rep(1, n)) + 0.2 * outer(rep(1, n), xc[, 1]) + outer(a, b, '+') + matrix(rnorm(n * n), n, n)
		y = matrix(findInterval(z, quantile(z, c(0.4, 0.7, 0.9))), n, n)
		diag(y) = NA
		dimnames(y) = list(nm, nm)
		y
	})
	fit = suppressWarnings(lame::lame(
		Y,
		Xrow = lapply(Y, function(y) xr),
		Xcol = lapply(Y, function(y) xc),
		family = 'ordinal',
		R = 0,
		dynamic_beta = TRUE,
		burn = 200,
		nscan = 2000,
		odens = 5,
		chains = 1L,
		seed = 6,
		verbose = FALSE,
		gof = FALSE
	))
	ess = apply(fit$BETA, c(2, 3), function(x) coda::effectiveSize(x))
	# the smallest of them runs from 56 to 92 over 14 seeds, the median from 81 to 113
	expect_true(all(ess > 40))
	expect_gt(median(ess), 65)
})
