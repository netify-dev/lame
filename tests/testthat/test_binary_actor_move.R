# binary fits: actor effects and positions drawn with the latent array integrated out

test_that("the effects of a sparse directed binary panel with moving effects mix", {
	skip_on_cran()
	set.seed(731)
	n = 30
	TT = 8
	nm = sprintf("a%02d", 1:n)
	ar1 = function() {
		x = matrix(0, n, TT)
		x[, 1] = rnorm(n)
		for (t in 2:TT) x[, t] = 0.95 * x[, t - 1] + rnorm(n, 0, sqrt(1 - 0.95^2))
		x
	}
	a = rnorm(n, 0, 2) + ar1()
	b = rnorm(n, 0, 2) + ar1()
	Y = X = list()
	for (t in 1:TT) {
		x = matrix(rnorm(n * n), n)
		e1 = matrix(rnorm(n * n), n)
		e2 = matrix(rnorm(n * n), n)
		e = e1 * sqrt(0.85) + e2 * sqrt(0.15)
		es = e1 * sqrt(0.85) - e2 * sqrt(0.15)
		e[lower.tri(e)] = t(es)[lower.tri(e)]
		y = 1 * (-3 + 0.5 * x + outer(a[, t], b[, t], "+") + e > 0)
		diag(y) = NA
		dimnames(y) = list(nm, nm)
		Y[[t]] = y
		X[[t]] = array(x, c(n, n, 1), dimnames = list(nm, nm, "x"))
	}
	names(Y) = names(X) = paste0("t", 1:TT)
	fit = suppressWarnings(lame(Y, Xdyad = X, family = "binary", dynamic_ab = TRUE, verbose = FALSE, chains = 2))
	r = fit$rhat
	ess = r$ess[grepl("^(a|b)_rms", r$parameter)]
	expect_length(ess, 2 * TT)
	# the slowest period's spread of sender or receiver effects
	expect_gt(min(ess), 55)
	expect_equal(fit$auto_extend$extensions, 0L)
})

test_that("the moving positions of a directed binary panel mix the size of each period's product", {
	skip_on_cran()
	set.seed(12)
	n = 30
	TT = 4
	nm = paste0("a", 1:n)
	u = rnorm(n)
	v = rnorm(n)
	Y = vector("list", TT)
	for (t in 1:TT) {
		u = 0.9 * u + sqrt(0.19) * rnorm(n)
		v = 0.9 * v + sqrt(0.19) * rnorm(n)
		y = 1 * (-1 + 1.2 * outer(u, v) + matrix(rnorm(n * n), n) > 0)
		diag(y) = NA
		dimnames(y) = list(nm, nm)
		Y[[t]] = y
	}
	names(Y) = paste0("t", 1:TT)
	# the full schedule from the start (without extensions there is no lean pilot, see ?lame)
	fit = lame(
		Y,
		family = "binary",
		R = 1,
		dynamic_uv = TRUE,
		burn = 500,
		nscan = 5000,
		odens = 5,
		verbose = FALSE,
		seed = 1,
		chains = 2,
		prior = list(chain_extensions = 0)
	)
	r = fit$rhat
	ess = r$ess[grepl("^uv_(rms|split)", r$parameter)]
	expect_length(ess, 2 * TT)
	# the slowest series keeps enough effective draws
	expect_gt(min(ess), 180)
	expect_true(fit$auto_extend$settled)
})
