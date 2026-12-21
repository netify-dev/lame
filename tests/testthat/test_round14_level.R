# round 14: the level of a binary panel on the dynamic fast route is the posterior mean the sampler reports

test_that("a binary panel with dynamic effects reports the level the sampler reports", {
	skip_on_cran()
	set.seed(5011); n = 40; Tt = 6
	nm = paste0("a", 1:n)
	a = rnorm(n, 0, 0.7); b = rnorm(n, 0, 0.7)
	Y = X = vector("list", Tt)
	for (t in 1:Tt) {
		if (t > 1) { a = 0.8 * a + rnorm(n, 0, 0.42); b = 0.8 * b + rnorm(n, 0, 0.42) }
		x = matrix(rnorm(n * n), n)
		y = 1 * (-0.5 + 0.5 * x + outer(a, b, "+") + matrix(rnorm(n * n), n) > 0)
		diag(y) = NA
		dimnames(y) = dimnames(x) = list(nm, nm)
		Y[[t]] = y; X[[t]] = array(x, c(n, n, 1), list(nm, nm, "x"))
	}
	names(Y) = names(X) = paste0("t", 1:Tt)
	q = function(e) suppressWarnings(suppressMessages(e))
	lev = function(f) as.matrix(summary(f)$coefficients)["intercept", 1]
	fa = q(lame(Y, Xdyad = X, family = "binary", dynamic_ab = TRUE, method = "als", verbose = FALSE))
	fm = q(lame(Y, Xdyad = X, family = "binary", dynamic_ab = TRUE, nscan = 6000, burn = 1000, odens = 10,
		verbose = FALSE, plot = FALSE, gof = FALSE, chains = 1))
	# the mode of the effects read the level about 0.012 toward zero here (one se is 0.016);
	# the posterior mean is within the sampler's Monte Carlo error
	expect_lt(abs(lev(fa) - lev(fm)), 0.006)
	# the fitted probabilities stay those of the reported linear predictor
	expect_equal(fa$fitted[[2]], stats::pnorm(fa$EZ[[2]]))
})

test_that("a binary panel with dynamic effects and a factor carries the product's variance into the reported level", {
	skip_on_cran()
	set.seed(3); n = 40; Tt = 6
	nm = paste0("a", 1:n)
	a = rnorm(n, 0, 0.7); b = rnorm(n, 0, 0.7); U = rnorm(n); V = rnorm(n)
	Y = X = vector("list", Tt)
	for (t in 1:Tt) {
		if (t > 1) { a = 0.8 * a + rnorm(n, 0, 0.42); b = 0.8 * b + rnorm(n, 0, 0.42) }
		x = matrix(rnorm(n * n), n)
		y = 1 * (-0.5 + 0.5 * x + outer(a, b, "+") + outer(U, V) + matrix(rnorm(n * n), n) > 0)
		diag(y) = NA
		dimnames(y) = dimnames(x) = list(nm, nm)
		Y[[t]] = y; X[[t]] = array(x, c(n, n, 1), list(nm, nm, "x"))
	}
	names(Y) = names(X) = paste0("t", 1:Tt)
	q = function(e) suppressWarnings(suppressMessages(e))
	lev = function(f) as.matrix(summary(f)$coefficients)["intercept", 1]
	fa = q(lame(Y, Xdyad = X, R = 1, family = "binary", dynamic_ab = TRUE, method = "als", verbose = FALSE))
	fm = q(lame(Y, Xdyad = X, R = 1, family = "binary", dynamic_ab = TRUE, nscan = 6000, burn = 1000, odens = 10,
		verbose = FALSE, plot = FALSE, gof = FALSE, chains = 1))
	# the shift from the additive paths alone left the level 0.0062 above the sampler's here
	expect_lt(abs(lev(fa) - lev(fm)), 0.0045)
})
