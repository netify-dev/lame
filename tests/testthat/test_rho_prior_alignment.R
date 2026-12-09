# ame() and lame() share the dyadic correlation prior, flat on (-1, 1) (R/rho_prior.R)
# shared definition, prior-only runs in every family, ame() against a single-period lame()

# n x n latent pairs: dyads (e_ij, e_ji) with variance s2 and correlation rho
rp_pairs = function(n, rho, s2 = 1) {
	up = which(upper.tri(matrix(0, n, n)), arr.ind = TRUE)
	e1 = rnorm(nrow(up), 0, sqrt(s2))
	e2 = rho * e1 + sqrt(1 - rho^2) * rnorm(nrow(up), 0, sqrt(s2))
	z = matrix(0, n, n)
	z[up] = e1
	z[up[, 2:1, drop = FALSE]] = e2
	z
}

test_that('ame() and lame() read one prior of the dyadic correlation', {
	expect_identical(lame:::.lame_rho_prior_power(), 0)
	# the log density is constant
	r = c(-0.7, 0, 0.3, 0.95)
	expect_equal(diff(lame:::.lame_rho_prior_log(r)), rep(0, 3))
	expect_equal(diff(lame:::.lame_rho_prior_log(r, power = 1)), diff(log(1 - r^2)))
	expect_equal(diff(lame:::.lame_rho_prior_log(r, power = -0.5)), diff(-0.5 * log(1 - r^2)))
})

test_that('ame() with next to no data returns the prior of the dyadic correlation, in every family', {
	skip_on_cran()
	n = 6L
	nm = sprintf('a%02d', 1:n)
	for (family in c('normal', 'binary', 'poisson', 'ordinal')) {
		# two observed cells in different dyads carry no information on rho
		Y = matrix(NA_real_, n, n, dimnames = list(nm, nm))
		Y[1, 2] = switch(family, normal = 0.3, binary = 1, poisson = 2, ordinal = 2, 1)
		Y[3, 4] = switch(family, normal = -0.2, 0)
		fit = suppressMessages(suppressWarnings(ame(
			Y,
			family = family,
			R = 0,
			burn = 200,
			nscan = 3000,
			odens = 1,
			seed = 1,
			verbose = FALSE,
			gof = FALSE
		)))
		rho = fit$VC[, 'rho']
		# the uniform prior has variance 1/3 and mass 0.1 beyond |0.9| (2 Beta(2, 2) - 1: 0.2; the arc-sine prior: 0.5)
		expect_lt(abs(var(rho) - 1 / 3), 0.07)
		expect_lt(abs(mean(abs(rho) > 0.9) - 0.1), 0.05)
		expect_lt(abs(mean(rho)), 0.2)
	}
})

test_that('ame() and a single-period lame() return the same posterior of rho', {
	skip_on_cran()
	n = 10L
	set.seed(5501)
	nm = sprintf('a%02d', 1:n)
	x = array(rnorm(n * n), c(n, n, 1), dimnames = list(nm, nm, 'x1'))
	a = rnorm(n, 0, .6); b = rnorm(n, 0, .6)
	E = rp_pairs(n, 0.5)
	diag(E) = rnorm(n)
	Z = -0.4 + 0.6 * x[, , 1] + outer(a, b, '+') + E
	for (family in c('binary', 'normal')) {
		Y = if (family == 'binary') 1 * (Z > 0) else Z
		diag(Y) = NA
		dimnames(Y) = list(nm, nm)
		means = sapply(c('ame', 'lame'), function(kind) sapply(1:4, function(s) {
			fit = suppressMessages(suppressWarnings(
				if (kind == 'ame') ame(
					Y,
					Xdyad = x,
					family = family,
					R = 0,
					burn = 500,
					nscan = 2000,
					odens = 5,
					seed = 100 + s,
					verbose = FALSE,
					gof = FALSE
				)
				else lame(
					list(Y),
					Xdyad = list(x),
					family = family,
					R = 0,
					burn = 500,
					nscan = 2000,
					odens = 5,
					seed = 100 + s,
					verbose = FALSE,
					gof = FALSE,
					plot = FALSE
				)
			))
			mean(fit$VC[, 'rho'])
		}))
		z = (mean(means[, 'ame']) - mean(means[, 'lame'])) / sqrt(var(means[, 'ame']) / 4 + var(means[, 'lame']) / 4)
		expect_lt(abs(z), 3.5)
	}
})
