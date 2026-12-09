# symmetric fit with a nodal covariate keeps its dynamic additive effects at their scale

stn_sym = function(m) { m[lower.tri(m)] = t(m)[lower.tri(m)]; m }

# small symmetric binary panel with a nodal covariate, a dyadic covariate and dynamic effects
stn_panel = function(n = 30L, Tn = 4L, seed = 1L) {
	set.seed(500 + seed)
	rn = sprintf('a%02d', seq_len(n))
	lev = rnorm(n, 0, .7)
	dev = matrix(0, n, Tn)
	dev[, 1] = rnorm(n, 0, .4)
	for (t in 2:Tn) dev[, t] = .7 * dev[, t - 1] + rnorm(n, 0, .4 * sqrt(1 - .49))
	xs = rnorm(n)
	zz = lapply(seq_len(Tn), function(t) {
		xr = sqrt(.5) * xs + sqrt(.5) * rnorm(n)
		xd = stn_sym(matrix(rnorm(n * n), n, n))
		at = lev + dev[, t]
		list(
			xr = xr,
			xd = xd,
			z = .6 * xd + .35 * outer(xr, xr, '+') + outer(at, at, '+') + stn_sym(matrix(rnorm(n * n), n, n))
		)
	})
	b0 = -unname(quantile(unlist(lapply(zz, function(o) o$z[upper.tri(o$z)])), .92))
	Y = X = Xr = vector('list', Tn)
	for (t in seq_len(Tn)) {
		zt = zz[[t]]$z + b0
		y = stn_sym(1 * (zt > 0))
		diag(y) = NA
		dimnames(y) = list(rn, rn)
		Y[[t]] = y
		X[[t]] = array(zz[[t]]$xd, c(n, n, 1), dimnames = list(rn, rn, 'xd'))
		Xr[[t]] = matrix(zz[[t]]$xr, n, 1, dimnames = list(rn, 'xn'))
	}
	names(Y) = names(X) = names(Xr) = paste0('p', seq_len(Tn))
	list(Y = Y, Xdyad = X, Xrow = Xr)
}
stn_fit = function(d, fam, prior = list(), burn = 10L, nscan = 40L, R = 0L, ...) {
	suppressWarnings(suppressMessages(lame(
		d$Y,
		Xdyad = d$Xdyad,
		Xrow = d$Xrow,
		symmetric = TRUE,
		family = fam,
		R = R,
		burn = burn,
		nscan = nscan,
		odens = 1L,
		seed = 3,
		verbose = FALSE,
		gof = FALSE,
		plot = FALSE,
		prior = prior,
		...
	)))
}

test_that('dynamic additive effects of a symmetric binary or ordinal fit with a nodal covariate stay at their scale', {
	skip_on_cran()
	d = stn_panel(n = 30L, Tn = 4L, seed = 1L)
	# innovation sd of the paths in the data is 0.28
	on = stn_fit(d, 'binary', burn = 300L, nscan = 1700L, dynamic_ab = TRUE)
	expect_lt(mean(tail(on$sigma_ab, 100)), 1)
	# every period of the draws x coefficients x periods array
	expect_lt(max(abs(on$BETA[, 'xn_node', ])), 2)
	# the same without an intercept
	on0 = stn_fit(d, 'binary', burn = 300L, nscan = 1700L, dynamic_ab = TRUE, intercept = FALSE)
	expect_lt(mean(tail(on0$sigma_ab, 100)), 1)
	expect_lt(max(abs(on0$BETA[, 'xn_node'])), 2)
	# the same for the ordinal family
	set.seed(2)
	o = d
	o$Y = lapply(
		d$Y,
		function(y) { v = y[upper.tri(y)] + rnorm(sum(upper.tri(y)), 0, .3); cu = quantile(v, c(.8, .9, .96)); m = matrix(NA_real_, nrow(y), ncol(y)); m[upper.tri(m)] = findInterval(v, cu); m[lower.tri(m)] = t(m)[lower.tri(m)]; dimnames(m) = dimnames(y); m }
	)
	on = stn_fit(o, 'ordinal', burn = 300L, nscan = 1200L, dynamic_ab = TRUE)
	expect_lt(mean(tail(on$sigma_ab, 100)), 1.5)
})
