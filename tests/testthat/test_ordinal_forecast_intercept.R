skip_on_cran()

ofi_panel = function(seed = 5, n = 12, tt = 3) {
	set.seed(seed); nm = paste0('a', 1:n)
	Y = lapply(1:tt, function(t) {
		z = matrix(rnorm(n * n), n) + outer(rnorm(n), rnorm(n), '+')
		y = matrix(findInterval(z, c(-0.5, 0.5)), n, dimnames = list(nm, nm)); diag(y) = NA; y
	})
	names(Y) = paste0('p', 1:tt); Y
}

test_that('a data-induced ordinal forecast is on the response scale', {
	Y = ofi_panel()
	fit = lame(Y, family = 'ordinal', R = 1, nscan = 400, burn = 100, odens = 10, verbose = FALSE)
	p0 = predict(fit)[[3]]; p1 = predict(fit, h = 1)[[1]]
	# expected categories: inside the levels, and a static fit repeats the last fitted period
	expect_true(all(p1[!is.na(p1)] >= 0 & p1[!is.na(p1)] <= 2))
	expect_gt(cor(c(p1), c(p0), use = 'complete.obs'), 0.95)
	expect_lt(max(abs(p1 - p0), na.rm = TRUE), 0.5)
	# the link scale is still the linear predictor
	expect_lt(min(predict(fit, h = 1, type = 'link')[[1]], na.rm = TRUE), 0)
	ci = predict(fit, h = 1, interval = 'credible')[[1]]
	expect_true(all(ci$lower <= ci$upper + 1e-12, na.rm = TRUE))
	expect_true(all(ci$lower >= 0 & ci$upper <= 2, na.rm = TRUE))
})

test_that('an explicit-cutpoint ordinal fit has an intercept by default', {
	Y = ofi_panel(7, tt = 1)[[1]]
	f = ame(Y, family = 'ordinal', ordinal_cutpoints = 'explicit', R = 0, nscan = 200, burn = 50, odens = 5, verbose = FALSE)
	expect_true('intercept' %in% colnames(f$BETA))
	f0 = ame(Y, family = 'ordinal', ordinal_cutpoints = 'explicit', intercept = FALSE, R = 0, nscan = 200, burn = 50, odens = 5, verbose = FALSE)
	expect_false('intercept' %in% colnames(f0$BETA))
	g = lame(ofi_panel(7, tt = 2), family = 'ordinal', ordinal_cutpoints = 'explicit', R = 0, nscan = 200, burn = 50, odens = 5, verbose = FALSE)
	expect_true('intercept' %in% colnames(g$BETA))
	# data-induced cutpoints still have none
	d = ame(Y, family = 'ordinal', R = 0, nscan = 200, burn = 50, odens = 5, verbose = FALSE)
	expect_false('intercept' %in% colnames(d$BETA))
})

test_that('plot() of a refit draws its goodness of fit by default', {
	data(YX_nrm)
	fit = ame_als(YX_nrm$Y, Xdyad = YX_nrm$X[, , -1, drop = FALSE], R = 1, verbose = FALSE)
	set.seed(1); r = ame_als_refit(fit, Y_new = YX_nrm$Y + rnorm(length(YX_nrm$Y), 0, 0.3))
	grDevices::pdf(NULL); on.exit(grDevices::dev.off())
	expect_no_error(plot(r))
	expect_no_error(plot(ame_als_refit(fit)))
})

test_that('the intercept of an explicit-cutpoint ordinal fit moves under dynamic_beta = TRUE, and the cutpoints are summarised', {
	Y = ofi_panel(8, tt = 3)
	X = lapply(Y, function(y) { x = array(rnorm(length(y)), c(dim(y), 1), dimnames = c(dimnames(y), list('x1'))); x })
	f = lame(Y, Xdyad = X, family = 'ordinal', ordinal_cutpoints = 'explicit', dynamic_beta = TRUE, R = 0,
		nscan = 200, burn = 50, odens = 5, verbose = FALSE)
	expect_true('intercept' %in% dimnames(f$BETA)[[2]])
	s = summary(f)
	expect_identical(rownames(s$cutpoints), c('0|1', '1|2'))
	expect_equal(unname(s$cutpoints[1, 'Estimate']), 0)
	expect_equal(unname(s$cutpoints[2, 'Estimate']), mean(f$ALPHA[, 1]))
})

test_that('a two-mode refit on new data is the direct fit of that data whatever its orientation', {
	set.seed(21); n = 8; m = 14
	mk = function(s) {
		set.seed(s); x = array(rnorm(n * m), c(n, m, 1), dimnames = list(paste0('r', 1:n), paste0('c', 1:m), 'x1'))
		y = 0.5 * x[, , 1] + outer(rnorm(n), rnorm(m), '+') + 0.8 * outer(rnorm(n), rnorm(m)) + matrix(rnorm(n * m), n)
		dimnames(y) = dimnames(x)[1:2]; list(Y = y, X = x)
	}
	d0 = mk(1); d1 = mk(2)
	f = ame_als(d0$Y, Xdyad = d0$X, R = 2, mode = 'bipartite', verbose = FALSE)
	r = ame_als_refit(f, Y_new = d1$Y, X_new = d1$X)
	g = ame_als(d1$Y, Xdyad = d1$X, R = 2, mode = 'bipartite', verbose = FALSE)
	expect_equal(coef(r), coef(g), tolerance = 1e-8)
	expect_equal(r$YPM, g$YPM, tolerance = 1e-8)
})

test_that('new covariates of a fit that dropped an actor are refit with its network', {
	set.seed(22); n = 10; a = paste0('n', 1:n)
	x = array(rnorm(n * n), c(n, n, 1), dimnames = list(a, a, 'x1'))
	y = 0.6 * x[, , 1] + matrix(rnorm(n * n), n); dimnames(y) = list(a, a); diag(y) = NA
	y[5, ] = NA; y[, 5] = NA
	f = suppressMessages(ame_als(y, Xdyad = x, R = 0, verbose = FALSE))
	expect_identical(f$dropped_actors, 'n5')
	x2 = x; x2[, , 1] = rnorm(n * n)
	r = suppressMessages(ame_als_refit(f, X_new = x2))
	g = suppressMessages(ame_als(y, Xdyad = x2, R = 0, verbose = FALSE))
	expect_equal(coef(r), coef(g), tolerance = 1e-8)
})

test_that('dynamic_ab with dynamic_beta = TRUE or the intercept named on explicit ordinal cutpoints fits', {
	Y = ofi_panel(10, tt = 3)
	X = lapply(Y, function(y) array(rnorm(length(y)), c(dim(y), 1), dimnames = c(dimnames(y), list('x1'))))
	for (xd in list(X, NULL)) {
		f = lame(Y, Xdyad = xd, family = 'ordinal', ordinal_cutpoints = 'explicit', dynamic_ab = TRUE, dynamic_beta = TRUE,
			R = 0, nscan = 200, burn = 50, odens = 5, verbose = FALSE)
		expect_true('intercept' %in% dimnames(f$BETA)[[2]])
		expect_true(all(is.finite(f$BETA)))
	}
	g = lame(Y, Xdyad = X, family = 'ordinal', ordinal_cutpoints = 'explicit', dynamic_beta = 'intercept',
		R = 0, nscan = 200, burn = 50, odens = 5, verbose = FALSE)
	expect_true(isTRUE(g$beta_dynamic_mask[1]))
	expect_true(all(is.finite(g$BETA)))
})

test_that('a family taken from a named vector is the family it names', {
	set.seed(31); n = 12; a = paste0('n', 1:n)
	y = matrix(rbinom(n * n, 1, 0.4), n, dimnames = list(a, a)); diag(y) = NA
	fam = c(f = 'binary')
	f1 = ame(y, family = fam, R = 0, nscan = 200, burn = 50, odens = 5, seed = 2, verbose = FALSE)
	f2 = ame(y, family = 'binary', R = 0, nscan = 200, burn = 50, odens = 5, seed = 2, verbose = FALSE)
	expect_equal(coef(f1), coef(f2))
	g1 = ame_als(y, family = fam, R = 0, verbose = FALSE); g2 = ame_als(y, family = 'binary', R = 0, verbose = FALSE)
	expect_equal(coef(g1), coef(g2))
	yc = matrix(rpois(n * n, 2), n, dimnames = list(a, a)); diag(yc) = NA
	expect_equal(coef(ame_als(yc, family = c(x = 'poisson'), R = 0, verbose = FALSE)), coef(ame_als(yc, family = 'poisson', R = 0, verbose = FALSE)))
})

test_that('a node table whose numeric ids are the actor names written otherwise is matched by them', {
	set.seed(7); n = 16; rn = sprintf('%02d', 1:n); xr = setNames(rnorm(n), rn); a = rnorm(n, 0, .3)
	Y = 0.8 * outer(xr, rep(1, n)) + outer(a, a, '+') + matrix(rnorm(n * n), n); dimnames(Y) = list(rn, rn); diag(Y) = NA
	o = sample(n); tab = data.frame(id = as.integer(rn[o]), xr = xr[o])
	f0 = ame_als(Y, Xrow = matrix(xr, n, 1, dimnames = list(rn, 'xr')), verbose = FALSE)
	f1 = suppressMessages(ame_als(Y, Xrow = tab, verbose = FALSE))
	expect_equal(unname(coef(f1)), unname(coef(f0)), tolerance = 1e-8)
})
