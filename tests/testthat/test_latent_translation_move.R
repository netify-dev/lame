# Poisson and ordinal fits of lame() and ame() in every mode and with explicit cutpoints
skip_on_cran()

ltmt_panel = function(mode, family, nt = 3L) {
	set.seed(5)
	nr = if (mode == 'bip') 7L else 8L; nc = if (mode == 'bip') 9L else 8L
	rn = sprintf('r%02d', 1:nr); cn = if (mode == 'bip') sprintf('c%02d', 1:nc) else rn
	Y = lapply(1:nt, function(t) {
		y = matrix(
			if (family == 'poisson') rpois(nr * nc, .4) else sample(1:3, nr * nc, TRUE),
			nr,
			nc,
			dimnames = list(rn, cn)
		)
		if (family == 'poisson') { y[1:2, ] = 0; y[, 1:2] = 0 } else { y[1:2, ] = 1; y[, 1:2] = 1 }
		if (mode == 'sym') y[lower.tri(y)] = t(y)[lower.tri(y)]
		if (mode != 'bip') diag(y) = NA
		y
	})
	X = lapply(
		1:nt,
		function(t) { x = matrix(
			rnorm(nr * nc),
			nr,
			nc,
			dimnames = list(rn, cn)
		); if (mode == 'sym') x[lower.tri(x)] = t(x)[lower.tri(x)]; array(
			x,
			c(nr, nc, 1),
			dimnames = list(rn, cn, 'x')
		) }
	)
	list(Y = Y, X = X)
}
ltmt_run = function(p, mode, family, ...) suppressMessages(suppressWarnings(lame(
	p$Y,
	Xdyad = p$X,
	mode = if (mode == 'bip') 'bipartite' else 'unipartite',
	symmetric = mode == 'sym',
	family = family,
	R = 0L,
	R_row = if (mode == 'bip') 0L else NULL,
	R_col = if (mode == 'bip') 0L else NULL,
	burn = 10,
	nscan = 30,
	odens = 5,
	seed = 3,
	verbose = FALSE,
	plot = FALSE,
	gof = FALSE,
	...
)))
# a fit runs and its draws are finite
ltmt_check = function(mode, family, dyn) {
	p = ltmt_panel(mode, family)
	on = ltmt_run(p, mode, family, dynamic_ab = dyn)
	expect_true(all(is.finite(on$BETA)) && all(is.finite(on$VC)))
}

test_that('lame() runs a directed Poisson fit and a bipartite ordinal fit with moving effects', {
	skip_on_cran()
	ltmt_check('dir', 'poisson', FALSE)
	ltmt_check('bip', 'ordinal', TRUE)
})

test_that('lame() runs Poisson and ordinal fits in every mode and effect type', {
	skip_on_cran()
	for (family in c('poisson', 'ordinal')) for (mode in c('dir', 'sym', 'bip')) for (dyn in c(FALSE, TRUE)) ltmt_check(mode, family, dyn)
	p = ltmt_panel('dir', 'ordinal')
	# explicit cutpoints
	ex = ltmt_run(p, 'dir', 'ordinal', ordinal_cutpoints = 'explicit')
	expect_true(all(is.finite(ex$BETA)))
	# static positions
	for (mode in c('dir', 'sym', 'bip')) {
		p = ltmt_panel(mode, 'poisson')
		pos = suppressMessages(suppressWarnings(lame(
			p$Y,
			Xdyad = p$X,
			mode = if (mode == 'bip') 'bipartite' else 'unipartite',
			symmetric = mode == 'sym',
			family = 'poisson',
			R = if (mode == 'bip') 0L else 1L,
			R_row = if (mode == 'bip') 1L else NULL,
			R_col = if (mode == 'bip') 1L else NULL,
			burn = 20,
			nscan = 30,
			odens = 5,
			seed = 3,
			verbose = FALSE,
			plot = FALSE,
			gof = FALSE
		)))
		expect_true(all(is.finite(pos$BETA)) && all(is.finite(pos$VC)))
	}
	db = ltmt_run(ltmt_panel('dir', 'poisson'), 'dir', 'poisson', dynamic_beta = TRUE)
	expect_true(all(is.finite(db$BETA)))
})

# unipartite ame() fits (Poisson and ordinal)
ltmu_panel = function(family, sym, n = 8L) {
	set.seed(5)
	rn = sprintf('r%02d', 1:n)
	y = matrix(if (family == 'poisson') rpois(n * n, .4) else sample(1:3, n * n, TRUE), n, n, dimnames = list(rn, rn))
	if (family == 'poisson') { y[1:2, ] = 0; y[, 1:2] = 0 } else { y[1:2, ] = 1; y[, 1:2] = 1 }
	if (sym) y[lower.tri(y)] = t(y)[lower.tri(y)]
	diag(y) = NA
	x = matrix(rnorm(n * n), n, n, dimnames = list(rn, rn))
	if (sym) x[lower.tri(x)] = t(x)[lower.tri(x)]
	list(Y = y, X = x)
}
ltmu_run = function(p, family, sym, R = 0L, burn = 10) suppressMessages(suppressWarnings(ame(
	p$Y,
	Xdyad = p$X,
	family = family,
	symmetric = sym,
	R = R,
	burn = burn,
	nscan = 40,
	odens = 5,
	seed = 3,
	verbose = FALSE,
	plot = FALSE,
	gof = FALSE
)))

test_that('unipartite ame() runs Poisson and ordinal fits, directed and symmetric', {
	for (family in c('poisson', 'ordinal')) for (sym in c(FALSE, TRUE)) {
		p = ltmu_panel(family, sym)
		on = ltmu_run(p, family, sym)
		expect_true(all(is.finite(on$BETA)) && all(is.finite(on$VC)))
	}
})

test_that('unipartite ame() runs Poisson fits with static positions', {
	for (sym in c(FALSE, TRUE)) {
		p = ltmu_panel('poisson', sym)
		pos = ltmu_run(p, 'poisson', sym, R = 1L, burn = 20)
		expect_true(all(is.finite(pos$BETA)) && all(is.finite(pos$VC)))
	}
})
