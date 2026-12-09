# shared panels and fit of the position-path tests
dpmt_panel = function(mode, nt = 3L, binary = FALSE) {
	set.seed(5)
	nr = if (mode == 'bip') 7L else 8L; nc = if (mode == 'bip') 9L else 8L
	rn = sprintf('r%02d', 1:nr); cn = if (mode == 'bip') sprintf('c%02d', 1:nc) else rn
	Y = lapply(1:nt, function(t) {
		y = matrix(rpois(nr * nc, if (binary) .5 else .4), nr, nc, dimnames = list(rn, cn)); y[1:2, ] = 0; y[, 1:2] = 0
		if (binary) y[y > 0] = 1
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
dpmt_run = function(p, mode, prior = list(), family = 'poisson', rk = 1L, ...) suppressMessages(suppressWarnings(lame(
	p$Y,
	Xdyad = p$X,
	mode = if (mode == 'bip') 'bipartite' else 'unipartite',
	symmetric = mode == 'sym',
	family = family,
	dynamic_uv = TRUE,
	R = if (mode == 'bip') 0L else rk,
	R_row = if (mode == 'bip') rk else NULL,
	R_col = if (mode == 'bip') rk else NULL,
	burn = 10,
	nscan = 30,
	odens = 5,
	seed = 3,
	verbose = FALSE,
	plot = FALSE,
	gof = FALSE,
	prior = modifyList(list(als_start = FALSE), prior),
	...
)))
