# panels for the state table of lame(): small networks drawn from the model of each family

# one panel: a list of `n_time` networks named by period, with covariate lists of the same periods
lm_data = function(family = "normal", n = 12L, n_time = 3L, mode = "unipartite", symmetric = FALSE,
	n_col = 10L, seed = 11L, r = 1L, xdyad = TRUE, xrow = FALSE, xcol = FALSE, dimnames = TRUE) {
	set.seed(seed)
	bip = identical(mode, "bipartite")
	nr = n; nc = if (bip) n_col else n
	rn = sprintf("a%02d", seq_len(nr)); cn = if (bip) sprintf("b%02d", seq_len(nc)) else rn
	pn = paste0("t", seq_len(n_time))
	a = rnorm(nr, 0, 0.5); b = rnorm(nc, 0, 0.5)
	if (symmetric) b = a
	u = matrix(rnorm(nr * r), nr, r); v = if (symmetric) u else matrix(rnorm(nc * r), nc, r)
	Y = list(); Xd = list(); Xr = list(); Xc = list()
	for (t in seq_len(n_time)) {
		x = matrix(rnorm(nr * nc), nr, nc)
		if (symmetric) x = (x + t(x)) / sqrt(2)
		xr = matrix(rnorm(nr), nr, 1, dimnames = list(rn, "r1"))
		xc = matrix(rnorm(nc), nc, 1, dimnames = list(cn, "c1"))
		if (symmetric) xc = xr
		e = matrix(rnorm(nr * nc), nr, nc)
		if (symmetric) e = (e + t(e)) / sqrt(2)
		z = 0.5 * x + outer(a, b, "+") + 0.7 * tcrossprod(u, v) + e
		if (xrow) z = z + 0.4 * as.vector(xr)
		if (xcol) z = z + 0.4 * matrix(as.vector(xc), nr, nc, byrow = TRUE)
		y = switch(family,
			normal = z,
			binary = 1 * (z > 0),
			ordinal = matrix(as.integer(cut(z, c(-Inf, -1, 0, 1, Inf))), nr, nc),
			poisson = matrix(rpois(nr * nc, exp(pmin(z, 3) / 2)), nr, nc))
		if (symmetric) y[lower.tri(y)] = t(y)[lower.tri(y)]
		if (!bip) diag(y) = NA
		if (dimnames) dimnames(y) = list(rn, cn)
		Y[[pn[t]]] = y
		Xd[[pn[t]]] = array(x, c(nr, nc, 1), dimnames = if (dimnames) list(rn, cn, "x1") else list(NULL, NULL, "x1"))
		Xr[[pn[t]]] = if (dimnames) xr else unname(xr)
		Xc[[pn[t]]] = if (dimnames) xc else unname(xc)
		if (!dimnames) { colnames(Xr[[pn[t]]]) = "r1"; colnames(Xc[[pn[t]]]) = "c1" }
	}
	list(Y = Y, Xdyad = if (xdyad) Xd, Xrow = if (xrow) Xr, Xcol = if (xcol) Xc, family = family,
		mode = mode, symmetric = symmetric)
}

# a list of networks as a [row, col, period] array (and the covariates as arrays where accepted)
lm_as_array = function(L) {
	if (is.null(L)) return(NULL)
	d = dim(L[[1]])
	if (length(d) == 2L) {
		out = array(unlist(L), c(d, length(L)), dimnames = c(dimnames(L[[1]]), list(names(L))))
	} else {
		out = array(unlist(L), c(d, length(L)), dimnames = c(dimnames(L[[1]]), list(names(L))))
	}
	out
}

# the fit of a state: short chains, the data of `d`, arguments of the state in `...`
lm_fit = function(d, ..., burn = 20L, nscan = 100L, odens = 5L, chains = 1L) {
	args = list(Y = d$Y, Xdyad = d$Xdyad, Xrow = d$Xrow, Xcol = d$Xcol, family = d$family,
		mode = d$mode, symmetric = d$symmetric, burn = burn, nscan = nscan, odens = odens,
		chains = chains, verbose = FALSE, plot = FALSE)
	extra = list(...)
	args[names(extra)] = extra
	args = args[!vapply(args, is.null, logical(1))]
	do.call(lame::lame, args)
}
