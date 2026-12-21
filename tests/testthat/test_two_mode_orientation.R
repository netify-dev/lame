# a two-mode fast fit does not depend on which mode the data put in the rows: the fit of t(Y), with the
# dyadic covariates transposed and Xrow and Xcol exchanged, is the transpose of the fit of Y
# (R/ame_als_orientation.R)

tmo_data = function(nr, nc, family, panel, seed) {
	set.seed(seed)
	rn = sprintf("r%02d", seq_len(nr)); cn = sprintf("c%02d", seq_len(nc))
	one = function() {
		xd = array(rnorm(nr * nc), c(nr, nc, 1), dimnames = list(rn, cn, "xa"))
		xr = matrix(rnorm(nr), nr, 1, dimnames = list(rn, "xr"))
		xc = matrix(2 * rnorm(nc), nc, 1, dimnames = list(cn, "xc"))
		eta = 0.3 + 0.6 * xd[, , 1] + 0.5 * xr[, 1] + rep(0.3 * xc[, 1], each = nr) +
			rnorm(nr, 0, 0.6) + rep(rnorm(nc, 0, 0.3), each = nr) + 0.8 * outer(rnorm(nr), rnorm(nc))
		y = switch(family,
			normal = eta + rnorm(nr * nc),
			binary = 1 * (eta + rnorm(nr * nc) > 0.3),
			poisson = matrix(rpois(nr * nc, exp(0.4 * eta)), nr, nc))
		y = matrix(as.numeric(y), nr, nc, dimnames = list(rn, cn))
		y[sample(nr * nc, 3)] = NA
		list(Y = y, Xdyad = xd, Xrow = xr, Xcol = xc)
	}
	if (!panel) return(one())
	z = stats::setNames(lapply(1:3, function(t) one()), paste0("t", 1:3))
	list(Y = lapply(z, `[[`, "Y"), Xdyad = lapply(z, `[[`, "Xdyad"), Xrow = lapply(z, `[[`, "Xrow"), Xcol = lapply(z, `[[`, "Xcol"))
}

# the data transposed: the network and the dyadic covariates transposed, the node covariates exchanged
tmo_t = function(d) {
	ev = function(x, f) if (is.list(x)) lapply(x, f) else f(x)
	list(Y = ev(d$Y, t), Xdyad = ev(d$Xdyad, function(x) aperm(x, c(2, 1, 3))), Xrow = d$Xcol, Xcol = d$Xrow)
}

# the fit of the transposed data read back in the first orientation: cells transposed, the row and
# column coefficients and variances exchanged
tmo_cf = function(x) {
	n = names(x); n = sub("^xc_row", "xc_col", sub("^xr_col", "xr_row", n)); names(x) = n
	x
}
tmo_cells = function(x) if (is.list(x)) lapply(x, t) else t(x)
tmo_gap = function(a, b) {
	a = unlist(a); b = unlist(b)
	if (length(a) != length(b)) return(Inf)
	d = abs(a - b) / (1 + abs(a))
	if (any(xor(is.na(a), is.na(b)))) return(Inf)
	max(c(0, d), na.rm = TRUE)
}

tmo_fit = function(route, d, family, R) {
	q = function(e) suppressWarnings(suppressMessages(e))
	b = c(d, list(family = family, mode = "bipartite", R = R, verbose = FALSE))
	q(switch(route,
		ame_als = do.call(ame_als, b),
		lame_als = do.call(lame_als, b),
		ame_fast = do.call(ame, c(b, method = "als")),
		dynamic_ab = do.call(lame, c(b, method = "als", dynamic_ab = TRUE)),
		dynamic_uv = do.call(lame, c(b, method = "als", dynamic_uv = TRUE)),
		rank_pair = { b$R = NULL; do.call(lame, c(b, method = "als", dynamic_uv = TRUE, R_row = R + 1L, R_col = R)) }))
}

tmo_check = function(route, nr, nc, family, R, seed) {
	panel = !route %in% c("ame_als", "ame_fast")
	d = tmo_data(nr, nc, family, panel, seed)
	f = tmo_fit(route, d, family, R)
	g = tmo_fit(route, tmo_t(d), family, R)
	# exactly one of the two is transposed, unless the data are tied in the rule
	expect_true(xor(is.null(f$orientation), is.null(g$orientation)), info = paste(route, nr, nc, family, R))
	cf = coef(f); cg = coef(g)
	if (is.matrix(cf)) {
		rownames(cg) = names(tmo_cf(stats::setNames(seq_len(nrow(cg)), rownames(cg))))
		expect_identical(rownames(cf), c("intercept", "xa_dyad", "xr_row", "xc_col"))
		expect_lt(tmo_gap(cf, cg[rownames(cf), ]), 1e-8)
	} else {
		expect_identical(names(cf), c("intercept", "xa_dyad", "xr_row", "xc_col"))
		expect_lt(tmo_gap(cf, tmo_cf(cg)[names(cf)]), 1e-8)
	}
	vf = vcov(f); vg = vcov(g)
	dimnames(vg) = lapply(dimnames(vg), function(n) names(tmo_cf(stats::setNames(n, n))))
	expect_lt(tmo_gap(vf, vg[rownames(vf), colnames(vf)]), 1e-8)
	expect_lt(tmo_gap(f$VC[c("va", "vb", "ve")], g$VC[c("vb", "va", "ve")]), 1e-8)
	expect_lt(tmo_gap(fitted(f), tmo_cells(fitted(g))), 1e-8)
	expect_lt(tmo_gap(predict(f, type = "link"), tmo_cells(predict(g, type = "link"))), 1e-8)
	expect_lt(tmo_gap(f$APM %||% f$a, g$BPM %||% g$b), 1e-8)
	expect_lt(tmo_gap(simulate(f, nsim = 1, seed = 2)$Y, lapply(simulate(g, nsim = 1, seed = 2)$Y, tmo_cells)), 1e-8)
	invisible(list(f = f, g = g))
}

test_that("the canonical orientation holds the mode with fewer actors at unit scale", {
	skip_on_cran()
	d = tmo_data(9, 6, "normal", FALSE, 1)
	f = suppressMessages(ame_als(d$Y, Xdyad = d$Xdyad, Xrow = d$Xrow, Xcol = d$Xcol, mode = "bipartite", R = 1, verbose = FALSE))
	expect_null(f$orientation)
	g = suppressMessages(ame_als(t(d$Y), mode = "bipartite", R = 1, verbose = FALSE))
	expect_true(isTRUE(g$orientation$transposed))
	expect_identical(dim(fitted(g)), c(6L, 9L))
	expect_identical(rownames(g$U), colnames(d$Y))
})

test_that("ame_als and ame(method = 'als') on t(Y) are the transpose of the fit of Y", {
	skip_on_cran()
	tmo_check("ame_als", 7, 10, "normal", 2, 10)
	tmo_check("ame_als", 10, 7, "binary", 1, 20)
	tmo_check("ame_als", 8, 8, "poisson", 1, 3)
	tmo_check("ame_fast", 10, 7, "normal", 2, 4)
})

test_that("lame_als and the moving fast routes on t(Y) are the transpose of the fit of Y", {
	skip_on_cran()
	tmo_check("lame_als", 9, 7, "binary", 2, 6)
	tmo_check("dynamic_ab", 7, 9, "poisson", 1, 8)
	tmo_check("dynamic_uv", 9, 7, "normal", 1, 9)
	tmo_check("rank_pair", 9, 7, "normal", 1, 11)
})

test_that("refits and bootstraps of a transposed fit are the transpose of those of the canonical fit", {
	skip_on_cran()
	d = tmo_data(9, 7, "normal", FALSE, 12)
	q = function(e) suppressWarnings(suppressMessages(e))
	f = q(ame_als(d$Y, Xdyad = d$Xdyad, Xrow = d$Xrow, Xcol = d$Xcol, mode = "bipartite", R = 1, verbose = FALSE, bootstrap = 40))
	e = tmo_t(d)
	g = q(ame_als(e$Y, Xdyad = e$Xdyad, Xrow = e$Xrow, Xcol = e$Xcol, mode = "bipartite", R = 1, verbose = FALSE, bootstrap = 40))
	expect_null(f$orientation)
	expect_true(isTRUE(g$orientation$transposed))
	expect_lt(tmo_gap(confint(f), tmo_cf(confint(g)[c(1, 2, 4, 3), ])), 1e-8)
	expect_lt(tmo_gap(confint(f, which = "a"), confint(g, which = "b")), 1e-8)
	rf = q(ame_als_refit(f)); rg = q(ame_als_refit(g))
	expect_lt(tmo_gap(fitted(rf), t(fitted(rg))), 1e-8)
	expect_lt(tmo_gap(coef(rf), tmo_cf(coef(rg))[names(coef(rf))]), 1e-8)
	sf = als_start_vals(f); sg = als_start_vals(g)
	expect_lt(tmo_gap(sf$a, sg$b), 1e-8)
	expect_lt(tmo_gap(sf$U, sg$V), 1e-8)
})
