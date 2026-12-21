skip_on_cran()

# a fast fit reports its coefficients in the order the sampler uses for the same call

fco_data = function(n_row, n_col, symmetric = FALSE, seed = 3) {
	set.seed(seed)
	rn = sprintf("r%02d", seq_len(n_row)); cn = if (n_row == n_col) rn else sprintf("c%02d", seq_len(n_col))
	one = function() {
		xd = matrix(rnorm(n_row * n_col), n_row, n_col)
		if (symmetric) xd = (xd + t(xd)) / 2
		xr = rnorm(n_row); xc = rnorm(n_col)
		y = 0.4 * xd + outer(0.5 * xr, if (symmetric) 0.5 * xr else 0.3 * xc, "+") + matrix(rnorm(n_row * n_col), n_row, n_col)
		if (symmetric) y = (y + t(y)) / 2
		if (n_row == n_col) diag(y) = NA
		dimnames(y) = list(rn, cn)
		list(Y = y, Xdyad = array(xd, c(n_row, n_col, 1), list(rn, cn, "xa")),
			Xrow = matrix(xr, n_row, 1, dimnames = list(rn, "xr")),
			Xcol = if (!symmetric) matrix(xc, n_col, 1, dimnames = list(cn, "xc")))
	}
	z = lapply(1:3, function(t) one())
	list(Y = lapply(z, `[[`, "Y"), Xdyad = lapply(z, `[[`, "Xdyad"), Xrow = lapply(z, `[[`, "Xrow"),
		Xcol = if (!symmetric) lapply(z, `[[`, "Xcol"))
}

fco_names = function(fit) {
	cf = stats::coef(fit)
	if (is.matrix(cf)) rownames(cf) else names(cf)
}

fco_check = function(d, mode, symmetric) {
	q = function(e) suppressWarnings(suppressMessages(e))
	s = list(Xdyad = d$Xdyad[[1]], Xrow = d$Xrow[[1]], Xcol = d$Xcol[[1]], R = 1, family = "normal", mode = mode,
		symmetric = symmetric, verbose = FALSE)
	l = list(Xdyad = d$Xdyad, Xrow = d$Xrow, Xcol = d$Xcol, R = 1, family = "normal", mode = mode,
		symmetric = symmetric, verbose = FALSE)
	mc = list(burn = 2, nscan = 10, odens = 5, plot = FALSE, gof = FALSE)
	samp_cross = q(do.call(ame, c(list(Y = d$Y[[1]]), s, mc)))
	samp_long = q(do.call(lame, c(list(Y = d$Y), l, mc)))
	ref = colnames(samp_cross$BETA)
	expect_identical(dimnames(samp_long$BETA)[[2L]] %||% colnames(samp_long$BETA), ref)
	fast = list(
		ame_als = q(do.call(ame_als, c(list(Y = d$Y[[1]]), s))),
		ame_fast = q(do.call(ame, c(list(Y = d$Y[[1]], method = "als"), s))),
		lame_fast = q(do.call(lame, c(list(Y = d$Y, method = "als"), l))),
		dynamic_ab = q(do.call(lame, c(list(Y = d$Y, method = "als", dynamic_ab = TRUE), l))),
		dynamic_uv = q(do.call(lame, c(list(Y = d$Y, method = "als", dynamic_uv = TRUE), l)))
	)
	for (route in names(fast)) {
		f = fast[[route]]
		info = paste(mode, symmetric, route)
		expect_identical(fco_names(f), ref, info = info)
		v = stats::vcov(f)
		if (!is.matrix(stats::coef(f))) {
			expect_identical(names(f$coefficients), ref, info = info)
			expect_identical(rownames(v), ref, info = info)
			expect_identical(rownames(stats::confint(f)), ref, info = info)
			expect_identical(as.character(tidy(f)$term), ref, info = info)
		} else {
			expect_identical(unique(sub("\\[.*$", "", rownames(v))), ref, info = info)
		}
	}
}

test_that("one-mode directed fast fits list coefficients as the sampler does", {
	fco_check(fco_data(10, 10), "unipartite", FALSE)
})

test_that("one-mode symmetric fast fits list coefficients as the sampler does", {
	fco_check(fco_data(10, 10, symmetric = TRUE), "unipartite", TRUE)
})

test_that("two-mode fast fits list coefficients as the sampler does", {
	fco_check(fco_data(8, 10), "bipartite", FALSE)
})
