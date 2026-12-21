# an actor that is not in a period is the same actor whether the period leaves it out or carries it as
# a row and column of NA; a node table may carry the actors' numbers in its first column; and the
# reports of a fit leave out what its model does not have, on every route

aa_panel = function(n = 9, Tt = 4, seed = 21) {
	set.seed(seed); a = paste0("c", 1:n); pd = paste0("y", 1:Tt)
	X = lapply(1:Tt, function(t) array(rnorm(n * n), c(n, n, 1), dimnames = list(a, a, "d")))
	Y = lapply(1:Tt, function(t) {
		y = 0.4 + X[[t]][, , 1] + matrix(rnorm(n * n), n, n)
		diag(y) = NA; dimnames(y) = list(a, a); y
	})
	names(Y) = names(X) = pd
	list(a = a, Y = Y, X = X)
}

test_that("a fast fit reads an actor carried as NA through a period as one left out of it", {
	d = aa_panel()
	# c3 is not in the second period: left out of it, or a row and a column of NA
	out = d$Y; out[[2]] = out[[2]][-3, -3]
	pad = d$Y; pad[[2]][3, ] = NA; pad[[2]][, 3] = NA
	xo = d$X; xo[[2]] = xo[[2]][-3, -3, , drop = FALSE]
	for (dyn in c(TRUE, FALSE)) {
		fo = lame(out, Xdyad = xo, R = 0, method = "als", dynamic_ab = dyn, verbose = FALSE)
		fp = lame(pad, Xdyad = d$X, R = 0, method = "als", dynamic_ab = dyn, verbose = FALSE)
		expect_equal(coef(fp), coef(fo), tolerance = 1e-10)
		expect_identical(fp$actor_presence, fo$actor_presence)
		expect_false(fp$actor_presence["c3", "y2"])
		expect_equal(sum(!fp$actor_presence), 1)
		expect_equal(fp$APM, fo$APM, tolerance = 1e-10)
		if (dyn) {
			expect_equal(fp$a_dynamic, fo$a_dynamic, tolerance = 1e-10)
			# the time average is over the periods the actor is in
			expect_equal(unname(fo$APM["c3"]), mean(fo$a_dynamic["c3", c(1, 3, 4)]), tolerance = 1e-10)
			expect_equal(unname(fo$APM["c1"]), mean(fo$a_dynamic["c1", ]), tolerance = 1e-10)
		}
	}
	# the fitted values of each period stay on the actors that period lists, an unobserved one included
	lst = out; lst[[3]]["c5", ] = NA; lst[[3]][, "c5"] = NA
	fl = lame(lst, Xdyad = xo, R = 0, method = "als", dynamic_ab = TRUE, verbose = FALSE)
	fv = fitted(fl)
	expect_identical(lapply(fv, rownames), lapply(lst, rownames))
	expect_false(fl$actor_presence["c5", "y3"])
	# a two-mode panel: a row actor and a column actor carried as NA
	yb = lapply(d$Y, function(y) { y = y[1:5, 6:9]; y })
	ob = yb; ob[[2]] = ob[[2]][-2, -4]
	pb = yb; pb[[2]][2, ] = NA; pb[[2]][, 4] = NA
	go = lame(ob, R = 0, method = "als", mode = "bipartite", dynamic_ab = TRUE, verbose = FALSE)
	gp = lame(pb, R = 0, method = "als", mode = "bipartite", dynamic_ab = TRUE, verbose = FALSE)
	expect_identical(gp$row_presence, go$row_presence)
	expect_identical(gp$col_presence, go$col_presence)
	expect_equal(gp$APM, go$APM, tolerance = 1e-10)
	expect_equal(gp$BPM, go$BPM, tolerance = 1e-10)
})

test_that("forecast_pit() scores the remaining actors when one has left and the covariates leave it out", {
	d = aa_panel()
	f = lame(d$Y[1:3], Xdyad = d$X[1:3], R = 0, nscan = 120, burn = 40, odens = 2, verbose = FALSE, plot = FALSE, seed = 1,
		chains = 1, gof = FALSE)
	yf = d$Y[[4]][-3, -3]; xf = d$X[[4]][-3, -3, , drop = FALSE]
	xna = d$X[[4]]; xna[3, , ] = NA; xna[, 3, ] = NA
	pit = function(x) { set.seed(1); forecast_pit(f, y_future = list(y4 = yf), newdata = list(x))$pit }
	p_out = pit(xf)
	expect_length(p_out, 56)
	expect_identical(p_out, pit(xna))
	expect_identical(p_out, pit(d$X[[4]]))
	# one array for every horizon, and a matrix of one covariate
	expect_identical({ set.seed(1); forecast_pit(f, y_future = list(y4 = yf), newdata = xf)$pit }, p_out)
	expect_identical({ set.seed(1); forecast_pit(f, y_future = list(y4 = yf), newdata = xf[, , 1])$pit }, p_out)
	# an actor that is scored needs its covariates
	expect_error(forecast_pit(f, y_future = list(y4 = d$Y[[4]]), newdata = list(xf)), class = "lame_newdata_actors")
	# a forecast needs every fitted actor, and says how one that has left is written
	expect_error(predict(f, h = 1, newdata = list(xf)), "row and a column of", class = "lame_newdata_actors")
	p = predict(f, h = 1, newdata = list(xna), seed = 1)
	expect_true(all(is.na(p[[1]]["c3", ])) && all(is.finite(p[[1]]["c1", -c(1, 3)])))
	# set.seed() repeats the values of a fit whose effects move
	g = lame(d$Y[1:3], R = 0, dynamic_ab = TRUE, nscan = 120, burn = 40, odens = 2, verbose = FALSE, plot = FALSE, seed = 1,
		chains = 1, gof = FALSE)
	expect_identical({ set.seed(5); forecast_pit(g, list(d$Y[[4]]))$pit }, { set.seed(5); forecast_pit(g, list(d$Y[[4]]))$pit })
})

aa_codes = function(seed = 3) {
	set.seed(seed); ids = c(2, 20, 200, 210, 220, 225, 230, 235, 255, 290); n = length(ids); a = as.character(ids)
	xr = setNames(rnorm(n), a)
	Y = outer(xr, rep(1, n)) * 0.8 + matrix(rnorm(n * n), n, n); diag(Y) = NA; dimnames(Y) = list(a, a)
	o = sample(n)
	list(ids = ids, a = a, xr = xr, Y = Y, o = o, tab = data.frame(ccode = ids[o], xr = unname(xr)[o]))
}

test_that("a node table with the actors' numbers in its first column is read by them", {
	d = aa_codes()
	arg = list(R = 0, nscan = 80, burn = 20, odens = 2, verbose = FALSE, plot = FALSE, seed = 1, chains = 1, gof = FALSE)
	fit = function(Xrow, ..., Y = d$Y) do.call(ame, c(list(Y, Xrow = Xrow, ...), arg))
	ref = fit(cbind(xr = d$xr))
	expect_message(f <- fit(d$tab), class = "lame_covariate_ids")
	expect_identical(f$BETA, ref$BETA)
	expect_identical(colnames(f$BETA), c("intercept", "xr_row"))
	quiet = function(expr) suppressMessages(expr)
	# whole numbers stored as integers, a table that holds more actors, and rows named as the column says
	tab_int = d$tab; tab_int$ccode = as.integer(tab_int$ccode)
	expect_identical(quiet(fit(tab_int))$BETA, ref$BETA)
	expect_identical(quiet(fit(rbind(d$tab, data.frame(ccode = 300, xr = 9))))$BETA, ref$BETA)
	expect_identical(quiet(fit(data.frame(ccode = d$ids[d$o], xr = d$xr[d$o])))$BETA, ref$BETA)
	# the fast route, and a simulation at new covariates
	fast = function(Xrow) coef(ame(d$Y, Xrow = Xrow, R = 0, method = "als", verbose = FALSE))
	expect_equal(quiet(fast(d$tab)), fast(cbind(xr = d$xr)), tolerance = 1e-12)
	new_tab = d$tab; new_tab$xr = new_tab$xr + 1
	s1 = quiet(simulate(ref, nsim = 2, seed = 4, newdata = list(Xrow = new_tab)))
	s2 = simulate(ref, nsim = 2, seed = 4, newdata = list(Xrow = cbind(xr = d$xr + 1)))
	expect_identical(s1$Y, s2$Y)
	# a panel: one table for every period, and one table per period in its own order
	YL = lapply(1:3, function(t) { y = d$Y + matrix(rnorm(100, sd = 0.3), 10, 10); y }); names(YL) = paste0("p", 1:3)
	pfit = function(Xrow, Y = YL) do.call(lame, c(list(Y, Xrow = Xrow), arg))
	pref = pfit(lapply(YL, function(y) cbind(xr = d$xr)))
	expect_identical(quiet(pfit(d$tab))$BETA, pref$BETA)
	tabs = lapply(YL, function(y) { o = sample(10); data.frame(ccode = d$ids[o], xr = unname(d$xr)[o]) })
	expect_message(pt <- pfit(tabs), class = "lame_covariate_ids")
	expect_identical(pt$BETA, pref$BETA)
	# actors that change: the one table holds them all
	YC = YL; YC[[2]] = YC[[2]][-3, -3]
	expect_identical(quiet(pfit(d$tab, YC))$BETA, quiet(pfit(cbind(xr = d$xr), YC))$BETA)
	# two-mode: numbers for the rows, a text column for the columns
	b = paste0("g", 1:6); xc = setNames(rnorm(6), b)
	YB = d$Y[, 1:6] + outer(rep(1, 10), xc); colnames(YB) = b
	bref = fit(cbind(xr = d$xr), Xcol = cbind(xc = xc), mode = "bipartite", Y = YB)
	bt = quiet(fit(d$tab, Xcol = data.frame(g = rev(b), xc = rev(unname(xc))), mode = "bipartite", Y = YB))
	expect_identical(bt$BETA, bref$BETA)
	# numbers that are not the actors' names, or not in the first column, are a covariate like any other
	other = d$tab; other$ccode = other$ccode + 1
	expect_no_message(fo <- fit(other), class = "lame_covariate_ids")
	expect_identical(colnames(fo$BETA), c("intercept", "ccode_row", "xr_row"))
	expect_no_message(f2 <- fit(d$tab[, 2:1]), class = "lame_covariate_ids")
	expect_identical(colnames(f2$BETA), c("intercept", "xr_row", "ccode_row"))
	# a text column that repeats the row names is the names once
	both = data.frame(id = d$a[d$o], xr = d$xr[d$o])
	expect_identical(rownames(both), both$id)
	expect_identical(fit(both)$BETA, ref$BETA)
	other_names = both; rownames(other_names) = letters[1:10]
	expect_error(fit(other_names), class = "lame_covariate_type")
})

test_that("the reports of a fit leave out what its model does not have on every route", {
	set.seed(5); n = 10; a = paste0("c", 1:n)
	ys = matrix(rnorm(n * n), n, n); ys[lower.tri(ys)] = t(ys)[lower.tri(ys)]; diag(ys) = NA; dimnames(ys) = list(a, a)
	arg = list(R = 0, nscan = 80, burn = 20, odens = 2, verbose = FALSE, plot = FALSE, seed = 1, chains = 1, gof = FALSE)
	fs = do.call(ame, c(list(ys, symmetric = TRUE), arg))
	ff = ame(ys, symmetric = TRUE, method = "als", R = 0, verbose = FALSE)
	for (f in list(fs, ff)) {
		expect_s3_class(ab_plot(f, effect = "sender"), "ggplot")
		expect_error(ab_plot(f, effect = "receiver"), class = "lame_ab_no_receiver")
		expect_error(ab_plot(f, effect = "both"), class = "lame_ab_no_receiver")
	}
	vars = function(f) { d = as_draws(f); dn = dimnames(d); dn[[length(dn)]] }
	expect_identical(vars(fs), c("intercept", "va", "ve"))
	yb = matrix(rnorm(n * 7), n, 7, dimnames = list(a, paste0("g", 1:7)))
	fb = do.call(ame, c(list(yb, mode = "bipartite"), arg))
	expect_identical(vars(fb), c("intercept", "va", "vb", "ve"))
	yd = ys; yd[] = rnorm(n * n); diag(yd) = NA
	expect_identical(vars(do.call(ame, c(list(yd), arg))), c("intercept", "va", "cab", "vb", "rho", "ve"))
	expect_identical(vars(do.call(ame, c(list(yd, dcor = FALSE), arg))), c("intercept", "va", "cab", "vb", "ve"))
	expect_identical(vars(do.call(ame, c(list(1 * (yd > 0), family = "binary"), arg))), c("intercept", "va", "cab", "vb", "rho"))
	# glance of a fast fit names its columns as its help does
	expect_true(all(c("n_actors", "n_row_actors", "n_col_actors", "non_normal_method") %in% names(generics::glance(ff))))
})

test_that("what a covariate holds where the network has no outcome does not move a fit", {
	set.seed(2); n = 18; a = paste0("a", 1:n); pn = paste0("p", 1:3)
	X = matrix(rnorm(n * n), n, n, dimnames = list(a, a))
	miss = matrix(runif(n * n) < 0.3, n, n); diag(miss) = FALSE
	mk = function(bin = FALSE) {
		y = 0.2 + 0.7 * X + outer(rnorm(n, sd = 0.5), rep(1, n)) + matrix(rnorm(n * n), n, n)
		if (bin) y = 1 * (y > 0.5)
		diag(y) = NA; y[miss] = NA; dimnames(y) = list(a, a); y
	}
	arg = list(R = 0, nscan = 500, burn = 150, odens = 2, verbose = FALSE, plot = FALSE, seed = 1, chains = 1, gof = FALSE)
	quiet = function(expr) suppressWarnings(suppressMessages(expr))
	slope = function(f) mean(f$BETA[, 2])
	# the diagonal of a one-mode network: any value there gives the fit of a zero
	Y = mk()
	on_diag = function(v) { x = X; diag(x) = v; x }
	f0 = quiet(do.call(ame, c(list(Y, Xdyad = on_diag(0)), arg)))
	expect_identical(quiet(do.call(ame, c(list(Y, Xdyad = on_diag(1000)), arg)))$BETA, f0$BETA)
	expect_identical(quiet(do.call(ame, c(list(Y, Xdyad = X), arg)))$BETA, f0$BETA)
	expect_identical(quiet(do.call(ame, c(list(Y, Xdyad = on_diag(NA)), arg)))$BETA, f0$BETA)
	YL = setNames(lapply(1:3, function(t) mk()), pn); each = function(x) setNames(rep(list(x), 3), pn)
	l0 = quiet(do.call(lame, c(list(YL, Xdyad = each(on_diag(0))), arg)))
	expect_identical(quiet(do.call(lame, c(list(YL, Xdyad = each(on_diag(1000))), arg)))$BETA, l0$BETA)
	# a code such as -99 behind the missing ties: the coefficient stays where the observed cells put it
	# (it went to 0.03 - 0.17 against 0.7 when the prior read those cells)
	Xs = X; Xs[miss] = -99
	expect_lt(abs(slope(quiet(do.call(ame, c(list(Y, Xdyad = Xs), arg)))) - slope(f0)), 0.15)
	expect_lt(abs(slope(quiet(do.call(lame, c(list(YL, Xdyad = each(Xs)), arg)))) - slope(l0)), 0.15)
	Yb = mk(TRUE)
	b0 = quiet(do.call(ame, c(list(Yb, Xdyad = X, family = "binary"), arg)))
	expect_lt(abs(slope(quiet(do.call(ame, c(list(Yb, Xdyad = Xs, family = "binary"), arg)))) - slope(b0)), 0.3)
	sy = function(z) { z[lower.tri(z)] = t(z)[lower.tri(z)]; z }
	Xy = sy(X); ms = sy(miss); Ys = sy(0.2 + 0.7 * Xy + matrix(rnorm(n * n), n, n)); diag(Ys) = NA; Ys[ms] = NA
	dimnames(Ys) = list(a, a); Xys = Xy; Xys[ms] = -99
	s0 = quiet(do.call(ame, c(list(Ys, Xdyad = Xy, symmetric = TRUE), arg)))
	expect_lt(abs(slope(quiet(do.call(ame, c(list(Ys, Xdyad = Xys, symmetric = TRUE), arg)))) - slope(s0)), 0.15)
	# two-mode
	m = 11; g = paste0("g", 1:m); XB = matrix(rnorm(n * m), n, m, dimnames = list(a, g)); mb = matrix(runif(n * m) < 0.3, n, m)
	YB = 0.2 + 0.7 * XB + matrix(rnorm(n * m), n, m); YB[mb] = NA; dimnames(YB) = list(a, g); XBs = XB; XBs[mb] = -99
	t0 = quiet(do.call(ame, c(list(YB, Xdyad = XB, mode = "bipartite"), arg)))
	expect_lt(abs(slope(quiet(do.call(ame, c(list(YB, Xdyad = XBs, mode = "bipartite"), arg)))) - slope(t0)), 0.15)
	YBL = setNames(lapply(1:3, function(t) YB + matrix(rnorm(n * m, sd = 0.3), n, m)), pn)
	tl0 = quiet(do.call(lame, c(list(YBL, Xdyad = each(XB), mode = "bipartite"), arg)))
	expect_lt(abs(slope(quiet(do.call(lame, c(list(YBL, Xdyad = each(XBs), mode = "bipartite"), arg)))) - slope(tl0)), 0.15)
	# the fast route reads the observed cells only
	fast = function(x) coef(quiet(ame(Y, Xdyad = x, method = "als", R = 0, verbose = FALSE)))
	expect_equal(fast(Xs), fast(X), tolerance = 1e-10)
	expect_equal(fast(on_diag(1000)), fast(X), tolerance = 1e-10)
	# the prior's cross product is that of the cells with an outcome
	mX = cbind(1, as.vector(X)); gone = lame:::.lame_cells_without_outcome(Y)
	expect_identical(sort(gone), which(miss))
	expect_equal(lame:::.lame_prior_cross(mX, gone, crossprod(mX)), crossprod(mX[-gone, ]))
	expect_identical(lame:::.lame_prior_cross(mX, integer(0), crossprod(mX)), crossprod(mX))
})


test_that("a tie whose covariate is missing is fitted at the covariate's average, and a code behind missing ties is told", {
	set.seed(7); n = 16; a = sprintf("a%02d", 1:n); pn = paste0("p", 1:3)
	# a covariate far from zero: read as 0, its missing cells gave fitted values near -17 where the network is near 0.5
	X = matrix(rnorm(n * n, 25, 2), n, n, dimnames = list(a, a))
	Y = -18 + 0.74 * X + outer(rnorm(n, sd = 0.5), rep(1, n)) + matrix(rnorm(n * n), n, n); diag(Y) = NA; dimnames(Y) = list(a, a)
	miss = matrix(runif(n * n) < 0.2, n, n); diag(miss) = FALSE
	Xna = X; Xna[miss] = NA
	arg = list(R = 0, nscan = 500, burn = 150, odens = 2, verbose = FALSE, plot = FALSE, seed = 1, chains = 1, gof = FALSE)
	quiet = function(expr) suppressWarnings(suppressMessages(expr))
	near = function(v) all(is.finite(v)) && max(abs(v - mean(Y, na.rm = TRUE))) < 6
	f = quiet(do.call(ame, c(list(Y, Xdyad = Xna), arg)))
	expect_true(near(fitted(f)[miss]))
	expect_true(near(f$YPM[miss]))
	expect_lt(abs(mean(f$BETA[, 2]) - 0.74), 0.15)
	each = function(x) setNames(rep(list(x), 3), pn)
	YL = setNames(lapply(1:3, function(t) Y + matrix(rnorm(n * n, sd = 0.3), n, n)), pn)
	fl = quiet(do.call(lame, c(list(YL, Xdyad = each(Xna)), arg)))
	first = function(v) if (is.list(v)) v[[1]] else v[, , 1]
	expect_true(near(first(fitted(fl))[a, a][miss]))
	ff = quiet(ame(Y, Xdyad = Xna, R = 0, method = "als", verbose = FALSE))
	expect_true(near(fitted(ff)[a, a][miss]))
	fp = quiet(lame(YL, Xdyad = each(Xna), R = 0, method = "als", verbose = FALSE))
	expect_true(near(first(fitted(fp))[a, a][miss]))
	# a sender without its covariate: its ties are fitted at the average of the other senders
	xr = setNames(rnorm(n, 25, 2), a); Y2 = Y + 0.5 * (xr - 25); xr[1:3] = NA; gone_rows = row(Y) <= 3 & row(Y) != col(Y)
	fr = quiet(do.call(ame, c(list(Y2, Xdyad = X, Xrow = cbind(x = xr)), arg)))
	expect_true(near(fitted(fr)[gone_rows]))
	# two-mode
	m = 10; g = sprintf("g%02d", 1:m); XB = matrix(rnorm(n * m, 25, 2), n, m, dimnames = list(a, g))
	YB = -18 + 0.74 * XB + matrix(rnorm(n * m), n, m); dimnames(YB) = list(a, g); mb = matrix(runif(n * m) < 0.2, n, m)
	XBna = XB; XBna[mb] = NA
	nearb = function(v) all(is.finite(v)) && max(abs(v - mean(YB))) < 6
	expect_true(nearb(fitted(quiet(do.call(ame, c(list(YB, Xdyad = XBna, mode = "bipartite"), arg))))[mb]))
	YBL = setNames(lapply(1:3, function(t) YB + matrix(rnorm(n * m, sd = 0.3), n, m)), pn)
	expect_true(nearb(first(fitted(quiet(do.call(lame, c(list(YBL, Xdyad = each(XBna), mode = "bipartite"), arg)))))[a, g][mb]))
	# the fill: per covariate and period over the observed ties (every cell with a value when none is
	# known), over the panel when the period holds no value; the cells of an actor with itself left out
	fill = lame:::.lame_cov_fill
	x = array(c(1, 2, NA, 4, 10, NA, 30, 40, NA, NA, NA, NA, 5, 5, 5, NA), c(2, 2, 2, 2))
	expect_equal(as.vector(fill(x)), c(1, 2, 7 / 3, 4, 10, 80 / 3, 30, 40, rep(7 / 3, 4), 5, 5, 5, 5))
	seen = array(c(TRUE, FALSE, TRUE, TRUE, rep(TRUE, 4)), c(2, 2, 2))
	expect_equal(fill(x, seen = seen)[1, 2, 1, 1], 2.5)
	sq = matrix(c(NA, 2, NA, 4, NA, 6, 7, 8, NA), 3, 3)
	expect_equal(fill(sq, one_mode = TRUE)[3, 1], mean(c(2, 4, 6, 7, 8)))
	expect_equal(diag(fill(sq, one_mode = TRUE)), rep(mean(c(2, 4, 6, 7, 8)), 3))
	expect_identical(fill(c(1, NA, 3), "node"), c(1, 2, 3))
	expect_equal(fill(c(1, NA, 3), "node", seen = c(3, 0, 1)), c(1, 1.5, 3))
	expect_identical(fill(diag(2)), diag(2))
	# what a one-mode dyadic covariate holds for an actor with itself is a missing value from the entry on,
	# found by name when the columns come in another order
	self = lame:::.lame_dyad_no_self
	z = matrix(1:9 + 0, 3, 3)
	expect_identical(which(is.na(self(z, FALSE))), c(1L, 5L, 9L))
	expect_identical(which(is.na(self(z, FALSE, c("a", "b", "c"), c("b", "c", "a")))), c(2L, 6L, 7L))
	expect_identical(self(z, TRUE), z)
	# a code behind the missing ties holds the chain: the call is told, and told the cure
	Yg = Y; Yg[miss] = NA; Xs = X; Xs[miss] = -999
	expect_warning(suppressMessages(do.call(ame, c(list(Yg, Xdyad = Xs), arg))), class = "lame_unobserved_leverage")
	told = function(expr) {
		hit = FALSE
		quiet(withCallingHandlers(expr, lame_unobserved_leverage = function(w) hit <<- TRUE))
		hit
	}
	expect_true(told(do.call(lame, c(list(lapply(YL, function(y) { y[miss] = NA; y }), Xdyad = each(Xs)), arg))))
	XBs = XB; XBs[mb] = -999; YBg = YB; YBg[mb] = NA
	expect_true(told(do.call(ame, c(list(YBg, Xdyad = XBs, mode = "bipartite"), arg))))
	# the covariate's own values behind missing ties, and missing values (read at the average), say nothing
	expect_false(told(do.call(ame, c(list(Yg, Xdyad = X), arg))))
	expect_false(told(do.call(ame, c(list(Y, Xdyad = Xna), arg))))
	pull = lame:::.lame_warn_unobserved_pull(Yg, array(c(rep(1, n * n), X), c(n, n, 2)))
	expect_equal(pull[1], 0)
	expect_lt(pull[2], 1)
})

test_that("a fast binary fit reads nothing behind a cell without an outcome, its certificate included", {
	set.seed(3)
	n = 24; m = 16
	draw = function(nr, nc) {
		x = matrix(rnorm(nr * nc), nr, nc)
		eta = -0.4 + 0.6 * x + outer(rnorm(nr, 0, 0.5), rnorm(nc, 0, 0.5), "+") + 0.5 * outer(rnorm(nr), rnorm(nc))
		Y = (eta + matrix(rnorm(nr * nc), nr, nc) > 0) * 1
		Y[matrix(runif(nr * nc) < 0.3, nr, nc)] = NA
		list(Y = Y, x = x)
	}
	one = draw(n, n)
	diag(one$Y) = NA
	dimnames(one$Y) = dimnames(one$x) = list(sprintf("a%02d", 1:n), sprintf("a%02d", 1:n))
	two = draw(n, m)
	dimnames(two$Y) = dimnames(two$x) = list(sprintf("r%02d", 1:n), sprintf("c%02d", 1:m))
	for (d in list(one, two)) for (link in c("probit", "logit")) {
		fits = lapply(c(NA, 3, -3), function(code) {
			x = d$x
			if (!is.na(code)) x[is.na(d$Y)] = code
			suppressWarnings(suppressMessages(ame_als(d$Y, Xdyad = x, family = "binary", link = link, R = 1,
				mode = if (nrow(d$Y) == ncol(d$Y)) "unipartite" else "bipartite", verbose = FALSE)))
		})
		for (f in fits[-1]) {
			expect_identical(f$irls_diagnostics, fits[[1]]$irls_diagnostics)
			expect_identical(coef(f), coef(fits[[1]]))
			expect_identical(f$objective, fits[[1]]$objective)
			expect_identical(f$APM, fits[[1]]$APM)
			expect_identical(f$U, fits[[1]]$U)
		}
	}
})

test_that("a design without columns is stored as numbers", {
	expect_type(lame:::.lame_cov_fill(array(NA, c(3, 3, 0)), "dyad"), "double")
	expect_type(lame:::.lame_cov_fill(array(c(TRUE, FALSE), c(2, 2, 1)), "dyad"), "double")
	set.seed(2)
	n = 10
	Y = lapply(1:2, function(t) {
		y = matrix(rnorm(n * n), n, n, dimnames = list(letters[1:n], letters[1:n]))
		diag(y) = NA
		y
	})
	names(Y) = c("t1", "t2")
	f = suppressWarnings(suppressMessages(lame(Y, R = 1, intercept = FALSE, nscan = 40, burn = 10, odens = 2, verbose = FALSE)))
	expect_identical(NROW(coef(f)), 0L)
	expect_type(f$Xlist[[1]], "double")
	expect_identical(dim(f$Xlist[[1]]), c(10L, 10L, 0L))
})

test_that("a fast fit with three actors observed on a side keeps a finite effects variance", {
	expect_identical(lame:::.ae_eb_weight_floor(1, "directed", 3, 3), 2)
	expect_identical(lame:::.ae_eb_weight_floor(1, "directed", 8, 2), 3)
	expect_identical(lame:::.ae_eb_weight_floor(1, "directed", 4, 4), 1)
	expect_identical(lame:::.ae_eb_weight_floor(4, "directed", 3, 3), 4)
	expect_identical(lame:::.ae_eb_weight_floor(1, "symmetric", 3, 3), 1)
	expect_identical(lame:::.ae_eb_weight_floor(1, "bipartite", 3, 5), 1)
	net = function(fam, n, k, seed, nT = 4) {
		set.seed(seed)
		nm = sprintf("a%02d", 1:n)
		a = rnorm(n, 0, 0.5)
		b = rnorm(n, 0, 0.5)
		Y = lapply(1:nT, function(t) {
			eta = 0.3 + outer(a, b, "+")
			y = if (fam == "poisson") matrix(rpois(n * n, exp(eta)), n, n) else eta + matrix(rnorm(n * n), n, n)
			diag(y) = NA
			if (k > 0) y[, seq_len(k)] = NA
			dimnames(y) = list(nm, nm)
			y
		})
		names(Y) = paste0("t", 1:nT)
		Y
	}
	# all but three actors never observed as receiver, and a count network of three actors: before the floor
	# the receiver variance ran into the thousands, the intercept's standard error to about 20 and the
	# count fit's fitted(plug_in = FALSE) to Inf
	for (cs in list(list("poisson", 5, 2), list("poisson", 8, 5), list("normal", 5, 2), list("normal", 8, 5), list("poisson", 3, 0))) {
		for (seed in 301:303) {
			f = suppressWarnings(suppressMessages(lame(net(cs[[1]], cs[[2]], cs[[3]], seed), family = cs[[1]], R = 0, method = "als", verbose = FALSE)))
			expect_lt(max(diag(f$eb$sab)), 100)
			expect_lt(sqrt(diag(vcov(f)))[[1]], 5)
			v = unlist(fitted(f, plug_in = FALSE))
			expect_false(any(is.infinite(v)))
		}
	}
	# the count sampler centres its effects prior on the log-rate scale there, not on that fast covariance
	Y = net("poisson", 5, 2, 301)
	pr = lame:::.ame_pois_effects_prior(NULL, Y, NULL, NULL, NULL, 0, "unipartite", FALSE, TRUE)
	expect_identical(pr$eta0, 1)
	expect_equal(pr$Sab0, diag(2) * lame:::.ame_pois_effect_scale(simplify2array(Y)))
	m = suppressWarnings(suppressMessages(lame(Y, family = "poisson", R = 0, nscan = 400, burn = 100, odens = 2, seed = 4, verbose = FALSE)))
	expect_lt(stats::median(m$VC[, "vb"]), 50)
})

# a static fast fit enters a node covariate that changes over periods at each actor's mean. The mean ran over
# every period, also the periods in which the actor held no observed cell, so covariate values behind
# missing outcomes moved the coefficients (0.1 to 1.2 on these panels), an actor left out of a period and
# the same actor carried as NA gave two fits, and a period without an observed cell changed the fit of the
# other periods (also through the weight of the coefficient prior and the probit scale of the effects prior)
test_that("a static fast fit reads a node covariate, and its priors, over the cells its actors hold", {
	mk = function(mode, seed, fam, n = 12, tt = 4) {
		set.seed(seed)
		m = if (mode == "bip") 9 else n
		rn = sprintf("a%02d", 1:n); cn = if (mode == "bip") sprintf("b%02d", 1:m) else rn; tn = paste0("t", 1:tt)
		xr = array(rnorm(n * tt, 1), c(n, 1, tt), dimnames = list(rn, "xr", tn))
		xc = array(rnorm(m * tt, 1), c(m, 1, tt), dimnames = list(cn, "xc", tn))
		a = rnorm(n, 0, .4); b = rnorm(m, 0, .4)
		if (mode == "sym") { b = a; xc[] = xr }
		Y = array(NA_real_, c(n, m, tt), dimnames = list(rn, cn, tn)); xd = Y
		for (t in 1:tt) {
			d = matrix(rnorm(n * m), n); if (mode == "sym") d = (d + t(d)) / 2
			eta = .3 + .6 * d + .5 * xr[, 1, t] + outer(rep(1, n), -.4 * xc[, 1, t]) + outer(a, b, "+")
			if (mode == "sym") eta = .3 + .6 * d + .5 * outer(xr[, 1, t], xr[, 1, t], "+") + outer(a, a, "+")
			e = matrix(rnorm(n * m), n); if (mode == "sym") e = (e + t(e)) / sqrt(2)
			y = eta + e; if (mode != "bip") diag(y) = NA
			Y[, , t] = switch(fam, normal = y, binary = 1 * (y > .8), poisson = round(exp(y / 2)))
			xd[, , t] = d
		}
		list(Y = Y, xr = xr, xc = xc, xd = xd, mode = mode, fam = fam)
	}
	# the panel as lists of periods; `out` names the actors a period leaves out, `drop` the periods left out
	fit = function(P, route = "lame_als", out = list(), drop = NULL) {
		tn = setdiff(dimnames(P$Y)[[3]], drop)
		rows = function(t) setdiff(rownames(P$Y), out[[t]])
		cols = function(t) if (P$mode == "bip") colnames(P$Y) else rows(t)
		Y = setNames(lapply(tn, function(t) P$Y[rows(t), cols(t), t]), tn)
		xd = setNames(lapply(tn, function(t) array(P$xd[rows(t), cols(t), t], c(length(rows(t)), length(cols(t)), 1), list(rows(t), cols(t), "d"))), tn)
		xr = setNames(lapply(tn, function(t) matrix(P$xr[rows(t), 1, t], ncol = 1, dimnames = list(rows(t), "xr"))), tn)
		xc = setNames(lapply(tn, function(t) matrix(P$xc[cols(t), 1, t], ncol = 1, dimnames = list(cols(t), "xc"))), tn)
		sym = P$mode == "sym"
		a = list(Y, Xdyad = xd, Xrow = xr, Xcol = if (sym) NULL else xc, R = 0, family = P$fam,
			mode = if (P$mode == "bip") "bipartite" else "unipartite", symmetric = sym, verbose = FALSE)
		f = suppressWarnings(suppressMessages(if (route == "lame_als") do.call(lame_als, a) else do.call(lame, c(a, list(method = "als")))))
		list(coef = unlist(coef(f)), fitted = f$fitted[tn])
	}
	cells = expand.grid(mode = c("dir", "sym", "bip"), fam = c("normal", "binary", "poisson"), route = "lame_als", stringsAsFactors = FALSE)
	cells = rbind(cells, data.frame(mode = c("dir", "bip"), fam = c("normal", "binary"), route = "lame"))
	for (i in seq_len(nrow(cells))) {
		mode = cells$mode[i]; route = cells$route[i]
		lab = paste(route, mode, cells$fam[i])
		P = mk(mode, 11, cells$fam[i])
		# a period without an observed cell
		A = P; A$Y[, , 2] = NA
		A2 = A; A2$xr[, 1, 2] = A2$xr[, 1, 2] + 7; A2$xc[, 1, 2] = A2$xc[, 1, 2] - 4; A2$xd[, , 2] = A2$xd[, , 2] * 3
		fa = fit(A, route)
		expect_equal(fit(A2, route)$coef, fa$coef, tolerance = 1e-10, info = paste(lab, "values behind an empty period"))
		fd = fit(A, route, drop = "t2")
		expect_equal(fd$coef, fa$coef, tolerance = 1e-8, info = paste(lab, "the period left out"))
		expect_equal(fd$fitted, fa$fitted[names(fd$fitted)], tolerance = 1e-8, info = paste(lab, "the period left out, fitted values"))
		# an actor without an observed cell in a period
		B = P; B$Y["a03", , 2] = NA; if (mode != "bip") B$Y[, "a03", 2] = NA
		B2 = B; B2$xr["a03", 1, 2] = B2$xr["a03", 1, 2] + 5; if (mode != "bip") B2$xc["a03", 1, 2] = B2$xc["a03", 1, 2] - 5
		fb = fit(B, route)
		expect_equal(fit(B2, route)$coef, fb$coef, tolerance = 1e-10, info = paste(lab, "a value behind an actor without cells"))
		expect_equal(fit(B, route, out = list(t2 = "a03"))$coef, fb$coef, tolerance = 1e-8, info = paste(lab, "the actor left out of the period"))
		# a missing covariate value makes its cells unobserved: the fit of the same cells set to NA
		C = P; C$xr["a03", 1, 2] = NA
		C0 = P; C0$Y["a03", , 2] = NA; if (mode == "sym") C0$Y[, "a03", 2] = NA
		expect_equal(suppressWarnings(fit(C, route))$coef, fit(C0, route)$coef, tolerance = 1e-8, info = paste(lab, "covariate missing or outcome missing"))
	}
})

test_that("the mean of a node covariate runs over the observed cells of its actor", {
	set.seed(5); n = 6; tt = 3
	seen = array(runif(n * n * tt) < .6, c(n, n, tt)); for (t in 1:tt) diag(seen[, , t]) = FALSE
	seen[2, , 3] = FALSE
	x = lapply(1:tt, function(t) matrix(rnorm(n), n, 1, dimnames = list(NULL, "x")))
	vals = sapply(x, function(m) m[, 1])
	sent = apply(seen, c(1, 3), sum); got = apply(seen, c(2, 3), sum)
	des = suppressMessages(lame:::.ae_build_design(NULL, x, x, n, n, tt, one_mode = TRUE, seen = seen))
	expect_equal(unname(des$W_row[, 1]), rowSums(sent * vals) / rowSums(sent))
	expect_equal(unname(des$W_col[, 1]), rowSums(got * vals) / rowSums(got))
	# both sides of a symmetric network
	des = suppressMessages(lame:::.ae_build_design(NULL, x, NULL, n, n, tt, one_mode = TRUE, seen = seen, symmetric = TRUE))
	expect_equal(unname(des$W_row[, 1]), rowSums((sent + got) * vals) / rowSums(sent + got))
	# complete periods: the plain mean, as before
	full = array(TRUE, c(n, n, tt)); for (t in 1:tt) diag(full[, , t]) = FALSE
	des = suppressMessages(lame:::.ae_build_design(NULL, x, x, n, n, tt, one_mode = TRUE, seen = full))
	expect_equal(unname(des$W_row[, 1]), rowMeans(vals))
	# an actor that sends no observed cell keeps the mean of its values (it moves no estimate)
	none = seen; none[4, , ] = FALSE
	des = suppressMessages(lame:::.ae_build_design(NULL, x, x, n, n, tt, one_mode = TRUE, seen = none))
	expect_equal(unname(des$W_row[4, 1]), mean(vals[4, ]))
	# the probit scale of a binary panel and the weight of the coefficient prior leave an empty period out
	set.seed(6); Y = array(1 * (rnorm(8 * 8 * 3) > .3), c(8, 8, 3)); for (t in 1:3) diag(Y[, , t]) = NA
	Y4 = array(NA_real_, c(8, 8, 4)); Y4[, , c(1, 2, 4)] = Y
	expect_equal(lame:::.ae_eb_hyperprior(Y4, FALSE), lame:::.ae_eb_hyperprior(Y, FALSE))
	expect_equal(lame:::.lame_binary_probit_scale(Y4, one_mode = TRUE), lame:::.lame_binary_probit_scale(Y, one_mode = TRUE))
})
