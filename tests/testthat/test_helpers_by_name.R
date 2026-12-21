# helpers around the fit read their inputs by name: covariates across periods, actors of a node
# covariate, the rows of a network, the periods of held-out predictions; and what they do with ties
# and with edge lists as files give them

hn_data = function(n = 12, Tt = 3, seed = 4) {
	set.seed(seed); a = paste0("n", sprintf("%02d", 1:n))
	age = setNames(rnorm(n), a); inc = setNames(rnorm(n), a)
	D = array(rnorm(n * n * 2), c(n, n, 2), dimnames = list(a, a, c("d", "e")))
	Y = lapply(1:Tt, function(t) {
		y = 0.5 * outer(age, rep(1, n)) - 0.7 * D[, , "d"] + 0.4 * D[, , "e"] + matrix(rnorm(n * n), n, n)
		diag(y) = NA; dimnames(y) = list(a, a); y
	})
	names(Y) = paste0("t", 1:Tt)
	xr = function(ord) cbind(age = age, inc = inc)[, ord, drop = FALSE]
	list(a = a, age = age, inc = inc, D = D, Y = Y,
		Xr = list(t1 = xr(1:2), t2 = xr(1:2), t3 = xr(1:2)), Xr_perm = list(t1 = xr(1:2), t2 = xr(2:1), t3 = xr(1:2)),
		Xd = list(t1 = D, t2 = D, t3 = D), Xd_perm = list(t1 = D, t2 = D[, , 2:1], t3 = D))
}

test_that("a period that names its covariates in another order is matched by name on every route", {
	d = hn_data()
	arr = list_to_array(d$a, d$Y, Xrow = d$Xr_perm, Xdyad = d$Xd_perm)
	expect_identical(arr, list_to_array(d$a, d$Y, Xrow = d$Xr, Xdyad = d$Xd))
	expect_equal(unname(arr$Xrow[, "age", "t2"]), unname(d$age))
	expect_equal(unname(arr$Xdyad[, , "d", "t2"]), unname(d$D[, , "d"]))
	arg = list(R = 0, nscan = 60, burn = 20, odens = 2, verbose = FALSE, plot = FALSE, seed = 2, chains = 1, gof = FALSE)
	f = function(Xr, Xd, ...) do.call(lame, c(list(d$Y, Xrow = Xr, Xdyad = Xd, ...), arg))
	expect_no_warning(g <- f(d$Xr_perm, d$Xd_perm))
	expect_identical(g$BETA, f(d$Xr, d$Xd)$BETA)
	fast = function(Xr, Xd) coef(lame(d$Y, Xrow = Xr, Xdyad = Xd, R = 0, method = "als", verbose = FALSE))
	expect_equal(fast(d$Xr_perm, d$Xd_perm), fast(d$Xr, d$Xd), tolerance = 1e-12)
	direct = function(Xr, Xd) coef(lame_als(d$Y, Xrow = Xr, Xdyad = Xd, R = 0, verbose = FALSE))
	expect_equal(direct(d$Xr_perm, d$Xd_perm), direct(d$Xr, d$Xd), tolerance = 1e-12)
	# two-mode
	yb = lapply(d$Y, function(y) y[1:7, 8:12])
	cut = function(X) lapply(X, function(x) x[1:7, , drop = FALSE])
	fb = function(Xr) do.call(lame, c(list(yb, Xrow = Xr, mode = "bipartite"), arg))$BETA
	expect_identical(fb(cut(d$Xr_perm)), fb(cut(d$Xr)))
	# a period without covariate names is read by position
	bare = d$Xr; colnames(bare$t2) = NULL
	expect_equal(unname(list_to_array(d$a, d$Y, Xrow = bare)$Xrow[, "inc", "t2"]), unname(d$inc))
	# a period with names of its own is read in the order given, with a word, under the first names
	own = d$Xr; colnames(own$t2) = c("age", "income_t2")
	expect_warning(a2 <- list_to_array(d$a, d$Y, Xrow = own), class = "lame_covariate_renamed")
	expect_identical(a2$Xrow, list_to_array(d$a, d$Y, Xrow = d$Xr)$Xrow)
	expect_warning(g2 <- f(own, d$Xd), class = "lame_covariate_renamed")
	expect_identical(g2$BETA, f(d$Xr, d$Xd)$BETA)
	expect_warning(c2 <- fast(own, d$Xd), class = "lame_covariate_renamed")
	expect_equal(c2, fast(d$Xr, d$Xd), tolerance = 1e-12)
	od = d$Xd; dimnames(od$t3)[[3]] = c("d", "e_t3")
	expect_warning(c3 <- direct(d$Xr, od), class = "lame_covariate_renamed")
	expect_equal(c3, direct(d$Xr, d$Xd), tolerance = 1e-12)
	# a name the periods share at two places stands for two covariates: refused, on every route
	other = d$Xr; colnames(other$t2) = c("inc", "wealth")
	expect_error(list_to_array(d$a, d$Y, Xrow = other), class = "lame_covariate_names")
	expect_error(f(other, d$Xd), class = "lame_covariate_names")
	expect_error(fast(other, d$Xd), class = "lame_covariate_names")
	od = d$Xd; dimnames(od$t3)[[3]] = c("e", "z")
	expect_error(f(d$Xr, od), class = "lame_covariate_names")
	expect_error(direct(d$Xr, od), class = "lame_covariate_names")
})

test_that("node and network helpers keep and use the actor names", {
	d = hn_data()
	g = factor(rep(c("hi", "lo"), length.out = length(d$a))); names(g) = d$a
	m = nodefactor(g)
	expect_identical(dimnames(m$hi), list(d$a, d$a))
	expect_identical(dimnames(m$lo), list(d$a, d$a))
	expect_identical(unname(m$hi), unname(nodefactor(unname(g))$hi))
	expect_identical(dimnames(nodefactor(setNames(as.character(g), d$a))$hi), list(d$a, d$a))
	# a network whose rows are in another order than its columns: the diagonal is each actor's own cell
	y = matrix(c(9, 1, 0, 0, 9, 1, 1, 0, 9), 3, 3, byrow = TRUE, dimnames = list(c("a", "b", "c"), c("a", "b", "c")))
	want = y; diag(want) = NA
	expect_identical(as_lame_y(y[c("c", "a", "b"), ]), want)
	expect_identical(as_lame_y(as.data.frame(y)[c("c", "a", "b"), ]), want)
	expect_identical(as_lame_y(y), want)
	expect_identical(as_lame_y(unname(y)), unname(want))
	# rows that name other actors than the columns are left as they are
	z = y; rownames(z) = c("r1", "r2", "r3")
	expect_identical(rownames(as_lame_y(z)), c("r1", "r2", "r3"))
	Y1 = d$Y[[1]]
	expect_equal(suppressMessages(gof_stats(Y1[rev(d$a), ])), suppressMessages(gof_stats(Y1)))
})

test_that("held-out predictions are paired with their periods by name, and a missing mask cell is not scored", {
	skip_if_not_installed("precrec")
	mk = function(s) { set.seed(s); y = matrix(rbinom(36, 1, .5), 6, 6, dimnames = list(letters[1:6], letters[1:6])); diag(y) = NA; y }
	obs = list(t1 = mk(11), t2 = mk(12))
	set.seed(3)
	pr = lapply(obs, function(y) { p = ifelse(is.na(y), NA, plogis(2 * y - 1 + rnorm(36))); dimnames(p) = dimnames(y); p })
	mask = lapply(obs, function(y) !is.na(y))
	ref = evaluate_heldout(obs, pr, mask)
	expect_identical(evaluate_heldout(obs, pr[c("t2", "t1")], mask[c("t2", "t1")]), ref)
	expect_identical(evaluate_heldout(obs, pr[c("t2", "t1")], mask), ref)
	arr = function(l) array(unlist(l), c(6, 6, 2), dimnames = list(letters[1:6], letters[1:6], names(l)))
	expect_identical(evaluate_heldout(arr(obs), arr(pr)[, , 2:1], arr(mask)), evaluate_heldout(arr(obs), arr(pr), arr(mask)))
	# unnamed periods are paired by position
	expect_identical(evaluate_heldout(unname(obs), unname(pr), unname(mask)), ref)
	# a data frame of numbers is read as its matrix
	one = evaluate_heldout(obs$t1, pr$t1, mask$t1)
	expect_identical(evaluate_heldout(as.data.frame(obs$t1), as.data.frame(pr$t1), as.data.frame(mask$t1)), one)
	m2 = mask; m2$t1[2, 3] = NA
	expect_identical(evaluate_heldout(obs, pr, m2)$n_eval, ref$n_eval - 1L)
})

test_that("years tied within a draw share their ranks in snap_rank_summary()", {
	d = hn_data(n = 10, Tt = 4)
	Y = c(d$Y, list(t4 = d$Y[[1]]))[1:4]
	fit = suppressMessages(lame(Y, R = 1, dynamic_uv = TRUE, dynamic_uv_kind = "snap", keep_snap_draws = "draws",
		nscan = 60, burn = 20, odens = 2, verbose = FALSE, plot = FALSE, chains = 1, gof = FALSE, seed = 5))
	s = snap_rank_summary(fit, side = "u")
	# the first year has no index (nothing before it); the ranks of a draw are shared out whole over the
	# others: first place once, the top three three times, all ranks on average
	ok = is.finite(s$prob_rank_1); k = sum(ok)
	expect_identical(k, 3L)
	expect_equal(sum(s$prob_rank_1[ok]), 1, tolerance = 1e-10)
	expect_equal(sum(s$prob_top_3[ok]), min(3, k), tolerance = 1e-10)
	expect_equal(sum(s$rank_mean[ok]), k * (k + 1) / 2, tolerance = 1e-10)
	# draws with ties: all three years at zero, then one year ahead of two tied years
	sel = lame:::.lame_snap_selection(fit, "u", NULL, NULL)
	sel$mat = rbind(c(0, 0, 0), c(2, 1, 1)); sel$year_idx = 1:3; sel$year_names = c("y1", "y2", "y3")
	colnames(sel$mat) = sel$year_names
	testthat::local_mocked_bindings(.lame_snap_selection = function(...) sel, .package = "lame")
	tied = snap_rank_summary(fit, side = "u")
	expect_equal(tied$prob_rank_1, c(2 / 3, 1 / 6, 1 / 6), tolerance = 1e-12)
	expect_equal(tied$prob_top_3, c(1, 1, 1), tolerance = 1e-12)
	expect_equal(tied$rank_mean, c(1.5, 2.25, 2.25), tolerance = 1e-12)
})

test_that("el2sm() reads dates, ids counted from zero and a missing actor as they are", {
	el = data.frame(from = as.Date("2020-01-01") + c(0, 1, 2), to = as.Date("2020-01-01") + c(1, 2, 0))
	expect_identical(rownames(el2sm(el)), c("2020-01-01", "2020-01-02", "2020-01-03"))
	m = el2sm(cbind(c(0, 1, 2), c(1, 2, 0)))
	expect_identical(dimnames(m), list(c("0", "1", "2"), c("0", "1", "2")))
	expect_identical(unname(m["0", "1"]), 1)
	expect_identical(sum(m, na.rm = TRUE), 3)
	# whole numbers from 1 stay positions while at least half of 1..max occur (the others are actors with no
	# tie); sparser ones are ids, kept as positions by `actors`
	expect_identical(dim(el2sm(cbind(c(1, 2, 3), c(2, 3, 1)))), c(3L, 3L))
	expect_no_message(m <- el2sm(cbind(c(1, 2), c(2, 5))))
	expect_identical(dim(m), c(5L, 5L))
	expect_message(m <- el2sm(cbind(c(1, 2), c(2, 50))), class = "lame_el2sm_ids_as_names")
	expect_identical(rownames(m), c("1", "2", "50"))
	expect_identical(dim(el2sm(cbind(c(1, 2), c(2, 50)), actors = 1:50)), c(50L, 50L))
	expect_error(el2sm(data.frame(a = c("x", NA), b = c("y", "z"))), class = "lame_el2sm_missing")
	expect_error(el2sm(cbind(c(1, NA), c(2, 3))), class = "lame_el2sm_missing")
})

test_that("covariate lists and period_exposure named by period are matched to the periods of Y", {
	set.seed(31); n = 7; a = paste0("n", 1:n); pd = c("t1", "t2", "t3")
	Y = lapply(1:3, function(t) { y = matrix(rpois(n * n, 2 * t), n, n, dimnames = list(a, a)); diag(y) = NA; y })
	D = lapply(1:3, function(t) array(as.numeric(t), c(n, n, 1), dimnames = list(a, a, "d")))
	R = lapply(1:3, function(t) cbind(v = setNames(rep(10 * t, n), a)))
	names(Y) = names(D) = names(R) = pd
	ord = c("t3", "t1", "t2")
	arr = list_to_array(a, Y, Xdyad = D[ord], Xrow = R[ord], Xcol = R[ord])
	expect_identical(unname(arr$Xdyad[1, 2, 1, ]), c(1, 2, 3))
	expect_identical(unname(arr$Xrow[1, 1, ]), c(10, 20, 30))
	expect_identical(unname(arr$Xcol[1, 1, ]), c(10, 20, 30))
	expect_identical(arr, list_to_array(a, Y, Xdyad = D, Xrow = R, Xcol = R))
	# an unnamed list is read by position; names that are not the periods are refused
	expect_identical(unname(list_to_array(a, Y, Xdyad = unname(D[ord]))$Xdyad[1, 2, 1, ]), c(3, 1, 2))
	expect_error(list_to_array(a, Y, Xdyad = setNames(D, c("t1", "t2", "t9"))), class = "lame_covariate_periods")
	arg = list(family = "poisson", R = 0, nscan = 30, burn = 10, odens = 1, verbose = FALSE, plot = FALSE, seed = 3, gof = FALSE)
	ex = c(t1 = 1, t2 = 2, t3 = 4)
	f0 = do.call(lame, c(list(Y, period_exposure = ex), arg))
	f1 = do.call(lame, c(list(Y, period_exposure = ex[ord]), arg))
	expect_identical(f1$BETA, f0$BETA)
	expect_identical(unname(f1$period_exposure), c(1, 2, 4))
	# the same numbers without names are another model, read by position
	f2 = do.call(lame, c(list(Y, period_exposure = unname(ex[ord])), arg))
	expect_false(isTRUE(all.equal(f2$BETA, f0$BETA)))
	expect_error(do.call(lame, c(list(Y, period_exposure = c(a = 1, b = 2, c = 4)), arg)), class = "lame_period_names")
})

test_that("ame_als_refit() places a named array of the fit's form by its names", {
	set.seed(9); n = 9; a = paste0("n", 1:n); pd = c("t1", "t2", "t3"); p = sample(n)
	XL = lapply(1:3, function(t) array(rnorm(n * n * 2), c(n, n, 2), dimnames = list(a, a, c("d1", "d2"))))
	YL = lapply(1:3, function(t) { z = 0.8 * XL[[t]][, , 1] - 0.5 * XL[[t]][, , 2] + matrix(rnorm(n * n), n, n); diag(z) = NA; dimnames(z) = list(a, a); z })
	names(XL) = names(YL) = pd
	fit = lame(YL, Xdyad = XL, R = 0, method = "als", verbose = FALSE)
	ref = coef(ame_als_refit(fit, Y_new = YL))
	Xn = array(unlist(XL), c(n, n, 2, 3), dimnames = list(a, a, c("d1", "d2"), pd))
	Yn = array(unlist(YL), c(n, n, 3), dimnames = list(a, a, pd))
	same = function(...) expect_equal(coef(ame_als_refit(fit, ...))[names(ref)], ref, tolerance = 1e-6) # new data: the direct fit of that data, the same fixed point to its tolerance
	same(Y_new = Yn)
	same(Y_new = Yn[, , c(3, 1, 2)])
	same(Y_new = Yn[p, p, ])
	same(Y_new = unname(Yn))
	same(Y_new = YL, X_new = Xn[, , 2:1, ])
	same(Y_new = YL, X_new = Xn[, , , c(3, 1, 2)])
	same(Y_new = YL, X_new = Xn[p, p, , ])
	# an array without names is the fit's own grid and keeps the fit's coefficient names
	same(Y_new = YL, X_new = unname(Xn))
	expect_identical(names(coef(ame_als_refit(fit, Y_new = YL, X_new = unname(Xn)))), names(ref))
	# actors the fit does not hold are refused
	bad = Yn; dimnames(bad)[[1]][1] = "zz"
	expect_error(ame_als_refit(fit, Y_new = bad), class = "lame_refit_actors")
})

test_that("data given after the fit is read by its actor, covariate and period names", {
	set.seed(9); n = 9; a = paste0("n", 1:n); pd = c("t1", "t2", "t3"); p = sample(n); ord = c("t3", "t1", "t2")
	XL = lapply(1:3, function(t) array(rnorm(n * n * 2), c(n, n, 2), dimnames = list(a, a, c("d1", "d2"))))
	YL = lapply(1:3, function(t) { z = 0.8 * XL[[t]][, , 1] - 0.5 * XL[[t]][, , 2] + matrix(rnorm(n * n), n, n); diag(z) = NA; dimnames(z) = list(a, a); z })
	names(XL) = names(YL) = pd
	arg = list(R = 0, nscan = 40, burn = 10, odens = 2, verbose = FALSE, plot = FALSE, seed = 2, gof = FALSE)
	moved = function(X) lapply(X, function(x) x[p, p, 2:1])[ord]
	at = function(z) lapply(z[pd], function(m) m[a, a])
	# one network
	fa = do.call(ame, c(list(YL$t1, Xdyad = XL$t1), arg))
	expect_equal(predict(fa, newdata = XL$t1[p, p, 2:1])[a, a], predict(fa, newdata = XL$t1)[a, a], tolerance = 1e-12)
	s0 = simulate(fa, nsim = 2, seed = 4, newdata = list(Xdyad = XL$t1))$Y
	s1 = simulate(fa, nsim = 2, seed = 4, newdata = list(Xdyad = XL$t1[p, p, 2:1]))$Y
	expect_equal(lapply(s1, function(m) m[a, a]), lapply(s0, function(m) m[a, a]), tolerance = 1e-12)
	expect_equal(gof(fa, Y = YL$t1[p, p], nsim = 5, verbose = FALSE)[1, ], gof(fa, Y = YL$t1, nsim = 5, verbose = FALSE)[1, ], tolerance = 1e-12)
	ga = ame_als(YL$t1, Xdyad = XL$t1, R = 0, verbose = FALSE)
	expect_equal(predict(ga, newdata = XL$t1[p, p, 2:1])[a, a], predict(ga, newdata = XL$t1)[a, a], tolerance = 1e-12)
	# a panel, sampler and fast route
	fl = do.call(lame, c(list(YL, Xdyad = XL), arg))
	expect_equal(at(predict(fl, newdata = moved(XL))), at(predict(fl, newdata = XL)), tolerance = 1e-12)
	gl = lame(YL, Xdyad = XL, R = 0, method = "als", verbose = FALSE)
	expect_equal(at(predict(gl, newdata = moved(XL))), at(predict(gl, newdata = XL)), tolerance = 1e-12)
	# held-out scores of the next period
	f2 = do.call(lame, c(list(YL[1:2], Xdyad = XL[1:2]), arg))
	pit = function(y, x) {
		set.seed(5)
		z = forecast_pit(f2, y_future = list(t3 = y), h = 1, newdata = list(x), n_draws = 10)
		setNames(z$pit, paste(z$cells$row_actor, z$cells$col_actor))
	}
	p0 = pit(YL$t3, XL$t3)
	expect_equal(pit(YL$t3[p, p], XL$t3[p, p, 2:1])[names(p0)], p0, tolerance = 1e-12)
})

test_that("a symmetric fit reads the node covariates of every period by name, on every route", {
	set.seed(11); n = 12; a = paste0("n", sprintf("%02d", 1:n)); pd = c("t1", "t2", "t3")
	age = setNames(rnorm(n), a); inc = setNames(rnorm(n), a)
	Y = lapply(1:3, function(t) {
		m = 0.6 * outer(age, age, "+") - 0.4 * outer(inc, inc, "+") + matrix(rnorm(n * n), n, n)
		m = (m + t(m)) / 2; diag(m) = NA; dimnames(m) = list(a, a); m
	})
	names(Y) = pd
	xr = function(ord) cbind(age = age, inc = inc)[, ord, drop = FALSE]
	X0 = list(t1 = xr(1:2), t2 = xr(1:2), t3 = xr(1:2)); X1 = list(t1 = xr(1:2), t2 = xr(2:1), t3 = xr(1:2))
	ck = function(f) { z = coef(f); z[sort(names(z))] }
	fast = function(...) ck(lame_als(Y, ..., R = 0, symmetric = TRUE, verbose = FALSE))
	expect_no_warning(c1 <- fast(Xrow = X1))
	expect_equal(c1, fast(Xrow = X0), tolerance = 1e-12)
	expect_equal(fast(Xcol = X1), fast(Xcol = X0), tolerance = 1e-12)
	expect_equal(fast(Xrow = X1, Xcol = X0), fast(Xrow = X0, Xcol = X0), tolerance = 1e-12)
	by_lame = function(X, ...) ck(lame(Y, Xrow = X, R = 0, symmetric = TRUE, method = "als", verbose = FALSE, ...))
	expect_equal(by_lame(X1), by_lame(X0), tolerance = 1e-12)
	dyn = function(X) fitted(lame(Y, Xrow = X, R = 0, symmetric = TRUE, dynamic_ab = TRUE, method = "als", verbose = FALSE))
	d0 = dyn(X0)
	expect_true(is.numeric(unlist(d0)) && length(unlist(d0)) == 3 * n * n)
	expect_equal(dyn(X1), d0, tolerance = 1e-10)
	arg = list(R = 0, symmetric = TRUE, nscan = 40, burn = 10, odens = 2, verbose = FALSE, plot = FALSE, seed = 2, gof = FALSE)
	expect_identical(do.call(lame, c(list(Y, Xrow = X1), arg))$BETA, do.call(lame, c(list(Y, Xrow = X0), arg))$BETA)
	# a name at two places stands for two covariates: refused here too
	bad = X0; colnames(bad$t2) = c("inc", "wealth")
	expect_error(fast(Xrow = bad), class = "lame_covariate_names")
	# a covariate unobserved in every period is found under its name, wherever a period puts it
	gone = X1; for (t in pd) gone[[t]][, "inc"] = NA
	expect_error(fast(Xrow = gone), "inc")
})

test_that("a node table with one text column of actor names is read by those names", {
	set.seed(12); n = 9; a = paste0("n", 1:n); p = sample(n)
	age = setNames(rnorm(n), a)
	y = 0.7 * outer(age, rep(1, n)) + matrix(rnorm(n * n), n, n); diag(y) = NA; dimnames(y) = list(a, a)
	tab = data.frame(actor = a, age = unname(age), stringsAsFactors = FALSE)[p, ]
	rownames(tab) = NULL
	arg = list(R = 0, nscan = 40, burn = 10, odens = 2, verbose = FALSE, plot = FALSE, seed = 2, gof = FALSE)
	f0 = do.call(ame, c(list(y, Xrow = cbind(age = age)), arg))
	expect_identical(do.call(ame, c(list(y, Xrow = tab), arg))$BETA, f0$BETA)
	fac = tab; fac$actor = factor(fac$actor)
	expect_identical(do.call(ame, c(list(y, Xrow = fac), arg))$BETA, f0$BETA)
	g0 = coef(ame_als(y, Xrow = cbind(age = age), R = 0, verbose = FALSE))
	expect_equal(coef(ame_als(y, Xrow = tab, R = 0, verbose = FALSE)), g0, tolerance = 1e-12)
	Y = list(t1 = y, t2 = y + 0.1)
	l0 = do.call(lame, c(list(Y, Xrow = list(t1 = cbind(age = age), t2 = cbind(age = age))), arg))
	expect_identical(suppressMessages(do.call(lame, c(list(Y, Xrow = list(t1 = tab, t2 = tab[n:1, ])), arg)))$BETA, l0$BETA)
	expect_identical(suppressMessages(do.call(lame, c(list(Y, Xrow = tab), arg)))$BETA, l0$BETA)
	expect_equal(unname(list_to_array(a, Y, Xrow = list(t1 = tab, t2 = tab))$Xrow[, "age", "t1"]), unname(age))
	# names that are not the actors are refused; a second text column is no id column
	other = tab; other$actor[1] = "zz"
	expect_error(do.call(ame, c(list(y, Xrow = other), arg)), class = "lame_error")
	two = cbind(tab, region = rep(c("n", "s", "w"), 3))
	expect_error(do.call(ame, c(list(y, Xrow = two), arg)), class = "lame_error")
})

test_that("named start values are read by name, and a list read by name names each entry once", {
	set.seed(21); n = 10; nm = sprintf("a%02d", 1:n)
	Y = lapply(1:3, function(t) { y = matrix(rpois(n * n, 2), n, n, dimnames = list(nm, nm)); diag(y) = NA; y })
	names(Y) = c("p1", "p2", "p3")
	X = lapply(Y, function(y) array(rnorm(n * n * 2), c(n, n, 2), dimnames = list(nm, nm, c("x", "z"))))
	run = function(...) suppressWarnings(suppressMessages(lame(Y, Xdyad = X, family = "poisson", R = 0, burn = 20, nscan = 40,
		odens = 2, chains = 1, verbose = FALSE, gof = FALSE, seed = 3, ...)))
	b = c(intercept = 0.5, x_dyad = 0.1, z_dyad = -0.2)
	a = setNames(seq(-0.4, 0.5, length.out = n), nm)
	ordered = run(start_vals = list(beta = b, a = a, b = a))
	reversed = run(start_vals = list(beta = rev(b), a = rev(a), b = rev(a)))
	expect_identical(reversed$BETA, ordered$BETA)
	expect_identical(reversed$APM, ordered$APM)
	f1 = suppressWarnings(suppressMessages(ame(Y[[1]], Xdyad = X[[1]], family = "poisson", R = 0, burn = 20, nscan = 40, odens = 2,
		chains = 1, verbose = FALSE, gof = FALSE, seed = 3, start_vals = list(beta = b))))
	f2 = suppressWarnings(suppressMessages(ame(Y[[1]], Xdyad = X[[1]], family = "poisson", R = 0, burn = 20, nscan = 40, odens = 2,
		chains = 1, verbose = FALSE, gof = FALSE, seed = 3, start_vals = list(beta = rev(b)))))
	expect_identical(f2$BETA, f1$BETA)
	expect_error(run(prior = list(chain_extensions = 0, chain_extensions = 3)), "more than once", class = "lame_bad_argument")
	cg = list(dens = function(y) mean(y, na.rm = TRUE), dens = function(y) sd(y, na.rm = TRUE))
	expect_error(suppressMessages(ame(Y[[1]], R = 0, family = "poisson", burn = 10, nscan = 20, odens = 1, chains = 1, verbose = FALSE, custom_gof = cg)),
		"more than once", class = "lame_bad_argument")
	cf = function(y) c(m = mean(y, na.rm = TRUE), m = sd(y, na.rm = TRUE))
	expect_error(suppressMessages(ame(Y[[1]], R = 0, family = "poisson", burn = 10, nscan = 20, odens = 1, chains = 1, verbose = FALSE, custom_gof = cf)),
		"more than once", class = "lame_bad_argument")
})
