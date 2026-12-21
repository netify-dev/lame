# the weight of a symmetric factor keeps the sign it starts with: the chain reaches the other sign only
# through zero. Two things could start it at the wrong sign, and the fit then missed the factor without a
# word (noise variance 1.2 where the truth is 1, the product correlated 0.5 with the truth and -0.6 on
# the dyads never observed):
# (1) the start read the fill of the cells without an outcome (level plus row and column means) as data,
#     so a block of dyads never observed, or 40% of dyads missing at random, outweighed the factor;
# (2) the chain started with its predictor at three times the level of the response, drew a noise
#     variance of the size of the squared level in its first sweep and its first factor against that offset

sym_panel = function(seed, lam, n = 18, tt = 4, level = 2) {
	set.seed(seed); rn = sprintf("a%02d", 1:n); tn = paste0("t", 1:tt)
	ae = rnorm(n, 0, .4); u = rnorm(n)
	Y = array(NA_real_, c(n, n, tt), dimnames = list(rn, rn, tn))
	for (t in 1:tt) {
		e = matrix(rnorm(n * n), n)
		y = level + outer(ae, ae, "+") + lam * outer(u, u) + (e + t(e)) / sqrt(2)
		diag(y) = NA
		Y[, , t] = y
	}
	list(Y = Y, truth = lam * outer(u, u))
}
# 40% of the dyads missing in every period, or the dyads between actors 1-5 and 6-10
sym_holes = function(Y, how, seed = 1) {
	n = dim(Y)[1]; gone = matrix(FALSE, n, n)
	if (how == "block") gone[1:5, 6:10] = TRUE else {
		set.seed(100 + seed); gone[upper.tri(gone)] = runif(n * (n - 1) / 2) < .4
	}
	gone = gone | t(gone)
	for (t in seq_len(dim(Y)[3])) { y = Y[, , t]; y[gone] = NA; Y[, , t] = y }
	Y
}
# the response as the samplers start it: a cell without an outcome at level plus row and column means
sym_filled = function(Y) {
	Z = Y
	for (t in seq_len(dim(Y)[3])) {
		z = Z[, , t]
		fill = mean(z, na.rm = TRUE) + outer(rowMeans(z, na.rm = TRUE), colMeans(z, na.rm = TRUE), "+")
		z[is.na(z)] = fill[is.na(z)]
		Z[, , t] = z
	}
	Z
}

test_that("the symmetric factor start reads the cells that hold an outcome", {
	sgn = function(st) sign(sum(st$U * st$V))
	start = lame:::.lame_signed_sym_start
	# a block of dyads never observed: the fill read as data gave a negative weight on every panel
	for (seed in c(1, 2, 3)) {
		Y = sym_holes(sym_panel(seed, .6)$Y, "block")
		expect_identical(sgn(start(sym_filled(Y), 1, seen = !is.na(Y))), 1, info = paste("block, panel", seed))
		expect_identical(sgn(start(sym_filled(Y), 1)), -1, info = paste("block, fill as data, panel", seed))
	}
	# dyads missing at random, a positive and a negative weight
	Y = sym_holes(sym_panel(7, .6)$Y, "random", 7)
	expect_identical(sgn(start(sym_filled(Y), 1, seen = !is.na(Y))), 1)
	expect_identical(sgn(start(sym_filled(Y), 1)), -1)
	Y = sym_holes(sym_panel(3, -.6)$Y, "random", 3)
	expect_identical(sgn(start(sym_filled(Y), 1, seen = !is.na(Y))), -1)
	expect_identical(sgn(start(sym_filled(Y), 1)), 1)
	# a complete panel starts as before
	Y = sym_panel(4, .6)$Y
	expect_equal(start(sym_filled(Y), 1, seen = !is.na(Y)), start(sym_filled(Y), 1))
	# the residual is zero on the diagonal and where no period holds the cell
	Y = sym_holes(sym_panel(1, .6)$Y, "block")
	E0 = lame:::.lame_sym_start_residual(sym_filled(Y), !is.na(Y))
	expect_true(all(E0[1:5, 6:10] == 0) && all(diag(E0) == 0))
	expect_equal(E0, t(E0))
})

test_that("a symmetric rank-1 fit with missing dyads recovers its factor", {
	skip_on_cran()
	cases = list(
		list(seed = 1, lam = .6, how = "block"),
		list(seed = 1, lam = .6, how = "random"),
		list(seed = 3, lam = -.6, how = "random")
	)
	for (cs in cases) for (dyn in c(FALSE, TRUE)) {
		P = sym_panel(cs$seed, cs$lam)
		Y = sym_holes(P$Y, cs$how, cs$seed)
		f = suppressWarnings(suppressMessages(lame(Y, R = 1, family = "normal", symmetric = TRUE, dynamic_uv = dyn,
			chains = 1, nscan = 800, burn = 300, odens = 5, seed = 1, gof = FALSE, verbose = FALSE)))
		lab = paste(cs$how, "panel", cs$seed, if (dyn) "dynamic_uv" else "static")
		expect_identical(sign(unlist(f$L)[1]), sign(cs$lam), info = lab)
		pm = f$ULUPM; if (is.list(pm)) pm = simplify2array(pm)
		if (length(dim(pm)) == 2L) pm = array(pm, c(dim(pm), 1L))
		seen = upper.tri(P$truth) & !is.na(Y[, , 1])
		expect_gt(mean(apply(pm, 3, function(m) cor(m[seen], P$truth[seen]))), .7, label = lab)
		expect_lt(mean(f$VC[, "ve"]), 1.2, label = lab)
	}
})

test_that("a chain starts with its predictor at the level of the response", {
	skip_on_cran()
	first_ve = function(Y, ...) suppressWarnings(suppressMessages(lame(Y, family = "normal", nscan = 2, burn = 0, odens = 1,
		chains = 1, seed = 1, gof = FALSE, verbose = FALSE, ...)))$VC[1, "ve"]
	for (level in c(2, -6)) {
		set.seed(2); n = 16
		Y = array(NA_real_, c(n, n, 3), dimnames = list(sprintf("a%02d", 1:n), sprintf("a%02d", 1:n), paste0("t", 1:3)))
		for (t in 1:3) { y = level + outer(rnorm(n, 0, .4), rnorm(n, 0, .4), "+") + matrix(rnorm(n * n), n); diag(y) = NA; Y[, , t] = y }
		# the noise variance of the first sweep is of the size of the truth (1), not of the squared level (18 and 138)
		expect_lt(first_ve(Y, R = 0), 4)
		expect_lt(first_ve(Y, R = 0, rvar = FALSE), 4)
		expect_lt(first_ve(Y, R = 0, dynamic_ab = TRUE), 4)
		Ys = Y; for (t in 1:3) Ys[, , t] = (Y[, , t] + t(Y[, , t])) / 2
		expect_lt(first_ve(Ys, R = 1, symmetric = TRUE), 4)
		# without an intercept the effects carry the level, and the first coefficient is a covariate's
		expect_lt(first_ve(Y, R = 0, intercept = FALSE), 4)
		s0 = lame:::get_start_vals(NULL, Y, "normal", xP = 1, TRUE, TRUE, 0, intercept = FALSE)
		expect_lt(abs(s0$beta), 1)
		expect_equal(mean(s0$a) + mean(s0$b), mean(Y, na.rm = TRUE), tolerance = 1e-8)
		# with 40% of the cells missing the level is that of the cells that hold an outcome, and the
		# cells without one start at the additive fit, not at three times the level
		Ym = Y; set.seed(5); Ym[sample(length(Ym), .4 * length(Ym))] = NA
		s1 = lame:::get_start_vals(NULL, Ym, "normal", xP = 1, TRUE, TRUE, 0)
		expect_equal(s1$beta + mean(s1$a) + mean(s1$b), mean(Ym, na.rm = TRUE), tolerance = 1e-8)
		expect_lt(abs(mean(s1$Z[is.na(Ym)]) - level), 0.5)
		expect_lt(first_ve(Ym, R = 0), 4)
	}
})
