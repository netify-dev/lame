# a period without a single observed cell adds nothing to a fit: the estimates, the fitted values and the
# statistics a fit reports are those of the panel without the period. the laws here cover what a period
# of missing values used to move: the weight of the samplers' coefficient prior, the persistence and the
# scales of the dynamic fast route, the count of the periods in its coefficient prior, and the signal per
# loading of a latent product

panel = function(n, Tt, family, seed, uv = FALSE) {
	set.seed(seed); nm = sprintf("a%02d", 1:n)
	a = matrix(rnorm(n, 0, .6), n, Tt); b = matrix(rnorm(n, 0, .6), n, Tt)
	for (t in 2:Tt) { a[, t] = 0.8 * a[, t - 1] + rnorm(n, 0, .3); b[, t] = 0.8 * b[, t - 1] + rnorm(n, 0, .3) }
	U = matrix(rnorm(n * 2), n); V = matrix(rnorm(n * 2), n)
	X = lapply(1:Tt, function(t) array(rnorm(n * n), c(n, n, 1), dimnames = list(nm, nm, "x")))
	Y = lapply(1:Tt, function(t) {
		eta = 0.2 + 0.5 * X[[t]][, , 1] + 0.6 * outer(a[, t], b[, t], "+") + (if (uv) tcrossprod(U, V) else 0)
		y = if (family == "normal") eta + rnorm(n * n) else if (family == "binary") 1 * (eta + rnorm(n * n) > 0.5) else matrix(rpois(n * n, exp(pmin(eta * 0.5, 3))), n)
		diag(y) = NA; dimnames(y) = list(nm, nm); y
	})
	names(Y) = names(X) = paste0("t", 1:Tt)
	E = matrix(NA_real_, n, n, dimnames = list(nm, nm))
	list(Y = Y, X = X, trail = list(Y = c(Y, list(tz = E)), X = c(X, list(tz = X[[1]]))), lead = list(Y = c(list(t0 = E), Y), X = c(list(t0 = X[[1]]), X)))
}
ez_gap = function(f1, f2, periods) max(vapply(periods, function(k) max(abs(f1$EZ[[k]] - f2$EZ[[k]]), na.rm = TRUE), 0))

test_that("the coefficient prior of the samplers counts the periods that hold an observed cell", {
	set.seed(1); p = 3; nt = 4
	XX = array(0, c(p, p, nt)); for (t in 1:nt) XX[, , t] = crossprod(matrix(rnorm(40 * p), 40))
	seen = lame:::.lame_replicated_prior(XX[, , 1:3, drop = FALSE], 50, p, 3L)
	expect_equal(lame:::.lame_replicated_prior(XX, 50, p, nt, empty = c(FALSE, FALSE, FALSE, TRUE)), seen)
	expect_equal(lame:::.lame_replicated_prior(XX[, , c(4, 1, 2, 3)], 50, p, nt, empty = c(TRUE, FALSE, FALSE, FALSE)), seen)
	# a panel without such a period: every period, as before
	whole = apply(XX, 1:2, sum) / (nt * 50)
	expect_equal(lame:::.lame_replicated_prior(XX, 50, p, nt), whole)
	expect_equal(lame:::.lame_replicated_prior(XX, 50, p, nt, empty = rep(FALSE, nt)), whole)
	# a coefficient that only the period without data carries keeps a proper prior: that of the whole design
	XZ = XX; XZ[3, , 1:3] = 0; XZ[, 3, 1:3] = 0
	expect_equal(lame:::.lame_replicated_prior(XZ, 50, p, nt, empty = c(FALSE, FALSE, FALSE, TRUE)), apply(XZ, 1:2, sum) / (nt * 50))
	# the flag of a period: no observed cell off the diagonal
	y = matrix(NA_real_, 4, 4); d = y; diag(d) = 1; z = y; z[1, 2] = 0
	expect_identical(lame:::.lame_rho_empty_periods(list(y, d, z)), c(TRUE, TRUE, FALSE))
})

test_that("a dynamic fast fit is the same fit with a period of missing values before or after the panel", {
	skip_on_cran()
	for (family in c("normal", "binary")) for (arm in c("ab", "beta")) {
		d = panel(12, 4, family, seed = 500 + nchar(family) + nchar(arm))
		fit = function(Y, X, tol = NULL) lame(
			Y, Xdyad = X, family = family, R = 0, dynamic_ab = arm == "ab", dynamic_beta = arm == "beta",
			method = "als", verbose = FALSE, als_tol = tol, als_max_iter = if (is.null(tol)) 1000L else 20000L
		)
		tight = fit(d$Y, d$X, 1e-10)
		expect_true(tight$converged)
		rho = function(f) c(f$rho_ab, f$rho_beta)
		for (side in c("trail", "lead")) {
			more = fit(d[[side]]$Y, d[[side]]$X, 1e-10)
			# the period intercepts of a binary fit with moving effects are a random walk from a first state with a
			# proper prior, as in the sampler (a normal or count fit has a flat one): a period before the panel moves
			# the start of the walk one innovation back, which the data of 12 actors hold to 1e-4
			anchored = family == "binary" && arm == "ab" && side == "lead"
			expect_lt(ez_gap(tight, more, names(d$Y)), if (anchored) 5e-4 else 1e-6)
			expect_equal(rho(more), rho(tight), tolerance = if (anchored) 1e-4 else 1e-6)
			expect_equal(unname(more$VC[names(tight$VC)]), unname(tight$VC), tolerance = if (anchored) 1e-3 else 1e-5)
		}
		# at the default tolerance the fit stands within 5e-4 of the fit run to the end (it stopped up to 1.4e-2
		# away while a slow scale was still moving), and so do the fits of the longer panels
		plain = fit(d$Y, d$X)
		expect_true(plain$converged)
		expect_lt(ez_gap(plain, tight, names(d$Y)), 5e-4)
		expect_lt(ez_gap(fit(d$trail$Y, d$trail$X), tight, names(d$Y)), 5e-4)
	}
})

test_that("the signal of a latent product counts observed cells and the loadings the data reach", {
	obs = array(TRUE, c(4, 4, 3)); for (t in 1:3) diag(obs[, , t]) = FALSE
	# a complete one-mode panel: every cell in every period, the diagonal with them (the calibrated value)
	expect_equal(lame:::.ae_signal_periods(obs, TRUE), matrix(3, 4, 4))
	gone = obs; gone[, , 3] = FALSE
	expect_equal(lame:::.ae_signal_periods(gone, TRUE), matrix(2, 4, 4))
	# an actor away for a period: its cells, its diagonal included, count one period fewer
	away = obs; away[1, , 2] = FALSE; away[, 1, 2] = FALSE
	cnt = lame:::.ae_signal_periods(away, TRUE)
	expect_equal(cnt[1, ], rep(2, 4)); expect_equal(cnt[, 1], rep(2, 4)); expect_equal(cnt[2:4, 2:4], matrix(3, 3, 3))
	# a two-mode network has no diagonal: the cells observed
	two = array(TRUE, c(3, 3, 2)); two[2, 2, ] = FALSE
	expect_equal(lame:::.ae_signal_periods(two, FALSE)[2, 2], 0)
	skip_on_cran()
	# a static fast fit: the signal per loading of the panel with a period of missing values is the panel's
	d = panel(14, 3, "normal", seed = 77, uv = TRUE)
	f = lame(d$Y, Xdyad = d$X, family = "normal", R = 2, method = "als", verbose = FALSE)
	g = lame(d$trail$Y, Xdyad = d$trail$X, family = "normal", R = 2, method = "als", verbose = FALSE)
	expect_identical(f$R, 2L)
	info = function(z) z$eb$variational$information
	expect_equal(info(g)[["per_loading"]], info(f)[["per_loading"]], tolerance = 1e-4)
	expect_equal(g$VC, f$VC, tolerance = 1e-4)
	# half the cells missing: about half the signal of the same product, not all of it
	set.seed(3); h = d$Y; for (t in seq_along(h)) h[[t]][sample(length(h[[t]]), length(h[[t]]) %/% 2)] = NA
	fh = suppressMessages(suppressWarnings(lame(h, Xdyad = d$X, family = "normal", R = 2, method = "als", verbose = FALSE)))
	if (identical(fh$R, 2L)) {
		P = fh$UVPM; Pc = P - rowMeans(P) - rep(colMeans(P), each = nrow(P)) + mean(P)
		all_cells = length(h) * sum(Pc^2) / (fh$VC[["ve"]] * info(fh)[["loadings"]])
		expect_lt(info(fh)[["per_loading"]], 0.7 * all_cells)
	}
	# moving positions: one set of loadings for every period that holds data, so the period without data
	# leaves the signal per loading where it was (it was divided among one period more)
	b = panel(12, 4, "binary", seed = 505, uv = TRUE)
	fit_uv = function(Y, X) lame(Y, Xdyad = X, family = "binary", R = 2, dynamic_uv = TRUE, method = "als", verbose = FALSE)
	u = suppressMessages(suppressWarnings(fit_uv(b$Y, b$X))); v = suppressMessages(suppressWarnings(fit_uv(b$trail$Y, b$trail$X)))
	expect_identical(v$eb$information[["loadings"]], u$eb$information[["loadings"]])
	expect_equal(v$eb$information[["per_loading"]], u$eb$information[["per_loading"]], tolerance = 0.02)
	expect_identical(is.null(v$eb$product_weak), is.null(u$eb$product_weak))
})
