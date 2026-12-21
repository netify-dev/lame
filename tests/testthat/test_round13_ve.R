# intervals of the noise variance and the dyadic correlation of a fast normal fit

test_that("every interval of a fast normal fit holds its estimate, at every rank", {
	skip_on_cran()
	data(YX_nrm)
	for (R in 0:2) {
		f = suppressMessages(ame(YX_nrm$Y, Xdyad = YX_nrm$X[, , 2:3], R = R, method = "als", verbose = FALSE))
		tb = summary(f)$VC_table
		ok = is.finite(tb[, 3])
		expect_true(all(tb[ok, 3] <= tb[ok, 1] & tb[ok, 1] <= tb[ok, 4]), info = paste("R", R))
		expect_true(all(tb[ok, 2] > 0), info = paste("R", R))
		# the sd of ve with rho estimated beside it: ve sqrt(2 (1 + rho^2) / (n - df)), df under the parameters
		n = sum(is.finite(YX_nrm$Y)); rho = f$VC[["rho"]]; ve = f$VC[["ve"]]
		expect_lt(f$eb$df_effective, length(f$coefficients) + 2 * nrow(YX_nrm$Y) + 2 * R * nrow(YX_nrm$Y))
		expect_equal(tb["ve", 2], ve * sqrt(2 * (1 + rho^2) / (n - f$eb$df_effective)), tolerance = 0.02)
	}
})

test_that("a weak product does not move the ve interval off the estimate when dyads are pairs", {
	skip_on_cran()
	set.seed(11); n = 30
	E = matrix(rnorm(n * n), n); e = matrix(0, n, n); up = upper.tri(e); low = lower.tri(e)
	e[up] = E[up]; mix = 0.6 * t(e) + sqrt(1 - 0.36) * matrix(rnorm(n * n), n); e[low] = mix[low]
	x = matrix(rnorm(n * n), n)
	Y = -0.5 + 0.8 * x + outer(rnorm(n, 0, 0.7), rnorm(n, 0, 0.7), "+") + e; diag(Y) = NA
	f = suppressMessages(ame(Y, Xdyad = x, R = 2, method = "als", verbose = FALSE))
	info = f$eb$variational$information
	expect_lt(info[["per_loading"]], info[["threshold"]])
	tb = summary(f)$VC_table
	expect_true(tb["ve", 3] < tb["ve", 1] && tb["ve", 1] < tb["ve", 4])
	expect_true(tb["ve", 3] < 1 && 1 < tb["ve", 4])
	expect_true(tb["rho", 3] < 0.6 && 0.6 < tb["rho", 4])
	# without dyadic correlation the weak fit reads the same residuals as before
	g = suppressMessages(ame(Y, Xdyad = x, R = 2, dcor = FALSE, method = "als", verbose = FALSE))
	tg = summary(g)$VC_table
	expect_true(tg["ve", 3] < tg["ve", 1] && tg["ve", 1] < tg["ve", 4])
})

test_that("the sd of rho of a fast normal fit carries the factor of the joint estimate with ve", {
	skip_on_cran()
	data(YX_nrm)
	f = suppressMessages(ame(YX_nrm$Y, Xdyad = YX_nrm$X[, , 2:3], R = 0, method = "als", verbose = FALSE))
	rho = f$VC[["rho"]]; P = sum(is.finite(YX_nrm$Y)) / 2
	# (1 - rho^2) / sqrt(pairs), the sd of the correlation of pairs with a common unknown variance
	expect_equal(summary(f)$VC_table["rho", 2], (1 - rho^2) / sqrt(P), tolerance = 0.1)
})

test_that("a normal dynamic fast fit reports rho and ve as estimated together", {
	skip_on_cran()
	set.seed(11); n = 14; nm = paste0("a", 1:n)
	Y = lapply(1:4, function(t) {
		E = matrix(rnorm(n * n), n); E = (E + 0.8 * t(E)) / sqrt(1.64)
		z = outer(rnorm(n, 0, 0.7), rnorm(n, 0, 0.5), "+") + E; diag(z) = NA; dimnames(z) = list(nm, nm); z
	})
	names(Y) = paste0("t", 1:4)
	f = suppressMessages(lame(Y, family = "normal", method = "als", dynamic_ab = TRUE, R = 0, verbose = FALSE))
	tb = summary(f)[["vc_table", exact = TRUE]]; rho = f$VC[["rho"]]; ve = f$VC[["ve"]]
	# rho: (1 - rho^2) / sqrt(pairs) were the effects known, more by the cells the fitted effects use up
	known = (1 - rho^2) / sqrt(f$eb$pair$n_pairs)
	expect_equal(sqrt(1 + rho^2) * f$eb$pair$sd, known, tolerance = 0.02)
	expect_gt(tb["rho", 2], 1.01 * known)
	expect_lt(tb["rho", 2], 1.3 * known)
	# the sd of ve cannot fall under what every cell of the panel would give were the mean known
	cells = sum(vapply(Y, function(z) sum(is.finite(z)), 1))
	floor_sd = ve * sqrt(2 * (1 + rho^2) / cells)
	expect_gt(tb["ve", 2], floor_sd)
	expect_lt(tb["ve", 2], 1.5 * floor_sd)
	for (v in c("rho", "ve")) expect_true(tb[v, 3] < tb[v, 1] && tb[v, 1] < tb[v, 4])
})

test_that("the bootstrap interval of rho and cab holds the estimate and widens with the level", {
	f = lame:::.ae_shift_interval; q = lame:::.ae_boot_quantile
	set.seed(3); x = tanh(rnorm(200, atanh(0.6), 0.08))
	# replicates that sit under the estimate: their quantiles miss it, the interval holds it
	p95 = c(0.025, 0.975); p80 = c(0.1, 0.9)
	i95 = f(x, 0.8, p95, z = TRUE); i80 = f(x, 0.8, p80, z = TRUE)
	expect_lt(q(x, p95)[2], 0.8)
	expect_true(i95[1] < 0.8 && 0.8 < i95[2] && i95[2] < 1)
	expect_true(i95[1] <= i80[1] && i80[2] <= i95[2])
	expect_true(i95[1] <= q(x, p95)[1] && q(x, p95)[2] <= i95[2])
	# replicates centred on the estimate: the percentile interval, to the asymmetry of the sample
	c95 = f(x, 0.6, p95, z = TRUE)
	expect_equal(c95, q(x, p95), tolerance = 0.05)
	# cab is read on its own scale and may be negative
	y = rnorm(200, -0.1, 0.05); k95 = f(y, 0.05, p95)
	expect_true(k95[1] < -0.1 && 0.05 < k95[2])
	expect_identical(f(c(NA_real_, NaN), 0.5, p95), c(NA_real_, NA_real_))
})
