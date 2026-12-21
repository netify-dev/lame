# simulate(posterior = TRUE) of a fast fit: the linear predictor drawn from the fit's approximate
# posterior, then the noise; gof_plot() and gof() use these replicates

asp_data = function(family = "binary", n = 14, m = n, sym = FALSE, seed = 3) {
	set.seed(seed)
	u = rnorm(n); v = if (sym) u else rnorm(m)
	x = matrix(rnorm(n * m), n, m)
	if (sym) x = (x + t(x)) / 2
	eta = -0.3 + 0.5 * x + outer(rnorm(n, 0, 0.5), if (sym) rep(0, m) else rnorm(m, 0, 0.5), "+") + 0.7 * outer(u, v)
	e = matrix(rnorm(n * m), n, m)
	if (sym) e = (e + t(e)) / sqrt(2)
	y = switch(family, normal = eta + e, binary = 1 * (eta + e > 0), poisson = matrix(rpois(n * m, exp(0.5 * (eta + e))), n, m))
	if (sym) y[lower.tri(y)] = t(y)[lower.tri(y)]
	if (n == m) diag(y) = diag(x) = NA
	rn = sprintf("r%02d", seq_len(n)); cn = if (n == m) rn else sprintf("c%02d", seq_len(m))
	dimnames(y) = dimnames(x) = list(rn, cn)
	list(Y = y, X = x)
}
asp_fit = function(family = "binary", R = 1, kind = "directed") {
	d = asp_data(family, m = if (kind == "bipartite") 11 else 14, sym = kind == "symmetric")
	suppressWarnings(ame_als(d$Y, Xdyad = d$X, R = R, family = family, symmetric = kind == "symmetric",
		mode = if (kind == "bipartite") "bipartite" else "unipartite", verbose = FALSE))
}
# the draws of a posterior with every covariance set to zero
asp_zero = function(pd) {
	for (k in c("root", "U_root", "V_root", "F_root")) if (!is.null(pd[[k]])) pd[[k]][] = 0
	pd
}

test_that("with every posterior covariance at zero the draws give the replicates at the estimate", {
	fits = list(asp_fit("binary", 1, "directed"), asp_fit("normal", 1, "symmetric"), asp_fit("poisson", 1, "bipartite"), asp_fit("binary", 0, "directed"))
	for (f in fits) {
		pd = lame:::.ae_sim_posterior(f)
		expect_false(is.null(pd))
		# the replicates at the estimates themselves (a binary default draws from the fitted probabilities)
		set.seed(17); at_est = lame:::.ae_sim_replicates(f, 4L, plug_in = TRUE)
		set.seed(17); zero = lame:::.ae_sim_replicates(f, 4L, posterior = TRUE, draws = asp_zero(pd))
		expect_identical(zero$Y, at_est$Y)
		expect_identical(zero$method, "approximate posterior")
		# the default is the replicate at the estimate, unchanged
		expect_identical(simulate(f, nsim = 4, seed = 17), simulate(f, nsim = 4, seed = 17, posterior = FALSE))
		expect_null(simulate(f, nsim = 1, seed = 17)$method)
	}
})

test_that("the drawn predictor averages to the fitted one, with the variance predict() integrates over", {
	for (f in list(asp_fit("binary", 1, "directed"), asp_fit("normal", 1, "symmetric"), asp_fit("poisson", 1, "bipartite"))) {
		pd = lame:::.ae_sim_posterior(f)
		EZ = list(f$EZ[[1]])
		set.seed(5)
		B = 1500
		s1 = s2 = 0 * EZ[[1]]
		for (b in seq_len(B)) {
			d = lame:::.ae_sim_predictor_draw(pd, EZ)[[1]] - EZ[[1]]
			s1 = s1 + d; s2 = s2 + d^2
		}
		v = lame:::.ae_eb_predictive(f)$var[, , 1]
		cell = is.finite(EZ[[1]]) & v > 0
		z = (s1 / B)[cell] / sqrt(v[cell] / B)
		expect_lt(max(abs(z)), 5.5)
		ratio = ((s2 / B - (s1 / B)^2) / v)[cell]
		expect_gt(median(ratio), 0.9)
		expect_lt(median(ratio), 1.1)
	}
})

test_that("posterior = TRUE draws the replicates of every static kind and keeps their shape", {
	for (fam in c("normal", "binary", "poisson")) for (kind in c("directed", "symmetric", "bipartite")) for (R in c(0, 1)) {
		f = asp_fit(fam, R, kind)
		s = simulate(f, nsim = 3, seed = 2, posterior = TRUE)
		expect_identical(s$method, "approximate posterior")
		y = s$Y[[1]]
		expect_identical(dim(y), dim(f$Y)[1:2])
		off = if (kind == "bipartite") matrix(TRUE, nrow(y), ncol(y)) else row(y) != col(y)
		expect_true(all(is.finite(y[off])))
		if (fam == "binary") expect_true(all(y[off] %in% c(0, 1)))
		if (fam == "poisson") expect_true(all(y[off] >= 0 & y[off] == round(y[off])))
		if (kind == "symmetric") expect_identical(y, t(y))
		# the draws move the replicates away from those at the estimate
		expect_false(identical(s$Y, simulate(f, nsim = 3, seed = 2)$Y))
	}
	expect_error(simulate(asp_fit(), nsim = 1, posterior = NA), "posterior")
})

test_that("a longitudinal fit draws once for every period; a fit with moving effects stays at the estimate", {
	Yl = lapply(1:3, function(t) asp_data("binary", seed = 10 + t)$Y)
	names(Yl) = paste0("t", 1:3)
	f = suppressWarnings(lame_als(Yl, R = 1, family = "binary", verbose = FALSE))
	s = simulate(f, nsim = 2, seed = 4, posterior = TRUE)
	expect_identical(s$method, "approximate posterior")
	expect_length(s$Y[[1]], 3L)
	skip_on_cran()
	fd = suppressWarnings(lame(Yl, R = 0, family = "binary", method = "als", dynamic_ab = TRUE, verbose = FALSE))
	sd = simulate(fd, nsim = 2, seed = 4, posterior = TRUE)
	expect_identical(sd$method, "point estimate")
	expect_identical(sd$Y, simulate(fd, nsim = 2, seed = 4)$Y)
})

test_that("gof_plot() and gof() of a fast fit run silently on the drawn replicates", {
	f = asp_fit("binary", 1, "directed")
	expect_silent(p <- gof_plot(f, nsim = 12, seed = 1))
	expect_s3_class(p, "ggplot")
	expect_equal(nrow(p$data), 12L * 5L)
	expect_match(p$labels$subtitle, "approximate posterior")
	expect_silent(G <- gof(f, nsim = 12, verbose = FALSE))
	expect_identical(dim(G), c(13L, 5L))
	expect_identical(attr(G, "replication_method"), "approximate posterior")
	expect_true(all(is.finite(G)))
})
