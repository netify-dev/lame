# two-mode positions: gauge, size, scale and path draws keep the slow directions mixing

test_that("static two-mode positions mix the norm of G", {
	skip_on_cran()
	set.seed(3)
	nA = 15
	nB = 20
	U = matrix(rnorm(nA * 2), nA)
	V = matrix(rnorm(nB * 2), nB)
	eta = 0.2 + 0.6 * U %*% diag(c(1, 0.6)) %*% t(V)
	Y = matrix(rpois(nA * nB, exp(eta)), nA, nB, dimnames = list(paste0("r", 1:nA), paste0("c", 1:nB)))
	fit = ame(
		Y,
		family = "poisson",
		mode = "bipartite",
		R = 2,
		burn = 500,
		nscan = 5000,
		odens = 5,
		verbose = FALSE,
		seed = 1
	)
	g_norm = apply(fit$G_samples, 3, function(m) sqrt(sum(m^2)))
	# effective draws per draw of the size of G
	expect_gt(coda::effectiveSize(g_norm) / length(g_norm), 0.25)
})

test_that("binary two-mode moving positions mix the size of each period's product", {
	skip_on_cran()
	set.seed(5)
	nA = 14
	nB = 18
	TT = 5
	u = matrix(rnorm(nA), nA)
	v = matrix(rnorm(nB), nB)
	Y = vector("list", TT)
	for (t in 1:TT) {
		u = 0.9 * u + sqrt(0.19) * rnorm(nA)
		v = 0.9 * v + sqrt(0.19) * rnorm(nB)
		Y[[t]] = matrix(
			1 * (-0.6 + 1.5 * u %*% t(v) + rnorm(nA * nB) > 0),
			nA,
			nB,
			dimnames = list(paste0("r", 1:nA), paste0("c", 1:nB))
		)
	}
	names(Y) = paste0("t", 1:TT)
	fit = lame(
		Y,
		family = "binary",
		mode = "bipartite",
		R = 1,
		dynamic_uv = TRUE,
		burn = 500,
		nscan = 5000,
		odens = 5,
		verbose = FALSE,
		seed = 1,
		chains = 2
	)
	r = fit$rhat
	ess = r$ess[grepl("^uv_rms", r$parameter)]
	expect_length(ess, TT)
	# the slowest period keeps enough effective draws
	expect_gt(min(ess), 60)
	expect_true(fit$auto_extend$settled)
	expect_equal(fit$auto_extend$extensions, 0L)
})
