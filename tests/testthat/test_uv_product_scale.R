# a bipartite Poisson panel with dynamic positions on two chains
skip_on_cran()

test_that('lame() runs a bipartite Poisson panel with dynamic positions on two chains', {
	set.seed(9231)
	nA = 12L; nB = 10L; N = 4L; rho = 0.9
	ar = function(m) {
		X = array(0, c(m, 2, N))
		X[, , 1] = rnorm(2 * m, 0, 0.6)
		for (t in 2:N) X[, , t] = rho * X[, , t - 1] + sqrt(1 - rho^2) * rnorm(2 * m, 0, 0.6)
		X
	}
	U = ar(nA); V = ar(nB)
	Y = lapply(1:N, function(t) {
		y = matrix(rpois(nA * nB, exp(U[, , t] %*% t(V[, , t]) + rnorm(nA * nB, 0, 0.3))), nA)
		dimnames(y) = list(sprintf('r%02d', 1:nA), sprintf('c%02d', 1:nB))
		y
	})
	names(Y) = paste0('t', 1:N)
	f = suppressMessages(lame(
		Y,
		family = 'poisson',
		mode = 'bipartite',
		R_row = 2L,
		R_col = 2L,
		dynamic_uv = TRUE,
		burn = 300,
		nscan = 1500,
		odens = 15,
		seed = 6886,
		verbose = FALSE,
		gof = FALSE,
		plot = FALSE,
		chains = 2,
		cores = 1
	))
	expect_s3_class(f, 'lame')
})
