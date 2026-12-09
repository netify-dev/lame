# a symmetric panel with moving positions on two chains of the compiled core
skip_on_cran()

test_that('lame() fits a symmetric rho .9 panel with moving positions on two chains', {
	set.seed(9311)
	n = 20L; N = 4L; rho = 0.9
	rn = sprintf('a%02d', 1:n)
	U = array(0, c(n, 2, N))
	U[, , 1] = rnorm(2 * n, 0, 0.8)
	for (t in 2:N) U[, , t] = rho * U[, , t - 1] + sqrt(1 - rho^2) * rnorm(2 * n, 0, 0.8)
	Y = lapply(1:N, function(t) {
		e = matrix(rnorm(n * n), n)
		e[lower.tri(e)] = t(e)[lower.tri(e)]
		y = U[, , t] %*% diag(c(1, -1)) %*% t(U[, , t]) + 0.5 * e
		diag(y) = NA
		dimnames(y) = list(rn, rn)
		y
	})
	names(Y) = paste0('t', 1:N)
	f = suppressMessages(lame(
		Y,
		family = 'normal',
		R = 2L,
		symmetric = TRUE,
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
