# independent prior draws and observation densities expose absolute numerical floors
skip_on_cran()

.gibbs_scale_z = function(draws, mean, covariance) {
	N = nrow(draws)
	se = sqrt((outer(diag(covariance), diag(covariance)) + covariance^2) / (N - 1))
	c(
		mean = max(abs(colMeans(draws) - mean) / sqrt(diag(covariance) / N)),
		covariance = max(abs(cov(draws) - covariance) / se)
	)
}

test_that("mixed positive actor scales remain supported in the actor kernel", {
	skip_on_cran()
	n = 3L; Sab = diag(c(1, 1e-12))
	ij = expand.grid(i = seq_len(n), j = seq_len(n))
	D = matrix(0, n * n, 2 * n)
	for (k in seq_len(nrow(ij))) D[k, c(ij$i[k], n + ij$j[k])] = 1
	S = solve(crossprod(D) + diag(rep(1 / diag(Sab), each = n)))
	set.seed(25914)
	z = t(replicate(4000, {
		x = suppressWarnings(rbeta_ab_fc(matrix(0, n, n), Sab, 0))
		c(x$a, x$b)
	}))
	expect_lt(max(.gibbs_scale_z(z, numeric(2 * n), S)), 6)
})

