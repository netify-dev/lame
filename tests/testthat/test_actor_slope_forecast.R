library(lame)

# h-step law of the actor slopes: mean rho^h theta_T, zero sum over actors, gap-aware variance

test_that("simulated slope forecasts follow the closed-form h-step law", {
	set.seed(5)
	n = 6L
	theta = c(0.9, -0.4, 0.3, -1.1, 0.5, -0.2)
	theta = theta - mean(theta)
	rho = 0.7
	sigma = 0.5
	nrep = 20000L
	for (gaps in list(c(1, 1), c(1, 2.5))) {
		sims = replicate(nrep, lame:::.lame_forecast_actor_path(theta, rho, sigma, gaps)[, 2L])
		dsum = sum(gaps)
		mu = rho^dsum * theta
		P = diag(n) - matrix(1 / n, n, n)
		v = sigma^2 * (rho^(2 * gaps[2L]) * (1 - rho^(2 * gaps[1L])) + (1 - rho^(2 * gaps[2L]))) / (1 - rho^2)
		Cm = v * P
		expect_lt(max(abs(colSums(sims))), 1e-12)
		se_mu = sqrt(diag(Cm) / nrep)
		expect_true(all(abs(rowMeans(sims) - mu) < 4 * se_mu))
		C_hat = stats::cov(t(sims))
		se_c = sqrt((outer(diag(Cm), diag(Cm)) + Cm^2) / nrep)
		expect_true(all(abs(C_hat - Cm) < 4 * se_c))
	}
})
