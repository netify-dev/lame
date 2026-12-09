# covariance prior of the multiplicative effects: the sampler multiplies prior$Suv0 by kappa0

test_that("binary R=1 latent factors do not collapse across seeds", {
	skip_on_cran()
	sim = function(seed, n = 50, mu = -2, beta = 1, gamma = 1) {
		set.seed(seed)
		xw = matrix(rnorm(n * 2), n, 2)
		X = tcrossprod(xw[, 1])
		W = tcrossprod(xw[, 2])
		Y = 1 * (mu + beta * X + gamma * W + matrix(rnorm(n * n), n, n) > 0)
		list(Y = Y, X = X, W = W)
	}
	for (s in c(3, 5, 9)) {
		d = sim(s)
		fit = suppressMessages(
			ame(
				d$Y,
				d$X,
				R = 1,
				rvar = FALSE,
				cvar = FALSE,
				dcor = FALSE,
				family = "binary",
				verbose = FALSE,
				plot = FALSE,
				nscan = 800,
				burn = 200,
				odens = 10
			)
		)
		expect_gt(sd(as.matrix(fit$U)), 0.3)
		uv = tcrossprod(as.matrix(fit$U), as.matrix(fit$V))
		expect_gt(cor(c(d$W), c(uv)), 0.5)
	}
})

