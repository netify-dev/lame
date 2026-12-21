test_that("Poisson marginal log scores resolve broad latent variances", {
	for (v in c(4, 100, 1e4)) {
		for (y in c(0, 1, 3)) {
			eta = 4
			f = function(z) dpois(y, exp(eta + sqrt(v) * z)) * dnorm(z)
			oracle = log(sum(vapply(seq_len(4), function(j) {
				cuts = c(-Inf, -1, 0, 1, Inf)
				integrate(
					f,
					cuts[j],
					cuts[j + 1],
					rel.tol = 1e-11,
					abs.tol = 1e-12,
					subdivisions = 1000
				)$value
			}, 0.)))
			expect_lt(abs(lame:::.lame_pois_marginal_loglik(y, eta, v) - oracle), 1e-8)
		}
	}
})

test_that("large Poisson counts agree with an independent Gamma mixture identity", {
	for (y in c(1e4, 1e6, 1e12)) {
		eta = log(y) - .1; v = 4
		# p(y) = E[N(log(G); eta, v)]/y for G ~ Gamma(shape=y, rate=1).
		oracle = log(
			integrate(
				function(u) dnorm(log(qgamma(u, y)), eta, sqrt(v)),
				0,
				1,
				rel.tol = 1e-11,
				abs.tol = 1e-12,
				subdivisions = 1000
			)$value
		) - log(y)
		expect_lt(abs(lame:::.lame_pois_marginal_loglik(y, eta, v) - oracle), 1e-8)
	}
})

test_that("Poisson integration is deterministic and keeps positive tiny variance", {
	set.seed(473285)
	rng = .Random.seed
	for (v in c(1e-20, 1e-12)) {
		ans = lame:::.lame_pois_marginal_loglik(c(0, 1, 2), rep(log(2), 3), v)
		oracle = vapply(0:2, function(y) log(integrate(function(z) {
			dpois(y, 2 * exp(sqrt(v) * z)) * dnorm(z)
		}, -10, 10, rel.tol = 1e-12, abs.tol = 1e-13)$value), 0.)
		expect_equal(ans, oracle, tolerance = 1e-12)
	}
	expect_identical(.Random.seed, rng)
	expect_error(lame:::.lame_pois_marginal_loglik(1, 0, 0), "positive")
	expect_error(lame:::.lame_pois_marginal_loglik(.5, 0, 1), "integer")
})

# the log-likelihood of a count fit took the certified integral cell by cell (1.2 ms a cell: eleven minutes for
# 400 draws of a 20 x 16 panel of four periods, where the fit itself takes half a minute); the cells now go
# through two Gauss-Hermite rules at once and only those the rules disagree on take the certified integral
test_that("the vectorised count log-likelihood equals the certified integral", {
	set.seed(1); n = 1500
	ve = exp(runif(n, log(1e-3), log(25))); eta = runif(n, -8, 8)
	y = rpois(n, exp(pmin(eta + sqrt(ve) * rnorm(n), 9)))
	y[1:100] = 0; eta[101:200] = runif(100, 5, 9)
	# cell by cell over noise variances from 0.001 to 25
	for (g in split(seq_len(n), cut(ve, c(0, .01, .1, .5, 1, 2, 5, 25)))) {
		for (i in g[seq_len(min(length(g), 60))]) {
			ref = lame:::.lame_pois_marginal_loglik(y[i], eta[i], ve[i], certified = TRUE)
			expect_lt(abs(lame:::.lame_pois_marginal_loglik(y[i], eta[i], ve[i]) - ref), 5e-9)
		}
	}
	# a vector of cells at one variance, as the fits call it
	v = .7; many = lame:::.lame_pois_marginal_loglik(y, eta, v)
	one = vapply(seq_len(200), function(i) lame:::.lame_pois_marginal_loglik(y[i], eta[i], v, certified = TRUE), numeric(1))
	expect_true(all(is.finite(many)))
	expect_lt(max(abs(many[1:200] - one)), 1e-10)
	# the refusals of the certified integral stay
	expect_error(lame:::.lame_pois_marginal_loglik(1.5, 0, 1), "nonnegative integer counts")
	expect_error(lame:::.lame_pois_marginal_loglik(1, 0, -1), "finite positive observation variance")
})

test_that("wide-variance count cells are settled together, at the certified values and at a fraction of their cost", {
	# the cells the Gauss-Hermite rules leave open (noise variance above about 2) once took one adaptive
	# integral each: 2.4 s per stored draw of a 40-actor, 4-period fit with save_log_lik = TRUE
	set.seed(3); n = 1500
	for (v in c(3, 9, 25)) {
		eta = rnorm(n, 0, 2); y = rpois(n, exp(pmin(eta + sqrt(v) * rnorm(n), 9)))
		# processor time: the wall clock of a machine may step, and a loaded machine stretches it
		cpu = function(expr) sum(system.time(expr)[c("user.self", "sys.self")])
		t_cert = cpu(ref <- lame:::.lame_pois_marginal_loglik(y, eta, v, certified = TRUE))
		t_fast = cpu(fast <- lame:::.lame_pois_marginal_loglik(y, eta, v))
		expect_lt(max(abs(fast - ref)), 1e-9)
		expect_lt(t_fast, .3 * t_cert)
	}
})
