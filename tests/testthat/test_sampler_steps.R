# Truth-known checks of the sampler's steps: every expectation compares a reported number with a value
# known without the sampler (the simulation truth, a closed form, the prior a sampler must return when the
# data carry no information, or an exact posterior computed by quadrature). Trailing comments give the value
# seen and the value the same expectation gave when the step it is aimed at was broken on purpose.

inside = function(label, x, lo, hi) {
	expect_gt(x, lo, label = label)
	expect_lt(x, hi, label = label)
}
nm = function(n, p = "a") sprintf("%s%02d", p, seq_len(n))
# data that carry no information: noise of sd 1000 under a fixed prior scale s20 = 1e6, so the posterior
# of everything else is its prior
noise_panel = function(n, TT, seed) {
	set.seed(seed)
	y = lapply(seq_len(TT), function(t) { z = matrix(rnorm(n * n, 0, 1000), n); diag(z) = NA; dimnames(z) = list(nm(n), nm(n)); z })
	names(y) = paste0("p", seq_len(TT))
	y
}
# mean of N(m, s) truncated to (lo, hi)
tn_mean = function(m, s, lo, hi) { a = (lo - m) / s; b = (hi - m) / s; m + s * (dnorm(a) - dnorm(b)) / (pnorm(b) - pnorm(a)) }
# a pair of directed errors with correlation rho and variance ve
dyad_err = function(n, ve, rho) {
	e1 = matrix(rnorm(n * n), n); e2 = matrix(rnorm(n * n), n)
	E = e1; E[lower.tri(E)] = rho * t(e1)[lower.tri(E)] + sqrt(1 - rho^2) * e2[lower.tri(E)]
	sqrt(ve) * E
}

test_that("residual variance: the posterior mean is the closed form (SS + s20) / (N - 1)", {
	skip_on_cran()
	set.seed(101); n = 5; y = matrix(rnorm(n * n, 0, 2), n); diag(y) = NA; dimnames(y) = list(nm(n), nm(n))
	f = ame(y, intercept = FALSE, rvar = FALSE, cvar = FALSE, dcor = FALSE, prior = list(s20 = 1),
		nscan = 20000, burn = 100, odens = 5, chains = 1, verbose = FALSE, gof = FALSE, seed = 1)
	N = sum(!is.na(y)); exact = (sum(y^2, na.rm = TRUE) + 1) / (N - 1)   # ve | y ~ IG((N + 1) / 2, (SS + 1) / 2)
	inside("ve / closed form", mean(f$VC[, "ve"]) / exact, 0.96, 1.04) # seen 1.007 / broken 0.910
})

test_that("additive effects: the posterior covariance of sender and receiver effects has the sign and size of the truth", {
	skip_on_cran()
	set.seed(102); n = 40
	ab = matrix(rnorm(2 * n), n) %*% chol(matrix(c(1, .8, .8, 1), 2))
	x = matrix(rnorm(n * n), n, dimnames = list(nm(n), nm(n)))
	y = 1 + x + outer(ab[, 1], ab[, 2], "+") + dyad_err(n, .25, .5); diag(y) = NA; dimnames(y) = list(nm(n), nm(n))
	f = ame(y, Xdyad = x, nscan = 4000, burn = 500, odens = 10, chains = 1, verbose = FALSE, gof = FALSE, seed = 2)
	inside("cab - cov(a, b) of the truth", mean(f$VC[, "cab"]) - cov(ab[, 1], ab[, 2]), -0.3, 0.3) # seen -0.06 / broken -2.2
})

test_that("static positions with no information return the prior mean of u_i v_i", {
	skip_on_cran()
	y = noise_panel(10, 1, 103)[[1]]
	S0 = matrix(c(1, .7, .7, 1), 2)
	f = ame(y, R = 1, intercept = FALSE, rvar = FALSE, cvar = FALSE, dcor = FALSE, prior = list(s20 = 1e6, Suv0 = S0, kappa0 = 8),
		nscan = 20000, burn = 1000, odens = 10, chains = 1, verbose = FALSE, gof = FALSE, seed = 3, posterior_opts = list(save_UV = TRUE))
	# E[u_i v_i] = E[Suv12] = kappa0 Suv0[1, 2] / (kappa0 - 2R - 1) = 1.12
	inside("mean u_i v_i, prior only", mean(f$U_samples[, 1, ] * f$V_samples[, 1, ]), 0.75, 1.5) # seen 1.141 / broken -0.23
})

test_that("moving positions with no information return the prior of w, the reset rate and the local scales", {
	skip_on_cran()
	y = noise_panel(8, 5, 104)
	pr = list(s20 = 1e6, rho_uv_mean = .5, rho_uv_sd = .3, uv_var_shape = 3, uv_var_scale = 2)
	for (kind in c("snap", "t")) {
		f = lame(y, R = 1, intercept = FALSE, rvar = FALSE, cvar = FALSE, dcor = FALSE, dynamic_uv = TRUE, dynamic_uv_kind = kind, prior = pr,
			nscan = 20000, burn = 1000, odens = 10, chains = 1, verbose = FALSE, gof = FALSE, seed = 4,
			posterior_opts = list(save_UV_draws = (kind == "t")))
		w = f$sigma_uv^2 / (1 - f$rho_uv^2)
		# w ~ IG(3, 2): E[1 / w] = 1.5
		inside(sprintf("E[1/w], prior only, kind %s", kind), mean(1 / w), 1.3, 1.7) # seen 1.498 (snap), 1.496 (t)
		if (kind == "snap") inside("mean pi_snap, prior only: Beta(1, 9) mean 0.1", mean(f$pi_snap), 0.07, 0.13) # seen 0.0985 / broken 0.06
		if (kind == "t") {
			# first positions over sqrt(w): lam ~ Gamma(nu/2, nu/2), so a Student t with nu = 4 (default t_nu);
			# median |t_4| = qt(0.75, 4) = 0.741 (Gamma((nu - R)/2, nu/2) would give 1.155 * qt(0.75, 3) = 0.883)
			z = c(sweep(f$U_draws[, 1, 1, ], 2, sqrt(w), "/"), sweep(f$V_draws[, 1, 1, ], 2, sqrt(w), "/"))
			inside("median |u_i1| / sqrt(w), prior only, kind t: qt(.75, 4)", median(abs(z)) - qt(.75, 4), -0.06, 0.06) # seen 0.741 - qt = -0.000 / broken 0.893 - qt = +0.152
		}
	}
})

test_that("moving coefficients with no information return the prior of rho_beta, sigma_beta and the long-run means", {
	skip_on_cran()
	n = 10; TT = 5; y = noise_panel(n, TT, 105)
	set.seed(205)
	X = lapply(seq_len(TT), function(t) array(rnorm(n * n * 3), c(n, n, 3), dimnames = list(nm(n), nm(n), c("x1", "x2", "x3"))))
	X = lapply(X, function(a) { for (k in 1:3) diag(a[, , k]) = 0; a }); names(X) = names(y)
	g = 90
	f = lame(y, Xdyad = X, intercept = FALSE, rvar = FALSE, cvar = FALSE, dcor = FALSE, dynamic_beta = TRUE, g = g,
		prior = list(s20 = 1e6, rho_beta_mean = .5, rho_beta_sd = .3, sigma_beta_shape = 3, sigma_beta_scale = 1),
		nscan = 30000, burn = 1000, odens = 10, chains = 1, verbose = FALSE, gof = FALSE, seed = 5)
	inside("mean rho_beta - truncated-normal prior mean", mean(f$RHO_BETA[, 1]) - tn_mean(.5, .3, 0, .999), -0.04, 0.04) # seen -0.006 / broken +0.42
	inside("E[1/sigma_beta^2], prior IG(3, 1): 3", mean(1 / f$SIGMA_BETA[, 1]^2), 2.6, 3.4) # seen 2.98 / broken 2.44
	# the long-run means: the marginal of the panel prior, precision sum_t X_t'X_t / (T g) (?lame, dynamic_beta)
	XX = Reduce(`+`, lapply(X, function(a) { m = matrix(a, n * n); crossprod(m) }))
	v0 = diag(solve(XX / (TT * g)))
	inside("var(mu_beta) / prior variance", mean(apply(f$MU_BETA, 2, var) / v0), 0.7, 1.4) # seen 0.995 / broken 0.10
})

test_that("moving effects with no information return the prior of rho_ab and of the intercept path's sd", {
	skip_on_cran()
	y = noise_panel(10, 5, 106)
	f = lame(y, dynamic_ab = TRUE, dcor = FALSE,
		prior = list(s20 = 1e6, rho_ab_mean = .5, rho_ab_sd = .3, sigma_ab_shape = 3, sigma_ab_scale = 1, ab_var_cap = Inf,
			sigma_beta_shape = 3, sigma_beta_scale = 1),
		nscan = 30000, burn = 1000, odens = 10, chains = 1, verbose = FALSE, gof = FALSE, seed = 6)
	inside("mean rho_ab - truncated-normal prior mean", mean(f$rho_ab) - tn_mean(.5, .3, -.99, .99), -0.05, 0.05) # seen -0.002 / broken +0.52
	inside("E[1/sigma_b0^2], prior IG(3, 1): 3", mean(1 / f$SIGMA_BETA[, 1]^2), 2.6, 3.4) # seen 3.007 / broken 3.51
})

test_that("posterior predictive replicates carry the dyadic correlation of the truth", {
	skip_on_cran()
	set.seed(107); n = 30
	y = dyad_err(n, 1, .7); diag(y) = NA; dimnames(y) = list(nm(n), nm(n))
	f = ame(y, rvar = FALSE, cvar = FALSE, nscan = 2000, burn = 200, odens = 10, chains = 1, verbose = FALSE, gof = TRUE, seed = 7)
	inside("mean replicated dyad.dep - true rho 0.7", mean(f$GOF[-1, "dyad.dep"]) - .7, -0.1, 0.1) # seen -0.021 / broken -1.4
})

test_that("moving coefficients under correlated dyads: posterior sd per period is the GLS sd", {
	skip_on_cran()
	set.seed(108); n = 15; TT = 4; bt = c(0, 4, -4, 2)
	X = lapply(seq_len(TT), function(t) { x = matrix(rnorm(n * n), n); x = (x + t(x)) / sqrt(2); diag(x) = 0; array(x, c(n, n, 1), dimnames = list(nm(n), nm(n), "x")) })
	y = lapply(seq_len(TT), function(t) { z = bt[t] * X[[t]][, , 1] + dyad_err(n, 1, .8); diag(z) = NA; dimnames(z) = list(nm(n), nm(n)); z })
	names(X) = names(y) = paste0("p", seq_len(TT))
	f = lame(y, Xdyad = X, intercept = FALSE, rvar = FALSE, cvar = FALSE, dynamic_beta = TRUE,
		prior = list(sigma_beta_shape = 3, sigma_beta_scale = 300),
		nscan = 6000, burn = 500, odens = 5, chains = 1, verbose = FALSE, gof = FALSE, seed = 8)
	# symmetric x: a pair carries 2 x^2 / (ve (1 + rho)) of information, ve = 1 and rho = 0.8 the truth
	gls = vapply(X, function(a) sqrt((1 + .8) / (2 * sum(a[, , 1][upper.tri(a[, , 1])]^2))), 0)
	inside("posterior sd / GLS sd, mean over periods", mean(apply(f$BETA[, 1, ], 2, sd) / gls), 0.75, 1.35) # seen 1.122 / broken 0.43
})

test_that("two-mode product: the interaction matrix carries the scale of the response", {
	skip_on_cran()
	set.seed(109); nA = 15; nB = 12
	M = 10 * outer(rnorm(nA), rnorm(nB))
	y = M + matrix(rnorm(nA * nB), nA); dimnames(y) = list(nm(nA), nm(nB, "b"))
	f = ame(y, mode = "bipartite", R = 1, intercept = FALSE, rvar = FALSE, cvar = FALSE,
		nscan = 4000, burn = 500, odens = 10, chains = 1, verbose = FALSE, gof = FALSE, seed = 9)
	inside("fitted product on true product, slope", sum(f$UVPM * M) / sum(M^2), 0.9, 1.1) # seen 1.001 / broken -0.0000002
})

test_that("ordinal fit recovers the slope and the sender variance of the truth", {
	skip_on_cran()
	set.seed(110); n = 30
	a = rnorm(n); b = rnorm(n); x = matrix(rnorm(n * n), n, dimnames = list(nm(n), nm(n)))
	z = x + outer(a, b, "+") + matrix(rnorm(n * n), n)
	y = 1 + (z > -1) + (z > 0) + (z > 1); diag(y) = NA; dimnames(y) = list(nm(n), nm(n))
	f = ame(y, Xdyad = x, family = "ordinal", nscan = 4000, burn = 500, odens = 10, chains = 1, verbose = FALSE, gof = FALSE, seed = 10)
	inside("slope - 1", mean(f$BETA[, 1]) - 1, -0.3, 0.3) # seen -0.028
	inside("va / var(a) of the truth", mean(f$VC[, "va"]) / var(a), 0.6, 1.6) # seen 0.978 / broken 2.22
})

test_that("Poisson-lognormal with a large latent variance: ve matches the exact posterior", {
	skip_on_cran()
	n = 30; set.seed(3601); z = matrix(rnorm(n * n, 1, 6), n)
	y = matrix(rpois(n * n, exp(z)), n); diag(y) = NA; dimnames(y) = list(nm(n), nm(n))
	f = ame(y, family = "poisson", rvar = FALSE, cvar = FALSE, dcor = FALSE,
		nscan = 10000, burn = 2000, odens = 20, chains = 1, verbose = FALSE, gof = FALSE, seed = 1)
	# 36% zeros, counts up to 7e7; exact posterior by quadrature on a grid: ve 38.22 (sd 2.52), intercept 1.59 (R163:
	# a gaussian proposal for a cell left the wide left tail of the zero counts unvisited and gave 32.4 and 1.91)
	inside("ve - exact posterior mean 38.22", mean(f$VC[, "ve"]) - 38.22, -2.5, 2.5) # seen -0.26 / broken +851.6 (ratio of the wrong density), -11.0 (wrong scale)
	inside("intercept - exact posterior mean 1.59", mean(f$BETA[, 1]) - 1.59, -0.1, 0.1) # seen +0.01 / 1.4.4 +0.32
})
