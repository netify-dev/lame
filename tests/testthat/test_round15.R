# round 15: findings of the fifth review (simulation-based calibration, help against code)

test_that("a directed rank-one chain with moving positions leaves a sign-flipped run of periods (R162)", {
	skip_on_cran()
	# replicate 63 of the calibration run: the chain of seed 63 sat with periods 1-2 mirrored against 3-5
	# (rho_uv 0.30 against 0.70 from every other seed) for 40,000 sweeps
	riw = function(shape, rate) 1 / rgamma(1, shape, rate)
	rtn = function(m, s, lo, hi) { repeat { x = rnorm(1, m, s); if (x > lo && x < hi) return(x) } }
	rdyad = function(n, ve, rho) { E = matrix(0, n, n); for (i in 1:(n - 1)) for (j in (i + 1):n) { z = rnorm(2); E[i, j] = z[1]; E[j, i] = rho * z[1] + sqrt(1 - rho^2) * z[2] }; sqrt(ve) * E }
	set.seed(1e5 + 63); n = 10; TT = 5; nm = sprintf("a%02d", 1:n)
	ruv = abs(rtn(.5, .3, -.99, .99)); w = riw(3, 2)
	path = function() { d = numeric(TT); d[1] = rnorm(1, 0, sqrt(w)); for (t in 2:TT) d[t] = ruv * d[t - 1] + rnorm(1, 0, sqrt(w * (1 - ruv^2))); d }
	U = t(replicate(n, path())); V = t(replicate(n, path())); ve = riw(.5, .5); rho = runif(1, -1, 1)
	Y = lapply(1:TT, function(t) { z = outer(U[, t], V[, t]) + rdyad(n, ve, rho); diag(z) = NA; dimnames(z) = list(nm, nm); z })
	pr = list(s20 = 1, rho_uv_mean = .5, rho_uv_sd = .3, uv_var_shape = 3, uv_var_scale = 2)
	fit = suppressWarnings(suppressMessages(lame(Y, intercept = FALSE, rvar = FALSE, cvar = FALSE, R = 1, dynamic_uv = TRUE, prior = pr,
		nscan = 3000, burn = 1000, odens = 20, chains = 1, gof = FALSE, seed = 63, verbose = FALSE,
		posterior_opts = posterior_options(save_UV = TRUE, thin_UV = 1))))
	junc = function(D) rowMeans(apply(D, 3, function(P) colSums(P[, -1, drop = FALSE] * P[, -TT, drop = FALSE])))
	expect_true(all(junc(fit$U_draws[, 1, , ]) > 0))
	expect_gt(mean(fit$rho_uv), 0.5)
	expect_gt(fit$uv_split_move[["visits"]], 0)
})

test_that("a switch of posterior_opts that is not TRUE or FALSE is refused", {
	set.seed(2); y = matrix(rnorm(64), 8); diag(y) = NA
	expect_error(posterior_options(save_UV = "yes"))
	expect_error(posterior_options(save_ab = NA))
	for (bad in list("yes", 1, NA)) {
		expect_error(ame(y, R = 1, nscan = 20, burn = 5, odens = 5, verbose = FALSE, gof = FALSE, chains = 1, posterior_opts = list(save_UV = bad)), class = "lame_bad_argument")
		expect_error(lame(list(y, y), R = 0, nscan = 20, burn = 5, odens = 5, verbose = FALSE, gof = FALSE, chains = 1, posterior_opts = list(save_ab = bad)), class = "lame_bad_argument")
	}
})

test_that("procrustes_align() says what it takes when given a matrix, or positions of different periods", {
	expect_error(procrustes_align(matrix(1:4, 2)), class = "lame_bad_argument")
	expect_error(procrustes_align(matrix(1:4, 2), matrix(1:6, 3)), class = "lame_bad_argument")
	set.seed(1)
	expect_error(procrustes_align(U = array(rnorm(20), c(5, 2, 2)), V = array(rnorm(18), c(3, 2, 3))), class = "lame_bad_argument")
})
