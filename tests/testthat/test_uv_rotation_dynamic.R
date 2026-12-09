# a rank-two snap fit of moving positions: its reports, monitoring and plots
skip_on_cran()

urd_uni = function(n = 10L, N = 3L, seed = 1, R = 2L, sd = 1, noise = 1) {
	set.seed(seed)
	nm = sprintf('a%02d', seq_len(n))
	U = matrix(rnorm(n * R, 0, sd), n)
	V = matrix(rnorm(n * R, 0, sd), n)
	Y = vector('list', N)
	for (t in seq_len(N)) {
		if (t > 1) {
			U = 0.9 * U + sqrt(0.19) * matrix(rnorm(n * R, 0, sd), n)
			V = 0.9 * V + sqrt(0.19) * matrix(rnorm(n * R, 0, sd), n)
		}
		y = U %*% t(V) + matrix(rnorm(n * n, 0, noise), n)
		diag(y) = NA
		dimnames(y) = list(nm, nm)
		Y[[t]] = y
	}
	names(Y) = paste0('p', seq_len(N))
	Y
}
urd_fit = function(Y, ..., prior = list(), burn = 20, nscan = 60, R = 2L, odens = 1, seed = 5) {
	suppressWarnings(suppressMessages(lame(
		Y = Y,
		R = R,
		dynamic_uv = TRUE,
		burn = burn,
		nscan = nscan,
		odens = odens,
		seed = seed,
		verbose = FALSE,
		gof = FALSE,
		plot = FALSE,
		prior = prior,
		...
	)))
}

test_that('a rank-two snap fit reports, monitors and plots rho_uv, sigma_uv and pi_snap', {
	Y = urd_uni(12L, 4L, seed = 5, sd = 0.8, noise = 0.5)
	f = urd_fit(
		Y,
		dynamic_uv_kind = 'snap',
		chains = 2,
		burn = 100,
		nscan = 600,
		odens = 10,
		# a persistent 4-period panel, fitted under a prior that says so
		prior = list(snap_kappa = 4, rho_uv_mean = 0.9, rho_uv_sd = 0.1)
	)
	hyper = c('rho_uv', 'sigma_uv', 'pi_snap')
	s = summary(f)
	expect_equal(s$rho_uv, mean(f$rho_uv))
	expect_equal(s$sigma_uv, mean(f$sigma_uv))
	expect_equal(s$pi_snap, mean(f$pi_snap))
	out = gsub('\\s+', ' ', paste(capture.output(print(s)), collapse = ' '))
	expect_false(grepl('not reported', out))
	# the two-chain gate monitors the three
	expect_true(all(hyper %in% f$rhat$parameter))
	expect_true(all(f$rhat$rhat[f$rhat$parameter %in% hyper] < 1.05))
	expect_true(all(hyper %in% colnames(lame:::.lame_gate_series(f))))
	p = trace_plot(f, params = 'dynamic')
	d = if (inherits(p, 'patchwork')) p[[1]]$data else p$data
	expect_setequal(
		unique(as.character(d$parameter)),
		c('Position persistence (rho_uv)', 'Position innovation (sigma_uv)', 'Position reset rate (pi_snap)')
	)
})
