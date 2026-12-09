skip_on_cran()

test_that('the rail of a Poisson fit bounds every drawn position', {
	skip_on_cran()
	p = dpmt_panel('dir')
	rl = dpmt_run(p, 'dir', list(uv_max_abs = 1.5), posterior_opts = list(save_UV = TRUE, thin_UV = 1L))
	expect_lte(max(abs(c(rl$U_draws, rl$V_draws))), 1.5)
})

test_that('the rail of a binary fit bounds every drawn position', {
	skip_on_cran()
	p = dpmt_panel('dir', binary = TRUE)
	rl = dpmt_run(
		p,
		'dir',
		list(uv_max_abs = 1.5),
		family = 'binary',
		posterior_opts = list(save_UV = TRUE, thin_UV = 1L)
	)
	expect_lte(max(abs(c(rl$U_draws, rl$V_draws))), 1.5)
})

test_that('two chains of a binary snap fit with a fixed reset scale agree on the resets', {
	skip_on_cran()
	# the panel of the convergence sweep's binary snap cell (seed 0) whose chains settled on 0.2 and 1.1 resets
	set.seed(185000)
	n = 25; N = 5; R = 2
	rn = sprintf('a%02d', 1:n)
	U = matrix(rnorm(n * R, 0, .8), n, R); V = matrix(rnorm(n * R, 0, .8), n, R)
	a0 = rnorm(n, 0, .3); b0 = rnorm(n, 0, .3)
	invisible(rnorm(2 * n))
	Y = vector('list', N)
	for (t in 1:N) {
		if (t > 1) {
			U = .9 * U + sqrt(1 - .81) * matrix(rnorm(n * R, 0, .8), n, R)
			V = .9 * V + sqrt(1 - .81) * matrix(rnorm(n * R, 0, .8), n, R)
		}
		eta = -.5 + outer(a0, rep(1, n)) + outer(rep(1, n), b0) + tcrossprod(U, V)
		invisible(rnorm(n * n + 2 * n))
		z = eta + matrix(rnorm(n * n), n, n)
		y = 1 * (z > 0); diag(y) = NA
		dimnames(y) = list(rn, rn)
		Y[[t]] = y
	}
	names(Y) = paste0('t', 1:N)
	pr = list(snap_kappa = 4)
	attr(pr, 'lame_chain_list') = TRUE
	fits = suppressWarnings(suppressMessages(lame(
		Y,
		family = 'binary',
		R = 2,
		dynamic_uv = TRUE,
		dynamic_uv_kind = 'snap',
		prior = pr,
		burn = 500,
		nscan = 2000,
		odens = 20,
		seed = 6886,
		chains = 2,
		cores = 1,
		verbose = FALSE,
		plot = FALSE
	)))
	expect_length(fits, 2L)
	# the fit runs on the compiled core
	resets = vapply(fits, function(f) sum(f$snap_prob[, -1]) + sum(f$snap_prob_v[, -1]), numeric(1))
	# settled chains differ by less than 0.8
	expect_lt(abs(resets[1] - resets[2]), .8)
})
