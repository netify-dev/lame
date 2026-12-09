# moving positions of directed and bipartite fits: non-centred draw and joint hamiltonian step

# effective draws per 1,000 sweeps of a stored series
jm_ess_k = function(x, sweeps) posterior::ess_basic(matrix(x, ncol = 1)) / sweeps * 1000

test_that('the persistence of the moving positions of the YX_bin_list fit mixes', {
	skip_on_cran()
	skip_if_not_installed('posterior')
	data(YX_bin_list, package = 'lame')
	Y = lapply(YX_bin_list$Y, function(y) 1 * (y > 0))
	fit = suppressWarnings(lame(
		Y,
		Xdyad = YX_bin_list$X,
		R = 2,
		family = 'binary',
		dynamic_uv = TRUE,
		burn = 500,
		nscan = 12000,
		odens = 5,
		seed = 3,
		chains = 1,
		verbose = FALSE,
		gof = FALSE,
		plot = FALSE,
		prior = list(chain_extensions = 0L)
	))
	expect_true(all(is.finite(fit$rho_uv)))
	# effective draws of the persistence per 1,000 sweeps
	expect_gt(jm_ess_k(as.numeric(fit$rho_uv), 12000), 2)
})

test_that('moving effects and positions keep centred, finite draws in every family and both modes', {
	skip_on_cran()
	set.seed(21)
	n = 12L; nB = 9L; N = 4L
	panel = function(two, family) {
		nc = if (two) nB else n
		cn = if (two) sprintf('c%02d', 1:nc) else sprintf('a%02d', 1:n)
		lapply(seq_len(N), function(t) {
			eta = matrix(rnorm(n * nc, 0, .7), n, nc)
			y = switch(
				family,
				normal = eta + rnorm(n * nc),
				binary = 1 * (eta + rnorm(n * nc) > 0),
				poisson = matrix(rpois(n * nc, exp(eta / 2)), n, nc),
				ordinal = matrix(findInterval(eta + rnorm(n * nc), c(-.5, .5)), n, nc)
			)
			if (!two) diag(y) = NA
			dimnames(y) = list(sprintf('a%02d', 1:n), cn)
			y
		})
	}
	xr = lapply(seq_len(N), function(t) matrix(rnorm(n), n, 1, dimnames = list(sprintf('a%02d', 1:n), 'x')))
	for (two in c(FALSE, TRUE)) for (family in c('normal', 'binary', 'poisson', 'ordinal')) {
		args = list(
			panel(two, family),
			Xrow = xr,
			family = family,
			dynamic_uv = TRUE,
			dynamic_ab = TRUE,
			burn = 20,
			nscan = 60,
			odens = 2,
			seed = 4,
			chains = 1,
			verbose = FALSE,
			gof = FALSE,
			plot = FALSE,
			prior = list(chain_extensions = 0L)
		)
		if (two) args = c(args, list(mode = 'bipartite', R_row = 1L, R_col = 1L)) else args = c(args, list(R = 1L))
		fit = suppressWarnings(do.call(lame, args))
		expect_true(all(is.finite(fit$BETA)), info = paste(two, family))
		expect_true(all(is.finite(fit$rho_uv)), info = paste(two, family))
		if (family != 'ordinal') expect_lt(max(abs(colSums(fit$a_dynamic))), 1e-8)
	}
})
