# numerical failures in the samplers and methods are reported, not hidden

.fallback_bip_panel = function() {
	set.seed(11)
	lapply(1:3, function(t) {
		matrix(
			rnorm(8 * 6), 8, 6,
			dimnames = list(paste0('r', 1:8), paste0('c', 1:6))
		)
	})
}

# a non-finite state from the bipartite sampler is counted and stops the fit
test_that('a failed bipartite coefficient and effect draw is counted and stops the fit', {
	calls = 0L
	real = lame:::.ame_core_run
	local_mocked_bindings(
		.ame_core_run = function(dat, prior, init, ctl) {
			calls <<- calls + 1L
			out = real(dat, prior, init, ctl)
			out$health[['nonfinite_state']] = 1
			out
		},
		.package = 'lame'
	)
	e = expect_error(
		suppressWarnings(lame(
			.fallback_bip_panel(), R = 1, family = 'normal', mode = 'bipartite',
			burn = 10, nscan = 20, odens = 2, verbose = FALSE, gof = FALSE, seed = 5, chains = 1
		)),
		class = 'lame_sampler_failure'
	)
	expect_equal(calls, 1L)
	msg = gsub('[[:space:]]+', ' ', conditionMessage(e))
	expect_match(msg, 'non-finite in 1 of 30 sweeps')
	expect_match(msg, 'No fit is returned')
})

test_that('a custom GOF statistic that fails on the observed network stops gof() before any draw', {
	set.seed(15)
	Y = lapply(1:2, function(t) {
		y = matrix(rnorm(36), 6, 6, dimnames = list(paste0('a', 1:6), paste0('a', 1:6)))
		diag(y) = NA
		y
	})
	fit = lame(Y, R = 0, family = 'normal', burn = 5, nscan = 10, odens = 1, verbose = FALSE, gof = FALSE, seed = 3)
	expect_error(
		gof(fit, nsim = 3, verbose = FALSE, custom_gof = list(fine = function(Y) 1, bad = function(Y) stop('boom'))),
		'boom',
		class = 'lame_bad_argument'
	)
	expect_error(
		gof(fit, nsim = 3, verbose = FALSE, custom_gof = function(Y) Y),
		'returned',
		class = 'lame_bad_argument'
	)
	g = gof(fit, nsim = 3, verbose = FALSE, custom_gof = list(fine = function(Y) 1))
	G = if (is.list(g) && !is.null(g$GOF)) g$GOF else g
	if (is.list(G) && !is.matrix(G)) G = G[[1L]]
	expect_equal(unname(G['obs', 'fine']), 1)
})

test_that('a near-singular Matern-3/2 prior path keeps its covariance', {
	s = dynamic_beta_prior_summary(
		n_periods = 10, ndraws = 200, kind = 'matern32', matern32_length_scale = 1e6,
		sigma_shape = 50, sigma_scale = 50 * 1e8, seed = 1
	)
	tab = if (is.data.frame(s)) s else s$summary
	row = tab[grepl('first_diff', tab[[1L]]), , drop = FALSE]
	# white noise of sd about 1e4 gives first differences of that order; the kernel gives about 0.02
	expect_lt(max(abs(unlist(row[vapply(row, is.numeric, logical(1))]))), 10)
})

test_that('a checkpoint that cannot be written warns once and the run continues', {
	skip_on_cran()
	set.seed(16)
	Y = lapply(1:2, function(t) {
		y = matrix(rnorm(36), 6, 6, dimnames = list(paste0('a', 1:6), paste0('a', 1:6)))
		diag(y) = NA
		y
	})
	# every write fails
	local_mocked_bindings(.lame_write_whole = function(path, write) FALSE, .package = 'lame')
	path = tempfile(fileext = '.rds')
	n_warn = 0L
	fit = withCallingHandlers(
		lame(
			Y, R = 0, family = 'normal', burn = 5, nscan = 40, odens = 1, verbose = FALSE, gof = FALSE, seed = 3,
			checkpoint_path = path, checkpoint_every = 5
		),
		warning = function(cnd) {
			if (grepl('checkpoint could not be written', conditionMessage(cnd))) n_warn <<- n_warn + 1L
			invokeRestart('muffleWarning')
		}
	)
	expect_s3_class(fit, 'lame')
	expect_equal(n_warn, 1L)
})
