# binary probit scale: the switch, the records, and fits on a panel a covariate separates

# the switch and the fits

bso_panel = function(mode = 'dir', n = 8L, nt = 3L, seed = 3L, sep = FALSE) {
	set.seed(seed)
	bip = identical(mode, 'bip'); sym = identical(mode, 'sym')
	nr = n; nc = if (bip) 6L else n
	nmr = sprintf('a%02d', seq_len(nr)); nmc = if (bip) sprintf('b%02d', seq_len(nc)) else nmr
	X = Y = vector('list', nt)
	for (t in seq_len(nt)) {
		x1 = matrix(rnorm(nr * nc), nr, nc); x2 = matrix(rnorm(nr * nc), nr, nc)
		if (sym) { x1 = (x1 + t(x1)) / 2 * sqrt(2); x2 = (x2 + t(x2)) / 2 * sqrt(2) }
		y = if (sep) 1 * (x1 > 0.5) else 1 * (0.7 * x1 - 0.4 * x2 + outer(
			rnorm(nr, 0, .5),
			rnorm(nc, 0, .5),
			'+'
		) + matrix(rnorm(nr * nc), nr, nc) > 0)
		if (sym) y[lower.tri(y)] = t(y)[lower.tri(y)]
		dimnames(y) = list(nmr, nmc)
		if (!bip) diag(y) = NA
		X[[t]] = array(c(x1, x2), c(nr, nc, 2L), dimnames = list(nmr, nmc, c('x1', 'x2'))); Y[[t]] = y
	}
	names(Y) = names(X) = as.character(2000 + seq_len(nt))
	list(Y = Y, X = X)
}

bso_fit = function(
	mode = 'dir',
	nt = 3L,
	...,
	prior = list(),
	nscan = 40,
	burn = 10,
	sep = FALSE,
	n = 8L,
	dcor = identical(mode, 'dir')
) {
	dat = bso_panel(mode, nt = nt, sep = sep, n = n)
	bip = identical(mode, 'bip'); sym = identical(mode, 'sym')
	if (nt == 1L) {
		suppressWarnings(suppressMessages(do.call(
			ame,
			c(
				list(
					dat$Y[[1]],
					Xdyad = dat$X[[1]],
					family = 'binary',
					symmetric = sym,
					mode = if (bip) 'bipartite' else 'unipartite',
					dcor = dcor,
					burn = burn,
					nscan = nscan,
					odens = 1,
					seed = 5,
					verbose = FALSE,
					gof = FALSE,
					plot = FALSE,
					prior = prior
				),
				list(...)
			)
		)))
	} else {
		suppressWarnings(suppressMessages(do.call(
			lame,
			c(
				list(
					dat$Y,
					Xdyad = dat$X,
					family = 'binary',
					symmetric = sym,
					mode = if (bip) 'bipartite' else 'unipartite',
					dcor = dcor,
					burn = burn,
					nscan = nscan,
					odens = 1,
					seed = 5,
					verbose = FALSE,
					gof = FALSE,
					plot = FALSE,
					prior = prior
				),
				list(...)
			)
		)))
	}
}

test_that('binary_scale_move and binary_scale_every are validated', {
	expect_error(
		bso_fit('dir', 1L, prior = list(binary_scale_move = 1)),
		'binary_scale_move must be TRUE or FALSE',
		fixed = TRUE
	)
	expect_error(
		bso_fit('dir', 3L, prior = list(binary_scale_move = NA)),
		'binary_scale_move must be TRUE or FALSE',
		fixed = TRUE
	)
	expect_error(
		bso_fit('dir', 1L, prior = list(binary_scale_every = 0)),
		'binary_scale_every must be a positive whole number',
		fixed = TRUE
	)
	expect_error(
		bso_fit('bip', 3L, prior = list(binary_scale_every = 2.5)),
		'binary_scale_every must be a positive whole number',
		fixed = TRUE
	)
})

test_that('the move runs by default in every mode of ame() and lame(), is recorded, and the switch omits it', {
	skip_on_cran()
	for (cfg in list(
		list('dir', 1L),
		list('sym', 1L),
		list('bip', 1L),
		list('dir', 3L),
		list('sym', 3L),
		list('bip', 3L)
	)) {
		fit = bso_fit(cfg[[1]], cfg[[2]])
		expect_true(!is.null(fit$binary_scale_move))
		expect_equal(unname(fit$binary_scale_move[['visits']]), 10)
		expect_gt(fit$binary_scale_move[['moved']], 0)
		expect_true(all(is.finite(fit$BETA)) && all(is.finite(fit$VC)))
		off = bso_fit(cfg[[1]], cfg[[2]], prior = list(binary_scale_move = FALSE))
		expect_null(off$binary_scale_move)
		every = bso_fit(cfg[[1]], cfg[[2]], prior = list(binary_scale_every = 20))
		expect_equal(unname(every$binary_scale_move[['visits']]), 2)
	}
	# other families are untouched
	dat = simulate_test_network(n = 8, n_time = 3, family = 'normal', seed = 3)
	fn = suppressWarnings(
		suppressMessages(
			lame(
				dat$Y,
				Xdyad = dat$Xdyad,
				family = 'normal',
				nscan = 10,
				burn = 5,
				odens = 1,
				verbose = FALSE,
				plot = FALSE,
				gof = FALSE,
				seed = 5
			)
		)
	)
	expect_null(fn$binary_scale_move)
})

test_that('the move runs with changing coefficients, positions, no intercept, actor-specific slopes, changing effects and absent actors, and not where the joint step moves the coefficients', {
	skip_on_cran()
	for (cfg in list(
		list(mode = 'dir', nt = 4L, dynamic_beta = 'x1_dyad', dynamic_beta_kind = 'ar1'),
		list(mode = 'bip', nt = 4L, dynamic_beta = 'x1_dyad', dynamic_beta_kind = 'rw1'),
		list(mode = 'sym', nt = 3L, dynamic_beta = 'x1_dyad'),
		list(mode = 'dir', nt = 3L, dynamic_ab = TRUE),
		list(mode = 'dir', nt = 3L, R = 1),
		list(mode = 'bip', nt = 3L, R = 1),
		list(mode = 'dir', nt = 3L, intercept = FALSE),
		list(mode = 'sym', nt = 3L, dynamic_ab = TRUE),
		list(mode = 'dir', nt = 1L, R = 1),
		list(mode = 'dir', nt = 1L, intercept = FALSE),
		list(mode = 'dir', nt = 4L, dynamic_beta = 'x1_dyad', dynamic_beta_per_actor = 'row'),
		list(mode = 'dir', nt = 4L, dynamic_beta = 'x1_dyad', dynamic_ab = TRUE, R = 1, dcor = FALSE),
		list(mode = 'bip', nt = 3L, dynamic_ab = TRUE),
		list(mode = 'dir', nt = 3L, dynamic_ab = TRUE, R = 1, dynamic_uv = TRUE)
	)) {
		args = cfg; args$mode = NULL; args$nt = NULL
		fit = do.call(bso_fit, c(list(cfg$mode, cfg$nt), args))
		# a directed fit with changing effects and moving positions takes the joint step, no record
		joint = isTRUE(cfg$dynamic_ab) && isTRUE(cfg$dynamic_uv) && identical(cfg$mode, 'dir')
		if (joint) expect_null(fit$binary_scale_move) else expect_gt(fit$binary_scale_move[['moved']], 0)
		expect_true(all(is.finite(fit$BETA)))
	}
})

test_that('on a panel that one covariate separates, the move gives the coefficient far more effective draws than the sweep alone, and a bipartite coefficient is no longer stuck below its posterior', {
	skip_on_cran()
	run = function(mode, arm, n) {
		# the arms are compared at one run length: an arm still moving at the end (the stuck one is) is
		# returned unsettled at the first flag rather than continued
		prior = c(if (identical(arm, 'off')) list(binary_scale_move = FALSE) else list(), list(chain_extensions = 0))
		fit = catch_unsettled(bso_fit(mode, 1L, sep = TRUE, n = n, nscan = 1200, burn = 200, prior = prior))$fit
		fit$BETA[, 'x1_dyad']
	}
	on = run('dir', 'on', 20L); off = run('dir', 'off', 20L)
	expect_gt(coda::effectiveSize(on), 4 * coda::effectiveSize(off))
	expect_gt(coda::effectiveSize(on), 30)
	on = run('bip', 'on', 20L); off = run('bip', 'off', 20L)
	expect_gt(mean(on), 1.5 * mean(off))
})

test_that('with moving effects on a short panel of strong covariates the move gives the coefficients far more effective draws than the sweep alone', {
	skip_on_cran()
	data(YX_bin_list, package = 'lame', envir = environment())
	Yb = lapply(YX_bin_list$Y[1:3], function(y) 1 * (y > 0))
	run = function(arm) {
		prior = c(if (identical(arm, 'off')) list(binary_scale_move = FALSE) else list(), list(chain_extensions = 0))
		fit = catch_unsettled(suppressMessages(lame(
			Yb,
			Xdyad = YX_bin_list$X[1:3],
			family = 'binary',
			R = 0,
			dynamic_ab = TRUE,
			burn = 200,
			nscan = 2000,
			odens = 1,
			seed = 1,
			verbose = FALSE,
			gof = FALSE,
			plot = FALSE,
			prior = prior
		)))$fit
		fit$BETA[, 'Xdyad3_dyad', 1]
	}
	on = run('on'); off = run('off')
	expect_gt(coda::effectiveSize(on), 4 * coda::effectiveSize(off))
	expect_gt(coda::effectiveSize(on), 30)
})

test_that('a covariate that separates the ties is reported as a property, with the sd of its prior, and a covariate that does not is not', {
	dat = bso_panel('dir', n = 10L, nt = 1L, sep = TRUE)
	run = function(Y, X, ...) ame(
		Y,
		Xdyad = X,
		family = 'binary',
		dcor = FALSE,
		burn = 2,
		nscan = 6,
		odens = 1,
		seed = 1,
		verbose = FALSE,
		gof = FALSE,
		plot = FALSE,
		...
	)
	w = testthat::capture_warnings(suppressMessages(run(dat$Y[[1]], dat$X[[1]])))
	msg = paste(w, collapse = '\n')
	expect_match(msg, 'x1', fixed = TRUE)
	expect_match(msg, 'separates the ties from the non-ties', fixed = TRUE)
	expect_match(msg, 'every tie lies above every non-tie', fixed = TRUE)
	expect_match(msg, 'a normal with sd', fixed = TRUE)
	expect_false(grepl('drifts|depends on chain length', msg))
	# the sd it states is the sd of the prior the sampler draws the coefficient under
	Y = dat$Y[[1]]; X = dat$X[[1]]
	n = nrow(Y)
	Xd = lame:::precomputeX(lame:::design_array(NULL, NULL, X, TRUE, n, warn = FALSE))
	V0 = solve(lame:::.beta_prior_precision(attributes(Xd)$XX, attributes(Xd)$mX, sum(!is.na(Y))))
	sd_x1 = sqrt(V0[2, 2])
	expect_equal(lame:::.ame_separation_prior_sd(Y, X, NULL, NULL, TRUE, 'unipartite', NA, list(), 1L), sd_x1)
	expect_match(msg, format(signif(sd_x1, 2)), fixed = TRUE)
	# a bipartite coefficient has the independent prior N(0, g s20) with g the number of cells
	expect_equal(
		lame:::.ame_separation_prior_sd(
			matrix(0, 6, 4),
			array(0, c(6, 4, 1)),
			NULL,
			NULL,
			TRUE,
			'bipartite',
			NA,
			list(s20 = 2),
			1L
		),
		sqrt(24 * 2)
	)
	# default g divided by the mean square of the covariate
	expect_equal(
		lame:::.ame_separation_prior_sd(
			matrix(0, 6, 4),
			array(2, c(6, 4, 1)),
			NULL,
			NULL,
			TRUE,
			'bipartite',
			NA,
			list(s20 = 2),
			1L
		),
		sqrt(24 * 2 / 4)
	)
	# a covariate that leaves the ties unseparated is not reported
	ns = bso_panel('dir', n = 10L, nt = 1L, sep = FALSE)
	expect_false(any(grepl('separates', testthat::capture_warnings(suppressMessages(run(ns$Y[[1]], ns$X[[1]]))))))
})
