# moves along the scale of the latent array of a rank-likelihood ordinal fit
skip_on_cran()

osm_panel = function(mode = 'dir', n = 8L, nt = 3L, seed = 3L, na_actors = 0) {
	set.seed(seed)
	bip = identical(mode, 'bip'); sym = identical(mode, 'sym')
	nr = n; nc = if (bip) 6L else n
	nmr = sprintf('a%02d', seq_len(nr)); nmc = if (bip) sprintf('b%02d', seq_len(nc)) else nmr
	X = Y = vector('list', nt)
	for (t in seq_len(nt)) {
		x1 = matrix(rnorm(nr * nc), nr, nc)
		if (sym) x1 = (x1 + t(x1)) / 2
		z = 0.7 * x1 + outer(rnorm(nr, 0, .5), rnorm(nc, 0, .5), '+') + matrix(rnorm(nr * nc), nr, nc)
		if (sym) z[lower.tri(z)] = t(z)[lower.tri(z)]
		y = matrix(findInterval(z, quantile(z, c(0.5, 0.8))) + 1L, nr, nc, dimnames = list(nmr, nmc))
		if (!bip) diag(y) = NA
		X[[t]] = array(x1, c(nr, nc, 1L), dimnames = list(nmr, nmc, 'x1')); Y[[t]] = y
	}
	if (na_actors > 0) { gone = seq_len(na_actors); Y[[nt]][gone, ] = NA; if (!bip) Y[[nt]][, gone] = NA }
	names(Y) = names(X) = as.character(2000 + seq_len(nt))
	list(Y = Y, X = X)
}

osm_fit = function(mode = 'dir', nt = 3L, ..., prior = list(), nscan = 30, burn = 10) {
	dat = osm_panel(mode, nt = nt, na_actors = list(...)$na_actors %||% 0)
	extra = list(...); extra$na_actors = NULL
	bip = identical(mode, 'bip'); sym = identical(mode, 'sym')
	if (nt == 1L) {
		suppressWarnings(suppressMessages(do.call(
			ame,
			c(
				list(
					dat$Y[[1]],
					Xdyad = dat$X[[1]],
					family = 'ordinal',
					symmetric = sym,
					mode = if (bip) 'bipartite' else 'unipartite',
					dcor = identical(mode, 'dir'),
					burn = burn,
					nscan = nscan,
					odens = 1,
					seed = 5,
					verbose = FALSE,
					gof = FALSE,
					plot = FALSE,
					prior = prior
				),
				extra
			)
		)))
	} else {
		suppressWarnings(suppressMessages(do.call(
			lame,
			c(
				list(
					dat$Y,
					Xdyad = dat$X,
					family = 'ordinal',
					symmetric = sym,
					mode = if (bip) 'bipartite' else 'unipartite',
					dcor = identical(mode, 'dir'),
					burn = burn,
					nscan = nscan,
					odens = 1,
					seed = 5,
					verbose = FALSE,
					gof = FALSE,
					plot = FALSE,
					prior = prior
				),
				extra
			)
		)))
	}
}

test_that('ordinal_scale_move is validated', {
	expect_error(
		osm_fit('dir', 1L, prior = list(ordinal_scale_move = 1)),
		'ordinal_scale_move must be TRUE or FALSE',
		fixed = TRUE
	)
	expect_error(
		osm_fit('dir', 3L, prior = list(ordinal_scale_move = NA)),
		'ordinal_scale_move must be TRUE or FALSE',
		fixed = TRUE
	)
})

test_that('the moves run by default in every mode of ame() and lame(), are recorded, and the switch omits them', {
	skip_on_cran()
	for (cfg in list(
		list('dir', 1L),
		list('sym', 1L),
		list('bip', 1L),
		list('dir', 3L),
		list('sym', 3L),
		list('bip', 3L)
	)) {
		fit = osm_fit(cfg[[1]], cfg[[2]])
		expect_true(!is.null(fit$ordinal_scale_move))
		expect_equal(unname(fit$ordinal_scale_move[['visits']]), 40)
		expect_gt(fit$ordinal_scale_move[['orbit_moved']], 0)
		expect_true(all(is.finite(fit$BETA)) && all(is.finite(fit$VC)))
		off = osm_fit(cfg[[1]], cfg[[2]], prior = list(ordinal_scale_move = FALSE))
		expect_null(off$ordinal_scale_move)
		expect_false(isTRUE(all.equal(fit$BETA, off$BETA)))
	}
	# other families are untouched
	dat = simulate_test_network(n = 8, n_time = 3, family = 'binary', seed = 3)
	fb = suppressWarnings(
		suppressMessages(
			lame(
				dat$Y,
				Xdyad = dat$Xdyad,
				family = 'binary',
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
	expect_null(fb$ordinal_scale_move)
})

test_that('the moves run with a dynamic coefficient, dynamic additive effects, positions, explicit cutpoints off, and an actor absent from a period', {
	skip_on_cran()
	fit = osm_fit('dir', 4L, dynamic_beta = 'x1_dyad', dynamic_beta_kind = 'ar1')
	expect_gt(fit$ordinal_scale_move[['orbit_moved']], 0)
	expect_true(all(is.finite(fit$BETA)))
	fit = osm_fit('bip', 4L, dynamic_beta = 'x1_dyad', dynamic_beta_kind = 'rw1')
	expect_gt(fit$ordinal_scale_move[['orbit_moved']], 0)
	fit = osm_fit('dir', 3L, dynamic_ab = TRUE)
	expect_gt(fit$ordinal_scale_move[['orbit_moved']], 0)
	fit = osm_fit('dir', 3L, R = 1)
	expect_gt(fit$ordinal_scale_move[['orbit_moved']], 0)
	fit = osm_fit('dir', 3L, na_actors = 2)
	expect_gt(fit$ordinal_scale_move[['orbit_moved']], 0)
	expect_true(all(is.finite(fit$BETA)) && all(is.finite(fit$VC)))
	fit = osm_fit('dir', 1L, na_actors = 2)
	expect_gt(fit$ordinal_scale_move[['orbit_moved']], 0)
})
