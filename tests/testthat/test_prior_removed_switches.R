# unknown prior switch names give a warning that names them, and the same draws

prs_removed = c(
	's2u0', 'symmetric_node_tie', 'actor_move', 'actor_move_every', 'uv_rotation_move', 'level_move_every',
	'cov_ridge_move', 'ab_shift_move'
)

prs_net = function(n = 10L, family = 'normal', seed = 4) {
	set.seed(seed)
	ids = sprintf('a%02d', 1:n)
	x = matrix(rnorm(n * n), n, n, dimnames = list(ids, ids))
	eta = 0.5 * x + outer(rnorm(n, 0, .5), rnorm(n, 0, .5), '+')
	y = switch(
		family,
		normal = eta + matrix(rnorm(n * n), n),
		poisson = matrix(rpois(n * n, exp(eta / 2)), n),
		binary = (eta + matrix(rnorm(n * n), n) > 0) + 0
	)
	dimnames(y) = list(ids, ids)
	diag(y) = NA
	list(Y = y, X = array(x, c(n, n, 1), dimnames = list(ids, ids, 'x')))
}

prs_ame = function(d, family, prior) ame(
	d$Y,
	Xdyad = d$X,
	family = family,
	R = 1,
	burn = 10,
	nscan = 40,
	odens = 2,
	seed = 7,
	gof = FALSE,
	plot = FALSE,
	verbose = FALSE,
	prior = prior
)

prs_lame = function(family, prior, nt = 3L) {
	ds = lapply(seq_len(nt), function(t) prs_net(family = family, seed = 10 + t))
	lame(
		lapply(ds, `[[`, 'Y'),
		Xdyad = lapply(ds, `[[`, 'X'),
		family = family,
		R = 1,
		burn = 10,
		nscan = 40,
		odens = 2,
		seed = 7,
		gof = FALSE,
		plot = FALSE,
		verbose = FALSE,
		prior = prior
	)
}

prs_same = function(a, b) {
	for (nm in c('BETA', 'VC', 'APM', 'BPM', 'U', 'V', 'YPM')) expect_identical(a[[nm]], b[[nm]], label = nm)
}

test_that('ame() warns about each removed switch as an unknown prior element and draws as without it', {
	for (family in c('normal', 'poisson')) {
		d = prs_net(family = family)
		ref = prs_ame(d, family, list())
		for (nm in prs_removed) {
			pr = setNames(list(if (grepl('every', nm)) 3 else if (nm == 's2u0') 4 else FALSE), nm)
			w = NULL
			fit = withCallingHandlers(
				prs_ame(d, family, pr),
				warning = function(cnd) {
					if (grepl('Unknown', conditionMessage(cnd))) {
						w <<- conditionMessage(cnd)
						invokeRestart('muffleWarning')
					}
				}
			)
			expect_false(is.null(w), label = paste(family, nm))
			expect_match(w, nm, fixed = TRUE)
			prs_same(fit, ref)
		}
	}
})

test_that('lame() warns about each removed switch as an unknown prior element and draws as without it', {
	for (family in c('normal', 'poisson')) {
		ref = prs_lame(family, list())
		for (nm in prs_removed) {
			pr = setNames(list(if (grepl('every', nm)) 3 else if (nm == 's2u0') 4 else FALSE), nm)
			w = NULL
			fit = withCallingHandlers(
				prs_lame(family, pr),
				warning = function(cnd) {
					if (grepl('Unknown', conditionMessage(cnd))) {
						w <<- conditionMessage(cnd)
						invokeRestart('muffleWarning')
					}
				}
			)
			expect_false(is.null(w), label = paste(family, nm))
			expect_match(w, nm, fixed = TRUE)
			prs_same(fit, ref)
		}
	}
})

test_that('the switches that remain are recognised names', {
	d = prs_net()
	expect_no_warning(prs_ame(d, 'normal', list(uv_split_move = FALSE)), message = 'Unknown')
	expect_no_warning(prs_lame('normal', list(uv_split_move = FALSE)), message = 'Unknown')
	expect_no_warning(
		prs_ame(prs_net(family = 'binary'), 'binary', list(binary_scale_move = TRUE, binary_scale_every = 3)),
		message = 'Unknown'
	)
})
