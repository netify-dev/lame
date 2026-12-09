# a nodal covariate's coefficient in a bipartite ame() fit trades with the row effects;
# the sampler still draws it with more than half of its draws effective

test_that('on a panel with a row covariate the coefficient of the row covariate has more than half of its draws effective', {
	skip_on_cran()
	set.seed(21)
	nA = 30L; nB = 20L
	rn = sprintf('r%02d', 1:nA); cn = sprintf('c%02d', 1:nB)
	xr = rnorm(nA); a = 0.8 * xr + rnorm(nA, 0, 0.3)
	y = matrix(
		-0.3 + outer(a, rep(1, nB)) + outer(rep(0, nA), rnorm(nB, 0, .4), '+') + matrix(rnorm(nA * nB), nA, nB),
		nA,
		nB,
		dimnames = list(rn, cn)
	)
	xr = matrix(xr, ncol = 1, dimnames = list(rn, 'xr'))
	ess = function(prior) {
		f = suppressMessages(
			suppressWarnings(
				lame::ame(
					y,
					Xrow = xr,
					family = 'normal',
					mode = 'bipartite',
					R = 0,
					burn = 200,
					nscan = 4000,
					odens = 1,
					seed = 3,
					verbose = FALSE,
					gof = FALSE,
					plot = FALSE,
					prior = prior
				)
			)
		)
		coda::effectiveSize(f$BETA[, grep('xr', colnames(f$BETA))[1]])
	}
	expect_gt(ess(list()), 2000)
})
