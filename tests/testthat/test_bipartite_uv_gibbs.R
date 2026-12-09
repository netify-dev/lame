skip_on_cran()

# a bipartite panel with a rank-two product
buvg_panel = function(fam, nA = 14L, nB = 11L, Tn = 2L, seed = 1L) {
	set.seed(seed)
	U = matrix(rnorm(nA * 2, 0, .8), nA); V = matrix(rnorm(nB * 2, 0, .8), nB); G = diag(c(1, .7))
	rn = sprintf('r%02d', seq_len(nA)); cn = sprintf('c%02d', seq_len(nB))
	Y = lapply(seq_len(Tn), function(t) {
		z = U %*% G %*% t(V) + matrix(rnorm(nA * nB), nA)
		y = switch(
			fam,
			normal = z,
			binary = 1 * (z > .3),
			poisson = matrix(rpois(nA * nB, exp(z - 1)), nA),
			ordinal = matrix(findInterval(z, c(.3, 1, 1.8)), nA)
		)
		dimnames(y) = list(rn, cn)
		y
	})
	names(Y) = paste0('p', seq_len(Tn))
	Y
}

test_that('bipartite fits draw the factors from their conditionals, for every family', {
	skip_on_cran()
	for (fam in c('normal', 'binary', 'poisson', 'ordinal')) {
		Y = buvg_panel(fam)
		on = suppressWarnings(
			suppressMessages(
				lame(
					Y,
					mode = 'bipartite',
					family = fam,
					R_row = 2L,
					R_col = 2L,
					burn = 20,
					nscan = 60,
					odens = 1,
					seed = 4,
					verbose = FALSE,
					gof = FALSE,
					plot = FALSE
				)
			)
		)
		expect_true(all(is.finite(on$U)) && all(is.finite(on$V)) && all(is.finite(on$G)))
		a = suppressWarnings(
			suppressMessages(
				ame(
					Y[[1]],
					mode = 'bipartite',
					family = fam,
					R_row = 2L,
					R_col = 2L,
					burn = 20,
					nscan = 60,
					odens = 1,
					seed = 4,
					verbose = FALSE,
					gof = FALSE,
					plot = FALSE
				)
			)
		)
		expect_true(all(is.finite(a$U)) && all(is.finite(a$V)) && all(is.finite(a$G)))
	}
	# factors of different rank
	Y = buvg_panel('normal')
	r = suppressWarnings(
		suppressMessages(
			lame(
				Y,
				mode = 'bipartite',
				R_row = 1L,
				R_col = 2L,
				burn = 20,
				nscan = 60,
				odens = 1,
				seed = 4,
				verbose = FALSE,
				gof = FALSE,
				plot = FALSE
			)
		)
	)
	expect_equal(dim(r$G), c(1L, 2L))
	expect_true(all(is.finite(r$U)) && all(is.finite(r$V)) && all(is.finite(r$G)))
})
