# bipartite ame() fits without an intercept: every family runs, and the size of the effects mixes

ame_abs_sim = function(nA = 12, nB = 9, seed = 11) {
	set.seed(seed)
	a = rnorm(nA, 0.5, 1)
	b = rnorm(nB, -0.3, 1)
	y = outer(a, b, '+') + matrix(rnorm(nA * nB), nA, nB)
	dimnames(y) = list(paste0('r', seq_len(nA)), paste0('c', seq_len(nB)))
	y
}

ame_abs_fit = function(
	Y,
	burn = 20,
	nscan = 40,
	seed = 3,
	family = 'normal',
	R = 0,
	...
) {
	suppressWarnings(suppressMessages(ame(
		Y,
		family = family,
		mode = 'bipartite',
		R = R,
		burn = burn,
		nscan = nscan,
		odens = 1,
		seed = seed,
		chains = 1,
		verbose = FALSE,
		gof = FALSE,
		...
	)))
}

test_that('every family of the bipartite ame() path without an intercept runs', {
	skip_on_cran()
	set.seed(21)
	nA = 12; nB = 9
	z = outer(rnorm(nA, 0, .6), rnorm(nB, 0, .6), '+') + matrix(rnorm(nA * nB), nA, nB)
	data = list(
		normal = z,
		binary = 1 * (z > 0),
		poisson = matrix(rpois(nA * nB, exp(0.5 + z / 2)), nA, nB),
		ordinal = matrix(as.integer(cut(z, c(-Inf, -.5, .5, 1.2, Inf))), nA, nB)
	)
	for (fam in names(data)) {
		y = data[[fam]]
		dimnames(y) = list(paste0('r', seq_len(nA)), paste0('c', seq_len(nB)))
		args = list(y, family = fam, intercept = FALSE, R = 1)
		f = do.call(ame_abs_fit, args)
		expect_true(all(is.finite(f$APM)) && all(is.finite(f$BPM)), label = fam)
	}
})

# four seeds on one 12 x 9 network
ame_abs_runs = function() {
	Y = ame_abs_sim()
	one = function(seed) {
		f = ame_abs_fit(
			Y,
			burn = 200,
			nscan = 2000,
			seed = seed,
			intercept = FALSE,
			posterior_opts = posterior_options(save_ab = TRUE, thin_ab = 1)
		)
		rms = function(M) apply(M, 2, function(x) sqrt(mean(x^2)))
		list(
			ess_a = posterior::ess_bulk(rms(f$a_samples)),
			ess_b = posterior::ess_bulk(rms(f$b_samples))
		)
	}
	lapply(1:4, one)
}

test_that('the size of the bipartite effects mixes: a quarter of the 2000 draws or more are effective', {
	skip_on_cran()
	skip_if_not_installed('posterior')
	r = ame_abs_runs()
	for (nm in c('ess_a', 'ess_b')) {
		expect_gt(median(sapply(r, `[[`, nm)), 500, label = nm)
	}
})
