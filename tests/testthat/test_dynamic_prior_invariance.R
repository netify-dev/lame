# independent draws from joint priors detect incompatible Gibbs conditionals
skip_on_cran()

test_that("a checkpoint start outside the AR variance support is refused", {
	expect_error(lame:::.lame_ar_start_support(.95, 1, 2, resume = TRUE), "Checkpoint")
})

# joint-distribution test (geweke 2004) through the compiled sampler of lame()
# the marginals of G and of the static effects must equal their priors
test_that("dynamic bipartite conditionals use full paths in static actor and G updates", {
	skip_on_cran()
	set.seed(51629)
	Y = lapply(1:3, function(t) matrix(rnorm(56), 7, 8, dimnames = list(paste0("r", 1:7), paste0("c", 1:8))))
	real = lame:::.ame_core_run
	got = NULL
	testthat::local_mocked_bindings(.ame_core_run = function(dat, prior, init, ctl) {
		got <<- list(dat = dat, prior = prior, init = init, ctl = ctl)
		real(dat, prior, init, ctl)
	}, .package = "lame")
	f = lame(
		Y,
		mode = "bipartite",
		family = "normal",
		R = 1,
		dynamic_uv = TRUE,
		burn = 1,
		nscan = 1,
		odens = 1,
		seed = 51629,
		verbose = FALSE,
		gof = FALSE,
		chains = 1
	)
	ctl = got$ctl
	burn = 500L; sweeps = 30000L; thin = 5L
	# the raw state is stored (no centring of the positions into the effects)
	ctl[c("geweke", "burn", "nscan", "threads", "progress", "store_at", "center_rep")] = list(
		TRUE,
		burn,
		sweeps,
		1L,
		NULL,
		as.integer(seq(burn + thin, burn + sweeps, by = thin)),
		FALSE
	)
	set.seed(3)
	o = real(got$dat, got$prior, got$init, ctl)
	pn = o$panel
	chain = cbind(G = pn$G[1, 1, ], a1 = pn$a[1, ], b1 = pn$b[1, ])
	# priors: vec(G) ~ N(0, wG) within |G| <= G_cap; centred effects N(0, v), v inverse gamma
	pr = got$prior
	n = 60000L
	g = stats::rnorm(4L * n, 0, sqrt(pr$wG))
	g = g[abs(g) <= pr$G_cap][seq_len(n)]
	eff = function(k, s0) {
		v = 1 / stats::rgamma(n, pr$eta0 / 2, pr$eta0 * s0 / 2)
		z = matrix(stats::rnorm(n * k), n, k) * sqrt(v)
		z[, 1] - rowMeans(z)
	}
	ref = cbind(G = g, a1 = eff(7L, pr$Sab0[1, 1]), b1 = eff(8L, pr$Sab0[2, 2]))
	# z of the mean of u = F_prior(h) and of its tail shares, with batch means
	zs = function(x) {
		b = colMeans(matrix(x[seq_len(20L * floor(length(x) / 20L))], ncol = 20L))
		(mean(x) - attr(x, "target")) / (stats::sd(b) / sqrt(20))
	}
	for (q in colnames(chain)) {
		u = stats::ecdf(ref[, q])(chain[, q])
		for (x in list(
			structure(u, target = 0.5),
			structure(1 * (u < 0.1), target = 0.1),
			structure(1 * (u > 0.9), target = 0.1)
		)) {
			expect_lt(abs(zs(x)), 4.5, label = q)
		}
	}
})
