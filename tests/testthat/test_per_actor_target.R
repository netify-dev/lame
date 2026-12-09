skip_on_cran()

test_that("stored predictors include actor slopes on the selected dyadic covariate", {
	set.seed(725613)
	for (mode in c('unipartite', 'bipartite')) {
		na = 4L;nb = if (mode == 'bipartite') 5L else na;nt = 3L
		X = lapply(1:nt, function(t) array(rnorm(na * nb), c(na, nb, 1), dimnames = list(NULL, NULL, 'dx')))
		xr = lapply(1:nt, function(t) matrix(rnorm(na), na, 1, dimnames = list(NULL, 'rx')))
		xc = lapply(1:nt, function(t) matrix(rnorm(nb), nb, 1, dimnames = list(NULL, 'cx')))
		Y = lapply(1:nt, function(t) {y = matrix(rnorm(na * nb), na, nb);if (mode == 'unipartite') diag(y) = NA;y})
		f = lame(
			Y,
			Xdyad = X,
			Xrow = xr,
			Xcol = xc,
			mode = mode,
			R = 0,
			family = 'normal',
			dynamic_beta_per_actor = 'row',
			per_actor_identifiability = 'exact_center',
			keep_per_actor = 'draws',
			burn = 20,
			nscan = 80,
			odens = 2,
			seed = 73516,
			verbose = FALSE,
			gof = FALSE
		)
		expect_identical(f$per_actor_model_version, 2L)
		expect_equal(f$per_actor_design_idx, if (mode == 'bipartite') 2 else 4)
		for (t in 1:nt) {
			base = matrix(matrix(f$Xlist[[t]], na * nb, 4) %*% colMeans(f$BETA), na, nb) + outer(f$APM, f$BPM, '+')
			expected = base + sweep(f$Xlist[[t]][, , f$per_actor_design_idx], 1L, f$theta_actor_mean[, t], '*')
			ok = is.finite(f$EZ[[t]])
			expect_equal(f$EZ[[t]][ok], expected[ok], tolerance = 1e-10)
		}
		expect_true(all(unlist(f$tryErrorChecks) == 0))
	}
})
