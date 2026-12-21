skip_on_cran()

# posterior utility functions
library(lame)

test_that("posterior_options creates correct structure", {
	# default options
	opts1 = posterior_options()
	expect_equal(opts1$save_UV, FALSE)
	expect_equal(opts1$save_ab, FALSE)
	expect_equal(opts1$thin_UV, 10)
	expect_equal(opts1$thin_ab, 10)

	# custom options
	opts2 = posterior_options(
		save_UV = TRUE, save_ab = TRUE,
		thin_UV = 5, thin_ab = 20
	)
	expect_equal(opts2$save_UV, TRUE)
	expect_equal(opts2$save_ab, TRUE)
	expect_equal(opts2$thin_UV, 5)
	expect_equal(opts2$thin_ab, 20)
})

# the credible forecasts of a dynamic fit keep their actor names

.mk_sq_panel = function(n, T = 3, sym = FALSE, fam = "binary") {
	lapply(seq_len(T), function(t) {
		Y = matrix(rnorm(n * n), n, n)
		if (sym) Y = (Y + t(Y)) / 2
		if (fam == "binary") Y = (Y > 0) * 1
		diag(Y) = NA
		rownames(Y) = colnames(Y) = sprintf("a%02d", seq_len(n))
		Y
	})
}

test_that("credible-interval forecasts carry actor dimnames", {
	set.seed(4)
	f = lame(
		.mk_sq_panel(8),
		family = "binary",
		R = 2,
		dynamic_uv = TRUE,
		burn = 20,
		nscan = 60,
		odens = 2,
		verbose = FALSE,
		plot = FALSE
	)
	r = predict(f, h = 2, type = "response", interval = "credible")
	expect_false(is.null(rownames(r[[1]]$median)))
	expect_false(is.null(colnames(r[[1]]$lower)))
	expect_false(is.null(rownames(r[[2]]$upper)))
})

# a symmetric fit has one additive effect per actor: ame() stores b_samples as
# lame() does (the same draws as a_samples), and the readers of the saved
# additive draws accept the fit
test_that("a symmetric ame() fit stores b_samples and the readers of the additive draws use them", {
	skip_on_cran()
	set.seed(31); n = 12
	Y = matrix(rbinom(n * n, 1, 0.3), n, n)
	Y[lower.tri(Y)] = t(Y)[lower.tri(Y)]
	diag(Y) = NA
	dimnames(Y) = list(paste0("a", 1:n), paste0("a", 1:n))
	fit = ame(
		Y,
		R = 1,
		symmetric = TRUE,
		family = "binary",
		burn = 20,
		nscan = 100,
		odens = 1,
		verbose = FALSE,
		gof = FALSE,
		seed = 5,
		posterior_opts = posterior_options(save_ab = TRUE, save_UV = TRUE, thin_ab = 1, thin_UV = 1)
	)
	expect_false(is.null(fit$b_samples))
	expect_identical(dim(fit$b_samples), dim(fit$a_samples))
	expect_equal(fit$b_samples, fit$a_samples)
	expect_equal(unname(rowMeans(fit$a_samples)), unname(fit$APM), tolerance = 1e-8)
	expect_equal(fit$ab_draw_index, seq_len(ncol(fit$a_samples)))
	# the default fit keeps them as well, and a lame() fit of the same panel stores the same pair
	fit0 = ame(
		Y,
		R = 0,
		symmetric = TRUE,
		family = "binary",
		burn = 10,
		nscan = 40,
		odens = 1,
		verbose = FALSE,
		gof = FALSE,
		seed = 5
	)
	expect_equal(fit0$b_samples, fit0$a_samples)
	fl = lame(
		list(t1 = Y, t2 = Y),
		R = 0,
		symmetric = TRUE,
		family = "binary",
		burn = 10,
		nscan = 40,
		odens = 1,
		verbose = FALSE,
		gof = FALSE,
		seed = 5
	)
	expect_equal(fl$b_samples, fl$a_samples)
	# the joint predictive draws (simulate, gof, predict) use the same pair
	sim = suppressMessages(simulate(fit, nsim = 3, seed = 2))
	expect_length(sim$Y, 3L)
	expect_true(all(vapply(sim$Y, function(y) isSymmetric(unname(y)), logical(1))))
	g = suppressMessages(gof(fit, nsim = 10, verbose = FALSE))
	expect_true(is.data.frame(g) || is.matrix(g) || is.list(g))
	pd = predict(fit, type = "distribution", n_samples = 3)
	expect_equal(dim(pd)[3], 3L)
})
