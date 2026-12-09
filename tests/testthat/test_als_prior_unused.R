library(lame)

# method = "als": a prior entry the fast route does not read is refused, not ignored

als_prior_panel = function(n = 10L, Tt = 4L, binary = FALSE) {
	set.seed(21)
	a = rnorm(n, 0, 0.5)
	b = rnorm(n, 0, 0.5)
	Y = lapply(seq_len(Tt), function(t) {
		Yt = 0.3 + outer(a * cos(t / 3), b, "+") + matrix(rnorm(n * n), n, n)
		if (binary) Yt = 1 * (Yt > 0.5)
		diag(Yt) = NA
		dimnames(Yt) = list(paste0("a", seq_len(n)), paste0("a", seq_len(n)))
		Yt
	})
	names(Y) = paste0("t", seq_len(Tt))
	Y
}

test_that("method = als refuses prior entries it does not read", {
	Y = als_prior_panel()
	Yb = als_prior_panel(binary = TRUE)
	fit_als = function(prior, Y, family = "normal", ...) {
		suppressWarnings(lame(Y, family = family, R = 0, method = "als", verbose = FALSE, prior = prior, ...))
	}
	# static and cross-sectional fits read s20 only
	for (pr in list(list(beta0_mean = 1), list(Suv0 = diag(2)), list(Sab0 = diag(2)), list(beta0_var = 2))) {
		expect_error(fit_als(pr, Y), class = "lame_prior_unused")
		expect_error(
			ame(Y[[1]], family = "normal", R = 0, method = "als", verbose = FALSE, prior = pr),
			class = "lame_prior_unused"
		)
	}
	expect_s3_class(fit_als(list(s20 = 2), Y), "lame_als")
	expect_error(fit_als(list(s20 = 2), Yb, family = "binary"), class = "lame_prior_unused")
	# a dynamic fit reads the entries of the parts that move
	expect_error(fit_als(list(beta0_mean = 1), Y, dynamic_ab = TRUE), class = "lame_prior_unused")
	expect_error(fit_als(list(Suv0 = diag(2)), Y, dynamic_ab = TRUE), class = "lame_prior_unused")
	expect_error(fit_als(list(rho_uv_mean = 0.9), Y, dynamic_ab = TRUE), class = "lame_prior_unused")
	# the intercept path dynamic_ab adds is an rw1 path: no persistence to read
	expect_error(fit_als(list(rho_beta_mean = 0.9), Y, dynamic_ab = TRUE), class = "lame_prior_unused")
	expect_s3_class(
		fit_als(
			list(rho_beta_mean = 0.9, sigma_beta_scale = 0.01),
			Y,
			dynamic_beta = "intercept",
			dynamic_beta_kind = "ar1"
		),
		"lame_dynamic_als"
	)
	expect_s3_class(
		fit_als(list(Sab0 = diag(2), rho_ab_mean = 0.7, s20 = 2), Y, dynamic_ab = TRUE),
		"lame_dynamic_als"
	)
	# beta0_var is the first-state variance of an rw1 path: the intercept path that dynamic_ab adds
	expect_s3_class(fit_als(list(beta0_var = 2), Y, dynamic_ab = TRUE), "lame_dynamic_als")
	expect_error(
		fit_als(list(beta0_var = 2), Y, dynamic_beta = "intercept", dynamic_beta_kind = "ar1"),
		class = "lame_prior_unused"
	)
	err = tryCatch(fit_als(list(beta0_mean = 1, eta0 = 4), Y, dynamic_ab = TRUE), error = function(e) e)
	expect_identical(err$given, "beta0_mean")
})
