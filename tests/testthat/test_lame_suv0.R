# prior$Suv0 and kappa0 (inverse-Wishart) are honoured with static directed positions, else refused

suv0_panel = function(n = 10, periods = 3) {
	set.seed(23)
	stats::setNames(lapply(seq_len(periods), function(t) {
		Y = matrix(rnorm(n * n), n, n)
		diag(Y) = NA
		dimnames(Y) = list(letters[1:n], letters[1:n])
		Y
	}), paste0("t", seq_len(periods)))
}

test_that("lame() with static directed positions samples under the user's Suv0 and kappa0", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	Y = suv0_panel()
	base = lame(Y, R = 1, burn = 50, nscan = 200, odens = 2, gof = FALSE, verbose = FALSE)
	tight = lame(
		Y,
		R = 1,
		prior = list(Suv0 = 1e-4 * diag(2), kappa0 = 200),
		burn = 50,
		nscan = 200,
		odens = 2,
		gof = FALSE,
		verbose = FALSE
	)
	expect_equal(tight$static_uv_prior$df, 200)
	expect_equal(tight$static_uv_prior$scale, 200 * 1e-4 * diag(2))
	expect_lt(mean(abs(tight$UVPM)), 0.2 * mean(abs(base$UVPM)))
	# a scale that is not a multiple of the identity is taken as given
	full = lame(
		Y,
		R = 1,
		prior = list(Suv0 = matrix(c(2, 0.5, 0.5, 1), 2), kappa0 = 6),
		burn = 10,
		nscan = 20,
		odens = 2,
		gof = FALSE,
		verbose = FALSE
	)
	expect_equal(full$static_uv_prior$scale, 6 * matrix(c(2, 0.5, 0.5, 1), 2))
})

test_that("Suv0 and kappa0 are refused where the model has no static factor covariance", {
	Y = suv0_panel()
	expect_error(
		lame(Y, R = 0, prior = list(kappa0 = 6), burn = 2, nscan = 2, odens = 1, gof = FALSE, verbose = FALSE),
		class = "lame_prior_unused"
	)
	expect_error(
		lame(
			Y,
			R = 1,
			dynamic_uv = TRUE,
			prior = list(Suv0 = diag(2)),
			burn = 2,
			nscan = 2,
			odens = 1,
			gof = FALSE,
			verbose = FALSE
		),
		class = "lame_prior_unused"
	)
	expect_error(
		ame(
			Y[[1]],
			R = 0,
			prior = list(Suv0 = diag(2)),
			burn = 2,
			nscan = 2,
			odens = 1,
			gof = FALSE,
			verbose = FALSE
		),
		class = "lame_prior_unused"
	)
})

test_that("an invalid Suv0 or kappa0 is refused with its requirement", {
	Y = suv0_panel()
	expect_error(
		lame(Y, R = 1, prior = list(kappa0 = 1), burn = 2, nscan = 2, odens = 1, gof = FALSE, verbose = FALSE),
		class = "lame_prior_invalid"
	)
	expect_error(
		ame(
			Y[[1]],
			R = 1,
			prior = list(Suv0 = diag(3)),
			burn = 2,
			nscan = 2,
			odens = 1,
			gof = FALSE,
			verbose = FALSE
		),
		class = "lame_prior_invalid"
	)
})
