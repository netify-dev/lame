# the snap kind's reset scale: by default a reset is a fresh draw from the stationary law of the position paths
# (kappa^2 = sigma_uv^2 / (1 - rho_uv^2)) and enters the rho_uv and sigma_uv conditionals; a user-set
# prior$snap_kappa is a fixed scale that keeps the reset positions out of them
skip_on_cran()

test_that("the default reset scale is the stationary sd of the paths", {
	expect_equal(lame:::.lame_snap_kappa(NULL, 0.8, 0.36), 0.36 / sqrt(1 - 0.64))
	expect_equal(lame:::.lame_snap_kappa(2, 0.8, 0.36), 2)
	# the same bound on rho_uv as the samplers
	expect_equal(lame:::.lame_snap_kappa(NULL, 0.999, 0.1), 0.1 / sqrt(1 - 0.9801))
})

test_that("a snap fit takes the linked scale by default and refuses a bad fixed one", {
	set.seed(6)
	n = 12; TT = 4; nm = sprintf("a%02d", 1:n)
	Y = lapply(1:TT, function(t) { y = matrix(rnorm(n * n), n, n); diag(y) = NA; dimnames(y) = list(nm, nm); y })
	ctrl = list(nscan = 60, burn = 20, odens = 4, seed = 3, gof = FALSE, verbose = FALSE, plot = FALSE)
	f = suppressWarnings(suppressMessages(do.call(
		lame,
		c(
			list(
				Y,
				family = "normal",
				R = 1,
				dynamic_uv = TRUE,
				dynamic_uv_kind = "snap"
			),
			ctrl
		)
	)))
	expect_true(all(is.finite(f$rho_uv)) && all(is.finite(f$sigma_uv)))
	# the reset rate is reported at every rank
	sm = summary(f)
	expect_true(all(is.finite(f$pi_snap)))
	expect_equal(sm$pi_snap, mean(f$pi_snap))
	expect_match(paste(capture.output(print(sm)), collapse = " "), "pi_snap =")
	# an ar1 fit reports no such state
	f_ar1 = suppressWarnings(suppressMessages(do.call(
		lame,
		c(
			list(
				Y,
				family = "normal",
				R = 1,
				dynamic_uv = TRUE,
				prior = list(als_start = FALSE)
			),
			ctrl
		)
	)))
	expect_null(summary(f_ar1)$pi_snap)
	expect_error(
		suppressMessages(do.call(
			lame,
			c(
				list(
					Y,
					family = "normal",
					R = 1,
					dynamic_uv = TRUE,
					dynamic_uv_kind = "snap",
					prior = list(snap_kappa = -1)
				),
				ctrl
			)
		)),
		class = "lame_snap_kappa"
	)
})
