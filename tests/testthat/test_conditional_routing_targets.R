# the public routing of a beta-only fit
skip_on_cran()

test_that("a valid beta-only AME fit emits no actor-rank warning", {
	Y = matrix(c(0, 1, 0, 1, 0, 1, 0, 0, 1, 1, 0, 1, 0, 0, 1, 0, 1, 1, 0, 1, 1, 0, 0, 1, 0), 5)
	expect_warning(
		ame(
			Y,
			family = "binary",
			R = 0,
			rvar = FALSE,
			cvar = FALSE,
			dcor = FALSE,
			burn = 1,
			nscan = 4,
			odens = 1,
			gof = FALSE,
			verbose = FALSE,
			seed = 752
		),
		NA
	)
})
