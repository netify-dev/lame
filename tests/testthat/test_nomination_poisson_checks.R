skip_on_cran()

# Poisson checks: non-integer counts and bipartite rank bounds

test_that("non-integer and negative poisson counts are refused at every entry", {
	set.seed(6); n = 8
	Yp = matrix(rpois(n * n, 3) + 0.5, n, n); diag(Yp) = NA
	dimnames(Yp) = list(letters[1:n], letters[1:n])
	quiet = function(expr) suppressWarnings(suppressMessages(expr))
	expect_error(
		quiet(ame(
			Yp,
			family = "poisson",
			R = 0,
			nscan = 10,
			burn = 2,
			odens = 1,
			verbose = FALSE,
			gof = FALSE
		)),
		class = "lame_poisson_counts"
	)
	expect_error(
		quiet(ame(
			Yp,
			family = "poisson",
			mode = "bipartite",
			R = 0,
			nscan = 10,
			burn = 2,
			odens = 1,
			verbose = FALSE,
			gof = FALSE
		)),
		class = "lame_poisson_counts"
	)
	Ys = (Yp + t(Yp)) / 2
	expect_error(
		quiet(ame(
			Ys,
			family = "poisson",
			symmetric = TRUE,
			R = 0,
			nscan = 10,
			burn = 2,
			odens = 1,
			verbose = FALSE,
			gof = FALSE
		)),
		class = "lame_poisson_counts"
	)
	expect_error(
		quiet(lame(
			list(Yp, Yp),
			family = "poisson",
			R = 0,
			nscan = 10,
			burn = 2,
			odens = 1,
			verbose = FALSE,
			plot = FALSE,
			gof = FALSE
		)),
		class = "lame_poisson_counts"
	)
	expect_error(
		quiet(lame(list(Yp, Yp), family = "poisson", method = "als", R = 0, verbose = FALSE)),
		class = "lame_poisson_counts"
	)
	Yn = round(Yp); Yn[1, 2] = -1
	expect_error(
		quiet(lame(
			list(Yn, Yn),
			family = "poisson",
			R = 0,
			nscan = 10,
			burn = 2,
			odens = 1,
			verbose = FALSE,
			plot = FALSE,
			gof = FALSE
		)),
		"non-negative counts"
	)
})

test_that("the poisson log mass is finite and exact at non-integer counts", {
	y = c(0, 3, 2.5, 7.25)
	eta = c(0.2, 0.4, 0.7, 1.9)
	ref = y * eta - exp(eta) - lgamma(y + 1)
	got = lame:::.poisson_log_mass(y, eta)
	expect_equal(got, ref, tolerance = 1e-10)
	# integer counts keep the dpois() value exactly
	expect_identical(got[2], dpois(3, 3, log = TRUE) - 3 * (expm1(0.4 - log(3)) - (0.4 - log(3))))
	expect_identical(lame:::.poisson_log_mass(-1, 0), -Inf)
})

test_that("bipartite ranks are bounded by their own mode", {
	set.seed(7)
	Yb = matrix(rnorm(12 * 4), 12, 4, dimnames = list(paste0("r", 1:12), paste0("c", 1:4)))
	fit = suppressWarnings(suppressMessages(ame(
		Yb,
		mode = "bipartite",
		family = "normal",
		R_row = 5,
		R_col = 2,
		nscan = 10,
		burn = 2,
		odens = 1,
		verbose = FALSE,
		gof = FALSE
	)))
	expect_identical(dim(fit$U), c(12L, 5L))
	expect_identical(dim(fit$V), c(4L, 2L))
	expect_error(
		suppressWarnings(suppressMessages(ame(
			Yb,
			mode = "bipartite",
			R_row = 2,
			R_col = 4,
			nscan = 10,
			burn = 2,
			odens = 1,
			verbose = FALSE,
			gof = FALSE
		))),
		"R_col"
	)
	expect_error(
		suppressWarnings(suppressMessages(ame(
			Yb,
			mode = "bipartite",
			R_row = 12,
			R_col = 1,
			nscan = 10,
			burn = 2,
			odens = 1,
			verbose = FALSE,
			gof = FALSE
		))),
		"R_row"
	)
	fit_l = suppressWarnings(suppressMessages(lame(
		list(Yb, Yb),
		mode = "bipartite",
		family = "normal",
		R_row = 5,
		R_col = 2,
		nscan = 10,
		burn = 2,
		odens = 1,
		verbose = FALSE,
		plot = FALSE,
		gof = FALSE
	)))
	expect_true(all(is.finite(fit_l$BETA)))
	expect_error(
		suppressWarnings(suppressMessages(lame(
			list(Yb, Yb),
			mode = "bipartite",
			R_row = 2,
			R_col = 4,
			nscan = 10,
			burn = 2,
			odens = 1,
			verbose = FALSE,
			plot = FALSE,
			gof = FALSE
		))),
		"R_col"
	)
})
