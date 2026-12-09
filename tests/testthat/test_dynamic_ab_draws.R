library(lame)
skip_on_cran()

test_that("summary of a dynamic_ab fit carries one logical dynamic_ab entry", {
	set.seed(44)
	n = 10
	nm = paste0("a", seq_len(n))
	Yl = lapply(1:3, function(t) {
		y = matrix(rnorm(n * n), n, n, dimnames = list(nm, nm))
		diag(y) = NA
		y
	})
	fit = suppressWarnings(lame(
		Yl,
		family = "normal",
		R = 0,
		dynamic_ab = TRUE,
		burn = 10,
		nscan = 30,
		odens = 1,
		verbose = FALSE,
		plot = FALSE,
		gof = FALSE,
		chains = 1
	))
	s = summary(fit)
	expect_equal(sum(names(s) == "dynamic_ab"), 1L)
	expect_identical(s$dynamic_ab, TRUE)
	expect_match(
		paste(capture.output(print(s)), collapse = "\n"),
		"Dynamic additive effects: enabled"
	)
	# an object without the flag reads as FALSE rather than NULL
	fit$dynamic_ab = NULL
	expect_identical(summary(fit)$dynamic_ab, FALSE)
})
