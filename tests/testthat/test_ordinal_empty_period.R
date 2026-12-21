# an ordinal panel with a period that has no observed cell: that period takes the categories and
# shares of all periods; the fit used to read past the end of an empty level vector, and stopped
# the R session when the empty period came first

ordinal_empty_panel = function(empty) {
	set.seed(2)
	n = 9
	Y = lapply(1:3, function(t) {
		z = matrix(sample(1:3, n * n, TRUE), n, n)
		diag(z) = NA
		dimnames(z) = list(paste0("a", 1:n), paste0("a", 1:n))
		z
	})
	names(Y) = paste0("t", 1:3)
	Y[[empty]][] = NA
	Y
}

test_that("an ordinal panel fits and simulates with an empty period in any position", {
	skip_on_cran()
	for (empty in 1:3) {
		Y = ordinal_empty_panel(empty)
		fit = suppressWarnings(suppressMessages(lame(Y, family = "ordinal", R = 1, nscan = 40, burn = 20, odens = 5, verbose = FALSE)))
		expect_s3_class(fit, "lame")
		expect_true(all(is.finite(fit$BETA)))
		sims = suppressMessages(simulate(fit, nsim = 2, seed = 1))
		expect_true(length(sims) > 0)
	}
})

test_that("the core receives the categories of all periods for the empty period", {
	Y = ordinal_empty_panel(1)
	arr = array(unlist(Y), c(9, 9, 3))
	all_periods = lame:::.ame_core_ordinal(arr)
	expect_equal(all_periods$levels, c(1, 2, 3))
	expect_length(lame:::.ame_core_ordinal(arr[, , 1])$levels, 0)
})
