# a request for more posterior draws than the fit stores: one warning, every stored draw used

test_that("predict() uses every stored draw when more draws are asked for than are stored", {
	set.seed(1)
	Y = lapply(1:4, function(t) {
		m = matrix(rnorm(100), 10, 10, dimnames = list(letters[1:10], letters[1:10]))
		diag(m) = NA
		m
	})
	names(Y) = paste0("t", 1:4)
	fit = lame(Y, R = 1, burn = 5, nscan = 8, odens = 2, verbose = FALSE, dynamic_ab = TRUE, gof = FALSE, chains = 1)
	n_stored = nrow(fit$BETA)
	expect_identical(n_stored, 4L)
	expect_warning(p <- predict(fit, h = 1L, by_draw = TRUE, n_draws = 5, seed = 1), "only 4 are stored")
	expect_identical(dim(p)[4], n_stored)
	# a request the fit can meet stays silent
	expect_silent(p4 <- predict(fit, h = 1L, by_draw = TRUE, n_draws = 4, seed = 1))
	expect_identical(dim(p4)[4], 4L)
	expect_silent(p3 <- predict(fit, h = 1L, by_draw = TRUE, n_draws = 3, seed = 1))
	expect_identical(dim(p3)[4], 3L)
})
