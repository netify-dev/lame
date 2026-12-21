test_that("static additive-effect sd keeps names and floors the variance at zero", {
	M = c(a = 1, b = 2)
	sd_out = lame:::.lame_static_ab_sd(c(20, 30), 10, M)
	expect_identical(names(sd_out), c("a", "b"))
	expect_equal(unname(sd_out), c(1, 0))
})

test_that("uv rank check reads R or both bipartite ranks", {
	expect_true(lame:::.lame_has_uv_rank(FALSE, 2L, 0L, 0L))
	expect_false(lame:::.lame_has_uv_rank(FALSE, 0L, 2L, 2L))
	expect_true(lame:::.lame_has_uv_rank(TRUE, 0L, 1L, 1L))
	expect_false(lame:::.lame_has_uv_rank(TRUE, 2L, 1L, 0L))
})

test_that("group values are named per group and empty without groups", {
	expect_identical(lame:::.lame_group_values(character(0), 0.8), numeric(0))
	expect_identical(lame:::.lame_group_values(c("x", "y"), 0.25), c(x = 0.25, y = 0.25))
})

test_that("multi-network pooling is precision weighted", {
	B = list(matrix(c(1, 1, 3, 3), 2), matrix(c(3, 3, 5, 5), 2))
	out = lame:::.lame_multi_pool(
		B, 2L, c(0, 0), colMeans, function(m) apply(m, 2, stats::var) + 1
	)
	expect_equal(out$mean, c(2, 4))
	expect_equal(out$var, c(0.5, 0.5))
})
