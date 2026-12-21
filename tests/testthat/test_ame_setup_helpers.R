# shared internal steps of the cross-sectional samplers and the design builders

test_that("node covariate layers carry row and column values", {
	X = matrix(c(1, 2, 3, 4, 5, 6), 3, 2, dimnames = list(NULL, c("u", "v")))
	row = lame:::.lame_node_layers(X, 3, "row")
	col = lame:::.lame_node_layers(X, 3, "col")
	expect_identical(row$layers[[2]], matrix(X[, 2], 3, 3))
	expect_identical(col$layers[[1]], t(matrix(X[, 1], 3, 3)))
	expect_identical(row$labels, lame:::.lame_apply_suffix(c("u", "v"), "row"))
	expect_identical(lame:::.lame_node_layers(unname(X), 3, "col")$labels, lame:::.lame_apply_suffix(c("Xcol1", "Xcol2"), "col"))
})

test_that("posterior_opts are filled and effect draws stored per margin", {
	po = lame:::.core_posterior_opts_fill(list(save_ab = TRUE))
	expect_identical(po, list(save_ab = TRUE, save_UV = FALSE, thin_UV = 1, thin_ab = 1))
	expect_null(lame:::.core_posterior_opts_fill(NULL))
	st = lame:::.core_ab_draw_storage(po, TRUE, FALSE, 10, 4, 5)
	expect_identical(dim(st$a), c(4L, 10L))
	expect_null(st$b)
	expect_null(lame:::.core_ab_draw_storage(NULL, TRUE, TRUE, 10, 4, 5)$a)
})

test_that("a notice shows ten names, then a count", {
	expect_identical(lame:::.lame_names_shown(letters[1:3]), "a, b, c")
	expect_identical(lame:::.lame_names_shown(letters[1:12]), "a, b, c, d, e, f, g, h, i, j and 2 more")
})
