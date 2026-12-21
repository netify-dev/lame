test_that("symmetric coefficient names keep the intercept, pool the nodal slices and keep the dyadic ones", {
	bn = c("intercept", "x_row", "Xrow2_row", "x_col", "Xcol2_col", "d")
	expect_identical(lame:::.lame_sym_beta_names(bn, TRUE, 2:3, 4:5), c("intercept", "x_node", "Xnode2_node", "d"))
	expect_identical(lame:::.lame_sym_beta_names(bn[-1], FALSE, 1:2, 3:4), c("x_node", "Xnode2_node", "d"))
	expect_identical(lame:::.lame_sym_beta_names(c("intercept", "d"), TRUE, numeric(0), numeric(0)), c("intercept", "d"))
	expect_identical(lame:::.lame_sym_beta_names("d", FALSE, numeric(0), numeric(0)), "d")
})

test_that("Wald intervals are est -/+ z se with percentage column names", {
	ci = lame:::.ae_wald_interval(c(a = 1, b = 2), c(0.5, NA), 0.9)
	expect_identical(colnames(ci), c("5%", "95%"))
	expect_equal(ci[1, ], c(`5%` = 1 + stats::qnorm(0.05) * 0.5, `95%` = 1 + stats::qnorm(0.95) * 0.5))
	expect_true(all(is.na(ci[2, ])))
})

test_that("rows and columns are cut on the first two margins of 2-, 3- and 4-d arrays", {
	x = array(seq_len(3 * 3 * 2 * 2), c(3, 3, 2, 2))
	m = x[, , 1, 1]; a = x[, , , 1]
	expect_identical(lame:::.lame_cut_rows_cols(m, 2:3, 1L), m[2:3, 1L, drop = FALSE])
	expect_identical(lame:::.lame_cut_rows_cols(a, 1L, 2:3), a[1L, 2:3, , drop = FALSE])
	expect_identical(lame:::.lame_cut_rows_cols(x, 3L, 3L), x[3, 3, , , drop = FALSE])
})

test_that("the periods of a network come back as a list of matrices", {
	y = array(1:18, c(3, 3, 2))
	expect_identical(lame:::.lame_period_slices(y), list(y[, , 1], y[, , 2]))
	expect_identical(lame:::.lame_period_slices(y[, , 1]), list(y[, , 1]))
	expect_identical(lame:::.lame_period_slices(list(1, 2)), list(1, 2))
})

test_that("warnings and messages are kept as text and an error gives on_error's value", {
	out = lame:::.lame_collect_conditions({ warning("w1"); message("m1"); 3 }, function(e) "failed")
	expect_identical(out$value, 3)
	expect_identical(vapply(out$conds, conditionMessage, ""), c("w1", "m1\n"))
	expect_identical(lame:::.lame_collect_conditions(stop("no"), function(e) "failed")$value, "failed")
})
