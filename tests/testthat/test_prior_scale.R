skip_on_cran()

library(lame)

test_that("the rank-family prior scale is the binary probit-moment scale", {
	set.seed(3)
	n = 20
	z = matrix(rnorm(n * n), n, n)
	diag(z) = NA
	yb = 1 * (z > 0.8)
	sc = lame:::.lame_probit_ab_scale(yb, "ordinal")
	ybar = mean(yb, na.rm = TRUE)
	E = (yb - ybar) / dnorm(qnorm(ybar))
	diag(E) = NA
	ref = mean(c(var(rowMeans(E, na.rm = TRUE)), var(colMeans(E, na.rm = TRUE))))
	# two categories: the multi-threshold slope reduces to the binary one
	expect_equal(sc$vscale, ref)
	expect_equal(sc$vdfmlt, 1)
})

test_that("the probit-moment scale tracks the latent effect variance", {
	# rank-normal scores estimate E[z | y] and shrink the actor effects; the
	# probit-moment scale keeps them on the latent scale up to the spread of
	# the other terms, as the binary family's scale does
	set.seed(11)
	n = 60
	a = rnorm(n, 0, 0.6); b = rnorm(n, 0, 0.6)
	z = outer(a, b, "+") + matrix(rnorm(n * n), n, n)
	diag(z) = NA
	y = matrix(cut(z, c(-Inf, -0.8, 0, 0.9, Inf), labels = FALSE), n, n)
	sc = lame:::.lame_probit_ab_scale(y, "ordinal")
	zs = array(lame:::zscores(y), dim(y))
	rank_scale = mean(c(var(rowMeans(zs, na.rm = TRUE)), var(colMeans(zs, na.rm = TRUE))))
	latent = mean(c(var(rowMeans(z, na.rm = TRUE)), var(colMeans(z, na.rm = TRUE))))
	expect_gt(sc$vscale, 1.4 * rank_scale)
	expect_gt(sc$vscale, 0.5 * latent)
	expect_lt(sc$vscale, 1.2 * latent)
	# a 3-D array and a list of slices give the same scale
	arr = array(c(y, y), c(n, n, 2))
	expect_equal(
		lame:::.lame_probit_ab_scale(arr, "ordinal")$vscale,
		lame:::.lame_probit_ab_scale(list(y, y), "ordinal")$vscale
	)
	# degenerate input falls back to the unit scale
	expect_equal(lame:::.lame_probit_ab_scale(matrix(1, 3, 3), "ordinal")$vscale, 1)
})

test_that("the ordinal prior scale is one pooled scale for both sides", {
	# senders spread more than receivers
	set.seed(31)
	n = 30; cap = 5
	a = rnorm(n, 0, 0.6); b = rnorm(n, 0, 0.3)
	Y = lapply(1:4, function(t) {
		z = -1.3 + outer(a, b, "+") + matrix(rnorm(n * n, 0, sqrt(1.49)), n, n)
		diag(z) = -Inf
		y = matrix(0, n, n)
		for (i in seq_len(n)) {
			top = order(z[i, ], decreasing = TRUE)[seq_len(cap)]
			top = top[z[i, top] > 0]
			y[i, top] = 1
		}
		diag(y) = NA
		y
	})
	# ordinal keeps one pooled scale for both sides
	so = lame:::.lame_probit_ab_scale(Y, "ordinal")
	expect_equal(so$vscale_row, so$vscale)
	expect_equal(so$vscale_col, so$vscale)
})
