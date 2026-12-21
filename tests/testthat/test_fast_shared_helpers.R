# shared helpers of the fast route: each gives what its callers computed in place

test_that(".ae_matrix_slab keeps the dimnames of a matrix and names the third dimension", {
	x = matrix(1:6, 2, 3, dimnames = list(c("a", "b"), c("p", "q", "r")))
	s = lame:::.ae_matrix_slab(x, "x1")
	expect_equal(dim(s), c(2L, 3L, 1L))
	expect_identical(dimnames(s), list(c("a", "b"), c("p", "q", "r"), "x1"))
	expect_identical(dimnames(lame:::.ae_matrix_slab(unname(x), NULL)), list(NULL, NULL, NULL))
	expect_identical(lame:::.ae_dyad_to_3d(x), lame:::.ae_matrix_slab(x, NULL))
})

test_that(".ae_top_eigen returns the eigenpairs largest in absolute value", {
	M = diag(c(1, -5, 3))
	eg = lame:::.ae_top_eigen(M, 2L)
	expect_equal(eg$values, c(-5, 3))
	expect_equal(abs(eg$vectors), diag(3)[, c(2, 3)])
})

test_that(".ae_chol_ok accepts a well-conditioned factor only", {
	expect_false(lame:::.ae_chol_ok(NULL))
	expect_true(lame:::.ae_chol_ok(chol(diag(2))))
	expect_false(lame:::.ae_chol_ok(diag(c(1, 1e-7))))
})

test_that("grid summaries match their closed forms", {
	r = seq(-0.9, 0.9, length.out = 7)
	m = lame:::.ae_rho_grid_moments(r, rep(0, 7))
	expect_equal(m$mean, 0)
	expect_equal(m$sd, sqrt(mean(r^2)))
	tau = c(1, 2, 4)
	expect_equal(lame:::.ae_mf_grid_stat(rep(0, 3), tau, "mean"), mean(tau))
	expect_equal(lame:::.ae_mf_grid_stat(rep(0, 3), tau, "plugin"), 3 / sum(1 / tau))
	expect_length(lame:::.ae_mf_scale_grid(1), 2001L)
})

test_that(".ae_eb_sab_var is the EM image of one effect variance", {
	ab = list(eta0 = 2, Sab0 = diag(c(1, 3)), shift = 1)
	al = c(1, 2, 3); cv = c(0.1, 0.2, 0.3); act = c(TRUE, FALSE, TRUE)
	expect_equal(lame:::.ae_eb_sab_var(ab, 2L, al, act, cv), (2 * 3 + 1 + 0.1 + 9 + 0.3) / (2 + 2 + 1))
})
