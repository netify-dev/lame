skip_on_cran()

library(lame)

# block iteration of the symmetric low-rank step (src/ae_eig_kernels.cpp) against the tridiagonal
# routine: the same values and order, the same span, from a cold start and from the last vectors

kn = function(f) get(f, envir = asNamespace("lame"))

sym_panel = function(n, lam, noise) {
	U = matrix(rnorm(n * length(lam)), n)
	E = matrix(rnorm(n * n, 0, noise), n)
	A = U %*% (lam * t(U)) + (E + t(E)) / 2
	(A + t(A)) / 2
}

test_that("the block iteration matches the tridiagonal routine", {
	set.seed(21)
	settled = 0
	for (it in 1:40) {
		n = sample(c(60, 120), 1)
		R = sample(1:3, 1)
		A = sym_panel(n, rnorm(3, 0, 6), 0.3)
		ref = kn("ae_sym_lead_cpp")(A, R)
		if (is.null(ref)) next
		for (start in list(NULL, ref$vectors + 1e-3)) {
			b = kn("ae_sym_block_cpp")(A, R, start)
			if (is.null(b)) next
			settled = settled + 1
			expect_lt(max(abs(b$values - ref$values)), 1e-12 * max(abs(ref$values)))
			s = sign(colSums(b$vectors * ref$vectors))
			expect_lt(max(abs(sweep(b$vectors, 2, s, "*") - ref$vectors)), 1e-10)
			expect_lt(
				max(abs(b$vectors %*% (b$values * t(b$vectors)) - ref$vectors %*% (ref$values * t(ref$vectors)))),
				1e-12 * max(abs(A))
			)
			expect_equal(ncol(b$basis), R + 3L)
		}
	}
	expect_gt(settled, 40)
})

test_that("a direction above the cut that the start does not hold is found", {
	set.seed(23)
	for (it in 1:30) {
		n = sample(c(48, 80, 120), 1)
		R = sample(1:3, 1)
		Q = qr.Q(qr(matrix(rnorm(n * n), n)))
		lam = sample(c(-1, 1), R, replace = TRUE) * sort(runif(R, 3, 8), decreasing = TRUE)
		bulk = 0.05 * rnorm(n - R)
		# the start holds the R leading directions; a bulk direction rises just above the last
		low = abs(lam[R])
		before = Q %*% (c(lam, bulk) * t(Q))
		bulk[n - R] = sample(c(-1, 1), 1) * low * sample(c(1.5, 1.01, 1.001), 1)
		A = Q %*% (c(lam, bulk) * t(Q))
		A = (A + t(A)) / 2
		eg = eigen(A, symmetric = TRUE)
		ref = eg$values[order(abs(eg$values), decreasing = TRUE)[seq_len(R)]]
		u = kn("ae_sym_block_cpp")((before + t(before)) / 2, R, NULL)
		for (start in list(Q[, seq_len(R), drop = FALSE], u$basis)) {
			b = kn("ae_sym_block_cpp")(A, R, start)
			if (!is.null(b)) expect_lt(max(abs(b$values - ref)), 1e-9 * max(abs(ref)))
		}
	}
})

test_that("the block iteration is deterministic and declines what it cannot settle", {
	set.seed(22)
	A = sym_panel(80, c(7, -4), 0.2)
	expect_identical(kn("ae_sym_block_cpp")(A, 2L, NULL), kn("ae_sym_block_cpp")(A, 2L, NULL))
	# too small, a missing value in the start, a tie in absolute value at the cut
	expect_null(kn("ae_sym_block_cpp")(A[1:30, 1:30], 2L, NULL))
	S = matrix(1, 80, 2)
	S[1, 1] = NA_real_
	expect_null(kn("ae_sym_block_cpp")(A, 2L, S))
	expect_null(kn("ae_sym_block_cpp")(diag(c(4, -4, rep(0.5, 78))), 1L, NULL))
	# the dispatch falls back to the tridiagonal routine and to eigen() with the same values
	expect_equal(.ae_sym_lead(diag(c(4, -4, rep(0.5, 78))), 1L)$values, 4)
	# the routes return the vectors in one orientation
	expect_false(is.null(.ae_sym_lead(A, 2L)$basis))
	expect_equal(.ae_sym_lead(A, 2L)$vectors, .ae_sym_lead(A, 2L, FALSE)$vectors, tolerance = 1e-10)
})
