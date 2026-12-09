skip_on_cran()

library(lame)

# leading eigenpairs of the symmetric low-rank step (src/ae_eig_kernels.cpp, .ae_sym_lead) against
# eigen(): the same values and order, the same vectors with the largest entry of each positive, and
# eigen() itself where the ends of the spectrum do not settle the pairs

kn = function(f) get(f, envir = asNamespace("lame"))

full_lead = function(A, R) {
	eg = eigen(A, symmetric = TRUE)
	idx = order(abs(eg$values), decreasing = TRUE)[seq_len(R)]
	vec = eg$vectors[, idx, drop = FALSE]
	for (k in seq_len(R)) if (vec[which.max(abs(vec[, k])), k] < 0) vec[, k] = -vec[, k]
	list(values = eg$values[idx], vectors = vec)
}

sym_panel = function(n, lam, noise) {
	U = matrix(rnorm(n * length(lam)), n)
	E = matrix(rnorm(n * n, 0, noise), n)
	A = U %*% (lam * t(U)) + (E + t(E)) / 2
	(A + t(A)) / 2
}

test_that("the leading pairs match eigen() in values, order, span and orientation", {
	set.seed(11)
	for (it in 1:60) {
		n = sample(c(12, 40, 90), 1)
		R = sample(1:3, 1)
		A = sym_panel(n, rnorm(3, 0, 4), 0.3)
		p = .ae_sym_lead(A, R)
		f = full_lead(A, R)
		expect_lt(max(abs(p$values - f$values)), 1e-12 * max(abs(f$values)))
		expect_lt(max(abs(p$vectors - f$vectors)), 1e-10)
		expect_lt(
			max(abs(p$vectors %*% (p$values * t(p$vectors)) - f$vectors %*% (f$values * t(f$vectors)))),
			1e-12 * max(abs(A))
		)
	}
})

test_that("a dominant negative eigenvalue is read from the bottom end", {
	set.seed(12)
	A = sym_panel(50, c(-9, 2), 0.1)
	p = .ae_sym_lead(A, 2L)
	expect_false(is.null(kn("ae_sym_lead_cpp")(A, 2L)))
	expect_lt(p$values[1], 0)
	expect_gt(p$values[2], 0)
	expect_equal(p$values, full_lead(A, 2L)$values, tolerance = 1e-12)
})

test_that("the full decomposition is used where the ends do not settle the pairs", {
	set.seed(13)
	# too small for both ends to be apart
	A = sym_panel(5, c(3, -2), 0.2)
	expect_null(kn("ae_sym_lead_cpp")(A, 2L))
	expect_identical(.ae_sym_lead(A, 2L), full_lead(A, 2L))
	# a tie in absolute value between the ends
	A = diag(c(4, -4, rep(0.5, 18)))
	expect_null(kn("ae_sym_lead_cpp")(A, 1L))
	expect_identical(.ae_sym_lead(A, 1L), full_lead(A, 1L))
	# an exact zero matrix and a matrix with a missing value
	expect_null(kn("ae_sym_lead_cpp")(matrix(0, 20, 20), 2L))
	B = sym_panel(20, 3, 0.2)
	B[2, 3] = NA_real_
	expect_null(kn("ae_sym_lead_cpp")(B, 2L))
	expect_error(.ae_sym_lead(B, 2L), "infinite or missing")
})
