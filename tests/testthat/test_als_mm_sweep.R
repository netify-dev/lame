skip_on_cran()

library(lame)

# compiled sweep of the undirected majorize-minimize update (src/ae_mm_kernels.cpp) against the R
# expressions it stands for: the symmetrised target, the product and its change, bit for bit

kn = function(f) get(f, envir = asNamespace("lame"))

test_that("the target and the product are those of the R expressions", {
	set.seed(31)
	for (it in 1:20) {
		n = sample(c(5, 40, 300), 1)
		R = sample(1:3, 1)
		O = matrix(rnorm(n * n), n)
		Rb = matrix(rnorm(n * n, 0, 2), n)
		obs = matrix(runif(n * n) < 0.7, n)
		C = matrix(runif(n * n), n)
		w = C[obs] / max(C)
		A = O
		A[obs] = O[obs] + w * (Rb[obs] - O[obs])
		A = (A + t(A)) / 2
		expect_identical(kn("ae_mm_target_cpp")(O, Rb, w, which(obs)), A)
		U = matrix(rnorm(n * R), n)
		l = c(rnorm(R - 1L, 0, 3), 0)
		P = U %*% (l * t(U))
		for (threads in c(1L, 4L)) {
			out = kn("ae_mm_product_cpp")(U, l, O, threads)
			expect_identical(out$product, P)
			expect_identical(out$delta, max(abs(P - O)))
		}
	}
})

test_that("a factor that is not finite is left to the R product", {
	U = matrix(c(1, NA, 2, 3), 2)
	expect_null(kn("ae_mm_product_cpp")(U, c(1, 2), diag(2)))
	expect_null(kn("ae_mm_product_cpp")(diag(2), c(Inf, 1), diag(2)))
})
