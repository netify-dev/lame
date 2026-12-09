library(lame)

# compiled products of the dynamic empirical-Bayes recursion: the numbers of R's own products at any
# number of threads; R takes every input they do not

dk_spd_inverse = function(q) {
	S = crossprod(matrix(rnorm(q * q), q)) / q + diag(q)
	chol2inv(chol(S))
}

test_that("the compiled products equal R's products at one and two threads", {
	set.seed(41)
	q = 37
	A = matrix(rnorm(q * q), q)
	B = matrix(rnorm(q * 9), q)
	ch = chol(crossprod(A) + diag(q))
	for (th in c(1L, 2L)) {
		expect_identical(lame:::lde_mm_cpp(A, B, FALSE, FALSE, th), A %*% B)
		expect_identical(lame:::lde_mm_cpp(A, B, TRUE, FALSE, th), crossprod(A, B))
		expect_identical(lame:::lde_mm_cpp(B, B, TRUE, FALSE, th), crossprod(B))
		expect_identical(lame:::lde_backsolve_t_cpp(ch, B, th), backsolve(ch, B, transpose = TRUE))
	}
})

test_that("the compiled recursions equal the R recursions", {
	set.seed(42)
	q = 24
	Tt = 4L
	Si = lapply(seq_len(Tt), function(t) dk_spd_inverse(q))
	C = lapply(seq_len(Tt), function(t) matrix(rnorm(q * 5), q))
	b = runif(q)
	w = C
	for (t in 2:Tt) w[[t]] = C[[t]] + b * (Si[[t - 1L]] %*% w[[t - 1L]])
	Y = vector("list", Tt)
	Y[[Tt]] = Si[[Tt]] %*% w[[Tt]]
	for (t in (Tt - 1L):1L) Y[[t]] = Si[[t]] %*% (w[[t]] + b * Y[[t + 1L]])
	expect_identical(lame:::lde_xx_solve_cpp(Si, C, b, 2L), Y)
	Om = vector("list", Tt)
	Ol = vector("list", Tt - 1L)
	Om[[Tt]] = Si[[Tt]]
	for (t in (Tt - 1L):1L) {
		Z = b * Si[[t]]
		Ol[[t]] = colSums(Z * Om[[t + 1L]])
		Om[[t]] = Si[[t]] + crossprod(Z, Om[[t + 1L]] %*% Z)
	}
	expect_identical(lame:::lde_omega_cpp(Si, b, TRUE, 2L), list(diag = Om, lag = Ol))
	chz = chol(crossprod(matrix(rnorm(25), 5)) + diag(5))
	Xt = lapply(Y, function(y) backsolve(chz, t(y), transpose = TRUE))
	vs = sapply(Xt, function(x) colSums(x^2))
	cl = sapply(1:(Tt - 1L), function(t) colSums(Xt[[t]] * Xt[[t + 1L]]))
	expect_identical(lame:::lde_post_sums_cpp(chz, Y, 2L), list(vs = vs, cl = cl))
})

test_that("inputs with a missing entry or dimnames are left to R", {
	A = matrix(c(1, NA, 3, 4), 2)
	B = matrix(1:4 + 0, 2, dimnames = list(c("a", "b"), NULL))
	expect_null(lame:::lde_mm_cpp(A, A, FALSE, FALSE, 1L))
	expect_null(lame:::lde_mm_cpp(B, B, FALSE, FALSE, 1L))
	expect_null(lame:::lde_xx_solve_cpp(list(A), list(A), 1, 1L))
})
