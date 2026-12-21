# the rank law of the dynamic fast route (lame(method = "als") with dynamic_ab, dynamic_beta or dynamic_uv): a fit
# keeps no factor column without a product; it fits the next rank down, one rank at a time, and a fit that keeps
# fewer factors than asked for is the direct fit of the rank it keeps (.lde_zero_columns, .lde_dynamic_fit).
# Before, a binary panel of true rank 1 asked for rank 5 reported five columns, four of them at 1e-17, and its
# product shrank to a fifth of the rank-1 fit's

drl_panel = function(seed, R = 1L, family = "binary", n = 15L, Tt = 3L) {
	set.seed(seed)
	nm = sprintf("a%02d", seq_len(n))
	U = matrix(rnorm(n * max(R, 1L)), n) * (R > 0L); V = matrix(rnorm(n * max(R, 1L)), n) * (R > 0L)
	a = rnorm(n, 0, 0.5); b = rnorm(n, 0, 0.5)
	setNames(lapply(seq_len(Tt), function(t) {
		eta = -0.3 + outer(a, b, "+") + U %*% t(V)
		e = matrix(rnorm(n * n), n)
		y = switch(family, normal = eta + e, binary = 1 * (eta + e > 0), poisson = matrix(rpois(n * n, exp(pmin(eta / 2 + 0.5, 4))), n))
		diag(y) = NA
		dimnames(y) = list(nm, nm)
		y
	}), paste0("t", seq_len(Tt)))
}
drl_fit = function(Y, R, family = "binary", ...) suppressWarnings(suppressMessages(lame(Y, R = R, family = family, method = "als", verbose = FALSE, ...)))
drl_col_max = function(f) {
	U = f$U; V = f[["V"]]
	if (length(dim(U)) == 2L) { U = array(U, c(dim(U), 1L)); V = array(V, c(dim(V), 1L)) }
	vapply(seq_len(dim(U)[2L]), function(k) max(vapply(seq_len(dim(U)[3L]), function(t) max(abs(U[, k, t])) * max(abs(V[, k, t])), 0)), 0)
}

test_that("a rank above what the panel holds returns the direct fit of the rank kept, and the rank kept never falls", {
	skip_on_cran()
	Y = drl_panel(616)
	for (arg in list(list(dynamic_ab = TRUE), list(dynamic_beta = TRUE))) {
		fits = lapply(1:3, function(R) do.call(drl_fit, c(list(Y, R), arg)))
		kept = vapply(fits, function(f) f$R, 1L)
		expect_true(all(diff(kept) >= 0L))
		expect_true(all(kept <= 1:3))
		for (k in 1:3) {
			f = fits[[k]]
			if (f$R > 0L) expect_true(all(drl_col_max(f) >= 1e-4))
			if (f$R < k) {
				expect_identical(f$R_requested, as.integer(k))
				expect_identical(f$eb$retirement$effective_rank, f$R)
				expect_identical(f$eb$retirement$steps[[1L]]$reason, "no product")
				direct = fits[[f$R]]
				expect_equal(coef(f), coef(direct), tolerance = 1e-10)
				expect_equal(unlist(fitted(f)), unlist(fitted(direct)), tolerance = 1e-10)
				expect_equal(vcov(f), vcov(direct), tolerance = 1e-10)
				expect_equal(sd(as.numeric(f$UVPM)), sd(as.numeric(direct$UVPM)), tolerance = 1e-10)
			}
		}
	}
})

test_that("a panel without a product steps down to rank 0 and says so", {
	skip_on_cran()
	Y = drl_panel(8, R = 0L)
	m = NULL
	f = withCallingHandlers(lame(Y, R = 2, family = "binary", method = "als", dynamic_ab = TRUE, verbose = FALSE),
		lame_als_retirement = function(cnd) { m <<- cnd; invokeRestart("muffleMessage") },
		message = function(cnd) invokeRestart("muffleMessage"), warning = function(cnd) invokeRestart("muffleWarning"))
	expect_s3_class(m, "lame_als_retirement")
	expect_identical(f$R, 0L)
	expect_identical(f$R_requested, 2L)
	expect_identical(vapply(f$eb$retirement$steps, function(z) z$rank, 1L), c(2L, 1L))
	direct = drl_fit(Y, 0, dynamic_ab = TRUE)
	expect_equal(coef(f), coef(direct), tolerance = 1e-10)
	expect_equal(vcov(f), vcov(direct), tolerance = 1e-10)
})

test_that("empty columns are found in moving positions, in a symmetric fit's scale and on either side of a two-mode product", {
	U = array(0, c(4, 2, 3)); V = array(0, c(5, 2, 3))
	U[, 1, ] = 1; V[, 1, ] = 0.5; U[, 2, 2] = 1e-3; V[, 2, 2] = 1e-3
	expect_identical(lame:::.lde_zero_columns(list(U = U, V = V), 1), c(FALSE, TRUE))
	expect_identical(lame:::.lde_zero_columns(list(U = U, V = V), 1e-3), c(FALSE, FALSE))
	S = matrix(1, 4, 2)
	expect_identical(lame:::.lde_zero_columns(list(U = S, V = S, L = c(2, 1e-9)), 1), c(FALSE, TRUE))
	G = diag(c(1, 0), 2)
	expect_identical(lame:::.lde_zero_columns(list(U = matrix(1, 4, 2), V = matrix(1, 5, 2), G = G), 1), c(FALSE, TRUE))
	expect_identical(lame:::.lde_zero_columns(list(U = matrix(1, 4, 2), V = matrix(1, 5, 2), G = diag(2)), 1), c(FALSE, FALSE))
})
