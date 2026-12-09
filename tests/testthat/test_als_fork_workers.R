library(lame)
skip_on_cran()
skip_on_os("windows")

# a bootstrap and a multistart fit are the same on one forked worker and on two, and a fit inside a
# user's own forked workers is the fit run directly

fork_fixture = function(n = 16, Tt = 3, seed = 4417L) {
	set.seed(seed)
	u = matrix(rnorm(n * 2, 0, 1), n, 2)
	v = matrix(rnorm(n * 2, 0, 1), n, 2)
	lapply(seq_len(Tt), function(t) {
		z = 1 * (tcrossprod(u, v) + matrix(rnorm(n * n), n) > 0)
		diag(z) = NA_real_
		z
	})
}

fit_with_cores = function(cores, ...) {
	old = options(lame.cores = cores)
	on.exit(options(old))
	set.seed(5)
	fit = suppressWarnings(lame_als(..., verbose = FALSE))
	fit$call = NULL
	list(fit = fit, rng = .Random.seed)
}

test_that("a multistart fit is the same on one worker and on two", {
	y = fork_fixture()
	one = fit_with_cores(1L, y, R = 1, family = "binary", multistart = "full")
	two = fit_with_cores(2L, y, R = 1, family = "binary", multistart = "full")
	expect_identical(two$fit, one$fit)
})

test_that("a bootstrap is the same on one worker and on two", {
	y = fork_fixture()
	one = fit_with_cores(1L, y, R = 0, family = "binary", bootstrap = 30L)
	two = fit_with_cores(2L, y, R = 0, family = "binary", bootstrap = 30L)
	expect_identical(two$fit, one$fit)
	expect_identical(two$rng, one$rng)
})

test_that("a fit inside parallel::mclapply() is the fit run directly", {
	y = fork_fixture()
	direct = fit_with_cores(2L, y, R = 0, family = "binary", bootstrap = 30L)
	inside = parallel::mclapply(1:2, function(i) {
		fit_with_cores(2L, y, R = 0, family = "binary", bootstrap = 30L)
	}, mc.cores = 2)
	expect_identical(inside[[1]]$fit, direct$fit)
	expect_identical(inside[[2]]$fit, direct$fit)
})
