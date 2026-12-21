.bootstrap_convergence_fixture = function() {
	set.seed(813114L);y = lapply(1:3, function(t) {z = matrix(rnorm(144), 12);diag(z) = NA_real_;z})
	lame_als(y, R = 0, family = 'normal', verbose = FALSE)
}

test_that("bootstrap retries the same data and returns only converged refits", {
	# the test counts the refits in this process
	withr::local_options(lame.cores = 1L)
	f = .bootstrap_convergence_fixture();data = list();budgets = integer()
	local_mocked_bindings(ame_als_refit = function(object, Y_new, max_iter, ...) {
		data[[length(data) + 1L]] <<- Y_new;budgets <<- c(budgets, max_iter)
		object$converged = max_iter >= 40L;object
	}, .package = 'lame')
	set.seed(461L);before = .Random.seed
	b = ame_als_bootstrap(f, R = 40, max_iter = 10L, seed = 92511L, verbose = FALSE)
	expect_identical(.Random.seed, before)
	expect_true(all(b$boot_converged))
	expect_equal(b$n_nonconverged, 0)
	expect_equal(b$boot_refit_attempts, rep(2L, 40))
	expect_equal(b$boot_refit_iterations, rep(40L, 40))
	expect_equal(budgets, rep(c(10L, 40L), 40))
	for (k in 1:40) expect_identical(data[[2 * k - 1]], data[[2 * k]])
})

test_that("a bootstrap cannot turn unfinished refits into intervals", {
	# the test counts the refits in this process
	withr::local_options(lame.cores = 1L)
	f = .bootstrap_convergence_fixture();calls = 0L
	local_mocked_bindings(ame_als_refit = function(object, ...) {
		calls <<- calls + 1L;object$converged = FALSE;object
	}, .package = 'lame')
	error = tryCatch(ame_als_bootstrap(f, R = 40, max_iter = 2L, seed = 411, verbose = FALSE), error = identity)
	expect_s3_class(error, 'lame_als_bootstrap_convergence')
	# the warm start, the cold start and the start at the replicate's mode are each tried at the budget and at
	# four times it
	# 40 replicates may drop two (5 percent; a third is drawn for the 39 a 95% interval needs): the run stops
	# at the third dropped, reporting the first
	expect_equal(error$replicate, 1L);expect_false(error$fit$converged);expect_equal(calls, 18L)
	expect_equal(error$n_failed, 3L);expect_equal(error$max_failed, 2L);expect_equal(error$n_total, 40L)
	f$converged = FALSE
	expect_error(ame_als_bootstrap(f, R = 40, verbose = FALSE), class = 'lame_als_bootstrap_convergence')
	expect_equal(calls, 18L)
})

test_that("the bootstrap honors explicit refit controls", {
	# the test counts the refits in this process
	withr::local_options(lame.cores = 1L)
	f = .bootstrap_convergence_fixture();budgets = integer();tolerances = numeric()
	local_mocked_bindings(ame_als_refit = function(object, max_iter, tol, ...) {
		budgets <<- c(budgets, max_iter);tolerances <<- c(tolerances, tol);object
	}, .package = 'lame')
	b = ame_als_bootstrap(f, R = 40, max_iter = 17L, tol = 1e-8, seed = 411, verbose = FALSE)
	expect_equal(budgets, rep(17L, 40));expect_equal(tolerances, rep(1e-8, 40))
	expect_equal(b$boot_refit_attempts, rep(1L, 40))
})

# a replicate that neither the warm nor the cold start settles is started where a fit starts, at the posterior
# mode of its own data (.ae_mode_at_rank, .ae_mf_refit; the next test). Of these forty replicates of a weakly
# determined rank-2 product one is dropped at the bootstrap's own tolerance (1e-4) and two when asked to settle
# to 1e-6: one comes to rest too slowly (a step of 5e-6 after 4,000 iterations), one has no improving step
test_that("the bootstrap of a weakly determined binary product keeps its replicates at both tolerances", {
	skip_on_cran()
	s = Filter(function(s) identical(s$name, "binary symmetric R2"), stt_states_als())[[1]]
	f = suppressWarnings(suppressMessages(s$build()))
	b = suppressWarnings(suppressMessages(ame_als_bootstrap(f, R = 40, seed = 1, verbose = FALSE)))
	expect_identical(b$refit_tol, 1e-4)
	expect_lte(b$n_failed, 1L)
	expect_equal(b$n_total, 40L)
	expect_equal(coef(b), coef(f))
	tight = suppressWarnings(suppressMessages(ame_als_bootstrap(f, R = 40, seed = 1, tol = 1e-6, verbose = FALSE)))
	expect_lte(tight$n_failed, 2L)
	expect_lte(tight$n_total, 41L)
	# the tolerance of the replicates moves a standard error by less than the bootstrap's own Monte Carlo error
	expect_lt(max(abs(sqrt(diag(vcov(tight))) / sqrt(diag(vcov(b))) - 1)), 0.1)
})

# the start at the mode is the start of a fit: a refit begun there on new data is the fit of those data
test_that("a refit started at the posterior mode of new data is the fit of those data", {
	skip_on_cran()
	sim = function(fam, sym, seed, n = 14) {
		set.seed(seed)
		u = rnorm(n); v = if (sym) u else rnorm(n); a = rnorm(n, 0, .4); b = if (sym) a else rnorm(n, 0, .4)
		x = matrix(rnorm(n * n), n, n); e = matrix(rnorm(n * n), n, n)
		if (sym) { x = (x + t(x)) / 2; e = (e + t(e)) / sqrt(2) }
		eta = 0.2 + 0.6 * x + outer(a, b, "+") + 1.2 * outer(u, v)
		y = switch(fam, normal = eta + e, binary = 1 * (eta + e > 0), poisson = matrix(rpois(n * n, exp(0.5 * eta)), n, n))
		if (sym) y[lower.tri(y)] = t(y)[lower.tri(y)]
		diag(y) = NA; dimnames(y) = dimnames(x) = list(paste0("a", seq_len(n)), paste0("a", seq_len(n)))
		list(y = y, x = x)
	}
	quiet = function(e) suppressWarnings(suppressMessages(e))
	for (fam in c("normal", "binary", "poisson")) for (sym in c(FALSE, TRUE)) {
		d = sim(fam, sym, 71); d2 = sim(fam, sym, 72)
		f = quiet(ame_als(d$y, Xdyad = d$x, R = 1, family = fam, symmetric = sym, verbose = FALSE))
		g = quiet(ame_als(d2$y, Xdyad = d2$x, R = 1, family = fam, symmetric = sym, verbose = FALSE))
		info = paste(fam, if (sym) "symmetric" else "directed")
		expect_identical(g$R, f$R, info = info)
		r = withr::with_options(list(lame.refit_from_mode = TRUE),
			quiet(ame_als_refit(f, Y_new = d2$y, X_new = array(d2$x, c(dim(d2$x), 1L, 1L), c(dimnames(d2$x), list(dimnames(f$X)[[3L]], NULL))), max_iter = 200, tol = 1e-6)))
		expect_true(r$converged, info = info)
		expect_lt(max(abs(coef(r) - coef(g))), 5e-4, label = paste("coefficients,", info))
	}
})
