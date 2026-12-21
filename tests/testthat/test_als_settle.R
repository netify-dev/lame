library(lame)
skip_on_cran()

# a fast fit that does not settle ends in a fit: an unsettled mode is continued with the reweighting map
# relaxed, a refinement stopped at its iteration limit runs again with a larger budget, and what still
# does not settle is returned at its last iterate with the warning lame_als_unsettled

# a sparse network with an empty block (sex homophily, no female-female ties), node covariates on both sides
settle_net = function(n, seed, mu) {
	set.seed(seed); nm = sprintf("a%02d", seq_len(n)); f = rep(0:1, length.out = n); g = sample(7:12, n, TRUE)
	same = outer(f, f, "==") * 1; sg = outer(g, g, "==") * 1; gd = abs(outer(g, g, "-"))
	eta = mu + 0.4 * same + 0.5 * sg - 0.4 * gd + outer(rnorm(n, 0, 0.6), rnorm(n, 0, 0.6), "+")
	Y = 1 * (eta + matrix(rnorm(n * n), n) > 0); diag(Y) = NA
	Y[f == 1, f == 1][is.finite(Y[f == 1, f == 1])] = 0
	Y[sample(which(is.finite(Y)), round(0.15 * sum(is.finite(Y))))] = NA
	dimnames(Y) = list(nm, nm)
	X = array(c(same, sg, gd), c(n, n, 3), dimnames = list(nm, nm, c("same_f", "same_g", "gdiff")))
	W = cbind(f = f, g = g); rownames(W) = nm
	list(Y = Y, X = X, W = W)
}
settle_fit = function(d, ...) {
	w = character()
	fit = withCallingHandlers(
		ame_als(d$Y, Xdyad = d$X, Xrow = d$W, Xcol = d$W, family = "binary", R = 0, verbose = FALSE, ...),
		warning = function(x) { w <<- c(w, class(x)[1]); invokeRestart("muffleWarning") },
		message = function(m) invokeRestart("muffleMessage")
	)
	list(fit = fit, warnings = w)
}

test_that("a mode whose reweighting map cycles around its fixed point settles with the map relaxed", {
	# the full map cycles along the separated female block and stops as stalled, without a new low of its
	# residual in .ae_irls_stall steps (seed 204, one network in 240: the networks of seeds 63, 11 and 24 settle
	# without the relaxation, the first under the coefficient prior at the sampler's weight, the others once the
	# objective that accepts a step reads the cells that hold an outcome alone)
	r = settle_fit(settle_net(40, 204, -3))
	f = r$fit
	expect_true(f$converged)
	expect_false("lame_als_unsettled" %in% r$warnings)
	expect_true("lame_als_separation" %in% r$warnings)
	rx = f$irls_diagnostics$relaxed
	expect_identical(rx$first_termination, "stalled")
	expect_lt(rx$omega, 1)
	expect_true(isTRUE(f$irls_diagnostics$pass))
	expect_true(all(is.finite(sqrt(diag(vcov(f))))))
})

test_that("a refinement stopped at its iteration limit runs again with a larger budget", {
	r = settle_fit(settle_net(60, 65, -3))
	f = r$fit
	expect_true(f$converged)
	expect_false("lame_als_unsettled" %in% r$warnings)
	expect_identical(f$eb$variational$extended, lame:::.ae_mf_extend)
	expect_true(f$eb$variational$converged)
})

test_that("a rank-0 fit that cannot settle in its budget is returned at its last iterate with a warning", {
	d = settle_net(40, 63, -3)
	w = NULL
	f = withCallingHandlers(
		ame_als(d$Y, Xdyad = d$X, Xrow = d$W, Xcol = d$W, family = "binary", R = 0, max_iter = 2, verbose = FALSE),
		lame_als_unsettled = function(x) { w <<- x; invokeRestart("muffleWarning") },
		warning = function(x) invokeRestart("muffleWarning")
	)
	expect_s3_class(w, "lame_als_unsettled")
	expect_match(conditionMessage(w), "no lower rank to return in its place, so its last iterate is returned", fixed = TRUE)
	expect_match(conditionMessage(w), "max_iter")
	expect_false(f$converged)
	un = f$eb$unsettled
	expect_identical(un$rank, 0L)
	expect_identical(un$lower, "none")
	expect_identical(un$stage, "posterior mode")
	expect_identical(un$termination, "iteration limit")
	expect_true(is.na(f$eb$log_marginal))
	expect_true(all(is.finite(coef(f))))
	expect_true(all(is.finite(sqrt(diag(vcov(f))))))
})

test_that("a conditional step that fails numerically ends the reweighting at the last accepted iterate", {
	d = settle_net(40, 63, -3)
	bcd = lame:::.ae_bcd_fit
	calls = 0L
	local_mocked_bindings(
		.ae_bcd_fit = function(...) {
			calls <<- calls + 1L
			if (calls > 3L) cli::cli_abort("A linear system of the ALS fit could not be solved.", class = "lame_als_numerical")
			bcd(...)
		},
		.package = "lame"
	)
	r = settle_fit(d)
	expect_true("lame_als_unsettled" %in% r$warnings)
	expect_false(r$fit$converged)
	expect_identical(r$fit$eb$unsettled$termination, "numerical failure of the conditional step")
	expect_true(all(is.finite(coef(r$fit))))
})

test_that("a covariate that separates every cell gives a finite fit held by the coefficient prior; an all-zero network is refused", {
	set.seed(3)
	n = 30
	Xd = matrix(sample(c(-1, 1), n * n, TRUE) * runif(n * n, 1, 2), n)
	Y = 1 * (Xd > 0); diag(Y) = NA
	w = character()
	f = withCallingHandlers(
		ame_als(Y, Xdyad = Xd, R = 0, family = "binary", verbose = FALSE),
		warning = function(x) { w <<- c(w, class(x)[1]); invokeRestart("muffleWarning") }
	)
	expect_true(f$converged)
	expect_true("lame_als_separation" %in% w)
	expect_true(f$eb$coef_separation$separated)
	expect_true(all(is.finite(coef(f))))
	# every observed cell a non-tie: a constant network, refused on every route
	Y0 = Y; Y0[!is.na(Y0)] = 0
	expect_error(
		suppressWarnings(ame_als(Y0, Xdyad = Xd, R = 0, family = "binary", verbose = FALSE)),
		class = "lame_constant_network",
		regexp = "is constant"
	)
})

test_that("a count correlation outside the numeric range is not estimated, with the reason", {
	set.seed(4)
	n = 10
	y = matrix(rpois(n * n, 2), n); diag(y) = NA
	y = array(y, c(n, n, 1))
	eta = array(log(2), c(n, n, 1))
	pr = lame:::.ae_poisson_pair_rho
	r1 = pr(y, eta, NaN)
	expect_true(is.na(r1$rho)); expect_false(r1$identified); expect_identical(r1$reason, "latent count variance not finite")
	r2 = pr(y, eta, 800)
	expect_true(is.na(r2$rho)); expect_identical(r2$reason, "count covariance beyond the numeric range")
	z = array(0, c(n, n, 1)); diag(z[, , 1]) = NA
	r3 = pr(z, array(-800, c(n, n, 1)), 0.5)
	expect_true(is.na(r3$rho)); expect_identical(r3$reason, "count covariance not evaluable at the fitted means")
	r4 = pr(y, array(-400, c(n, n, 1)), 0.5)
	expect_true(is.na(r4$rho)); expect_identical(r4$reason, "reciprocal count information underflowed at the fitted means")
	# a regular count fit estimates it
	expect_true(pr(y, eta, 0.5)$identified)
})
