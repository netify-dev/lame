# prior$beta0_mean and prior$beta0_var set the first-state prior of every rw1 path

b0p_net = function(n = 10, periods = 4, family = "normal", seed = 3) {
	set.seed(seed)
	rn = paste0("r", seq_len(n))
	a = rnorm(n, 0, 0.5)
	one = function(t) {
		x = matrix(rnorm(n * n), n, n, dimnames = list(rn, rn))
		eta = 0.5 * x + outer(a, a, "+") + matrix(rnorm(n * n), n, n)
		Y = switch(family, binary = 1 * (eta > 0), ordinal = matrix(findInterval(eta, c(-0.5, 0.5)) + 1, n, n), eta)
		diag(Y) = NA
		dimnames(Y) = list(rn, rn)
		list(Y = Y, X = array(x, c(n, n, 1), dimnames = list(rn, rn, "x")))
	}
	d = lapply(seq_len(periods), one)
	nm = paste0("t", seq_len(periods))
	list(Y = stats::setNames(lapply(d, `[[`, "Y"), nm), X = stats::setNames(lapply(d, `[[`, "X"), nm))
}
b0p_fit = function(d, ...) {
	suppressWarnings(lame(d$Y, Xdyad = d$X, R = 0, chains = 1, seed = 5, verbose = FALSE, ...))
}

test_that("beta0_mean and beta0_var are refused by a fit without an rw1 path, and checked", {
	withr::local_options(lame.chains = 1)
	d = b0p_net()
	short = list(burn = 2, nscan = 4, odens = 1)
	call = function(...) do.call(b0p_fit, c(list(d), short, list(...)))
	expect_error(call(prior = list(beta0_mean = 1)), class = "lame_prior_unused")
	expect_error(call(dynamic_beta = "dyad", prior = list(beta0_var = 2)), class = "lame_prior_unused")
	expect_error(
		call(dynamic_beta = TRUE, dynamic_beta_kind = "rw2", prior = list(beta0_mean = 1)),
		class = "lame_prior_unused"
	)
	expect_error(
		call(dynamic_beta = TRUE, dynamic_beta_kind = "matern32", prior = list(beta0_var = 1)),
		class = "lame_prior_unused"
	)
	expect_error(call(dynamic_beta = "intercept", prior = list(beta0_mean = 1)), class = "lame_prior_unused")
	# the intercept that dynamic_ab adds takes the kind rw2: no rw1 path
	expect_error(
		call(dynamic_ab = TRUE, dynamic_beta_kind = "rw2", prior = list(beta0_mean = 1)),
		class = "lame_prior_unused"
	)
	expect_error(call(dynamic_ab = TRUE, prior = list(beta0_mean = c(1, 2))), class = "lame_prior_invalid")
	expect_error(call(dynamic_ab = TRUE, prior = list(beta0_var = 0)), class = "lame_prior_invalid")
	expect_error(call(dynamic_ab = TRUE, prior = list(beta0_mean = NA_real_)), class = "lame_prior_invalid")
	# accepted with an rw1 path
	expect_s3_class(call(dynamic_ab = TRUE, prior = list(beta0_mean = 1, beta0_var = 2)), "lame")
	expect_s3_class(call(dynamic_ab = TRUE, dynamic_beta = "dyad", prior = list(beta0_mean = 1)), "lame")
	expect_s3_class(call(dynamic_beta = "dyad", dynamic_beta_kind = "rw1", prior = list(beta0_var = 2)), "lame")
})

test_that("the intercept that dynamic_ab adds moves by its kind's path", {
	gen = lame:::.lame_core_gen
	e = list(beta_dyn = list(any = TRUE), dynamic_ab = TRUE, dynamic_intercept_from_ab = TRUE, dyn_beta_req = FALSE)
	expect_false(gen(c(e, list(beta_kind_by_group = c(intercept = "rw1")))))
	expect_true(gen(c(e, list(beta_kind_by_group = c(intercept = "rw2")))))
	expect_true(gen(c(e, list(beta_kind_by_group = c(intercept = "matern32")))))
})

test_that("the intercept path of dynamic_ab starts from N(beta0_mean, beta0_var)", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	# data-induced ordinal cutpoints take the place of the intercept: the fit has no path
	d = b0p_net(family = "ordinal")
	expect_warning(
		{
			f = lame(d$Y, Xdyad = d$X, family = "ordinal", intercept = TRUE, dynamic_ab = TRUE, R = 0, burn = 20, nscan = 40, odens = 2, verbose = FALSE, seed = 1)
		},
		class = "lame_ordinal_intercept"
	)
	expect_false("intercept" %in% dimnames(f$BETA)[[2]])
	# a normal response: a tight prior far from the data's level carries the first period with it
	d = b0p_net()
	f0 = b0p_fit(d, dynamic_ab = TRUE, burn = 200, nscan = 1000, odens = 5)
	f1 = b0p_fit(
		d,
		dynamic_ab = TRUE,
		burn = 200,
		nscan = 1000,
		odens = 5,
		prior = list(beta0_mean = 5, beta0_var = 0.01)
	)
	expect_lt(abs(mean(f0$BETA[, "intercept", 1])), 1)
	expect_gt(mean(f1$BETA[, "intercept", 1]), 4)
})

test_that("a negative rho_ab or rho_uv draw is refused over a fractional forecast gap", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	d = b0p_net(periods = 5)
	f = b0p_fit(d, dynamic_ab = TRUE, burn = 50, nscan = 200, odens = 2)
	neg = f
	neg$rho_ab[] = -0.5
	expect_error(lame:::.forecast_lame(neg, h = 1, future_gaps = 0.5), class = "lame_beta_transition")
	expect_error(lame:::.forecast_lame(neg, h = 1, future_gaps = 0.5), "rho_ab")
	expect_no_error(lame:::.forecast_lame(neg, h = 1, future_gaps = 2))
	expect_no_error(lame:::.forecast_lame(f, h = 1, future_gaps = 0.5))
	f = suppressWarnings(lame(
		d$Y,
		Xdyad = d$X,
		R = 1,
		dynamic_uv = TRUE,
		chains = 1,
		seed = 5,
		verbose = FALSE,
		burn = 50,
		nscan = 200,
		odens = 2
	))
	neg = f
	neg$rho_uv[] = -0.5
	expect_error(lame:::.forecast_lame(neg, h = 1, future_gaps = 0.5), class = "lame_beta_transition")
	expect_error(lame:::.forecast_lame(neg, h = 1, future_gaps = 0.5), "rho_uv")
	expect_no_error(lame:::.forecast_lame(neg, h = 1, future_gaps = 2))
})
