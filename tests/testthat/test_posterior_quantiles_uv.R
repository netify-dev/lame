# posterior_quantiles(component = "UV") on fits with static and moving positions

test_that("posterior_quantiles of the multiplicative term covers static and moving positions", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	set.seed(4)
	n = 8
	act = paste0("a", seq_len(n))
	Y = lapply(1:3, function(t) { y = matrix(rnorm(n * n), n, n, dimnames = list(act, act)); diag(y) = NA; y })
	for (dyn in c(FALSE, TRUE)) {
		fit = suppressMessages(lame(
			Y,
			R = 1,
			dynamic_uv = dyn,
			burn = 20,
			nscan = 100,
			odens = 5,
			verbose = FALSE,
			seed = 1,
			posterior_opts = posterior_options(save_UV = TRUE)
		))
		set.seed(9)
		expect_no_warning(
			expect_no_message({
				q = posterior_quantiles(fit, component = "UV", probs = c(0.1, 0.9))
			})
		)
		set.seed(9)
		s = suppressMessages(simulate_posterior(fit, "UV", n_samples = NULL))
		lead = dim(s)[-length(dim(s))]
		expect_identical(dim(q), c(lead, 2L), info = dyn)
		expect_identical(dimnames(q)[[length(dim(q))]], c("q10", "q90"))
		# the actor (and period) names of the posterior mean
		expect_identical(dimnames(q)[seq_along(lead)], dimnames(fit$UVPM), info = dyn)
		expect_identical(dimnames(q)[[1L]], act)
		# one cell (and its last period) against quantile() of its draws
		draws = if (dyn) s[2, 3, 3, ] else s[2, 3, ]
		idx = c(2, 3, if (dyn) 3)
		expect_equal(unname(q[rbind(c(idx, 1))]), unname(quantile(draws, 0.1, na.rm = TRUE)), info = dyn)
	}
})
