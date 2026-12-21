# a value spelled as R users produce it (taken from a named vector, abbreviated) is the value it names:
# the fit equals the fit of the plain spelling (all of these gave another model or lost draws in 1.4.4)

sp_panel = function(nr = 8, nc = nr, tt = 3, seed = 11) {
	set.seed(seed)
	Y = array(rnorm(nr * nc * tt), c(nr, nc, tt), dimnames = list(paste0("r", 1:nr), paste0(if (nr == nc) "r" else "c", 1:nc), paste0("t", 1:tt)))
	X = array(rnorm(nr * nc * tt), c(nr, nc, 1, tt), dimnames = list(dimnames(Y)[[1]], dimnames(Y)[[2]], "x", dimnames(Y)[[3]]))
	if (nr == nc) for (t in 1:tt) diag(Y[, , t]) = NA
	list(Y = Y, X = X)
}

sp_fit = function(...) suppressWarnings(suppressMessages(lame(..., burn = 10, nscan = 40, odens = 2, chains = 1, seed = 3,
	verbose = FALSE, gof = FALSE, plot = FALSE)))

test_that("a named dynamic_beta_kind is the kind it names", {
	skip_on_cran()
	d = sp_panel()
	plain = sp_fit(d$Y, Xdyad = d$X, R = 0, dynamic_ab = TRUE, dynamic_beta = "dyad", dynamic_beta_kind = "ar1")
	named = sp_fit(d$Y, Xdyad = d$X, R = 0, dynamic_ab = TRUE, dynamic_beta = "dyad", dynamic_beta_kind = c(k = "ar1"))
	expect_identical(named$BETA, plain$BETA)
	expect_identical(named$RHO_BETA, plain$RHO_BETA)
	# the intercept that dynamic_ab moves stays a random walk
	expect_identical(named$dynamic_beta_kind_by_block[["intercept"]], "rw1")
	part = sp_fit(d$Y, Xdyad = d$X, R = 0, dynamic_beta = "dyad", dynamic_beta_kind = "mat")
	expect_error(sp_fit(d$Y, Xdyad = d$X, R = 0, dynamic_beta = "dyad", dynamic_beta_kind = "rw"), "dynamic_beta_kind")
	expect_identical(part$BETA, sp_fit(d$Y, Xdyad = d$X, R = 0, dynamic_beta = "dyad", dynamic_beta_kind = "matern32")$BETA)
})

test_that("a named dynamic_beta_per_actor is the side it names", {
	skip_on_cran()
	d = sp_panel()
	for (side in c("row", "col")) {
		plain = sp_fit(d$Y, Xdyad = d$X, R = 0, dynamic_beta_per_actor = side, per_actor_covariate_idx = 1L)
		named = sp_fit(d$Y, Xdyad = d$X, R = 0, dynamic_beta_per_actor = c(x = side), per_actor_covariate_idx = 1L)
		expect_identical(named$BETA, plain$BETA, info = side)
		expect_identical(named$THETA_ACTOR, plain$THETA_ACTOR, info = side)
		expect_identical(named$dynamic_beta_per_actor, side)
	}
})

test_that("a named rank keeps the factor draws of a two-mode fit", {
	skip_on_cran()
	d = sp_panel(8, 6)
	plain = sp_fit(d$Y, Xdyad = d$X, mode = "bipartite", R_row = 1, R_col = 1)
	named = sp_fit(d$Y, Xdyad = d$X, mode = "bipartite", R_row = c(a = 1), R_col = c(b = 1))
	expect_false(is.null(named$U_sd))
	expect_false(anyNA(named$G_samples))
	expect_identical(named$U_sd, plain$U_sd)
	expect_identical(named$BETA, plain$BETA)
	expect_no_error(suppressMessages(simulate(named, nsim = 2)))
	named_r = sp_fit(d$Y, Xdyad = d$X, mode = "bipartite", R = c(r = 1))
	expect_false(is.null(named_r$V_sd))
})

test_that("choices of methods are read as the choice they name", {
	skip_on_cran()
	d = sp_panel()
	fit = sp_fit(d$Y, Xdyad = d$X, R = 0)
	s0 = suppressMessages(simulate(fit, nsim = 2, seed = 1))
	expect_identical(suppressMessages(simulate(fit, nsim = 2, seed = 1, start_from = c(x = "posterior"))), s0)
	expect_identical(suppressMessages(simulate(fit, nsim = 2, seed = 1, start_from = "pos")), s0)
	expect_identical(colnames(as_draws(fit, include = "bet")), colnames(as_draws(fit, include = "beta")))
	expect_error(as_draws(fit, include = "BETA"), "rho_uv")
	expect_identical(predict(fit, type = "resp"), predict(fit, type = "response"))
})
