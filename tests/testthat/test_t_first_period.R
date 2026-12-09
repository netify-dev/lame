# the first period of the t kind: a Student-t of scale sigma_uv / sqrt(1 - rho_uv^2), drawn as a gaussian
# with its own weight (src/dynamic_latent_factors.cpp)
skip_on_cran()

# z of a mean against its expectation, the Monte Carlo error from the draws
tfp_z = function(x, m) (mean(x) - m) / (sd(x) / sqrt(length(x)))

test_that('lame() draws the first-period weights of a t fit and carries them across a resume', {
	set.seed(61)
	n = 10L; N = 4L
	nm = sprintf('a%02d', 1:n)
	Y = lapply(1:N, function(t) {
		y = matrix(rbinom(n * n, 1, 0.3), n, n, dimnames = list(nm, nm))
		diag(y) = NA
		y
	})
	names(Y) = paste0('t', 1:N)
	a = list(Y = Y, family = 'binary', R = 2, dynamic_uv = TRUE, dynamic_uv_kind = 't', burn = 20, nscan = 40,
		odens = 2, chains = 1, verbose = FALSE, plot = FALSE, prior = list(als_start = FALSE))
	f = suppressWarnings(suppressMessages(do.call(lame, a)))
	lam = f$start_vals$checkpoint_state$values$lambda_u
	expect_equal(dim(lam), c(n, N))
	expect_true(all(is.finite(lam) & lam > 0))
	expect_false(all(lam[, 1] == 1))
	expect_true(all(is.finite(f$rho_uv)) && all(is.finite(f$sigma_uv)))
	a2 = a; a2$start_vals = f$start_vals; a2$burn = 0; a2$nscan = 10; a2$odens = 1
	f2 = suppressWarnings(suppressMessages(do.call(lame, a2)))
	expect_true(all(is.finite(f2$rho_uv)))
})
