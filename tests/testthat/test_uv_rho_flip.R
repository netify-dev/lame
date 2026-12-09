# mirror of the persistence of dynamic latent paths and gauge of the stored draws

# stationary AR(1) paths of one side
urf_paths = function(n, R, N, rho, sigma) {
	X = array(0, c(n, R, N))
	X[, , 1] = rnorm(n * R, 0, sigma / sqrt(1 - rho^2))
	for (t in seq_len(N)[-1]) X[, , t] = rho * X[, , t - 1] + rnorm(n * R, 0, sigma)
	X
}

# log density of the stationary AR(1) prior of the paths
urf_log_prior = function(X, rho, sigma) {
	N = dim(X)[3]
	lp = sum(dnorm(X[, , 1], 0, sigma / sqrt(1 - rho^2), log = TRUE))
	for (t in seq_len(N)[-1]) lp = lp + sum(dnorm(X[, , t], rho * X[, , t - 1], sigma, log = TRUE))
	lp
}

# alternating period signs
urf_mirror = function(X) sweep(X, 3, rep_len(c(1, -1), dim(X)[3]), '*')

test_that('the mirror keeps every product and the path prior, and the move takes a mirror state back', {
	set.seed(11)
	U = urf_paths(6, 2, 5, 0.85, 0.4)
	V = urf_paths(5, 2, 5, 0.85, 0.4)
	G = matrix(rnorm(4), 2, 2)
	Um = urf_mirror(U)
	Vm = urf_mirror(V)
	for (t in 1:5) expect_equal(Um[, , t] %*% G %*% t(Vm[, , t]), U[, , t] %*% G %*% t(V[, , t]))
	expect_equal(urf_log_prior(Um, -0.85, 0.4), urf_log_prior(U, 0.85, 0.4))
})

# directed bipartite gaussian panel with AR(1) positions
urf_bip = function(nA = 10L, nB = 8L, N = 4L, seed = 3) {
	set.seed(seed)
	U = matrix(rnorm(nA * 2), nA)
	V = matrix(rnorm(nB * 2), nB)
	Y = vector('list', N)
	for (t in seq_len(N)) {
		if (t > 1) {
			U = 0.9 * U + sqrt(0.19) * matrix(rnorm(nA * 2), nA)
			V = 0.9 * V + sqrt(0.19) * matrix(rnorm(nB * 2), nB)
		}
		Y[[t]] = matrix(
			U %*% t(V) + rnorm(nA * nB, 0, 0.5),
			nA,
			nB,
			dimnames = list(sprintf('r%02d', seq_len(nA)), sprintf('c%02d', seq_len(nB)))
		)
	}
	names(Y) = paste0('t', seq_len(N))
	Y
}

urf_fit = function(Y, ..., burn = 30, nscan = 30) {
	suppressWarnings(suppressMessages(lame(
		Y = Y,
		mode = 'bipartite',
		R_row = 2,
		R_col = 2,
		family = 'normal',
		dynamic_uv = TRUE,
		burn = burn,
		nscan = nscan,
		odens = 1,
		seed = 7,
		chains = 1,
		verbose = FALSE,
		gof = FALSE,
		plot = FALSE,
		...
	)))
}

test_that('a chain started at the mirror of the persistence returns to positive rho_uv', {
	skip_on_cran()
	local_mocked_bindings(
		.lame_chain_moving = function(fit, ...) data.frame(parameter = character(0), text = character(0)),
		.package = 'lame'
	)
	Y = urf_bip()
	f0 = urf_fit(Y)
	expect_gt(min(f0$rho_uv), 0)
	# the mirror of the final state: negative persistence, alternating period signs
	sv = f0$start_vals
	sv$checkpoint_state = NULL
	sv$rho_uv = -abs(sv$rho_uv)
	sv$U = urf_mirror(sv$U)
	sv$V = urf_mirror(sv$V)
	on = urf_fit(Y, start_vals = sv, burn = 0)
	expect_gt(min(on$rho_uv), 0)
})
