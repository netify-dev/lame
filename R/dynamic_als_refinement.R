# refine a stalled Gaussian bipartite fit with the objective and analytic
# gradient of its block solver; additive paths stay on their centring gauge
.lda_refine_bip_normal <- function(prep, state, settings, tol, max_iter) {
	# the packed state, its unpacking and the cached objective (R/fast_refine.R)
	pb <- .fast_refine_problem(prep, state, settings, tol, count = FALSE)
	objective <- function(theta) {
		pb$evaluate(theta)
		pb$cache_value
	}
	gradient <- function(theta) {
		pb$evaluate(theta)
		pb$cache_gradient
	}
	pb$evaluate(pb$initial)
	initial_value <- pb$cache_value
	information <- unlist(pb$cache_cert$information, use.names = FALSE)
	optimum <- stats::optim(
		pb$initial,
		objective,
		gradient,
		method = "L-BFGS-B",
		control = list(
			maxit = max_iter,
			factr = 10,
			pgtol = min(1e-5, sqrt(tol) / 10),
			parscale = 1 / sqrt(pmax(information, 1e-8)),
			lmm = 20L
		)
	)
	pb$evaluate(optimum$par)
	accepted <- isTRUE(pb$cache_cert$pass) && is.finite(pb$cache_value) &&
		pb$cache_value <= initial_value + 64 * .Machine$double.eps * max(1, abs(initial_value))
	list(
		state = pb$cache_state,
		accepted = accepted,
		diagnostics = list(
			method = "L-BFGS-B",
			accepted = accepted,
			objective_before = initial_value,
			objective_after = pb$cache_value,
			counts = optimum$counts,
			max_iter = max_iter,
			optimizer_convergence = optimum$convergence,
			max_score = pb$cache_cert$max_score,
			threshold = pb$cache_cert$threshold
		)
	)
}
