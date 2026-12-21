# refine a stalled directed count fit on its observed-data objective,
# rescaling curvature within the joint iteration budget
.lda_refine_directed_count <- function(prep, state, settings, tol, max_iter) {
	# the packed state, its unpacking and the cached objective (R/fast_refine.R)
	pb <- .fast_refine_problem(prep, state, settings, tol, count = TRUE)
	pb$evaluate(pb$initial)
	initial_value <- pb$cache_value
	function_calls <- gradient_calls <- 0L
	phase_value <- initial_value
	no_worse <- function(value, reference = initial_value) is.finite(value) &&
		value <= reference + 64 * .Machine$double.eps * max(1, abs(reference))
	objective <- function(theta) {
		function_calls <<- function_calls + 1L
		pb$evaluate(theta)
		if (isTRUE(pb$cache_cert$pass) && no_worse(pb$cache_value, phase_value)) {
			stop(structure(
				list(message = "model score reached", call = NULL, par = theta),
				class = c("lame_als_score_reached", "error", "condition")
			))
		}
		pb$cache_value
	}
	gradient <- function(theta) {
		gradient_calls <<- gradient_calls + 1L
		pb$evaluate(theta)
		pb$cache_gradient
	}
	theta <- pb$initial
	remaining <- as.integer(max_iter)
	cycles <- list()
	while (remaining > 0L) {
		pb$evaluate(theta)
		information <- unlist(pb$cache_cert$information, use.names = FALSE)
		budget <- min(50L, remaining)
		phase_value <- pb$cache_value
		before_calls <- c("function" = function_calls, "gradient" = gradient_calls)
		optimum <- tryCatch(
			stats::optim(
				theta,
				objective,
				gradient,
				method = "L-BFGS-B",
				control = list(
					maxit = budget,
					factr = 10,
					pgtol = min(1e-5, sqrt(tol) / 10),
					parscale = 1 / sqrt(pmax(information, 1e-8)),
					lmm = 20L
				)
			),
			lame_als_score_reached = function(e) list(
				par = e$par,
				convergence = 0L,
				message = "model score reached"
			)
		)
		pb$evaluate(optimum$par)
		step_ok <- no_worse(pb$cache_value, phase_value)
		cycles[[length(cycles) + 1L]] <- list(
			budget = budget,
			objective_before = phase_value,
			objective_after = pb$cache_value,
			max_score = pb$cache_cert$max_score,
			accepted_step = step_ok,
			counts = c("function" = function_calls, "gradient" = gradient_calls) - before_calls,
			optimizer_convergence = optimum$convergence
		)
		remaining <- remaining - budget
		if (!step_ok) break
		theta <- optimum$par
		if (isTRUE(pb$cache_cert$pass)) break
	}
	optimum$par <- theta
	optimum$counts <- c("function" = function_calls, "gradient" = gradient_calls)
	pb$evaluate(optimum$par)
	accepted <- isTRUE(pb$cache_cert$pass) && no_worse(pb$cache_value)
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
			cycles = cycles,
			optimizer_convergence = optimum$convergence,
			termination = optimum$message,
			max_score = pb$cache_cert$max_score,
			threshold = pb$cache_cert$threshold
		)
	)
}
