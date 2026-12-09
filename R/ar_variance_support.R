# starting AR(1) hyperparameters inside the joint prior support: a resumed chain outside it is
# refused, a fresh chain is moved to the nearest supported value
.lame_ar_start_support <- function(
	rho,
	sigma,
	stat_var_cap = Inf,
	sigma_max = Inf,
	resume = FALSE
) {
	valid <- is.finite(rho) && abs(rho) <= .99 && is.finite(sigma) && sigma > 0 &&
		sigma <= sigma_max && (!is.finite(stat_var_cap) || sigma^2 <= stat_var_cap * (1 - rho^2))
	if (valid) return(list(rho = rho, sigma = sigma))
	if (resume) cli::cli_abort(
		"Checkpoint AR hyperparameters lie outside the configured joint prior support; start a new chain.", call = NULL
	)
	if (!is.finite(rho) || !is.finite(sigma) || sigma <= 0)
		cli::cli_abort(
			"Initial AR hyperparameters must have finite persistence and a positive innovation scale.", call = NULL
		)
	rho <- max(-.99, min(.99, rho))
	upper <- sigma_max
	if (is.finite(stat_var_cap)) upper <- min(upper, sqrt(stat_var_cap * (1 - rho^2)))
	sigma <- min(sigma, upper * (1 - 1e-8))
	list(rho = rho, sigma = sigma)
}
