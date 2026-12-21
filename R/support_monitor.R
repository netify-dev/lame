# scalar series shared by the chain policy (.lame_chain_series) and the multi-chain gate
# (.lame_gate_series): the variance components `vc` of fit$VC, the free cutpoints of an explicit
# ordinal fit and the dynamic hyperparameters, added to `series` by name, leaving out `hidden`
#' @noRd
.support_monitor_scalars <- function(series, fit, vc, hidden) {
	if (!is.null(fit$VC) && !is.null(colnames(fit$VC))) {
		for (v in setdiff(intersect(colnames(fit$VC), vc), hidden)) series[[v]] <- fit$VC[, v]
	}
	# the free cutpoints of an explicit ordinal fit
	A <- fit$ALPHA
	if (is.matrix(A) && ncol(A) > 0L) {
		nm_a <- colnames(A) %||% paste0("alpha_", seq_len(ncol(A)) + 1L)
		for (j in seq_len(ncol(A))) series[[nm_a[j]]] <- A[, j]
	}
	for (v in setdiff(c("rho_ab", "sigma_ab", "rho_uv", "sigma_uv", "pi_snap"), hidden)) {
		if (is.numeric(fit[[v]]) && length(fit[[v]]) > 1L) series[[v]] <- as.numeric(fit[[v]])
	}
	series
}

# the quantities a fit reports as not estimated, left out of every convergence check: those the fit
# cannot hold (.lame_vc_absent) and the effect variances it reports as not identified
#' @noRd
.support_monitor_hidden <- function(fit) {
	reason <- .lame_ab_var_unident_reason(fit)
	hidden <- .lame_vc_absent(fit)
	if (!is.na(reason)) hidden <- c(hidden, .lame_ab_var_hidden_rows(reason))
	hidden
}
