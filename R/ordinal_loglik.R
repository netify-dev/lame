# closed-form pointwise log-likelihood of a data-induced ordinal fit (log_lik_method = "observed_approx" of ame() and lame())

#' @noRd
# pointwise ordinal log-likelihood; cutpoints are probit quantiles of the empirical cdf of y,
# matching the ordinal data-augmentation step
.ordinal_pointwise_loglik <- function(y_obs, ez_obs) {
	# recode y as integers 0..k
	y_int <- as.integer(round(y_obs - min(y_obs, na.rm = TRUE)))
	K_max <- max(y_int, na.rm = TRUE)
	# cutpoints on the probit scale from the empirical cdf, with gamma_0 = -Inf and gamma_{K+1} = Inf
	tbl <- as.numeric(table(factor(y_int, levels = seq_len(K_max + 1L) - 1L)))
	cdf <- cumsum(tbl) / sum(tbl)
	cuts <- c(-Inf, stats::qnorm(cdf[seq_len(K_max)]), Inf)
	# category k: log(Phi(gamma_{k+1} - ez) - Phi(gamma_k - ez))
	up <- cuts[y_int + 2L] # upper cutpoint for the observed category
	lo <- cuts[y_int + 1L]
	p <- stats::pnorm(up - ez_obs) - stats::pnorm(lo - ez_obs)
	p <- pmin(pmax(p, 1e-12), 1 - 1e-12)
	log(p)
}
