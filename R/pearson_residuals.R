# scale of residuals(type = "pearson"): the family's standard deviation at the
# fitted value mu (YPM, which carries a period's exposure)
#   normal        ve
#   binary        mu (1 - mu)
#   poisson       mu + mu^2 (exp(ve) - 1), for y ~ Poisson(exp(z)), z ~ N(eta, ve)
#   ordinal       variance of the category distribution whose mean is mu, using the
#                 posterior-mean cutpoints, or for data-induced cutpoints those
#                 that reproduce the observed category shares (as simY_ord does)
# at a fitted value on the edge of the response the variance is zero: a cell
# observed at that value has residual zero, any other has none (NA)

# variance of the ordinal levels at predictor eta (probit, unit latent
# variance) when P(y <= levels[j]) = pnorm(alpha[j] - eta)
.ordinal_response_variance <- function(eta, alpha, levels) {
	m1 <- m2 <- eta * 0
	lower <- eta * 0
	for (j in seq_along(levels)) {
		upper <- if (j < length(levels)) stats::pnorm(alpha[j] - eta) else eta * 0 + 1
		p <- upper - lower
		m1 <- m1 + levels[j] * p
		m2 <- m2 + levels[j]^2 * p
		lower <- upper
	}
	pmax(m2 - m1^2, 0)
}

# predictor at which the ordinal levels have mean mu, for the category
# distribution of .ordinal_response_variance. the mean rises with the predictor,
# so each cell is bracketed and halved; a cell fitted at the lowest or the
# highest level has no such predictor (NA)
.ordinal_predictor_at_mean <- function(mu, alpha, levels) {
	out <- mu * NA_real_
	inside <- which(is.finite(mu) & mu > levels[1L] & mu < levels[length(levels)])
	if (!length(inside)) return(out)
	target <- mu[inside]
	step <- diff(levels)
	level_mean <- function(eta) {
		m <- eta * 0 + levels[1L]
		for (k in seq_along(alpha)) m <- m + step[k] * stats::pnorm(alpha[k] - eta, lower.tail = FALSE)
		m
	}
	lo <- rep(min(alpha) - 40, length(target))
	hi <- rep(max(alpha) + 40, length(target))
	for (i in seq_len(64L)) {
		mid <- (lo + hi) / 2
		below <- level_mean(mid) < target
		lo[below] <- mid[below]
		hi[!below] <- mid[!below]
	}
	out[inside] <- (lo + hi) / 2
	out
}

# variance the ordinal family gives a response with fitted value mu: that of
# the category distribution with mean mu; zero at the lowest and highest level
.ordinal_variance_at_mean <- function(mu, alpha, levels) {
	v <- .ordinal_response_variance(.ordinal_predictor_at_mean(mu, alpha, levels), alpha, levels)
	v[which(mu <= levels[1L] | mu >= levels[length(levels)])] <- 0
	v
}

# cutpoints at which a latent field with means eta and unit variance meets the
# cumulative category shares: the large-sample form of simY_ord's quantiles
.ordinal_induced_cutpoints <- function(eta, shares) {
	eta <- eta[is.finite(eta)]
	if (!length(eta)) {
		.lame_abort("The ordinal predictor has no finite cell to cut.", class = "lame_pearson_residuals")
	}
	lo <- min(eta) - 10
	hi <- max(eta) + 10
	vapply(shares[-length(shares)], function(s) {
		stats::uniroot(function(cut) mean(stats::pnorm(cut - eta)) - s, c(lo, hi), tol = 1e-12)$root
	}, numeric(1))
}

# the posterior-mean residual variance ve of a fit
.pearson_ve <- function(fit) {
	VC <- fit[["VC", exact = TRUE]]
	if (!is.matrix(VC) || nrow(VC) < 1L) {
		.lame_abort(
			c(
				"This fit stores no draws of the residual variance, so Pearson residuals cannot be formed.",
				"i" = "Use {.code type = \"response\"}, or refit with {.fn lame::ame} or {.fn lame::lame}."
			),
			class = "lame_pearson_residuals"
		)
	}
	mean(VC[, if ("ve" %in% colnames(VC)) "ve" else ncol(VC)], na.rm = TRUE)
}

# variance of one period's responses: mu is the fitted value; eta (the
# posterior-mean predictor) and y (observed) give the ordinal family its
# data-induced cutpoints
.pearson_variance <- function(fit, mu, eta = NULL, y = NULL) {
	family <- fit[["family", exact = TRUE]] %||% "normal"
	switch(
		family,
		normal = mu * 0 + .pearson_ve(fit),
		binary = mu * (1 - mu),
		poisson = mu + mu^2 * expm1(.pearson_ve(fit)),
		ordinal = {
			if (is.null(eta)) {
				.lame_abort(
					"Ordinal Pearson residuals need the fitted linear predictor.", class = "lame_pearson_residuals"
				)
			}
			if (isTRUE(fit[["symmetric", exact = TRUE]])) eta <- eta / 2 + t(eta) / 2
			if (!identical(fit[["mode", exact = TRUE]], "bipartite") && nrow(eta) == ncol(eta)) diag(eta) <- NA_real_
			if (identical(fit[["ordinal_cutpoints", exact = TRUE]], "explicit")) {
				levels <- fit[["ordinal_levels", exact = TRUE]]
				ALPHA <- fit[["ALPHA", exact = TRUE]]
				if (length(levels) > 2L && (!is.matrix(ALPHA) || ncol(ALPHA) != length(levels) - 2L)) {
					.lame_abort(
						"Explicit ordinal Pearson residuals need the saved cutpoint draws {.code fit$ALPHA}.",
						class = "lame_pearson_residuals"
					)
				}
				alpha <- c(0, if (length(levels) > 2L) colMeans(ALPHA))
				.ordinal_validate_cutpoints(alpha, levels)
			} else {
				seen <- y[is.finite(y)]
				levels <- sort(unique(seen))
				shares <- cumsum(tabulate(match(seen, levels), nbins = length(levels))) / length(seen)
				alpha <- .ordinal_induced_cutpoints(eta, shares)
			}
			.ordinal_variance_at_mean(mu, alpha, levels)
		},
		.lame_abort(
			c(
				"Pearson residuals are not defined for {.code family = \"{family}\"}.",
				"i" = "Use {.code type = \"response\"}."
			),
			class = "lame_pearson_residuals"
		)
	)
}

# (y - mu) / sd with sd the family's standard deviation at the fitted value.
# where that is zero the fitted value sits on the edge of the response: an
# observation equal to it has residual zero, any other has none (NA)
.pearson_residual <- function(fit, y, mu, eta = NULL) {
	v <- .pearson_variance(fit, mu, eta, y)
	exact <- which(v == 0 & y == mu)
	v[!is.finite(v) | v <= 0] <- NA_real_
	r <- (y - mu) / sqrt(v)
	r[exact] <- 0
	r
}
