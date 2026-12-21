# the residual-variance prior is set before any update, since a rate from current residuals
# breaks the Gaussian mean conditional; normal uses response units, Poisson the log-rate scale
.lame_validate_s20 <- function(s20) {
	if (!is.numeric(s20) || length(s20) != 1L || !is.finite(s20) || s20 <= 0) {
		.lame_abort("{.code prior$s20} must be a finite positive scalar.", class = c("lame_prior_invalid", "lame_bad_argument"))
	}
	as.numeric(s20)
}

.lame_residual_prior_scale <- function(Y, family, s20 = NULL) {
	if (!family %in% c("normal", "poisson")) return(NULL)
	if (!is.null(s20)) return(.lame_validate_s20(s20))
	# the response variance for normal, 1 on the Poisson log-rate scale (.lame_unit_var, normal_scale.R)
	.lame_unit_var(Y, family)
}

# prior scales g_j of the static coefficients on the dynamic-beta path, N(0, g_j * s2),
# indexed after scalar expansion
.lame_static_g_scale <- function(g, indices) {
	if (!length(indices)) return(numeric(0))
	out <- if (length(g) == 1L) rep(g, length(indices)) else g[indices]
	if (any(!is.finite(out) | out <= 0)) {
		.lame_abort("{.arg g} must supply a finite positive scale for every static coefficient.")
	}
	as.numeric(out)
}

# marginal precision of the coefficients `idx` under the zero-mean Gaussian prior with precision P
.lame_static_panel_precision <- function(P, idx) {
	rest <- setdiff(seq_len(nrow(P)), idx)
	out <- P[idx, idx, drop = FALSE]
	if (length(rest)) {
		out <- out - P[idx, rest, drop = FALSE] %*% solve(P[rest, rest, drop = FALSE], P[rest, idx, drop = FALSE])
	}
	(out + t(out)) / 2
}

# marginal prior variance of each coefficient of `idx` on its own under the zero-mean Gaussian prior with
# precision P: the variance it has as a static coefficient, which the long-run mean of an ar1 path and
# the first-period level of an rw2 or matern32 path take too
.lame_static_panel_var <- function(P, idx) {
	vapply(idx, function(k) 1 / .lame_static_panel_precision(P, k)[1L, 1L], numeric(1))
}

# the level of the response enters no prior. a normal response moved by a constant, or a count response
# whose exposure is written in another unit, is the same network: its fit moves the intercept and nothing
# else. a prior that holds the intercept near zero breaks that law (a response at level 1000 with unit
# spread was fitted with an intercept near 0 and a noise variance near 1e6, without a word), so in these
# two families the intercept has a flat prior (.lame_prior_flat_first()) and the first state of an
# intercept that moves as a random walk is centred at the level of the response (.lame_response_level()).
# binary and ordinal responses have a fixed scale and keep their prior (a count panel without a positive
# count, which has no finite intercept, is refused on entry as a constant response)
.lame_level_free <- function(family, intercept) {
	isTRUE(intercept) && family %in% c("normal", "poisson")
}

# a zero-mean Gaussian prior of precision P with its first coordinate (the intercept) made flat: the
# other coordinates keep the prior they have with the first integrated out (the Schur complement of P)
.lame_prior_flat_first <- function(P) {
	if (!length(P)) return(P)
	q <- P[1L, 1L]
	if (nrow(P) > 1L && is.finite(q) && q > 0) {
		P[-1L, -1L] <- P[-1L, -1L] - tcrossprod(P[-1L, 1L]) / q
	}
	P[1L, ] <- 0
	P[, 1L] <- 0
	P
}

# the level of the response on the scale of its intercept: the mean of a normal response, the log of the
# mean rate of a count response over the exposures of its periods (`loff`, their logs)
.lame_response_level <- function(Y, family, loff = NULL) {
	seen <- is.finite(Y)
	if (!any(seen)) return(0)
	if (!identical(family, "poisson")) return(mean(Y[seen]))
	cells <- if (length(dim(Y)) == 3L) apply(seen, 3L, sum) else sum(seen)
	expo <- if (length(loff) == length(cells)) exp(as.numeric(loff)) else 1
	log(max(sum(Y[seen]), 0.5) / sum(cells * expo))
}

