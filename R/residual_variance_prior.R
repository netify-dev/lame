# the residual-variance prior is set before any update, since a rate from current residuals
# breaks the Gaussian mean conditional; normal uses response units, Poisson the log-rate scale
.lame_validate_s20 <- function(s20) {
	if (!is.numeric(s20) || length(s20) != 1L || !is.finite(s20) || s20 <= 0) {
		cli::cli_abort("{.code prior$s20} must be a finite positive scalar.")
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
		cli::cli_abort("{.arg g} must supply a finite positive scale for every static coefficient.")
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
