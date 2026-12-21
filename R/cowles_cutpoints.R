# Z-marginalised Metropolis-Hastings update of explicit ordinal cutpoints
# (ordinal_cutpoints = "explicit"), stored in fit$alpha with alpha_1 = 0 as the anchor;
# Cowles (1996), Statistics and Computing 6, 101-111

#' Numerically stable log(Phi(hi) - Phi(lo))
#'
#' Computes log of the standard-normal CDF difference. Naive
#' \code{log(pnorm(hi) - pnorm(lo))} returns \code{-Inf} whenever both
#' arguments are above ~7 or below ~-7 (catastrophic cancellation).
#' Uses \code{pnorm(., log.p = TRUE)} and a stable log-subtraction.
#'
#' @param hi numeric, upper bound
#' @param lo numeric, lower bound (must be <= hi elementwise)
#' @param width optional original interval widths, before centering the bounds.
#'   Retains legitimate short intervals whose centered endpoints round together.
#' @return numeric, log(Phi(hi) - Phi(lo))
#' @noRd
log_phi_diff <- function(hi, lo, width = NULL) {
	if (length(hi) != length(lo) || anyNA(hi) || anyNA(lo))
		stop("Normal interval bounds must have matching lengths and no missing values.")
	if (is.null(width)) width <- hi - lo
	if (length(width) != length(hi) || anyNA(width))
		stop("Normal interval widths must match their bounds.")
	out <- rep(-Inf, length(hi))
	mid <- hi / 2 + lo / 2
	lower <- which(is.finite(hi) & is.finite(lo) & hi > lo & mid <= 0)
	upper <- which(is.finite(hi) & is.finite(lo) & hi > lo & mid > 0)
	if (length(lower)) {
		a <- stats::pnorm(hi[lower], log.p = TRUE)
		b <- stats::pnorm(lo[lower], log.p = TRUE)
		out[lower] <- a + log(-expm1(b - a))
	}
	if (length(upper)) {
		a <- stats::pnorm(hi[upper], lower.tail = FALSE, log.p = TRUE)
		b <- stats::pnorm(lo[upper], lower.tail = FALSE, log.p = TRUE)
		out[upper] <- b + log(-expm1(a - b))
	}
	inf_lo <- which(lo == -Inf & is.finite(hi))
	inf_hi <- which(is.finite(lo) & hi == Inf)
	out[inf_lo] <- stats::pnorm(hi[inf_lo], log.p = TRUE)
	out[inf_hi] <- stats::pnorm(lo[inf_hi], lower.tail = FALSE, log.p = TRUE)
	out[lo == -Inf & hi == Inf] <- 0
	# a short interval whose shifted endpoints round together is integrated about its midpoint:
	# P = width * phi(mid) * integral[-1/2,1/2] exp(-mid*width*u - (width*u)^2/2) du,
	# restricted to a smooth, bounded integrand
	short <- which(
		is.finite(mid) & is.finite(width) & width > 0 &
			width <= 1e-3 & abs(mid * width) <= 1e-2
	)
	for (k in short) {
		w <- width[k]; m <- mid[k]
		v <- stats::integrate(
			function(u) exp(-m * w * u - (w * u)^2 / 2),
			-.5,
			.5,
			rel.tol = 1e-12,
			abs.tol = 0,
			subdivisions = 100L
		)$value
		out[k] <- stats::dnorm(m, log = TRUE) + log(w) + log(v)
	}
	unresolved <- is.finite(hi) & is.finite(lo) & is.finite(width) &
		width > 0 & !is.finite(out)
	if (any(unresolved))
		stop("Positive normal interval probability cannot be resolved numerically.")
	out
}

# initial alpha from the empirical CDF (probit inverse), anchored at alpha[1] = 0
.init_alpha_from_data <- function(Y) {
	obs <- Y[is.finite(Y)]
	lvls <- sort(unique(obs))
	K <- length(lvls)
	if (K < 2L) {
		.lame_abort(c(
			"ordinal_cutpoints = 'explicit' requires at least 2 distinct observed categories.",
			"i" = "Found {K}; check {.arg Y} or use a different family."
		))
	}
	# warn about sparse categories, whose cutpoints are weakly identified
	counts <- tabulate(match(obs, lvls))
	if (any(counts < 5L) && K >= 3L) {
		cli::cli_inform(c(
			"i" = "ordinal_cutpoints = 'explicit': category counts {.val {counts}} have at least one cell below 5.",
			"i" = "A category with fewer than 5 observations leaves its cutpoint weakly identified; collapsing categories removes it."
		))
	}
	# probit inverse of cumulative proportions, shifted so alpha[1] = 0
	props <- cumsum(counts[-K]) / length(obs)
	props <- pmin(pmax(props, 1e-3), 1 - 1e-3)
	alpha_raw <- stats::qnorm(props)
	alpha_raw - alpha_raw[1L]
}
