# bipartite (rectangular) versions of the family Z samplers. with no
# reciprocal cells, no diagonal and no rho, each draw is an independent
# truncated normal; ordinal cutpoints are data-induced, as in the square sampler

#' Exact truncated-normal draw on (lb, ub) via the log.p-scale inverse CDF
#'
#' Draws \code{z ~ N(ez, 1)} truncated to \code{(lb, ub)} for each cell,
#' working entirely on the log-probability scale in the tail that
#' contains the truncation interval. This stays exact for arbitrarily
#' extreme \code{ez} / bounds (log-scale \code{pnorm}/\code{qnorm} are
#' accurate to \code{|ez|} of several hundred), so no probability clamp
#' is needed. Infinite bounds reduce to the
#' one-sided case automatically.
#'
#' @param ez vector of conditional means.
#' @param lb lower bounds (recycled to \code{length(ez)}).
#' @param ub upper bounds (recycled to \code{length(ez)}).
#' @return vector of truncated-normal draws, same length as \code{ez}.
#' @author Cassy Dorff, Shahryar Minhas, Tosin Salau
#' @noRd
rtnorm_interval_logp <- function(ez, lb, ub) {
	m <- length(ez)
	lb <- rep_len(lb, m)
	ub <- rep_len(ub, m)
	z <- numeric(m)
	# keep u inside the open unit interval so log(0) cannot occur
	u <- pmin(pmax(stats::runif(m), .Machine$double.xmin), 1 - 1e-16)
	# non-finite EZ falls to the upper-tail branch and yields NaN rather than an error
	lo <- !is.na(ub - ez) & ((ub - ez) <= 0)
	if (any(lo)) {
		# interval in the lower tail: work with lower-tail log masses
		la <- stats::pnorm(lb[lo] - ez[lo], log.p = TRUE)
		lc <- stats::pnorm(ub[lo] - ez[lo], log.p = TRUE)
		r <- exp(la - lc)
		z[lo] <- ez[lo] + stats::qnorm(
			lc + log(u[lo] + (1 - u[lo]) * r),
			log.p = TRUE
		)
	}
	if (any(!lo)) {
		# interval reaching into the upper tail: mirrored survival form
		lqa <- stats::pnorm(
			lb[!lo] - ez[!lo],
			lower.tail = FALSE,
			log.p = TRUE
		)
		lqb <- stats::pnorm(
			ub[!lo] - ez[!lo],
			lower.tail = FALSE,
			log.p = TRUE
		)
		r <- exp(lqb - lqa)
		z[!lo] <- ez[!lo] + stats::qnorm(
			lqa + log((1 - u[!lo]) + u[!lo] * r),
			lower.tail = FALSE,
			log.p = TRUE
		)
	}
	z
}

#' Sample Z under bipartite Poisson (rectangular MH step)
#'
#' Rectangular analogue of \code{\link{rZ_pois_fc}}. Each \code{(i,j)}
#' cell is updated independently with a Metropolis-Hastings step on
#' the Poisson log-link; there is no upper/lower-triangle coupling and
#' no diagonal because the bipartite Y is \code{nA x nB} with disjoint
#' row and column actor sets.
#'
#' @param Z current rectangular latent matrix (nA x nB).
#' @param EZ expected value (regression + additive + multiplicative
#'   effects), nA x nB.
#' @param s2 dyadic variance (proposal scale on the latent log-mean).
#' @param Y observed count matrix (nA x nB); \code{NA} entries are
#'   resampled from the prior.
#' @param log_exposure optional per-period log-exposure offset (scalar
#'   or matrix conformable with Y). Default \code{0}.
#' @return updated \code{nA x nB} latent matrix.
#' @author Cassy Dorff, Shahryar Minhas, Tosin Salau
#' @noRd
rZ_pois_bip_fc <- function(Z, EZ, s2, Y, log_exposure = 0) {
	nA <- nrow(Z); nB <- ncol(Z)
	# random-walk proposal
	Zp <- Z + matrix(stats::rnorm(nA * nB, 0, sqrt(s2)), nA, nB)
	# log prior under N(EZ, s2)
	lp_curr <- -0.5 / s2 * (Z - EZ)^2
	lp_prop <- -0.5 / s2 * (Zp - EZ)^2
	# Poisson(exp(Z + log_exposure)) log likelihood, guarded against overflow
	obs <- !is.na(Y)
	eta_curr <- Z + log_exposure
	eta_prop <- Zp + log_exposure
	ll_curr <- matrix(0, nA, nB)
	ll_prop <- matrix(0, nA, nB)
	ll_curr[obs] <- .poisson_log_mass(Y[obs], eta_curr[obs])
	ll_prop[obs] <- .poisson_log_mass(Y[obs], eta_prop[obs])
	# Metropolis acceptance
	lr <- (lp_prop + ll_prop) - (lp_curr + ll_curr)
	lh <- log(matrix(stats::runif(nA * nB), nA, nB))
	accept <- !is.na(lr) & lr > lh
	Z[accept] <- Zp[accept]
	# missing cells are drawn from the prior, as in rZ_pois_fc_cpp
	if (any(!obs)) {
		Z[!obs] <- stats::rnorm(sum(!obs), EZ[!obs], sqrt(s2))
	}
	Z
}


#' Sample Z under bipartite ordinal data (rectangular)
#'
#' Rectangular analogue of \code{\link{rZ_ord_fc}}. Cutpoints are
#' data-induced (the boundary between rank \code{w} and rank \code{w+1}
#' is the maximum Z in rank \code{w} and minimum Z in rank \code{w+1}),
#' matching the existing unipartite convention. With rho = 0 in
#' bipartite, every cell at rank \code{w} is drawn independently from
#' a truncated normal centered at \code{EZ}.
#'
#' @param Z current rectangular latent matrix (nA x nB).
#' @param EZ expected value (nA x nB).
#' @param Y observed ordinal matrix (nA x nB).
#' @return updated nA x nB latent matrix.
#' @author Cassy Dorff, Shahryar Minhas, Tosin Salau
#' @noRd
rZ_ord_bip_fc <- function(Z, EZ, Y) {
	uY <- sort(unique(c(Y)))
	nA <- nrow(Y); nB <- ncol(Y)
	W <- matrix(match(Y, uY), nA, nB)
	W[is.na(W)] <- -1L

	for (w in sample(c(-1L, seq_along(uY)))) {
		lb <- suppressWarnings(max(Z[!is.na(W) & W == w - 1L], na.rm = TRUE))
		ub <- suppressWarnings(min(Z[!is.na(W) & W == w + 1L], na.rm = TRUE))
		up <- W == w
		if (!any(up)) next
		ez <- EZ[up]
		# tail-stable truncated draw; the plain pnorm/qnorm form gives +/-Inf once a
		# bound saturates the normal cdf
		Z[up] <- rtnorm_interval_logp(ez, lb, ub)
	}
	Z
}

