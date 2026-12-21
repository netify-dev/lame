# dyadic correlation of a directed count network at the empirical-Bayes Poisson fit (ame_als_pln.R):
# the probability of a pair of Poisson-lognormal cells with bivariate normal noise, by adaptive
# Gauss-Hermite quadrature centred at the pair mode with the Laplace Cholesky factor as axes

# nodes per side of the rule, by the noise standard deviation
.ae_pln2_kin <- function(s2max) {
	if (s2max <= 0.1) 8L else if (s2max <= 0.3) 10L else if (s2max <= 0.6) 12L else if (s2max <= 1.2) 16L else 20L
}

# log probability L, score (L1, L2) and information (w11, w22, w12) of pairs of counts y1, y2 with means
# m1, m2 and latent covariance (s11, s22, s12), by the compiled kernel (ae_pln2_node_cpp); pairs are
# vectors, the covariance may be a scalar
.ae_pln2_node <- function(y1, y2, m1, m2, s11, s22, s12, K = .ae_pln2_kin(max(s11, s22))) {
	rule <- .ae_pln_rule(K)
	ae_pln2_node_cpp(
		as.numeric(y1),
		as.numeric(y2),
		lgamma(as.numeric(y1) + 1),
		lgamma(as.numeric(y2) + 1),
		as.numeric(m1),
		as.numeric(m2),
		as.numeric(s11),
		as.numeric(s22),
		as.numeric(s12),
		rule$z,
		rule$lw,
		.ae_threads()
	)
}

# dyadic correlation and pair information at a fitted state `S` with cell means `ev$eta`, variances
# `ev$V` and noise variance `ve`: rho is the posterior mean of the plug-in pair profile under the
# fast route's prior (.ae_rho_prior_power), and the information integrates the pair probability over the dyad's predictors
.ae_pln_pair_stage <- function(cx, S, ev, ve) {
	pc <- .ae_pair_context(cx$y)
	if (pc$n_pairs < 3L) return(NULL)
	cvv <- .ae_pair_cov(list(nr = cx$nr, pair = pc), S)
	V3 <- array(ev$V, dim(cx$y))
	m1 <- ev$eta[pc$one]; m2 <- ev$eta[pc$two]
	v1 <- V3[pc$one]; v2 <- V3[pc$two]
	# the dyadic correlation from the plug-in pair likelihood (R/lame_dynamic_als_eb_plnpair.R)
	post <- .lde_pln_pair_rho(pc$y1, pc$y2, m1, m2, ve)
	rho <- post$rho
	pw <- .fast_pln_pair_w(pc$y1, pc$y2, m1, m2, v1, v2, cvv, ve, rho, pc$one, pc$two, array(0, dim(cx$y)), array(0, dim(cx$y)))
	list(
		rho = rho,
		sd = post$sd,
		peak = post$peak,
		prec = post$prec,
		n_pairs = pc$n_pairs,
		quad = pw$quad,
		w = pw$w,
		cw = pw$cw,
		one = pc$one,
		two = pc$two
	)
}
