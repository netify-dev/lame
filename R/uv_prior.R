# the inverse-Wishart prior of the multiplicative effects of a unipartite network, read
# by every Suv update, every move that integrates Suv out and the empirical-Bayes ALS
# estimators. directed rows (u_i, v_i) ~ N(0, Suv) with Suv ~ IW(df, psi I), written in
# ame() as kappa0 = df and Suv0 = (psi / df) I (Hoff's convention in amen). Suv0 = s I
# with s the additive-effect scale of the data (probit moments for binary and ordinal,
# log rates for poisson, a square root for normal so that u_i'v_j has the
# units of y), and df = round((2R + 2) m) with m the inverse Bernoulli information per
# cell (m = 1 for ordinal, poisson and normal). symmetric and bipartite factors have
# their own priors and are not covered here

# the smallest degrees of freedom of the inverse-Wishart prior of Suv with a finite mean, the df of the normal family
.lame_uv_prior_df <- function(R) 2L * as.integer(R) + 2L

# the unit of the factor rows: 1 when the link fixes the scale, the data scale for normal
# (in the units of y, as the product of the rows is)
.lame_uv_prior_scale <- function(Y, family) {
	if (!identical(family, "normal")) return(1)
	sqrt(.lame_ab_scale(Y))
}

# probit moments of a binary response (a matrix, or an array of periods pooled), coded 1 where it
# differs from its most common value: vscale the variance of the actor means of the standardised
# residuals, and vdfmlt the inverse Bernoulli information 0.25 / mean(p (1 - p)) of the probit fit.
# The diagonal is left out of a one-mode network (`one_mode`, by default a square response), never
# out of a two-mode one; a response with one value takes vscale = vdfmlt = 1
.lame_binary_probit_scale <- function(Y, one_mode = NULL) {
	fallback <- list(vscale = 1, vdfmlt = 1)
	d <- dim(Y)
	if (length(d) == 2L) d <- c(d, 1L)
	if (length(d) != 3L) return(fallback)
	if (is.null(one_mode)) one_mode <- d[1L] == d[2L]
	ydist <- table(Y)
	if (length(ydist) < 2L) return(fallback)
	ymode <- as.numeric(names(ydist)[ydist == max(ydist)])[1L]
	YB <- array(1 * (Y != ymode), d)
	ybar <- mean(YB, na.rm = TRUE)
	if (!is.finite(ybar) || ybar <= 0 || ybar >= 1) return(fallback)
	mu_bin <- stats::qnorm(ybar)
	E <- (YB - ybar) / stats::dnorm(stats::qnorm(ybar))
	# a period without an observed cell adds nothing, its diagonal included
	if (one_mode) for (t in seq_len(d[3L])) if (any(is.finite(E[, , t]))) diag(E[, , t]) <- 0
	ab <- .lame_actor_means(if (d[3L] == 1L) E[, , 1L] else E, two_d = d[3L] == 1L)
	a_tmp <- ab$a; b_tmp <- ab$b
	# per side, since the two sides of a two-mode network differ in length
	vscale <- .lame_margin_var(a_tmp, b_tmp, mean(E^2, na.rm = TRUE), na.rm = FALSE)
	if (!is.finite(vscale) || vscale <= 0) vscale <- 1
	PHAT <- stats::pnorm(mu_bin + outer(a_tmp, b_tmp, "+"))
	vdfmlt <- 0.25 / mean(PHAT * (1 - PHAT))
	if (!is.finite(vdfmlt) || vdfmlt < 1) vdfmlt <- 1
	list(vscale = vscale, vdfmlt = vdfmlt)
}

# the data scale s and the multiplier m of the degrees of freedom of the factor prior of a family whose link fixes the
# scale (see the header)
.lame_uv_prior_moments <- function(Y, family) {
	.lame_data_memo(paste0("uv_moments_", family), Y, function(Y) switch(
		family,
		binary = .lame_binary_probit_scale(Y),
		ordinal = {
			sc <- .lame_probit_ab_scale(Y)
			list(vscale = sc$vscale, vdfmlt = sc$vdfmlt)
		},
		poisson = list(vscale = .ame_pois_effect_scale(Y), vdfmlt = 1),
		list(vscale = 1, vdfmlt = 1)
	))
}

# a scale read from the response alone, kept under `key` with its response while a fast-route call
# is open (.ae_notes_open) and returned for an identical response; the call's exit clears it
.lame_data_memo_env <- new.env(parent = emptyenv())
.lame_data_memo <- function(key, Y, compute) {
	if (!isTRUE(.ae_notes$open)) return(compute(Y))
	hit <- .lame_data_memo_env[[key]]
	if (!is.null(hit) && identical(hit$Y, Y)) return(hit$value)
	value <- compute(Y)
	.lame_data_memo_env[[key]] <- list(Y = Y, value = value)
	value
}

# the default prior of a directed network of rank R: df, psi = df * s, and ame()'s
# kappa0 = df and Suv0 = s I (NULL without a latent rank); `directed = FALSE` gives the
# unit prior the moves of a symmetric fit read
.lame_uv_prior <- function(Y, family, R, directed = TRUE) {
	if (is.null(R) || R < 1L) return(NULL)
	base <- .lame_uv_prior_df(R)
	if (identical(family, "normal") || !isTRUE(directed)) {
		df <- base
		s <- .lame_uv_prior_scale(Y, family)
		m <- 1
	} else {
		mo <- .lame_uv_prior_moments(Y, family)
		s <- mo$vscale
		m <- mo$vdfmlt
		df <- as.integer(round(base * m))
	}
	list(df = df, scale = s, psi = df * s, Suv0 = diag(s, 2L * R), kappa0 = df, df_multiplier = m)
}

# a bipartite network has no row covariance to put an inverse-Wishart prior on (G carries
# the scale), so Suv0 and kappa0 are refused there, not ignored
.lame_refuse_bipartite_suv0 <- function(prior) {
	.lame_refuse_suv0(
		prior,
		"bipartite",
		"The rows of the factors of a bipartite network have a unit-free N(0, I) prior and the interaction matrix {.code G} carries the scale."
	)
}

# refusal of Suv0 and kappa0 in `prior` for a `network` kind whose position prior has no
# inverse-Wishart covariance; `why` names the prior it has
.lame_refuse_suv0 <- function(prior, network, why) {
	given <- intersect(c("Suv0", "kappa0"), names(prior))
	if (length(given)) {
		.lame_abort(
			c(
				"{.field {given}} of {.arg prior} {?does/do} not apply to a {network} network.",
				"i" = why,
				"i" = "Remove {.field {given}} from {.arg prior}."
			),
			class = "lame_prior_unused",
			given = given
		)
	}
	invisible(NULL)
}

# a symmetric network has its own position prior with no inverse-Wishart covariance,
# so Suv0 and kappa0 are refused
.lame_refuse_symmetric_suv0 <- function(prior) {
	.lame_refuse_suv0(
		prior,
		"symmetric",
		"A symmetric network uses the symmetric position prior: in each dimension r the coordinates are N(0, 1 / tau_r) with tau_r ~ Gamma(1, rate 1/2), and the eigenvalue L_r is normal."
	)
}

# user prior Sigma_uv ~ IW(kappa0, kappa0 Suv0) of a directed one-mode network, put into `uv`;
# kappa0 must exceed 2R - 1, Suv0 be positive definite 2R x 2R (a number means that multiple of I)
.lame_uv_prior_user <- function(uv, prior, R) {
	if (is.null(uv) || !is.list(prior)) return(uv)
	d <- 2L * as.integer(R)
	k0 <- prior[["kappa0"]]
	if (!is.null(k0)) {
		if (!is.numeric(k0) || length(k0) != 1L || !is.finite(k0) || k0 <= d - 1L) {
			.lame_abort(
				"{.code prior$kappa0} must be a number above 2R - 1 = {d - 1L}.", class = "lame_prior_invalid"
			)
		}
		uv$df <- uv$kappa0 <- as.numeric(k0)
	}
	S0 <- prior[["Suv0"]]
	if (!is.null(S0)) {
		if (is.numeric(S0) && length(S0) == 1L) S0 <- diag(S0, d)
		ok <- is.numeric(S0) && is.matrix(S0) && all(dim(S0) == d) && all(is.finite(S0)) && isSymmetric(unname(S0)) &&
			isTRUE(tryCatch(all(eigen(S0, symmetric = TRUE, only.values = TRUE)$values > 0), error = .lame_halt_through(function(e) FALSE)))
		if (!ok) {
			.lame_abort(
				"{.code prior$Suv0} must be a symmetric positive definite {d} x {d} matrix (or a positive number).",
				class = "lame_prior_invalid"
			)
		}
		uv$Suv0 <- unname(S0)
		uv$scale <- NA_real_
	}
	# the scalar psi of a scale proportional to I (read by the dynamic ALS factor prior); NA otherwise
	S <- uv$Suv0
	uv$psi <- if (max(abs(S - diag(S[1L, 1L], d))) <= 1e-12 * abs(S[1L, 1L])) uv$df * S[1L, 1L] else NA_real_
	uv
}

# Suv0 and kappa0 are the prior of a static factor covariance; a network without one refuses them
.lame_refuse_unused_suv0 <- function(prior, why) {
	given <- intersect(c("Suv0", "kappa0"), names(prior))
	if (length(given)) {
		.lame_abort(
			c(
				"{.field {given}} of {.arg prior} {?does/do} not apply: {why}.",
				"i" = "Remove {.field {given}} from {.arg prior}."
			),
			class = "lame_prior_unused",
			given = given
		)
	}
	invisible(NULL)
}
