#' Get fitted object from MCMC results
#'
#' @param start_vals List object that is null or contains
#' starting values
#' @param Y dependent variable in array format
#' @param family character vector (e.g. 'bin', 'nrm') specifying
#' family type
#' @param xP number of exogenous covariates
#' @param rvar logical indicating whether to include sender random
#' effects
#' @param cvar logical indicating whether to include receiver random
#' effects
#' @param R Number of dimensions for multiplicative effects
#' @details In addition to the slots listed below, any of the dynamic
#'   hyperparameter scalars \code{rho_uv}, \code{sigma_uv}, \code{rho_ab},
#'   and \code{sigma_ab} present in \code{start_vals} (for example from
#'   \code{\link{als_start_vals}}) are passed through so a dynamic MCMC run
#'   can warm-start them.
#' @param bip logical; \code{TRUE} for a bipartite (rectangular) panel, in
#'   which case the Poisson start values keep the diagonal of a square matrix
#'   as a real cell
#' @param unit_var the unit of the response, the variance a normal response
#'   is measured in (1 where the link fixes the scale of the latent response):
#'   the starting dyadic variance, the spread of the starting coefficients and
#'   the floor of the starting covariance of the effects are written in it
#' @param loff the log exposure of each period of a count panel (\code{NULL}
#'   without exposures): the starting log-rates are per unit of exposure
#' @param intercept logical; \code{TRUE} when the first coefficient is the
#'   intercept, which then starts at the level of the response left by the
#'   starting effects
#' @return List of starting values for MCMC
#' @author Shahryar Minhas
#' @keywords internal
#' @noRd
get_start_vals <- function(
	start_vals,
	Y,
	family,
	xP,
	rvar,
	cvar,
	R,
	bip = FALSE,
	unit_var = 1,
	intercept = TRUE,
	loff = NULL
) {

	N <- dim(Y)[3]

	# partial start_vals are merged over the defaults computed below, so a caller
	# can warm-start just `beta`
	user_start <- start_vals
	if (!is.null(user_start) && !is.list(user_start)) {
		.lame_abort("{.arg start_vals} must be a list (or NULL).")
	}
	start_vals <- NULL

	if (is.null(start_vals)) {

		# initialize Z
		Z <- array(dim = dim(Y))
		for (t in 1:N) {
			if (family == "normal") {Z[, , t] <- Y[, , t] }
			if (family == "ordinal") {Z[, , t] <- matrix(zscores(Y[, , t]), nrow(Y[, , t]), ncol(Y[, , t]))}
			if (family == "binary") {
				Z[, , t] <- matrix(zscores(Y[, , t]), nrow(Y[, , t]), nrow(Y[, , t]))
				# a period with no observed cell keeps its scores uncentred (they are all missing)
				if (!any(is.finite(Y[, , t]))) next
				zy_max <- if (sum(Y[, , t] == 0, na.rm = TRUE) > 0) {
					max(Z[, , t][Y[, , t] == 0], na.rm = TRUE)
				} else {
					min(Z[, , t][Y[, , t] == 1], na.rm = TRUE) - 1e-6
				}
				zy_min <- if (sum(Y[, , t] == 1, na.rm = TRUE) > 0) {
					min(Z[, , t][Y[, , t] == 1], na.rm = TRUE)
				} else {
					max(Z[, , t][Y[, , t] == 0], na.rm = TRUE) + 1e-6
				}
				z01 <- .5 * (zy_max + zy_min)
				Z[, , t] <- Z[, , t] - z01
			}
			if (family == "poisson") {
				# zero cells start at the period's mean rate (see .ame_pois_init_z in ame_unipartite.R)
				Z[, , t] <- .ame_pois_init_z(Y[, , t], unipartite = !bip)
				# the latent log-rate is per unit of exposure
				if (length(loff) == N && is.finite(loff[t])) Z[, , t] <- Z[, , t] - loff[t]
			}
		}

		# the level of the response is that of the cells that hold an outcome; a cell without one starts
		# at the additive fit of its period (row mean plus column mean less the level), an actor without
		# a cell at the level. the level added to both means put these cells at three times the level
		z_mean <- mean(Z, na.rm = TRUE)
		if (!is.finite(z_mean)) z_mean <- 0
		ZA <- Z
		for (t in 1:N) {
			mu <- mean(Z[, , t], na.rm = TRUE)
			# a period with no observed cell starts at zero
			if (!is.finite(mu)) mu <- 0
			a <- rowMeans(Z[, , t], na.rm = TRUE) ; b <- colMeans(Z[, , t], na.rm = TRUE)
			a[is.na(a)] <- mu ; b[is.na(b)] <- mu
			ZA[, , t] <- outer(a, b, "+") - mu
		}
		Z[is.na(Z)] <- ZA[is.na(Z)]

		# initialize the other parameters; an effect the model does not hold starts at zero
		if (!isTRUE(rvar)) a[] <- 0
		if (!isTRUE(cvar)) b[] <- 0
		# the starting effects are the row and column means of the response and carry its level: the
		# intercept starts where the predictor has the level of the response. started at the level
		# itself, the predictor stood at three times the level, the first sweep drew a noise variance of
		# the size of the squared level and the first factor draw was made against that offset, which
		# could turn the sign of a symmetric factor's weight
		level_gap <- z_mean - mean(a) - mean(b)
		beta <- if (xP > 0) rnorm(xP, mean = 0, sd = 0.1 * sqrt(unit_var)) else numeric(0)
		if (xP > 0 && isTRUE(intercept)) {
			beta[1] <- level_gap
			# a binary panel starts at the intercept that reproduces its tie rate given
			# the starting effects, so a sparse panel does not start several probit units away
			if (identical(family, "binary")) {
				p_obs <- mean(Y > 0, na.rm = TRUE)
				if (is.finite(p_obs) && p_obs > 0 && p_obs < 1) {
					ab0 <- outer(a, b, "+")
					lev <- tryCatch(
						stats::uniroot(
							function(m) mean(stats::pnorm(m + ab0), na.rm = TRUE) - p_obs,
							c(-20, 20)
						)$root,
						error = .lame_halt_through(function(e) stats::qnorm(p_obs))
					)
					if (is.finite(lev)) beta[1] <- lev
				}
			}
		} else if (isTRUE(rvar)) {
			# without an intercept the effects carry the level, once
			a <- a + level_gap
		} else if (isTRUE(cvar)) {
			b <- b + level_gap
		}
		s2 <- unit_var
		rho <- 0
		Sab <- cov(cbind(a, b)) * tcrossprod(c(rvar, cvar))
		Sab <- .lame_start_sab_covariance(Sab, c(rvar, cvar), floor = 1e-6 * unit_var)
		U <- V <- matrix(0, nrow(Y[, , 1]), R)

	}

	# merge any user-supplied slots over the defaults computed above
	if (!is.null(user_start)) {
		# exact `[[` lookups: `$b` would partial-match `beta` and `$rho` would match
		# `rho_uv` / `rho_ab`
		if (!is.null(user_start[["Z"]])) Z <- user_start[["Z"]]
		if (!is.null(user_start[["beta"]])) beta <- user_start[["beta"]]
		if (!is.null(user_start[["a"]])) a <- user_start[["a"]]
		if (!is.null(user_start[["b"]])) b <- user_start[["b"]]
		# positions of another rank were brought to this rank by .lame_start_vals_model()
		if (!is.null(user_start[["U"]])) U <- user_start[["U"]]
		if (!is.null(user_start[["V"]])) V <- user_start[["V"]]
		if (!is.null(user_start[["rho"]])) rho <- user_start[["rho"]]
		if (!is.null(user_start[["s2"]])) s2 <- user_start[["s2"]]
		if (!is.null(user_start[["Sab"]])) Sab <- user_start[["Sab"]]
	}

	out <- list(
		Z = Z,
		beta = beta,
		a = a,
		b = b,
		U = U,
		V = V,
		rho = rho,
		s2 = s2,
		Sab = Sab
	)

	# dynamic hyperparameter scalars (e.g. from als_start_vals, checked by .lame_start_vals_model())
	# pass through; lame() reads them when the matching dynamic option is on
	for (nm in c("rho_uv", "sigma_uv", "rho_ab", "sigma_ab")) out[[nm]] <- user_start[[nm]]

	return(out)

}

# the starting residual of a symmetric factor: the mean over the periods of the latent response, less its
# level and its actor means, zero on the diagonal and where no period holds the cell; NULL when it is not
# a square matrix. `seen` marks the cells that hold an outcome: the start's fill of the other cells (level
# plus row and column means, get_start_vals()) is not data, and read as data a block of dyads never observed
# stood above the centred level and outweighed the factor with an eigenvalue of the other sign
.lame_sym_start_residual <- function(Z, seen = NULL) {
	if (!is.null(seen) && identical(dim(seen), dim(Z))) Z[!seen] <- NA
	Zbar <- if (length(dim(Z)) == 3L) apply(Z, c(1L, 2L), mean, na.rm = TRUE) else Z
	if (!is.matrix(Zbar) || nrow(Zbar) != ncol(Zbar)) return(NULL)
	Zbar[!is.finite(Zbar)] <- NA
	diag(Zbar) <- NA
	E0 <- Zbar - mean(Zbar, na.rm = TRUE)
	r0 <- rowMeans(E0, na.rm = TRUE)
	r0[!is.finite(r0)] <- 0
	E0 <- E0 - outer(r0, r0, "+")
	E0[is.na(E0)] <- 0
	(E0 + t(E0)) / 2
}

# signed starting factors of a static symmetric fit: leading R eigenvectors of the mean residual of the
# cells that hold an outcome (`seen`), V = U L carrying each eigenvalue's sign; NULL when the residual has
# no signal. the weight of a symmetric factor keeps the sign it starts with (the chain reaches the other
# sign only through zero), so the start has to read the data alone
.lame_signed_sym_start <- function(Z, R, unit_sd = 1, canonical_sign = FALSE, seen = NULL) {
	E0 <- .lame_sym_start_residual(Z, seen)
	if (is.null(E0) || nrow(E0) < R) return(NULL)
	if (!any(E0 != 0)) return(NULL)
	eig <- eigen(E0, symmetric = TRUE)
	k <- order(-abs(eig$values))[seq_len(R)]
	if (!all(is.finite(eig$values[k])) || any(eig$values[k] == 0)) return(NULL)
	# eigenvector signs are arbitrary and can change with the scale of the matrix, so a normal
	# response takes the sign that makes the largest coordinate positive and y and c y start alike
	if (canonical_sign) {
		for (j in k) {
			v <- eig$vectors[, j]
			if (v[which.max(abs(v))] < 0) eig$vectors[, j] <- -v
		}
	}
	# unit-free coordinates; the weights carry the unit of the response (V = U L, |L| = unit_sd)
	U <- eig$vectors[, k, drop = FALSE] %*% diag(sqrt(0.5 * abs(eig$values[k])) / sqrt(unit_sd), nrow = R)
	list(U = U, V = U %*% diag(sign(eig$values[k]) * unit_sd, nrow = R))
}

# start values with the names dropped from the coefficient and effect slots,
# since the samplers would copy a label into every scalar computed from them;
# the positions and the interaction matrix keep their dimnames
# start values read by name: a named `beta` whose names are the coefficient names in another order, and named
# effects `a` / `b` (a vector, or one column per period) whose names are the row / column actors in another
# order, are put in the fit's order; anything else is read by position, as before
.lame_start_by_name <- function(start_vals, coef_names = NULL, row_names = NULL, col_names = NULL) {
	if (!is.list(start_vals)) return(start_vals)
	perm <- function(have, want) {
		!is.null(have) && !is.null(want) && length(have) == length(want) && !anyNA(have) && all(nzchar(have)) &&
			!anyDuplicated(have) && setequal(have, want) && !identical(as.character(have), as.character(want))
	}
	b <- start_vals[["beta"]]
	if (is.numeric(b) && is.null(dim(b)) && perm(names(b), coef_names)) start_vals[["beta"]] <- b[coef_names]
	for (nm in c("a", "b")) {
		x <- start_vals[[nm]]
		want <- if (nm == "a") row_names else col_names
		if (!is.numeric(x)) next
		if (is.null(dim(x)) && perm(names(x), want)) start_vals[[nm]] <- x[want]
		if (length(dim(x)) == 2L && perm(rownames(x), want)) start_vals[[nm]] <- x[want, , drop = FALSE]
	}
	start_vals
}

.start_vals_plain <- function(start_vals) {
	if (!is.list(start_vals)) return(start_vals)
	for (nm in intersect(c("beta", "a", "b"), names(start_vals))) {
		x <- start_vals[[nm]]
		if (is.numeric(x)) start_vals[[nm]] <- unname(x)
	}
	start_vals
}
