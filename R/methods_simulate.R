# steps that the simulate methods (simulate.ame, simulate.lame, simulate.ame_als) share, one copy each

#' Set the seed for the calling function and restore the caller's stream when it exits
#'
#' @param seed the seed given to set.seed(); NULL only registers the restore
#' @param envir the frame whose exit restores the global random-number stream
#' @keywords internal
#' @noRd
.local_seed <- function(seed, envir = parent.frame()) {
	had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
	old_seed <- if (had_seed) get(".Random.seed", envir = globalenv()) else NULL
	do.call(on.exit, list(bquote(.core_seed_restore(.(had_seed), .(old_seed))), add = TRUE), envir = envir)
	if (!is.null(seed)) set.seed(seed)
	invisible(NULL)
}

#' Burn-in and thinning of the stored draws of an approximate simulation
#'
#' BETA is draws x coefficients, or draws x coefficients x periods under dynamic_beta.
#' @return list of BETA, VC and stored_index (the positions of the kept draws among the stored ones)
#' @keywords internal
#' @noRd
.sim_thin_draws <- function(BETA, VC, burn_in, thin) {
	stored_index <- seq_len(dim(BETA)[1L])
	beta_is_dyn <- length(dim(BETA)) == 3L
	if (burn_in > 0 && burn_in < dim(BETA)[1]) {
		if (beta_is_dyn) BETA <- BETA[-(1:burn_in), , , drop = FALSE]
		else BETA <- BETA[-(1:burn_in), , drop = FALSE]
		VC <- VC[-(1:burn_in), , drop = FALSE]
		stored_index <- stored_index[-(1:burn_in)]
	}
	if (thin > 1) {
		keep <- seq(1, dim(BETA)[1], by = thin)
		if (beta_is_dyn) BETA <- BETA[keep, , , drop = FALSE]
		else BETA <- BETA[keep, , drop = FALSE]
		VC <- VC[keep, , drop = FALSE]
		stored_index <- stored_index[keep]
	}
	list(BETA = BETA, VC = VC, stored_index = stored_index)
}

#' The variance components of one stored draw
#'
#' By name when VC has column names, else by position for the fit's layout.
#' @return list of s2 (error variance), rho, va and vb (additive-effect variances)
#' @keywords internal
#' @noRd
.sim_vc_draw <- function(VC, s, symmetric, bip) {
	vc_names <- colnames(VC)
	if (!is.null(vc_names)) {
		s2 <- if ("ve" %in% vc_names) VC[s, "ve"] else VC[s, ncol(VC)]
		rho <- if ("rho" %in% vc_names) VC[s, "rho"] else 0
		va <- if ("va" %in% vc_names) VC[s, "va"] else VC[s, 1]
		vb <- if ("vb" %in% vc_names) VC[s, "vb"] else va
	} else if (symmetric) {
		s2 <- VC[s, ncol(VC)]
		rho <- 0
		va <- VC[s, 1]
		vb <- va
	} else if (bip) {
		s2 <- VC[s, 3]
		rho <- 0
		va <- VC[s, 1]
		vb <- VC[s, 2]
	} else {
		s2 <- VC[s, ncol(VC)]
		rho <- VC[s, ncol(VC) - 1]
		va <- VC[s, 1]
		vb <- VC[s, 3]
	}
	list(s2 = s2, rho = rho, va = va, vb = vb)
}

#' Posterior means plus their posterior spread, so a convex link does not under-predict the mean
#'
#' Unchanged when no sd of the same length is stored.
#' @keywords internal
#' @noRd
.sim_jitter <- function(x, x_sd) {
	if (!is.null(x_sd) && length(x_sd) == length(x)) {
		x <- x + rnorm(length(x), 0, pmax(as.numeric(x_sd), 0))
	}
	x
}

#' One side's additive effects for an approximate draw (simulate.ame, and the posterior start of
#' static effects in simulate.lame)
#'
#' Each side on its own: a saved draw of that side when available, else its posterior means with
#' their spread (when the lengths match the grid), else draws from the effect variance.
#' @keywords internal
#' @noRd
.sim_effect_draw <- function(samples, pm, pm_sd, n_len, var) {
	if (!is.null(samples)) return(samples[, sample.int(ncol(samples), 1)])
	if (!is.null(pm) && length(pm) == n_len) return(.sim_jitter(as.numeric(pm), pm_sd))
	rnorm(n_len, mean = 0, sd = sqrt(var))
}

#' The regression part of the linear predictor of one draw (or one period of a draw)
#'
#' @param beta the coefficients, mapped onto the design slices first; the zero test and the
#'   intercept-only case read the mapped vector
#' @keywords internal
#' @noRd
.sim_linear_predictor <- function(beta, X, n_row, n_col) {
	# symmetric fits store one merged nodal coefficient per covariate, so slices map to coefficients by name
	beta <- .beta_on_design(beta, if (length(dim(X)) == 3L) dimnames(X)[[3L]])
	if (length(beta) > 0 && any(beta != 0)) {
		if (length(dim(X)) == 3 && dim(X)[3] > 0) {
			EZ <- array(0, dim = c(n_row, n_col))
			for (k in 1:min(dim(X)[3], length(beta))) {
				EZ <- EZ + beta[k] * X[, , k]
			}
		} else {
			EZ <- matrix(beta[1], n_row, n_col) # intercept only
		}
	} else {
		EZ <- matrix(0, n_row, n_col)
	}
	EZ
}

#' The L of a symmetric fit's U L U' term as a matrix
#' @keywords internal
#' @noRd
.sim_L_matrix <- function(L) {
	if (is.matrix(L)) L else diag(L, nrow = length(L))
}

#' One simulated network from its linear predictor, by family
#'
#' The diagonal of a unipartite network is NA and a symmetric fit's draw is mirrored, since the
#' simY_* draws add independent noise per cell.
#' @param t the period; a data-induced ordinal draw takes that period of the fitted network as its category
#'   template (.sim_ord_template); a cross-sectional fit is period 1
#' @param cut_index the stored draw whose saved cutpoints an explicit-cutpoint ordinal fit uses
#' @param exposure the period exposure of a Poisson draw
#' @param blank TRUE for a period with no reciprocity or error variance: an NA network
#' @keywords internal
#' @noRd
.sim_family_draw <- function(family, EZ, rho, s2, bip, symmetric, fit, cut_index, t,
	exposure = 1, blank = FALSE, call = parent.frame()) {
	if (blank) {
		Y_sim <- matrix(NA_real_, nrow(EZ), ncol(EZ), dimnames = dimnames(EZ))
	} else if (family == "binary") {
		Y_sim <- simY_bin(EZ, rho, bipartite = bip)
	} else if (family == "normal") {
		Y_sim <- simY_nrm(EZ, rho, s2, bipartite = bip)
	} else if (family == "ordinal") {
		if (identical(fit$ordinal_cutpoints, "explicit")) {
			Y_sim <- .simY_ord_explicit(
				EZ,
				rho,
				.ordinal_saved_cutpoints(fit, cut_index),
				fit$ordinal_levels,
				symmetric
			)
		} else {
			# simY_ord takes the data as the category template; only a fit that holds no network has none
			y_template <- .sim_ord_template(fit, t)
			if (is.null(y_template)) {
				.lame_abort(
					"Approximate simulation of an ordinal fit needs the fitted network ({.code fit$Y}) for its categories.",
					class = "lame_simulate_no_network",
					call = call
				)
			}
			Y_sim <- simY_ord(EZ, rho, y_template, bipartite = bip)
		}
	} else if (family == "poisson") {
		# latent overdispersion layer: Y ~ Poisson(exposure * exp(Z)), Z ~ N(EZ, s2 * Sigma_rho)
		Z_od <- simZ(EZ, rho, s2, bipartite = bip)
		if (isTRUE(exposure != 1)) {
			Y_sim <- simY_pois_exposure(Z_od, exposure, bipartite = bip)
		} else {
			Y_sim <- simY_pois(Z_od, bipartite = bip)
		}
	} else {
		.lame_abort(paste0("Family ", family, " not yet implemented for simulation"), call = call)
	}

	if (!bip) {
		diag(Y_sim) <- NA
	}
	if (isTRUE(symmetric) && !bip && nrow(Y_sim) == ncol(Y_sim)) {
		Y_sim[lower.tri(Y_sim)] <- t(Y_sim)[lower.tri(Y_sim)]
	}
	Y_sim
}

#' The actor level of moving additive effects: the fit's level, else the time average of the paths
#' @keywords internal
#' @noRd
.sim_effect_level <- function(level, dyn) {
	if (!is.null(level)) as.numeric(level) else if (is.matrix(dyn)) rowMeans(dyn, na.rm = TRUE) else NULL
}

#' A draw of the level's posterior spread (zero where no sd of matching rows is stored)
#' @keywords internal
#' @noRd
.sim_level_jitter <- function(lev, dyn_sd) {
	jit <- if (is.matrix(dyn_sd) && nrow(dyn_sd) == length(lev))
		rnorm(length(lev), 0, rowMeans(dyn_sd, na.rm = TRUE)) else rep(0, length(lev))
	jit[!is.finite(jit)] <- 0
	jit
}

#' The last fitted period's deviation of moving effects from their level (0 when not stored)
#' @keywords internal
#' @noRd
.sim_last_deviation <- function(dyn, level, n_len) {
	dev <- if (is.matrix(dyn) && !is.null(level) && nrow(dyn) == n_len)
		dyn[, ncol(dyn)] - level else 0
	dev[!is.finite(dev)] <- 0
	dev
}

#' The last period of n x r x T positions as an n x r matrix; absent actors at the origin
#' @keywords internal
#' @noRd
.sim_last_slice <- function(A) {
	M <- matrix(
		A[, , dim(A)[3]],
		nrow = dim(A)[1],
		ncol = dim(A)[2]
	)
	M[!is.finite(M)] <- 0
	M
}

#' The last period's posterior sd of n x r x T positions (non-finite as 0); NULL unless stored
#' with the positions' shape
#' @keywords internal
#' @noRd
.sim_last_slice_sd <- function(A_sd, A) {
	if (is.null(A_sd) || length(dim(A_sd)) != 3 || !all(dim(A_sd) == dim(A))) return(NULL)
	M <- matrix(A_sd[, , dim(A)[3]], dim(A)[1], dim(A)[2])
	M[!is.finite(M)] <- 0
	M
}

#' The ordinal category template of period t: the period's data, or every period's when the period
#' has no observed cell; a cross-sectional fit's network is its one period
#' @keywords internal
#' @noRd
.sim_ord_template <- function(fit, t) {
	# by exact name: fit$Y would partially match the fitted means (YPM) of a fit without its network
	Y <- fit[["Y", exact = TRUE]]
	y_for_sim <- if (is.list(Y)) Y[[t]] else if (length(dim(Y)) == 3L) Y[, , t] else Y
	if (!is.null(y_for_sim) && !any(!is.na(y_for_sim))) y_for_sim <- unlist(Y, use.names = FALSE)
	y_for_sim
}
