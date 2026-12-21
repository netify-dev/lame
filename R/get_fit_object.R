#' Get fitted object from MCMC results
#'
#' @param APS summed additive sender random effects (or matrix for dynamic)
#' @param BPS summed additive receiver random effects (or matrix for dynamic)
#' @param UVPS summed multiplicative random effects
#' @param YPS sum over the stored draws of the mean response given each draw
#'   (binary, normal and explicit-cutpoint ordinal), of the average of ten
#'   replicated outcomes per draw (data-induced ordinal) or of the
#'   replicated outcome (Poisson). For a Poisson fit the
#'   fitted values \code{YPM} are not formed from it: they are the mean counts
#'   at the posterior means of the linear predictor and of the residual variance
#' @param BETA Matrix of draws for regression coefficient estimates
#' @param VC Matrix of draws for variance estimates
#' @param GOF Matrix of draws for goodness of fit calculations
#' @param Xlist List based version of design array
#' @param actorByYr List of actors by time point. In bipartite mode this is
#'   the per-year list of row actors.
#' @param colActorByYr Bipartite only. List of column actors by time point;
#'   defaults to \code{NULL} (unipartite).
#' @param start_vals start_vals for future model run
#' @param symmetric logical indicating whether model is symmetric
#' @param tryErrorChecks list with counts of MCMC errors
#' @param model.name Name of the model (optional)
#' @param U Latent sender positions (optional, for dynamic UV)
#' @param V Latent receiver positions (optional, for dynamic UV)
#' @param dynamic_uv logical indicating whether UV effects are dynamic
#' @param dynamic_ab logical indicating whether additive effects are dynamic
#' @param bip logical indicating whether the network is bipartite
#' @param rho_ab temporal correlation parameter for additive effects (optional)
#' @param rho_uv temporal correlation parameter for multiplicative effects (optional)
#' @param family character string specifying the model family (e.g., "binary", "normal", "poisson")
#' @param nA number of actors in first mode (for bipartite networks)
#' @param nB number of actors in second mode (for bipartite networks)
#' @param n_time number of time periods (for longitudinal models)
#' @param Y_obs original observed network (stored for residuals computation)
#' @param G bipartite interaction matrix mapping row to column latent spaces
#' @param L_dyn for symmetric fits with dynamic positions, the posterior mean
#'   of the diagonal of the product \eqn{U_t L U_t'}
#' @param dynamic_beta logical or scalar; whether the BETA storage is 3-D
#'   (dynamic_beta path). Default \code{FALSE}.
#' @param beta_dynamic_mask logical vector marking which coefficients are dynamic.
#' @param beta_dynamic_groups character vector of per-coefficient block labels
#'   ("intercept", "dyad", "row", "col"); \code{""} for static coefficients.
#' @param rho_beta named numeric vector of per-block AR(1) rho values (one
#'   per dynamic block).
#' @param sigma_beta named numeric vector of per-block AR(1) innovation
#'   standard deviations.
#' @param RHO_BETA matrix of per-iteration rho_beta draws (rows = MCMC draw,
#'   cols = dynamic block).
#' @param SIGMA_BETA matrix of per-iteration sigma_beta draws.
#' @param dynamic_rho logical indicating whether residual dyadic reciprocity
#'   varies by period.
#' @param RHO matrix of per-iteration, per-period dyadic reciprocity draws.
#' @param VE matrix of per-iteration, per-period error variance draws
#'   (\code{dynamic_rho = TRUE}).
#' @param rho_path numeric vector of period-specific dyadic reciprocity values.
#' @param period_exposure optional vector of period exposures (Poisson); the
#'   fitted mean count of a period is multiplied by its exposure.
#' @return Fitted AME object
#' @author Shahryar Minhas
#' @keywords internal
#' @noRd
get_fit_object <- function(
	APS,
	BPS,
	UVPS,
	YPS,
	BETA,
	VC,
	GOF,
	Xlist,
	actorByYr,
	colActorByYr = NULL,
	start_vals,
	symmetric,
	tryErrorChecks,
	model.name = NULL,
	U = NULL,
	V = NULL,
	dynamic_uv = FALSE,
	dynamic_ab = FALSE,
	bip = FALSE,
	rho_ab = NULL,
	rho_uv = NULL,
	family = NULL,
	nA = NULL,
	nB = NULL,
	n_time = NULL,
	Y_obs = NULL,
	G = NULL,
	dynamic_beta = FALSE,
	beta_dynamic_mask = NULL,
	beta_dynamic_groups = NULL,
	rho_beta = NULL,
	sigma_beta = NULL,
	RHO_BETA = NULL,
	SIGMA_BETA = NULL,
	dynamic_rho = FALSE,
	RHO = NULL,
	VE = NULL,
	rho_path = NULL,
	L_dyn = NULL,
	period_exposure = NULL
) {
	# a 3-D BETA is the dynamic_beta storage; its per-period mean is p x T
	.beta_is_dynamic <- !is.null(BETA) && length(dim(BETA)) == 3L

	who <- .core_fit_actors(APS, BPS, actorByYr, colActorByYr, bip)
	actors <- who$actors
	row_actors <- who$row_actors
	col_actors <- who$col_actors
	rm(who)
	pd_labs <- dimnames(YPS)[[3]]
	N <- dim(YPS)[3]

	ab <- .core_fit_effect_means(APS, BPS, VC, dynamic_ab, bip, actors, row_actors, col_actors, pd_labs)
	APM <- ab$APM
	BPM <- ab$BPM
	APM_avg <- ab$APM_avg
	BPM_avg <- ab$BPM_avg
	rm(ab)
	YPM <- YPS / nrow(VC)
	if (!bip) {
		dimnames(YPM) <- list(actors, actors, pd_labs)
	} else {
		dimnames(YPM) <- list(row_actors, col_actors, pd_labs)
	}

	# expected latent values EZ
	ez <- if (!bip) {
		.core_fit_ez_unipartite(BETA, Xlist, UVPS, APM, BPM, APM_avg, BPM_avg, dynamic_uv, dynamic_ab, actors, pd_labs)
	} else {
		.core_fit_ez_bipartite(BETA, Xlist, UVPS, U, V, G, APM, BPM, APM_avg, BPM_avg, dynamic_ab, nA, nB, n_time,
			row_actors, col_actors, pd_labs)
	}
	EZ <- ez$EZ
	UVPM <- ez$UVPM
	rm(ez)

	# dimnames of UVPM
	if (!bip) UVPM <- .core_fit_uvpm_names(UVPM, dynamic_uv, actors, actorByYr, pd_labs)
	# BETA is 2-D, or 3-D under dynamic_beta
	if (length(dim(BETA)) == 2L) {
		rownames(BETA) <- NULL
	} else if (length(dim(BETA)) == 3L) {
		dn <- dimnames(BETA)
		if (!is.null(dn)) dimnames(BETA) <- list(NULL, dn[[2]], dn[[3]])
	}

	# dimnames of U and V
	if (!symmetric) {
		if (dynamic_uv && !is.null(U) && !is.null(V)) {
			uv <- .core_fit_uv_names(U, V, bip, actors, row_actors, col_actors, pd_labs)
			U <- uv$U
			V <- uv$V
			rm(uv)
		} else if (bip) {
			# static positions are the factors of UVPM, formed below (see .lame_static_positions)
			if (length(dim(UVPM)) == 2L && length(row_actors) == nrow(UVPM) && length(col_actors) == ncol(UVPM))
				dimnames(UVPM) <- list(row_actors, col_actors)
		}
	}

	if (symmetric) {
		if (dynamic_uv && !is.null(U)) {
			# the product is u_t L u_t' with L the posterior mean diagonal
			if (length(dim(U)) == 3) {
				dimnames(U) <- list(actors, NULL, pd_labs)
			} else {
				rownames(U) <- actors
			}
			ULUPM <- UVPM
			L <- L_dyn
		} else {
			# static positions are the factors of ULUPM, formed below (see .lame_static_positions)
			ULUPM <- UVPM
			L <- NULL
			rownames(ULUPM) <- colnames(ULUPM) <- actors
		}
		for (t in 1:N) {
			EZ[, , t] <- .5 * (EZ[, , t] + t(EZ[, , t]))
			YPM[, , t] <- .5 * (YPM[, , t] + t(YPM[, , t]))
		}
	}

	# per-actor objects use the sorted actor order from the sampler
	if (!bip) {
		EZ <- .lame_array_to_list(EZ, lapply(actorByYr, .lame_sort_names), pd_labs)
		YPM <- .lame_array_to_list(YPM, lapply(actorByYr, .lame_sort_names), pd_labs)
	} else if (!is.null(EZ) && is.array(EZ) && length(dim(EZ)) == 3) {
		per <- .core_fit_period_lists_bip(EZ, YPM, actorByYr, colActorByYr, pd_labs)
		EZ <- per$EZ
		YPM <- per$YPM
		rm(per)
	}

	# GOF statistics as a named list
	if (is.array(GOF) && length(dim(GOF)) == 3) GOF <- .core_fit_gof_list(GOF)

	# assemble the fit: a symmetric fit has one effect per actor and the product U L U'
	fit <- c(
		list(
			BETA = BETA,
			VC = VC,
			APM = APM
		),
		if (symmetric) list(U = U, L = L, ULUPM = ULUPM) else list(BPM = BPM, U = U, V = V, UVPM = UVPM),
		list(
			EZ = EZ,
			YPM = YPM,
			GOF = GOF,
			start_vals = start_vals,
			tryErrorChecks = tryErrorChecks,
			model.name = model.name,
			family = family,
			symmetric = symmetric,
			mode = if (bip) "bipartite" else "unipartite"
		)
	)
	if (dynamic_ab && is.matrix(APM)) {
		fit$a_dynamic <- APM
		if (!symmetric) fit$b_dynamic <- BPM
		fit$APM <- APM_avg
		if (!symmetric) fit$BPM <- BPM_avg
	}
	if (!is.null(rho_ab)) fit$rho_ab <- rho_ab
	if (!is.null(rho_uv)) fit$rho_uv <- rho_uv
	fit$dynamic_rho <- isTRUE(dynamic_rho)
	if (!is.null(RHO)) {
		fit$RHO <- RHO
		fit$rho_path <- colMeans(RHO, na.rm = TRUE)
		fit$rho_path[is.nan(fit$rho_path)] <- NA_real_
	} else if (!is.null(rho_path)) {
		fit$rho_path <- rho_path
	}
	if (!is.null(VE)) {
		fit$VE <- VE
		fit$ve_path <- colMeans(VE, na.rm = TRUE)
		fit$ve_path[is.nan(fit$ve_path)] <- NA_real_
	}
	if (!is.null(Y_obs)) fit$Y <- Y_obs
	if (bip) {
		fit$nA <- nA
		fit$nB <- nB
		if (!is.null(G)) fit[["G"]] <- G
	}
	if (!is.null(n_time)) fit$n_time <- n_time
	fit$dynamic_uv <- dynamic_uv
	fit$dynamic_ab <- dynamic_ab
	fit$dynamic_beta <- isTRUE(dynamic_beta) || .beta_is_dynamic
	# dynamic_beta metadata for the S3 methods
	if (.beta_is_dynamic) {
		fit$beta_dynamic_mask <- beta_dynamic_mask
		fit$beta_dynamic_groups <- beta_dynamic_groups
		# per-period posterior-mean beta
		fit$beta_path <- apply(BETA, c(2, 3), mean)
		if (!is.null(RHO_BETA)) fit$RHO_BETA <- RHO_BETA
		if (!is.null(SIGMA_BETA)) fit$SIGMA_BETA <- SIGMA_BETA
		if (!is.null(rho_beta)) fit$rho_beta <- rho_beta
		if (!is.null(sigma_beta)) fit$sigma_beta <- sigma_beta
	}
	if (!is.null(Xlist)) fit$Xlist <- Xlist
	# Poisson fitted count is e_t exp(EZ + s2 / 2) at the posterior means, not the
	# average of the replicated counts (see .poisson_fitted_mean); a run that stored no draw has none
	if (identical(family, "poisson") && !is.null(fit$EZ) && is.matrix(VC) && "ve" %in% colnames(VC) &&
			any(is.finite(VC[, "ve"]))) {
		fit$YPM <- .poisson_fitted_from_fit(fit, EZ = fit$EZ, exposure = period_exposure)
	}
	# static positions: the factors of the posterior mean product at the rank of the sampler's state
	if (!dynamic_uv) {
		if (is.null(fit[["U"]]) && !is.null(start_vals)) {
			fit[["U"]] <- start_vals[["U"]]
			if (!symmetric) fit[["V"]] <- start_vals[["V"]]
		}
		fit <- .lame_static_positions(fit)
	}
	class(fit) <- "ame"
	fit$intercept_level <- "population"
	return(fit)
}

# actor names of one axis of a panel fit: the sorted actors of every period when they match the
# number of effects, default names otherwise
.core_axis_actors <- function(by_year, n, prefix) {
	real <- .lame_sort_names(unique(unlist(by_year)))
	if (length(real) == n) real else paste0(prefix, seq_len(n))
}

# the linear predictor of each period of a one-mode panel, from the period's coefficients, additive
# effects and multiplicative term (functions of the period)
.core_ez_by_period <- function(Xlist, beta_at_t, ab_at_t, uv_at_t, n_actors) {
	N_t <- length(Xlist)
	I_mat <- diag(n_actors)
	EZ <- array(NA_real_, dim = c(n_actors, n_actors, N_t))
	for (t in seq_len(N_t)) {
		EZ_t <- get_EZ_cpp(
			list(Xlist[[t]]),
			beta_at_t(t),
			ab_at_t(t),
			uv_at_t(t),
			I_mat
		)
		EZ[, , t] <- EZ_t[, , 1]
	}
	EZ
}

# positions of one axis of a two-mode panel as an actors x rank x periods cube: static positions
# repeated over the periods, a cube kept, none a zero cube of rank one
.core_position_cube <- function(U, n, N_t) {
	R <- if (!is.null(U) && length(dim(U)) == 3) dim(U)[2] else if (!is.null(U)) ncol(U) else 1
	if (!is.null(U) && length(dim(U)) == 2) {
		cube <- array(0, dim = c(n, R, N_t))
		for (t in 1:N_t) cube[, , t] <- U
	} else if (!is.null(U) && length(dim(U)) == 3) {
		cube <- U
	} else {
		cube <- array(0, dim = c(n, 1, N_t))
	}
	cube
}

# posterior mean of the coefficients per period (p x T) under a 3-D dynamic_beta BETA, overall otherwise
.core_beta_mean_per_t <- function(B) {
	if (length(dim(B)) == 3L) apply(B, c(2, 3), mean)
	else colMeans(B)
}

# posterior mean of the coefficients over draws (and periods, under a 3-D dynamic_beta BETA)
.core_beta_mean_overall <- function(B) {
	if (length(dim(B)) == 3L) apply(B, 2, mean)
	else colMeans(B)
}

# actor names of a panel fit from its effect sums (APS, BPS), or from the actors of each period when the
# sums are unnamed (dynamic_ab); list of actors and, two-mode, row_actors and col_actors (NULL one-mode)
.core_fit_actors <- function(APS, BPS, actorByYr, colActorByYr, bip) {
	row_actors <- col_actors <- NULL
	if (bip) {
		if (is.matrix(APS)) {
			row_actors <- rownames(APS)
			col_actors <- rownames(BPS)
		} else {
			row_actors <- names(APS)
			col_actors <- names(BPS)
		}
		# dynamic_ab bipartite stores APS/BPS unnamed; recover the sorted actor names from actorByYr/colActorByYr
		n_row_a <- if (is.matrix(APS)) nrow(APS) else length(APS)
		n_col_a <- if (is.matrix(BPS)) nrow(BPS) else length(BPS)
		if (is.null(row_actors)) row_actors <- .core_axis_actors(actorByYr, n_row_a, "Row")
		if (is.null(col_actors)) col_actors <- .core_axis_actors(colActorByYr, n_col_a, "Col")
		actors <- row_actors
	} else {
		if (is.matrix(APS)) {
			actors <- rownames(APS)
		} else {
			actors <- names(APS)
		}
		if (is.null(actors)) {
			n_a <- if (is.matrix(APS)) nrow(APS) else length(APS)
			# a dynamic_ab fit stores APS unnamed; recover the sorted actor names from actorByYr
			real_actors <- .lame_sort_names(unique(unlist(actorByYr)))
			actors <- if (length(real_actors) == n_a) {
				real_actors
			} else {
				paste0("Actor", 1:n_a)
			}
		}
	}
	list(actors = actors, row_actors = row_actors, col_actors = col_actors)
}

# posterior means of the additive effects: per period (actors x periods) and averaged over the periods
# under dynamic_ab, the sums over the stored draws divided by their number otherwise
.core_fit_effect_means <- function(APS, BPS, VC, dynamic_ab, bip, actors, row_actors, col_actors, pd_labs) {
	if (dynamic_ab && is.matrix(APS)) {
		APM <- APS
		BPM <- BPS
		# saved additive paths and their SDs inherit these period labels
		colnames(APM) <- colnames(BPM) <- pd_labs
		if (bip) {
			rownames(APM) <- row_actors
			rownames(BPM) <- col_actors
			APM_avg <- rowMeans(APM); names(APM_avg) <- row_actors
			BPM_avg <- rowMeans(BPM); names(BPM_avg) <- col_actors
		} else {
			rownames(APM) <- rownames(BPM) <- actors
			APM_avg <- rowMeans(APM); names(APM_avg) <- actors
			BPM_avg <- rowMeans(BPM); names(BPM_avg) <- actors
		}
	} else {
		APM <- APS / nrow(VC)
		BPM <- BPS / nrow(VC)
		if (bip) {
			names(APM) <- row_actors
			names(BPM) <- col_actors
		} else {
			names(APM) <- names(BPM) <- actors
		}
		APM_avg <- APM
		BPM_avg <- BPM
	}
	list(APM = APM, BPM = BPM, APM_avg = APM_avg, BPM_avg = BPM_avg)
}

# expected latent values EZ of a one-mode panel fit (actors x actors x periods) and the product mean UVPM
.core_fit_ez_unipartite <- function(BETA, Xlist, UVPS, APM, BPM, APM_avg, BPM_avg, dynamic_uv, dynamic_ab, actors, pd_labs) {
	.beta_is_dynamic <- !is.null(BETA) && length(dim(BETA)) == 3L
	# per-period or overall beta mean, depending on dynamic_beta
	beta_per_t <- .core_beta_mean_per_t(BETA) # p x T matrix or p-vector
	beta_overall <- .core_beta_mean_overall(BETA)
	# a symmetric fit stores one <v>_node coefficient for the <v>_row and <v>_col slices of
	# the design, so the coefficients are laid out on the design's slices before contraction
	.beta_at_t <- function(t) {
		b <- if (.beta_is_dynamic) beta_per_t[, t] else beta_overall
		.beta_on_design(b, dimnames(Xlist[[t]])[[3]])
	}
	if (dynamic_uv && length(dim(UVPS)) == 3) {
		UVPM <- UVPS
		# EZ per period so the time-varying u_t v_t' term enters it
		EZ <- .core_ez_by_period(
			Xlist,
			.beta_at_t,
			function(t) outer(
				if (dynamic_ab && is.matrix(APM)) APM[, t] else APM_avg,
				if (dynamic_ab && is.matrix(BPM)) BPM[, t] else BPM_avg,
				"+"
			),
			function(t) UVPS[, , t],
			dim(UVPS)[1]
		)
	} else {
		UVPM <- UVPS
		if (length(dim(UVPM)) == 2) {
			# dynamic_ab with static UV: each period uses its own a_t and b_t
			if (dynamic_ab && is.matrix(APM)) {
				EZ <- .core_ez_by_period(Xlist, .beta_at_t, function(t) outer(APM[, t], BPM[, t], "+"), function(t) UVPM, nrow(UVPM))
			} else if (.beta_is_dynamic) {
				# dynamic_beta with static a/b: per-period beta
				EZ <- .core_ez_by_period(Xlist, .beta_at_t, function(t) outer(APM_avg, BPM_avg, "+"), function(t) UVPM, nrow(UVPM))
			} else {
				EZ <- get_EZ_cpp(
					Xlist,
					.beta_at_t(1L),
					outer(APM_avg, BPM_avg, "+"),
					UVPM,
					diag(nrow(UVPM))
				)
			}
		}
	}

	dimnames(EZ) <- list(actors, actors, pd_labs)
	list(EZ = EZ, UVPM = UVPM)
}

# expected latent values EZ of a two-mode panel fit (row actors x column actors x periods; NULL, with a
# warning, when it cannot be formed) and the product mean UVPM
.core_fit_ez_bipartite <- function(BETA, Xlist, UVPS, U, V, G, APM, BPM, APM_avg, BPM_avg, dynamic_ab, nA, nB, n_time,
		row_actors, col_actors, pd_labs) {
	.beta_is_dynamic <- !is.null(BETA) && length(dim(BETA)) == 3L
	UVPM <- UVPS
	if (!is.null(Xlist) && !is.null(G) && !is.null(nA) && !is.null(nB)) {
		N_t <- if (!is.null(n_time)) n_time else length(Xlist)
		# bipartite dynamic_beta: per-period beta in base_cube
		beta_per_t_bip <- .core_beta_mean_per_t(BETA)
		beta_overall_bip <- .core_beta_mean_overall(BETA)

		base_cube <- array(0, dim = c(nA, nB, N_t))
		for (t in 1:N_t) {
			beta_t_here <- if (.beta_is_dynamic) beta_per_t_bip[, t] else beta_overall_bip
			if (length(beta_t_here) > 0 && !is.null(Xlist[[t]])) {
				p_x <- min(length(beta_t_here), dim(Xlist[[t]])[3])
				for (k in 1:p_x) {
					base_cube[, , t] <- base_cube[, , t] + beta_t_here[k] * Xlist[[t]][, , k]
				}
			}
		}

		# per-period effects when dynamic, the static ones otherwise
		a_mat_ez <- if (isTRUE(dynamic_ab) && is.matrix(APM) && ncol(APM) == N_t) APM else matrix(APM_avg, nA, N_t)
		b_mat_ez <- if (isTRUE(dynamic_ab) && is.matrix(BPM) && ncol(BPM) == N_t) BPM else matrix(BPM_avg, nB, N_t)

		U_cube <- .core_position_cube(U, nA, N_t)
		V_cube <- .core_position_cube(V, nB, N_t)

		# the multiplicative term enters at its posterior mean, the identified product;
		# the coordinates are used only when no product mean is available
		uv_ok <- !is.null(UVPM) && all(is.finite(UVPM)) &&
			((length(dim(UVPM)) == 3L && all(dim(UVPM) == c(nA, nB, N_t))) ||
					(length(dim(UVPM)) == 2L && all(dim(UVPM) == c(nA, nB))))
		if (uv_ok) {
			EZ <- base_cube
			for (t in 1:N_t) {
				uv_t <- if (length(dim(UVPM)) == 3L) UVPM[, , t] else UVPM
				EZ[, , t] <- base_cube[, , t] + outer(a_mat_ez[, t], b_mat_ez[, t], "+") + uv_t
			}
		} else {
			EZ <- tryCatch(
				get_EZ_bip_cpp(base_cube, a_mat_ez, b_mat_ez, U_cube, V_cube, G),
				error = .lame_halt_through(function(e) {
					cli::cli_warn(
						c(
							'The linear predictor {.code fit$EZ} could not be formed from the posterior mean positions, so it is not stored.',
							'x' = '{conditionMessage(e)}'
						),
						class = 'lame_ez_unavailable'
					)
					NULL
				})
			)
		}
		if (!is.null(EZ) && length(dim(EZ)) == 3L && !is.null(row_actors) &&
				!is.null(col_actors) && length(row_actors) == dim(EZ)[1L] &&
				length(col_actors) == dim(EZ)[2L]) {
			dimnames(EZ) <- list(row_actors, col_actors, pd_labs)
		}
	} else {
		cli::cli_warn(
			'The linear predictor {.code fit$EZ} needs the design, the interaction matrix {.code G} and both actor counts; one is missing, so it is not stored.',
			class = 'lame_ez_unavailable'
		)
		EZ <- NULL
	}
	list(EZ = EZ, UVPM = UVPM)
}

# actor and period names of the product mean of a one-mode panel fit; under dynamic_uv an actor absent
# from a period has NA row and column there, so each slice covers the same actors as that period's EZ and YPM
.core_fit_uvpm_names <- function(UVPM, dynamic_uv, actors, actorByYr, pd_labs) {
	if (dynamic_uv && length(dim(UVPM)) == 3) {
		dimnames(UVPM) <- list(actors, actors, pd_labs)
		if (!is.null(actorByYr) && length(actorByYr) == dim(UVPM)[3]) {
			for (tt in seq_len(dim(UVPM)[3])) {
				absent <- setdiff(actors, actorByYr[[tt]])
				if (length(absent) > 0L) {
					UVPM[absent, , tt] <- NA
					UVPM[, absent, tt] <- NA
				}
			}
		}
	} else if (length(dim(UVPM)) == 2) {
		rownames(UVPM) <- colnames(UVPM) <- actors
	}
	UVPM
}

# actor (and period) names of the dynamic positions U and V of an asymmetric panel fit
.core_fit_uv_names <- function(U, V, bip, actors, row_actors, col_actors, pd_labs) {
	if (length(dim(U)) == 3) {
		if (bip) {
			dimnames(U) <- list(row_actors, NULL, pd_labs)
			dimnames(V) <- list(col_actors, NULL, pd_labs)
		} else {
			dimnames(U) <- list(actors, NULL, pd_labs)
			dimnames(V) <- list(actors, NULL, pd_labs)
		}
	} else {
		if (bip) {
			rownames(U) <- row_actors
			rownames(V) <- col_actors
		} else {
			rownames(U) <- rownames(V) <- actors
		}
	}
	list(U = U, V = V)
}

# EZ and YPM of a two-mode panel fit as lists of periods, each period on its own row and column actors,
# as a one-mode panel's periods are
.core_fit_period_lists_bip <- function(EZ, YPM, actorByYr, colActorByYr, pd_labs) {
	N_t <- dim(EZ)[3]
	EZ_list <- vector("list", N_t)
	YPM_list <- vector("list", N_t)
	cut_t <- function(A, t) {
		a <- A[, , t]
		rn <- rownames(a); cn <- colnames(a)
		r_t <- if (!is.null(actorByYr) && length(actorByYr) >= t) .lame_sort_names(actorByYr[[t]])
		c_t <- if (!is.null(colActorByYr) && length(colActorByYr) >= t) .lame_sort_names(colActorByYr[[t]])
		if (!is.null(rn) && !is.null(r_t) && all(r_t %in% rn)) a <- a[match(r_t, rn), , drop = FALSE]
		if (!is.null(cn) && !is.null(c_t) && all(c_t %in% cn)) a <- a[, match(c_t, cn), drop = FALSE]
		a
	}
	for (t in 1:N_t) {
		EZ_list[[t]] <- cut_t(EZ, t)
		YPM_list[[t]] <- cut_t(YPM, t)
	}
	names(EZ_list) <- names(YPM_list) <- pd_labs
	list(EZ = EZ_list, YPM = YPM_list)
}

# the statistics x periods x draws GOF array of a panel fit as a named list of periods x draws matrices
.core_fit_gof_list <- function(GOF) {
	n_gof <- dim(GOF)[1]
	gof_names <- dimnames(GOF)[[1]]
	if (is.null(gof_names)) {
		gof_names <- if (n_gof == 5) {
			.core_gof_names_unipartite
		} else {
			c("sd.rowmean", "sd.colmean", "four.cycles")
		}
	}
	GOF_list <- list()
	for (i in 1:n_gof) {
		# periods x draws, kept a matrix when there is one period
		GOF_list[[gof_names[i]]] <- matrix(
			GOF[i, , ],
			nrow = dim(GOF)[2],
			dimnames = dimnames(GOF)[2:3]
		)
	}
	GOF_list
}
