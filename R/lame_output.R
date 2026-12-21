# the fit object from the stores: posterior means of the positions, effects and predictions,
# posterior sds of moving positions, and the per-period dyadic correlations
.lame_fit_object <- function(
	.dyn_uv_has_rank, n_stored_draws, U_SUM, V_SUM, UVPS, U_SUM_SQ, V_SUM_SQ, U, V, dynamic_ab,
	APS_dyn, BPS_dyn, a_mat, b_mat, VC, APS, BPS, dynamic_rho, RHO, VE, Y, YPS, BETA, GOF, Xlist,
	actorByYr, colActorByYr, bip, start_vals, symmetric, tryErrorChecks, model.name, dynamic_uv,
	RHO_AB, RHO_UV, family, nA, nB, N, G, L_SUM, L_N, beta_dyn, beta_dyn_fit, rho_beta_by_group,
	sigma_beta_by_group, RHO_BETA, SIGMA_BETA, period_exposure, present
) {
	# output
	if (.dyn_uv_has_rank) {
		# 3d arrays for dynamic UV
		n_draws_uv <- n_stored_draws
		U_final <- U_SUM / n_draws_uv
		V_final <- V_SUM / n_draws_uv
		UVPS_final <- UVPS / n_draws_uv
		# posterior sd of latent positions from the running sum of squares
		U_var <- U_SUM_SQ / n_draws_uv - U_final^2
		U_var[U_var < 0] <- 0
		U_SD <- sqrt(U_var)
		V_var <- V_SUM_SQ / n_draws_uv - V_final^2
		V_var[V_var < 0] <- 0
		V_SD <- sqrt(V_var)
	} else {
		# the sampler's state gives the ranks; the reported positions are the factors of UVPM
		U_final <- U
		V_final <- V
		UVPS_final <- UVPS / n_stored_draws
	}

	# dynamic additive effects output
	if (dynamic_ab && present[["APS_dyn"]]) {
		APS_final <- APS_dyn / n_stored_draws
		BPS_final <- BPS_dyn / n_stored_draws
	} else if (dynamic_ab) {
		# no draw was stored: the accumulators were never created
		APS_final <- matrix(0, nrow(a_mat), ncol(a_mat))
		BPS_final <- matrix(0, nrow(b_mat), ncol(b_mat))
	} else {
		# raw sums; get_fit_object divides by nrow(VC)
		APS_final <- APS
		BPS_final <- BPS
	}
	if (isTRUE(dynamic_rho)) {
		rho_now <- .lame_rho_mask_empty(RHO, VE, VC, .lame_rho_empty_periods(Y))
		RHO <- rho_now$RHO
		VE <- rho_now$VE
		VC <- rho_now$VC
	}

	fit <- get_fit_object(
		APS = APS_final,
		BPS = BPS_final,
		UVPS = UVPS_final,
		YPS = YPS,
		BETA = BETA,
		VC = VC,
		GOF = GOF,
		Xlist = Xlist,
		actorByYr = actorByYr,
		colActorByYr = if (bip) colActorByYr else NULL,
		start_vals = start_vals,
		symmetric = symmetric,
		tryErrorChecks = tryErrorChecks,
		model.name = model.name,
		U = U_final,
		V = V_final,
		dynamic_uv = dynamic_uv,
		dynamic_ab = dynamic_ab,
		bip = bip,
		rho_ab = RHO_AB,
		rho_uv = RHO_UV,
		family = family,
		nA = if (bip) nA else NULL,
		nB = if (bip) nB else NULL,
		n_time = N,
		Y_obs = Y,
		G = if (bip) G else NULL,
		L_dyn = if (present[["L_SUM"]] && !is.null(L_SUM)) L_SUM / max(L_N, 1L) else NULL,
		dynamic_beta = beta_dyn$any,
		beta_dynamic_mask = beta_dyn_fit$mask,
		beta_dynamic_groups = beta_dyn_fit$groups,
		rho_beta = rho_beta_by_group,
		sigma_beta = sigma_beta_by_group,
		RHO_BETA = RHO_BETA,
		SIGMA_BETA = SIGMA_BETA,
		dynamic_rho = dynamic_rho,
		RHO = RHO,
		VE = VE,
		period_exposure = period_exposure
	)
	c(
		list(
			VC = VC, fit = fit
		),
		.lame_step_set(environment(), c(
			"U_SD", "V_SD", "RHO", "VE"
		))
	)
}

# the fit's draw-level fields: additive draws, forecast states, the pointwise log-likelihood, the
# posterior sds of moving effects and positions, the records of the dynamic terms, and the latent draws
.lame_fit_draws <- function(
	dynamic_ab, fit, dynamic_intercept_from_ab, beta_dyn, UV_MEAN, YPS, MU_BETA, A_SAMPLES,
	ab_draw_index, no_draws_stored, n_stored_draws, B_SAMPLES, A_LEVEL_SAMPLES, B_LEVEL_SAMPLES,
	FC_STATE, LOG_LIK, obs_idx, mode, LOG_LIK_CONNS, LOG_LIK_META, symmetric, a_dyn_m2, ab_dyn_n,
	b_dyn_m2, dynamic_beta_pool, log_lik_method, dynamic_uv, dynamic_uv_kind, dynamic_beta_kind,
	beta_kind_by_group, .dyn_uv_has_rank, SIGMA_AB, A_LEV_SUM, B_LEV_SUM, SIGMA_UV, U_SD, V_SD,
	U_DRAWS, V_DRAWS, pd_labs, U_SAMPLES, V_SAMPLES, G_SAMPLES, present
) {
	# record whether the dynamic_ab rule made the intercept dynamic
	fit$dynamic_intercept_from_ab <- isTRUE(dynamic_intercept_from_ab) && isTRUE(beta_dyn$any)
	# the average of the position term each draw's intercept carries
	if (!is.null(UV_MEAN)) {
		dimnames(UV_MEAN) <- list(NULL, dimnames(YPS)[[3L]])
		fit$UV_MEAN <- UV_MEAN
	}
	# long-run means of the ar1 coefficient paths: draws; the hyperparameter fields are their means
	if (!is.null(MU_BETA)) fit$MU_BETA <- MU_BETA
	fit <- .lame_hyper_draw_means(fit)
	if (!is.null(A_SAMPLES)) {
		actual_ab <- ab_draw_index <= if (no_draws_stored) 0L else n_stored_draws
		ab_names <- if (any(actual_ab)) paste0("draw", ab_draw_index[actual_ab]) else character(0)
		if (dynamic_ab) {
			fit$a_draws <- A_SAMPLES[, , actual_ab, drop = FALSE]
			fit$b_draws <- B_SAMPLES[, , actual_ab, drop = FALSE]
			dimnames(fit$a_draws) <- c(dimnames(fit$a_dynamic), list(ab_names))
			b_names <- dimnames(fit[["b_dynamic"]] %||% fit[["a_dynamic"]])
			dimnames(fit$b_draws) <- c(b_names, list(ab_names))
			fit$a_level_samples <- A_LEVEL_SAMPLES[, actual_ab, drop = FALSE]
			fit$b_level_samples <- B_LEVEL_SAMPLES[, actual_ab, drop = FALSE]
			dimnames(fit$a_level_samples) <- list(rownames(fit$a_dynamic), ab_names)
			dimnames(fit$b_level_samples) <- list(b_names[[1L]], ab_names)
		} else {
			fit$a_samples <- A_SAMPLES[, actual_ab, drop = FALSE]
			fit$b_samples <- B_SAMPLES[, actual_ab, drop = FALSE]
			dimnames(fit$a_samples) <- list(names(fit$APM), ab_names)
			dimnames(fit$b_samples) <- list(names(fit[["BPM"]] %||% fit[["APM"]]), ab_names)
		}
		fit$ab_draw_index <- ab_draw_index[actual_ab]
	}
	fit$forecast_state <- .lame_forecast_trim(
		FC_STATE,
		if (no_draws_stored) 0L else n_stored_draws
	)
	# attach the log-likelihood matrix so loo.lame() can find it
	if (!is.null(LOG_LIK)) {
		fit$log_lik <- LOG_LIK
		fit$log_lik_index <- obs_idx
	}
	# chunked mode: close all connections and attach metadata
	if (!is.null(LOG_LIK_CONNS)) {
		for (cc in LOG_LIK_CONNS) close(cc)
		# after an early exit the files hold the draws that were stored
		LOG_LIK_META$n_stored <- if (no_draws_stored) 0L else n_stored_draws
		# what the files hold now, so that the fit never reads as its own the values a later run writes
		# to the same directory (.lame_read_log_lik_chunks)
		LOG_LIK_META$md5 <- .lame_log_lik_md5(LOG_LIK_META$files)
		fit$log_lik_index <- obs_idx
		fit$log_lik_chunks <- LOG_LIK_META
	}
	# per-period posterior sd of the dynamic additive effects from the streaming second moment;
	# symmetric fits carry only a_dynamic_sd
	if (dynamic_ab && present[["a_dyn_m2"]] && ab_dyn_n > 1L) {
		.ab_denom <- ab_dyn_n - 1L
		if (!is.null(fit$a_dynamic)) fit$a_dynamic_sd <- .core_named_like(sqrt(a_dyn_m2 / .ab_denom), fit$a_dynamic)
		if (!is.null(fit$b_dynamic)) fit$b_dynamic_sd <- .core_named_like(sqrt(b_dyn_m2 / .ab_denom), fit$b_dynamic)
	}
	# record dynamic argument values on the fit for downstream tools
	fit$dynamic_beta_pool <- dynamic_beta_pool
	fit$log_lik_method <- log_lik_method
	fit$dynamic <- list(
		uv = isTRUE(dynamic_uv),
		uv_kind = if (isTRUE(dynamic_uv)) dynamic_uv_kind else NULL,
		ab = isTRUE(dynamic_ab),
		beta = isTRUE(beta_dyn$any),
		beta_kind = if (isTRUE(beta_dyn$any)) dynamic_beta_kind else NULL,
		beta_kind_by_block = if (isTRUE(beta_dyn$any)) beta_kind_by_group else NULL,
		snap_model_estimated = isTRUE(dynamic_uv) && identical(dynamic_uv_kind, "snap") &&
			isTRUE(.dyn_uv_has_rank),
		t_model_estimated = isTRUE(dynamic_uv) && identical(dynamic_uv_kind, "t") &&
			isTRUE(.dyn_uv_has_rank),
		mode = mode
	)
	# innovation-sd chains of the dynamic blocks (fit$sigma_ab, fit$sigma_uv), which get_fit_object() does not take
	if (dynamic_ab && !is.null(SIGMA_AB)) fit$sigma_ab <- SIGMA_AB
	# posterior means of the actor levels; forecasts and simulations put the AR(1) on the deviations around them
	if (dynamic_ab && present[["A_LEV_SUM"]]) {
		fit$a_level <- as.numeric(A_LEV_SUM / n_stored_draws)
		fit$b_level <- as.numeric(B_LEV_SUM / n_stored_draws)
		nm_a <- if (is.matrix(fit$a_dynamic)) rownames(fit$a_dynamic) else names(fit$APM)
		nm_b <- if (is.matrix(fit$b_dynamic)) rownames(fit$b_dynamic) else names(fit$BPM)
		if (!is.null(nm_a) && length(nm_a) == length(fit$a_level)) names(fit$a_level) <- nm_a
		if (!is.null(nm_b) && length(nm_b) == length(fit$b_level)) names(fit$b_level) <- nm_b
	}
	if (dynamic_uv && !is.null(SIGMA_UV)) fit$sigma_uv <- SIGMA_UV
	# posterior sd of the dynamic latent positions (same dims as fit$U)
	if (.dyn_uv_has_rank) {
		dimnames(U_SD) <- dimnames(fit$U)
		fit$U_sd <- U_SD
	}
	# same for the receiver positions, so latent_positions() reports an sd for the V rows too
	if (.dyn_uv_has_rank &&
			!is.null(fit[["V"]]) && identical(dim(V_SD), dim(fit[["V"]]))) {
		dimnames(V_SD) <- dimnames(fit[["V"]])
		fit$V_sd <- V_SD
	}
	# optional draw-level latent trajectories: [actor, dim, period, draw] arrays matching fit$U / fit$V
	if (!is.null(U_DRAWS) && !is.null(V_DRAWS)) {
		.uv_draw_dimnames <- function(mean_cube, draws) {
			dn <- if (!is.null(mean_cube) &&
					identical(dim(mean_cube), dim(draws)[1:3]) &&
					!is.null(dimnames(mean_cube))) {
				dimnames(mean_cube)
			} else {
				list(NULL, NULL, NULL)
			}
			# generic labels where the mean cube carries none
			if (is.null(dn[[2L]])) dn[[2L]] <- paste0("dim", seq_len(dim(draws)[2L]))
			if (is.null(dn[[3L]])) {
				dn[[3L]] <- pd_labs %||% paste0("t", seq_len(dim(draws)[3L]))
			}
			c(dn, list(sprintf("draw%d", seq_len(dim(draws)[4L]))))
		}
		dimnames(U_DRAWS) <- .uv_draw_dimnames(fit$U, U_DRAWS)
		# symmetric signed receiver draws share the sender actor grid
		v_names_src <- if (symmetric) fit[["U"]] else fit[["V"]]
		dimnames(V_DRAWS) <- .uv_draw_dimnames(v_names_src, V_DRAWS)
		fit$U_draws <- U_DRAWS
		fit$V_draws <- V_DRAWS
	}
	# static-fit latent-position draws as [actor, dim, draw] arrays under ame()'s names, fit$U_samples / fit$V_samples
	if (!is.null(U_SAMPLES)) {
		# fit$U is a cube of identical slices on bipartite static fits, so match on the first two margins only
		.uv_sample_dimnames <- function(mean_arr, draws) {
			dn <- list(NULL, NULL)
			if (!is.null(mean_arr) && length(dim(mean_arr)) >= 2L &&
					identical(dim(mean_arr)[1:2], dim(draws)[1:2]) &&
					!is.null(dimnames(mean_arr))) {
				dn <- dimnames(mean_arr)[1:2]
			}
			if (is.null(dn[[2L]])) dn[[2L]] <- paste0("dim", seq_len(dim(draws)[2L]))
			c(dn, list(sprintf("draw%d", seq_len(dim(draws)[3L]))))
		}
		dimnames(U_SAMPLES) <- .uv_sample_dimnames(fit[["U"]], U_SAMPLES)
		fit$U_samples <- U_SAMPLES
		if (!is.null(V_SAMPLES)) {
			# symmetric fits have no V ($V would partial-match $VC): use exact indexing and fall back to U
			v_exact <- fit[["V"]]
			v_names_src <- if (!is.null(v_exact) && length(dim(v_exact)) >= 2L &&
					identical(dim(v_exact)[1:2], dim(V_SAMPLES)[1:2]) &&
					!is.null(dimnames(v_exact))) v_exact else fit[["U"]]
			dimnames(V_SAMPLES) <- .uv_sample_dimnames(v_names_src, V_SAMPLES)
			fit$V_samples <- V_SAMPLES
		}
	}
	# bipartite interaction-matrix draws (as fit$G_samples in ame())
	if (!is.null(G_SAMPLES)) {
		dimnames(G_SAMPLES) <- list(
			NULL,
			NULL,
			sprintf("draw%d", seq_len(dim(G_SAMPLES)[3L]))
		)
		fit$G_samples <- G_SAMPLES
	}
	fit
}

# the summary of the snap indicators of each actor and period: the draws counted, their mean (the snap
# probability) and their variance
.lame_snap_summary <- function(prob, count_mat) {
	n_mat <- count_mat
	dimnames(n_mat) <- dimnames(prob)
	n_mat[!is.finite(prob)] <- 0
	var_mat <- matrix(NA_real_, nrow(prob), ncol(prob), dimnames = dimnames(prob))
	ok <- is.finite(prob) & n_mat > 1L
	var_mat[ok] <- prob[ok] * (1 - prob[ok]) * n_mat[ok] / (n_mat[ok] - 1L)
	list(n = n_mat, mean = prob, variance = var_mat)
}

# snap outputs: posterior snap probabilities, optional indicator draws and the snap-rate chain
.lame_fit_snap <- function(
	fit, PI_SNAP, DELTA_SUM, DELTA_COUNT, symmetric, DELTA_SUM_V, DELTA_COUNT_V, SNAP_DRAWS_MODE,
	SNAP_DRAWS, SNAP_DRAWS_V
) {
	# snap outputs: posterior snap probabilities, optional indicator draws and the snap-rate chain
	if (isTRUE(fit$dynamic$snap_model_estimated)) {
		fit$pi_snap <- PI_SNAP
		if (!is.null(DELTA_SUM)) {
			.snap_prob_from_counts <- function(sum_mat, count_mat) {
				out <- sum_mat / count_mat
				out[!is.finite(out) | count_mat <= 0L] <- NA_real_
				out
			}
			fit$snap_prob <- .snap_prob_from_counts(DELTA_SUM, DELTA_COUNT)
			if (!is.null(fit$U) && length(dim(fit$U)) == 3) {
				dimnames(fit$snap_prob) <- list(dimnames(fit$U)[[1]], dimnames(fit$U)[[3]])
				names(dimnames(fit$snap_prob)) <- c("actor", "time")
				dimnames(DELTA_COUNT) <- dimnames(fit$snap_prob)
			}
			if (!symmetric) {
				fit$snap_prob_v <- .snap_prob_from_counts(DELTA_SUM_V, DELTA_COUNT_V)
				if (!is.null(fit[["V"]]) && length(dim(fit[["V"]])) == 3) {
					dimnames(fit$snap_prob_v) <- list(dimnames(fit[["V"]])[[1]], dimnames(fit[["V"]])[[3]])
					names(dimnames(fit$snap_prob_v)) <- c("actor", "time")
					dimnames(DELTA_COUNT_V) <- dimnames(fit$snap_prob_v)
				}
			}
			if (SNAP_DRAWS_MODE %in% c("summary", "draws")) {
				fit$snap_draws_summary <- .lame_snap_summary(fit$snap_prob, DELTA_COUNT)
				if (!symmetric && !is.null(fit$snap_prob_v)) {
					fit$snap_draws_summary_v <- .lame_snap_summary(fit$snap_prob_v, DELTA_COUNT_V)
				}
			}
			if (!is.null(SNAP_DRAWS)) {
				fit$snap_draws <- .core_snap_draw_names(SNAP_DRAWS, fit$snap_prob)
				if (!symmetric && !is.null(SNAP_DRAWS_V) && !is.null(fit$snap_prob_v)) {
					fit$snap_draws_v <- .core_snap_draw_names(SNAP_DRAWS_V, fit$snap_prob_v)
				}
				fit$snap_draws_meta <- list(
					mode = SNAP_DRAWS_MODE,
					storage = "in_memory_array",
					dim_order = c("draw", "actor", "time"),
					n_draws = dim(SNAP_DRAWS)[1L],
					first_period = "ineligible_na",
					transition_eligibility = "actor must be present in both adjacent periods"
				)
			}
		}
	}
	fit
}

# explicit ordinal cutpoints and the actor-specific slopes (draws or streaming summary) on the fit
.lame_fit_per_actor <- function(
	fit, ordinal_cutpoints, use_explicit_cutpoints, symmetric, dcor, ord_lvls, ALPHA,
	per_actor_active, dynamic_beta_per_actor, prior, theta_actor, per_actor_design_idx,
	per_actor_covariate_idx, per_actor_identifiability, RHO_ACTOR, SIGMA_ACTOR, keep_per_actor,
	THETA_ACTOR, theta_actor_mean, theta_actor_m2, theta_actor_n_obs, Y, present
) {
	# explicit ordinal cutpoint posterior on alpha, alpha_1 = 0 not stored; `ordinal_levels` maps
	# categories 1..K back to the observed levels
	fit$ordinal_cutpoints <- ordinal_cutpoints
	if (use_explicit_cutpoints) fit <- .core_explicit_cutpoint_fields(fit, symmetric, dcor, ord_lvls, ALPHA)
	# per-actor slopes (draws or streaming summary)
	if (isTRUE(per_actor_active)) {
		fit$dynamic_beta_per_actor <- dynamic_beta_per_actor
		fit$per_actor_model_version <- 2L
		fit$per_actor_prior <- list(
			rho = list(
				distribution = "scaled_beta",
				shape1 = prior$rho_actor_shape1,
				shape2 = prior$rho_actor_shape2,
				lower = -.99,
				upper = .99
			),
			innovation_variance = list(
				distribution = "inverse_gamma",
				shape = prior$sigma_actor_shape,
				scale = prior$sigma_actor_scale
			),
			initial_state = "stationary",
			centered_dimensions = nrow(theta_actor) - 1L
		)
		fit$per_actor_design_idx <- per_actor_design_idx
		fit$per_actor_covariate_idx <- per_actor_covariate_idx
		fit$per_actor_identifiability <- per_actor_identifiability
		fit$RHO_ACTOR <- RHO_ACTOR
		fit$SIGMA_ACTOR <- SIGMA_ACTOR
		if (keep_per_actor %in% c("draws", "auto") &&
				present[["THETA_ACTOR"]]) {
			fit$THETA_ACTOR <- THETA_ACTOR
			# posterior-mean summary
			fit$theta_actor_mean <- apply(THETA_ACTOR, c(2, 3), mean)
			fit$theta_actor_sd <- apply(THETA_ACTOR, c(2, 3), stats::sd)
		} else if (keep_per_actor == "summary") {
			fit$theta_actor_mean <- theta_actor_mean
			fit$theta_actor_sd <- sqrt(
				theta_actor_m2 /
					max(1L, theta_actor_n_obs - 1L)
			)
		}
		# actor / period labels for the per-actor summaries
		.pa_margin <- if (identical(dynamic_beta_per_actor, "col")) 2L else 1L
		.pa_names <- dimnames(Y)[[.pa_margin]]
		if (is.null(.pa_names)) .pa_names <- tryCatch({
			if (.pa_margin == 2L) colnames(fit$YPM[[1]]) else rownames(fit$YPM[[1]])
		}, error = .lame_halt_through(function(e) NULL))
		.pa_periods <- tryCatch(names(fit$YPM), error = .lame_halt_through(function(e) NULL))
		if (!is.null(fit$THETA_ACTOR) && length(.pa_names) == dim(fit$THETA_ACTOR)[2L])
			dimnames(fit$THETA_ACTOR) <- list(NULL, .pa_names, .pa_periods)
		for (.fld in c("theta_actor_mean", "theta_actor_sd")) {
			.m <- fit[[.fld]]
			if (is.matrix(.m) && !is.null(.pa_names) &&
					length(.pa_names) == nrow(.m)) {
				dimnames(.m) <- list(
					.pa_names,
					if (!is.null(.pa_periods) && length(.pa_periods) == ncol(.m))
						.pa_periods else NULL
				)
				fit[[.fld]] <- .m
			}
		}
	}
	fit
}

# the run's records on the fit (time index, exposures, budget, variance caps, event rates, moves),
# the posterior-mean EZ, the latent positions and the posterior sds of static effects
.lame_fit_records <- function(
	time_index, fit, period_exposure, max_seconds, .lame_terminated_early, var_cap_hits,
	var_cap_draws, .per_actor_period, .per_actor_total, prior, .ab_prior_supplied, dynamic_uv,
	als_start_used, osm_on, osm_stats, uv_split_on, uv_split_sym_on, uv_split_dyn_on,
	uv_split_symdyn_on, uv_split_stats, bso_on, bso_stats, dynamic_ab, beta_dyn, checkpoint_path,
	per_actor_active, no_draws_stored, N, per_actor_offset_sum, n_stored_draws, Y, APS2, BPS2,
	present
) {
	if (!is.null(time_index)) fit$time_index <- time_index
	if (!is.null(period_exposure)) fit$period_exposure <- period_exposure
	if (is.finite(max_seconds)) fit$max_seconds <- max_seconds
	fit$terminated_early <- isTRUE(.lame_terminated_early)
	fit$var_cap_hits <- var_cap_hits
	fit$var_cap_draws <- var_cap_draws
	# events per actor-period and per actor, the rates the reporting methods read (.lame_ab_sparse)
	if (is.finite(.per_actor_period)) fit$events_per_actor_period <- .per_actor_period
	if (is.finite(.per_actor_total)) fit$events_per_actor <- .per_actor_total
	# whether the effects prior was supplied (.lame_ab_var_unident_reason)
	fit$prior_supplied <- .ab_prior_supplied
	# whether the dynamic positions started from a dynamic ALS fit
	if (isTRUE(dynamic_uv)) fit$als_start <- als_start_used
	# ordinal scale move: visits and the visits at which the scale of the whole state moved
	if (osm_on && osm_stats[["visits"]] > 0) fit$ordinal_scale_move <- osm_stats
	if ((uv_split_on || uv_split_sym_on || uv_split_dyn_on || uv_split_symdyn_on) && uv_split_stats[["visits"]] > 0) fit$uv_split_move <- uv_split_stats
	if (bso_on && bso_stats[["visits"]] > 0) fit$binary_scale_move <- bso_stats
	# the fixed inverse-gamma scale of the deviation innovation variance
	if (isTRUE(dynamic_ab) && !is.null(prior$sigma_ab_scale)) {
		fit$sigma_ab_prior_scale <- as.numeric(prior$sigma_ab_scale)
	}
	# the same, for the dynamic-coefficient innovation variance
	if (isTRUE(beta_dyn$any) && !is.null(prior$sigma_beta_scale)) {
		fit$sigma_beta_prior_scale <- as.numeric(prior$sigma_beta_scale)
	}
	if (!is.null(checkpoint_path)) fit$checkpoint_path <- checkpoint_path
	# scalar typing
	if (!is.null(fit$s2)) fit$s2 <- as.numeric(fit$s2)
	# normalize EZ to a list of matrices
	.as_ez_list <- function(EZ) {
		if (is.null(EZ)) return(NULL)
		if (is.list(EZ)) return(EZ)
		if (length(dim(EZ)) == 3L) {
			Tn <- dim(EZ)[3]
			out <- vector("list", Tn)
			for (t in seq_len(Tn)) out[[t]] <- EZ[, , t]
			return(out)
		}
		list(EZ)
	}
	fit$EZ <- .as_ez_list(fit$EZ)
	if (per_actor_active && !no_draws_stored) {
		for (tt in seq_len(N)) {
			offset <- matrix(
				per_actor_offset_sum[, , tt] / n_stored_draws,
				dim(Y)[1L],
				dim(Y)[2L],
				dimnames = dimnames(Y)[1:2]
			)
			rn <- rownames(fit$EZ[[tt]]); cn <- colnames(fit$EZ[[tt]])
			if (!is.null(rn) && !is.null(rownames(offset))) offset <- offset[rn, , drop = FALSE]
			if (!is.null(cn) && !is.null(colnames(offset))) offset <- offset[, cn, drop = FALSE]
			fit$EZ[[tt]] <- fit$EZ[[tt]] + offset
		}
	}
	# latent positions from the posterior mean products, aligned over time when dynamic
	if (isTRUE(dynamic_uv)) {
		fit <- .lame_dynamic_positions(fit)
		rho_hat <- estimate_rho_from_U(fit$U)
		if (is.finite(rho_hat)) fit$rho_uv_aligned <- as.numeric(rho_hat)
	} else {
		fit <- .lame_static_positions(fit)
	}
	# posterior sd of the static additive effects, for simulate(); dynamic effects carry a_dynamic_sd / b_dynamic_sd
	if (!dynamic_ab && present[["APS2"]] && length(APS2) == length(fit$APM)) {
		fit$APM_sd <- .lame_static_ab_sd(APS2, nrow(fit$VC), fit$APM)
		if (!is.null(fit$BPM) && length(BPS2) == length(fit$BPM)) {
			fit$BPM_sd <- .lame_static_ab_sd(BPS2, nrow(fit$VC), fit$BPM)
		}
	}
	fit
}

# the call, the data snapshot, the resolved priors and kernels, the sampler's health counters and the
# model's structural flags on the fit
.lame_fit_settings <- function(
	fit, mc, .lame_input_print, .lame_call_values, .lame_refit_options, .lame_refit_data,
	dropped_actors, constant_covariates, dropped_covariates, dynamic_beta_kind, beta_dyn,
	beta_kind_by_group, dynamic_beta_kind_requested, dynamic_uv, dynamic_uv_kind,
	dynamic_uv_kind_requested, freeze_call, .lame_freeze_snapshot, g, prior, dynamic_beta_per_actor,
	bip, symmetric, R, .dyn_uv_has_rank, uv_prior_static, s2_prior_scale, tryErrorChecks,
	sampler_health, total_iters, intercept, rvar, cvar, dcor, .rho_no_pairs, LOG_LIK, LOG_LIK_CONNS,
	family, ordinal_cutpoints, dynamic_rho, obs_idx, rho, RA, RB, present
) {
	fit$call <- mc
	fit$data_print <- .lame_input_print
	fit$call_values <- .lame_call_values
	fit$refit_options <- .lame_refit_options
	fit$refit_data <- .lame_refit_data
	fit <- .lame_with_dropped(fit, dropped_actors, constant_covariates)
	# covariates the fit left out, so that newdata in the form of the data is read (decision R21)
	if (present[["dropped_covariates"]]) fit$dropped_covariates <- dropped_covariates
	# record the dynamic_beta_kind used, and the one requested, for summaries and forecasting
	if (isTRUE(beta_dyn$any)) {
		fit$dynamic_beta_kind <- dynamic_beta_kind
		# the kind of each coefficient block (columns of RHO_BETA / SIGMA_BETA)
		fit$dynamic_beta_kind_by_block <- beta_kind_by_group
		if (!identical(dynamic_beta_kind, dynamic_beta_kind_requested)) {
			fit$dynamic_beta_kind_requested <- dynamic_beta_kind_requested
		}
	}
	if (isTRUE(dynamic_uv)) {
		fit$dynamic_uv_kind <- dynamic_uv_kind
		if (!identical(dynamic_uv_kind, dynamic_uv_kind_requested)) {
			fit$dynamic_uv_kind_requested <- dynamic_uv_kind_requested
		}
	}
	# the pre-conversion data snapshot, so update(fit, ...) can refit the original input
	if (isTRUE(freeze_call)) {
		fit$data_snapshot <- .lame_freeze_snapshot
		fit$freeze_call <- TRUE
	}
	# the resolved g and the prior list with sampler defaults filled in, for prior_summary()
	fit$g <- g
	fit$prior <- prior
	# the coefficient kernel this fit used
	fit$coefficient_prior <- if (!is.null(dynamic_beta_per_actor)) {
		list(
			kind = "actor_dynamic", description = "Actor-specific coefficient paths use the fitted initialization and transition priors."
		)
	} else if (isTRUE(beta_dyn$any) && bip) {
		list(
			kind = "dynamic", description = "Dynamic coefficients use the fitted initialization and transition priors; an AR(1) path reverts to its long-run mean and an rw2 or matern32 path starts from its first-period level, each with the N(0, g_j * s2) prior of a static coefficient; static coefficients have independent N(0, g_j * s2) priors."
		)
	} else if (isTRUE(beta_dyn$any)) {
		list(
			kind = "dynamic", description = "Dynamic coefficients use the fitted initialization and transition priors; static coefficients keep the panel design prior of a fit without paths, its marginal with precision from sum_t(X_t'X_t) / (T * g[1]) over the T periods that hold an observed cell, independent of residual s2; the long-run mean of an AR(1) path and the first-period level of an rw2 or matern32 path take the marginal of that prior on their column."
		)
	} else if (bip) {
		list(
			kind = "independent_scaled", description = "Regression coefficients have independent N(0, g_j * s2) priors."
		)
	} else {
		list(
			kind = "panel_design", description = "Regression coefficients have zero-mean Gaussian prior precision sum_t(X_t'X_t) / (T * g[1]) over the T periods that hold an observed cell, independent of residual s2."
		)
	}
	if (!bip && !symmetric && R > 0L && !isTRUE(.dyn_uv_has_rank)) {
		fit$static_uv_prior <- list(
			distribution = "inverse_wishart",
			df = uv_prior_static$df,
			scale = uv_prior_static$df * uv_prior_static$Suv0,
			dimension = 2L * R,
			data_scale = uv_prior_static$scale,
			df_multiplier = uv_prior_static$df_multiplier
		)
	}
	if (!is.null(s2_prior_scale)) fit$s2_prior_scale <- s2_prior_scale
	# raw sampling-failure counts for auditing; `fit$mh_counters` is an alias
	fit$tryErrorChecks <- tryErrorChecks
	fit$sampler_health <- sampler_health
	fit$sampler_health_iterations <- total_iters
	# fraction of sweeps with a rejected conditional or a numerical failure
	fit$refusal_share <- c(
		UV = (tryErrorChecks$UV %||% 0L) / max(total_iters, 1L),
		G = (tryErrorChecks$G %||% 0L) / max(total_iters, 1L)
	)
	fit$mh_counters <- tryErrorChecks
	# structural flags and latent dims so format_ame_call() can render the model formula
	fit$intercept <- isTRUE(intercept)
	fit$rvar <- isTRUE(rvar)
	fit$cvar <- isTRUE(cvar)
	fit$dcor <- isTRUE(dcor)
	if (isTRUE(.rho_no_pairs)) fit$rho_no_pairs <- TRUE
	if (!is.null(LOG_LIK) || !is.null(LOG_LIK_CONNS)) {
		fit$log_lik_contract <- .lame_score_contract(
			family,
			fit$log_lik_method,
			ordinal_cutpoints,
			bip,
			symmetric,
			dcor || isTRUE(dynamic_rho),
			obs_idx,
			if (bip || symmetric) NULL else rho
		)
	}
	fit$R <- if (bip) max(RA, RB) else R
	if (bip) {
		fit$R_row <- RA
		fit$R_col <- RB
	}
	fit <- .lame_drop_rank0_fields(fit)
	fit
}
