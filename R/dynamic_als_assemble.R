# pieces of the fit object of a dynamic fast fit (.lda_as_fit(), and .lde_as_fit() where they agree)

# the actor levels: each additive path's mean over the periods its actor is present, by actor
.lda_actor_levels <- function(a_mat, b_mat, prep) {
	a_bar <- .lda_presence_row_means(a_mat, prep$row_presence)
	b_bar <- .lda_presence_row_means(b_mat, prep$col_presence)
	names(a_bar) <- prep$row_names; names(b_bar) <- prep$col_names
	list(a = a_bar, b = b_bar)
}

# the descriptive dyadic correlation of a directed network's residuals, pooled and by period
# (R/fast_assemble.R); zero and NULL for an undirected or bipartite network
.lda_resid_rho <- function(resid_list, prep, sym) {
	rho <- 0
	rho_path <- NULL
	if (!prep$bip && !sym) {
		rr <- .fast_resid_rho(resid_list, prep$Tt, prep$time_names)
		rho <- rr$rho
		rho_path <- rr$rho_path
	}
	list(rho = rho, rho_path = rho_path)
}

# a factor (or its sd) under the samplers' names: rows by actor, a cube's slices by period
.lda_uv_named <- function(x, actor_names, prep) {
	.fast_uv_dimnames(x, actor_names, if (length(dim(x)) == 3L) prep$time_names)
}

# the fields of a dynamic fast fit that report its coefficients (overall `coef`, paths and moving
# mask) and its additive effects (levels and paths)
.lda_path_fields <- function(coef, coef_path, beta_mask, beta_groups, BETA, a_bar, b_bar, a_mat, b_mat) {
	list(
		mu = coef["intercept"],
		beta = coef[-1L],
		coef_path = coef_path,
		beta_dynamic_per_t = coef_path,
		beta_dynamic_mask = beta_mask,
		beta_dynamic_groups = beta_groups,
		BETA = BETA,
		a = a_bar,
		b = b_bar,
		a_dynamic = a_mat,
		b_dynamic = b_mat
	)
}

# the objective's record: its increases within a working problem (reweight boundaries left out),
# its label, and for the IRLS families the penalized deviance on the data scale, which the fit
# reports and stores (the working objective is comparable only within one working problem;
# accepted deviances are non-increasing and the running minimum ends on the returned state)
.lda_objective_summary <- function(objective_trace, reweight_steps, family, irls_trace) {
	objective_diff <- diff(objective_trace)
	objective_increase_tol <- 1e-10 * (abs(utils::head(objective_trace, -1L)) + 1)
	if (length(reweight_steps)) {
		keep_diff <- setdiff(seq_along(objective_diff), reweight_steps)
		objective_diff <- objective_diff[keep_diff]
		objective_increase_tol <- objective_increase_tol[keep_diff]
	}
	objective_increases <- if (length(objective_diff) > 0L) {
		sum(objective_diff > objective_increase_tol, na.rm = TRUE)
	} else {
		0L
	}
	max_objective_increase <- if (length(objective_diff) > 0L) {
		max(c(0, objective_diff), na.rm = TRUE)
	} else {
		0
	}
	objective_label <- if (identical(family, "normal")) {
		"penalized least-squares objective"
	} else {
		"penalized IRLS working objective"
	}
	# the non-normal working objective is comparable only within one IRLS working
	# problem, so the fit reports and stores the penalized deviance on the data
	# scale; accepted deviances are non-increasing and the running minimum ends on
	# the returned state
	pdev_trace <- if (!identical(family, "normal") && length(irls_trace) > 0L) {
		cummin(as.numeric(irls_trace))
	} else NULL
	reported_objective <- if (!is.null(pdev_trace)) {
		pdev_trace[length(pdev_trace)]
	} else {
		objective_trace[length(objective_trace)]
	}
	reported_label <- if (!is.null(pdev_trace)) {
		"penalized deviance"
	} else {
		objective_label
	}
	descent_history <- if (!is.null(pdev_trace)) pdev_trace else objective_trace
	list(
		objective_increases = objective_increases,
		max_objective_increase = max_objective_increase,
		objective_label = objective_label,
		pdev_trace = pdev_trace,
		reported_objective = reported_objective,
		reported_label = reported_label,
		descent_history = descent_history
	)
}

# the fitted values and residuals of each period (the diagonal of a one-mode network left out) on
# the response (or the working response Zwork), with the sums of squares of the residuals: ve_num
# its sum, ve_den the cells counted, vew_num the sum weighted by obs_weights
.lda_fit_cells <- function(prep, EZ, family, link, Zwork, obs_weights) {
	nr <- prep$nr
	nc <- prep$nc
	Tt <- prep$Tt
	fitted_list <- vector("list", Tt)
	resid_list <- vector("list", Tt)
	Zresid <- if (is.null(Zwork)) prep$Yarr else Zwork
	# vew_num: the weighted (working-scale) numerator
	vs <- list(ve_num = 0, ve_den = 0, vew_num = 0)
	for (t in seq_len(Tt)) {
		fitted_list[[t]] <- .ae_link_inverse(EZ[[t]], family, link)
		pn <- .fast_period_named(EZ[[t]], fitted_list[[t]], !prep$bip && nr == nc, prep)
		EZ[[t]] <- pn$ez
		fitted_list[[t]] <- pn$fv
		ok <- is.finite(Zresid[, , t])
		r <- Zresid[, , t] - EZ[[t]]
		dimnames(r) <- list(prep$row_names, prep$col_names)
		resid_list[[t]] <- r
		vs <- .fast_ve_sums(vs, r, ok, if (!is.null(obs_weights)) obs_weights[, , t])
	}
	names(EZ) <- prep$time_names
	names(fitted_list) <- prep$time_names
	names(resid_list) <- prep$time_names
	c(list(EZ = EZ, fitted_list = fitted_list, resid_list = resid_list), vs)
}

# the additive variances and the dyadic correlation reported by a penalised dynamic fit: the actor
# levels (the paths' means over the periods an actor is present), their variances as in the MCMC
# VC, and the correlation of the residuals of a directed network, pooled and by period
.lda_fit_vc <- function(prep, symmetric, a_mat, b_mat, active, obs_mask, obs_weights, ve_noise, dynamic_ab, rho_ab, resid_list, ve) {
	nr <- prep$nr
	nc <- prep$nc
	Tt <- prep$Tt
	dimnames(a_mat) <- list(prep$row_names, prep$time_names)
	dimnames(b_mat) <- list(prep$col_names, prep$time_names)
	lev <- .lda_actor_levels(a_mat, b_mat, prep)
	a_bar <- lev$a
	b_bar <- lev$b
	# reported va / vb are variances of the actor levels, as in the MCMC VC: under
	# dynamic_ab they come from the cross-period covariance profile of the paths,
	# otherwise from the empirical variance minus the first-order sampling
	# variance. the empirical values are kept as vc_raw and vc_period
	va_period <- if (nr > 1L) mean(.lda_presence_col_vars(a_mat, prep$row_presence), na.rm = TRUE) else NA_real_
	vb_period <- if (symmetric) NA_real_ else
	if (nc > 1L) mean(.lda_presence_col_vars(b_mat, prep$col_presence), na.rm = TRUE) else NA_real_
	# the moments over the actors with an observed cell (R/fast_assemble.R)
	active_row <- as.numeric(active$row)
	active_col <- as.numeric(active$col)
	mom <- .fast_vc_moments(a_bar, b_bar, active_row, active_col, isTRUE(symmetric), prep$bip)
	va_raw <- mom$va_raw
	vb_raw <- mom$vb_raw
	vc_noise <- list(va = NA_real_, vb = NA_real_)
	if (isTRUE(dynamic_ab)) {
		sides <- list(a = .ae_path_lag_profile(a_mat, prep$row_presence))
		if (!symmetric) sides$b <- .ae_path_lag_profile(b_mat, prep$col_presence)
		rho_within <- .ae_path_decay_rho(sides)
		if (!is.finite(rho_within)) rho_within <- rho_ab
		lev_a <- .ae_path_level_var(sides$a, rho_within)
		va <- if (is.finite(lev_a$va)) lev_a$va else va_raw
		vb <- if (symmetric) NA_real_ else {
			lev_b <- .ae_path_level_var(sides$b, rho_within)
			if (is.finite(lev_b$va)) lev_b$va else vb_raw
		}
	} else {
		vc_noise <- .ae_effect_noise_var(
			obs_mask,
			obs_weights,
			ve_noise,
			symmetric,
			active_row,
			active_col
		)
		va <- if (is.finite(va_raw) && is.finite(vc_noise$va)) max(va_raw - vc_noise$va, 0) else va_raw
		vb <- if (is.finite(vb_raw) && is.finite(vc_noise$vb)) max(vb_raw - vc_noise$vb, 0) else vb_raw
	}
	cab <- mom$cab
	rr <- .lda_resid_rho(resid_list, prep, symmetric)
	rho <- rr$rho
	rho_path <- rr$rho_path
	VC <- c(va = va, cab = cab, vb = vb, rho = rho, ve = ve)
	list(
		a_mat = a_mat,
		b_mat = b_mat,
		a_bar = a_bar,
		b_bar = b_bar,
		va_raw = va_raw,
		vb_raw = vb_raw,
		va_period = va_period,
		vb_period = vb_period,
		vc_noise = vc_noise,
		rho_path = rho_path,
		VC = VC
	)
}
