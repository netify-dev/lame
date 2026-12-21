# long-run means of the ar1 coefficient paths of lame(). an ar1 path reverts to its own mean,
#     beta_kt - mu_k = rho (beta_k,t-1 - mu_k) + e_kt,  e_kt ~ N(0, sigma^2 lam_k),
#     beta_k1 - mu_k ~ N(0, sigma^2 lam_k / (1 - rho^2)),  mu_k ~ N(0, v_k),
# with v_k the prior variance the coefficient has when static: in a unipartite fit the marginal of the
# panel prior on its column, free of s2 (.lame_static_panel_var()), in a bipartite one g_k s2 with g_k
# the scale of its g-prior (.lame_beta_mean_scale()). the path is drawn given mu_k as its
# deviation from mu_k, and mu_k given the path from its gaussian conditional. rw1, rw2 and matern32
# paths carry no mean, so fits without an ar1 block never call these helpers

# which dynamic coefficients follow a mean-reverting ar1 path
.lame_beta_ar1_mask <- function(group_id, kind_by_group) {
	unname(kind_by_group[group_id] == "ar1")
}

# prior scale g_k of each long-run mean of a bipartite fit, the scale of the static g-prior of that coefficient: g over
# the mean square of the design column for a default g (one for the intercept), else g as given
.lame_beta_mean_scale <- function(g, dyn_idx, XtX_per_t, n_dyads_per_t, g_default, intercept) {
	out <- .lame_static_g_scale(g, dyn_idx)
	if (!isTRUE(g_default)) return(out)
	n_cells <- max(sum(unlist(n_dyads_per_t)), 1)
	for (j in seq_along(dyn_idx)) {
		k <- dyn_idx[j]
		if (isTRUE(intercept) && k == 1L) next
		ms_k <- sum(vapply(XtX_per_t, function(m) m[k, k], numeric(1))) / n_cells
		if (is.finite(ms_k) && ms_k > 0) out[j] <- out[j] / ms_k
	}
	out
}

.lame_beta_add_mean <- function(dev, mu) {
	dev + rep(mu, each = nrow(dev))
}

# long-run means in the stored coefficient layout: `to_store` maps each design column to its stored
# column (a symmetric fit stores one coefficient for the row and column slices of a nodal covariate)
.lame_beta_mean_store <- function(mu, ar1, dyn_idx, to_store, store_cols) {
	full <- rep(NA_real_, length(to_store))
	full[dyn_idx[ar1]] <- mu[ar1]
	vapply(store_cols, function(j) mean(full[to_store == j], na.rm = TRUE), numeric(1))
}

# long-run mean of every coefficient of a fit for draw i: the stored draw for the ar1 coefficients,
# zero for the others (which follow their path without a mean)
.lame_beta_mean_row <- function(object, i, coef_names) {
	out <- stats::setNames(numeric(length(coef_names)), coef_names)
	M <- object$MU_BETA
	if (is.null(M) || !ncol(M)) return(out)
	out[colnames(M)] <- M[i, ]
	out
}

# first-state prior N(beta0_mean, beta0_var) of rw1 paths (rw1 coefficients, dynamic_ab intercept);
# refused for a fit without an rw1 path; `kinds` the kind of each moving block
.lame_beta0_prior_check <- function(prior, kinds) {
	if (!is.list(prior)) return(invisible(NULL))
	given <- intersect(c("beta0_mean", "beta0_var"), names(prior))
	if (!length(given)) return(invisible(NULL))
	for (nm in given) {
		v <- prior[[nm]]
		if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || (identical(nm, "beta0_var") && v <= 0)) {
			.lame_abort(
				if (identical(nm, "beta0_var")) "{.code prior$beta0_var} must be a positive number." else
					"{.code prior$beta0_mean} must be a finite number.",
				class = "lame_prior_invalid"
			)
		}
	}
	if (any(kinds == "rw1")) return(invisible(NULL))
	why <- if (!length(kinds)) {
		"the model has no moving coefficient"
	} else {
		paste0(
			"the moving coefficients are of kind ", paste(.lame_sort_names(unique(unname(kinds))), collapse = " and "),
			", with no rw1 path (an ar1 path starts from its stationary law about its long-run mean, and the level of an",
			" rw2 or matern32 path has the prior of a static coefficient)"
		)
	}
	.lame_abort(
		c(
			"{.field {given}} of {.arg prior} {?does/do} not apply: {why}.",
			"i" = "They set the prior of the first period of an rw1 path: a coefficient with {.code dynamic_beta_kind = \"rw1\"}, or the intercept path that {.arg dynamic_ab} adds when {.arg dynamic_beta_kind} is {.val ar1} or {.val rw1}.",
			"i" = "Remove {.field {given}} from {.arg prior}."
		),
		class = "lame_prior_unused",
		given = given
	)
}
