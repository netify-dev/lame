# steps that the assemblers of a fast fit (.ae_assemble, .lda_as_fit, .lde_as_fit) share, one copy each

# descriptive dyadic correlation of the residuals of a one-mode directed fit: the (i,j) and (j,i) residual
# pairs pooled across periods (`rho`, 0 when fewer than three pairs or not finite) and by period
# (`rho_path`, named by period, NA where fewer than three pairs)
#' @keywords internal
#' @noRd
.fast_resid_rho <- function(resid_list, Tt, time_names) {
	rho <- 0
	rho_path <- rep(NA_real_, Tt)
	names(rho_path) <- time_names
	e_ij <- numeric(0)
	e_ji <- numeric(0)
	for (t in seq_len(Tt)) {
		rt <- resid_list[[t]]
		ut <- upper.tri(rt)
		e_t <- rt[ut]
		et_t <- t(rt)[ut]
		ok_t <- is.finite(e_t) & is.finite(et_t)
		if (sum(ok_t) > 2L) {
			rho_path[t] <- suppressWarnings(stats::cor(e_t[ok_t], et_t[ok_t]))
			if (!is.finite(rho_path[t])) rho_path[t] <- NA_real_
		}
		e_ij <- c(e_ij, e_t)
		e_ji <- c(e_ji, et_t)
	}
	ok <- is.finite(e_ij) & is.finite(e_ji)
	if (sum(ok) > 2L) {
		rho <- suppressWarnings(stats::cor(e_ij[ok], e_ji[ok]))
		if (!is.finite(rho)) rho <- 0
	}
	list(rho = rho, rho_path = rho_path)
}

# the data fields of a fast fit, in the order every fit stores them: actor, covariate and period names,
# the response and design arrays, the nodal designs (with their period arrays when `arrays`; the static
# route stores none) and the actors' presence
#' @keywords internal
#' @noRd
.fast_fit_data_fields <- function(prep, x_names, arrays = TRUE) {
	c(
		list(
			row_names = prep$row_names,
			col_names = prep$col_names,
			x_names = x_names,
			time_names = prep$time_names,
			Y = prep$Yarr,
			X = prep$X,
			W_row = prep$W_row,
			W_col = prep$W_col
		),
		if (arrays) list(W_row_arr = prep$W_row_arr, W_col_arr = prep$W_col_arr),
		list(
			changing_composition = isTRUE(prep$changing_composition),
			row_listed = prep$row_listed,
			col_listed = prep$col_listed,
			row_presence = prep$row_presence,
			col_presence = prep$col_presence,
			actor_presence = prep$actor_presence
		)
	)
}

# the curvature of the Student-t path penalty added to the Gaussian path penalty P of one actor's
# positions x (R x Tt): for each transition t and each column of weights `tws` (Tt rows; one column per
# path the actor carries) with a positive finite weight, the rank-one term of the innovation e_t
#' @keywords internal
#' @noRd
.fast_t_path_curvature <- function(P, x, tws, rho, lambda) {
	Rm <- nrow(x); Tt <- ncol(x)
	for (t in 2:Tt) {
		e <- x[, t] - rho * x[, t - 1L]
		g <- numeric(Rm * Tt)
		g[((t - 1L) * Rm + 1L):(t * Rm)] <- e
		g[((t - 2L) * Rm + 1L):((t - 1L) * Rm)] <- -rho * e
		for (w in tws[t, ]) {
			if (!is.finite(w) || w <= 0) next
			phi2 <- -2 * lambda^2 * w^2 / (.lda_t_nu + Rm)
			P <- P + 2 * phi2 * tcrossprod(g)
		}
	}
	P
}

# the effective degrees of freedom of one actor's path, tr((Kd + P + level I)^-1 Kd), with the
# pseudo-inverse when the system is singular
#' @keywords internal
#' @noRd
.fast_df_trace <- function(Kd, P, level) {
	H <- Kd + P + diag(level, nrow(Kd))
	S <- tryCatch(solve(H, Kd), error = .lame_halt_through(function(e) .lda_safe_pinv(H) %*% Kd))
	sum(diag(S))
}

# the moment variance components of a route that does not estimate them: the empirical variances of the
# reported effects `a`, `b` and their covariance, over the actors with an observed cell (`active_row`,
# `active_col`, 0/1; both sides for the covariance); NA below two actors (three for the covariance), vb
# NA on a symmetric fit, cab NA on a symmetric or two-mode fit
#' @keywords internal
#' @noRd
.fast_vc_moments <- function(a, b, active_row, active_col, symmetric, bip) {
	va_raw <- if (sum(active_row) > 1) stats::var(a[active_row == 1]) else NA_real_
	vb_raw <- if (symmetric) {
		NA_real_
	} else if (sum(active_col) > 1) {
		stats::var(b[active_col == 1])
	} else {
		NA_real_
	}
	cab <- if (symmetric || bip) {
		NA_real_
	} else {
		both <- active_row == 1 & active_col == 1
		if (sum(both) > 2) stats::cov(a[both], b[both]) else NA_real_
	}
	list(va_raw = va_raw, vb_raw = vb_raw, cab = cab)
}

# the working dispersion of an IRLS fit (binary and count families; NULL otherwise): the weighted mean
# square of the working residuals over the observed cells, sum(w r^2) / n, about 1 under a correct
# specification; `w` NULL is unit weights. `resid` is a list of period matrices or an array
#' @keywords internal
#' @noRd
.fast_ve_working <- function(resid, w, family) {
	if (!family %in% c("binary", "poisson")) return(NULL)
	r <- if (is.list(resid)) array(unlist(resid), c(dim(resid[[1L]]), length(resid))) else resid
	ok <- is.finite(r)
	if (!is.null(w)) ok <- ok & is.finite(w)
	if (!any(ok)) return(NA_real_)
	sum((if (is.null(w)) r[ok]^2 else w[ok] * r[ok]^2)) / sum(ok)
}

# the residuals of a fast fit as residuals() of a sampler fit gives them: the data minus the fitted values,
# per period, named by period, with the actors' names and an NA diagonal on a one-mode network. the
# working residuals the estimator reads stay in fit$working_residuals
#' @keywords internal
#' @noRd
.fast_response_residuals <- function(Yarr, fitted, bip, row_names, col_names, time_names) {
	out <- lapply(seq_len(dim(Yarr)[3L]), function(t) {
		r <- Yarr[, , t] - fitted[[t]]
		if (!bip) diag(r) <- NA_real_
		dimnames(r) <- list(row_names, col_names)
		r
	})
	names(out) <- time_names
	out
}

# the fields every fast assembler stores the same way, under the samplers' names: the call and the model
# (the ranks of the two modes on a two-mode fit), the effects as APM and BPM, the multiplicative term as UVPM
# (and ULUPM on a symmetric fit), the fitted values as fitted and YPM, the response residuals and the
# working residuals the estimator reads
#' @keywords internal
#' @noRd
.fast_fit_shared_fields <- function(call, family, mode, symmetric, R, R_row, R_col, longitudinal, prep, a, b,
		uvpm, fitted, working) {
	list(
		call = call,
		family = family,
		mode = mode,
		symmetric = symmetric,
		R = R,
		R_row = if (prep$bip) R_row,
		R_col = if (prep$bip) R_col,
		longitudinal = longitudinal,
		APM = a,
		BPM = b,
		UVPM = uvpm,
		ULUPM = if (isTRUE(symmetric)) uvpm,
		fitted = fitted,
		YPM = fitted,
		residuals = .fast_response_residuals(prep$Yarr, fitted, prep$bip, prep$row_names, prep$col_names,
			prep$time_names),
		working_residuals = working
	)
}

# a factor matrix (actors x dimensions) or cube (actors x dimensions x periods) with the names the samplers
# give it: the actors on the rows, the periods on the third margin, no labels on the dimensions
# (get_fit_object(), .uv_static_factors()); NULL stays NULL
#' @keywords internal
#' @noRd
.fast_uv_dimnames <- function(x, actors, time_names = NULL) {
	if (is.null(x)) return(x)
	dimnames(x) <- if (length(dim(x)) == 3L) list(actors, NULL, time_names) else list(actors, NULL)
	x
}

# the latent term of a fit without factors, as the samplers store it: a zero matrix on the actors
#' @keywords internal
#' @noRd
.fast_zero_product <- function(row_names, col_names) {
	matrix(0, length(row_names), length(col_names), dimnames = list(row_names, col_names))
}

# persistence and innovation sd of the moving coefficients of a block-solver fit, one per coefficient block
# (named by block, as the empirical-Bayes route names them): a block's persistence is that of its rows
# (1 for a random-walk intercept among ar1 blocks), its innovation sd that of its rows' increments, each row
# differenced at its own persistence about its long-run mean (over unequal gaps a random-walk row takes the
# gaps); NA where a block has fewer than two finite increments. NULL without moving coefficients
#' @keywords internal
#' @noRd
.fast_beta_blocks <- function(coef_path, beta_dyn, beta_mask, beta_groups, rho_beta, kind, Tt, gaps) {
	if (!isTRUE(beta_dyn$any) || !any(beta_mask) || nrow(coef_path) != length(beta_mask)) {
		return(list(rho = NULL, sigma = NULL))
	}
	rho_all <- if (is.null(beta_dyn$rho_k)) rep(rho_beta, length(beta_mask)) else
		c(beta_dyn$rho_k, rep(rho_beta, length(beta_mask)))[seq_along(beta_mask)]
	blocks <- .lame_sort_names(unique(beta_groups[beta_mask]))
	innov_sd <- function(k) {
		rows <- coef_path[k, , drop = FALSE]
		rho_rows <- rho_all[k]
		mu_rows <- vapply(seq_along(k), function(j) .lda_beta_path_mean(rows[j, ], kind, rho_rows[j]), 0)
		out <- if (is.null(gaps)) .lda_innov_sd(rows - mu_rows, rho_rows, Tt) else {
			innov <- unlist(lapply(seq_along(k), function(j) {
				x <- matrix(rows[j, ] - mu_rows[j], 1L)
				if (rho_rows[j] >= 1 || identical(kind, "rw1")) .lda_gap_innov(x, 1, gaps) else
					x[, -1L] - rho_rows[j] * x[, -Tt]
			}))
			innov <- innov[is.finite(innov)]
			sd_k <- if (length(innov) >= 2L) stats::sd(innov) else NA_real_
			if (is.finite(sd_k) && sd_k > 0) sd_k else NULL
		}
		if (is.null(out)) NA_real_ else out
	}
	list(
		rho = stats::setNames(vapply(blocks, function(g) rho_all[which(beta_mask & beta_groups == g)[1L]], 0), blocks),
		sigma = stats::setNames(vapply(blocks, function(g) innov_sd(which(beta_mask & beta_groups == g)), 0), blocks)
	)
}

# the sums of squares of a period's residuals `r` over its cells `ok` added to `s` (list of ve_num, the
# sum, ve_den, the cells counted, and vew_num, the sum weighted by `wt` over the cells with a finite
# weight; NULL `wt` leaves vew_num as it is)
#' @keywords internal
#' @noRd
.fast_ve_sums <- function(s, r, ok, wt = NULL) {
	s$ve_num <- s$ve_num + sum(r[ok]^2)
	s$ve_den <- s$ve_den + sum(ok)
	if (!is.null(wt)) {
		okw <- ok & is.finite(wt)
		s$vew_num <- s$vew_num + sum(wt[okw] * r[okw]^2)
	}
	s
}

# a period's linear predictor `ez` and fitted values `fv` named by the actors, the self-ties of a one-mode
# network (`one_mode`) undefined. returns list(ez, fv)
#' @keywords internal
#' @noRd
.fast_period_named <- function(ez, fv, one_mode, prep) {
	if (one_mode) {
		diag(ez) <- NA_real_
		diag(fv) <- NA_real_
	}
	dimnames(ez) <- list(prep$row_names, prep$col_names)
	dimnames(fv) <- list(prep$row_names, prep$col_names)
	list(ez = ez, fv = fv)
}

# the dispersion of the weighted working problem, the scale of the additive-block sampling covariance:
# the mean square of the residuals less `df` mean parameters, weighted (the quasi-likelihood dispersion)
# when the fit is `weighted`; `ve` when no cell is observed
#' @keywords internal
#' @noRd
.fast_ve_noise <- function(ve_num, vew_num, ve_den, df, weighted, ve) {
	if (weighted && ve_den > 0) {
		vew_num / max(ve_den - df, 1)
	} else if (ve_den > 0) {
		ve_num / max(ve_den - df, 1)
	} else {
		ve
	}
}

# the dyadic covariates of a symmetric fit, each period's slice symmetrised so that beta' x_ij is symmetric
#' @keywords internal
#' @noRd
.fast_symmetrize_x <- function(prep) {
	for (k in seq_len(prep$p_dyad)) for (t in seq_len(prep$Tt)) {
		prep$X[, , k, t] <- .ae_symmetrize(prep$X[, , k, t])
	}
	prep
}
