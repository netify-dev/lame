# prior scale of the deviation innovation variance: the prior mean of the level variance times (1 - rho^2),
# so a deviation path's stationary variance matches that of the levels. it is fixed before sampling
.lame_sigma_ab_prior_scale <- function(Sab0, eta0, rho, rvar, cvar) {
	v <- c(if (isTRUE(rvar)) Sab0[1, 1], if (isTRUE(cvar)) Sab0[2, 2])
	v <- v[is.finite(v) & v > 0]
	if (!length(v)) return(1)
	# prior mean of the inverse Wishart; it exists only for eta0 > 3
	mult <- if (is.finite(eta0) && eta0 > 3) eta0 / (eta0 - 3) else 1
	# floor relative to the scale of the effects
	max(mult * mean(v) * (1 - min(rho * rho, 0.9801)), 1e-6 * mean(v))
}
# residual variance of the two-way-centred response on the model's latent scale.
# probit and rank families fix that scale at one; poisson reads it on the log scale
.lame_response_resid_var <- function(Y, family) {
	if (!(family %in% c("normal", "poisson"))) return(1)
	A <- if (identical(family, "poisson")) log1p(pmax(as.array(Y), 0)) else as.array(Y)
	d <- dim(A)
	if (is.null(d) || length(d) < 2L) return(1)
	slices <- if (length(d) >= 3L) seq_len(d[3L]) else 1L
	res <- unlist(lapply(slices, function(t) {
		M <- if (length(d) >= 3L) A[, , t] else A
		M <- as.matrix(M)
		r <- rowMeans(M, na.rm = TRUE); r[!is.finite(r)] <- 0
		cc <- colMeans(M, na.rm = TRUE); cc[!is.finite(cc)] <- 0
		g <- mean(M, na.rm = TRUE); if (!is.finite(g)) g <- 0
		M - outer(r, cc, "+") + g
	}), use.names = FALSE)
	v <- stats::var(res, na.rm = TRUE)
	if (!is.finite(v) || v <= 0) 1 else v
}
# prior scale of the dynamic-coefficient innovation variance, on the response scale.
# the default puts the prior mean of the innovation sd at a fifth of a residual sd per period
.lame_sigma_beta_prior_scale <- function(Y, family, shape = 2, frac = 0.2) {
	unit <- .lame_response_resid_var(Y, family)
	mult <- if (is.finite(shape) && shape > 1) shape - 1 else 1
	# floor relative to the residual scale
	max(mult * frac * frac * unit, 1e-8 * unit)
}
# scale of the position a snap reset lands on: prior$snap_kappa when set,
# otherwise the stationary sd of the position paths, sigma_uv / sqrt(1 - rho_uv^2)
.lame_snap_kappa <- function(kappa_fixed, rho_uv, sigma_uv) {
	if (!is.null(kappa_fixed)) return(kappa_fixed)
	sigma_uv / sqrt(1 - min(rho_uv * rho_uv, 0.9801))
}
# best-effort checkpoint write: the run continues when it fails, with one warning per run
.lame_write_checkpoint <- function(ckpt, path, warned) {
	ok <- !inherits(try(saveRDS(ckpt, file = path), silent = TRUE), "try-error")
	if (!ok && !warned) {
		cli::cli_warn(c(
			"The checkpoint could not be written to {.path {path}}; the run continues without it.",
			"i" = "Check that the directory exists and is writable; {.fn lame_resume} needs the file."
		))
	}
	warned || !ok
}
# counter for draws pushed to the bound of a stationary-variance cap, reported by the fit
.lame_cap_env <- new.env(parent = emptyenv())
# the stationary-variance caps are on the latent scale: relative to s2 for the normal family, absolute otherwise
.lame_cap_unit <- function(family, s2) {
	if (!identical(family, "normal")) return(1)
	if (length(s2) > 1L) mean(s2) else s2
}
# compare predictive-draw averages with the observed level for dynamic binary or poisson fits.
# returns TRUE when the level is off (and warns), FALSE when it holds, NA when the check does not apply.
# poisson with the latent variance ve: a level within 4 sd of the replicated mean count holds
.lame_predictive_level_check <- function(family, dynamic, YPS, Y, n_stored, ve = NA_real_) {
	# fewer than 100 stored draws do not pin down the mean of the replicated counts
	if (!family %in% c("binary", "poisson") || !isTRUE(dynamic) || is.null(YPS) ||
			!is.numeric(n_stored) || length(n_stored) != 1L || !is.finite(n_stored) || n_stored < 100) {
		return(NA)
	}
	obs_cells <- is.finite(Y)
	if (!any(obs_cells) || !identical(dim(YPS), dim(Y))) return(NA)
	obs_level <- mean(Y[obs_cells])
	pred_level <- mean(YPS[obs_cells]) / n_stored
	if (!is.finite(obs_level) || obs_level <= 0 || !is.finite(pred_level)) return(NA)
	level_ratio <- pred_level / obs_level
	off <- level_ratio > 1.5 || level_ratio < 1 / 1.5
	if (off && identical(family, "poisson") && length(ve) == 1L && is.finite(ve) && ve >= 0) {
		# poisson-lognormal cells: variance mu + mu^2 (exp(ve) - 1) about the predictive mean mu
		mu <- YPS[obs_cells] / n_stored
		sd_level <- sqrt(sum(mu + mu * mu * expm1(ve))) / sum(obs_cells)
		off <- abs(pred_level - obs_level) > 4 * sd_level
	}
	if (off) {
		level_word <- if (identical(family, "poisson")) "mean count" else "tie rate"
		cli::cli_abort(
			c(
				"The stored predictive draws have {level_word} {round(pred_level, 3)} against an observed {round(obs_level, 3)}.",
				"i" = "The chain has not found the level of the panel, and no fit is returned."
			),
			class = "lame_predictive_level"
		)
	}
	off
}
# centre one period's latent positions and return the additive parts the centring removes from the product,
# so the linear predictor is unchanged. returns NULL when the positions are already centred
.lame_center_uv_period <- function(Ut, Vt, Gt) {
	ubar <- colMeans(Ut, na.rm = TRUE); vbar <- colMeans(Vt, na.rm = TRUE)
	ubar[!is.finite(ubar)] <- 0; vbar[!is.finite(vbar)] <- 0
	if (all(abs(ubar) < 1e-10) && all(abs(vbar) < 1e-10)) return(NULL)
	Uc <- sweep(Ut, 2L, ubar); Vc <- sweep(Vt, 2L, vbar)
	# a_row and b_col go to the additive effects, const (the grand mean of the product) to the intercept;
	# a_add carries the row part and the constant for callers with no intercept
	a_row <- as.numeric(Uc %*% Gt %*% vbar)
	b_col <- as.numeric(Vc %*% t(Gt) %*% ubar)
	const <- as.numeric(ubar %*% Gt %*% vbar)
	list(
		U = Uc,
		V = Vc,
		a_add = a_row + const,
		b_add = b_col,
		a_row = a_row,
		b_col = b_col,
		const = const
	)
}
# innovation sd of the symmetric gauge, whose coordinate paths have unit stationary variance
.lame_sym_uv_innov_sd <- function(rho_uv) {
	sqrt(max(1 - rho_uv^2, 1e-6))
}
# data-adaptive scale of the additive-effects prior for the ordinal family, from the
# probit-moment linearisation the binary family uses. returns the pooled scale, a per-side scale and the df multiplier.
.lame_probit_ab_scale <- function(Y) {
	fallback <- list(vscale = 1, vdfmlt = 1, vscale_row = 1, vscale_col = 1)
	slices <- if (is.list(Y)) Y
	else if (length(dim(Y)) == 3L) lapply(seq_len(dim(Y)[3L]), function(t) Y[, , t])
	else list(Y)
	slices <- Filter(function(m) !is.null(m) && length(m) > 0L, slices)
	if (!length(slices)) return(fallback)
	slices <- lapply(slices, function(m) if (is.matrix(m)) m else as.matrix(m))
	first <- slices[[1L]]
	n_a <- nrow(first); n_b <- ncol(first)
	if (is.null(n_a) || is.null(n_b) || n_a < 1L || n_b < 1L) return(fallback)
	yv <- unlist(lapply(slices, as.numeric)); yv <- yv[is.finite(yv)]
	if (length(yv) < 2L) return(fallback)
	lev <- sort(unique(yv))
	if (length(lev) < 2L) return(fallback)
	idx <- match(yv, lev)
	shares <- cumsum(tabulate(idx, length(lev)) / length(idx))[-length(lev)]
	slope <- sum(stats::dnorm(stats::qnorm(shares)))
	mean_idx <- mean(idx)
	score <- function(m) (match(m, lev) - mean_idx) / slope
	if (!is.finite(slope) || slope <= 0) return(fallback)
	num_a <- numeric(n_a); cnt_a <- numeric(n_a)
	num_b <- numeric(n_b); cnt_b <- numeric(n_b)
	for (m in slices) {
		if (nrow(m) != n_a || ncol(m) != n_b) next
		E <- matrix(score(m), n_a, n_b)
		E[!is.finite(m)] <- NA_real_
		if (n_a == n_b) diag(E) <- NA_real_
		ok <- is.finite(E)
		E[!ok] <- 0
		num_a <- num_a + rowSums(E); cnt_a <- cnt_a + rowSums(ok)
		num_b <- num_b + colSums(E); cnt_b <- cnt_b + colSums(ok)
	}
	a_tmp <- ifelse(cnt_a > 0, num_a / pmax(cnt_a, 1), 0)
	b_tmp <- ifelse(cnt_b > 0, num_b / pmax(cnt_b, 1), 0)
	vscale <- mean(c(stats::var(a_tmp), stats::var(b_tmp)), na.rm = TRUE)
	if (!is.finite(vscale) || vscale <= 0) vscale <- 1
	list(vscale = vscale, vdfmlt = 1, vscale_row = vscale, vscale_col = vscale)
}
# events per actor-period below which a directed binary panel does not report va and vb,
# and its intercept, without and with a multiplicative term (see ?lame)
.lame_sparse_period_rate <- 1.2
.lame_sparse_period_rate_intercept <- 0.6
.lame_sparse_period_rate_intercept_rank <- 1.6
# the rate is higher with a multiplicative term, whose mean the intercept trades off against
.lame_sparse_intercept_rate <- function(fit) {
	R <- suppressWarnings(as.numeric(fit[["R"]] %||% fit[["rank"]]))
	if (length(R) == 1L && is.finite(R) && R > 0) .lame_sparse_period_rate_intercept_rank else .lame_sparse_period_rate_intercept
}
# whether the user supplied the additive-effects prior (Sab0, eta0 or etaab)
.lame_ab_prior_given <- function(prior) {
	if (!is.list(prior) || !length(prior)) return(FALSE)
	any(!vapply(prior[c("Sab0", "eta0", "etaab")], is.null, logical(1)))
}
# whether a sparse directed binary panel withholds its effect variances or intercept (see ?lame)
.lame_ab_sparse_unreported <- function(fit, variances = TRUE) {
	if (!is.list(fit)) return(FALSE)
	if (!identical(fit[["family"]], "binary") ||
			!identical(fit[["mode"]] %||% "unipartite", "unipartite")) return(FALSE)
	ev <- suppressWarnings(as.numeric(fit[["events_per_actor_period"]]))
	if (length(ev) != 1L || !is.finite(ev)) return(FALSE)
	ev < (if (variances) .lame_sparse_period_rate else .lame_sparse_intercept_rate(fit))
}
# why va and vb are not reported, or NA when they are
.lame_ab_data_reason <- function(fit) {
	if (.lame_ab_sparse_unreported(fit, variances = TRUE)) "sparse" else NA_character_
}
# why the intercept and row-covariate coefficients are not reported, or NA
.lame_ab_coef_reason <- function(fit) {
	if (.lame_ab_sparse_unreported(fit, variances = FALSE)) return("sparse")
	NA_character_
}
# why the additive-effect variances are not reported, or NA: the data's reason, unless the fit
# ran under a supplied effects prior, whose posterior is reported with that prior named
.lame_ab_var_unident_reason <- function(fit) {
	reason <- .lame_ab_data_reason(fit)
	if (!is.na(reason) && isTRUE(fit[["prior_supplied"]])) return(NA_character_)
	reason
}
# variance rows a reason hides: va and vb of a sparse panel
.lame_ab_var_hidden_rows <- function(reason) {
	if (identical(reason, "sparse")) return(c("va", "vb"))
	character(0)
}
# coefficient rows a reason hides: the intercept of a sparse panel
.lame_ab_coef_hidden_rows <- function(reason, coef_names) {
	if (is.na(reason) || !length(coef_names)) return(character(0))
	if (identical(reason, "sparse")) return(coef_names[coef_names == "intercept"])
	character(0)
}
# the effects prior as the reporting methods name it: diag(Sab0) and the degrees of freedom
.lame_ab_prior_text <- function(fit_or_summary) {
	txt <- fit_or_summary[["ab_prior_text"]]
	if (is.character(txt) && length(txt) == 1L) return(txt)
	pr <- fit_or_summary[["prior"]]
	if (!is.list(pr)) return("")
	fmt <- function(v) format(signif(as.numeric(v), 3), trim = TRUE)
	parts <- character(0)
	S0 <- pr[["Sab0"]]
	if (is.matrix(S0)) {
		parts <- c(parts, paste0("Sab0 diag = ", paste(fmt(diag(S0)), collapse = ", ")))
	} else if (is.numeric(S0) && length(S0)) {
		parts <- c(parts, paste0("Sab0 = ", paste(fmt(S0), collapse = ", ")))
	}
	eta0 <- pr[["eta0"]]
	if (is.numeric(eta0) && length(eta0)) parts <- c(parts, paste0("eta0 = ", fmt(eta0[1L])))
	etaab <- pr[["etaab"]]
	if (is.numeric(etaab) && length(etaab) &&
			!(is.numeric(eta0) && length(eta0) && isTRUE(all.equal(etaab[1L], eta0[1L])))) {
		parts <- c(parts, paste0("etaab = ", fmt(etaab[1L])))
	}
	paste(parts, collapse = ", ")
}
# what a fit or its summary does not report, as plain sentences (none when it reports everything)
.lame_ab_statements <- function(x) {
	pick <- function(field, fun) if (is.character(x[[field]]) && length(x[[field]]) == 1L) x[[field]] else fun(x)
	coef_reason <- pick("ab_coef_reason", .lame_ab_coef_reason)
	data_reason <- pick("ab_data_reason", .lame_ab_data_reason)
	out <- character(0)
	ev <- round(suppressWarnings(as.numeric(x[["events_per_actor_period"]]))[1L], 2)
	if (identical(data_reason, "sparse")) {
		thr <- .lame_sparse_period_rate
		if (isTRUE(x[["prior_supplied"]])) {
			out <- c(
				out,
				paste0(
					"va and vb are reported under the supplied prior (",
					.lame_ab_prior_text(x),
					"): the panel carries ",
					ev,
					" events per actor-period, below ",
					thr,
					", so the data alone do not estimate them."
				)
			)
		} else {
			out <- c(
				out,
				paste0(
					"va and vb are not estimated: the panel carries ",
					ev,
					" events per actor-period, below ",
					thr,
					", too few for their intervals to cover the generating variances. ",
					"The draws are in fit$VC; supplying prior$Sab0 or prior$eta0 reports them under that prior."
				)
			)
		}
	}
	if (identical(coef_reason, "sparse")) {
		thr <- .lame_sparse_intercept_rate(x)
		out <- c(
			out,
			paste0(
				"The intercept is not estimated: the panel carries ",
				ev,
				" events per actor-period, below ",
				thr,
				if (thr > .lame_sparse_period_rate_intercept) " for a fit with a multiplicative term" else "",
				", too few for its interval to cover the generating value. The draws are in fit$BETA."
			)
		)
	}
	out
}

.lame_expand_rho <- function(rho, n_time) {
	if (!is.numeric(rho) || !length(rho) || any(!is.finite(rho)) ||
			any(abs(rho) >= 1)) {
		cli::cli_abort("Dyadic correlations must be finite and strictly between -1 and 1.")
	}
	if (length(n_time) != 1L || !is.finite(n_time) || n_time < 1 ||
			n_time != as.integer(n_time) || !length(rho) %in% c(1L, n_time)) {
		cli::cli_abort("Dyadic correlations must have length one or match the number of periods.")
	}
	if (length(rho) == n_time) as.numeric(rho) else rep(as.numeric(rho), n_time)
}
# error variances of a dynamic_rho fit: one per period (a single value is recycled)
.lame_expand_s2 <- function(s2, n_time) {
	if (!is.numeric(s2) || !length(s2) || any(!is.finite(s2)) || any(s2 <= 0)) {
		cli::cli_abort("Error variances must be finite and positive.")
	}
	if (!length(s2) %in% c(1L, n_time)) {
		cli::cli_abort("Error variances must have length one or match the number of periods.")
	}
	if (length(s2) == n_time) as.numeric(s2) else rep(as.numeric(s2), n_time)
}
.lame_rho_scalar <- function(rho) {
	mean(.lame_expand_rho(rho, length(rho)))
}
# periods with no observed cell off the diagonal (Y a list of matrices or an array)
.lame_rho_empty_periods <- function(Y) {
	one_empty <- function(y) {
		if (nrow(y) == ncol(y)) diag(y) <- NA
		!any(is.finite(y))
	}
	if (is.list(Y)) return(vapply(Y, one_empty, logical(1), USE.NAMES = FALSE))
	vapply(seq_len(dim(Y)[3L]), function(t) one_empty(Y[, , t]), logical(1))
}
# a dynamic_rho period with no observed cell has no reciprocity or error variance to report: NA in
# RHO and VE, and the per-draw means of VC over the periods with data
.lame_rho_mask_empty <- function(RHO, VE, VC, empty) {
	if (is.null(RHO) || !any(empty) || all(empty) || length(empty) != ncol(RHO)) {
		return(list(RHO = RHO, VE = VE, VC = VC))
	}
	RHO[, empty] <- NA_real_
	if (is.matrix(VE)) VE[, empty] <- NA_real_
	n <- nrow(RHO)
	if (is.matrix(VC) && nrow(VC) >= n && n > 0L) {
		rows <- seq_len(n)
		if ("rho" %in% colnames(VC)) VC[rows, "rho"] <- rowMeans(RHO[, !empty, drop = FALSE])
		if ("ve" %in% colnames(VC) && is.matrix(VE)) VC[rows, "ve"] <- rowMeans(VE[, !empty, drop = FALSE])
	}
	list(RHO = RHO, VE = VE, VC = VC)
}
.lame_center_ab_state <- function(a, b, beta, intercept = TRUE, symmetric = FALSE) {
	# without an intercept the level of the predictor lives in a and b
	if (!isTRUE(intercept) || isTRUE(symmetric) || length(a) == 0L || length(b) == 0L) {
		return(list(a = a, b = b, beta = beta))
	}
	af <- is.finite(a)
	bf <- is.finite(b)
	if (!any(af) || !any(bf)) {
		return(list(a = a, b = b, beta = beta))
	}
	ma <- mean(a[af])
	mb <- mean(b[bf])
	if (!is.finite(ma)) ma <- 0
	if (!is.finite(mb)) mb <- 0
	a[af] <- a[af] - ma
	b[bf] <- b[bf] - mb
	if (isTRUE(intercept) && length(beta) > 0L && is.finite(beta[1L])) {
		beta[1L] <- beta[1L] + ma + mb
	}
	list(a = a, b = b, beta = beta)
}
.lame_uv_ok <- function(U, V) {
	!is.null(U) && !is.null(V) && all(is.finite(U)) && all(is.finite(V))
}
# per-period normal scores of an ordinal panel, the target of the ALS warm start of its positions
.lame_zscore_panel <- function(Y) {
	one <- function(y) matrix(zscores(y), nrow(y), ncol(y), dimnames = dimnames(y))
	if (is.list(Y)) return(lapply(Y, one))
	out <- Y
	for (t in seq_len(dim(Y)[3L])) out[, , t] <- one(Y[, , t])
	out
}
.lame_shrink_sparse_ab <- function(
	a,
	b,
	row_obs,
	col_obs,
	min_obs = 0,
	symmetric = FALSE
) {
	if (isTRUE(symmetric) || !is.finite(min_obs) || min_obs <= 1) {
		return(list(a = a, b = b))
	}
	if (length(a) == length(row_obs)) {
		wr <- pmin(1, pmax(0, row_obs / min_obs))
		a <- a * wr
	}
	if (length(b) == length(col_obs)) {
		wc <- pmin(1, pmax(0, col_obs / min_obs))
		b <- b * wc
	}
	list(a = a, b = b)
}
#' AME model fitting routine for longitudinal relational data
#'
#' An MCMC routine providing a fit to an additive and multiplicative effects
#' (AME) regression model to longitudinal (time-series) relational data of
#' various types. Supports both unipartite (square) and bipartite (rectangular)
#' network structures. For cross-sectional (single time point) networks,
#' use the \code{ame} function.
#'
#' @details
#' This command provides posterior inference for parameters in AME models of
#' longitudinal relational data, assuming one of six possible data
#' types/models. The model supports both unipartite networks (square adjacency
#' matrices) and bipartite networks (rectangular adjacency matrices with
#' distinct row and column node sets) across multiple time points.
#'
#' \strong{Tempered symmetric binary sampling:}
#'
#' Set \code{sampler = "tempered"} for a common actor grid with
#' \code{family = "binary"}, \code{symmetric = TRUE}, \code{dynamic_ab = TRUE},
#' positive static rank, an intercept and optional symmetric dyadic
#' covariates. At least four actors and two equally spaced periods are required.
#' The observed likelihood contains each unordered dyad once:
#' \deqn{P(Y_{ijt}=1)=\Phi(x_{ijt}^{T}\beta+\mu_t+a_{it}+a_{jt}+u_i^T\Lambda u_j).}
#' As on the other routes the intercept moves under \code{dynamic_ab}, with the kind
#' \code{dynamic_beta_kind} gives it (\code{"rw1"} when that is \code{"ar1"}).
#' The intercept of period \eqn{t} is the intercept coefficient plus \eqn{\mu_t},
#' with \eqn{\mu_1=0}; for \code{"rw1"} \eqn{\mu_t-\mu_{t-1}\sim N(0,\sigma_\beta^2\lambda_0)}; for
#' \code{"rw2"} the second differences have that distribution and the first
#' increment does too; for \code{"matern32"} \eqn{\mu_t} is the change since the
#' first period of a Matern 3/2 process with variance \eqn{\sigma_\beta^2\lambda_0}
#' and length scale \code{prior$matern32_length_scale} (default
#' \eqn{\max(2, T/4)} periods). \eqn{\sigma_\beta^2} is
#' inverse-gamma with shape \code{prior$sigma_beta_shape} and
#' scale \code{prior$sigma_beta_scale} and \eqn{\lambda_0} is the innovation scale of
#' the intercept; \code{BETA} holds the intercept per period.
#' Shared actor effects comprise a zero-sum level and a zero-sum stationary
#' Gaussian AR(1) deviation. Their level variance has an inverse-gamma prior
#' with shape \code{etaab/2} and scale \code{etaab * Sab0[1,1]/2};
#' the innovation variance has shape \code{sigma_ab_shape} and scale
#' \code{sigma_ab_scale}. Persistence has its specified normal prior truncated
#' to \eqn{(-0.99,0.99)}. Coefficients retain the panel-design Gaussian prior.
#'
#' \code{prior$uv_prior = "hierarchical"} retains the static symmetric factor
#' prior: signed weights are independent standard normals, and each raw
#' coordinate column has variance \eqn{v_k\sim IG(1,0.5)}. This is the default
#' for the tempered sampler. The explicitly selected alternative
#' \code{prior$uv_prior = "unit"} fixes every coordinate variance at one;
#' it changes the model's prior, not just its sampling algorithm. Raw factors
#' are centered for reporting, with compensating actor-level and intercept
#' shifts that preserve every joint predictor.
#'
#' The sampler uses bounded Langevin proposals with their complete forward
#' and reverse Gaussian densities, a fixed ladder of 21 likelihood powers,
#' replica exchanges, prior refreshes at power zero, and signed-weight
#' reflections. After each Langevin step every replica redraws its scale
#' parameters given the centred effects (an interweaving step, Yu and Meng 2011):
#' the level variance from its inverse-gamma conditional given the levels,
#' \eqn{(\rho_{ab}, \sigma_{ab})} jointly given the deviation paths (a slice
#' update of the persistence with the innovation variance integrated out, then the
#' innovation variance), and \eqn{\sigma_\beta} given the intercept path; the
#' latent effects and every linear predictor are unchanged by this step. It then
#' updates the intercept of each period on its own, by a random-walk Metropolis
#' step that leaves the other periods' intercepts in place. Under the non-centred
#' coordinates of the Langevin step alone these scales and the first-period
#' intercept move as a slow random walk. The replica at power one, whose states
#' are stored, makes four such transitions per sweep and every other replica one.
#' Step sizes adapt only during burn-in. \code{fit$tempering}
#' records transition counts, step sizes and replica sign traces, one record per
#' chain in a fit of several chains.
#'
#' The tempered sampler runs under the same chain policy as the default sampler
#' (see \emph{Chains and convergence policy} below): two independently seeded chains
#' by default, the drift check and the between-chain R-hat gate on the same monitored
#' set, extensions of every chain and the same chain fields. A chain is extended,
#' and \code{\link{lame_resume}} continues a fit, from its complete replica state
#' (every replica, the step sizes and both random-number streams), so an extended
#' chain is exactly the chain an uninterrupted run would have produced.
#'
#' This route accepts only its documented factor and additive prior settings;
#' \code{Sab0} must be a positive multiple of the two by two identity and
#' \code{ab_var_cap} must be infinite. Nodal covariates, changing actor sets,
#' time-varying coefficients/factors, exposure, and chunked likelihood output
#' are not supported. \code{save_log_lik = TRUE} stores one column per observed
#' unordered dyad-period, also the unit counted by \code{nobs()}.
#' Posterior storage uses the same \code{posterior_opts} interface, and compact
#' joint terminal states are always retained for forecasts. LFO training
#' windows need at least two periods. Tempered checkpoints restore every
#' replica, the frozen model/prior and both random-number streams; only
#' sampling length, output and time-limit settings can change on continuation.
#' Built-in RNGs with serializable state are supported; Box-Muller and
#' user-supplied RNGs are refused with an error.
#'
#' \strong{Dynamic Effects Implementation:}
#'
#' The dynamic_uv and dynamic_ab parameters enable time-varying latent representations
#' through autoregressive processes. These extensions are particularly useful for
#' understanding how network structure evolves over time.
#'
#' \emph{Dynamic Multiplicative Effects (dynamic_uv=TRUE):}
#'
#' The latent factors U and V evolve according to the transition selected by
#' \code{dynamic_uv_kind}. The default \code{"ar1"} model uses Gaussian AR(1)
#' drift:
#' \deqn{U_{i,k,t} = \rho_{uv} U_{i,k,t-1} + \epsilon_{i,k,t}}
#' where \eqn{\epsilon_{i,k,t} \sim N(0, \sigma_{uv}^2)}, i indexes actors, k indexes
#' latent dimensions, and t indexes time. The parameter \eqn{\rho_{uv}} controls
#' temporal persistence (values near 1 indicate slow evolution). This captures
#' time-varying homophily, latent community structure, and transitivity dynamics.
#' The \code{"snap"} transition uses a mixture of AR(1) drift and discontinuous
#' reset transitions, while \code{"t"} uses heavy-tailed Student-t innovations
#' represented by local transition scales: given its scale \eqn{\lambda_{i,t}
#' \sim \mathrm{Gamma}(\nu/2, \nu/2)} (\eqn{\nu} = \code{prior$t_nu}), the
#' innovation of actor i at period t is \eqn{N(0, \sigma_{uv}^2 / \lambda_{i,t})}.
#' In the MCMC sampler the first period is Student-t with the same \eqn{\nu}
#' and the stationary scale \eqn{\sigma_{uv} / \sqrt{1 - \rho_{uv}^2}}, drawn
#' as \eqn{N(0, \sigma_{uv}^2 / ((1 - \rho_{uv}^2) \lambda_{i,1}))} with its own
#' scale \eqn{\lambda_{i,1}}, so that it has the tail of the transitions; the
#' ALS estimator keeps a Gaussian first period. On the MCMC path, snap transitions
#' are supported for directed, bipartite and symmetric models and t transitions
#' for directed unipartite models, at any rank. With
#' \code{method = "als"}, Student-t dynamic UV is supported for directed and
#' symmetric normal, binary, and Poisson panels, including named panels where
#' actors enter or exit; the snap kind has no ALS route.
#'
#' Key references:
#' \itemize{
#'   \item Sewell & Chen (2015): Introduced dynamic latent space models with
#'         actor-specific evolution rates
#'   \item Durante & Dunson (2014): Nonparametric Bayesian approach allowing
#'         flexible evolution of network structure
#'   \item Hoff (2011): Hierarchical multilinear models providing theoretical
#'         foundation for temporal dependencies
#' }
#'
#' \emph{Dynamic Additive Effects (dynamic_ab=TRUE):}
#' Each sender (a) and receiver (b) effect is a per-actor level plus a
#' zero-mean AR(1) deviation:
#' \deqn{a_{i,t} = \mu^a_i + d_{i,t}, \quad d_{i,t} = \rho_{ab} d_{i,t-1} + \epsilon_{i,t}}
#' \deqn{b_{j,t} = \mu^b_j + e_{j,t}, \quad e_{j,t} = \rho_{ab} e_{j,t-1} + \eta_{j,t}}
#' where \eqn{\epsilon_{i,t}, \eta_{j,t} \sim N(0, \sigma_{ab}^2)}. The variance
#' of the levels across actors is the reported \code{va} / \code{vb};
#' \eqn{\rho_{ab}} and \eqn{\sigma_{ab}} describe the deviations. This models
#' time-varying individual activity levels (outdegree) and popularity (indegree).
#'
#' \emph{Identified reporting:}
#' Stored static factor draws are centered only when both resolved actor
#' margins are enabled. The removed row, column and grand-mean components of
#' \eqn{U G V'} are transferred to the actor effects and intercept; for a
#' symmetric shared actor without an intercept, the grand constant is divided
#' equally between its two contributions. Otherwise, the saved draws retain
#' their sampled coordinates because disabled effects cannot absorb the offsets.
#' The reported map preserves the linear predictor and leaves the sampler state
#' unchanged. Dynamic-coordinate reporting follows the supported fitted route;
#' inspect fitted products and predictions when comparing latent geometries.
#'
#' Dynamic additive effects are useful when sender activity and receiver
#' popularity change over time rather than staying fixed across the whole panel.
#' A \code{dynamic_ab} fit returns the posterior-mean paths on
#' \code{fit$a_dynamic} / \code{fit$b_dynamic} (actor x period) and their
#' per-period posterior standard deviations on \code{fit$a_dynamic_sd} /
#' \code{fit$b_dynamic_sd}; \code{ab_plot(fit, plot_type = "ribbon")} uses the
#' latter to draw a credible band around each actor's path.
#'
#' \emph{Prior Specification for Dynamic Parameters:}
#' \itemize{
#'   \item \eqn{\rho_{uv}, \rho_{ab} \sim TruncNormal(mean, sd, -0.99, 0.99)}:
#'         Ensures stationarity of AR(1) process
#'   \item \eqn{\sigma_{uv}^2 / (1 - \rho_{uv}^2) \sim InverseGamma(shape, scale)}
#'         independently of \eqn{\rho_{uv}}: the stationary variance of a
#'         coordinate path (\code{prior$uv_var_shape}, \code{prior$uv_var_scale})
#'   \item \eqn{\sigma_{ab}^2 \sim InverseGamma(shape, scale)}:
#'         Controls innovation variance
#'   \item Default priors (\eqn{\rho_{uv}} mean=0.7, sd=0.3; \eqn{\rho_{ab}}
#'         mean=0.8) favor persistent evolution
#'   \item Adjust rho_*_mean closer to 1 for slower evolution, closer to 0 for
#'         more rapid changes
#' }
#'
#' \emph{Computational Considerations:}
#' \itemize{
#'   \item Dynamic effects add path updates; runtime depends on actor count, rank and number of periods
#'   \item Memory usage scales as O(n*R*T) for dynamic_uv, O(n*T) for dynamic_ab
#'   \item C++ implementation is substantially faster than a pure R loop
#'   \item Convergence diagnostics: Monitor rho and sigma parameters carefully
#'   \item Effective sample sizes typically lower due to temporal correlation
#'   \item A chain that is still moving when the run ends is continued, and returned with a warning and \code{fit$auto_extend$settled = FALSE} if it keeps moving (see the convergence policy below)
#' }
#'
#' \emph{Chains and convergence policy:}
#' \code{lame()} runs \code{chains} chains (default 2; \code{options(lame.chains = k)}
#' sets another default). Chain \eqn{k} is seeded with \code{seed + 1000 * (k - 1)},
#' so \code{chains = 1} is the first chain of a two-chain fit. On Unix the chains
#' run forked, on at most \code{cores} workers (all cores but one by default); on
#' Windows they run one after the other. The draws do not depend on the number of
#' workers. The result is the pooled fit of \code{\link{combine_ame_chains}}, with
#' \code{fit$chains}, \code{fit$chain_seeds}, \code{fit$rhat} (the R-hat of each
#' monitored series with its effective draws per split chain, pooled \code{ess} and
#' of the least-mixing chain \code{ess_chain}, its \code{threshold}, whether the
#' chains hold enough effective draws to be compared on it, \code{informative}, and
#' how many that takes, \code{ess_needed}; \code{ess} and \code{ess_chain} count effective
#' draws per split chain, half of one chain, while the \code{ESS} column of \code{summary()} is
#' the total over all chains), the state each chain stopped in, and the \code{chain_indicator}
#' that \code{as_draws()} and \code{\link{trace_plot}} use. Two chains
#' cost twice the CPU time and about the same wall time on a multicore machine.
#'
#' At the end of the post-burn run every chain is checked, and the chains are
#' compared with each other. Within a chain, the first and last thirds of the
#' stored draws of the intercept (or first coefficient), \code{va}, \code{vb},
#' \code{ve}, \code{rho}, \code{rho_ab}, \code{sigma_ab}, \code{rho_uv},
#' \code{sigma_uv} and \code{pi_snap} are compared with batch-means standard errors
#' (ten batches per third); a quantity is flagged when the two means differ by more
#' than half a posterior standard deviation of the whole series and by more standard
#' errors than the drift threshold. Between chains, the split rank-normalised R-hat
#' (Vehtari et al., 2021) of each series of the monitored set is compared with its
#' threshold. Both thresholds are set so that chance alone flags settled chains
#' anywhere in the fit with probability about 1 percent per check, however many
#' quantities are checked. The chains are compared on a series only when they hold
#' enough effective draws for its threshold to catch chains one posterior standard
#' deviation apart at least 95 percent of the time; a series with fewer is flagged
#' as having too few effective draws to compare (see \emph{Gate thresholds} below). The monitored set
#' is every regression coefficient (each period's under \code{dynamic_beta}), \code{va}, \code{vb}, \code{cab},
#' \code{ve}, \code{rho}, the free cutpoints of an explicit ordinal fit (\code{fit$ALPHA}),
#' the dynamic hyperparameters, and summaries of the
#' additive and latent structure recorded at every stored draw (the rms of
#' \code{a} and \code{b}, the largest actor effect, the rms of the latent product
#' \eqn{UGV'}, the norm of \code{G} of a bipartite fit and the split of scale
#' between \code{U} and \code{V} of a directed fit, per period for dynamic fits).
#' The dyadic products are not monitored. Quantities a fit reports as not estimated
#' are left out, and a run with fewer than 60 stored draws per chain is not checked
#' (\code{print()} says so).
#' The gate is computed on the draws the returned fit holds (the last block of
#' every chain). \code{fit$diagnostics$rhat}, from
#' \code{\link{compute_mcmc_diagnostics}}, is the same statistic of the same
#' draws and equals \code{fit$rhat} for every monitored coefficient and variance
#' component.
#'
#' When a chain drifts, an R-hat exceeds its threshold or a series has too few
#' effective draws to compare, every chain is extended by a block of sweeps from its
#' own final state, as \code{\link{lame_resume}} does (the seeds advance by the
#' sweeps already run); the flagged block counts as extra burn-in, its draws are
#' discarded, and both checks run again. The block is \code{nscan} sweeps or, when
#' series are short of effective draws, long enough for each to hold a quarter more
#' than it needs at its autocorrelation (at most four times \code{nscan}; the stored
#' draws grow with the block). Up to \code{prior$chain_extensions} extensions are
#' made (default 3). The returned fit holds the draws of the last block, and
#' \code{fit$auto_extend} records the extensions, the sweeps discarded, the length
#' of the last block (\code{block_nscan}) and the quantities that triggered each. If
#' a chain of the last block still drifts or an R-hat is still above its threshold
#' (or the time under \code{max_seconds} ran out during an extension, or
#' \code{prior$chain_extensions} is 0), \code{lame()} returns the fit with its draws
#' and a warning of class \code{lame_chain_unsettled} that names the quantities still
#' moving; \code{fit$auto_extend$settled} is \code{FALSE}, \code{fit$auto_extend$moving}
#' lists them, \code{fit$rhat} holds the monitored table (R-hat, effective draws,
#' threshold and verdict of every series), \code{print()} and \code{summary()} say that
#' the chain had not settled, and \code{lame_resume(fit, nscan = nscan)} continues every
#' chain. Inspect the traces or run longer before relying on such a fit. If the chains of the last
#' block only hold too few effective draws on some series, the fit is returned with
#' a warning of class \code{lame_chain_not_compared} that names them and the
#' \code{nscan} that would be enough, and \code{fit$rhat} marks them
#' \code{informative = FALSE}; that fit, like one whose run stopped at
#' \code{max_seconds}, has \code{fit$auto_extend$settled} \code{FALSE}, \code{print()}
#' says that its chains were not compared, and \code{lame_resume(fit, nscan = )}
#' continues every chain. \code{prior = list(chain_extensions = 0)} decides on
#' the first block; \code{chains = 1} runs one chain with the drift check only. No
#' chain that still drifts, or an R-hat still above its threshold, after the last
#' extension is returned with its draws.
#'
#' \emph{Gate thresholds.} Each quantity is tested on its own, so a fixed threshold
#' flags settled chains more often the more quantities are monitored and the fewer
#' effective draws they hold. Both checks therefore use thresholds for the whole fit
#' at the family-wise level \eqn{\alpha = 0.01}. With \eqn{m} tests, each is made at
#' the Sidak level \eqn{a = 1 - (1 - \alpha)^{1/m}}. The drift threshold is the
#' two-sided \eqn{a} quantile of Student's t on the Welch degrees of freedom of the
#' two batch-means errors, \eqn{m} counting every quantity of every chain, and never
#' below 3. For R-hat, \eqn{m} is twice the number of compared series (bulk and tail
#' R-hat). For \eqn{K} split chains of \eqn{n} draws holding \eqn{e} effective draws
#' each (pooled over the chains, from the autocorrelation within each chain of the
#' rank-normalised draws by Geyer's initial monotone sequence), settled chains have a
#' squared split R-hat of about \eqn{(n - 1)/n \, (1 + F/(e - 1))}, with \eqn{F}
#' distributed as \eqn{F(K - 1, K(e - 1))}; the threshold of a series is the larger
#' of 1.05 and this value at the \eqn{1 - a} quantile of \eqn{F}. Two chains
#' \eqn{d} posterior standard deviations apart make \eqn{F} noncentral, with
#' noncentrality \eqn{e d^2}. The chains are compared on a series when its threshold
#' flags \eqn{d = 1} with probability at least 0.95, which takes about 35 effective
#' draws per split chain with 12 compared series, 38 with 30 and 41 with 100, almost
#' whatever the run length; the threshold of a compared series is then between 1.05
#' and about 1.09. A series with fewer effective draws is flagged as too few to
#' compare, and one whose R-hat exceeds even the wider threshold of its effective
#' draws as disagreeing. The pooled effective draws are those of the comparison (the
#' difference of two chain means varies as for chains holding the harmonic mean of
#' their effective draws), so one sticky chain beside a mixing one leaves too few.
#' Chains constant on a series at different values have an infinite R-hat and are
#' flagged; chains constant at one value pass. The threshold falls and the power
#' rises with the effective draws, and at a fixed autocorrelation time with the run
#' length, so settled chains are extended less often, and chains one standard
#' deviation apart flagged at least 95 percent of the time, the more or the better
#' mixing their draws.
#'
#' A split chain of \eqn{n} stored draws holds at most \eqn{n} effective draws, so
#' in a first block of 100 stored draws per chain (\code{nscan = 2000}, \code{odens = 20}) the chains
#' can be compared only on series whose draws are nearly independent (an
#' autocorrelation time up to about 1.3 stored draws, a lag-one autocorrelation of
#' about 0.14 for an autoregressive series), and at the defaults (400 stored draws
#' per chain) on series with an autocorrelation time up to about 5 (lag-one about
#' 0.68); the longer extension blocks (up to four times as long) take these to about 4
#' and 17 stored draws (lag-one about 0.6 and 0.89). No comparison of two chains does much better: the z test of the
#' difference of the chain means with the variance known needs 27 effective draws
#' per split chain to find a one standard deviation separation 95 percent of the
#' time at the family-wise level 1 percent over 30 series.
#'
#' On 30 settled autoregressive series per fit, chance put an R-hat above its threshold
#' on at most 0.5 percent of series at every lag-one autocorrelation from 0 to 0.95
#' and at 400 and 100 stored draws per chain; a fit of 400 stored draws per chain was extended for too few
#' effective draws in 0 percent of fits up to 0.3, 2 percent at 0.5, 77 percent at
#' 0.6 and every fit from 0.7, and one of 100 stored draws in every fit. A one
#' standard deviation separation on one series was flagged in at least 98 percent of
#' fits at every autocorrelation and length, and in at least 96 percent of those in
#' which the chains could be compared.
#'
#' Rerun with the seeds and settings of the release sweep (\code{burn = 500},
#' \code{nscan = 2000}, \code{odens = 20}, two chains) on 63 fits that the fixed
#' thresholds had refused or extended, the gate refused none. 48 passed, every one
#' after one or two longer blocks (100 stored draws per chain leave most series too
#' few effective draws), with a largest R-hat of 1.056 and at least 39 effective
#' draws per split chain. 15 were returned with too few effective draws on some
#' series: all 8 fits whose directed scale split was left to the conditional updates
#' (\code{uv_split_move = FALSE}; \code{uv_split} held 6 to 13 effective draws per
#' split chain after four blocks) and 7 of the 11 snap fits (\code{uv_rms} and
#' \code{uv_split}, 4 to 36). With the earlier thresholds the same draws gave 11
#' refusals, all among those 15 fits and one snap fit that passes once its chains
#' run longer.
#'
#' The dyadic products are left out because their largest R-hat crosses 1.05 on
#' settled chains. A fit has about \eqn{10^4} of them, and on stationary chains of
#' 17 simulated configurations with a latent product (68 two-chain blocks) the
#' largest product R-hat of a block reached 1.055; settled ordinal directed fits
#' with \code{dynamic_uv} crossed 1.05 in 2 of their 4 blocks, so a product gate at
#' 1.05 would extend and refuse settled fits. A study that reports individual dyadic products, rather
#' than \code{fit$UVPM} or the monitored summaries, keeps the position draws
#' (\code{posterior_opts = list(save_UV = TRUE)}) and continues the chains with
#' \code{lame_resume()} until the R-hat of every reported product is below 1.05.
#'
#'
#' \emph{Model Selection Guidelines:}
#' Use both dynamic_uv and dynamic_ab when:
#' \itemize{
#'   \item Networks show clear temporal trends in density or clustering
#'   \item Individual node behavior changes systematically over time
#'   \item Community structure evolves (merging, splitting, drift)
#' }
#'
#' Use only dynamic_uv when:
#' \itemize{
#'   \item Latent structure/communities change but individual effects are stable
#'   \item Focus is on evolving homophily or clustering patterns
#'   \item Network shows structural reconfiguration over time
#' }
#'
#' Use only dynamic_ab when:
#' \itemize{
#'   \item Individual heterogeneity varies but overall structure is stable
#'   \item Actors' activity/popularity changes over observation period
#'   \item Focus is on individual-level temporal dynamics
#' }
#'
#' \strong{Bipartite Network Models:}
#'
#' When mode="bipartite", the model handles rectangular adjacency matrices Y with
#' dimensions n_A x n_B, where n_A and n_B represent the number of row and column
#' nodes respectively.
#'
#' \emph{Static Bipartite Case:}
#' The model uses separate latent factor matrices:
#' \itemize{
#'   \item U: n_A x R_row matrix of row node latent positions
#'   \item V: n_B x R_col matrix of column node latent positions
#'   \item G: R_row x R_col interaction matrix mapping between latent spaces
#'   \item Multiplicative term: U G V' captures bipartite community structure
#' }
#'
#' \emph{Dynamic Bipartite Case:}
#' When dynamic_uv=TRUE for bipartite networks:
#' \deqn{U_{i,k,t} = \rho_{uv} U_{i,k,t-1} + \epsilon_{i,k,t}}
#' \deqn{V_{j,k,t} = \rho_{uv} V_{j,k,t-1} + \eta_{j,k,t}}
#' where i indexes row nodes, j indexes column nodes, k indexes latent dimensions.
#'
#' Every bipartite fit estimates a single interaction matrix and returns it as
#' \code{fit$G}: with moving positions a per-period interaction matrix is not
#' identified apart from them (\eqn{U_t G_t V_t'} and \eqn{(U_t G_t) V_t'}
#' describe the same products). Use \code{dynamic_uv = TRUE} for a
#' time-varying multiplicative term and read the per-period product
#' \code{fit$UVPM}, which is the identified quantity.
#'
#' \emph{Key Differences from Unipartite Models:}
#' \itemize{
#'   \item No dyadic correlation (rho): Bipartite edges are inherently directed
#'   \item Separate dimensions: R_row and R_col can differ for row/column spaces
#'   \item Rectangular structure: Network density patterns differ from square matrices
#'   \item Community interpretation: Captures affiliation patterns between node types
#' }
#'
#' \strong{Missing covariates:}
#'
#' A cell whose dyadic covariate, sender (row) covariate or receiver (column)
#' covariate is missing in its period is an unobserved tie, for unipartite and
#' bipartite panels alike: it is set to \code{NA} in \code{Y} before the design
#' is built, and the covariate coefficients are estimated from the complete
#' cells. A message gives the number of such cells. A missing value is never
#' modelled as 0, which would bias the coefficient of a covariate that is not
#' centred. In a symmetric panel a dyad has one covariate value: a hole in one
#' triangle of a dyadic covariate is filled from the other triangle (a message
#' gives the number of values), so the slice stays symmetric and the dyad stays
#' observed, and a dyad missing in both triangles is unobserved. A missing node
#' covariate removes the actor's row and column in that period. A covariate
#' that is missing in every period stops the fit. \code{\link{ame}} and the ALS
#' routes apply the same rule and give the same messages.
#'
#' \strong{Collinear covariates:}
#'
#' A regression design whose columns are aliased over the observed
#' cells of the whole panel (a covariate that duplicates another, or one that
#' is a linear combination of others, counting the intercept and the sender and
#' receiver covariates), static or with \code{dynamic_beta}, is an error of
#' class \code{lame_design_rank}. It names the aliased columns and the
#' combination each equals: the data cannot separate their coefficients, so the
#' posterior along that direction would be the prior's alone. The periods are
#' pooled, so a covariate that duplicates another in some periods only is
#' fitted, and period indicators that span the intercept still drop it, with the
#' warning. A column is aliased when it is a combination of the columns before it
#' to a relative 1.5e-7, the collinearity below which the cross products
#' the coefficient updates work with keep fewer than two digits; a design that is only
#' nearly collinear is fitted. \code{method = "als"} refuses the same designs
#' with the same condition (fields \code{aliased}, \code{rank} and
#' \code{n_col}) for every estimator and family.
#'
#' \strong{Standard AME Model Types:}
#'
#' The following describes the six standard data types/models available:
#'
#' "normal": A normal AME model.
#'
#' "binary": A binary probit AME model.
#'
#' "ordinal": An ordinal probit AME model. An intercept is not identifiable with
#' data-induced cutpoints. Explicit cutpoints anchored at zero support an intercept.
#'
#' "poisson": An overdispersed Poisson-lognormal model for counts (negative
#' or non-integer observed values are an error):
#' \eqn{Y \sim \mathrm{Poisson}(e \exp(z))} with
#' \eqn{z \sim N(\eta, \sigma^2)}. Given \eqn{\eta} and \eqn{\sigma^2}, a
#' cell's mean count is \eqn{e \exp(\eta + \sigma^2/2)}. \code{YPM},
#' \code{fitted()} and \code{predict(type = "response")} report it, for the
#' exposure \eqn{e_t} of the period (\code{period_exposure}; one without), at
#' the posterior mean \eqn{\eta} of the linear predictor (\code{EZ}) and the
#' posterior mean \eqn{\sigma^2} of the residual variance, the form the fast
#' estimators report. Predictive quantiles and event probabilities come from
#' posterior predictive draws (\code{simulate()}, \code{predict(fit, h = 1, interval = "prediction")}).
#' Zero exposure gives a structural zero count.
#'
#' \strong{Moves of the families:}
#'
#' An \code{"ordinal"} fit draws the scale of its latent array along the transformations that
#' keep every rank. With the default data-induced cutpoints a cell of the latent array is drawn between
#' the extreme values of the neighbouring categories, and those extremes are order statistics of
#' thousands of cells: they move by steps of \eqn{1/\mathrm{cells}} per sweep, while the scale of the
#' whole configuration (the spread of the implied cutpoints against the unit residual variance) has a
#' posterior of width \eqn{1/\sqrt{\mathrm{cells}}}, and given the latent array the coefficients, the
#' additive effects and the dyadic correlation are tied to it. On 150 actors the coefficient of a dyadic
#' covariate had 8 effective draws of 600 and the correlation 95; on 100 actors in four periods, whose
#' rank windows are separate, 3 of 400 and 3. Multiplying the latent array, the coefficients and the
#' static additive effects by a factor \eqn{c} keeps every rank, and \eqn{c} has an exact
#' conditional (a group move whose invariant measure is \eqn{dc/c}: a gamma draw when the priors
#' have mean zero and the predictor is fully scaled, an independence Metropolis step from its Laplace
#' approximation otherwise). The shift and the scale of the latent array of each period alone keep that
#' period's ranks and have exact conditionals too. Both are drawn at every sweep, and the same panels then
#' have 600 and 400 effective draws of the coefficient and 400 and 270 of the correlation. The
#' multiplicative effects, the dynamic additive effects and the dynamic positions stay unscaled
#' parts of the predictor: the moves stay exact, and their efficiency is the share of the signal they
#' scale. With explicit cutpoints the scale of the whole state carries the free cutpoints with it; the
#' cutpoints of a directed fit with \code{dcor = TRUE} are drawn given the latent array and then each moves
#' jointly with the latent values of the two categories it bounds (a log-scale step of the gap below it, the
#' latent axis mapped piecewise linearly), and on 50 actors
#' the coefficient had 56 effective draws of 500 and the correlation 47, now 440 and 290
#' (\code{prior$ordinal_scale_move = FALSE} omits the moves; \code{fit$ordinal_scale_move} records
#' them).
#'
#' A \code{"binary"} fit draws the scale of its linear predictor with the latent array integrated
#' out. When a covariate separates the ties (every tie lies above every non-tie on it) the
#' likelihood increases without a bound along the ray that multiplies the coefficients and the
#' additive effects by a factor \eqn{c > 1}, and the posterior of the coefficient is its prior
#' times a likelihood that saturates only where the dyads nearest the boundary are classified.
#' The data-augmentation sweep draws every block given the latent array and crosses that
#' direction by steps of \eqn{1/\sqrt{\mathrm{cells}}}: on a 30-actor directed panel the
#' separating coefficient had 12 effective draws of 2,000 (steps of 0.03 against a posterior
#' sd of 0.6), and on a bipartite panel, whose coefficients have the independent prior
#' \eqn{N(0, g)} with \eqn{g} the number of cells, it was still climbing after 8,000 sweeps
#' (14.0 and 15.6 for two seeds, against a posterior mean of 59). Every
#' \code{prior$binary_scale_every}-th sweep (default 5) the coefficients and the additive
#' effects are therefore multiplied by a factor drawn exactly from its conditional density, a
#' group move whose invariant measure is \eqn{dc/c}: the dyad errors of a directed network are
#' split into a shared factor, drawn from its conditional given the latent array, and independent
#' parts that are integrated out, so that each cell contributes one probit factor, and the latent
#' array is redrawn from its conditional afterwards. The paths of moving coefficients, of
#' actor-specific slopes and of moving additive effects (\code{dynamic_ab}, with the intercept's
#' path) are multiplied with them.
#' The multiplicative effects stay where they are and the draw stays exact; its efficiency is the
#' share of the signal it scales. The same
#' panels then have 460 and 140 effective draws of 2,000 after 8,000 sweeps, two seeds agree, and the
#' posterior mean is the same at 2,000, 8,000 and 32,000 sweeps. The draw runs in the binary
#' configurations of \code{ame()} and \code{lame()} other than \code{dynamic_rho}; in a directed
#' \code{lame()} fit with both \code{dynamic_ab} and moving latent positions the Hamiltonian Monte Carlo
#' step described below moves the coefficients with the paths instead.
#' In a bipartite fit with latent positions the interaction matrix is multiplied too, and with it every product.
#' \code{prior$binary_scale_move = FALSE} omits it; \code{fit$binary_scale_move} records it.
#' A directed \code{"binary"} fit with additive effects or static latent positions also draws each actor's effects and
#' position with the latent array integrated out. Every fifth sweep the dyad errors are split into the shared factor,
#' drawn given the latent array, and independent parts, so that each cell contributes one probit factor; each actor's
#' sender effect with its static row of U, then its receiver effect with its static row of V (with \code{dynamic_ab} the
#' effect's whole path), take one joint Metropolis-Hastings step from the Gaussian of the local quadratic expansion of
#' their conditional, centred effects in the form that keeps their sum at zero through the intercept; with
#' \code{dynamic_ab} the intercept path it adds then takes one such step as a whole. The latent
#' array is redrawn from its conditional. Given the latent array alone the effect and position of an actor with few ties
#' move by small steps; collapsed they cross their posterior in a few sweeps.
#'
#' A \code{"poisson"} fit with an intercept moves, at every sweep, each actor's
#' additive effect together with the latent values of its row (its column, or the
#' pairs of a symmetric network), and then the intercept together with the whole
#' latent array. The shift leaves every residual, hence the Gaussian density of
#' the latent array, unchanged, so its target is the prior of the effects and the
#' intercept times the log-concave Poisson factor of the cells it touches; it is
#' drawn by an independence Metropolis step from the Gaussian at the mode of that
#' target. Centred effects are moved in the compensated form that keeps their sum
#' at zero. Given the latent array alone the intercept and the levels of actors
#' whose cells hold few events would move by small steps; with the shift they
#' cross their posterior in a few sweeps. The static regression coefficients move the
#' same way, jointly with the intercept (its whole path under \code{dynamic_ab})
#' and with the latent array along their covariates; the shift is drawn from the
#' Gaussian of a Newton step at the current state and accepted with the
#' Metropolis ratio that includes the reverse proposal. Under \code{dynamic_ab}
#' every sweep also moves each actor's effect deviation in a period with the
#' latent values it enters and the period's intercept, and scales all deviations
#' together with their innovation standard deviation, with the same exact
#' acceptance. Every sweep also moves the dyadic
#' variance and correlation with the latent residuals carried along their
#' conditional law: given the counts the residuals of a dyad are close to a
#' Gaussian with mean \eqn{m} and covariance \eqn{V} (the Gaussian prior times the
#' first-order terms of the Poisson factors), the move maps
#' \eqn{e' = m' + L'L^{-1}(e - m)} for a proposed variance and correlation, and
#' accepts with the Metropolis ratio of the joint density (the change of the
#' Poisson factors, of the Gaussian density and the Jacobian of the map).
#'
#' A directed unipartite \code{dynamic_uv} fit of the \code{"ar1"} or
#' \code{"t"} kind with a normal, Poisson or binary outcome starts its chain
#' from a dynamic AR(1) ALS fit of the same model, mapped through
#' \code{\link{als_start_vals}}, and an ordinal one from the positions and
#' their \code{rho_uv} and \code{sigma_uv} of the normal ALS fit to the
#' per-period normal scores of its categories, unless
#' \code{start_vals} is supplied or \code{prior$als_start = FALSE}. Bipartite
#' fits keep the cold start: a bipartite ALS solution parks its scale in the
#' interaction matrix. An ALS start places the initial path on the observed
#' temporal structure; the chain then samples the paths and hyperparameters
#' from there.
#' The ALS fit is deterministic, so the start does not depend on \code{seed};
#' it is an internal penalised point estimate, not the empirical-Bayes fit
#' that \code{method = "als"} returns. A start fit that is refused as unconverged (class
#' \code{"lame_als_convergence"}) contributes its last iterate; a start with
#' non-finite values, or positions beyond \code{prior$uv_max_abs}, is not used.
#' \code{fit$als_start} records whether it was used.
#'
#' @param Y a T length list of relational matrices, or a 3D array of dimensions
#' \code{[n_row, n_col, T]}, where T is the number of time periods. Named lists
#' may have changing actor composition; actors are aligned by row and column
#' names. A longitudinal \pkg{netify} object is also accepted and converted with
#' \code{netify::to_lame(lame = TRUE)}. When \code{family} or \code{mode} is
#' omitted, the value inferred by \pkg{netify} is used. See family below for
#' data types. An actor with no observed cell in any period (unipartite: none
#' as sender and none as receiver; bipartite: a row or a column with none),
#' counting a cell left unobserved by a missing covariate as unobserved,
#' carries no information and is left out of the fit before anything is
#' sampled: a message names it and \code{fit$dropped_actors} lists it.
#' An actor observed on one side only in every period (unipartite: only as
#' sender or only as receiver) stays in the fit; the effect and position of its
#' other side are drawn from their distribution given the rest of the model, and
#' a message names it. An actor absent in some periods, and a period with no
#' observed cell, need nothing further: their cells are drawn with the other
#' missing cells.
#' @param Xdyad a T length list of n x n x pd arrays of covariates. A lagged-tie covariate absorbs latent structure the model does not capture (moving positions fitted as static or not at all, or a multiplicative term too weak to be recovered on a sparse network), which biases the same-direction lag coefficient upward on both routes, more on the fast route.
#' @param Xrow a T length list of n x pr matrices of nodal row covariates. In a symmetric model (\code{symmetric = TRUE}) each node covariate enters a dyad through both of its actors.
#' @param Xcol a T length list of n x pc matrices of nodal column covariates. In a symmetric model a node covariate may be given in \code{Xrow}, in \code{Xcol} or in both, and each distinct covariate enters once, as \code{<name>_node}.
#' @param rvar logical: fit row random effects (asymmetric case)?
#'   With \code{method = "als"} and a normal, binary or Poisson dynamic fit by
#'   the empirical-Bayes estimator, \code{rvar}, \code{cvar}, \code{nvar} and
#'   \code{dcor} are honoured (a disabled margin is a point mass at zero, as in
#'   the sampler; see \code{dcor} for the correlation); the penalised routes
#'   name them in the warning about ignored arguments.
#'   With one margin switched off, the coefficients are drawn with the other
#'   margin's effects integrated out, then those effects given them, as with
#'   both margins.
#' @param cvar logical: fit column random effects (asymmetric case)? See
#'   \code{rvar} for \code{method = "als"}.
#' @param dcor logical: fit a dyadic correlation (asymmetric case)? The
#'   correlation \eqn{\rho} of the two residuals of a dyad carries a flat prior
#'   on \eqn{(-1, 1)}. Information about it depends on joint presence and absence
#'   of ties and the fitted means. With fewer than one mutual dyad per
#'   period, or fewer than 30 in all, the data inform it mainly through the
#'   absence of mutual ties, and a message gives the count. Its posterior can
#'   then stay near the prior or move well away from it: toward -1 when the
#'   fitted means predict more mutual ties than the panel has (on the
#'   40-state MID panel, -0.58 with 95 percent interval -0.92 to -0.13). The
#'   additive effects, coefficients and latent positions all retain the same
#'   sampled correlation, including on panels with few mutual dyads.
#'   \code{dynamic_uv = TRUE} keeps the correlation: the per-period position
#'   kernel whitens each dyad's pair of residuals by the current \eqn{\rho},
#'   exactly as the static-position kernel does, so the reciprocity is carried
#'   by \eqn{\rho} instead of being absorbed into the coordinates. A
#'   period-varying \eqn{\rho} (\code{dynamic_rho}) needs static positions. A
#'   Poisson residual variance below 0.1 leaves \eqn{\rho} to its prior in
#'   the same way, and a message says so.
#'   An exactly symmetric \code{Y} fitted with \code{symmetric = FALSE} has
#'   equal reciprocal residuals, so the posterior of \eqn{\rho} concentrates
#'   near one (with \code{dcor = FALSE} the two cells of a dyad count as two
#'   observations); a message says so and points at \code{symmetric = TRUE},
#'   which fits the undirected model. A normal model with \code{dcor = TRUE}
#'   has no proper posterior once the reciprocal pairs of the panel outnumber
#'   what its mean parameters absorb by two (the bound \code{\link{ame}}
#'   applies, pooled over the periods: they share \eqn{\rho}, so the excess of
#'   every period adds, and a parameter they share absorbs its contrasts
#'   once): \eqn{\rho} runs to one, with static or dynamic positions or none,
#'   and the variance draw breaks down. Such a fit is an error of class
#'   \code{lame_symmetric_y}.
#'   In a directed binary fit with a static \eqn{\rho} every 25th sweep also
#'   draws \eqn{\rho} with the two latent responses of each dyad integrated out
#'   (bivariate normal probabilities of the observed pairs), then those
#'   responses given it, both exactly; given the latent responses alone
#'   \eqn{\rho} moves by about one over the square root of the number of
#'   dyads per sweep.
#'   With \code{method = "als"} a directed binary fit (the probit link of the
#'   empirical-Bayes default) models the correlation: the two cells of a dyad
#'   are one bivariate probit observation, the correlation is one number for
#'   all periods (\code{fit$VC["rho"]}; the record, with its standard deviation,
#'   in \code{fit$rho_estimation} and \code{fit$eb$pair}), and it is estimated
#'   with the other hyperparameters under the prior above. A directed Poisson
#'   fit takes the two counts of a dyad as one observation at the fitted state
#'   of independent cells: the correlation is the posterior mean, under the same
#'   prior, of the profile of the pair probability, and the information of the
#'   pairs enters the standard errors. A directed normal fit takes the two cells
#'   of a dyad as one bivariate normal observation, in closed form, and
#'   estimates the correlation under the same prior; a directed network whose
#'   reciprocal pairs are all exactly equal is an error of class
#'   \code{"lame_improper_normal_reciprocity"}, as in \code{\link{ame}} (fit it
#'   with \code{symmetric = TRUE} or \code{dcor = FALSE}).
#'   \code{dcor = FALSE} fits independent
#'   cells. Undirected and bipartite networks have no pair of cells. On the
#'   dynamic route the pair of cells of a binary fit is integrated over the
#'   uncertainty of its latent factors or moving positions, and the fit takes
#'   1.4 to 2.7 times as long as the independent-cell fit (1.4 with additive
#'   effects only, 1.9 to 2.7 with static factors or moving positions);
#'   \code{options(lame.als_threads)} splits the work over threads and changes
#'   nothing else.
#' @param nvar logical: fit nodal random effects (symmetric case)? See
#'   \code{rvar} for \code{method = "als"}.
#' @param R integer: dimension of the multiplicative effects (can be zero).
#' A binary fit whose multiplicative term reproduces the observed ties
#' exactly is separated: the size of the term is then set by its prior, the
#' fit says so, and the signs and the fitted probabilities are what the data
#' determine; a smaller \code{R} (down to zero for a panel whose ties barely
#' change over time) reproduces them without saturating.
#' With \code{method = "als"} and \code{dynamic_uv = FALSE}, the latent factors
#' of a normal, binary or Poisson dynamic fit are static and have the variational
#' posterior of the static estimator (\code{\link{ame_als}}): their posterior
#' means are reported as \code{U} and \code{V}, the scale of their prior in
#' \code{fit$eb$factor_prior}, and the standard errors are marginal over the
#' factors and carry the uncertainty of that scale
#' (\code{fit$eb$factor_scale$sd_log};
#' \code{options(lame.eb_scale_uncertainty = FALSE)} leaves it out).
#' @param R_row integer: for bipartite networks, dimension of row node multiplicative effects (defaults to R)
#' @param R_col integer: for bipartite networks, dimension of column node multiplicative effects (defaults to R)
#' @param mode character: either "unipartite" (default) for square networks or "bipartite" for rectangular networks.
#' A bipartite fit with static positions draws, every sweep and exactly, the split of scale and direction between the positions and the interaction matrix (\eqn{U A}, \eqn{A^{-1} G B^{-T}}, \eqn{V B}), which leaves every product unchanged.
#' @param dynamic_uv logical: fit dynamic multiplicative effects (latent
#' factors). The transition model is selected by \code{dynamic_uv_kind}.
#' A directed fit with dynamic positions carries the dyadic correlation of
#' \code{dcor} through the position kernel (see \code{dcor}).
#' In a directed fit, or a bipartite fit of a family other than Poisson, with paths of kind \code{"ar1"} or
#' \code{"t"}, every third sweep also draws the persistence \code{rho_uv} and then the variance of the paths with
#' their standardised innovations held, so that every path and product moves with them; both draws are exact, with the latent responses carried (Poisson) or
#' held (the other families).
#' A directed binary fit takes these draws with the latent responses integrated out, together with a Hamiltonian
#' Monte Carlo step that moves the position paths, the effects, the intercept path that \code{dynamic_ab} adds and, without
#' moving coefficients, the static coefficients
#' at once: with moving effects (\code{dynamic_ab}) both every fifth sweep, without them the draws every second sweep and
#' the Hamiltonian step every third with longer trajectories. It also draws, with the latent responses integrated out,
#' the size of every period's product (every tenth sweep with moving effects, every second without) and, every tenth
#' sweep, each actor's whole path (an elliptical slice step).
#' In such a fit a fresh call with two or more chains and \code{prior$chain_extensions} above 0 first runs a pilot of a quarter of \code{nscan} (its draws discarded, not an extension) without these draws, the actor draws and the split of the paths; when the pilot's effective draws, scaled to \code{nscan}, are enough to compare the chains, the first block continues without them, otherwise it runs every draw after a new burn-in, as do the extensions and \code{lame_resume()}.
#' A bipartite binary fit with paths of kind \code{"ar1"} or \code{"t"} over two or more periods also draws, every tenth sweep and with the latent responses integrated out, the size of every period's product, every fourth sweep each row and column actor's additive effect together with its whole path, with the latent responses integrated out (one Metropolis-Hastings step from the local quadratic expansion), and every sweep the split of scale and direction between the paths and the interaction matrix; all draws are exact.
#' A symmetric Poisson fit with moving positions draws, every second sweep, each eigen-weight with the latent responses carried along, so that only its prior and the counts weigh the draw (exact).
#' \code{fit$U} / \code{fit$V} hold the positions factored from each period's
#' posterior mean product (see \code{\link{latent_positions}}); the per-iteration
#' cubes are kept as \code{fit$U_draws} / \code{fit$V_draws} by the default
#' \code{posterior_opts} (or with \code{posterior_opts = list(save_UV_draws =
#' TRUE)}), and give the posterior standard deviations. Default \code{FALSE}.
#' With \code{method = "als"} and a normal, binary or Poisson outcome the positions are
#' estimated by the dynamic empirical-Bayes estimator: \code{fit$U} and
#' \code{fit$V} are the posterior means
#' (n x R x T) with posterior standard deviations \code{fit$U_sd} and
#' \code{fit$V_sd}, \code{fit$Oarr} (alias \code{fit$UVPM}) is the
#' posterior-mean product, and \code{fit$eb$uv_dynamics} holds the persistence,
#' innovation sd and stationary variance of the positions' AR(1) law with the
#' search over the stationary variance, the signal statistic (the product signal per
#' loading in units of its weak-product threshold), its threshold (2) and
#' \code{estimated}: the values are estimates under the \code{lame()}
#' hyperprior when \code{estimated} is \code{TRUE}, and working values of the fast
#' route's search otherwise (\code{als_start_vals()} starts the sampler at them
#' either way); use \code{method = "mcmc"} to estimate them when the data carry
#' too little signal. Directed, bipartite (\code{R_row} and \code{R_col} may differ: the
#' interaction has rank \code{min(R_row, R_col)}) and undirected networks are
#' covered.
#' @param dynamic_ab logical: fit dynamic additive effects (sender/receiver effects) that
#' evolve over time. When TRUE, the row effects (a) and column effects (b)
#' become time-varying as a per-actor level plus an AR(1) deviation (see the
#' model description in the details).
#' This captures temporal heterogeneity in actors' baseline propensities to send and
#' receive ties, allowing for smooth changes in activity levels and popularity over time.
#' For example, an actor's tendency to form outgoing ties might gradually increase or
#' decrease across observation periods. The AR(1) specification ensures temporal smoothness
#' while allowing for actor-specific evolution patterns. Implementation uses conjugate
#' updates where possible and C++ for computational efficiency. Default FALSE.
#' With an intercept (every family), \code{dynamic_ab = TRUE} also makes the
#' intercept a dynamic coefficient, a random-walk path over the periods that \code{summary()}
#' reports with the coefficient paths. An ordinal intercept moves the same way: explicit
#' cutpoints, anchored at zero, identify its path, while with data-induced cutpoints the data
#' identify neither its level nor its period shifts, so the path follows its prior.
#'   Each dynamic effect is a per-actor level plus a zero-mean AR(1)
#'   deviation: the level is pooled over every period (its variance is the
#'   reported \code{va} / \code{vb}) and the deviation carries the
#'   persistence \code{rho_ab} and innovation scale \code{sigma_ab}. The
#'   marginal variance of a per-period effect is therefore
#'   \code{va + sigma_ab^2 / (1 - rho_ab^2)}, and \code{rho_ab} describes the
#'   deviations, so on short panels it reads lower than the persistence of
#'   the raw effect path. Both parts are drawn from the likelihood: the
#'   levels given the deviations and the deviations given the levels, so
#'   persistent actor heterogeneity lives in the effects. The regression
#'   coefficients are drawn conditional on the current effects, and the
#'   effects are drawn conditional on summing to zero in every period when
#'   an intercept is included. Under that constraint an individual actor's
#'   marginal variance has the additional factor \code{1 - 1/n}, where
#'   \code{n} is the number of actors in that margin.
#'
#'   Because the effects of every period sum to zero, a static intercept
#'   would leave no room for a shift common to all actors in one period (the
#'   whole network busier in period t), which the data identify. With an
#'   intercept the intercept is therefore a \code{dynamic_beta} coefficient
#'   whenever \code{dynamic_ab = TRUE}: it is added to the coefficients that
#'   \code{dynamic_beta} names, and \code{dynamic_beta = FALSE} gives a
#'   dynamic intercept alone (its own block). The added intercept is a random
#'   walk (\code{"rw1"}) when \code{dynamic_beta_kind} is \code{"ar1"}, so its
#'   forecasts hold the last level of the network. Blocks
#'   the user names keep \code{dynamic_beta_kind}; with \code{"rw1"},
#'   \code{"rw2"} or \code{"matern32"} the intercept takes that kind.
#'   \code{fit$dynamic_beta_kind_by_block} gives the kind of each block, and
#'   an \code{"rw1"} block holds \code{RHO_BETA = 1}. \code{BETA} is then an
#'   iterations x coefficients x periods array, and
#'   \code{fit$dynamic_intercept_from_ab} records that the rule added the
#'   intercept. The rule applies with \code{dynamic_rho = TRUE}, whose
#'   coefficient paths are filtered under each period's \eqn{\rho_t}, and with
#'   the tempered sampler, which carries the random-walk intercept in its
#'   replica state.
#'   With every margin of effects switched off (\code{rvar = cvar = FALSE},
#'   or \code{nvar = FALSE} in a symmetric fit) no effect moves, so the fit is
#'   the moving intercept alone, or the static fit without an intercept, and
#'   reports no \code{rho_ab}, \code{sigma_ab} or effect paths
#'   (\code{fit$dynamic_ab} is \code{FALSE}).
#'
#'   The reported intercept and effects are the identified quantities when
#'   the fit has a multiplicative term; see the details.
#'   Moving the coefficient of a row or column covariate (a node covariate in
#'   a symmetric fit) by some amount, and the effects of its margin and the
#'   intercept path by the matching opposite amounts, changes no predictor; the
#'   conditional draws cross that direction slowly when the covariate is far
#'   from mean zero, so each sweep also draws the steps of all such coefficients
#'   jointly and exactly from their Gaussian conditional.
#'
#'   A directed binary panel carrying fewer than
#'   `r .lame_sparse_period_rate` events per actor-period (two periods or
#'   more) reports \code{va} and \code{vb} as not estimated, and fewer than
#'   `r .lame_sparse_period_rate_intercept` (`r .lame_sparse_period_rate_intercept_rank` with a
#'   multiplicative term) its intercept. On simulated panels of 30 actors and 5
#'   periods (static and dynamic effects, ranks 0 and 1, 64 to 252 panels a
#'   rate bin) the 95 percent intervals of \code{va} and \code{vb} covered
#'   0.31 and 0.28 of the panels below 0.6 events per actor-period, 0.73 and
#'   0.68 from 0.6 to 0.9, 0.91 and 0.81 from 0.9 to 1.2, and 0.91 to 1.00
#'   from 1.2; the intercept covered 0.57 to 0.87 of the panels below its rate
#'   and 0.92 or more from it. The persistence \code{rho_ab} (coverage 1.00 at every rate) and the
#'   innovation scale \code{sigma_ab} (0.84 to 1.00) are reported at every
#'   rate, and so is \code{cab} (0.97 to 1.00). The draws remain in
#'   \code{fit$VC} and \code{fit$BETA}; \code{fit$events_per_actor_period} and
#'   \code{fit$events_per_actor} record the event rates. Supplying an effects
#'   prior (\code{prior$Sab0}, \code{eta0} or \code{etaab}) reports \code{va} and
#'   \code{vb} under that explicit prior, which the summary names.
#'   Count families keep reporting

#'   their variance components. The stored paths \code{a_dynamic} and
#'   \code{b_dynamic} contain the full level-plus-deviation effects.
#'   Static latent positions are centered for reporting, with the removed
#'   product components carried by the reported intercept and effects.
#'   Dynamic latent coordinates retain the coordinates drawn under their
#'   proper path prior. Compare fitted predictors and per-period products
#'   across chains; raw coordinates can differ through latent rotations.
#'   On a fit with an intercept and a positive rank whose positions move or that
#'   has a margin switched off (\code{rvar}, \code{cvar}, or \code{nvar} of a
#'   symmetric fit), other than an ordinal fit with data-induced cutpoints (whose
#'   rank likelihood identifies neither), the data identify the intercept only
#'   together with the average of \eqn{U_t G V_t'} (\eqn{G} the identity on a
#'   one-mode fit) over the cells of each period's actors, so the reported
#'   intercept carries that average (each period's own when both the intercept
#'   and the positions move, otherwise their mean over the panel's cells),
#'   \code{fit$UVPM} has it removed and \code{fit$UV_MEAN} holds it for each
#'   draw and period, while the coordinates and fitted values stay as drawn.
#' @param dynamic_rho logical. For directed unipartite normal models, give each
#' period its own residual covariance: the dyadic reciprocity \eqn{\rho_t} and
#' the error variance \eqn{\sigma^2_t} are estimated per period, each
#' \eqn{\sigma^2_t} under the inverse-gamma prior of the pooled variance,
#' instead of one pair for the whole panel. A period whose residuals are
#' smaller or larger than the others' then keeps its reciprocity at the
#' correlation of its own residuals. It requires
#' static latent positions (\code{dynamic_uv = FALSE}) and combines with
#' \code{dynamic_beta}, whose paths are filtered under each period's
#' \eqn{\rho_t} and \eqn{\sigma^2_t}. MCMC fits store
#' per-draw paths in \code{fit$RHO} and \code{fit$VE} (draws x periods), the
#' posterior mean paths in \code{fit$rho_path} and \code{fit$ve_path}, and
#' the per-draw means over the periods in \code{fit$VC[, "rho"]} and
#' \code{fit$VC[, "ve"]}. A period with no observed cell has no reciprocity or
#' error variance to report: its entries of \code{fit$RHO}, \code{fit$VE},
#' \code{fit$rho_path} and \code{fit$ve_path} are \code{NA}, and it is left out
#' of the means in \code{fit$VC}, of the convergence checks, of \code{as_draws()}
#' and \code{trace_plot()} and of \code{simulate()}.
#' This option is not supported with \code{method = "als"};
#' use a supported MCMC configuration for period-specific reciprocity.
#' Dynamic ALS fits use one pooled correlation, \code{fit$VC["rho"]}, and
#' report period-specific residual diagnostics in \code{fit$residual_rho_path}.
#' The legacy \code{fit$rho_path} field remains a diagnostic alias, labelled
#' by \code{fit$rho_path_role = "residual_diagnostic"}; it is not a fitted
#' covariance path. \code{als_start_vals()} uses the pooled ALS correlation,
#' including for legacy ALS objects. Default \code{FALSE}.
#' @param dynamic_uv_kind Character string selecting the transition model for
#' dynamic multiplicative latent positions when \code{dynamic_uv = TRUE}.
#' \code{"ar1"} uses Gaussian AR(1) drift, \code{"snap"} uses a mixture of
#' AR(1) drift and discontinuous reset transitions, and \code{"t"} uses
#' heavy-tailed Student-t innovations represented by local transition scales,
#' with (in the MCMC sampler) a Student-t first period of the same degrees of
#' freedom and the stationary scale (see Details).
#' On the MCMC path, \code{"snap"} is available for directed, bipartite and
#' symmetric fits and \code{"t"} for directed unipartite fits, at any rank
#' (the symmetric product's unit-variance coordinates do not hold their scale
#' under the scale-mixture transitions). A bipartite snap fit carries the resets
#' of its row and of its column actors, each with its own paths, under one
#' persistence, innovation scale and reset rate; a symmetric one carries one set
#' of unit-variance paths, so its linked reset scale is 1. Under \code{"snap"},
#' a reset lands on the stationary distribution of the position paths unless
#' \code{prior$snap_kappa} fixes its scale, and \code{rho_uv} and
#' \code{sigma_uv} are updated jointly with the latent reset indicators.
#' Each
#' actor's path is drawn by forward filtering and backward sampling given its
#' local scales or resets; under \code{"snap"} each period's reset indicator and
#' position are then drawn together, the position integrated out of the
#' indicator's odds, so a period change can pass between a reset and a drift
#' explanation; the local scales come from their gamma conditionals, \code{rho_uv}
#' with the variance of the paths integrated out, then that variance, and the reset
#' rate from its conditional (a beta on equally spaced periods, a slice step otherwise).
#' Every sweep a \code{"snap"} fit also proposes the sign change of all paths from
#' each period on (the products stay the same), accepted with that period's reset
#' indicators integrated out and followed by a fresh draw of them, so a chain passes
#' between a sign change at a period and resets of the actors there.
#' At every rank, \code{summary()}, \code{print()} and \code{trace_plot()}
#' report \code{rho_uv}, \code{sigma_uv} and the reset rate \code{pi_snap} of
#' a \code{"snap"} fit, and the two-chain check monitors them; at rank two or
#' more exact rotations and reflections of the paths from a period on (see
#' \code{prior$uv_split_move}) keep the orientations of the periods of a
#' directed fit aligned, and bipartite and
#' symmetric fits draw their own gauge given the resets. They report \code{rho_uv} and
#' \code{sigma_uv} of a \code{"t"} fit at every rank too, and the check
#' monitors them. A \code{"t"} chain starts from a dynamic ALS fit by default
#' (\code{prior$als_start}); that is a warm start only, and a chain started
#' cold reports and monitors them the same way.
#' Both kinds receive conditional sign updates that preserve the fitted
#' products and help chains explore alternative trajectory orientations.
#' With \code{method = "als"}, \code{"snap"} is refused. The ALS
#' \code{"t"} kind supports directed and symmetric normal, binary and
#' Poisson panels; bipartite Student ALS is refused.
#' A normal, binary or Poisson fit is fitted by the
#' dynamic empirical-Bayes estimator for \code{"ar1"} (Gaussian) and \code{"t"}
#' transitions (directed and undirected networks): the weights of the scale
#' mixture have a variational posterior, and the degrees of freedom are
#' \code{prior$t_nu} (default 4).
#' ALS Student-t dynamic UV fits attach the final local transition-weight
#' matrices as \code{fit$lambda_u} and \code{fit$lambda_v} (n x T, one in the
#' first period).
#' @param dynamic_beta logical, character, integer, or logical-vector flag
#' selecting which regression coefficients evolve over time via independent
#' AR(1) processes. Default FALSE keeps every coefficient static (the
#' historical behaviour). Accepted forms:
#' \itemize{
#'   \item \code{FALSE} / \code{NULL}: no coefficient is dynamic.
#'   \item \code{TRUE}: every coefficient is dynamic.
#'   \item character vector of block shortcuts (\code{"intercept"},
#'         \code{"dyad"}, \code{"row"}, \code{"col"}) or specific coefficient
#'         names from \code{colnames(BETA)} -- those become dynamic.
#'   \item integer vector: 1-based column indices into \code{colnames(BETA)}.
#'   \item logical vector of length \code{p}: per-coefficient mask.
#' }
#' Each dynamic-coefficient block (one per distinct intercept / dyad / row /
#' col label that has at least one dynamic coefficient) gets its own AR(1)
#' parameters \eqn{\rho_\beta} (truncated-Normal prior, default mean 0.8,
#' bounded between 0 and 0.999) and \eqn{\sigma_\beta^2} (inverse-Gamma
#' prior, default shape 2 with a scale set from the response scale, see
#' \code{prior}). The joint posterior over the time path \eqn{\beta_t}
#' is drawn conditional on the current static-block beta and on (a, b, U, V):
#' the paths of all dynamic coefficients and their long-run means in one joint
#' Gaussian draw.
#' A moving coefficient of a row or column covariate (a node covariate in a
#' symmetric fit) trades the same way with the effects of its margin and the
#' intercept, period by period under \code{dynamic_ab} and as a whole path
#' when the effects are fixed and the covariate does not change over the
#' periods; each sweep draws those steps jointly and exactly as well.
#' When the intercept or a nodal coefficient is dynamic, a sum-to-zero
#' contrast basis is applied to the additive-effect sampler to keep
#' \eqn{a_i + intercept_t} identified. Requires at least 2 time periods.
#' \code{dynamic_beta} composes with multiplicative latent factors
#' (\code{R} > 0) and additive random effects for every family, across
#' unipartite/bipartite and directed/symmetric panels and in combination
#' with \code{dynamic_ab} / \code{dynamic_uv}.
#' In a symmetric fit a moving node coefficient is one path on \eqn{x_i + x_j}
#' with the prior of a single moving coefficient, on the scale of the static node
#' coefficient and reported as \code{<name>_node}; the \eqn{\rho_\beta} and
#' \eqn{\sigma_\beta} of its block describe that path.
#' An AR(1) coefficient reverts to its own long-run mean \eqn{\mu_k}:
#' \deqn{\beta_{k,t} - \mu_k = \rho_\beta (\beta_{k,t-1} - \mu_k) + e_{k,t},
#'   \quad e_{k,t} \sim N(0, \sigma_\beta^2 \lambda_k),}
#' with the first period drawn from the stationary law
#' \eqn{N(\mu_k, \sigma_\beta^2 \lambda_k / (1 - \rho_\beta^2))}, where
#' \eqn{\lambda_k} is the innovation scale of the coefficient (one over the
#' mean square of its covariate). \eqn{\mu_k} has the prior the coefficient
#' has when static (see \code{g}): in a unipartite fit the marginal of the
#' panel prior on its column, with precision from
#' \code{sum_t(crossprod(X_t)) / (T g)} and free of \eqn{s^2}; in a bipartite
#' fit \eqn{N(0, g_k s^2)} with \eqn{g_k} the default \code{g} over the
#' mean square of the covariate column (\code{g} itself for the intercept or a
#' user-supplied \code{g}) and \eqn{s^2} the dyadic variance (one for the
#' probit and rank families). It is drawn from its Gaussian conditional given
#' the path and \eqn{(\rho_\beta, \sigma_\beta)}; the path is drawn given
#' \eqn{\mu_k}. \eqn{\rho_\beta} is therefore the persistence of the
#' coefficient's movement around its level, and an \eqn{h}-step forecast of the
#' coefficient reverts to \eqn{\mu_k} as \eqn{\rho_\beta^h}. The long-run
#' means are \code{fit$mu_beta} (posterior means) and \code{fit$MU_BETA}
#' (draws, one column per AR(1) coefficient); \code{print()}, \code{summary()},
#' \code{confint(fit, parm = "mu_beta")} and \code{trace_plot()} report them
#' and the convergence checks monitor them. Random-walk (\code{"rw1"}),
#' \code{"rw2"} and \code{"matern32"} paths have no long-run mean. An
#' \code{"rw2"} or \code{"matern32"} path is its first-period level, with the
#' prior of a static coefficient, plus its change since then: under
#' \code{"rw2"} the first increment is \eqn{N(0, \sigma_\beta^2 \lambda_k)}
#' and so is each second difference; under \code{"matern32"} the change is
#' that of a Matern 3/2 process with variance \eqn{\sigma_\beta^2 \lambda_k}
#' and length scale \code{prior$matern32_length_scale} (default
#' \eqn{\max(2, T/4)}). The tempered sampler carries the same laws, and an
#' \eqn{h}-step forecast draws the future periods from their conditional given
#' the fitted ones.
#' With a single dynamic coefficient block and small \eqn{T}, only
#' \eqn{T - 1} transitions inform its AR(1) persistence, so the data inform
#' \eqn{\rho_\beta} weakly and its posterior stays near the prior; the path
#' \code{BETA[, k, ]} is read separately from the hyperparameters, and
#' \code{\link{dynamic_beta_prior_summary}} shows the paths the prior implies.
#' The hyperparameters of each block (\eqn{\rho_\beta} and \eqn{\sigma_\beta},
#' and the pooled scale and persistence of \code{dynamic_beta_pool}) are drawn
#' from their exact conditionals given the path at every sweep (a draw costs
#' well under a millisecond). Earlier versions drew them every 20th sweep; on normal and
#' binary panels that left the scale and the persistence with 4 to 20 times
#' fewer effective draws (panels of 5 to 170 actors; at 170 actors 357 of 1,600
#' draws of the scale on a normal panel and 304 on a binary one, where every
#' sweep gives 1,599 and 1,335).
#' The persistence of each block is drawn with its
#' innovation variance integrated out, then the innovation variance.
#' With \code{method = "als"}, selected intercept, dyadic, row-node, and
#' column-node coefficients are supported on normal, binary, and Poisson panels,
#' including named panels where actors enter or exit. Dynamic ALS uses
#' period-specific \code{Xrow} and
#' \code{Xcol} values for every node coefficient, dynamic or static. The ALS estimator fits the same
#' long-run means (\code{fit$mu_beta}), as random effects under the static
#' coefficient prior, with Laplace standard errors in \code{fit$eb$mu_beta_se}.
#' \code{dynamic_beta} cannot name the intercept when \code{family = "ordinal"}.
#' Default FALSE.
#' @param dynamic_beta_kind character: state-space prior on the dynamic
#'   coefficient block(s). \code{"ar1"} (default) gives mean-reverting
#'   AR(1) with a truncated-Normal prior on \eqn{\rho_\beta}. \code{"rw1"}
#'   gives a random walk (\eqn{\rho_\beta} pinned at 1, no truncation),
#'   appropriate when you expect permanent drift with no mean reversion --
#'   e.g. trade-gravity coefficients in a permanently changing world economy.
#'   The alias \code{"random_walk"} is also accepted for \code{"rw1"}.
#'   When the stationarity warning in \code{summary(fit)} fires under the
#'   default AR(1), refit with \code{dynamic_beta_kind = "rw1"} for cleaner
#'   inference. Decision tree: \strong{mean-reverting?} AR(1).
#'   \strong{Permanent / unit-root drift?} RW1.
#'   \strong{Smooth with curvature?} \code{"rw2"} (second-order random walk).
#'   \strong{Smooth with a known length-scale?} \code{"matern32"} (Matern 3/2).
#'   On \code{method = "als"} the coefficient paths are \code{"ar1"},
#'   \code{"rw1"} or \code{"rw2"}, including the empirical-Bayes estimator;
#'   \code{"matern32"} is refused there and needs \code{method = "mcmc"}.
#' @param family character: one of "normal","binary","ordinal","poisson" - see
#' the details below
#' @param intercept logical: fit model with an intercept? An ordinal fit with data-induced
#' cutpoints has none, as its cutpoints take its place: \code{intercept = TRUE} leaves it out with a
#' warning.
#' @param symmetric logical: is the sociomatrix symmetric? A symmetric fit needs a
#'   symmetric \code{Y} in every period and symmetric \code{Xdyad} slices, as
#'   in \code{\link{ame}}: the regression term of a symmetric fit is
#'   symmetric, so an asymmetric slice is an error (class
#'   \code{lame_symmetric_xdyad}) that names the slice and the first period;
#'   so is it with \code{method = "als"}.
#'   Replace it by \code{(X + t(X)) / 2}. A value missing in one triangle of a
#'   slice is not an asymmetry: it is filled from the other triangle.
#' @param prior a list containing hyperparameters for the prior distributions.
#' Available options and their defaults:
#' \describe{
#'   \item{s20}{Fixed positive prior scale for the dyadic residual variance
#'         \eqn{v_e}. The prior has one degree of freedom. By default, normal
#'         fits use the variance of the observed responses, computed once before
#'         sampling; constant responses use their mean square, or 1 if all zero.
#'         Poisson fits use 1 on the latent log-rate scale. The resolved scale is
#'         reported as \code{fit$s2_prior_scale}. It is never recomputed from the
#'         current residuals. A supplied value overrides this default. The coefficient prior is controlled separately by \code{g}.}
#'   \item{uv_prior}{For \code{sampler = "tempered"}, \code{"hierarchical"}
#'   (default) or the explicitly different \code{"unit"} coordinate prior.
#'   This option is refused on the Gibbs route. See Details.}
#'   \item{Sab0}{Prior scale matrix for the additive-effects covariance. A 2x2
#'         matrix where Sab0\\[1,1\\] is the prior variance for row effects,
#'         Sab0\\[2,2\\] is the prior variance for column effects, and off-diagonals
#'         control correlation between row and column effects. The default
#'         is read from \code{Y}, in one-mode and two-mode fits alike: for
#'         \code{"normal"}, \code{diag(2)} times the mean of the variances of
#'         the centred row means and column means of \code{Y}; for
#'         \code{"binary"}, \code{diag(2)} times the same moment of the probit
#'         residual of the first period (\code{diag(2)} when that period holds
#'         one value only); for \code{"ordinal"}, \code{diag(2)} times the
#'         probit-moment scale of its scores. A \code{"poisson"} fit given no
#'         effects prior is centred at the effects covariance the fast route
#'         (\code{\link{lame_als}}) estimates for the same panel (\code{va},
#'         \code{cab}, \code{vb}; \code{va} and \code{vb} for a two-mode fit,
#'         \code{va} for a symmetric one), or at \code{diag(2)} times the
#'         variance of the centred log row and column rates where that fit
#'         fails; given only \code{eta0} or \code{etaab}, it takes that
#'         log-rate scale. See \code{\link{ame}} for the rationale. Pass
#'         \code{diag(2)} explicitly for a fixed unit-scale prior.}
#'   \item{eta0}{Prior degrees of freedom for the additive-effects covariance
#'         \eqn{\Sigma_{ab}} (default: round(4 \\* vdfmlt) for every
#'         \code{"binary"} fit, one-mode and two-mode,
#'         where vdfmlt is a probit-moment variance multiplier estimated from
#'         the first period of \code{Y} (round(4 + 3 \\* n/100)
#'         when that period holds one value only); 4 for an \code{"ordinal"}
#'         fit; 1 for a \code{"poisson"}
#'         fit given no effects prior (see \code{Sab0}); round(4 + 3 \\* n/100)
#'         otherwise, where n is the number of actors (of row actors in a
#'         two-mode fit)). Higher
#'         values impose stronger shrinkage of the
#'         row/column effects toward the prior scale. The multiplicative-effects
#'         static unipartite prior is the one of \code{\link{ame}}: an
#'         inverse-Wishart covariance with the degrees of freedom and the
#'         data-scaled \code{Suv0} of \code{kappa0} and \code{Suv0} in
#'         \code{\link{ame}}, read off every period of the panel (the static
#'         factors are shared by the periods). \code{Suv0} and
#'         \code{kappa0} apply to a directed one-mode network with static positions, in \code{\link{ame}} and here (a number for
#'         \code{Suv0} is read as that multiple of the identity). A network without that covariance refuses them with an
#'         error of class \code{"lame_prior_unused"}: a bipartite network (the interaction matrix carries the scale), a
#'         symmetric one (it has its own position prior), moving positions (AR(1) paths) and \code{R = 0}.}
#'   \item{etaab}{Prior degrees of freedom for covariance of additive effects
#'         (default: the value of \code{eta0}; when both are given, \code{etaab} is
#'         the one used). Controls shrinkage of row/column random effects.}
#'   \item{ab_min_observed}{Observation count used to shrink sparse actor
#'         initial values (default: max(10, T)). Subsequent actor updates use
#'         the specified Gaussian prior without deterministic shrinkage.}
#'   \item{rho_uv_mean}{For dynamic_uv=TRUE: Prior mean of the persistence
#'         \eqn{\rho_{uv}} of the latent positions, a normal prior truncated to
#'         (-0.99, 0.99), or to [0, 0.99) when a gap of \code{time_index} is not an
#'         integer (the persistence is per unit of \code{time_index}). Default 0.7 on the MCMC path for every family, kind and
#'         mode (the dynamic ALS estimator keeps 0.5 for Gaussian bipartite AR(1)
#'         fits and 0.9 otherwise). Values close to 1 indicate high persistence.}
#'   \item{rho_uv_sd}{For dynamic_uv=TRUE: Prior SD of \eqn{\rho_{uv}}. Default 0.3
#'         on the MCMC path (the ALS estimator keeps 0.2 and 0.1). A setting of
#'         either is used as given and the other keeps its default, so a fit that
#'         sets both is unchanged by the default. The data see
#'         \eqn{|\rho_{uv}|} only (see \code{uv_split_move}) and the draws are
#'         stored with \eqn{\rho_{uv} \ge 0}, so the prior acts through its mass
#'         folded onto [0, 0.99). The default comes from a simulation study
#'         (AR(1) positions at rank two, 20 and 40 actors, 4, 6 and 10 periods, true
#'         persistence 0.3, 0.6 and 0.9, normal, binary and Poisson responses, the
#'         three kinds and the three modes; 522 panels, the posterior under each
#'         candidate prior reweighted from one fit under a nearly flat prior). Under
#'         the former default N(0.9, 0.1) the 90 percent intervals covered a true 0.3,
#'         0.6 and 0.9 in 11, 51 and 82 percent of the panels (mean standardised bias
#'         +5.3, +1.6 and -0.2 posterior sd); under N(0.7, 0.3) they cover in 90, 88
#'         and 80 percent (+0.36, +0.22 and -0.22). Flatter priors (N(0.5, 0.5), a
#'         uniform, a Beta(9, 2) on \eqn{(\rho + 1)/2}) did no better and priors whose
#'         sd shrinks with the Fisher information of the panel did worse; the former
#'         Gaussian bipartite N(0.5, 0.2) pulled a persistence of 0.9 down without
#'         helping at 0.3. The low coverage of a true 0.9 in binary and Poisson
#'         panels that this study left came from the prior on the innovation
#'         variance (see \code{uv_var_shape}). Under the \code{"t"} kind, whose
#'         first period has the tail of its transitions, directed panels of
#'         Gaussian AR(1) paths (20 actors, 6 periods, 24 panels per family and
#'         persistence) are covered in 85, 86 and 86 percent at a true 0.3, 0.6
#'         and 0.9 (mean standardised bias +0.50, -0.18 and +0.13); with a
#'         Gaussian first period and the inverse gamma on \eqn{\sigma_{uv}^2}
#'         they were covered in 79, 92 and 68 percent (+0.68, +0.18 and +0.20).
#'         Directed Poisson panels at a true 0.3 are the low cell: on the 24
#'         panels of that study (20 actors, 6 periods) the \code{"t"} kind
#'         covers 67 percent (+1.24) and \code{"ar1"} 75 percent (+0.92). The
#'         panels' own paths place the persistence +0.25 sd above the average
#'         panel and the prior adds +0.4 sd (a nearly flat prior gives +0.85),
#'         and the heavy-tailed transitions read the estimation noise of weakly
#'         identified count positions as innovations: \eqn{\rho_{uv}} sits 0.031
#'         higher than under \code{"ar1"} on the same panels (0.002 with
#'         \code{prior$t_nu = 50}, 0.045 over 12 periods, where the
#'         \code{"t"} kind covers 75 percent at +1.10 against \code{"ar1"}'s 75
#'         percent at +0.31, and 0.010 with 40 actors, where it covers 83 percent
#'         at +0.33). On Poisson panels whose paths have Student-t transitions,
#'         the kind's own model, it covers a true 0.3 in 92 percent of 24 panels
#'         at 6 periods (+0.14) and in all 12 at 12 periods (-0.11).}
#'   \item{uv_var_shape}{For dynamic_uv=TRUE: shape of the inverse-gamma prior on the
#'         stationary variance \eqn{w = \sigma_{uv}^2 / (1 - \rho_{uv}^2)} of a
#'         latent coordinate path, independent of \eqn{\rho_{uv}} (default 2). Given
#'         \eqn{\rho_{uv}} it is the inverse gamma with scale
#'         \code{uv_var_scale} \eqn{\times (1 - \rho_{uv}^2)} on the innovation
#'         variance, so the innovations shrink with the persistence. It is the
#'         default unless \code{sigma_uv_shape} or \code{sigma_uv_scale} is set;
#'         setting both kinds is an error. The default comes
#'         from a simulation study (AR(1) positions at rank two, directed and
#'         bipartite, normal, binary and Poisson, 20 actors over 4 and 10
#'         periods and 40 actors over 4, true persistence 0.3, 0.6 and 0.9, and
#'         the \code{"t"} and \code{"snap"} kinds on directed binary and Poisson
#'         panels; 336 panels, every candidate reweighted from one fit under a
#'         nearly flat prior). The former default, an inverse gamma IG(2, b) on
#'         \eqn{\sigma_{uv}^2}, pulls a persistent path toward a lower
#'         \eqn{\rho_{uv}}: given the stationary variance, which the data fix,
#'         its density in \eqn{\rho_{uv}} falls as \eqn{\exp(-b / (w (1 -
#'         \rho_{uv}^2)))}. Its 90 percent intervals covered a true 0.9 in 76
#'         percent of the panels (mean standardised bias -0.84 posterior sd; 62
#'         percent and -1.7 for directed Poisson panels, 75 percent and -0.9 for
#'         binary ones), and removing or halving \code{uv_var_cap} changed
#'         nothing, since the stationary variance never came near it. Under the
#'         default the intervals cover a true 0.3, 0.6 and 0.9 in 96, 90 and 86
#'         percent of the panels (+0.23, +0.16 and -0.18), directed binary 0.9 in
#'         92 percent and directed Poisson 0.9 in 85 percent of the AR(1) and
#'         snap panels (+0.16). Inverse gammas of shape 1, 1.5 and 3, scales from
#'         0.1 b to 2 b, half-t and flat priors on \eqn{w} did as well within
#'         Monte Carlo error, and a scale of b / 2 gave the best coverage of
#'         directed Poisson panels; inverse gammas on \eqn{\sigma_{uv}^2} with
#'         smaller scales or a half-Cauchy on \eqn{\sigma_{uv}} moved the
#'         persistence at 0.3 and 0.6 up by about 0.1 posterior sd. With this
#'         prior the posterior allows the small innovation variances of
#'         persistent paths, which the conditional draws of the paths and of
#'         \eqn{(\rho_{uv}, w)} cross slowly, so \eqn{\rho_{uv}} is drawn
#'         with \eqn{w} integrated out, then \eqn{w}. On the release sweep's dynamic
#'         positions cells the two-chain check then extends the chains as often
#'         as under the former prior (1.22 against 1.23 extensions a fit over 144 fits, none
#'         refused).}
#'   \item{uv_var_scale}{For dynamic_uv=TRUE: scale of that prior. Default b / 2,
#'         where b is 1 and, for the normal family of a directed unipartite
#'         network, the typical size of the additive effects (the scale of the
#'         factor prior above), so the prior is the same for a response measured
#'         in other units; the positions
#'         of a bipartite or undirected network are unit free, the interaction
#'         matrix and the weights carrying the unit. Symmetric fits draw neither
#'         variance: their coordinate paths have unit stationary variance, so the
#'         innovation SD is \eqn{\sqrt{1 - \rho_{uv}^2}} and the diagonal
#'         \code{L} of the product carries the scale.}
#'   \item{sigma_uv_shape}{For dynamic_uv=TRUE: shape of an inverse-gamma prior on
#'         the innovation variance \eqn{\sigma_{uv}^2} itself, used instead of the
#'         stationary-variance prior when this or \code{sigma_uv_scale} is set
#'         (the other then defaults to 2 for the shape and to b for the scale).
#'         Fits and checkpoints written
#'         with these settings, including those of lame 1.4.1 and earlier, whose
#'         default this was, are unchanged.}
#'   \item{sigma_uv_scale}{For dynamic_uv=TRUE: scale of that inverse-gamma prior
#'         on \eqn{\sigma_{uv}^2}.}
#'   \item{uv_max_abs}{For dynamic_uv=TRUE: absolute bound on each free
#'         latent coordinate. Each actor-vector conditional rejects proposals
#'         outside this joint prior support. Default 8 for the binary and ordinal
#'         families and 50 for normal and Poisson families (the
#'         bound of a unipartite normal fit is multiplied by the square root of
#'         \code{sd(Y)}: its coordinates carry the square root of the unit of the
#'         response).
#'         Set to \code{Inf} to remove the restriction. A finite bound changes
#'         the prior; no deterministic coordinate normalization is applied.
#'         The box is part of the prior on the scale of the positions, which
#'         the data do not fix in a bipartite fit (the interaction matrix
#'         carries it) and which \code{uv_var_cap} already limits: on the
#'         validation panels (50 actors, 5 periods; bipartite 40 by 30) the
#'         largest coordinate drawn under the default box was 7.8 (the box is
#'         8 on the probit scale) and 6.9 with the box removed, a proposal
#'         fell outside it in at most 1 of 10000 sweeps, and the coefficients,
#'         variance components, fitted values and posterior mean of the product
#'         \eqn{U G V'} with and without the box differed by about as much as
#'         two chains of the same fit do (at most 0.0014 root-mean-square for
#'         the product, and none for the Poisson panels, where no
#'         proposal came near the box). It matters when a fit separates the data:
#'         without it the product runs away.}
#'   \item{G_max}{For bipartite fits with a static interaction matrix: absolute
#'         bound on entries of \eqn{G}. A joint Gaussian conditional proposal
#'         outside the bound is rejected. Default 20 for the binary and ordinal
#'         families with dynamic_uv=TRUE and 100 otherwise
#'         (multiplied by \code{sd(Y)} for the normal family: the interaction
#'         matrix carries the unit of the response).
#'         Set to \code{Inf} to remove this prior restriction. On the
#'         validation panels the largest entry drawn was 2.7, a tenth of the
#'         default bound, and no proposal fell outside it.}
#'   \item{sigma_uv_max}{For dynamic_uv=TRUE: rail on the innovation SD of
#'         the latent coordinate paths. Default 10 for bipartite fits, where
#'         \eqn{G} absorbs the scale, and none for unipartite fits. On the
#'         validation panels the posterior of the innovation SD stayed below
#'         1.4, a seventh of the rail. On a symmetric fit it bounds the innovation
#'         SD of the unit-variance paths, \eqn{\sqrt{1 - \rho_{uv}^2}} (the
#'         reported \code{sigma_uv}), so that a value below one keeps
#'         \code{|rho_uv|} at or above \code{sqrt(1 - sigma_uv_max^2)}.}
#'   \item{uv_var_cap}{For dynamic_uv=TRUE: bound on the stationary variance
#'   of a latent coordinate path. This is joint prior support for
#'   \code{sigma_uv} and \code{rho_uv}; both updates respect it.
#'   A finite cap also constrains the residual-variance update for normal
#'   responses. The bound is a multiple of
#'   the observation variance for the normal family and absolute on the
#'   latent scale otherwise: the binary and ordinal families fix
#'   that variance at one, and for the Poisson family the latent scale is
#'   the log rate, whose overdispersion variance does not enter.
#'   Default 4 for the binary,
#'   Poisson and ordinal families and \code{Inf} for the normal
#'   family. In a bipartite fit the interaction matrix carries the scale of the
#'   paths and the data do not identify it, so the posterior of the stationary
#'   variance lies against this bound (within 10 percent of the default in 29
#'   percent of the sweeps of the validation panel, against none in the
#'   unipartite ones; without the bound its 1st to 99th percentiles run from 3
#'   to 76). Between a cap of 4, a cap of 16 and none the coefficients and the
#'   variance components of the validation fit moved by at most 1.2 percent,
#'   while \code{rho_uv}, \code{sigma_uv} and the norms of \code{U} and
#'   \code{V} follow the cap: read a bipartite fit through the product
#'   \eqn{U G V'}, not through its factors. For the binary and ordinal families \code{uv_max_abs}
#'   also defaults to 8 and \code{G_max} to 20 rather than 50 and 100, so that
#'   once a fit separates the data the product \eqn{U G V'} is bounded on the
#'   latent scale instead of running away.}
#'   \item{uv_split_move}{Exact draws along the directions of the latent positions that
#'   leave the product, so the likelihood, unchanged (default \code{TRUE}).
#'   For static directed positions (\code{R > 0}): the split of the scale between the
#'   two factors. Multiplying \eqn{U} by \eqn{c} and \eqn{V} by \eqn{1/c}
#'   leaves the product unchanged; with the covariance of the rows
#'   integrated out the factors have a matrix-t prior, and \eqn{\log c} is drawn from
#'   its density along the orbit by a slice step. The conditional draws of the sweep
#'   moved the split by a few percent per sweep against a posterior sd of 0.2 to 0.5
#'   (24 to 54 effective draws of 1,600 in the static directed cells of the acceptance
#'   sweep, 4 on a 170-actor ordinal panel); the coordinates of the actors the data say
#'   little about, and their products, followed it. At \eqn{R \ge 2}
#'   the rest of the gauge \eqn{U \to UA}, \eqn{V \to VA^{-T}} follows under the same
#'   prior: one slice step for the scale of each column and one for each shear
#'   \eqn{A = I + h e_k e_l'}, which together reach every \eqn{A} of positive
#'   determinant; without them the stretch of \eqn{A} kept an autocorrelation of 0.9
#'   at lag 20 sweeps and the two-chain check refused a \code{dynamic_rho} fit on the
#'   split. Static symmetric factors split each column of \eqn{U} against its
#'   eigen-weight. The two-chain check monitors the split of directed and symmetric
#'   fits (\eqn{V = UL} for the latter, named \code{uv_split}).
#'   For moving positions (\code{dynamic_uv = TRUE}), at every sweep: the move between
#'   \eqn{\rho_{uv}} and its mirror image (changing the sign of \eqn{\rho_{uv}} together
#'   with the sign of every position in every second period leaves each product and the
#'   AR(1) prior of the paths, so only the prior of \eqn{\rho_{uv}} tells the two states
#'   apart and the move is accepted on its ratio), and the gauge of the paths from each
#'   period on: for directed fits an orthogonal map (a rotation or a reflection) of each
#'   coordinate plane, for bipartite fits the reflections along the singular
#'   directions of \eqn{G}, and for symmetric fits the sign of each coordinate, each
#'   drawn from its exact conditional, which only the transition into that period
#'   sees. The conditional draws of the paths cannot reach these states.
#'   Also at every sweep, the split of scale between the paths, drawn exactly
#'   under their AR(1) prior: for directed fits \eqn{U_t \to U_t A}, \eqn{V_t \to V_t A^{-T}}
#'   in every period together, then each period alone, then (at \eqn{R \ge 2}) the
#'   scale of each column and each shear, then on each tail of periods (every period
#'   from a given one on) the scale of each column and (at \eqn{R \ge 2}) each shear,
#'   which the transition into the tail also sees; for symmetric fits each coordinate's
#'   scale against its eigen-weight (\eqn{U_r \to c U_r}, \eqn{L_r \to L_r / c^2}).
#'   Since the data see \eqn{|\rho_{uv}|} only, every
#'   stored draw is kept in the gauge \eqn{\rho_{uv} \ge 0}: a draw taken at negative
#'   \eqn{\rho_{uv}} is stored as its mirror (the same likelihood and path prior), so
#'   \code{fit$rho_uv}, \code{fit$U_draws} and \code{fit$V_draws}, the forecast states,
#'   the two-chain check and \code{trace_plot()} all see one gauge; the sampler itself
#'   goes on from its state, and \code{fit$start_vals} holds that state.
#'   Recorded in \code{fit$uv_split_move} (visits, and visits that moved the split
#'   or the gauge). \code{FALSE} omits these draws.}
#'   \item{rho_ab_mean}{For dynamic_ab=TRUE: Prior mean for additive effects AR(1)
#'         parameter (default: 0.8). Controls temporal smoothness of sender/receiver effects.}
#'   \item{rho_ab_sd}{For dynamic_ab=TRUE: Prior SD for additive effects AR(1)
#'         parameter (default: 0.15).}
#'   \item{sigma_ab_shape}{For dynamic_ab=TRUE: Shape parameter for inverse-gamma
#'         prior on additive effects innovation variance (default: 2).}
#'   \item{sigma_ab_scale}{For dynamic_ab=TRUE: scale parameter of the
#'   inverse-gamma prior on the innovation variance of the effect deviations.
#'   It is set once before sampling to the prior mean of
#'   \code{Sab} (that is \code{etaab * Sab0 / (etaab - 3)}, the mean of the
#'   inverse Wishart the covariance is drawn from) times
#'   \code{1 - rho_ab_mean^2}, so that a priori the stationary variance of an
#'   actor's deviation path matches the variance of the levels and per-period
#'   deviations are still pulled toward the actor's level unless the data
#'   insist; it is reported as \code{fit$sigma_ab_prior_scale}. This is a
#'   prior-scale convention. Because
#'   it is read off the
#'   prior of the additive-effect covariance rather than its current
#'   draw, it still follows the scale of the outcome while leaving the
#'   \code{sigma_ab} and \code{Sab} draws as conditionals of one joint
#'   density. Set a value to override it.}
#'   \item{ab_var_cap}{For dynamic_ab=TRUE: optional bound on the stationary
#'   variance of an additive-effect path, in the same units as
#'   \code{uv_var_cap}; the innovation scale is then drawn so that
#'   \code{sigma_ab^2 / (1 - rho_ab^2)} stays at or below it. Default
#'   \code{Inf} (no bound). For the normal family it is a multiple of the
#'   observation variance (with \code{dynamic_rho}, of the mean of the
#'   period variances). Set it, for example to 4, only when the additive
#'   effects themselves are running away; on a near-separable panel a bound
#'   here pushes the separation into the interaction matrix instead.}
#'   \item{binary_scale_move}{For \code{"binary"} fits (every mode, not with
#'   \code{dynamic_rho}, nor in a directed fit with both \code{dynamic_ab} and moving latent positions): draw the factor by which the coefficients and the
#'   additive effects with their paths (and the interaction matrix of a bipartite fit with latent positions) are multiplied, exactly and with the latent array
#'   integrated out, every \code{binary_scale_every} sweeps (default
#'   \code{TRUE}); \code{FALSE} omits it. See Details.}
#'   \item{binary_scale_every}{For \code{"binary"} fits: number of sweeps between
#'   draws of that factor (default 5).}
#'   \item{chain_extensions}{Number of times the chains are continued while the
#'   drift check or the between-chain check flags them (a drifting chain, an R-hat
#'   above its threshold, or a series with too few effective draws to compare the
#'   chains; default 3). Chains that still drift or disagree after the last
#'   extension are returned with a warning of class \code{lame_chain_unsettled}
#'   and \code{fit$auto_extend$settled = FALSE};
#'   chains still too short to compare are returned with a warning of class
#'   \code{lame_chain_not_compared} and \code{fit$auto_extend$settled = FALSE}; 0 decides on the first block. An extension is
#'   a block of \code{nscan} sweeps, longer when series are short of effective
#'   draws (see the convergence policy).}
#'   \item{ordinal_scale_move}{For \code{"ordinal"} fits (unipartite and
#'   bipartite, static or dynamic coefficients and effects): draw, at every
#'   sweep, the scale of the whole state (the coefficients, the static additive
#'   effects and the latent array together, with the free cutpoints of
#'   \code{ordinal_cutpoints = "explicit"}) and, with the default data-induced
#'   cutpoints, the shift and the scale of the latent array of each period alone,
#'   each exactly along a transformation that keeps every rank (default
#'   \code{TRUE}); \code{FALSE} omits them. See Details.}
#'   \item{als_start}{For directed unipartite \code{dynamic_uv} fits of the
#'   \code{"ar1"} or \code{"t"} kind (normal, Poisson, binary or ordinal outcome):
#'   start the chain from a dynamic AR(1) ALS fit of the same model (default
#'   \code{TRUE}; see Details).
#'   \code{FALSE} keeps the cold start.}
#'   \item{snap_kappa}{For \code{dynamic_uv_kind = "snap"}: the sd of the
#'   position a reset lands on. Unset (the default), a reset is a fresh draw
#'   from the stationary distribution of the position paths,
#'   \eqn{\kappa^2 = \sigma_{uv}^2 / (1 - \rho_{uv}^2)}, recomputed every sweep,
#'   and the reset positions enter the \code{rho_uv} and \code{sigma_uv}
#'   draws as stationary draws. A positive number fixes the scale. A fixed
#'   scale well above the positions' spread makes a reset implausible for any
#'   ordinary jump; choose this scale in the units of the latent coordinates
#'   (the unit-variance paths of a symmetric fit, whose linked scale is 1).}
#'   \item{rho_beta_mean}{For dynamic_beta: Prior mean for the per-block AR(1)
#'         parameter on time-varying regression coefficients
#'         (default: 0.8). Closer to 1 = smoother evolution.}
#'   \item{rho_beta_sd}{For dynamic_beta: Prior SD for the per-block AR(1)
#'         parameter (default: 0.15).}
#'   \item{rho_beta_lower}{For dynamic_beta: Lower truncation bound on the
#'         AR(1) parameter (default: 0). Pass a negative value to allow
#'         negative autoregression.}
#'   \item{rho_beta_upper}{For dynamic_beta: Upper truncation bound (default:
#'         0.999). Closer to 1 admits near-unit-root behaviour.}
#'   \item{sigma_beta_shape}{For dynamic_beta: shape parameter of the
#'         inverse-Gamma prior on the per-block innovation variance
#'         (default: 2). The conditional combines this proper prior with the
#'         coefficient path's quadratic form and effective dimension under
#'         its selected temporal law. With few transitions informing a
#'         coefficient block the posterior of the innovation variance stays
#'         near this prior.}
#'   \item{sigma_beta_scale}{For dynamic_beta: scale parameter of the
#'         inverse-Gamma prior on the per-block innovation variance. It is set
#'         once before sampling from the response scale: the innovation
#'         covariance of the coefficient path is
#'         \code{sigma_beta^2 Lambda} with \code{Lambda} the g-prior scale
#'         matrix, so \code{sigma_beta} is the per-period innovation sd of a
#'         covariate's contribution to the linear predictor in the units of
#'         the response. The default prior mean innovation variance is
#'         0.04 times the residual variance (the variance of the two-way
#'         centred outcome for the normal and poisson families, 1 for the
#'         probit and rank families, whose latent scale is fixed). It is
#'         reported as \code{fit$sigma_beta_prior_scale}. Set a value to
#'         override it.}
#'   \item{sigma_beta_init}{For dynamic_beta: Initial value of the per-block
#'         innovation standard deviation (default: 0.25; \code{0.25 * sd(Y)} for
#'         the normal family). Affects mixing, not
#'         the stationary distribution.}
#'   \item{beta0_mean}{For an RW1 path (a coefficient with
#'         \code{dynamic_beta_kind = "rw1"}, or the intercept path that
#'         \code{dynamic_ab} adds when the kind is \code{"ar1"} or \code{"rw1"}):
#'         mean of the Gaussian prior on its first period (default: 0), one number.
#'         An AR(1) path starts from its stationary law around its long-run mean,
#'         whose prior is that of a static coefficient (see \code{dynamic_beta}),
#'         and the level of an RW2 or Matern 3/2 path has that prior too, so a fit
#'         without an RW1 path refuses \code{beta0_mean} and \code{beta0_var} with
#'         an error of class \code{"lame_prior_unused"}.}
#'   \item{beta0_var}{For an RW1 path: variance of the Gaussian prior on its
#'         first period (default: 10; \code{10 * var(Y)} for the normal family, in
#'         the unit of the response), one positive number. This prior is independent
#'         of the sampled evolution parameters.}
#' }
#' Common usage: prior = list(Sab0 = diag(c(1, 1)), eta0 = 10) for stronger
#' shrinkage, or prior = list(rho_uv_mean = 0.95) for higher temporal persistence,
#' or prior = list(rho_beta_mean = 0.95, sigma_beta_scale = 0.01) for very smooth
#' time-varying coefficients with tight innovations.
#' With \code{method = "als"} a prior entry the fast route does not read is an error of class
#' \code{"lame_prior_unused"}: a static fit reads only \code{s20} (normal and Poisson); a dynamic fit reads
#' \code{Sab0}, \code{eta0}, \code{etaab}, \code{s20} (normal and Poisson) and the entries of the parts that move
#' (\code{rho_ab_*}, \code{sigma_ab_*}; \code{rho_uv_*}, \code{sigma_uv_*}, \code{t_nu}; \code{sigma_beta_*},
#' \code{rho_beta_*} of an AR(1) path and \code{beta0_var} of an RW1 path).
#' @param g optional scalar or vector for g-prior on regression coefficients.
#' Default is \code{n^2}, where \code{n} is the number of actors (\code{nA} for a
#' bipartite fit). The prior of the normal family scales with the response, for
#' every unit of \code{Y}. The static coefficients of a unipartite fit have the
#' panel prior with precision \code{sum_t(crossprod(X_t)) / (T g)}, whatever the
#' residual variance, and take \code{g = n^2 * var(Y)} (\code{n^2} where the
#' link fixes the scale); when other coefficients have paths (\code{dynamic_beta},
#' or the intercept path that \code{dynamic_ab} adds), the static ones keep the
#' marginal of that same prior, so the prior of a static slope does not depend
#' on whether another coefficient moves. The coefficients of a bipartite fit
#' have the prior \code{N(0, g s2)}, whose \code{s2} already carries the unit,
#' and take \code{n^2} divided, for a slope, by the mean square of its
#' covariate, with or without paths. In both modes the unit of a covariate only
#' rescales its coefficient. The g-prior
#' controls the variance of regression coefficients: larger values allow for
#' larger coefficient values. Can be a vector of length p for parameter-specific
#' control. The default is a unit-information prior on the scale of a
#' unit-variance Gaussian response. In a binary model a cell carries about a
#' tenth of that information, so the default acts like about ten cells. On sparse
#' or weak data it stabilises the coefficients and holds separated ones finite;
#' when the signal is very strong it pulls slopes toward zero by about ten cells
#' over the number of observed cells, 1 to 2 percent on networks of 500 to 1,000
#' cells. A larger \code{g} weakens the prior. In a unipartite fit \code{lame()}
#' gives the intercept the same unit information, while \code{ame()} leaves it
#' nearly flat, so the two can differ on a covariate collinear with the intercept.
#' @param seed random seed for the MCMC sampler (default 6886). The sampler
#'   is seeded internally with this value, so results are reproducible by
#'   default and an external \code{set.seed()} call has \emph{no} effect on
#'   the chain -- pass a different \code{seed} here to vary the draws (e.g.
#'   when running multiple chains). The caller's \code{.Random.seed} is
#'   restored on exit, so fitting never perturbs your RNG stream.
#'   Changing \code{nscan} or \code{burn} changes the whole chain, not only
#'   its length, because the sweep permutations are drawn up front; to
#'   lengthen a finished chain use \code{\link{lame_resume}}.
#' @param nscan number of iterations of the Markov chain (beyond burn-in)
#' @param burn burn in for the Markov chain
#' @param odens output density for the Markov chain
#' @param chains integer: the number of independently seeded chains (default 2,
#'   or \code{getOption("lame.chains")}). Chain \eqn{k} runs with seed
#'   \code{seed + 1000 * (k - 1)}. With \code{chains > 1} the chains are checked,
#'   compared and pooled (see the convergence policy); \code{chains = 1} runs one
#'   chain and the drift check only. ALS fits run one chain.
#' @param cores integer or \code{NULL}: workers for the chains. The chains run
#'   forked on Unix, at most one worker per chain; \code{NULL} uses
#'   \code{getOption("lame.cores")} if set and otherwise all cores but one.
#'   Windows runs the chains one after the other. A chain samples on up to 4
#'   threads once its network has 10000 cells (its share of the free cores while
#'   chains run at once); \code{options(lame.cores = k)} caps chains and threads
#'   together at \code{k}, and while \code{R CMD check} runs (2 cores) or
#'   \code{OMP_THREAD_LIMIT} is a positive whole number the package stays within
#'   that limit. Inside a forked process (\code{parallel::mclapply()}) the chains
#'   run one after the other on one thread.
#' @param plot logical: plot the results when the run ends?
#' @param verbose logical: print progress while running? Default FALSE.
#'   A dynamic fit with \code{method = "als"} names each stage as it starts
#'   (the start fit, the position-scale search and its polish), prints a line
#'   every 25 passes (the pass count and budget, the stage, the inner fit, the
#'   largest scaled residual, the objective and the elapsed time), and closes
#'   with the passes and inner fits of the whole fit.
#' @param method character: \code{"mcmc"} (default, the Bayesian MCMC fit) or
#'   \code{"als"} (the fast, MCMC-free empirical-Bayes fit, which reports a
#'   standard error for every estimate). With no dynamic
#'   arguments, \code{method = "als"} uses the pooled-static
#'   \code{\link{lame_als}} estimator; when that fit keeps fewer multiplicative
#'   dimensions than \code{R} it says so with a warning of class
#'   \code{"lame_als_retirement"} (for a binary panel, that a weaker product may
#'   remain, which \code{method = "mcmc"} resolves). Both methods return named actors
#'   sorted by name. For normal, binary,
#'   and Poisson panels, \code{method = "als"} also supports a dynamic
#'   empirical-Bayes estimator (see the section \emph{Dynamic fast fits}) for
#'   \code{dynamic_ab}, selected
#'   \code{dynamic_beta}, smooth AR(1) \code{dynamic_uv} in directed,
#'   symmetric, and bipartite panels, and
#'   Student-t \code{dynamic_uv} in directed and symmetric panels (bipartite
#'   t requests are refused).
#'   \code{dynamic_uv_kind = "snap"} is refused on this route (use
#'   \code{method = "mcmc"}). On the dynamic route
#'   \code{rho_ab}, \code{sigma_ab}, \code{rho_uv}, \code{sigma_uv},
#'   \code{rho_beta} and \code{sigma_beta} are set under the
#'   hyperpriors of \code{lame()} (the variance components and persistences by
#'   EM, the stationary variance of moving positions by a profile of the
#'   marginal objective). The fit can seed a
#'   warm-started MCMC run via \code{\link{als_start_vals}}. Under
#'   \code{dynamic_ab} the reported \code{VC} entries \code{va} and \code{vb}
#'   are the variances of the actor \emph{levels}, as in an MCMC fit, estimated
#'   by EM (\code{fit$eb$sab}).
#'   The dense algebra of the dynamic route runs on the threads of
#'   \code{options(lame.als_threads)}; its results do not depend on them.
#'   Node covariates enter with their values in each period, as in an MCMC fit,
#'   and their coefficients are prior means of the effects, as in
#'   \code{\link{lame_als}}; a node coefficient selected by \code{dynamic_beta}
#'   moves over the periods. Named changing-composition
#'   panels are aligned to the union actor set; the fit treats an absent
#'   actor-period as a free AR state. Posterior draws and
#'   the ordinal family
#'   are not handled by the ALS routes. Dynamic ALS prediction evaluates
#'   the fitted periods, optionally with replacement dyadic covariates;
#'   \code{predict(fit, h = ...)} forecasting is not implemented and a
#'   positive horizon is refused.
#'   With \code{method = "als"}, a binary network whose observed density \eqn{d} has
#'   \eqn{\min(d, 1 - d) < 0.20} (ties among the observed cells, the diagonal of a one-mode network left out,
#'   pooled over periods) is fitted with a warning: there the sampler is the better choice.
#' @param als_stability character (only used when \code{method = "als"} and a
#'   dynamic ALS path is selected): \code{"none"} (default), \code{"quick"}, or
#'   \code{"validation"}. The non-\code{"none"} presets rerun the dynamic ALS
#'   fit from jittered starts and attach \code{fit$stability}, which reports
#'   fitted-surface and coefficient-path differences across starts.
#' @param als_max_iter positive integer (only used when \code{method = "als"}):
#'   maximum iterations for the selected ALS solver. Default \code{1000}.
#'   A dynamic fit runs several reweighting loops (a start fit, the inner
#'   fits of a position-scale search and a polish); each takes at most
#'   \code{als_max_iter} passes, and the whole fit at most
#'   \code{20 * als_max_iter}. A binary fit with \code{R = 0} of a
#'   117-actor, 27-period panel takes about 100 passes and one with moving
#'   rank-2 positions about 2,000, so the budget bounds the worst case only.
#'   On both routes a fit that has not met its convergence criterion is
#'   returned at its last iterate with a warning of class
#'   \code{"lame_als_unsettled"}: a dynamic fit when a loop or the budget runs
#'   out, with the stage, the passes used and the remedy (the record is
#'   \code{fit$eb$unsettled}; \code{fit$eb$passes} holds the passes and inner
#'   fits of every dynamic fit), and a static fit when its iteration limit runs
#'   out; a static fit is refused (class \code{"lame_als_convergence"}) only
#'   when its estimates and standard errors cannot be formed at its last
#'   iterate (see \code{max_iter} in \code{\link{ame_als}}).
#' @param als_tol optional positive scalar (only used when
#'   \code{method = "als"}): convergence tolerance for the ALS objective and
#'   fitted values. \code{NULL} keeps each ALS estimator's built-in default.
#'   The dynamic empirical-Bayes estimator stops when every block's scaled
#'   score is below \code{sqrt(als_tol)} and, for moving positions, the
#'   objective has settled to within \code{als_tol} deviance units of the fixed
#'   point; for a Poisson fit the estimated distance of the noise variance
#'   \code{ve} to the limit of its iteration must be below the threshold as
#'   well.
#' @param als_lowrank_method optional character: inner solver for the
#'   low-rank factor block of the dynamic fast fit that seeds the warm start
#'   of a \code{dynamic_uv} chain (see Details), \code{"mm"}, \code{"als"}, or
#'   \code{"hybrid"}. \code{NULL} (default) keeps \code{"hybrid"}. With
#'   \code{method = "als"} the dynamic empirical-Bayes estimator solves the
#'   factors jointly with the other effects by Gauss-Newton and warns that the
#'   argument does not apply; the static fast route (no dynamic arguments)
#'   does not use it.
#' @param als_linear_solver optional character (only used when
#'   \code{method = "als"} with no dynamic arguments): linear solver for the
#'   static block updates, \code{"eigen"}, \code{"qr"}, or \code{"auto"}.
#'   \code{NULL} (default) keeps \code{\link{lame_als}}'s default
#'   (\code{"eigen"}). The dynamic ALS route uses its own path solvers and
#'   aborts if a value is given.
#' @param multistart character (only used when \code{method = "als"} with no
#'   dynamic arguments, and \code{R > 0}): \code{"none"} (default),
#'   \code{"cheap"} (4 starts), or \code{"full"} (8 starts). Forwarded to
#'   \code{\link{lame_als}}, which reruns the block-coordinate fit from
#'   several starts and keeps the one with the lowest objective. The dynamic
#'   ALS route has no multi-start and ignores this argument with a warning;
#'   use \code{als_stability} there instead.
#'
#' @section Dynamic fast fits:
#'   A normal, binary or Poisson fit with \code{method = "als"} and
#'   \code{dynamic_ab}, \code{dynamic_beta} or \code{dynamic_uv} (of the
#'   \code{"ar1"} or \code{"t"} kind, with static or moving latent positions)
#'   is fitted by the dynamic empirical-Bayes
#'   estimator of the model \code{lame()} samples: the actor levels and
#'   zero-mean AR(1) deviation paths are random effects and the coefficients
#'   have a Gaussian prior; the variance of the cell-level noise (normal and
#'   Poisson) and the covariance of the actor levels are estimated by EM under
#'   the \code{lame()} hyperpriors; the persistences of the moving
#'   coefficients (\code{fit$rho_beta}) are set by EM too, as smoothing
#'   settings chosen by the fit rather than estimates; the persistence,
#'   innovation sd and stationary variance of the additive paths
#'   (\code{fit$eb$ab_dynamics}) and of moving positions
#'   (\code{fit$eb$uv_dynamics}) are estimates under the \code{lame()}
#'   hyperprior, without standard errors, only when the data carry enough signal
#'   to determine them (\code{estimated = TRUE}; the signal statistic is the data
#'   share of the information about the persistence for the effects and the
#'   product signal per loading for the positions, with the threshold in the
#'   record), and the fit then carries the persistence as \code{fit$rho_ab} or
#'   \code{fit$rho_uv} too (one number, where a sampler fit holds draws);
#'   otherwise they are working values of the fast route's search,
#'   \code{print()} and \code{summary()} say so and do not show them as
#'   estimates, and \code{method = "mcmc"} estimates them;
#'   \code{als_start_vals()} starts the sampler at them either way; the
#'   innovation scales of moving coefficients (\code{fit$sigma_beta}) are
#'   estimated by EM with standard errors; the coefficients have Laplace standard errors (\code{vcov()},
#'   \code{confint()}, \code{fit$eb$se}, \code{fit$eb$se_path} for moving
#'   coefficients; exact for a normal response), which carry the uncertainty of
#'   the scale of the prior of static factors and of the noise variance of a
#'   count panel (\code{fit$eb$vcov_includes}) and hold the other
#'   hyperparameters at their estimates; the additive effects, their
#'   paths and levels have posterior standard deviations (\code{fit$a_sd},
#'   \code{fit$b_sd}, \code{fit$a_dynamic_sd}, \code{fit$b_dynamic_sd},
#'   \code{fit$a_level_sd}, \code{fit$b_level_sd}), the variance components
#'   and the innovation scales of the moving coefficients standard errors by
#'   Louis' identity (\code{fit$eb$vc_se}, \code{fit$eb$hyper_se}), and the cells of
#'   the latent product posterior standard deviations (\code{fit$UVPM_sd});
#'   \code{summary()} shows them with 95 percent intervals. A binary fit with
#'   static factors whose signal does not reproduce a static intercept fits the
#'   intercept as an rw1 path (\code{fit$eb$intercept_path}). A static product
#'   is reported at mean zero, its grand mean (and its variance) carried by the
#'   intercept; a product below the information threshold is reported
#'   with its cell errors (\code{fit$eb$product_weak}); a fit whose equations
#'   are certified when the passes run out is returned
#'   (\code{fit$eb$iteration_limit}); static
#'   factors are the variational posterior of \code{ame_als()}
#'   (\code{options(lame.eb_scale)} selects the rule that sets the scale of
#'   their prior, \code{"cavity"} by default) and moving positions have a
#'   mean-field Gaussian posterior whose product uncertainty is carried
#'   through the cell likelihood; and a directed panel gets the dyadic
#'   correlation (\code{dcor}).
#'
#'   A normal response has an exact Gaussian cell: the posterior of the
#'   coefficients, the levels and the paths at the hyperparameters is exact,
#'   the standard errors are the marginal ones given the hyperparameters (with
#'   the uncertainty of the scale of the prior of static factors added, as
#'   \code{fit$eb$vcov_includes} records), the
#'   dyadic correlation is an exact bivariate normal pair, and the reported
#'   intercept is the level of the effects centred over the actors in each
#'   period, as in the samplers. A Poisson response is the
#'   Poisson-lognormal model: the correlation of a directed panel is taken at
#'   the fitted state, with the information of the pairs in the standard
#'   errors; the paths and levels are reported at their first-order posterior
#'   mean, the linear predictor (\code{EZ}) and the intercept are on the
#'   latent scale, and \code{fitted()} and \code{predict()} return
#'   \code{exp(EZ + ve / 2)}.
#'
#'   A dynamic fit whose position-scale search ends at the smallest scale
#'   searched (the positions carry nothing the panel resolves) retires to rank
#'   \code{R - 1}, as the static route retires a column (a message of class
#'   \code{"lame_als_retirement"}; \code{fit$R_requested} and
#'   \code{fit$eb$retirement}); one whose objective keeps falling to the
#'   largest scale searched (the positions reproduce the panel) is returned at
#'   that scale with a warning of class \code{"lame_als_unsettled"} that counts
#'   the cells fitted with probability 1. A dynamic fit that did not meet its
#'   convergence criterion is returned with the same warning (see
#'   \code{als_max_iter}).
#' @param bootstrap integer (only used when \code{method = "als"}): number of
#'   bootstrap replicates. \code{0} (default) skips the bootstrap: every fit
#'   already carries analytic standard errors. \code{N >= 30} runs \code{N}
#'   replicates of a static fit and attaches the result, so that
#'   \code{vcov()}, \code{\link{confint}} and \code{summary()} report the
#'   bootstrap errors of the coefficients, with the analytic error kept for any
#'   quantity the bootstrap gives none (a smaller positive \code{N} is an error,
#'   raised before anything is fitted). Each replicate is drawn as
#'   \code{\link{ame_als_bootstrap}} draws it and refit from the fitted state; a
#'   replicate that has not converged within \code{als_max_iter} iterations is
#'   retried at four times that budget and otherwise dropped, never kept. A
#'   bootstrap that cannot run on the fitted model (more than 5 percent of the
#'   replicates dropped, for example), and any bootstrap of a dynamic fit,
#'   whose empirical-Bayes standard errors are its own, leaves the fit with
#'   its analytic standard errors and a message of class
#'   \code{"lame_als_bootstrap_not_run"}.
#' @param bootstrap_type character (only used when \code{method = "als"}):
#'   \code{"parametric"} (default) or \code{"block"}. The block scheme needs
#'   at least ten resampling blocks
#'   (\code{ceiling(T / bootstrap_block_length)}); on a shorter panel it runs
#'   the parametric scheme instead, with a message. The block scheme gives no
#'   replicate standard error for the parameters that resampling time slices
#'   cannot vary (see \code{\link{ame_als_bootstrap}}); they keep their
#'   analytic errors.
#' @param bootstrap_block_length integer: block length for the block bootstrap.
#' @param bootstrap_seed optional integer seed for the bootstrap.
#' @param gof logical: calculate goodness of fit statistics?
#' @param start_vals list of parameter starting values for the MCMC chain.
#'   Tempered fits accept their own \code{fit$start_vals} replica matrix as a
#'   warm start; use \code{\link{lame_resume}} for exact continuation.
#'   \code{dynamic_uv} fits of the \code{"ar1"} kind start from a dynamic ALS
#'   fit by default when this is \code{NULL} (see Details).
#'   Use \code{\link{als_start_vals}} to start MCMC from an ALS fit, or the
#'   \code{start_vals} element of a previous fit to continue from its final
#'   state. Recognised slots are \code{Z}, \code{beta}, \code{a}, \code{b},
#'   \code{U}, \code{V}, \code{rho}, \code{s2}, \code{Sab} and, for dynamic
#'   fits, the scalars \code{rho_uv}, \code{sigma_uv}, \code{rho_ab} and
#'   \code{sigma_ab}; bipartite fits also take \code{G}, use a slot only
#'   when its shape matches the panel and warn about the ones they skip.
#'   The \code{rho_uv}, \code{sigma_uv}, \code{rho_ab} and \code{sigma_ab}
#'   values that \code{\link{als_start_vals}} emits only seed the chain: for the
#'   empirical-Bayes fit of normal, binary and Poisson panels they are the values of its
#'   search under the \code{lame()} hyperprior (\code{fit$eb$uv_dynamics},
#'   \code{fit$eb$ab_dynamics}), estimates where their \code{estimated} flag is
#'   \code{TRUE} and working values otherwise.
#' @param periodic_save logical: indicating whether to periodically save MCMC results
#' @param out_file character vector indicating name and path in which file should be stored if periodic_save is selected. For example, on an Apple OS out_file="~/Desktop/ameFit.rda".
#' @param save_interval quantile interval indicating when to save during the post-burn-in period.
#' @param log_lik_method one of \code{"observed_exact"} (default),
#'   \code{"observed_approx"}, or \code{"augmented"}. Observed marginal scores
#'   are supported for normal, binary, Poisson-lognormal and explicit-cutpoint
#'   ordinal fits. Poisson integration uses an adaptive log-integral with
#'   concavity bounds on omitted tails. Data-induced ordinal
#'   models do not have the cellwise observed likelihood claimed by
#'   \code{"observed_exact"}; such requests fail explicitly.
#'   \code{"observed_approx"} stores the scores of \code{"observed_exact"} for
#'   those fits and, for a data-induced ordinal fit, the closed-form
#'   cumulative-probit score at cutpoints set from the observed category
#'   shares, an approximate diagnostic. \code{"augmented"} stores
#'   Gaussian-on-Z latent diagnostics. \code{loo()} and \code{waic()}
#'   refuse the approximate ordinal and the augmented scores with an error of class
#'   \code{"lame_loo_factorization_unsupported"}, and \code{read_log_lik()}
#'   returns the scores. Even correct cell
#'   marginal scores require independent residual cells, or unique unordered
#'   dyads in symmetric fits, before LOO or WAIC can use them. Directed
#'   correlated cell marginals require joint dyad factors, which are not
#'   supplied by this interface. Inspect \code{fit$log_lik_contract}. \code{"augmented"} uses the augmented-data Gaussian-on-\eqn{Z}
#'   contribution.
#' @param keep_snap_draws controls storage of post-burn-in MCMC snap-shift
#'   indicators when \code{dynamic_uv = TRUE} and
#'   \code{dynamic_uv_kind = "snap"}. \code{"none"} keeps only the posterior
#'   mean snap probabilities. \code{"summary"} stores cell-level count, mean,
#'   and variance summaries. \code{"draws"} stores retained binary indicator
#'   arrays as \code{fit$snap_draws} and, for directed and bipartite fits
#'   (the column actors of a bipartite fit),
#'   \code{fit$snap_draws_v}, with dimensions draw x actor x time and first
#'   period set to \code{NA}.
#' @param dynamic_beta_per_actor optional, one of \code{NULL} (default),
#'   \code{"row"}, or \code{"col"}. When non-\code{NULL}, fits
#'   actor-specific time-varying deviations for one dyadic covariate on the
#'   selected margin. The default \code{per_actor_identifiability = "center"}
#'   keeps the population coefficient in \code{coef(fit)} and enforces a
#'   per-period sum-to-zero constraint on the actor deviations.
#'   Their innovation variance defaults to an inverse-Gamma(2, 1) prior
#'   (scale \code{var(Y)} for the normal family: the unit of the response),
#'   configurable through \code{prior$sigma_actor_shape} and
#'   \code{prior$sigma_actor_scale}. The transformed
#'   persistence \eqn{(1 + \rho)/2} defaults to a Beta(2, 2) prior, with
#'   shapes \code{prior$rho_actor_shape1} and \code{prior$rho_actor_shape2}, restricted to
#'   \eqn{-0.99 < \rho < 0.99}, with a stationary initial state. Priors act on
#'   the centered subspace with one fewer dimension than the actor count.
#'   All four hyperparameters must be finite and positive. Choose the innovation
#'   scale for the outcome and covariate units.
#'   Stored fits record these choices in \code{per_actor_prior}. Draws are
#'   stored in \code{fit$THETA_ACTOR} when retained; summary mode stores
#'   \code{fit$theta_actor_mean} and \code{fit$theta_actor_sd}.
#'   The persistence is drawn at every sweep with the innovation variance
#'   integrated out, then the innovation variance.
#' @param per_actor_covariate_idx positive integer; index into the
#'   dyadic covariate cube to slope on for the per-actor extension.
#'   Default \code{1L}.
#' @param per_actor_identifiability one of \code{"center"} (default) or
#'   \code{"exact_center"}. \code{"center"}
#'   preserves the population coefficient and constrains the per-actor
#'   deviations to sum to zero per period via pairwise contrast FFBS.
#'   \code{"exact_center"} draws each actor's path from its own conditional
#'   AR(1) posterior and conditions on all period-wise sum-to-zero constraints
#'   using the complete temporal covariance. Dyadic reciprocity couples actors;
#'   that case uses a joint Gaussian draw on the constrained subspace, at a
#'   higher cost per sweep. Actor-specific slopes require directed or bipartite
#'   data and unit-spaced periods.
#' @param keep_per_actor one of \code{"auto"} (default; full draws
#'   when memory cost < 250 MB else streaming summary), \code{"draws"}
#'   (full \code{[n_iter, n_actors, T]} cube), \code{"summary"}
#'   (streaming posterior mean + sd only), or \code{"none"} (only
#'   hyperparameter chains).
#' @param dynamic_beta_pool one of \code{"none"} (default), \code{"rho"},
#'   \code{"sigma"}, or \code{"both"}. When two or more coefficient blocks are
#'   dynamic, non-\code{"none"} values update shared hyperparameters across
#'   blocks for the selected persistence and / or innovation-scale component.
#'   Persistence pooling uses a Gaussian hierarchy on the logit of
#'   \code{(rho - rho_beta_lower) / (rho_beta_upper - rho_beta_lower)},
#'   with a normal mean prior and inverse-Gamma variance prior. Its current
#'   mean and scale are retained in checkpoint state.
#'   With a single dynamic block the value is recorded but there is no other
#'   block to pool against.
#'   On \code{method = "als"} the empirical-Bayes estimator
#'   honours it: \code{"sigma"} shares the innovation scales across the dynamic
#'   blocks, \code{"rho"} pools the first-order persistences through the same
#'   logit-normal hierarchy as the sampler (a random-walk block has none to
#'   pool), \code{"both"} does both; the penalised routes name it in the
#'   warning about ignored arguments.
#' @param time_index optional numeric vector of length \eqn{T} giving
#'   observation times. Default \code{NULL} treats periods as equally
#'   spaced, as does a \code{time_index} whose gaps are all 1.
#'   Strictly-increasing values are required when supplied. A persistence is
#'   then per unit of \code{time_index}: over a gap \eqn{d} an AR(1) path moves
#'   with coefficient \eqn{\rho^d} and innovation variance
#'   \eqn{\sigma^2 (1 - \rho^{2d}) / (1 - \rho^2)}, \eqn{\sigma^2} the
#'   innovation variance of a unit gap, so its stationary variance is the same
#'   in every period (a random walk: \eqn{\sigma^2 d}). This holds for
#'   dynamic coefficients (\code{dynamic_beta} kinds \code{"ar1"} and
#'   \code{"rw1"}, and the intercept path that \code{dynamic_ab} adds), for the
#'   actor deviations of \code{dynamic_ab} (\code{rho_ab} and \code{sigma_ab})
#'   and for moving positions of kinds \code{"ar1"} and \code{"t"}
#'   (\code{rho_uv} and \code{sigma_uv}; a \code{"t"} transition over gap
#'   \eqn{d} has that variance divided by its local scale), and for their
#'   dynamic ALS start; RW2 and Matern 3/2 coefficient paths take the times in
#'   their precision builders. A negative persistence needs integer gaps: with a
#'   fractional gap \code{rho_beta}, \code{rho_ab} and \code{rho_uv} are kept
#'   at or above 0. Moving positions of kind \code{"snap"} reset per unit of
#'   time: over a gap \eqn{d} a reset occurs with probability
#'   \eqn{1 - (1 - \pi)^d}, \eqn{\pi} the reset rate \code{pi_snap} of a unit
#'   gap, and lands on the reset distribution of a unit gap; without a reset the
#'   position drifts as an \code{"ar1"} path over the gap. \code{simulate()} and
#'   \code{predict(h = )} move positions
#'   and effects as the fit did, and \code{predict(h = )},
#'   \code{forecast_pit()} and \code{lfo()} move coefficient paths the same way
#'   (forecasts over the last fitted gap).
#'   \code{method = "als"} treats periods as equally
#'   spaced and says so when the gaps differ.
#' @param period_exposure optional non-negative numeric vector of length
#'   \eqn{T} giving period-level exposure offsets. **Wired for Poisson:**
#'   when supplied with any value != 1, the Poisson observation
#'   likelihood becomes
#'   \eqn{Y_{ij,t} \sim \text{Poisson}(e_t \cdot \exp(Z_{ij,t}))},
#'   while the latent \eqn{Z} retains its existing semantic of
#'   "unexposed log-rate". For other families, non-trivial
#'   \code{period_exposure} is an error (rescale \code{Y} or use a
#'   covariate offset). \code{NULL} (default) or all-ones uses the
#'   unscaled likelihood path. Zero exposure is supported when all observed
#'   counts in that period are zero; its observed log-likelihood is zero.
#' @param max_seconds optional positive scalar; if the elapsed time of the
#'   call (on the monotonic clock, unaffected by changes of the system time)
#'   exceeds this many seconds, the chain terminates cleanly and
#'   \code{fit$terminated_early} is set to \code{TRUE}. The draw arrays hold
#'   the draws stored until then. When the time runs out before the first
#'   stored draw, \code{lame()} warns with class \code{lame_no_draws},
#'   \code{fit$no_draws_stored} is \code{TRUE}, every draw array
#'   (\code{BETA}, \code{VC} and the others) has no draws along its draw
#'   dimension, the posterior means are \code{NA}, \code{print()} says so, and
#'   \code{coef()}, \code{summary()} and the other methods that summarise
#'   draws stop with an error of class \code{lame_no_draws};
#'   \code{lame_resume(fit, nscan_more = N, max_seconds = Inf)} continues the
#'   chains.
#' @param checkpoint_path optional file path. When set, the chain
#'   periodically writes the full sampler state, seed, completed iteration
#'   count, remaining burn-in and original call to this file. Use \code{\link{lame_resume}}
#'   or pass the same path back as \code{resume_from = path} to
#'   continue.
#' @param checkpoint_every positive integer; the least number of
#'   iterations between checkpoint writes. Default \code{100L}.
#' @param sampler MCMC transition method. Default \code{"gibbs"} retains the
#'   established sampler. \code{"tempered"} uses exact observed-probit replica
#'   exchange for symmetric binary networks with positive static rank, a
#'   random-walk intercept and optional symmetric dyadic covariates, and shared dynamic
#'   additive effects on a common actor grid. Its default burn-in is 15,000
#'   sweeps and default post-burn length is 200,000 sweeps. See Details for its
#'   explicit latent-coordinate prior and supported options.
#' @param resume_from optional path to a checkpoint file produced by a
#'   previous \code{lame(..., checkpoint_path = path)} call. When
#'   non-\code{NULL}, \code{lame()} short-circuits all other input
#'   parsing and delegates to \code{\link{lame_resume}} with the
#'   user-supplied overrides forwarded. Pass \code{nscan = K} to
#'   request \code{K} additional post-burn sweeps on the continuation.
#'   Supply \code{checkpoint_path} and \code{max_seconds} again to
#'   checkpoint or limit the continuation. Unfinished burn-in is completed
#'   before any new posterior draws are stored.
#'   Default \code{NULL}.
#' @param freeze_call logical: if \code{TRUE}, store a snapshot of the
#'   evaluated \code{Y}, \code{Xdyad}, \code{Xrow}, \code{Xcol} on
#'   \code{fit$data_snapshot} so that a later \code{update(fit, ...)} refits
#'   against the same data even if the caller has mutated those objects in
#'   their workspace. Memory cost equals the size of the data; default
#'   \code{FALSE}.
#' @param save_log_lik one of \code{FALSE} (default), \code{TRUE}, or
#'   \code{"chunked"}. When \code{TRUE}, stores the per-iteration pointwise
#'   log-likelihood matrix on \code{fit$log_lik} (an
#'   \code{[n_stored, n_obs]} double matrix). When \code{"chunked"},
#'   streams the log-lik values to per-column-chunk binary files under
#'   \code{log_lik_path} so the in-memory cost during MCMC is just one
#'   chunk's width; the chunks are recovered later via
#'   \code{read_log_lik(fit)}. Required for \code{loo::loo(fit)} and
#'   \code{loo::waic(fit)}.
#' @param posterior_opts optional list of posterior draw-storage options,
#'   either a plain \code{list()} or one built with
#'   \code{\link{posterior_options}} (which spells the position option
#'   \code{save_UV}). Recognised names (unknown names trigger a warning):
#'   \code{save_UV}, \code{save_UV_draws}, \code{save_ab}, \code{thin_UV},
#'   \code{thin_ab}. \code{save_UV = TRUE} and \code{save_UV_draws = TRUE} are
#'   aliases on this path. With
#'   \code{dynamic_uv = TRUE} they store the per-iteration dynamic
#'   latent-position cubes at every stored (\code{odens}) iteration on
#'   \code{fit$U_draws} / \code{fit$V_draws}, each an
#'   \code{[actor, dim, period, draw]} array. On a static fit with a
#'   positive multiplicative rank they store the per-iteration
#'   latent-position matrices on \code{fit$U_samples} / \code{fit$V_samples}
#'   (\code{[actor, dim, draw]} arrays, as \code{\link{ame}} does). Bipartite
#'   fits with positive latent ranks additionally store the
#'   interaction-matrix draws on \code{fit$G_samples}
#'   (\code{[R_row, R_col, draw]}). The position draws of all chains share one
#'   orientation, the first chain's; the orientation itself is a convention, as
#'   only products such as \eqn{U V'} are identified.
#'   \code{save_ab = TRUE} stores identified additive-effect draws in
#'   \code{a_samples} / \code{b_samples} (actor by draw) for static effects,
#'   or \code{a_draws} / \code{b_draws} (actor by period by draw) for
#'   dynamic effects, with actor-level draws in \code{a_level_samples} /
#'   \code{b_level_samples}. \code{thin_ab} thins the retained coefficient
#'   draws further; \code{ab_draw_index} records their matching row indices.
#'   Compact joint terminal states are always retained on
#'   \code{fit$forecast_state} for posterior forecasts, even when full
#'   actor and position trajectories are not requested.
#'   \code{thin_UV} remains accepted for compatibility but is not applied
#'   here (\code{odens} already thins the stored chain). Requesting latent draw
#'   storage with a zero multiplicative rank warns and stores nothing.
#'   Default \code{NULL}.
#' @param ordinal_cutpoints character: cutpoint convention for
#'   \code{family = "ordinal"}. \code{"data_induced"} (default) uses the
#'   data-induced cutpoints; \code{"explicit"} samples ordered cutpoints with the first fixed at zero and unit latent residual
#'   variance. Independent directed and symmetric models use the Cowles (1996)
#'   marginal Metropolis-Hastings update. Directed models with \code{dcor = TRUE}
#'   use cutpoint Gibbs updates conditional on the correlated latent observations,
#'   each followed by a joint move of the cutpoint with the latent values of the
#'   two categories it bounds.
#'   Explicit cutpoints are supported for unipartite models; predictions retain
#'   the original numeric category labels and use each saved cutpoint draw.
#'   Ignored for other families.
#' @param log_lik_path directory to write log-lik chunks to when
#'   \code{save_log_lik = "chunked"}. Default \code{NULL} creates a
#'   session-scoped subdirectory under \code{tempdir()}. With several chains,
#'   chain \code{k} writes to its own directory, \code{<log_lik_path>_chain<k>},
#'   and \code{read_log_lik(fit)} returns the chains stacked in the order of the
#'   pooled draws.
#'   \code{lame_resume()} writes the block it adds to
#'   \code{<log_lik_path>_resume<k>}, so the chunks of the fit it continues stay
#'   readable.
#' @param log_lik_chunk_size column-width of each on-disk chunk when
#'   \code{save_log_lik = "chunked"}. Larger chunks mean fewer files (and
#'   one \code{readBin} per chunk on read) but more memory during MCMC.
#'   Default \code{10000L}.
#' @param model.name optional string for model selection output
#' @return \item{auto_extend}{the record of the convergence policy: \code{max_extensions},
#' \code{extensions} (made), \code{discarded_sweeps}, \code{triggers} (a list with
#' the flagged quantities of each extension), \code{settled} (\code{FALSE} when
#' the chain was still moving after the last extension) and the thresholds used.}
#' @return \item{dropped_actors}{present when actors with no observed cell in
#'   any period were left out of the fit (see \code{Y}): their names, a
#'   character vector, or for \code{mode = "bipartite"} a list with the row
#'   actors in \code{row} and the column actors in \code{col}. Every other
#'   element is the fit of the remaining actors.}
#' @return \item{BETA}{posterior samples of regression coefficients. A
#'   2-dimensional matrix \code{[n_stored, p]} when all coefficients are
#'   static. When \code{dynamic_beta} flags any coefficient as time-varying,
#'   \code{BETA} is a 3-dimensional array \code{[n_stored, p, T]} whose third
#'   dimension is the time period. Static coefficients are still present with
#'   their values replicated across the third dimension. \code{coef(fit)}
#'   collapses this to a \code{[p, T]} posterior-mean matrix.
#'
#'   \strong{Migration from amen.} Under \code{amen::ame()} the
#'   \code{BETA} slot was always 2-D. Scripts that compute
#'   \code{apply(fit$BETA, 2, mean)} on an amen fit will silently
#'   aggregate across periods when run against a \code{lame()} fit
#'   with \code{dynamic_beta} active (the second margin is the
#'   coefficient index in both shapes; the new third margin is time).
#'   Use \code{length(dim(fit$BETA))} to detect the shape, or call
#'   \code{coef(fit)} which returns a \code{[p, T]} matrix in either
#'   case.}
#' \item{VC}{posterior samples of the variance parameters. On a unipartite
#'   directed binary panel of two periods or more carrying fewer than 1.2
#'   events per actor-period, the draws of \code{va} and \code{vb} are kept
#'   here but \code{summary()}, \code{print()} and \code{confint()} report
#'   them as not estimated, with the measured coverage. Under a supplied
#'   effects prior the variance draws are reported under it (see
#'   \code{prior_supplied}). With \code{dynamic_rho = TRUE}, \code{rho} and
#'   \code{ve} are the means over the periods of each draw's \eqn{\rho_t} and
#'   \eqn{\sigma^2_t}}
#' \item{RHO, VE}{with \code{dynamic_rho = TRUE}: the draws of each period's
#'   reciprocity and error variance (draws x periods, columns named by period);
#'   \code{rho_path} and \code{ve_path} hold their posterior means}
#' \item{events_per_actor_period}{for the families with an event rate
#'   (binary, poisson) on a panel of at least two periods, the mean
#'   over periods of the events per row actor; the rate the reporting methods
#'   read}
#' \item{events_per_actor}{on the same panels, the events per row actor over
#'   the whole panel (every period's events over the actors present in any
#'   period), quoted with the rate}
#' \item{prior_supplied}{\code{TRUE} when \code{prior} carried
#'   \code{Sab0}, \code{eta0} or \code{etaab}: where the data alone leave
#'   the effect variances to the prior (the sparse rule) the
#'   reporting methods then show them under the supplied prior}
#' \item{APM}{posterior mean of additive row effects a} \item{BPM}{posterior
#' mean of additive column effects b}
#' \item{APM_sd, BPM_sd}{posterior standard deviation of each additive effect
#'   (static effects), used by \code{simulate()} to draw the effects}
#' \item{U}{multiplicative row effects u. For static positions, a matrix
#'   (n x R) that factors the posterior mean product at rank R, columns in
#'   decreasing order of its singular values. For \code{dynamic_uv = TRUE}, a 3D
#'   array (n x R x T) whose periods factor the posterior mean product of each
#'   period at rank R and are aligned across periods; \code{NA} for an actor
#'   absent from a period (see \code{\link{latent_positions}})}
#' \item{V}{multiplicative column effects v (asymmetric case), with the same
#'   layout as \code{U}}
#' \item{U_sd, V_sd}{for static positions with saved latent draws
#'   (\code{posterior_options(save_UV = TRUE)}), and for \code{dynamic_uv =
#'   TRUE} with saved latent draws (the default), the posterior standard
#'   deviation of each reported coordinate, each draw matched onto the reported
#'   positions by a move that leaves its product unchanged,
#'   same shape as \code{U} and \code{V}; \code{latent_positions()} reports
#'   them as \code{posterior_sd}. A \code{method = "als"} fit with static
#'   factors (\code{dynamic_ab} or \code{dynamic_beta} without
#'   \code{dynamic_uv}) reports the Laplace sd of each reported coordinate,
#'   with the directions that leave the product unchanged left out (below the
#'   signal threshold at least the variational sd of each row, as
#'   \code{ame_als()}), and an undirected one also \code{L_sd} and
#'   \code{L_ci}, the sd and interval of each eigenvalue}
#' \item{UVPM}{on the union of actors; under changing composition the dynamic array has NA rows and columns for actors absent from a period, and a static fit gives one matrix for every pair. posterior mean of UV; on a fit whose reported intercept carries the average of the product (\code{UV_MEAN}), of UV less that average}
#' \item{ULUPM}{posterior mean of ULU (symmetric case); equal to \code{UVPM}, so on a fit with \code{UV_MEAN} it is ULU less that average}
#' \item{UV_MEAN}{for a fit with an intercept and a positive rank whose
#'   positions move or that has a margin switched off (not an ordinal fit with
#'   data-induced cutpoints; see \code{dynamic_ab}'s details),
#'   a draws x periods matrix: the average of \eqn{U_t G V_t'} over the cells
#'   of the actors present in the period that each stored intercept draw carries
#'   (each period's own average when the intercept moves, their mean over the
#'   panel's cells otherwise); the reported intercept plus the reported effects plus
#'   \code{UVPM} is the fitted predictor}
#' \item{L}{for symmetric fits, the diagonal of the product \eqn{U L U'}: the
#'   eigenvalues of \code{ULUPM} (plus the mean of \code{UV_MEAN} when the fit
#'   has one) when the positions are static; when they are
#'   dynamic, one diagonal for every period that carries the scale and sign of
#'   each direction, so that \eqn{U_t L U_t'} is the best rank-R part of each
#'   period's \code{ULUPM} (plus that period's mean of \code{UV_MEAN}) with
#'   those signs}
#'  \item{EZ}{posterior mean of the linear predictor Z, on the link scale
#' for every family (the log rate for Poisson, the probit scale for the
#' binary and ordinal families); \code{YPM} is the response-scale
#' counterpart. For \code{mode = "bipartite"}, \code{EZ} is a list of
#' per-period matrices with the row and column actors as dimnames, in the
#' lexicographic sort of the input actor names (so \code{"r10"} sorts
#' before \code{"r2"} unless you zero-pad).}
#' \item{YPM}{Stored response-scale fitted value, one matrix per period: the
#' average over the stored draws of the mean response given each draw, which is
#' the tie probability for binary fits, the linear predictor for normal fits and
#' the expected category value for ordinal fits with explicit cutpoints. For
#' data-induced ordinal fits it is the average of ten outcomes
#' replicated at each stored draw. For Poisson fits it is the mean count
#' \eqn{e_t \exp(\eta + \sigma^2 / 2)} at the posterior means of the linear
#' predictor and of the residual variance; see the Poisson model details.}
#' \item{coefficient_prior}{Recorded specification of the coefficient prior
#'   used by the fitting build, as displayed by \code{prior_summary()}.}
#' \item{static_uv_prior}{For static asymmetric unipartite factors, the
#'   inverse-Wishart covariance prior's degrees of freedom, scale and dimension,
#'   the data scale \eqn{s} of \code{Suv0 = s I} (\code{data_scale}) and the
#'   multiplier of \eqn{2R + 2} in the degrees of freedom
#'   (\code{df_multiplier}; see \code{kappa0} in \code{\link{ame}}).
#'   Older fit objects do not carry this record.}
#' \item{sampler_health}{A data frame separating numerical failures from
#'   valid prior-bound rejections for each conditional sampler step. The
#'   compatibility counts in \code{tryErrorChecks} and \code{mh_counters}
#'   contain both. A numerical failure in a sampler step aborts the fit
#'   with an error of class \code{lame_sampler_failure} (the counts are in the
#'   \code{health} field of the condition), so a returned fit has none. A
#'   proposal outside the prior's box (\code{prior$uv_max_abs},
#'   \code{prior$G_max}) is a Metropolis rejection of the model, counted here;
#'   \code{summary()} states it when it is on one percent or more of the
#'   sweeps.
#'   \code{sampler_health_iterations} gives the number of sweeps counted,
#'   including burn-in.}
#' \item{var_cap_hits}{number of sweeps in which a stationary-variance cap
#'   (\code{prior$uv_var_cap}, \code{prior$ab_var_cap}) removed most of a
#'   conditional draw}
#' \item{binary_scale_move}{for \code{"binary"} fits, the draws of the scale of the linear
#' predictor (\code{visits}), the evaluations of its density they used (\code{evals}) and the
#' draws that moved the state (\code{moved}); absent when the draw did not run}
#' \item{ordinal_scale_move}{for \code{"ordinal"} fits, the sweeps the scale moves visited
#'   (\code{visits}) and the sweeps at which the scale of the whole state moved
#'   (\code{orbit_moved}); absent when the moves did not run}
#' \item{als_start}{for \code{dynamic_uv} fits, whether the chain started from
#'   a dynamic ALS fit (\code{FALSE} when start values were supplied, when
#'   \code{prior$als_start = FALSE}, for the snap kind and for symmetric and
#'   bipartite fits, or when the ALS fit failed or fell
#'   outside the range the sampler holds)}
#' \item{sigma_ab_prior_scale}{for \code{dynamic_ab} fits, the inverse-gamma
#'   scale of the deviation innovation variance, fixed before sampling}
#' \item{sigma_beta_prior_scale}{for \code{dynamic_beta} fits, the
#'   inverse-gamma scale of the coefficient innovation variance, fixed before
#'   sampling from the response scale}
#' \item{G}{for bipartite fits, the interaction matrix of \eqn{U G V'}: the
#'   identity when the positions are static (the scale is split evenly between
#'   \code{U} and \code{V}, and \eqn{U G V'} is the best rank-R part of
#'   \code{UVPM}); when they
#'   are dynamic, a diagonal matrix fixed across periods that carries the scale,
#'   so that \eqn{U_t G V_t'} is the best rank-R part of each period's
#'   \code{UVPM} (plus that period's mean of \code{UV_MEAN} when the fit has
#'   one)}
#' \item{GOF}{a named list with one element per goodness-of-fit statistic
#' (\code{sd.rowmean}, \code{sd.colmean}, \code{dyad.dep}, \code{cycle.dep},
#' \code{trans.dep}; for \code{mode = "bipartite"}, \code{sd.rowmean},
#' \code{sd.colmean}, \code{four.cycles}, with \code{four.cycle.dep}
#' replacing the count for Gaussian outcomes). Weighted rectangle dependence
#' is \code{NA} when no complete rectangle is observed or the values have
#' zero variance; see \code{\link{gof_stats_bipartite}}. Each element is a
#' \code{[T, 1 + n_stored]} matrix: one row per period, the first column the
#' observed value and the rest the posterior predictive draws. For the
#' data-induced ordinal family the predictive draws are quantile-matched to
#' observed category frequencies and assess dependence conditional on those
#' frequencies. Explicit ordinal fits instead use each draw's sampled
#' cutpoints, allowing checks of category frequencies as well.
#' See \code{\link{gof}} for post-hoc computation and \code{\link{gof_plot}} for visualization.}
#' \item{a_level, b_level}{for \code{dynamic_ab = TRUE}, the posterior means of
#' the per-actor levels behind the effect paths; \code{predict()} and
#' \code{simulate()} propagate the deviation around them}
#' \item{a_dynamic, b_dynamic}{for \code{dynamic_ab = TRUE}, the posterior mean
#' effect paths (actors by periods), with \code{a_dynamic_sd} /
#' \code{b_dynamic_sd} their posterior sds}
#' \item{rho_ab, sigma_ab, rho_uv, sigma_uv}{draws of the AR(1) persistence and
#' innovation scale of the dynamic effects and positions, when fitted. A fast
#' fit (\code{method = "als"}) with moving effects or moving positions carries
#' \code{rho_ab} or \code{rho_uv} only, one number, when the persistence in
#' \code{fit$eb$ab_dynamics} or \code{fit$eb$uv_dynamics} is an estimate
#' (\code{estimated = TRUE})}
#' \item{start_vals}{Final parameter values from MCMC, can be used as the input
#' for a future model run.}
#' \item{model.name}{Name of the model (if provided)}
#' @seealso \code{\link{ame}} for cross-sectional models,
#'   \code{\link{lame_als}} for the fast MCMC-free empirical-Bayes fit,
#'   \code{\link{als_dynamic_beta}} for a regression-only penalised
#'   smoother on the time-varying coefficient path,
#'   \code{\link{lame_resume}} for resuming saved checkpoints,
#'   \code{\link{gof}} for post-hoc goodness-of-fit computation,
#'   \code{\link{gof_plot}} for visualizing GOF results,
#'   \code{\link{latent_positions}} for extracting latent positions as a tidy data frame,
#'   \code{\link{procrustes_align}} for Procrustes alignment of latent positions,
#'   \code{\link{summary.lame}} for model summaries,
#'   \code{\link{coef.lame}} for coefficient extraction.
#' Long-format edgelists and covariates can be prepared with
#' \code{netify::netify()} and passed directly to \code{lame()}, or converted
#' explicitly with \code{netify::to_lame(lame = TRUE)}.
#' @author Cassy Dorff, Shahryar Minhas, Tosin Salau
#' @examples
#'
#' data(YX_bin_list)
#' # chains = 1 keeps the example short; the default runs two chains and compares them
#' fit<-lame(lapply(YX_bin_list$Y, function(y) 1 * (y > 0)), YX_bin_list$X,
#'           burn=5, nscan=5, odens=1, family="binary", chains = 1)
#' # you should run the Markov chain much longer than this
#'
#' \donttest{
#' ## Time-varying regression coefficients (dynamic_beta).
#' ## Make every dyadic coefficient evolve as a random walk:
#' fit_dyn <- lame(lapply(YX_bin_list$Y, function(y) 1 * (y > 0)), YX_bin_list$X,
#'                 family = "binary", R = 0,
#'                 nscan = 60, burn = 15, odens = 5,
#'                 dynamic_beta = "dyad", dynamic_beta_kind = "rw1", chains = 1)
#' dim(fit_dyn$BETA)        # [n_stored, p, T] -- 3-D when dynamic
#' coef(fit_dyn)            # [p, T] posterior-mean coefficient paths
#' confint(fit_dyn)         # per-period 95% credible intervals
#' summary(fit_dyn)         # prints a "Dynamic coefficients per period" block
#' }
#'
#' @export lame
lame <- function(
	Y,
	Xdyad = NULL,
	Xrow = NULL,
	Xcol = NULL,
	rvar = TRUE,
	cvar = TRUE,
	dcor = !symmetric,
	nvar = TRUE,
	R = 0,
	R_row = NULL,
	R_col = NULL, # separate ranks for bipartite
	mode = c("unipartite", "bipartite"), # network mode
	dynamic_uv = FALSE,
	dynamic_ab = FALSE,
	dynamic_beta = FALSE,
	dynamic_rho = FALSE,
	dynamic_beta_kind = c("ar1", "rw1", "rw2", "matern32"),
	dynamic_uv_kind = c("ar1", "snap", "t"),
	family = "normal",
	intercept = !(family %in% c("ordinal", "ord")),
	symmetric = FALSE,
	prior = list(),
	g = NA,
	seed = 6886,
	nscan = 10000,
	burn = 500,
	odens = 25,
	plot = FALSE,
	verbose = FALSE,
	gof = TRUE,
	start_vals = NULL,
	periodic_save = FALSE,
	out_file = NULL,
	save_interval = 0.25,
	model.name = NULL,
	save_log_lik = FALSE,
	posterior_opts = NULL,
	log_lik_path = NULL,
	log_lik_chunk_size = 10000L,
	keep_snap_draws = c("none", "summary", "draws"),
	freeze_call = FALSE,
	dynamic_beta_pool = c("none", "rho", "sigma", "both"),
	dynamic_beta_per_actor = NULL,
	per_actor_covariate_idx = 1L,
	per_actor_identifiability = c("center", "exact_center"),
	keep_per_actor = c("auto", "draws", "summary", "none"),
	time_index = NULL,
	period_exposure = NULL,
	max_seconds = Inf,
	checkpoint_path = NULL,
	checkpoint_every = 100L,
	log_lik_method = c("observed_exact", "observed_approx", "augmented"),
	ordinal_cutpoints = c("data_induced", "explicit"),
	method = c("mcmc", "als"),
	als_stability = c("none", "quick", "validation"),
	als_max_iter = 1000L,
	als_tol = NULL,
	als_lowrank_method = NULL,
	als_linear_solver = NULL,
	multistart = c("none", "cheap", "full"),
	bootstrap = 0L,
	bootstrap_type = c("parametric", "block"),
	bootstrap_block_length = 1L,
	bootstrap_seed = NULL,
	chains = .lame_chains_default(),
	cores = NULL,
	resume_from = NULL,
	sampler = c("gibbs", "tempered")
) {
	# max_seconds counts the elapsed time of the whole call, set-up and warm start included;
	# the chains of a multi-chain call count from the call that started them
	.lame_start_time <- .ame_core_env$call_start %||% .lame_monotonic_seconds()
	# the sampler's warm start asks the dynamic fast route for its penalised fit through an attribute of
	# prior (see the warm start below); a user call carries none
	als_estimator <- attr(prior, "lame_als_estimator", exact = TRUE)
	if (!is.null(als_estimator)) attr(prior, "lame_als_estimator") <- NULL
	# catch abbreviations of model.name: `model = "bin"` would partial-match it and silently fit
	# the default family. exact matches of other formals win over partial matching
	sc_nms <- names(sys.call()) %||% character()
	part <- sc_nms[nzchar(sc_nms) & sc_nms != "model.name" &
			startsWith("model.name", sc_nms) &
			!(sc_nms %in% names(formals(sys.function())))]
	if (length(part) > 0L) {
		cli::cli_abort(c(
			"{.arg {part[1]}} partially matched the {.arg model.name} argument.",
			"i" = "If you meant to choose the distribution, use {.arg family} (e.g. {.code family = \"binary\"}).",
			"i" = "{.arg model.name} is only a label; spell it out in full if intended."
		))
	}
	# resume from a checkpoint through lame_resume(), forwarding user overrides; the caller's frame
	# goes along as `.envir` so the saved call's references resolve when y is not supplied here
	if (!is.null(resume_from)) {
		caller_env <- parent.frame()
		mc0 <- match.call()
		# user-supplied named args except resume_from, skipping any still-missing promises
		user_named <- setdiff(names(as.list(mc0))[-1L], "resume_from")
		usr <- list()
		for (nm in user_named) {
			val <- tryCatch(
				get(nm, envir = environment(), inherits = FALSE),
				error = function(e) NULL
			)
			if (!is.null(val)) usr[[nm]] <- val
		}
		nscan_more <- usr$nscan
		usr$nscan <- NULL
		return(do.call(
			lame_resume,
			c(
				list(path = resume_from, nscan_more = nscan_more, .envir = caller_env),
				usr
			)
		))
	}
	sampler <- match.arg(sampler)
	if (identical(sampler, "tempered")) {
		if (missing(burn)) burn <- 15000L
		if (missing(nscan)) nscan <- 200000L
	} else if (is.list(prior) && !is.null(prior[["uv_prior"]])) {
		cli::cli_abort("{.code prior$uv_prior} is supported only with {.code sampler = \"tempered\"}.")
	}
	family_missing <- missing(family)
	mode_missing <- missing(mode)
	symmetric_missing <- missing(symmetric)
	netify_input <- .lame_prepare_netify_input(
		Y = Y,
		Xdyad = Xdyad,
		Xrow = Xrow,
		Xcol = Xcol,
		mode = mode,
		family = family,
		mode_missing = mode_missing,
		family_missing = family_missing,
		symmetric = symmetric,
		symmetric_missing = symmetric_missing,
		longitudinal = TRUE,
		caller = "lame",
		fit_method = if (identical(method[1L], "als")) "als" else "gibbs"
	)
	if (isTRUE(netify_input$converted)) {
		Y <- netify_input$Y
		Xdyad <- netify_input$Xdyad
		Xrow <- netify_input$Xrow
		Xcol <- netify_input$Xcol
		mode <- netify_input$mode
		family <- netify_input$family
		symmetric <- netify_input$symmetric
	}
	if (!identical(method[1L], "als") && length(family) == 1L && family %in% c("ordinal", "ord") &&
			is.character(dynamic_beta) && "intercept" %in% dynamic_beta) {
		.lame_ordinal_dynamic_intercept_abort("ordinal")
	}
	if (!missing(intercept) && !identical(method[1L], "als")) {
		intercept <- .lame_ordinal_intercept(intercept, family, ordinal_cutpoints)
	}
	# capture the call so summary.lame can echo it
	mc <- .lame_call_head(match.call(), "lame")
	# the chain policy: a continuation block of an extension, or the user's call
	.chain_ctx <- .lame_chain_enter(environment(), mc, parent.frame())
	# the call as evaluated (the ALS start re-evaluates it); a chain's block shows the user's call
	.mc_eval <- mc
	if (isTRUE(.chain_ctx$block)) mc <- .chain_ctx$mc
	# several chains: each is a call of this function with chains = 1, for either sampler; ALS fits have none
	if (!isTRUE(.chain_ctx$block)) {
		chains <- .lame_chains_check(chains)
		if (chains > 1L && identical(method[1L], "mcmc")) {
			return(.lame_chains_from_lame(environment(), .chain_ctx, chains))
		}
	}
	if (!is.null(attr(prior, "lame_chain_block", exact = TRUE))) attr(prior, "lame_chain_block") <- NULL
	# lean schedule asked for by the chain policy (R/chains.R), for binary directed moving positions
	.lame_lean <- isTRUE(.chain_ctx$lean)
	.lame_input_prior <- attr(prior, "lame_checkpoint_input_prior", exact = TRUE)
	if (!is.null(.lame_input_prior)) {
		attr(prior, "lame_checkpoint_input_prior") <- NULL
	} else .lame_input_prior <- prior
	# keep the user's priors and design for training-window refits, so defaults resolved from the
	# complete panel do not leak future data
	.lame_refit_options <- mget(
		c(
			"rvar", "cvar", "dcor", "nvar", "R", "R_row", "R_col",
			"mode", "dynamic_uv", "dynamic_ab", "dynamic_beta", "dynamic_rho",
			"dynamic_beta_kind", "dynamic_uv_kind", "family", "intercept", "symmetric",
			"prior", "g", "seed", "nscan", "burn", "odens", "gof",
			"dynamic_beta_pool", "dynamic_beta_per_actor", "per_actor_covariate_idx",
			"per_actor_identifiability", "keep_per_actor", "time_index", "period_exposure",
			"ordinal_cutpoints", "sampler"
		),
		envir = environment(),
		inherits = FALSE
	)
	.lame_refit_options$prior <- .lame_input_prior
	.lame_refit_data <- list(Xdyad = Xdyad, Xrow = Xrow, Xcol = Xcol)
	# snapshot the user's data before internal conversion so update.lame can refit the original input
	# (only with freeze_call = TRUE)
	if (isTRUE(freeze_call)) {
		.lame_freeze_snapshot <- list(
			Y = Y,
			Xdyad = Xdyad,
			Xrow = Xrow,
			Xcol = Xcol
		)
	} else {
		.lame_freeze_snapshot <- NULL
	}
	mode <- match.arg(mode)
	bip <- identical(mode, "bipartite")
	# validate the family early so every route, ALS included, gets the same amen-era aliases
	valid_families <- c(
		"normal", "binary", "ordinal",
		"poisson"
	)
	amen_aliases <- c(
		nrm = "normal", bin = "binary", ord = "ordinal",
		pois = "poisson"
	)
	if (length(family) == 1L && is.character(family) &&
			family %in% names(amen_aliases)) {
		new_family <- unname(amen_aliases[family])
		# announce the alias once per session
		if (!isTRUE(.lame_state$family_alias_msg_shown)) {
			cli::cli_inform(c(
				"i" = "{.arg family} = {.val {family}} (amen-style) accepted as alias for {.val {new_family}}.",
				"i" = "Use {.code family = \"{new_family}\"} to avoid the alias message.",
				"i" = "This note is shown once per session."
			))
			.lame_state$family_alias_msg_shown <- TRUE
		}
		family <- new_family
		.lame_refit_options$family <- family
	}
	if (length(family) != 1L || !is.character(family) ||
			!family %in% valid_families) {
		cli::cli_abort(c(
			"{.arg family} = {.val {family}} is not a recognised family.",
			"i" = "Choose one of: {.val {valid_families}}."
		))
	}
	# dynamic_beta_kind, with "random_walk" as an alias for "rw1"
	if (length(dynamic_beta_kind) > 1L) dynamic_beta_kind <- dynamic_beta_kind[[1L]]
	if (identical(dynamic_beta_kind, "random_walk")) dynamic_beta_kind <- "rw1"
	if (!dynamic_beta_kind %in% c("ar1", "rw1", "rw2", "matern32")) {
		cli::cli_abort(c(
			"{.arg dynamic_beta_kind} must be one of {.val ar1}, {.val rw1}, {.val rw2}, {.val matern32}.",
			"i" = "Got {.val {dynamic_beta_kind}}.",
			"i" = "{.val random_walk} is accepted as an alias for {.val rw1}."
		))
	}
	dynamic_beta_kind_requested <- dynamic_beta_kind
	# dynamic_uv_kind: "ar1" smooth drift, or the "snap" and "t" transition models
	dynamic_uv_kind <- match.arg(dynamic_uv_kind)
	if (!isTRUE(dynamic_uv) && !identical(dynamic_uv_kind, "ar1")) {
		cli::cli_abort(c(
			"{.arg dynamic_uv_kind = \"{dynamic_uv_kind}\"} requires {.arg dynamic_uv = TRUE}.",
			"i" = "Set {.arg dynamic_uv = TRUE} or leave {.arg dynamic_uv_kind} at {.val ar1}."
		))
	}
	dynamic_uv_kind_requested <- dynamic_uv_kind
	if (!is.logical(dynamic_rho) || length(dynamic_rho) != 1L || is.na(dynamic_rho)) {
		cli::cli_abort("{.arg dynamic_rho} must be TRUE or FALSE.")
	}
	# dynamic_ab centres the effects per period, so the intercept carries the period shift (see ?lame)
	dynamic_beta_user <- dynamic_beta
	dynamic_beta <- .lame_ab_dynamic_intercept(dynamic_beta, dynamic_ab, intercept)
	dynamic_intercept_from_ab <- !identical(dynamic_beta, dynamic_beta_user)
	# the rule-added intercept is rw1 when the kind is ar1; with no other dynamic block the whole fit is rw1
	dynamic_beta_kind_intercept <- NULL
	if (dynamic_intercept_from_ab && identical(dynamic_beta_kind, "ar1")) {
		user_dyn_none <- is.null(dynamic_beta_user) ||
			(is.logical(dynamic_beta_user) && length(dynamic_beta_user) == 1L && isFALSE(dynamic_beta_user))
		if (user_dyn_none) dynamic_beta_kind <- "rw1" else dynamic_beta_kind_intercept <- "rw1"
	}
	dynamic_beta_requested_global <- !is.null(dynamic_beta) &&
		!(is.logical(dynamic_beta) && length(dynamic_beta) == 1L && isFALSE(dynamic_beta))
	# an actor with no observed cell in any period, once covariate missingness is carried into Y,
	# leaves a sampled fit; its chains, its fast-route start and its refits see the reduced data
	dropped_actors <- NULL
	if (!identical(method[1L], "als")) {
		dropped <- .lame_drop_empty_actors(Y, Xdyad, Xrow, Xcol, bip, symmetric, longitudinal = TRUE)
		if (!is.null(dropped$dropped)) {
			Y <- dropped$Y
			Xdyad <- dropped$Xdyad
			Xrow <- dropped$Xrow
			Xcol <- dropped$Xcol
			.lame_refit_data <- list(Xdyad = Xdyad, Xrow = Xrow, Xcol = Xcol)
			dropped_actors <- dropped$dropped
		}
		rm(dropped)
	}
	# choose the sampler or the fast route
	method <- match.arg(method)
	if (identical(sampler, "tempered")) return(.lame_tempered_fit(environment()))
	als_stability <- match.arg(als_stability)
	if (!is.numeric(als_max_iter) || length(als_max_iter) != 1L ||
			anyNA(als_max_iter) || als_max_iter <= 0 ||
			!isTRUE(all.equal(als_max_iter, round(als_max_iter)))) {
		cli::cli_abort("{.arg als_max_iter} must be a positive integer.")
	}
	als_max_iter <- as.integer(als_max_iter)
	if (!is.null(als_tol) &&
			(!is.numeric(als_tol) || length(als_tol) != 1L ||
					!is.finite(als_tol) || als_tol <= 0)) {
		cli::cli_abort("{.arg als_tol} must be NULL or a positive finite number.")
	}
	# ALS tuning knobs default to NULL so each route keeps its own default and refuses values it cannot honour
	als_opt <- function(value, arg, allowed) {
		if (is.null(value)) return(NULL)
		if (!is.character(value) || length(value) != 1L || !value %in% allowed) {
			cli::cli_abort("{.arg {arg}} must be NULL or one of {.val {allowed}}.")
		}
		value
	}
	als_lowrank_method <- als_opt(
		als_lowrank_method,
		"als_lowrank_method",
		c("mm", "als", "hybrid")
	)
	als_linear_solver <- als_opt(
		als_linear_solver,
		"als_linear_solver",
		c("eigen", "qr", "auto")
	)
	if (identical(method, "als")) {
		# the fast route returns actors as the sampler does, sorted by name
		als_sorted <- .ae_sort_panel_actors(Y, Xdyad, Xrow, Xcol, identical(mode, "bipartite"))
		Y <- als_sorted$Y
		Xdyad <- als_sorted$Xdyad
		Xrow <- als_sorted$Xrow
		Xcol <- als_sorted$Xcol
		# check family support before the intercept guard, since the ordinal default sets intercept = FALSE itself
		if (!family %in% .ae_supported_families) {
			supported <- .ae_supported_families
			cli::cli_abort(c(
				"family = {.val {family}} is not supported by the ALS estimator.",
				"i" = "Supported families: {.val {supported}}.",
				"i" = "Use {.code method = \"mcmc\"} to fit {.val {family}} models longitudinally."
			))
		}
		# poisson responses are counts on the ALS route too
		if (identical(family, "poisson")) .lame_check_poisson_counts(Y)
		if (isTRUE(dynamic_rho)) {
			cli::cli_abort(
				c(
					"{.arg dynamic_rho = TRUE} is not supported with {.code method = \"als\"}.",
					"i" = "ALS uses one pooled residual dyadic correlation; its per-period correlations are residual diagnostics.",
					"i" = "Use {.code method = \"mcmc\"} with static latent positions ({.code dynamic_uv = FALSE}) for period-specific reciprocity."
				),
				class = "lame_als_dynamic_rho"
			)
		}
		if (!isTRUE(intercept)) {
			cli::cli_abort(c(
				"{.fn lame} {.arg method} = {.val als} does not currently support {.code intercept = FALSE}.",
				"i" = "Use {.code method = \"mcmc\"} for a no-intercept longitudinal fit, or keep the ALS intercept and center covariates as needed."
			))
		}
		bootstrap_type <- match.arg(bootstrap_type)
		if (!is.numeric(bootstrap) || length(bootstrap) != 1L || bootstrap < 0L ||
				!isTRUE(all.equal(bootstrap, round(bootstrap)))) {
			cli::cli_abort("{.arg bootstrap} must be a non-negative integer (0 = no bootstrap).")
		}
		bootstrap <- as.integer(bootstrap)
		multistart <- match.arg(multistart)
		# only the static lame_als() route reruns from several starts
		warn_als_no_multistart <- function(route) {
			if (multistart != "none") {
				cli::cli_warn(c(
					"{.arg multistart} is not available for {route} and is ignored.",
					"i" = "{.arg als_stability} is still available for start-sensitivity checks."
				))
			}
		}
		dynamic_beta_requested <- !is.null(dynamic_beta) &&
			!(is.logical(dynamic_beta) && length(dynamic_beta) == 1L && isFALSE(dynamic_beta))
		als_user_args <- names(as.list(mc))[-1L]
		warn_als_mcmc_controls <- function(route) {
			ignored <- intersect(
				als_user_args,
				c(
					"nscan", "burn", "odens", "g", "keep_snap_draws",
					"save_log_lik", "posterior_opts",
					"log_lik_path", "log_lik_chunk_size",
					"log_lik_method", "start_vals", "periodic_save", "out_file",
					"save_interval", "freeze_call",
					"dynamic_beta_per_actor", "per_actor_covariate_idx",
					"per_actor_identifiability", "keep_per_actor",
					"period_exposure", "max_seconds", "checkpoint_path",
					"checkpoint_every", "ordinal_cutpoints"
				)
			)
			if (length(ignored) > 0L) {
				ignored_text <- paste(ignored, collapse = ", ")
				cli::cli_warn(c(
					"{.fn lame} {.arg method} = {.val als}: ignored MCMC-only arguments on the {route} route: {ignored_text}.",
					"i" = "Use {.code method = \"mcmc\"} if you need those sampler controls."
				))
			}
		}
		# no ALS route for the snap kind (.lame_snap_als_refuse), nor for the t kind on bipartite panels
		if (isTRUE(dynamic_uv) && identical(dynamic_uv_kind, "snap")) {
			.lame_snap_als_refuse(if (bip) "bipartite" else if (isTRUE(symmetric)) "symmetric" else "directed")
		}
		if (isTRUE(dynamic_uv) && identical(dynamic_uv_kind, "t") && bip) {
			.lda_refuse_bipartite_t()
		}
		dyn_requested <- character()
		if (isTRUE(dynamic_uv)) dyn_requested <- c(dyn_requested, "dynamic_uv")
		if (isTRUE(dynamic_ab)) dyn_requested <- c(dyn_requested, "dynamic_ab")
		if (isTRUE(dynamic_rho)) dyn_requested <- c(dyn_requested, "dynamic_rho")
		if (dynamic_beta_requested) {
			dyn_requested <- c(dyn_requested, "dynamic_beta")
		}
		# static lame_als() uses one latent rank
		R_als <- R
		R_row_als <- R_row
		R_col_als <- R_col
		if (!is.null(R_row) || !is.null(R_col)) {
			rr <- R_row %||% R; rc <- R_col %||% R
			if (rr != rc && !(length(dyn_requested) > 0L &&
					identical(mode, "bipartite"))) {
				cli::cli_warn(c(
					"{.arg R_row} ({rr}) != {.arg R_col} ({rc}), but the ALS estimator uses a single latent dimension.",
					"i" = "Using {.code R = {max(rr, rc)}} for the ALS fit (the larger of the two)."
				))
			}
			R_als <- max(rr, rc, R)
			R_row_als <- rr
			R_col_als <- rc
		}
		if (length(dyn_requested) > 0L) {
			warn_als_mcmc_controls("dynamic ALS")
			warn_als_no_multistart("dynamic ALS")
			if (!is.null(als_linear_solver)) {
				cli::cli_abort(c(
					"{.arg als_linear_solver} is not available for dynamic ALS fits.",
					"i" = "The dynamic route solves whole-path blocks with its own eigen solver.",
					"i" = "Drop the argument, or use the static ALS route (no dynamic arguments) where it applies."
				))
			}
			dyn_args <- list(
				Y = Y,
				Xdyad = Xdyad,
				Xrow = Xrow,
				Xcol = Xcol,
				R = R_als,
				R_row = R_row_als,
				R_col = R_col_als,
				family = family,
				mode = mode,
				symmetric = symmetric,
				dynamic_ab = dynamic_ab,
				dynamic_uv = dynamic_uv,
				dynamic_uv_kind = dynamic_uv_kind,
				dynamic_beta = dynamic_beta,
				dynamic_beta_kind = dynamic_beta_kind,
				prior = prior,
				bootstrap = bootstrap,
				bootstrap_type = bootstrap_type,
				bootstrap_block_length = bootstrap_block_length,
				stability = als_stability,
				bias_correct = als_estimator,
				time_index = time_index,
				max_iter = als_max_iter,
				tol = if (is.null(als_tol)) 5e-5 else als_tol,
				verbose = verbose,
				seed = seed,
				call = mc
			)
			# pass the factor solver only when one was asked for, so the fitter can tell it from its own default
			if (!is.null(als_lowrank_method)) {
				dyn_args$lowrank_method <- als_lowrank_method
			}
			# pass the sampler switches only when the caller set them; lame_dynamic_als() names those its route cannot honour
			for (nm in intersect(als_user_args, c("rvar", "cvar", "nvar", "dcor", "dynamic_beta_pool"))) {
				dyn_args[[nm]] <- get(nm, inherits = FALSE)
			}
			# pass the kind of the rule-added intercept, as in the sampler
			if (!is.null(dynamic_beta_kind_intercept)) dyn_args$beta_kind_intercept <- dynamic_beta_kind_intercept
			# a sparse or dense binary panel warns (.lame_fast_binary_warn); the sampler's warm start does not
			if (is.null(als_estimator)) .lame_fast_binary_warn(Y, family, mode, "lame")
			# quote = TRUE: the list already holds values, and `call` would otherwise be re-evaluated
			fit <- do.call(lame_dynamic_als, dyn_args, quote = TRUE)
			fit$call <- mc
			if (is.null(als_estimator)) .ae_coef_separation_warn(fit)
			if (!is.null(dynamic_beta_kind_intercept)) {
				fit$dynamic_beta_kind_by_block <- fit$dynamic$beta_kind_by_block %||%
					c(intercept = dynamic_beta_kind_intercept)
			}
			return(fit)
		}
		user_args <- names(as.list(mc))[-1L]
		forwarded <- c(
			"Y", "Xdyad", "Xrow", "Xcol", "R", "R_row", "R_col",
			"family", "mode", "symmetric",
			"bootstrap", "bootstrap_type",
			"bootstrap_block_length", "bootstrap_seed",
			"als_stability", "als_max_iter", "als_tol",
			"als_lowrank_method", "als_linear_solver",
			"multistart", "dcor",
			"verbose", "seed", "method", "intercept", "prior",
			# the dynamic flags choose between the static and dynamic ALS estimators
			"dynamic_uv", "dynamic_ab", "dynamic_rho",
			"dynamic_beta", "dynamic_beta_kind", "dynamic_uv_kind",
			# cosmetic MCMC args with no ALS equivalent
			"plot", "model.name"
		)
		dropped <- setdiff(user_args, forwarded)
		if (length(dropped) > 0L) {
			cli::cli_warn(c(
				"{.fn lame} {.arg method} = {.val als}: ignored {length(dropped)} arguments that apply only to the MCMC path: {.arg {dropped}}.",
				"i" = "Use {.code method = \"mcmc\"} (the default) if you need custom MCMC-only features."
			))
		}
		fit <- lame_als(
			Y = Y,
			Xdyad = Xdyad,
			Xrow = Xrow,
			Xcol = Xcol,
			R = R_als,
			family = family,
			mode = mode,
			symmetric = symmetric,
			bootstrap = bootstrap,
			bootstrap_type = bootstrap_type,
			bootstrap_block_length = bootstrap_block_length,
			bootstrap_seed = bootstrap_seed,
			multistart = multistart,
			linear_solver = if (is.null(als_linear_solver)) "eigen" else
				als_linear_solver,
			max_iter = als_max_iter,
			tol = if (is.null(als_tol)) 1e-6 else als_tol,
			verbose = verbose,
			seed = seed,
			dcor = dcor,
			prior = prior
		)
		fit$call <- mc
		return(fit)
	}
	# dynamic "ar1" positions start from the deterministic dynamic ALS solution unless start values are given,
	# since the cold start can settle on too little persistence; prior$als_start = FALSE keeps the cold start.
	# a start that is not finite or leaves prior$uv_max_abs is dropped
	als_start_used <- FALSE
	# a rule-added dynamic intercept keeps the ALS start (its path starts flat at the ALS level)
	dyn_beta_req <- !is.null(dynamic_beta_user) &&
		!(is.logical(dynamic_beta_user) && length(dynamic_beta_user) == 1L && isFALSE(dynamic_beta_user))
	if (is.null(start_vals) && isTRUE(dynamic_uv) && dynamic_uv_kind %in% c("ar1", "t") &&
			!isTRUE(symmetric) && !identical(mode, "bipartite") &&
			(family %in% c("normal", "poisson", "binary") && isTRUE(intercept) || identical(family, "ordinal")) &&
			!isTRUE(dynamic_rho) &&
			is.null(dynamic_beta_per_actor) && !dyn_beta_req &&
			!isFALSE(prior[["als_start"]])) {
		als_call <- .mc_eval
		als_call$method <- "als"
		# a "t" chain starts from the AR(1) solution
		als_call$dynamic_uv_kind <- "ar1"
		# moving effects with both margins off run as the fit without them (below), and so does their start
		if (!isTRUE(rvar) && !isTRUE(cvar)) als_call$dynamic_ab <- NULL
		als_call$verbose <- FALSE
		als_call$plot <- FALSE
		als_call$gof <- FALSE
		for (nm in intersect(
			names(als_call),
			c(
				"nscan", "burn", "odens", "seed", "start_vals", "periodic_save",
				"out_file", "save_interval", "model.name", "save_log_lik",
				"posterior_opts", "log_lik_method", "log_lik_path",
				"log_lik_chunk_size", "keep_snap_draws", "g", "bootstrap",
				"bootstrap_type", "multistart", "prior"
			)
		)) {
			als_call[[nm]] <- NULL
		}
		# the start is the penalised point estimate of the dynamic fast route, asked for on prior
		als_call$prior <- structure(list(), lame_als_estimator = "none")
		# its paths take the gaps of time_index as the sampler's do
		t_als <- proc.time()[["elapsed"]]
		# a fit that stops short of its criterion still gives a usable start; the checks below drop unusable ones
		# computed once for all chains of a multi-chain call (.lame_startup_value)
		als_env <- parent.frame()
		# ordinal starts from a normal fit to per-period normal scores (periods stick at U = V = 0);
		# a panel that left actors out starts from a fit of the data it keeps
		if (identical(family, "ordinal") || !is.null(dropped_actors)) {
			als_env <- new.env(parent = als_env)
			assign(
				".lame_als_latent",
				if (identical(family, "ordinal")) .lame_zscore_panel(Y) else Y,
				envir = als_env
			)
			assign(".lame_als_xdyad", Xdyad, envir = als_env)
			assign(".lame_als_xrow", Xrow, envir = als_env)
			assign(".lame_als_xcol", Xcol, envir = als_env)
			als_call$Y <- as.name(".lame_als_latent")
			als_call$Xdyad <- as.name(".lame_als_xdyad")
			als_call$Xrow <- as.name(".lame_als_xrow")
			als_call$Xcol <- as.name(".lame_als_xcol")
		}
		if (identical(family, "ordinal")) {
			als_call$family <- "normal"
			als_call$intercept <- NULL
			als_call$ordinal_cutpoints <- NULL
		}
		als_fit <- .lame_startup_value(
			"als_start",
			als_call,
			function() tryCatch(
				suppressWarnings(suppressMessages(eval(als_call, als_env))),
				lame_als_convergence = function(e) e$fit,
				error = function(e) NULL
			)
		)
		if (!is.null(als_fit)) {
			sv <- tryCatch(als_start_vals(als_fit), error = function(e) NULL)
			# the normal fit is on another scale: an ordinal chain keeps only its positions and AR(1) terms
			if (identical(family, "ordinal") && is.list(sv)) {
				sv <- sv[intersect(names(sv), c("U", "V", "rho_uv", "sigma_uv"))]
			}
			sv_num <- if (is.list(sv)) unlist(
				lapply(sv, function(z) if (is.numeric(z)) as.numeric(z) else NULL)
			) else NA_real_
			uv_cap <- as.numeric(prior$uv_max_abs %||% Inf)
			sv_ok <- is.list(sv) && !is.null(sv$U) && length(sv_num) > 0L &&
				all(is.finite(sv_num)) &&
				max(abs(sv$U), abs(sv[["V"]] %||% 0)) <= uv_cap
			if (isTRUE(sv_ok)) {
				start_vals <- sv
				als_start_used <- TRUE
				if (isTRUE(verbose)) {
					cli::cli_inform("Dynamic positions start from a dynamic ALS fit ({round(proc.time()[['elapsed']] - t_als, 1)} s).")
				}
			}
		}
		rm(als_call, als_fit)
	}
	log_lik_method <- match.arg(log_lik_method)
	keep_snap_draws <- match.arg(keep_snap_draws)
	# ordinal cutpoints use either data-induced thresholds or explicit MH updates
	ordinal_cutpoints <- match.arg(ordinal_cutpoints)
	if (identical(ordinal_cutpoints, "explicit") && family != "ordinal") {
		cli::cli_warn(c(
			"{.arg ordinal_cutpoints} = {.val explicit} only takes effect when {.code family = \"ordinal\"}.",
			"i" = "Argument ignored for {.code family = \"{family}\"}."
		))
		ordinal_cutpoints <- "data_induced"
	}
	.lame_explicit_ordinal_support(
		family,
		ordinal_cutpoints,
		bip,
		symmetric,
		dcor || isTRUE(dynamic_rho)
	)
	.lame_validate_score_request(
		family,
		ordinal_cutpoints,
		log_lik_method,
		isTRUE(save_log_lik) || identical(save_log_lik, "chunked")
	)
	if (identical(log_lik_method, "observed_approx") && family == "ordinal" &&
			!identical(ordinal_cutpoints, "explicit") && (isTRUE(save_log_lik) || identical(save_log_lik, "chunked"))) {
		# data-induced ordinal scores are read at the observed category shares; say so once per fit
		cli::cli_inform(c(
			"i" = "{.arg log_lik_method} = {.val observed_approx}: cumulative-probit scores at cutpoints set from the observed category shares.",
			"!" = "They are approximate diagnostics, not the rank likelihood the fit uses; {.fn loo} and {.fn waic} refuse them."
		))
	}
	dynamic_beta_pool <- match.arg(dynamic_beta_pool)
	# dynamic_beta_pool "none" runs per-block updates; "rho", "sigma" and "both" add a hierarchical pool across blocks
	if (!is.null(time_index)) {
		if (!is.numeric(time_index)) {
			cli::cli_abort("{.arg time_index} must be numeric.")
		}
		if (any(diff(time_index) <= 0)) {
			cli::cli_abort("{.arg time_index} must be strictly increasing.")
		}
		# unequal gaps use the joint Gaussian sampler
	}
	if (!is.null(period_exposure)) {
		if (!is.numeric(period_exposure) || any(!is.finite(period_exposure)) ||
				any(period_exposure < 0)) {
			cli::cli_abort("{.arg period_exposure} must be a non-negative finite numeric vector.")
		}
		if (family != "poisson" && any(period_exposure != 1)) {
			cli::cli_abort(c(
				"{.arg period_exposure} != 1 is currently meaningful only for {.code family = \"poisson\"}.",
				"i" = "Got {.val {family}} family with non-trivial exposure.",
				"i" = "For other families, scale {.arg Y} manually or use a covariate offset."
			))
		}
	}
	# poisson exposures are active only when some value differs from one
	poisson_exposure_active <- !is.null(period_exposure) &&
		identical(family, "poisson") &&
		any(period_exposure != 1)
	# dynamic_beta_per_actor: pairwise contrast FFBS with sum-to-zero per period
	per_actor_identifiability <- match.arg(per_actor_identifiability)
	keep_per_actor <- match.arg(keep_per_actor)
	per_actor_active <- !is.null(dynamic_beta_per_actor)
	if (per_actor_active) {
		if (!is.character(dynamic_beta_per_actor) ||
				!dynamic_beta_per_actor %in% c("row", "col")) {
			cli::cli_abort("{.arg dynamic_beta_per_actor} must be one of {.val NULL}, {.val row}, or {.val col}.")
		}
		if (isTRUE(symmetric)) cli::cli_abort("Actor-specific row or column coefficient paths require a directed or bipartite model.")
		if (!is.null(time_index) && any(abs(diff(as.numeric(time_index)) - 1) > 1e-10))
			cli::cli_abort("Actor-specific coefficient paths currently require unit-spaced periods.")
		if (!is.numeric(per_actor_covariate_idx) || length(per_actor_covariate_idx) != 1L ||
				!is.finite(per_actor_covariate_idx) || per_actor_covariate_idx != floor(per_actor_covariate_idx) ||
				per_actor_covariate_idx < 1L) {
			cli::cli_abort("{.arg per_actor_covariate_idx} must be a positive integer.")
		}
	}
	# max_seconds and checkpointing
	if (!is.null(max_seconds) && (!is.numeric(max_seconds) || max_seconds <= 0)) {
		cli::cli_abort("{.arg max_seconds} must be a positive number or {.val Inf}.")
	}
	if (!is.null(checkpoint_path)) {
		ck_dir <- dirname(checkpoint_path)
		if (!dir.exists(ck_dir)) dir.create(ck_dir, recursive = TRUE, showWarnings = FALSE)
	}
	if (!is.numeric(checkpoint_every) || checkpoint_every <= 0) {
		cli::cli_abort("{.arg checkpoint_every} must be a positive integer.")
	}
	.lame_terminated_early <- FALSE
	# convert a 3d Y array to list format
	if (is.array(Y) && length(dim(Y)) == 3L) {
		dn <- dimnames(Y)
		Y <- lapply(seq_len(dim(Y)[3]), function(t) {
			mat <- Y[, , t]
			if (!is.null(dn)) {
				rownames(mat) <- dn[[1]]
				colnames(mat) <- dn[[2]]
			}
			mat
		})
		if (!is.null(dn) && !is.null(dn[[3]])) {
			names(Y) <- dn[[3]]
		}
	}
	# split a 4-D Xdyad ([n, n, p, T], the amen layout) into a list of [n, n, p] arrays, keeping slice names
	if (!is.null(Xdyad) && is.array(Xdyad) && length(dim(Xdyad)) == 4L) {
		dn <- dimnames(Xdyad)
		Xdyad <- lapply(seq_len(dim(Xdyad)[4L]), function(tt) {
			sl <- array(Xdyad[, , , tt], dim = dim(Xdyad)[1:3])
			if (!is.null(dn)) dimnames(sl) <- dn[1:3]
			sl
		})
		if (!is.null(dn) && !is.null(dn[[4L]])) names(Xdyad) <- dn[[4L]]
	}
	# validate Y and the key MCMC arguments up front
	if (!is.list(Y) || length(Y) == 0L) {
		cli::cli_abort("{.arg Y} must be a non-empty list of relational matrices (or a 3D array).")
	}
	obs_y <- unlist(lapply(Y, function(y) y[is.finite(y)]), use.names = FALSE)
	if (length(obs_y) == 0L) {
		cli::cli_abort("{.arg Y} has no observed (non-missing, finite) values.")
	}
	if (length(nscan) != 1L || anyNA(nscan) || nscan < 1L) {
		cli::cli_abort("{.arg nscan} must be a positive integer (post-burn-in iterations).")
	}
	if (length(burn) != 1L || anyNA(burn) || burn < 0L) {
		cli::cli_abort("{.arg burn} must be a non-negative integer.")
	}
	if (length(odens) != 1L || anyNA(odens) || odens < 1L || odens > nscan) {
		cli::cli_abort(c(
			"{.arg odens} must be a positive integer no greater than {.arg nscan} = {nscan}.",
			"i" = "Otherwise no posterior draws would be stored."
		))
	}
	# poisson responses are non-negative integer counts
	if (family == "poisson") .lame_check_poisson_counts(obs_y)
	# a constant response cannot be fit under any family (as in ame())
	{
		eff_y <- if (family %in% "binary") 1 * (obs_y > 0) else obs_y
		if (length(unique(eff_y)) == 1L) {
			cli::cli_abort(c(
				"{.arg Y} is constant; there is no relational variation to model.",
				"i" = "Every observed cell equals {.val {unique(eff_y)}}."
			))
		}
	}
	# binary threshold via 1*(y>0); warn when counts are collapsed
	if (family %in% "binary") {
		uy <- unique(obs_y)
		if (any(!uy %in% c(0, 1))) {
			cli::cli_warn(c(
				"{.arg family} = {.val {family}} but {.arg Y} contains values other than 0/1.",
				"i" = "{.arg Y} will be thresholded to {.code 1 * (Y > 0)}; if you meant counts, use {.val poisson}, or {.val ordinal}/{.val normal} as appropriate."
			))
		}
	}
	if (family == "normal") {
		uy <- unique(obs_y)
		if (length(uy) <= 2L && all(uy %in% c(0, 1))) {
			cli::cli_inform(c(
				"i" = "{.arg Y} looks binary (values in {.val {{0, 1}}}) but {.arg family} = {.val normal}.",
				"i" = "If this is a 0/1 network, pass {.code family = \"binary\"}."
			))
		}
	}
	if (burn > nscan) {
		cli::cli_warn(c(
			"{.arg burn} = {burn} is greater than {.arg nscan} = {nscan}.",
			"i" = "Most iterations will be discarded; consider {.arg burn} <= {.arg nscan}."
		))
	}
	# AR(1) dynamics need at least two time slices
	if ((isTRUE(dynamic_uv) || isTRUE(dynamic_ab) || isTRUE(dynamic_rho)) && length(Y) < 2L) {
		cli::cli_abort(c(
			"{.arg dynamic_uv}, {.arg dynamic_ab}, and {.arg dynamic_rho} require at least 2 time periods.",
			"i" = "Got {length(Y)} slice{?s}; use {.fn ame} for a single cross-section, or supply more periods."
		))
	}
	# events per actor-period, the information that per-period effects, the level of a saturating
	# panel and the dyadic correlation rest on; warn up front when per-period effects are prior-driven
	.per_actor_period <- NA_real_
	.per_actor_total <- NA_real_
	if (family %in% c("binary", "poisson") && is.list(Y) && length(Y) >= 2L) {
		.events_per_period <- suppressWarnings(vapply(Y, function(m) {
			sum(as.matrix(m) > 0, na.rm = TRUE)
		}, numeric(1)))
		.rows_per_period <- vapply(Y, NROW, numeric(1))
		.events_per_actor_period <- ifelse(
			.rows_per_period > 0,
			.events_per_period / pmax(.rows_per_period, 1),
			NA_real_
		)
		.per_actor_period <- mean(.events_per_actor_period, na.rm = TRUE)
		# events per row actor over the panel, an actor present in fewer periods counting at its own share
		.row_names <- lapply(Y, rownames)
		.n_row_actors <- if (all(!vapply(.row_names, is.null, logical(1)))) {
			length(unique(unlist(.row_names)))
		} else max(.rows_per_period)
		if (.n_row_actors > 0) .per_actor_total <- sum(.events_per_period, na.rm = TRUE) / .n_row_actors
	}
	# a supplied effects prior (Sab0, eta0 or etaab): the effect variances are reported under it
	.ab_prior_supplied <- .lame_ab_prior_given(.lame_input_prior)
	# what the fit will not report, said before it runs
	for (st_ in .lame_ab_statements(list(
		family = family,
		mode = if (bip) "bipartite" else "unipartite",
		dynamic_ab = isTRUE(dynamic_ab),
		events_per_actor_period = .per_actor_period,
		prior_supplied = .ab_prior_supplied,
		R = R,
		ab_prior_text = .lame_ab_prior_text(list(prior = .lame_input_prior))
	))) {
		cli::cli_inform(c("i" = "{st_}"))
	}
	# the dynamic position kernel whitens each dyad's residual pair by one rho, so it cannot carry a period-varying rho
	if (isTRUE(dcor) && !isTRUE(bip) && !isTRUE(symmetric) && isTRUE(dynamic_uv) &&
			isTRUE(dynamic_rho)) {
		cli::cli_abort(c(
			"{.arg dynamic_rho} is not available with {.arg dynamic_uv = TRUE}.",
			"i" = "The dynamic position kernel whitens each dyad pair by a single {.code rho}; fit static positions ({.code dynamic_uv = FALSE}) for a period-varying {.code rho}."
		))
	}
	# note a panel with few mutual dyads; this does not change the likelihood
	if (isTRUE(dcor) && !isTRUE(bip) && !isTRUE(symmetric) &&
			family %in% c("binary", "poisson") && is.list(Y) && length(Y) >= 1L) {
		.mutual_per_period <- suppressWarnings(vapply(Y, function(m) {
			m <- as.matrix(m)
			if (nrow(m) != ncol(m)) return(NA_real_)
			sum(m > 0 & t(m) > 0, na.rm = TRUE) / 2
		}, numeric(1)))
		.mutual <- mean(.mutual_per_period, na.rm = TRUE)
		if (is.finite(.mutual) && .mutual < 1) {
			cli::cli_inform(c(
				"i" = "This panel has about {round(.mutual, 1)} mutual dyads per period, so the data inform the dyadic correlation {.code rho} mainly through the absence of mutual ties.",
				"i" = .lame_rho_few_mutual_text
			))
		}
		# fewer than 30 mutual dyads in total, with at least one per period on average
		.mutual_total <- sum(.mutual_per_period, na.rm = TRUE)
		if (is.finite(.mutual) && .mutual >= 1 && .mutual_total < 30) {
			cli::cli_inform(c(
				"i" = "This panel has {round(.mutual_total)} mutual dyads in total, so the data inform the dyadic correlation {.code rho} mainly through the absence of mutual ties.",
				"i" = .lame_rho_few_mutual_text
			))
		}
	}
	if (isTRUE(dynamic_rho)) {
		if (isTRUE(bip) || isTRUE(symmetric) || !isTRUE(dcor)) {
			cli::cli_abort("{.arg dynamic_rho} is for directed unipartite models with {.arg dcor = TRUE}.")
		}
		if (!identical(family, "normal")) {
			cli::cli_abort("{.arg dynamic_rho} is for {.code family = \"normal\"}.")
		}
	}
	# dynamic_beta needs at least two periods, like the other dynamics
	if (!is.null(dynamic_beta) &&
			!(is.logical(dynamic_beta) && length(dynamic_beta) == 1L && isFALSE(dynamic_beta)) &&
			length(Y) < 2L) {
		cli::cli_abort(c(
			"{.arg dynamic_beta} requires at least 2 time periods.",
			"i" = "Got {length(Y)} slice{?s}; use {.fn ame} for a single cross-section."
		))
	}
	if (isTRUE(bip)) .lame_refuse_bipartite_suv0(prior)
	if (isTRUE(symmetric) && !isTRUE(bip) && is.list(prior)) .lame_refuse_symmetric_suv0(prior)
	if (!isTRUE(symmetric) && !isTRUE(bip) && is.list(prior)) {
		if (is.null(R) || R < 1L) .lame_refuse_unused_suv0(prior, "the model has no multiplicative effects (R = 0)")
		else if (isTRUE(dynamic_uv)) .lame_refuse_unused_suv0(
			prior,
			"moving positions have an AR(1) prior with their own variance (sigma_uv_shape, sigma_uv_scale), not an inverse-Wishart covariance"
		)
	}
	# unknown prior-list keys usually mean a typo
	if (length(prior) > 0L && !is.null(names(prior))) {
		known_prior <- c(
			"Sab0", "eta0", "etaab", "Suv0", "kappa0",
			"s20",
			"ab_min_observed",
			"rho_uv_mean", "rho_uv_sd",
			"rho_ab_mean", "rho_ab_sd",
			"sigma_uv_shape", "sigma_uv_scale", "uv_var_shape", "uv_var_scale",
			"uv_max_abs", "G_max", "sigma_uv_max",
			"sigma_ab_shape", "sigma_ab_scale",
			"sigma_actor_shape", "sigma_actor_scale",
			"rho_actor_shape1", "rho_actor_shape2",
			"ab_var_cap",
			"uv_var_cap",
			"rho_beta_mean", "rho_beta_sd",
			"sigma_beta_shape", "sigma_beta_scale",
			"sigma_beta_init",
			"rho_beta_lower", "rho_beta_upper",
			"beta0_mean", "beta0_var",
			"matern32_length_scale",
			"snap_kappa", "snap_pi_a", "snap_pi_b", "t_nu",
			"uv_split_move", "ordinal_scale_move", "binary_scale_move", "binary_scale_every", "als_start",
			"chain_extensions"
		)
		bad <- setdiff(names(prior), known_prior)
		if (length(bad) > 0L) {
			cli::cli_warn(c(
				"Unknown {.arg prior} list element{?s}: {.val {bad}}.",
				"i" = "Recognised names: {.val {known_prior}}.",
				"i" = "Note: {.code g} is a top-level argument to {.fn lame}, not a {.arg prior} entry."
			))
		}
	}
	.lame_chain_check_prior(prior)
	for (nm_ in c("uv_split_move", "ordinal_scale_move", "binary_scale_move")) {
		if (!is.null(prior[[nm_]]) && (!is.logical(prior[[nm_]]) || length(prior[[nm_]]) != 1L || is.na(prior[[nm_]])))
			cli::cli_abort(paste0("prior$", nm_, " must be TRUE or FALSE."))
	}
	if (!is.null(prior[["binary_scale_every"]]) &&
			(!is.numeric(prior[["binary_scale_every"]]) || length(prior[["binary_scale_every"]]) != 1L ||
					!is.finite(prior[["binary_scale_every"]]) || prior[["binary_scale_every"]] < 1 ||
					prior[["binary_scale_every"]] != floor(prior[["binary_scale_every"]])))
		cli::cli_abort("prior$binary_scale_every must be a positive whole number.")
	# posterior_opts: warn on unknown keys and accept save_UV (as in ame()) as an alias for save_UV_draws
	if (!is.null(posterior_opts)) {
		if (!is.list(posterior_opts)) {
			cli::cli_abort(c(
				"{.arg posterior_opts} must be a list.",
				"i" = "Build it with {.fn posterior_options}, e.g. {.code posterior_opts = posterior_options(save_UV = TRUE)}."
			))
		}
		known_posterior_opts <- c(
			"save_UV", "save_UV_draws", "save_ab",
			"thin_UV", "thin_ab"
		)
		bad_opts <- setdiff(names(posterior_opts), known_posterior_opts)
		if (length(bad_opts) > 0L) {
			cli::cli_warn(c(
				"Unknown {.arg posterior_opts} list element{?s}: {.val {bad_opts}}.",
				"i" = "Recognised names: {.val {known_posterior_opts}}."
			))
		}
		if (isTRUE(posterior_opts$save_UV)) {
			posterior_opts$save_UV_draws <- TRUE
		}
		if (isTRUE(posterior_opts$save_ab)) {
			thin_ab <- posterior_opts[["thin_ab"]] %||% 1L
			if (!is.numeric(thin_ab) || length(thin_ab) != 1L ||
					!is.finite(thin_ab) || thin_ab < 1 || thin_ab != floor(thin_ab)) {
				cli::cli_abort("{.code posterior_opts$thin_ab} must be a positive integer.")
			}
			posterior_opts$thin_ab <- as.integer(thin_ab)
		}
	}
	# post-hoc gof(), posterior simulation and the pointwise log-likelihood need the saved additive and
	# latent draws, so keep them by default; a latent cube too large to keep is dropped further down
	posterior_opts_default <- is.null(posterior_opts)
	if (posterior_opts_default) {
		posterior_opts <- list(save_ab = TRUE, thin_ab = 1L, save_UV_draws = TRUE)
	}
	if (isTRUE(periodic_save) && is.null(out_file)) {
		cli::cli_abort(c(
			"{.arg periodic_save} = TRUE requires an {.arg out_file} path.",
			"i" = "Supply {.arg out_file} or set {.arg periodic_save} = FALSE."
		))
	}
	if (nscan %% odens != 0) { cli::cli_abort("{.arg nscan} must be a multiple of {.arg odens}.")}
	# set the seed locally and restore the global RNG stream on exit
	.had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
	.old_seed <- if (.had_seed) get(".Random.seed", envir = globalenv()) else NULL
	on.exit({
		if (.had_seed) {
			assign(".Random.seed", .old_seed, envir = globalenv())
		} else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
			rm(".Random.seed", envir = globalenv())
		}
	}, add = TRUE)
	set.seed(seed)
	# actors are identified by the row/column names of Y; unnamed matrices get default names,
	# assuming a fixed actor composition
	y_named <- vapply(Y, function(y) {
		!is.null(rownames(y)) || !is.null(colnames(y))
	}, logical(1))
	if (!any(y_named)) {
		# give Y and every covariate array the same default actor names
		nr0 <- nrow(Y[[1]]); nc0 <- ncol(Y[[1]])
		row_names_def <- if (bip) paste0("row", seq_len(nr0)) else paste0("a", seq_len(nr0))
		col_names_def <- if (bip) paste0("col", seq_len(nc0)) else row_names_def
		Y <- lapply(Y, function(y) {
			rownames(y) <- row_names_def; colnames(y) <- col_names_def; y
		})
		.apply_default_dimnames <- function(arr, row_nm, col_nm) {
			if (is.null(arr)) return(arr)
			d <- dim(arr)
			if (length(d) == 2L) {
				if (d[1] == length(row_nm)) rownames(arr) <- row_nm
				if (d[2] == length(col_nm)) colnames(arr) <- col_nm
			} else if (length(d) == 3L) {
				dn <- dimnames(arr); if (is.null(dn)) dn <- list(NULL, NULL, NULL)
				if (d[1] == length(row_nm) && is.null(dn[[1]])) dn[[1]] <- row_nm
				if (d[2] == length(col_nm) && is.null(dn[[2]])) dn[[2]] <- col_nm
				dimnames(arr) <- dn
			}
			arr
		}
		if (!is.null(Xdyad)) {
			Xdyad <- lapply(Xdyad, .apply_default_dimnames, row_names_def, col_names_def)
		}
		if (!is.null(Xrow)) {
			Xrow <- lapply(
				Xrow,
				.apply_default_dimnames,
				row_names_def,
				colnames(Xrow[[1]]) %||% character(0)
			)
		}
		if (!is.null(Xcol)) {
			Xcol <- lapply(
				Xcol,
				.apply_default_dimnames,
				col_names_def,
				colnames(Xcol[[1]]) %||% character(0)
			)
		}
	} else if (!all(y_named)) {
		cli::cli_abort(c(
			"Some {.arg Y} slices carry actor names and others do not.",
			"i" = "Give every slice row/column names, or leave them all unnamed (names are then generated automatically)."
		))
	} else {
		# covariate arrays without dimnames take Y's per-slice dimnames, so list_to_array sorts X and Y the same way.
		# Xcol inherits colnames(Y); Xrow and the first dimension of Xdyad inherit rownames(Y)
		.inherit_dimnames <- function(X, row_nm, col_nm) {
			if (is.null(X)) return(X)
			lapply(seq_along(X), function(t) {
				arr <- X[[t]]
				if (is.null(arr)) return(arr)
				rn <- row_nm[[t]] ; cn <- col_nm[[t]]
				d <- dim(arr)
				if (length(d) == 2L) {
					if (is.null(rownames(arr)) && !is.null(rn) && d[1] == length(rn))
						rownames(arr) <- rn
					if (is.null(colnames(arr)) && !is.null(cn) && d[2] == length(cn))
						colnames(arr) <- cn
				} else if (length(d) == 3L) {
					dn <- dimnames(arr); if (is.null(dn)) dn <- list(NULL, NULL, NULL)
					if (is.null(dn[[1L]]) && !is.null(rn) && d[1] == length(rn))
						dn[[1L]] <- rn
					if (is.null(dn[[2L]]) && !is.null(cn) && d[2] == length(cn))
						dn[[2L]] <- cn
					dimnames(arr) <- dn
				}
				arr
			})
		}
		y_rn <- lapply(Y, rownames)
		y_cn <- lapply(Y, colnames)
		y_no <- vector("list", length(Y))
		if (!is.null(Xdyad)) Xdyad <- .inherit_dimnames(Xdyad, y_rn, y_cn)
		if (!is.null(Xrow)) Xrow <- .inherit_dimnames(Xrow, y_rn, y_no)
		if (!is.null(Xcol)) Xcol <- .inherit_dimnames(Xcol, y_cn, y_no)
	}
	# a covariate that is entirely NA in every period can never be identified
	.lame_cov_na_audit <- function(lst, nm, dyadic) {
		if (is.null(lst) || !is.list(lst) || length(lst) == 0L) return(FALSE)
		has_na <- any(vapply(lst, anyNA, logical(1L)))
		p <- max(vapply(lst, function(x) {
			d <- dim(x)
			if (dyadic && length(d) == 3L) d[3L] else if (!dyadic && length(d) == 2L) d[2L] else 1L
		}, numeric(1L)))
		for (j in seq_len(p)) {
			# count only periods whose shape carries slice j (a 2-D dyadic element is a single covariate)
			slice_na <- vapply(lst, function(x) {
				d <- dim(x)
				if (dyadic && length(d) == 3L && d[3L] >= j) return(all(is.na(x[, , j])))
				if (dyadic && length(d) == 2L && j == 1L) return(all(is.na(x)))
				if (!dyadic && length(d) == 2L && d[2L] >= j) return(all(is.na(x[, j])))
				NA
			}, logical(1L))
			slice_na <- slice_na[!is.na(slice_na)]
			if (length(slice_na) > 0L && all(slice_na)) {
				cli::cli_abort(c(
					"{.arg {nm}} covariate {.val {j}} is entirely NA in every period.",
					"i" = "An all-NA covariate cannot be identified; drop it or supply values."
				))
			}
		}
		has_na
	}
	.lame_cov_na_audit(Xdyad, "Xdyad", dyadic = TRUE)
	.lame_cov_na_audit(Xrow, "Xrow", dyadic = FALSE)
	.lame_cov_na_audit(Xcol, "Xcol", dyadic = FALSE)
	# per-period checks on Y: rectangular slices need mode = "bipartite", and duplicated actor
	# names would scramble the name-based alignment below
	for (tt in seq_along(Y)) {
		if (!bip && nrow(Y[[tt]]) != ncol(Y[[tt]])) {
			cli::cli_abort(c(
				"{.arg Y} period {tt} is rectangular ({nrow(Y[[tt]])} x {ncol(Y[[tt]])}) but {.arg mode} = {.val unipartite}.",
				"i" = "Pass {.code mode = \"bipartite\"} for two-mode (rectangular) networks."
			))
		}
		dup <- unique(c(
			rownames(Y[[tt]])[duplicated(rownames(Y[[tt]]))],
			colnames(Y[[tt]])[duplicated(colnames(Y[[tt]]))]
		))
		if (length(dup) > 0L) {
			cli::cli_abort(c(
				"{.arg Y} period {tt} has duplicated actor name{?s}: {.val {head(dup, 5)}}.",
				"i" = "Actors are aligned by name across periods; every actor needs a unique name."
			))
		}
	}
	# actor sets
	if (bip) {
		row_actor_by_yr <- lapply(Y, rownames)
		colActorByYr <- lapply(Y, colnames)
		rowActorSet <- sort(unique(unlist(row_actor_by_yr)))
		colActorSet <- sort(unique(unlist(colActorByYr)))
		nA <- length(rowActorSet)
		nB <- length(colActorSet)
		# overlapping bipartite row and column names would label two different actors with the same key
		overlap <- intersect(rowActorSet, colActorSet)
		if (length(overlap) > 0L) {
			more <- if (length(overlap) > 5L) sprintf(" (and %d more)", length(overlap) - 5L) else ""
			cli::cli_warn(c(
				"{.arg mode} = {.val bipartite} but {length(overlap)} actor label{?s} appear{?s/} on both the row and column sides: {.val {head(overlap, 5)}}{more}.",
				"i" = "In bipartite networks the row and column actor sets should be disjoint; APM and BPM will carry the same label but refer to different actors.",
				"i" = "Rename to disambiguate (e.g. prefix row actors with {.val r_} and column actors with {.val c_}) or refit with {.code mode = \"unipartite\"} if the data is square."
			))
		}
		n <- nA
		actorSet <- rowActorSet
		actorByYr <- row_actor_by_yr
	} else {
		actorByYr <- lapply(Y, rownames)
		actorSet <- sort(unique(unlist(actorByYr)))
		n <- length(actorSet)
		nA <- nB <- n
	}
	.lame_presence_matrix <- function(actor_set, actors_by_period) {
		out <- matrix(
			FALSE,
			length(actor_set),
			length(actors_by_period),
			dimnames = list(actor_set, names(Y))
		)
		for (tt in seq_along(actors_by_period)) {
			out[actors_by_period[[tt]], tt] <- TRUE
		}
		out
	}
	.lame_transition_eligible <- function(presence) {
		out <- matrix(
			FALSE,
			nrow(presence),
			ncol(presence),
			dimnames = dimnames(presence)
		)
		if (ncol(presence) > 1L) {
			out[, -1L] <- presence[, -1L, drop = FALSE] &
				presence[, -ncol(presence), drop = FALSE]
		}
		out
	}
	if (bip) {
		snap_eligible_u <- .lame_transition_eligible(
			.lame_presence_matrix(rowActorSet, row_actor_by_yr)
		)
		snap_eligible_v <- .lame_transition_eligible(
			.lame_presence_matrix(colActorSet, colActorByYr)
		)
	} else {
		snap_presence <- .lame_presence_matrix(actorSet, actorByYr)
		snap_eligible_u <- .lame_transition_eligible(snap_presence)
		snap_eligible_v <- snap_eligible_u
	}

	# save points
	save_points <- .ame_sweeps_every(odens, burn, nscan + burn)
	save_points <- save_points[round(quantile(1:length(save_points), probs = seq(save_interval, 1, save_interval)))]

	check_format(Y = Y, Xdyad = Xdyad, Xrow = Xrow, Xcol = Xcol)

	N <- length(Y) ; pd_labs <- names(Y)
	# time_index and period_exposure need one entry per period
	if (!is.null(time_index) && length(time_index) != N) {
		cli::cli_abort(c(
			"{.arg time_index} must have one entry per period.",
			"i" = "{.arg Y} has {N} period{?s}, but {.arg time_index} has {length(time_index)}."
		))
	}
	if (!is.null(period_exposure) && length(period_exposure) != N) {
		cli::cli_abort(c(
			"{.arg period_exposure} must have one entry per period.",
			"i" = "{.arg Y} has {N} period{?s}, but {.arg period_exposure} has {length(period_exposure)}."
		))
	}
	if (!is.null(period_exposure)) for (t in which(period_exposure == 0)) {
		observed <- Y[[t]]
		if (!bip) diag(observed) <- NA_real_
		if (any(observed != 0, na.rm = TRUE))
			cli::cli_abort(c(
				"An observed positive count requires strictly positive {.arg period_exposure}.",
				"i" = "Zero exposure is valid only when every observed count in that period is zero."
			))
	}
	.lame_sym_y <- FALSE
	if (!bip) {
		Y <- lapply(Y, function(y) {diag(y) <- NA; return(y)})
		# symmetric data under the directed model: with a dyadic correlation its posterior concentrates near one
		# (refused for the normal family once the design is built)
		if (!isTRUE(symmetric)) {
			# per period: NA when no dyad has both cells observed, else whether every observed pair agrees
			sym_stat <- vapply(Y, function(y) {
				off <- y - t(y)
				f <- is.finite(off)
				if (!any(f)) NA else max(abs(off[f])) <= 1e-8
			}, logical(1))
			if (any(!is.na(sym_stat)) && all(sym_stat[!is.na(sym_stat)])) {
				.lame_sym_y <- TRUE
			}
		}
	}

	# a count sampler's default effects prior: one actor's weight at the fast route's effects
	# covariance for this call (.ame_pois_effects_prior)
	if (identical(family, "poisson") && !.lame_ab_prior_given(prior)) {
		prior <- .lame_startup_value(
			"pois_prior",
			list(prior, Y, Xdyad, Xrow, Xcol, R, mode, symmetric),
			function() .ame_pois_effects_prior(prior, Y, Xdyad, Xrow, Xcol, R, mode, symmetric, longitudinal = TRUE)
		)
	}
	# the start-up values of a multi-chain call are all computed by now
	.lame_startup_done()

	# convert into large array format
	if (bip) {
		arrayObj <- list_to_array_bipartite(rowActorSet, colActorSet, Y, Xdyad, Xrow, Xcol)
	} else {
		arrayObj <- list_to_array(actorSet, Y, Xdyad, Xrow, Xcol)
	}
	Y <- arrayObj$Y ; Xdyad <- arrayObj$Xdyad ; Xrow <- arrayObj$Xrow
	Xcol <- arrayObj$Xcol ; rm(arrayObj)
	# a symmetric model uses each distinct node covariate of Xrow and Xcol once, under a unique
	# name; when Xcol adds one or a name repeats, Xrow carries the merged set (R/design_array.R).
	# both were checked and placed on the actors by name above
	if (isTRUE(symmetric) && !bip && !(is.null(Xrow) && is.null(Xcol))) {
		periods <- function(X) if (!is.null(X)) lapply(seq_len(dim(X)[3L]), function(t) {
			matrix(X[, , t], dim(X)[1L], dim(X)[2L], dimnames = dimnames(X)[1:2])
		})
		sym_cov <- .lame_symmetric_node_covariates(periods(Xrow), periods(Xcol))
		if (sym_cov$changed) {
			dn <- dimnames(if (is.null(Xrow)) Xcol else Xrow)
			Xrow <- array(
				unlist(sym_cov$X, use.names = FALSE),
				c(length(dn[[1L]]), length(sym_cov$stems), length(sym_cov$X)),
				dimnames = list(dn[[1L]], sym_cov$stems, dn[[3L]])
			)
			Xcol <- NULL
		}
	}
	if (bip && is.list(Xdyad) && !is.null(Xdyad) && length(Xdyad) > 0) {
		pd_tmp <- dim(Xdyad[[1]])[3]
		# keep the per-slice covariate names of the first period
		slice_names <- dimnames(Xdyad[[1]])[[3]]
		Xdyad_4d <- array(
			NA,
			dim = c(nA, nB, pd_tmp, length(Xdyad)),
			dimnames = list(NULL, NULL, slice_names, NULL)
		)
		for (tt in seq_along(Xdyad)) {
			Xdyad_4d[, , , tt] <- Xdyad[[tt]]
		}
		Xdyad <- Xdyad_4d
		rm(Xdyad_4d)
	}
	if (bip) {
		# a cell whose covariates are missing (an actor absent from a period) is treated as unobserved
		# with its covariates set to zero, as in the unipartite design builder
		n_na_before <- sum(is.na(Y))
		if (is.array(Xdyad) && length(dim(Xdyad)) == 4L && anyNA(Xdyad)) {
			for (tt in seq_len(dim(Xdyad)[4L])) {
				Xt <- Xdyad[, , , tt, drop = FALSE]
				na_cov <- apply(is.na(Xt), c(1L, 2L), any)
				if (any(na_cov)) {
					Yt <- Y[, , tt]
					Yt[na_cov] <- NA
					Y[, , tt] <- Yt
					Xt[is.na(Xt)] <- 0
					Xdyad[, , , tt] <- Xt
				}
			}
		}
		if (is.array(Xrow) && length(dim(Xrow)) == 3L && anyNA(Xrow)) {
			for (tt in seq_len(dim(Xrow)[3L])) {
				na_row <- apply(is.na(Xrow[, , tt, drop = FALSE]), 1L, any)
				if (any(na_row)) Y[na_row, , tt] <- NA
			}
			Xrow[is.na(Xrow)] <- 0
		}
		if (is.array(Xcol) && length(dim(Xcol)) == 3L && anyNA(Xcol)) {
			for (tt in seq_len(dim(Xcol)[3L])) {
				na_col <- apply(is.na(Xcol[, , tt, drop = FALSE]), 1L, any)
				if (any(na_col)) Y[, na_col, tt] <- NA
			}
			Xcol[is.na(Xcol)] <- 0
		}
		.lame_inform_cov_na(sum(is.na(Y)) - n_na_before)
	}
	# g-prior parameter when not provided; `g` may be a scalar or a per-coefficient vector
	g_default <- length(g) == 1L && is.na(g)
	if (g_default) {
		# Zellner's g-prior default: for the unipartite panel prior g carries the unit of the response
		# (n^2 times its variance, as in ame()); bipartite and per-actor fits use g = n^2 since their prior is N(0, g s2)
		g <- n^2 * (if (isTRUE(bip) || !is.null(dynamic_beta_per_actor)) 1 else .lame_unit_var(Y, family))
	}
	# the unit of the response: 1 where the link fixes the latent scale, the response variance for the normal family.
	# starting values, several prior variances and the rails of the dynamic priors are written in it
	unit_var <- .lame_unit_var(Y, family)
	unit_sd <- sqrt(unit_var)
	weight_prior_var <- .lame_weight_prior_var(Y, family)
	rail_units <- .lame_rail_units(Y, family, bip, symmetric)
	# the interaction matrix is cut at 100 units of the response unless prior$G_max is set
	g_rail_default <- 100 * rail_units$G
	# prior variance of the initial dynamic coefficients: 10 in the unit of the response
	beta0_var_default <- .lame_beta0_var_default(Y, family)

	if (is.element(family, c("binary"))) { Y <- 1 * (Y > 0) }

	ab_obs_mask <- is.finite(Y)
	.lame_row_obs_ab <- apply(ab_obs_mask, 1L, sum)
	.lame_col_obs_ab <- apply(ab_obs_mask, 2L, sum)

	# symmetric = TRUE needs a symmetric Y: the sampler averages the two triangles
	if (symmetric && !bip) {
		off_max <- 0
		one_sided <- FALSE
		for (tt in seq_len(dim(Y)[3])) {
			Yt <- Y[, , tt]
			off <- Yt - t(Yt)
			if (any(is.finite(off))) off_max <- max(off_max, max(abs(off), na.rm = TRUE))
			ut <- upper.tri(Yt) ; lt <- lower.tri(Yt)
			if ((sum(is.finite(Yt[ut])) == 0L) != (sum(is.finite(Yt[lt])) == 0L)) {
				one_sided <- TRUE
			}
		}
		if (off_max > 1e-8) {
			cli::cli_abort(c(
				"{.arg symmetric} = TRUE, but {.arg Y} is not symmetric (max |Y - t(Y)| = {signif(off_max, 4)}).",
				"i" = "Symmetrize every slice (e.g. {.code lapply(Y, function(y) (y + t(y))/2)}) or set {.arg symmetric} = FALSE."
			))
		}
		if (one_sided) {
			cli::cli_abort(c(
				"{.arg symmetric} = TRUE, but only one triangle of {.arg Y} is observed (the other is entirely {.val NA}).",
				"i" = "The symmetric sampler would silently mirror the populated triangle.",
				"i" = "Symmetrize explicitly with {.code y[lower.tri(y)] <- t(y)[lower.tri(y)]} (or vice versa) before fitting."
			))
		}
		# a symmetric dyad has one covariate value: holes in one triangle are filled from the other,
		# and the regression term must be symmetric (as in ame())
		if (!is.null(Xdyad)) {
			Xdyad <- .lame_fill_symmetric_dyadic(Xdyad)
			.lame_check_symmetric_xdyad(Xdyad)
		}
		Xcol <- Xrow ; rvar <- cvar <- nvar
	}
	if (bip && symmetric) {
		cli::cli_warn("`symmetric` ignored for bipartite networks")
		symmetric <- FALSE
	}
	# validate latent ranks as in ame(); bipartite ranks are each bounded by their own mode,
	# and a shared R by the smaller one
	rmax_of <- c(
		R = if (bip) min(nA, nB) else n,
		R_row = if (bip) nA else n,
		R_col = if (bip) nB else n
	)
	for (rr_nm in c("R", "R_row", "R_col")) {
		rv <- get(rr_nm)
		if (!is.null(rv)) {
			if (length(rv) != 1L || anyNA(rv) || rv < 0 ||
					!isTRUE(all.equal(as.numeric(rv), round(as.numeric(rv))))) {
				cli::cli_abort("{.arg {rr_nm}} must be a single non-negative integer.")
			}
			rmax <- rmax_of[[rr_nm]]
			if (rv >= rmax) {
				cli::cli_abort("{.arg {rr_nm}} = {rv} must be smaller than the network dimension ({rmax}).")
			}
		}
	}
	# rank dimensions
	if (bip) {
		RA <- R_row %||% R %||% 0L
		RB <- R_col %||% R %||% 0L
		dcor <- FALSE # no dyadic correlation in bipartite
		# the bilinear term U G V' needs both ranks positive
		if (xor(RA > 0L, RB > 0L)) {
			cli::cli_warn(c(
				"!" = "Only one of {.arg R_row} ({RA}) / {.arg R_col} ({RB}) is positive.",
				"i" = "The multiplicative term U G V' needs both ranks > 0; it is dropped from this fit.",
				"i" = "Set both {.arg R_row} and {.arg R_col} (or pass {.arg R}) to include latent factors."
			))
		}
	} else {
		if (!is.null(R_row) || !is.null(R_col)) {
			cli::cli_warn("R_row/R_col ignored for unipartite networks")
		}
		RA <- RB <- as.integer(R %||% 0L)
	}
	.lame_has_uv_rank <- function(bip, R, RA, RB) {
		if (isTRUE(bip)) return(isTRUE(RA > 0L) && isTRUE(RB > 0L))
		isTRUE(R > 0L)
	}
	if (isTRUE(dynamic_uv) && !.lame_has_uv_rank(bip, R, RA, RB)) {
		cli::cli_abort(c(
			"{.arg dynamic_uv = TRUE} requires a positive multiplicative latent rank.",
			"i" = if (bip) {
				"Set positive {.arg R_row} and {.arg R_col} values, or set {.arg R} > 0 for both."
			} else {
				"Set {.arg R} > 0 or disable {.arg dynamic_uv}."
			}
		))
	}
	if (isTRUE(dynamic_uv) && isTRUE(bip) &&
			identical(dynamic_uv_kind, "t")) {
		cli::cli_abort(c(
			"{.arg dynamic_uv_kind = \"{dynamic_uv_kind}\"} is not available for this bipartite MCMC path.",
			"i" = "Use {.arg dynamic_uv_kind = \"ar1\"} or {.val snap}; the ALS route refuses bipartite t as well."
		))
	}
	# the symmetric product's unit-variance coordinates do not hold their scale under the scale-mixture
	# transitions
	if (isTRUE(dynamic_uv) && isTRUE(symmetric) && !isTRUE(bip) &&
			identical(dynamic_uv_kind, "t")) {
		cli::cli_abort(c(
			"{.arg dynamic_uv_kind = \"{dynamic_uv_kind}\"} is not available for symmetric fits on the MCMC path.",
			"i" = "Use {.arg dynamic_uv_kind = \"ar1\"} or {.val snap}, which also follow paths with heavy-tailed steps or resets."
		))
	}
	if (dynamic_uv && verbose) {
		msg <- switch(
			dynamic_uv_kind,
			ar1 = c(
				"i" = "Fitting AR(1) time-varying multiplicative latent effects.",
				"i" = "Latent coordinates are gauge-dependent; interpret aligned trajectories, bilinear contributions, and predictive diagnostics."
			),
			snap = c(
				"i" = "Fitting snap-shift dynamic multiplicative latent effects.",
				"i" = "First-period snap probabilities are transition-ineligible and reported as NA."
			),
			t = c(
				"i" = "Fitting heavy-tailed Student-t dynamic multiplicative latent effects.",
				"i" = "Local transition scales diagnose unusually large movement; they are not discrete snap probabilities."
			)
		)
		cli::cli_inform(msg)
	}
	# design matrix
	pr <- length(Xrow[, , 1]) / n
	pc <- length(Xcol[, , 1]) / n

	# default Xlist for bipartite before building the design
	if (bip) {
		pd <- if (!is.null(Xdyad)) length(Xdyad[, , , 1]) / (nA * nB) else 0
		if (!is.null(Xdyad) && length(Xdyad) > 0) {
			# convert Xdyad (nA x nB x pd x N) to a list of 3d arrays, keeping the dyadic slice names
			Xlist <- vector("list", N)
			n_cov_d <- dim(Xdyad)[3]
			n_cov_total <- n_cov_d
			if (intercept) n_cov_total <- n_cov_total + 1L
			dyad_names <- dimnames(Xdyad)[[3]]
			if (is.null(dyad_names) || length(dyad_names) == 0L) {
				dyad_names <- paste0("x", seq_len(n_cov_d))
			}
			slice_names <- if (intercept) c("intercept", dyad_names) else dyad_names
			for (t in 1:N) {
				Xt <- array(
					0,
					dim = c(nA, nB, n_cov_total),
					dimnames = list(NULL, NULL, slice_names)
				)
				k_start <- 1L
				if (intercept) {
					Xt[, , 1] <- 1
					k_start <- 2L
				}
				for (k in 1:n_cov_d) {
					Xt[, , k_start + k - 1] <- Xdyad[, , k, t]
				}
				Xlist[[t]] <- Xt
			}
		} else {
			# intercept-only Xlist
			if (intercept) {
				Xlist <- replicate(
					N,
					array(
						1,
						dim = c(nA, nB, 1L),
						dimnames = list(NULL, NULL, "intercept")
					),
					simplify = FALSE
				)
			} else {
				Xlist <- replicate(N, array(0, dim = c(nA, nB, 0L)), simplify = FALSE)
			}
		}
		# add row/column covariates to Xlist
		if (!is.null(Xrow) && length(Xrow) > 0) {
			n_xr <- if (length(dim(Xrow)) >= 2) dim(Xrow)[2] else 1L
			# carry the user's column names and append `_row` only when needed
			xr_names <- if (length(dim(Xrow)) >= 2) dimnames(Xrow)[[2]] else NULL
			if (is.null(xr_names) || length(xr_names) == 0L)
				xr_names <- paste0("xrow", seq_len(n_xr))
			xr_names <- .lame_apply_suffix(xr_names, "row")
			for (t in 1:N) {
				old_p <- dim(Xlist[[t]])[3]
				old_nm <- dimnames(Xlist[[t]])[[3]]
				new_Xt <- array(
					0,
					dim = c(nA, nB, old_p + n_xr),
					dimnames = list(NULL, NULL, c(old_nm, xr_names))
				)
				if (old_p > 0L) new_Xt[, , seq_len(old_p)] <- Xlist[[t]]
				for (k in 1:n_xr) {
					xr_vals <- if (length(dim(Xrow)) == 3) Xrow[, k, t] else Xrow[, t]
					new_Xt[, , old_p + k] <- matrix(xr_vals, nA, nB)
				}
				Xlist[[t]] <- new_Xt
			}
		}
		if (!is.null(Xcol) && length(Xcol) > 0) {
			n_xc <- if (length(dim(Xcol)) >= 2) dim(Xcol)[2] else 1L
			xc_names <- if (length(dim(Xcol)) >= 2) dimnames(Xcol)[[2]] else NULL
			if (is.null(xc_names) || length(xc_names) == 0L)
				xc_names <- paste0("xcol", seq_len(n_xc))
			xc_names <- .lame_apply_suffix(xc_names, "col")
			for (t in 1:N) {
				old_p <- dim(Xlist[[t]])[3]
				old_nm <- dimnames(Xlist[[t]])[[3]]
				new_Xt <- array(
					0,
					dim = c(nA, nB, old_p + n_xc),
					dimnames = list(NULL, NULL, c(old_nm, xc_names))
				)
				if (old_p > 0L) new_Xt[, , seq_len(old_p)] <- Xlist[[t]]
				for (k in 1:n_xc) {
					xc_vals <- if (length(dim(Xcol)) == 3) Xcol[, k, t] else Xcol[, t]
					new_Xt[, , old_p + k] <- t(matrix(xc_vals, nB, nA))
				}
				Xlist[[t]] <- new_Xt
			}
		}
	} else {
		# unipartite networks
		pd <- length(Xdyad[, , , 1]) / n^2
	}
	# use the whole observed panel to decide whether the intercept is redundant
	if (bip && isTRUE(intercept) && length(Xlist) > 0L && dim(Xlist[[1L]])[3L] > 1L) {
		covariates <- lapply(Xlist, function(Xt) Xt[, , -1L, drop = FALSE])
		if (.lame_panel_intercept_redundant(covariates, Y)) {
			cli::cli_warn(c(
				"The covariates are collinear with the intercept across the observed panel.",
				"i" = "The intercept is dropped; the covariates carry the level."
			))
			Xlist <- covariates
			intercept <- FALSE
		}
	}

	if (!bip) {
		# get_design_rep is unipartite only; a cell with a missing covariate comes back unobserved in Y
		n_na_before <- sum(is.na(Y))
		design_obj <- get_design_rep(
			Y = Y,
			Xdyad = Xdyad,
			Xrow = Xrow,
			Xcol = Xcol,
			actorSet = actorSet,
			intercept = intercept,
			n = n,
			N = N,
			pr = pr,
			pc = pc,
			pd = pd,
			symmetric = symmetric
		)
		Y <- design_obj$Y ; X <- design_obj$X ; Xlist <- design_obj$Xlist
		.lame_inform_cov_na(sum(is.na(Y)) - n_na_before)
		mXLong <- design_obj$mXLong
		xxLong <- design_obj$xxLong
		# adopt the panel-wide flag so a/b centring shifts the intercept only when the design contains it
		intercept <- design_obj$intercept ; rm(design_obj)
		.x_slice_sd <- .lame_check_covariate_scale(X)
	} else {
		# bipartite: Xlist was built above
		X <- Xdyad
		.lame_check_covariate_scale(Xlist)
		mXLong <- NULL
		xxLong <- NULL
	}
	# a design aliased over the observed panel has coefficients the data cannot separate
	.lame_check_design_rank(Xlist, Y)
	# an intercept dropped as redundant takes the dynamic_ab rule with it, as with intercept = FALSE
	if (isTRUE(dynamic_intercept_from_ab) && !isTRUE(intercept)) {
		dynamic_beta <- dynamic_beta_user
		dynamic_intercept_from_ab <- FALSE
		dynamic_beta_kind <- dynamic_beta_kind_requested
		dynamic_beta_kind_intercept <- NULL
		dynamic_beta_requested_global <- !is.null(dynamic_beta) &&
			!(is.logical(dynamic_beta) && length(dynamic_beta) == 1L && isFALSE(dynamic_beta))
	}
	# moving effects with every margin off leave no effect to move, so the call runs without them
	if (isTRUE(dynamic_ab) && !isTRUE(rvar) && !isTRUE(cvar)) {
		dynamic_ab <- FALSE
	}
	# a directed normal model with a dyadic correlation has an improper posterior when every reciprocal
	# pair is exactly equal and the pairs outnumber what the mean parameters absorb: check the pooled
	# bound (.lame_panel_reciprocity_bound) and the per-period ame() check
	if (.lame_sym_y && identical(family, "normal") && !bip && !isTRUE(symmetric) && isTRUE(dcor)) {
		for (tt in seq_len(N)) {
			tryCatch(
				.ame_check_normal_reciprocity(Y[, , tt], Xlist[[tt]], rvar, cvar, dcor, symmetric, RA, family),
				lame_improper_normal_reciprocity = function(e) {
					cli::cli_abort(
						c(
							"Every period of {.arg Y} is exactly symmetric, but {.arg symmetric} = FALSE with {.arg dcor}.",
							"i" = "The two cells of each dyad are equal, and the reciprocal pairs of period {tt} outnumber what the mean parameters absorb, so the posterior of the directed normal model is improper."
						),
						class = c("lame_symmetric_y", "lame_improper_normal_reciprocity"),
						parent = e
					)
				}
			)
		}
		if (!isTRUE(dynamic_rho) && is.null(dynamic_beta_per_actor)) {
			bound <- .lame_panel_reciprocity_bound(
				Y,
				Xlist,
				rvar,
				cvar,
				RA,
				dynamic_ab = isTRUE(dynamic_ab),
				dynamic_uv = isTRUE(dynamic_uv),
				dynamic_beta = dynamic_beta_requested_global
			)
			if (bound$improper) {
				need <- .lame_rho_improper_dyads()
				cli::cli_abort(
					c(
						"Every period of {.arg Y} is exactly symmetric, but {.arg symmetric} = FALSE with {.arg dcor}.",
						"i" = "The two cells of each dyad are equal: all {bound$pairs} reciprocal pairs of the panel are exactly equal, and the mean parameters absorb at most {bound$rank} of their contrasts ({bound$actor} for the actor effects, {bound$coef} for the coefficients, {bound$factor} for the latent factors). The posterior of the directed normal model is improper once the pairs exceed that bound by {need}.",
						"i" = "Use {.code symmetric = TRUE} for an undirected network, or {.code dcor = FALSE} for fixed zero reciprocity."
					),
					class = c("lame_symmetric_y", "lame_improper_normal_reciprocity")
				)
			}
		}
	}
	# an exactly symmetric Y under the directed model that passes the bound: say what it is
	if (.lame_sym_y) .lame_inform_symmetric_y(dcor, panel = TRUE)

	# warn about a constant covariate under data-induced ordinal cutpoints
	if (!bip && is.element(family, c("ordinal")) && identical(ordinal_cutpoints, "data_induced") &&
			!is.null(X) && length(dim(X)) == 4 &&
			any(apply(X, c(3), function(x) {var(c(x))}) == 0)) {
		cli::cli_warn("An intercept is not estimable using this procedure")
	}

	# the assembled bipartite design includes the intercept
	if (bip && !is.null(Xlist) && length(Xlist) > 0) {
		p <- dim(Xlist[[1]])[3]
	} else if (!is.null(X) && length(dim(X)) >= 3) {
		p <- dim(X)[3]
	} else {
		p <- if (intercept) 1L else 0L
	}
	# number of observed dyads, as in amen; `g` may also be a per-coefficient vector
	if (length(g) == 1L && is.na(g)) {
		n_dyads <- sum(!is.na(Y))
		g <- max(n_dyads, n^2) # use number of observed dyads or n^2, whichever is larger
	}
	if (length(g) == 1) { g <- rep(g, p) }

	# prior list
	if (!is.list(prior)) {
		if (!is.null(prior)) {
			cli::cli_warn(c(
				"{.arg prior} must be a named list; got {.cls {class(prior)[1]}}.",
				"i" = "Ignoring it and fitting with the default priors."
			))
		}
		prior <- list()
	}
	s2_prior_scale <- .lame_residual_prior_scale(Y, family, prior$s20)
	if (is.null(prior$Sab0)) {
		if (family %in% c("normal", "poisson")) {
			# scale the additive-effects prior to the data, as in ame_unipartite.R
			if (family == "poisson") {
				# poisson uses log-rate moments (.ame_pois_effect_scale)
				vscale_ab <- .ame_pois_effect_scale(Y)
			} else {
				Ec <- Y - mean(Y, na.rm = TRUE)
				a_tmp <- apply(Ec, 1, mean, na.rm = TRUE); a_tmp[is.na(a_tmp)] <- 0
				b_tmp <- apply(Ec, 2, mean, na.rm = TRUE); b_tmp[is.na(b_tmp)] <- 0
				# variance per side (a and b can differ in length in bipartite)
				vscale_ab <- mean(c(stats::var(a_tmp), stats::var(b_tmp)), na.rm = TRUE)
				if (!is.finite(vscale_ab) || vscale_ab <= 0) {
					vscale_ab <- max(stats::var(c(Y), na.rm = TRUE), 1e-12)
				}
			}
			prior$Sab0 <- diag(2) * vscale_ab
		} else if (family == "binary") {
			# the probit-moment adaptive scale of ame_unipartite, so ame() and lame() share the prior on binary data
			Y1 <- if (is.array(Y)) Y[, , 1] else Y
			ydist <- table(Y1)
			ymode <- as.numeric(names(ydist)[ydist == max(ydist)])[1]
			YB <- 1 * (Y1 != ymode)
			ybar <- mean(YB, na.rm = TRUE)
			if (is.finite(ybar) && ybar > 0 && ybar < 1) {
				E <- (YB - ybar) / dnorm(qnorm(ybar))
				if (nrow(E) == ncol(E)) diag(E) <- 0
				a_tmp <- rowMeans(E, na.rm = TRUE); a_tmp[is.na(a_tmp)] <- 0
				b_tmp <- colMeans(E, na.rm = TRUE); b_tmp[is.na(b_tmp)] <- 0
				vscale <- mean(c(stats::var(a_tmp), stats::var(b_tmp)))
				if (!is.finite(vscale) || vscale <= 0) vscale <- 1
				prior$Sab0 <- diag(2) * vscale
			} else {
				prior$Sab0 <- diag(2)
			}
		} else if (family %in% "ordinal") {
			# the ordinal family takes the probit-moment scale (.lame_probit_ab_scale)
			sc_ab <- .lame_probit_ab_scale(Y)
			prior$Sab0 <- diag(2) * sc_ab$vscale
		} else {
			prior$Sab0 <- diag(2)
		}
	}
	# binary eta0
	if (family == "binary" && is.null(prior$eta0)) {
		Y1 <- if (is.array(Y)) Y[, , 1] else Y
		ydist <- table(Y1)
		ymode <- as.numeric(names(ydist)[ydist == max(ydist)])[1]
		YB <- 1 * (Y1 != ymode)
		ybar <- mean(YB, na.rm = TRUE)
		if (ybar > 0 && ybar < 1) {
			mu_bin <- qnorm(ybar)
			E <- (YB - ybar) / dnorm(qnorm(ybar))
			if (!bip && nrow(E) == ncol(E)) diag(E) <- 0
			a_tmp <- rowMeans(E, na.rm = TRUE)
			b_tmp <- colMeans(E, na.rm = TRUE)
			a_tmp[is.na(a_tmp)] <- 0
			b_tmp[is.na(b_tmp)] <- 0
			if (bip) {
				vscale <- (var(a_tmp) + var(b_tmp)) / 2
			} else {
				vscale <- mean(diag(cov(cbind(a_tmp, b_tmp))))
			}
			PHAT <- pnorm(mu_bin + outer(a_tmp, b_tmp, "+"))
			vdfmlt <- 0.25 / mean(PHAT * (1 - PHAT))
			prior$eta0 <- round(4 * vdfmlt)
		} else {
			prior$eta0 <- round(4 + 3 * n / 100)
		}
	} else if (is.null(prior$eta0) && family %in% "ordinal") {
		# prior degrees of freedom inflated by the inverse Bernoulli information, as for the binary family
		prior$eta0 <- round(4 * .lame_probit_ab_scale(Y)$vdfmlt)
	} else if (is.null(prior$eta0)) {
		prior$eta0 <- round(4 + 3 * n / 100)
	}
	if (is.null(prior$etaab)) { prior$etaab <- prior$eta0 }
	if (is.null(prior$ab_min_observed)) { prior$ab_min_observed <- max(10, N) }
	# prior of the static multiplicative effects of a unipartite network, shared with ame() (R/uv_prior.R)
	uv_prior_static <- if (!bip && !symmetric && R > 0L) .lame_uv_prior_user(.lame_uv_prior(Y, family, R), prior, R)

	# dynamic UV needs the relevant multiplicative ranks
	.dyn_uv_has_rank <- isTRUE(dynamic_uv) && .lame_has_uv_rank(bip, R, RA, RB)
	# dynamic UV priors
	if (.dyn_uv_has_rank) {
		# persistence prior, one for every family, kind and mode (calibration in ?lame, prior)
		if (is.null(prior$rho_uv_mean)) { prior$rho_uv_mean <- .7 }
		if (is.null(prior$rho_uv_sd)) { prior$rho_uv_sd <- .3 }
		# inverse-gamma prior on the stationary variance of the position paths (R/uv_var_prior.R); a fit
		# that sets the innovation prior (sigma_uv_shape, sigma_uv_scale) keeps it, as do its checkpoints
		prior <- .lame_uv_var_prior_resolve(
			prior,
			.lame_sigma_uv_scale_default(Y, family, bip, symmetric)
		)
		# a saturating likelihood can push the product scale up without limit once the fit separates the data,
		# so those families cap the stationary variance of the coordinate paths; the probit-scale families also
		# take a tighter coordinate rail and a bounded interaction matrix
		.saturating <- !identical(family, "normal")
		.probit_scale <- family %in% c("binary", "ordinal")
		if (is.null(prior$uv_var_cap)) { prior$uv_var_cap <- if (.saturating) 4 else Inf }
		# the rails are in the unit of the response: unipartite coordinates carry its square root, G the unit
		if (is.null(prior$uv_max_abs)) { prior$uv_max_abs <- (if (.probit_scale) 8 else 50) * rail_units$uv }
		if (is.null(prior$G_max)) { prior$G_max <- (if (.probit_scale) 20 else 100) * rail_units$G }
		if (is.null(prior$sigma_uv_max)) { prior$sigma_uv_max <- if (bip) 10 else Inf }
		# snap jump scale and beta prior on the snap rate
		if (identical(dynamic_uv_kind, "snap")) {
			# a NULL snap_kappa is the linked scale (.lame_snap_kappa)
			if (!is.null(prior$snap_kappa) &&
					(!is.numeric(prior$snap_kappa) || length(prior$snap_kappa) != 1L ||
							!is.finite(prior$snap_kappa) || prior$snap_kappa <= 0)) {
				cli::cli_abort(
					c(
						"{.code prior$snap_kappa} must be a single positive number.",
						"i" = "Leave it unset to draw a reset from the stationary distribution of the position paths."
					),
					class = "lame_snap_kappa"
				)
			}
			if (is.null(prior$snap_pi_a)) { prior$snap_pi_a <- 1 }
			if (is.null(prior$snap_pi_b)) { prior$snap_pi_b <- 9 }
		}
		if (identical(dynamic_uv_kind, "t")) {
			if (is.null(prior$t_nu)) { prior$t_nu <- 4 }
		}
	}

	# dynamic ab priors
	if (dynamic_ab) {
		if (is.null(prior$rho_ab_mean)) { prior$rho_ab_mean <- 0.8 }
		if (is.null(prior$rho_ab_sd)) { prior$rho_ab_sd <- 0.15 }
		if (is.null(prior$sigma_ab_shape)) { prior$sigma_ab_shape <- 2 }
		# fixed once from the prior inputs so the sigma_ab and Sab draws share one joint density
		# (.lame_sigma_ab_prior_scale); reported as fit$sigma_ab_prior_scale
		if (is.null(prior$sigma_ab_scale)) {
			prior$sigma_ab_scale <- .lame_sigma_ab_prior_scale(
				prior$Sab0,
				prior$etaab,
				prior$rho_ab_mean,
				rvar,
				cvar
			)
		}
		# optional bound on the stationary variance of an additive-effect path, as a multiple of the
		# observation variance; off by default, since the latent scale is held by the coordinate cap and G rail
		if (is.null(prior$ab_var_cap)) { prior$ab_var_cap <- Inf }
	}
	# dynamic beta priors, mirroring the dynamic_ab block
	if (is.null(prior$rho_beta_mean)) { prior$rho_beta_mean <- 0.8 }
	if (is.null(prior$rho_beta_sd)) { prior$rho_beta_sd <- 0.15 }
	if (is.null(prior$sigma_beta_shape)) { prior$sigma_beta_shape <- 2 }
	# fixed once from the response scale (.lame_sigma_beta_prior_scale); reported as fit$sigma_beta_prior_scale
	if (is.null(prior$sigma_beta_scale)) {
		prior$sigma_beta_scale <- if (isTRUE(dynamic_beta_requested_global)) {
			.lame_sigma_beta_prior_scale(Y, family, prior$sigma_beta_shape)
		} else 1
	}
	if (is.null(prior$sigma_beta_init)) { prior$sigma_beta_init <- 0.25 * unit_sd }
	if (is.null(prior$rho_beta_lower)) { prior$rho_beta_lower <- 0 }
	if (is.null(prior$rho_beta_upper)) { prior$rho_beta_upper <- 0.999}

	if (!bip && (is.null(Xlist) || length(Xlist) == 0L)) {
		# unipartite: n x n intercept matrices if still needed
		Xlist <- replicate(N, array(1, dim = c(n, n, 1L)), simplify = FALSE)
	}

	# starting values for MCMC (without the labels of their source, see .start_vals_plain)
	start_vals <- .start_vals_plain(start_vals)
	if (bip) {
		# bipartite initialization
		start_vals_obj <- init_bipartite_startvals(
			Y,
			family,
			nA,
			nB,
			RA,
			RB,
			N,
			Xlist,
			unit_var = unit_var
		)
		# user-supplied start values replace the initialiser's defaults slot by slot
		start_vals_obj <- .lame_bip_overlay_start(
			start_vals_obj,
			start_vals,
			nA,
			nB,
			RA,
			RB,
			N,
			dynamic_ab
		)
		Z <- start_vals_obj$Z
		beta <- start_vals_obj$beta
		a <- start_vals_obj$a
		b <- start_vals_obj$b
		U_full <- start_vals_obj$U
		V_full <- start_vals_obj[["V"]]
		# static case: first time point
		if (!dynamic_uv) {
			if (RA > 0) {
				U <- U_full[, , 1, drop = FALSE] ; dim(U) <- c(nA, RA)
			} else {
				U <- matrix(0, nA, 1) # minimal dimension
			}
			if (RB > 0) {
				V <- V_full[, , 1, drop = FALSE] ; dim(V) <- c(nB, RB)
			} else {
				V <- matrix(0, nB, 1) # minimal dimension
			}
		} else {
			U <- U_full
			V <- V_full
		}
		G <- start_vals_obj$G # rectangular interaction matrix
		G_expected_dim <- c(max(1L, RA), max(1L, RB))
		if (is.null(G) || length(G) == 0L ||
				is.null(dim(G)) ||
				!all(dim(G) == G_expected_dim) || !all(is.finite(G))) {
			G <- if (RA > 0 && RB > 0) {
				diag(min(RA, RB), RA, RB)
			} else {
				matrix(0, max(1L, RA), max(1L, RB))
			}
		}
		sigma2_a <- start_vals_obj$sigma2_a
		sigma2_b <- start_vals_obj$sigma2_b
		s2 <- start_vals_obj$s2
		rho <- 0 # no dyadic correlation in bipartite (0, not NULL)
		Sab <- diag(c(sigma2_a, sigma2_b)) # independent variances
	} else {
		# unipartite initialization
		start_vals_obj <- get_start_vals(
			start_vals,
			Y,
			family,
			xP = dim(X)[3],
			rvar,
			cvar,
			R,
			bip = bip,
			unit_var = unit_var
		)
		Z <- start_vals_obj$Z ; beta <- start_vals_obj$beta ; a <- start_vals_obj$a
		b <- start_vals_obj$b ; U <- start_vals_obj$U ; V <- start_vals_obj[["V"]]
		rho <- start_vals_obj$rho ; s2 <- start_vals_obj$s2 ; Sab <- start_vals_obj$Sab
		G <- NULL # no G matrix for unipartite
		# slopes start on the latent scale, so a covariate in large units does not start the predictor
		# far from the data
		if (is.null(start_vals[["beta"]]) && length(beta) == length(.x_slice_sd)) {
			.x_big <- is.finite(.x_slice_sd) & .x_slice_sd > 0
			beta[.x_big] <- beta[.x_big] / .x_slice_sd[.x_big]
		}
		# static symmetric factors start from the signed eigenvectors of the starting residual, as in ame();
		# from U = V = 0 a negative weight is reached only by passing through zero
		if (symmetric && R > 0 && !isTRUE(dynamic_uv) &&
				is.null(start_vals[["U"]]) && is.null(start_vals[["V"]])) {
			UV0 <- .lame_signed_sym_start(Z, R, unit_sd = unit_sd, canonical_sign = identical(family, "normal"))
			if (!is.null(UV0)) { U <- UV0$U ; V <- UV0$V }
		}

		# symmetric fits and fits without a dyadic correlation keep rho at zero
		if (symmetric || !isTRUE(dcor)) {
			rho <- 0
			use_rho <- FALSE
		} else {
			use_rho <- TRUE
		}
		if (isTRUE(dynamic_rho)) {
			rho <- .lame_expand_rho(rho, N)
			s2 <- .lame_expand_s2(s2, N)
		} else {
			rho <- mean(.lame_expand_rho(rho, N), na.rm = TRUE)
		}
	}
	# explicit ordinal cutpoints: Y_int is the 1..K recoded array, alpha the free cutpoints anchored at
	# alpha[1] = 0, tau_prop the random-walk proposal sd in delta space (Robbins-Monro, burn-in only)
	use_explicit_cutpoints <- (family == "ordinal" &&
			identical(ordinal_cutpoints, "explicit"))
	if (use_explicit_cutpoints) {
		# explicit cutpoints have no bipartite branch
		if (bip) {
			cli::cli_warn(c(
				"{.arg ordinal_cutpoints} = {.val explicit} is not available for bipartite ordinal fits.",
				"i" = "Using {.val data_induced} instead."
			))
			use_explicit_cutpoints <- FALSE
		}
	}
	if (use_explicit_cutpoints) {
		ord_lvls <- sort(unique(c(Y[is.finite(Y)])))
		K_ord <- length(ord_lvls)
		if (K_ord < 2L) {
			cli::cli_abort(c(
				"{.arg ordinal_cutpoints} = {.val explicit} requires at least 2 distinct observed categories.",
				"i" = "Found {K_ord}; check {.arg Y} or use a different family."
			))
		}
		Y_int <- array(match(Y, ord_lvls), dim = dim(Y), dimnames = dimnames(Y))
		alpha <- .init_alpha_from_data(Y)
		# random-walk proposal sd in delta = log(diff(alpha)) space, adapted in burn-in and capped to [0.01, 2]
		tau_prop <- 0.5
		# alpha storage is allocated after beta storage below
	} else {
		alpha <- numeric(0)
		Y_int <- NULL
		tau_prop <- NA_real_
		K_ord <- 0L
	}
	# dynamic ab parameters
	if (dynamic_ab) {
		n_a <- if (bip) nA else n
		n_b <- if (bip) nB else n
		# a and b as n_a x N and n_b x N matrices; a margin given as a path is kept, one given as levels
		# (or not at all) is spread over the periods
		a_path <- is.matrix(a) && ncol(a) == N
		b_path <- is.matrix(b) && ncol(b) == N
		if (length(a) == n_a && !is.matrix(a)) {
			a_mat <- matrix(rep(a, N), nrow = n_a, ncol = N)
			b_mat <- if (b_path) b else matrix(rep(b, N), nrow = n_b, ncol = N)
			# small random variation across time
			for (t in 2:N) {
				a_mat[, t] <- prior$rho_ab_mean * a_mat[, t - 1] + rnorm(n_a, 0, 0.1 * unit_sd)
				if (!b_path) b_mat[, t] <- prior$rho_ab_mean * b_mat[, t - 1] + rnorm(n_b, 0, 0.1 * unit_sd)
			}
		} else if (a_path) {
			a_mat <- a
			if (b_path) {
				b_mat <- b
			} else if (symmetric) {
				b_mat <- a
			} else {
				b_mat <- matrix(rep(if (length(b) == n_b) as.numeric(b) else numeric(n_b), N), nrow = n_b, ncol = N)
				for (t in 2:N) b_mat[, t] <- prior$rho_ab_mean * b_mat[, t - 1] + rnorm(n_b, 0, 0.1 * unit_sd)
			}
		} else {
			# initialize from scratch
			a_init <- init_dynamic_ab_cpp(n_a, N, prior$rho_ab_mean, 0.1 * unit_sd)
			b_init <- init_dynamic_ab_cpp(n_b, N, prior$rho_ab_mean, 0.1 * unit_sd)
			a_mat <- a_init$a
			b_mat <- b_init$b
		}
		# disabled margins are fixed at zero, including their initial paths
		if (!symmetric) {
			if (!isTRUE(rvar)) { a_mat[] <- 0; a[] <- 0 }
			if (!isTRUE(cvar)) { b_mat[] <- 0; b[] <- 0 }
		}
		# AR(1) parameters
		rho_ab <- if (!is.null(start_vals_obj$rho_ab)) start_vals_obj$rho_ab
		else if (!is.null(prior$rho_ab_mean)) prior$rho_ab_mean
		else 0.8
		sigma_ab <- if (!is.null(start_vals_obj$sigma_ab)) start_vals_obj$sigma_ab
		else 0.1 * unit_sd
		if (!symmetric) {
			ab_shift <- numeric(N)
			for (tt in seq_len(N)) {
				af <- is.finite(a_mat[, tt])
				bf <- is.finite(b_mat[, tt])
				ma <- if (any(af)) mean(a_mat[af, tt]) else 0
				mb <- if (any(bf)) mean(b_mat[bf, tt]) else 0
				if (!is.finite(ma)) ma <- 0
				if (!is.finite(mb)) mb <- 0
				a_mat[af, tt] <- a_mat[af, tt] - ma
				b_mat[bf, tt] <- b_mat[bf, tt] - mb
				ab_shift[tt] <- ma + mb
			}
			if (isTRUE(intercept) && length(beta) > 0L && is.finite(beta[1L])) {
				beta[1L] <- beta[1L] + mean(ab_shift, na.rm = TRUE)
			}
		}
		# per-actor levels of the dynamic effects; the paths carry the deviations around them
		a_lev <- rowMeans(a_mat, na.rm = TRUE); a_lev[!is.finite(a_lev)] <- 0
		b_lev <- rowMeans(b_mat, na.rm = TRUE); b_lev[!is.finite(b_lev)] <- 0
	} else {
		ab_centered <- .lame_center_ab_state(a, b, beta, intercept, symmetric)
		a <- ab_centered$a
		b <- ab_centered$b
		beta <- ab_centered$beta
		ab_sparse <- .lame_shrink_sparse_ab(
			a,
			b,
			.lame_row_obs_ab,
			.lame_col_obs_ab,
			prior$ab_min_observed,
			symmetric
		)
		a <- ab_sparse$a
		b <- ab_sparse$b
		a_mat <- NULL
		b_mat <- NULL
		rho_ab <- NULL
		sigma_ab <- NULL
	}

	# dynamic UV parameters
	if (.dyn_uv_has_rank) {
		n_u <- if (bip) nA else n
		n_v <- if (bip) nB else n
		R_u <- if (bip) RA else R
		R_v <- if (bip) RB else R
		# U and V as 3d arrays
		if (length(dim(U)) == 2) {
			U_cube <- array(0, dim = c(n_u, R_u, N))
			V_cube <- array(0, dim = c(n_v, R_v, N))
			for (t in 1:N) {
				U_cube[, , t] <- U
				V_cube[, , t] <- V
			}
		} else {
			U_cube <- U
			V_cube <- V
		}
		U <- matrix(U_cube[, , 1L], nrow = n_u, ncol = R_u)
		V <- matrix(V_cube[, , 1L], nrow = n_v, ncol = R_v)
		# a symmetric fit carries one set of unit-variance coordinates and a diagonal L holding the scale and sign
		# of every direction: the product is U_t L U_t', and V_t = U_t L is what the directed kernel sees
		L_dyn <- NULL
		L_SUM <- NULL
		L_N <- 0L
		if (symmetric && !bip && R_u > 0L) {
			L_dyn <- vapply(seq_len(R_u), function(r) {
				den <- sum(U[, r]^2)
				if (is.finite(den) && den > 1e-12) sum(V[, r] * U[, r]) / den else 1
			}, numeric(1))
			L_dyn[!is.finite(L_dyn) | L_dyn == 0] <- 1
			if (all(U == 0)) {
				# no start positions: directions, signs and scale from the eigen-decomposition of the double-centred
				# mean latent matrix, eigenvectors scaled to unit variance
				Zbar <- apply(Z, c(1L, 2L), mean, na.rm = TRUE)
				Zbar[!is.finite(Zbar)] <- 0
				Zbar <- (Zbar + t(Zbar)) / 2
				diag(Zbar) <- 0
				Zc <- Zbar - outer(rowMeans(Zbar), rep(1, n_u)) -
					outer(rep(1, n_u), colMeans(Zbar)) + mean(Zbar)
				ev <- eigen(Zc, symmetric = TRUE)
				ord <- order(abs(ev$values), decreasing = TRUE)[seq_len(R_u)]
				# a normal response takes the sign that makes the largest coordinate positive, so y and c y start alike
				if (identical(family, "normal")) {
					for (j in ord) {
						if (ev$vectors[which.max(abs(ev$vectors[, j])), j] < 0) ev$vectors[, j] <- -ev$vectors[, j]
					}
				}
				L_dyn <- ev$values[ord] / n_u
				L_dyn[!is.finite(L_dyn)] <- 0
				U0 <- ev$vectors[, ord, drop = FALSE] * sqrt(n_u)
				for (t in seq_len(N)) U_cube[, , t] <- U0
				U <- U0
			}
			# put each start direction at unit variance and fold its scale into L, leaving the product unchanged
			for (r in seq_len(R_u)) {
				sdr <- stats::sd(U_cube[, r, ])
				if (is.finite(sdr) && sdr > 1e-8) {
					U_cube[, r, ] <- U_cube[, r, ] / sdr
					L_dyn[r] <- L_dyn[r] * sdr^2
				}
			}
			U <- matrix(U_cube[, , 1L], nrow = n_u, ncol = R_u)
			for (t in seq_len(N)) V_cube[, , t] <- matrix(U_cube[, , t], n_u, R_u) %*% diag(L_dyn, R_u)
			V <- matrix(V_cube[, , 1L], nrow = n_v, ncol = R_v)
		}
		# persistence from the saved state or the resolved prior; never left unset
		rho_uv <- if (!is.null(start_vals_obj$rho_uv)) start_vals_obj$rho_uv
		else if (!is.null(prior$rho_uv_mean)) prior$rho_uv_mean
		else 0.9
		# the coordinate innovation sd carries the unit of the coordinates (rail_units$uv)
		sigma_uv <- if (!is.null(start_vals_obj$sigma_uv)) start_vals_obj$sigma_uv
		else 0.1 * rail_units$uv
		# the symmetric gauge ties the innovation sd to rho_uv
		if (!is.null(L_dyn)) sigma_uv <- .lame_sym_uv_innov_sd(rho_uv)
		# snap rate starts at the beta prior mean
		pi_snap <- if (identical(dynamic_uv_kind, "snap")) {
			prior$snap_pi_a / (prior$snap_pi_a + prior$snap_pi_b)
		} else { NULL }
	} else {
		U_cube <- NULL
		V_cube <- NULL
		rho_uv <- NULL
		sigma_uv <- NULL
		pi_snap <- NULL
	}

	checkpoint_start <- start_vals[["checkpoint_state"]]
	rm(list = c('start_vals_obj', 'start_vals'))

	# the compiled core runs the chain (R/lame_core.R); the per-draw stores below start empty
	# and are sized by the draws the core stored
	n_keep <- 0L

	# rail hits and per-parameter sampler failures, reported after MCMC
	uv_rail_count <- 0L
	g_rail_count <- 0L
	.lame_cap_env$hits <- 0L
	.lame_cap_env$draws <- 0L
	.ckpt_warned <- FALSE
	tryErrorChecks <- list(
		s2 = 0, betaAB = 0, rho = 0, UV = 0, Z = 0, beta = 0,
		rho_sigma_beta = 0, # dynamic_beta hyperparameter updates
		beta_static = 0, # static-block solve in dynamic_ab bipartite path
		ab = 0, # dynamic additive finite-state repairs
		pool = 0, # hierarchical pooling MH step
		G = 0 # G update
	)
	iter <- 1
	.chain_acc <- NULL
	# per-actor slope state
	if (per_actor_active) {
		# the actor-slope innovation variance has default scale unit_var (squared response unit per squared covariate unit)
		pa_defaults <- list(
			sigma_actor_shape = 2,
			sigma_actor_scale = unit_var,
			rho_actor_shape1 = 2,
			rho_actor_shape2 = 2
		)
		for (nm in names(pa_defaults)) {
			if (is.null(prior[[nm]])) prior[[nm]] <- pa_defaults[[nm]]
			value <- prior[[nm]]
			if (!is.numeric(value) || length(value) != 1L || !is.finite(value) || value <= 0)
				cli::cli_abort("{.code prior${nm}} must be a finite positive number.")
		}
		if (per_actor_covariate_idx > pd) cli::cli_abort("{.arg per_actor_covariate_idx} exceeds the number of dyadic covariates.")
		per_actor_design_idx <- as.integer(intercept) + (if (bip) 0L else pr + pc) + as.integer(per_actor_covariate_idx)
		per_actor_X <- lapply(Xlist, function(x) matrix(x[, , per_actor_design_idx], dim(x)[1L], dim(x)[2L]))
		per_actor_offset_sum <- array(0, dim(Y))
		n_actors_init <- if (identical(dynamic_beta_per_actor, "row")) {
			if (bip) nA else n
		} else {
			if (bip) nB else n
		}
		theta_actor <- matrix(0, n_actors_init, N)
		theta_actor_prev <- theta_actor
		rho_actor <- 0.8
		sigma_actor_sq <- 0.1
		# storage for per-actor draws / summary
		n_stored_iters_pa <- nscan / odens
		if (keep_per_actor %in% c("draws", "auto")) {
			# memory check for auto mode
			pa_bytes <- 8 * n_stored_iters_pa * n_actors_init * N
			if (keep_per_actor == "auto" && pa_bytes > 250 * 1024^2) {
				cli::cli_warn(c(
					"!" = "{.code keep_per_actor = \"auto\"}: per-actor draws would require {.val {round(pa_bytes/1024^2, 1)}} MB.",
					"i" = "Falling back to summary mode. Pass {.code keep_per_actor = \"draws\"} to force full storage."
				))
				keep_per_actor <- "summary"
			} else {
				THETA_ACTOR <- array(NA_real_, dim = c(n_stored_iters_pa, n_actors_init, N))
			}
		}
		if (keep_per_actor == "summary") {
			theta_actor_mean <- matrix(0, n_actors_init, N)
			theta_actor_m2 <- matrix(0, n_actors_init, N) # streaming second moment
			theta_actor_n_obs <- 0L
		}
		RHO_ACTOR <- numeric(n_stored_iters_pa)
		SIGMA_ACTOR <- numeric(n_stored_iters_pa)
	}
	# output items
	if (bip) {
		n_beta <- if (!is.null(Xlist) && length(Xlist) > 0) dim(Xlist[[1]])[3] else 1
		BETA <- matrix(nrow = n_keep, ncol = n_beta)
	} else {
		BETA <- matrix(nrow = n_keep, ncol = dim(X)[3] - pr * symmetric)
	}
	VC <- matrix(nrow = n_keep, ncol = 5 - 3 * symmetric)
	# storage for the Cowles explicit cutpoints: alpha[1] = 0 is the anchor, so K - 2 free cutpoints are
	# stored; none for K = 2
	if (use_explicit_cutpoints && K_ord >= 3L) {
		ALPHA <- matrix(
			NA_real_,
			nrow = nscan / odens,
			ncol = K_ord - 2L,
			dimnames = list(NULL, paste0("alpha_", seq.int(2L, K_ord - 1L)))
		)
	} else {
		ALPHA <- NULL
	}
	# storage for the dynamic parameters: persistence and innovation-sd chains (fit$sigma_ab, fit$sigma_uv)
	if (dynamic_ab) {
		RHO_AB <- numeric(n_keep)
		SIGMA_AB <- numeric(n_keep)
	} else {
		RHO_AB <- NULL
		SIGMA_AB <- NULL
	}
	if (dynamic_uv) {
		RHO_UV <- numeric(n_keep)
		SIGMA_UV <- numeric(n_keep)
	} else {
		RHO_UV <- NULL
		SIGMA_UV <- NULL
	}
	# per-period average of U_t G V_t' over the present actors' cells, carried by each draw's intercept
	# when the intercept is identified only together with it; recorded by the core's replay
	UV_MEAN <- if (.lame_uv_mean_class(
		intercept,
		.lame_has_uv_rank(bip, R, RA, RB),
		.dyn_uv_has_rank,
		rvar,
		cvar,
		identical(family, "ordinal") && !identical(ordinal_cutpoints, "explicit")
	)) matrix(NA_real_, n_keep, N) else NULL
	# optional draw-level latent-position storage: dynamic fits keep U_cube / V_cube per stored draw in
	# fit$U_draws / fit$V_draws, static fits keep fit$U_samples / fit$V_samples, bipartite fits also fit$G_samples.
	# additive draws use the same identified parameterisation as the summaries
	A_SAMPLES <- B_SAMPLES <- A_LEVEL_SAMPLES <- B_LEVEL_SAMPLES <- NULL
	ab_draw_index <- integer(0)
	if (isTRUE(posterior_opts$save_ab)) {
		thin_ab <- posterior_opts$thin_ab
		n_ab_draws <- floor(n_keep / thin_ab)
		ab_draw_index <- seq_len(n_ab_draws) * thin_ab
		ab_dims <- if (dynamic_ab) c(N, n_ab_draws) else n_ab_draws
		A_SAMPLES <- array(NA_real_, c(if (bip) nA else n, ab_dims))
		B_SAMPLES <- array(NA_real_, c(if (bip) nB else n, ab_dims))
		if (dynamic_ab) {
			A_LEVEL_SAMPLES <- matrix(NA_real_, if (bip) nA else n, n_ab_draws)
			B_LEVEL_SAMPLES <- matrix(NA_real_, if (bip) nB else n, n_ab_draws)
		}
	}
	# one terminal state per retained draw supplies the joint forecast posterior
	FC_STATE <- list(
		a = matrix(NA_real_, if (bip) nA else n, n_keep),
		b = matrix(NA_real_, if (bip) nB else n, n_keep)
	)
	if (dynamic_ab) {
		FC_STATE$a_level <- FC_STATE$a
		FC_STATE$b_level <- FC_STATE$b
	}
	if (.lame_has_uv_rank(bip, R, RA, RB)) {
		FC_STATE$U <- array(NA_real_, c(if (bip) nA else n, if (bip) RA else R, n_keep))
		FC_STATE$V <- array(NA_real_, c(if (bip) nB else n, if (bip) RB else R, n_keep))
		if (bip) FC_STATE$G <- array(NA_real_, c(RA, RB, n_keep))
	}
	# the actor-specific slopes at the last period: their h-step law is the forecast's (forecast_lame.R)
	if (per_actor_active) FC_STATE$theta <- matrix(NA_real_, n_actors_init, n_keep)
	U_DRAWS <- NULL
	V_DRAWS <- NULL
	U_SAMPLES <- NULL
	V_SAMPLES <- NULL
	G_SAMPLES <- NULL
	if (posterior_opts_default && isTRUE(posterior_opts$save_UV_draws)) {
		if (.dyn_uv_has_rank) {
			est_bytes <- 8 * (nscan / odens) * N * (n_u * R_u + n_v * R_v)
			if (est_bytes > 100 * 1024^2) {
				posterior_opts$save_UV_draws <- FALSE
				est_size <- format(structure(est_bytes, class = "object_size"), units = "auto")
				cli::cli_inform(c(
					"i" = "Latent trajectory draws ({est_size}) are not kept by default, so post-hoc {.fn gof} and {.code simulate(type = \"posterior\")} are unavailable for this fit.",
					"i" = "Set {.code posterior_opts = posterior_options(save_UV = TRUE, save_ab = TRUE, thin_UV = 1, thin_ab = 1)} to keep them."
				))
			}
		} else if (!.lame_has_uv_rank(bip, R, RA, RB)) {
			posterior_opts$save_UV_draws <- FALSE
		}
	}
	if (isTRUE(posterior_opts$save_UV_draws)) {
		n_uv_draws <- n_keep
		if (.dyn_uv_has_rank) {
			U_DRAWS <- array(NA_real_, dim = c(n_u, R_u, N, n_uv_draws))
			V_DRAWS <- array(NA_real_, dim = c(n_v, R_v, N, n_uv_draws))
			est_bytes <- 8 * (nscan / odens) * N * (n_u * R_u + n_v * R_v)
			if (est_bytes > 100 * 1024^2) {
				est_size <- format(
					structure(est_bytes, class = "object_size"),
					units = "auto"
				)
				cli::cli_inform(c(
					"i" = "{.arg posterior_opts$save_UV_draws} will allocate approximately {est_size} for the latent trajectory draws ({nscan / odens} draws x {N} periods).",
					"i" = "Increase {.arg odens} or decrease {.arg nscan} to bound this."
				))
			}
		} else if (.lame_has_uv_rank(bip, R, RA, RB)) {
			# static multiplicative effects: per-draw latent-position matrices
			U_SAMPLES <- array(
				NA_real_,
				dim = c(if (bip) nA else n, if (bip) RA else R, n_uv_draws)
			)
			# symmetric fits store V = U L per draw so U L U' can be rebuilt draw by draw
			V_SAMPLES <- array(
				NA_real_,
				dim = c(if (bip) nB else n, if (bip) RB else R, n_uv_draws)
			)
		} else {
			cli::cli_warn(c(
				"{.arg posterior_opts} latent draw storage ({.code save_UV} / {.code save_UV_draws}) requires a positive multiplicative rank; ignoring it.",
				"i" = "Refit with {.code R > 0} (or positive {.arg R_row} / {.arg R_col}) to store latent-position draws."
			))
		}
		if (bip && RA > 0 && RB > 0) {
			G_SAMPLES <- array(NA_real_, dim = c(RA, RB, n_uv_draws))
		}
	}
	if (dynamic_uv && identical(dynamic_uv_kind, "snap")) {
		PI_SNAP <- numeric(n_keep)
	} else {
		PI_SNAP <- NULL
	}

	# UV posterior sums, dynamic or static
	R_eff <- if (bip) max(RA, RB) else R
	# snap-indicator accumulators (sender and receiver sides)
	DELTA_SUM <- NULL
	DELTA_SUM_V <- NULL
	DELTA_COUNT <- NULL
	DELTA_COUNT_V <- NULL
	SNAP_DRAWS <- NULL
	SNAP_DRAWS_V <- NULL
	SNAP_DRAWS_MODE <- keep_snap_draws
	if (dynamic_uv && identical(dynamic_uv_kind, "snap") && R_eff > 0) {
		DELTA_SUM <- matrix(0, if (bip) nA else n, N)
		DELTA_SUM_V <- matrix(0, if (bip) nB else n, N)
		DELTA_COUNT <- matrix(0L, if (bip) nA else n, N)
		DELTA_COUNT_V <- matrix(0L, if (bip) nB else n, N)
		if (identical(SNAP_DRAWS_MODE, "draws")) {
			SNAP_DRAWS <- array(NA_real_, dim = c(n_keep, if (bip) nA else n, N))
			if (!symmetric) {
				SNAP_DRAWS_V <- array(NA_real_, dim = c(n_keep, if (bip) nB else n, N))
			}
		}
	} else if (!identical(SNAP_DRAWS_MODE, "none")) {
		cli::cli_warn(c(
			"{.arg keep_snap_draws} only applies to MCMC fits with {.code dynamic_uv = TRUE} and {.code dynamic_uv_kind = \"snap\"}.",
			"i" = "No snap-indicator draws will be stored for this fit."
		))
	}
	if (dynamic_uv && R_eff > 0) {
		if (bip) {
			UVPS <- array(0, dim = c(nA, nB, N))
			U_SUM <- array(0, dim = c(nA, RA, N))
			V_SUM <- array(0, dim = c(nB, RB, N))
			U_SUM_SQ <- array(0, dim = c(nA, RA, N))
			V_SUM_SQ <- array(0, dim = c(nB, RB, N))
		} else {
			UVPS <- array(0, dim = c(n, n, N))
			U_SUM <- array(0, dim = c(n, R_eff, N))
			V_SUM <- array(0, dim = c(n, R_eff, N))
			U_SUM_SQ <- array(0, dim = c(n, R_eff, N))
			V_SUM_SQ <- array(0, dim = c(n, R_eff, N))
		}
	} else if (R_eff > 0) {
		if (bip) {
			UVPS <- matrix(0, nA, nB)
		} else {
			UVPS <- U %*% t(V) * 0
		}
	} else {
		if (bip) {
			UVPS <- matrix(0, nA, nB)
		} else {
			UVPS <- array(0, dim = c(n, n))
		}
	}

	# APS and BPS sized for bipartite
	if (bip) {
		APS <- rep(0, nA) # row/sender effects
		names(APS) <- rowActorSet
		BPS <- rep(0, nB) # column/receiver effects
		names(BPS) <- colActorSet
		APS2 <- rep(0, nA)
		BPS2 <- rep(0, nB)
	} else {
		APS2 <- BPS2 <- rep(0, n)
		APS <- BPS <- rep(0, nrow(Y[, , 1]))
	}
	YPS <- array(0, dim = dim(Y), dimnames = dimnames(Y))
	# GOF storage
	if (!bip) {
		GOF <- array(NA, dim = c(5, N, n_keep + 1))
		dimnames(GOF)[[1]] <- c("sd.rowmean", "sd.colmean", "dyad.dep", "cycle.dep", "trans.dep")
		if (!is.null(dimnames(Y)[[3]])) { dimnames(GOF)[[2]] <- dimnames(Y)[[3]] }
		dimnames(GOF)[[3]] <- c('obs', seq_len(n_keep))
		GOF[, , 1] <- apply(Y, 3, gof_stats, mode = "unipartite")
	} else {
		# bipartite: actor heterogeneity and family-appropriate rectangle dependence
		GOF <- array(NA, dim = c(3, N, n_keep + 1))
		dimnames(GOF)[[1]] <- .lame_bipartite_gof_names(family)
		if (!is.null(dimnames(Y)[[3]])) { dimnames(GOF)[[2]] <- dimnames(Y)[[3]] }
		dimnames(GOF)[[3]] <- c('obs', seq_len(n_keep))
		GOF[, , 1] <- apply(Y, 3, gof_stats_bipartite, warn_square = FALSE, family = family)
	}
	if (bip) {
		names(APS) <- rownames(Y[, , 1]) # row actors
		names(BPS) <- colnames(Y[, , 1]) # column actors
		rownames(U) <- rownames(Y[, , 1])
		rownames(V) <- colnames(Y[, , 1])
	} else {
		names(APS) <- names(BPS) <- rownames(U) <- rownames(V) <- rownames(Y[, , 1])
	}

	# parameter names, asymmetric case
	if (!symmetric) {
		colnames(VC) <- c("va", "cab", "vb", "rho", "ve")
		if (bip) {
			# bipartite: names from Xlist
			if (!is.null(Xlist) && length(Xlist) > 0) {
				p_names <- dimnames(Xlist[[1]])[[3]]
				if (is.null(p_names) || length(p_names) != ncol(BETA)) {
					nc <- ncol(BETA)
					n_extra <- nc - as.integer(intercept)
					p_names <- if (nc == 0L) {
						character(0)
					} else if (intercept && n_extra > 0) {
						c("intercept", paste0("x", seq_len(n_extra)))
					} else if (intercept) {
						"intercept"
					} else {
						paste0("x", seq_len(nc))
					}
				}
				colnames(BETA) <- p_names
			}
		} else {
			colnames(BETA) <- dimnames(X)[[3]]
		}
	}

	# parameter names, symmetric case
	if (symmetric) {
		colnames(VC) <- c("va", "ve")
		rb <- intercept + seq(1, pr, length = pr) ; cb <- intercept + pr + seq(1, pr, length = pr)
		bnames <- dimnames(X)[[3]]
		# index only when there are nodal covariates to drop: bnames[-numeric(0)] is character(0)
		# and would clear the names
		excl <- c(rb, cb)
		if (intercept) {
			bni <- bnames[1]
			bnn <- .lame_node_name(bnames[rb])
			bnd <- bnames[-c(1, excl)]
			colnames(BETA) <- c(bni, bnn, bnd)
		} else {
			bnn <- .lame_node_name(bnames[rb])
			bnd <- if (length(excl) > 0) bnames[-excl] else bnames
			colnames(BETA) <- c(bnn, bnd)
		}
	}

	# dynamic_beta: parse, initialise state and build the design caches the FFBS sampler needs;
	# with dynamic_beta = FALSE every branch falls through to the static path
	beta_dyn_labels <- .lame_coef_blocks(colnames(BETA), Xrow, Xcol, intercept, symmetric)
	beta_dyn <- parse_dynamic_beta(
		dynamic_beta = dynamic_beta,
		coef_names = colnames(BETA),
		coef_block = beta_dyn_labels,
		Tn = N,
		family = family,
		intercept_rule = isTRUE(dynamic_intercept_from_ab)
	)
	# the fit reports the mask and block labels on the stored layout
	beta_dyn_fit <- beta_dyn
	beta_to_store <- seq_along(beta_dyn$mask)
	# a symmetric fit stores one coefficient per nodal covariate but samples its row and column slices
	# separately, so the sampler's mask, indices and labels are expanded to the design layout
	if (symmetric && beta_dyn$any && dim(X)[3] > ncol(BETA)) {
		to_store <- integer(dim(X)[3])
		if (intercept) to_store[1L] <- 1L
		to_store[rb] <- intercept + seq_len(pr)
		to_store[cb] <- intercept + seq_len(pr)
		rest <- setdiff(seq_len(dim(X)[3]), c(if (intercept) 1L else integer(0), rb, cb))
		to_store[rest] <- intercept + pr + seq_along(rest)
		beta_dyn$mask <- beta_dyn$mask[to_store]
		beta_dyn$groups <- beta_dyn$groups[to_store]
		beta_dyn$dynamic_idx <- which(beta_dyn$mask)
		beta_dyn$static_idx <- which(!beta_dyn$mask)
		beta_dyn_labels <- beta_dyn_labels[to_store]
		beta_to_store <- to_store
	}
	# per-period long-format design matrices and the XtX / n_dyads caches for the FFBS, built only when
	# dynamic_beta is active
	if (beta_dyn$any) {
		p_beta <- ncol(BETA)
		Xdyn_list_per_t <- vector("list", N)
		Xstat_list_per_t <- vector("list", N)
		XtX_per_t <- vector("list", N)
		n_dyads_per_t <- vector("list", N)
		# unipartite X[,,,t] -> n*n x p; bipartite Xlist[[t]] -> nA*nB x p, in the sampler's actor order
		for (t in seq_len(N)) {
			if (bip) {
				Xt <- Xlist[[t]] # nA x nB x p
				n_long <- nA * nB
			} else {
				Xt <- X[, , , t] # n x n x p
				if (length(dim(Xt)) == 2L) Xt <- array(Xt, c(n, n, 1))
				n_long <- n * n
			}
			p_t <- dim(Xt)[3]
			Xmat <- matrix(0, n_long, p_t)
			for (k in seq_len(p_t)) Xmat[, k] <- as.numeric(Xt[, , k])
			if (length(beta_dyn$dynamic_idx) > 0L) {
				Xdyn_list_per_t[[t]] <- Xmat[, beta_dyn$dynamic_idx, drop = FALSE]
			} else {
				Xdyn_list_per_t[[t]] <- matrix(0, n_long, 0)
			}
			if (length(beta_dyn$static_idx) > 0L) {
				Xstat_list_per_t[[t]] <- Xmat[, beta_dyn$static_idx, drop = FALSE]
			} else {
				Xstat_list_per_t[[t]] <- matrix(0, n_long, 0)
			}
			XtX_per_t[[t]] <- crossprod(Xmat)
			n_dyads_per_t[[t]] <- n_long
		}
		# default N(0, g s2) of a static bipartite slope per unit of its covariate: g over the mean square of its column
		if (g_default && bip) {
			for (k in setdiff(beta_dyn$static_idx, if (intercept) 1L else integer(0))) {
				ms_k <- sum(vapply(XtX_per_t, function(m) m[k, k], numeric(1))) / max(sum(unlist(n_dyads_per_t)), 1)
				if (is.finite(ms_k) && ms_k > 0) g[k] <- g[k] / ms_k
			}
		}
		# unipartite static coefficients keep the panel design prior of a fit without paths: its marginal on
		# their columns, free of s2 (NULL for bipartite, whose static coefficients are N(0, g s2) each)
		panel_P <- if (!bip) .lame_replicated_prior(mXLong, xxLong, as.numeric(g[1L]), dim(xxLong)[1L], N)
		static_P0 <- if (!bip && length(beta_dyn$static_idx)) {
			.lame_static_panel_precision(panel_P, beta_dyn$static_idx)
		} else NULL
		# innovation scales: one diag(p_dyn) matrix per period
		Lambda_list <- build_beta_state_scales(
			beta_dyn,
			XtX_per_t,
			n_dyads_per_t
		)
		Lambda_full <- Lambda_list[[1]]
		# per-coefficient rho / sigma, broadcast from the per-block parameters
		rho_beta_by_group <- init_rho_beta(beta_dyn$group_names, prior)
		# kind of each block: the fit's, or rw1 for the intercept the dynamic_ab rule adds to ar1 blocks
		beta_kind_by_group <- stats::setNames(rep(dynamic_beta_kind, beta_dyn$n_groups), beta_dyn$group_names)
		if (!is.null(dynamic_beta_kind_intercept) && "intercept" %in% names(beta_kind_by_group)) {
			beta_kind_by_group[["intercept"]] <- dynamic_beta_kind_intercept
		}
		# rw1 pins rho to 1 and skips its sampling (the ar1 transition at rho = 1)
		rw1_group <- unname(beta_kind_by_group == "rw1")
		# prior$beta0_mean and prior$beta0_var give the first-state prior of the rw1 paths (required)
		.lame_beta0_prior_check(prior, beta_kind_by_group)
		n_ar1_groups <- sum(beta_kind_by_group == "ar1")
		if (any(rw1_group)) rho_beta_by_group[rw1_group] <- 1
		sigma_beta_by_group <- init_sigma_beta(beta_dyn$group_names, prior)
		if (dynamic_beta_pool %in% c("rho", "both") &&
				identical(dynamic_beta_kind, "ar1") && n_ar1_groups >= 2L) {
			pool_rho_mu <- 0
			pool_rho_tau <- 1
		}
		# integer group_id for the C++ FFBS / rho / sigma helpers
		dyn_groups <- beta_dyn$groups[beta_dyn$dynamic_idx]
		group_id <- as.integer(match(dyn_groups, beta_dyn$group_names))
		rho_by_coef <- rho_beta_by_group[group_id]
		sigma_by_coef <- sigma_beta_by_group[group_id]
		# AR(1) state prior at t = 0
		p_dyn <- length(beta_dyn$dynamic_idx)
		beta0_mean <- rep(prior$beta0_mean %||% 0, p_dyn)
		beta0_var <- prior$beta0_var %||% beta0_var_default
		# the default prior variance is per unit of the covariate: the variance over the mean square of the
		# design column (one for the intercept); a variance the caller sets is taken as given
		beta0_ms <- if (is.null(prior$beta0_var)) {
			vapply(beta_dyn$dynamic_idx, function(k) {
				num <- sum(vapply(XtX_per_t, function(m) m[k, k], numeric(1)))
				ms <- num / max(sum(unlist(n_dyads_per_t)), 1)
				if (is.finite(ms) && ms > 0) ms else 1
			}, numeric(1))
		} else rep(1, p_dyn)
		beta0_cov <- diag(beta0_var / beta0_ms, p_dyn)
		# initial beta path: the static draw replicated across periods
		beta_dyn_path <- matrix(0, N, p_dyn)
		for (t in seq_len(N)) beta_dyn_path[t, ] <- beta[beta_dyn$dynamic_idx]
		beta_static <- beta[beta_dyn$static_idx]
		# an ar1 path reverts to its own long-run mean, with the static coefficient prior (R/dynamic_beta_mean.R)
		beta_ar1 <- .lame_beta_ar1_mask(group_id, beta_kind_by_group)
		beta_centred <- any(beta_ar1)
		# an rw2 or matern32 path is its first-period level, under the static coefficient prior, plus its change
		beta_smooth <- dynamic_beta_kind %in% c("rw2", "matern32")
		beta_mu <- ifelse(beta_ar1, beta[beta_dyn$dynamic_idx], 0)
		beta_mu_g <- .lame_beta_mean_scale(g, beta_dyn$dynamic_idx, XtX_per_t, n_dyads_per_t, g_default, intercept)
		# a unipartite mean or level takes the prior its coefficient has when static: the marginal of the
		# panel prior on its column, free of s2 (R/residual_variance_prior.R); bipartite keeps N(0, g_k s2)
		beta_mu_v0 <- if (!bip && (beta_centred || beta_smooth)) {
			.lame_static_panel_var(panel_P, beta_dyn$dynamic_idx)
		} else NULL
		# 3d BETA storage for dynamic beta, [iter, p, t]
		BETA <- array(
			NA_real_,
			dim = c(nscan / odens, p_beta, N),
			dimnames = list(
				NULL,
				colnames(BETA),
				if (!is.null(pd_labs)) pd_labs else paste0("t", seq_len(N))
			)
		)
		# storage for the per-block AR(1) hyperparameters
		RHO_BETA <- matrix(
			NA_real_,
			nrow = nscan / odens,
			ncol = beta_dyn$n_groups,
			dimnames = list(NULL, beta_dyn$group_names)
		)
		SIGMA_BETA <- matrix(
			NA_real_,
			nrow = nscan / odens,
			ncol = beta_dyn$n_groups,
			dimnames = list(NULL, beta_dyn$group_names)
		)
		# storage for the long-run means, one column per stored ar1 coefficient
		mu_store_cols <- sort(unique(beta_to_store[beta_dyn$dynamic_idx[beta_ar1]]))
		MU_BETA <- if (beta_centred) matrix(
			NA_real_,
			nrow = nscan / odens,
			ncol = length(mu_store_cols),
			dimnames = list(NULL, colnames(BETA)[mu_store_cols])
		) else NULL
		# memory warning for large 3d BETA storage
		est_bytes <- prod(dim(BETA)) * 8
		if (est_bytes > 1024^3) {
			cli::cli_warn(c(
				"{.arg dynamic_beta} will allocate {.val {round(est_bytes/1024^3, 2)}} GB for 3-D BETA storage ({nscan/odens} draws x {p_beta} coefs x {N} periods).",
				"i" = "Increase {.arg odens}, decrease {.arg nscan}, or pass {.arg dynamic_beta} as a subset of coefficients to bound this."
			))
		}
	} else {
		# defaults for variables downstream branches may reference when beta_dyn$any is FALSE
		Xdyn_list_per_t <- NULL; Xstat_list_per_t <- NULL
		XtX_per_t <- NULL; n_dyads_per_t <- NULL
		Lambda_full <- NULL; Lambda_list <- NULL
		rho_beta_by_group <- numeric(0)
		sigma_beta_by_group <- numeric(0)
		beta_kind_by_group <- character(0); rw1_group <- logical(0); n_ar1_groups <- 0L
		.lame_beta0_prior_check(prior, beta_kind_by_group)
		rho_by_coef <- numeric(0); sigma_by_coef <- numeric(0)
		group_id <- integer(0)
		beta_dyn_path <- NULL; beta_static <- NULL; static_P0 <- NULL
		beta0_mean <- NULL; beta0_cov <- NULL
		RHO_BETA <- NULL; SIGMA_BETA <- NULL
		beta_ar1 <- logical(0); beta_centred <- FALSE; beta_smooth <- FALSE; beta_mu <- numeric(0); beta_mu_g <- numeric(0)
		beta_mu_v0 <- NULL
		MU_BETA <- NULL
	}
	# per-unit default g of a bipartite slope: g over the mean square of its design column
	if (g_default && bip && !isTRUE(beta_dyn$any) && length(Xlist) > 0L) {
		n_cells <- sum(vapply(Xlist, function(x) prod(dim(x)[1:2]), numeric(1)))
		for (k in setdiff(seq_along(g), if (intercept) 1L else integer(0))) {
			ms_k <- sum(vapply(Xlist, function(x) sum(x[, , k]^2, na.rm = TRUE), numeric(1))) / max(n_cells, 1)
			if (is.finite(ms_k) && ms_k > 0) g[k] <- g[k] / ms_k
		}
	}
	if (isTRUE(dynamic_rho)) {
		RHO <- matrix(
			NA_real_,
			nrow = nscan / odens,
			ncol = N,
			dimnames = list(NULL, pd_labs %||% paste0("t", seq_len(N)))
		)
		VE <- RHO
	} else {
		RHO <- NULL
		VE <- NULL
	}
	# pointwise log-likelihood storage for loo() / waic(): an in-memory [nscan/odens x n_obs] matrix, or with
	# save_log_lik = "chunked" per-column-chunk binary files that read_log_lik(fit) stitches back together
	log_lik_mode <- if (identical(save_log_lik, "chunked")) "chunked"
	else if (isTRUE(save_log_lik)) "memory"
	else "off"
	if (log_lik_mode != "off") {
		obs_idx <- .lame_score_index(Y, bipartite = bip, symmetric = symmetric)
		n_obs_per_t <- tabulate(obs_idx[, 3L], nbins = N)
		n_obs_total <- sum(n_obs_per_t)
		n_stored <- nscan / odens
		est_bytes <- as.numeric(n_stored) * n_obs_total * 8
		if (log_lik_mode == "memory" && est_bytes > 1024^3) {
			cli::cli_warn(c(
				"{.arg save_log_lik} = TRUE will allocate {.val {round(est_bytes/1024^3, 2)}} GB for the log-lik matrix ({n_stored} draws x {n_obs_total} obs).",
				"i" = "Increase {.arg odens}, switch to {.code save_log_lik = \"chunked\"}, or set {.arg save_log_lik} = FALSE."
			))
		}
		if (log_lik_mode == "memory") {
			LOG_LIK <- matrix(NA_real_, nrow = n_keep, ncol = n_obs_total)
			LOG_LIK_CONNS <- NULL
			LOG_LIK_META <- NULL
		} else {
			# chunked: one binary connection per chunk
			LOG_LIK <- NULL
			ll_dir <- if (is.null(log_lik_path)) {
				tempfile(pattern = "lame_loglik_", tmpdir = tempdir())
			} else log_lik_path
			dir.create(ll_dir, showWarnings = FALSE, recursive = TRUE)
			chunk_size <- max(1L, as.integer(log_lik_chunk_size))
			n_chunks <- as.integer(ceiling(n_obs_total / chunk_size))
			chunk_starts <- seq.int(1L, n_obs_total, by = chunk_size)
			chunk_ends <- pmin(chunk_starts + chunk_size - 1L, n_obs_total)
			chunk_files <- file.path(
				ll_dir,
				sprintf("loglik_chunk_%03d.bin", seq_len(n_chunks))
			)
			LOG_LIK_CONNS <- lapply(
				chunk_files,
				function(p)
					file(p, open = "wb")
			)
			LOG_LIK_META <- list(
				path = ll_dir,
				files = chunk_files,
				chunk_size = chunk_size,
				n_obs_total = n_obs_total,
				n_stored = n_stored,
				chunk_starts = chunk_starts,
				chunk_ends = chunk_ends,
				n_chunks = n_chunks
			)
		}
	} else {
		LOG_LIK <- NULL
		LOG_LIK_CONNS <- NULL
		LOG_LIK_META <- NULL
		obs_idx <- NULL
	}

	# numerical stability message, shown once
	if (verbose && symmetric) {
		cli::cli_div(theme = list(span.note = list(color = "grey60", "font-style" = "italic")))
		cli::cli_inform(c(
			"i" = "Covariance matrices are adjusted to positive definiteness when a draw needs it.",
			" " = cli::col_grey("The corrections are small."),
			" " = cli::col_grey("This is normal and does not affect model validity.")
		))
		cli::cli_end()
	}

	if (burn != 0 && verbose) {
		cli::cli_h3("Starting burn-in period...")
		cli::cli_progress_bar("Burn-in", total = burn, .envir = environment())
	}
	# snap indicators carried across scans for the storage gate
	delta_uv <- NULL
	delta_uv_v <- NULL
	if (bip && dynamic_uv && identical(dynamic_uv_kind, "snap") && isTRUE(.dyn_uv_has_rank)) {
		delta_uv <- matrix(0, nA, N)
		delta_uv_v <- matrix(0, nB, N)
	}
	# local scales carried across scans for the heavy-tailed dynamic UV kind
	if (dynamic_uv && identical(dynamic_uv_kind, "t")) {
		lambda_u <- matrix(1, n, N)
		lambda_v <- matrix(1, n, N)
	}
	checkpoint_layout <- list(
		family = family,
		mode = mode,
		symmetric = symmetric,
		dim_y = dim(Y),
		names_y = dimnames(Y),
		rank = R,
		intercept = intercept,
		rvar = rvar,
		cvar = cvar,
		dynamic_ab = dynamic_ab,
		dynamic_uv = dynamic_uv,
		dynamic_uv_kind = dynamic_uv_kind,
		dynamic_rho = dynamic_rho,
		dynamic_beta = beta_dyn_fit,
		dynamic_beta_kind = dynamic_beta_kind,
		dynamic_beta_pool = dynamic_beta_pool,
		per_actor = dynamic_beta_per_actor,
		ordinal_cutpoints = ordinal_cutpoints
	)
	# record mixed kinds (ar1 blocks with the rw1 intercept of dynamic_ab) in the checkpoint layout
	if (!is.null(dynamic_beta_kind_intercept) && any(rw1_group)) {
		checkpoint_layout$dynamic_beta_kind_by_block <- beta_kind_by_group
	}
	if (per_actor_active) checkpoint_layout$per_actor_model_version <- 2L
	# the current sampler state as a start_vals list, written into every checkpoint and returned as fit$start_vals
	.lame_snapshot_state <- function() {
		st <- list(
			Z = Z,
			beta = beta,
			a = if (dynamic_ab) a_mat else a,
			b = if (dynamic_ab) b_mat else b,
			U = if (.dyn_uv_has_rank) U_cube else U,
			V = if (.dyn_uv_has_rank) V_cube else V,
			rho = rho,
			s2 = s2,
			Sab = Sab
		)
		if (.dyn_uv_has_rank) {
			st$rho_uv <- rho_uv
			st$sigma_uv <- sigma_uv
		}
		if (dynamic_ab) {
			st$rho_ab <- rho_ab
			st$sigma_ab <- sigma_ab
		}
		if (bip && !is.null(G)) {
			st$G <- G
		}
		st$checkpoint_state <- .lame_checkpoint_capture(
			parent.env(environment()),
			checkpoint_layout
		)
		st
	}
	# gauge draws of the positions (scale split of U and V, factors against eigen-weights, paths);
	# prior$uv_split_move = FALSE switches them off
	uv_split_on <- !bip && !symmetric && R > 0L && !isTRUE(dynamic_uv) && !isTRUE(.dyn_uv_has_rank) && !is.null(uv_prior_static) &&
		!identical(prior[["uv_split_move"]], FALSE)
	uv_split_sym_on <- !bip && symmetric && R > 0L && !isTRUE(dynamic_uv) && !isTRUE(.dyn_uv_has_rank) &&
		!identical(prior[["uv_split_move"]], FALSE)
	uv_split_dyn_on <- !symmetric && isTRUE(dynamic_uv) && (bip && RA > 0 && RB > 0 || !bip && R > 0) &&
		!identical(prior[["uv_split_move"]], FALSE)
	uv_split_symdyn_on <- symmetric && !bip && isTRUE(dynamic_uv) && R > 0L && dynamic_uv_kind %in% c("ar1", "snap") &&
		!identical(prior[["uv_split_move"]], FALSE)
	uv_split_stats <- c(visits = 0, moved = 0)
	# stored draws are kept in the gauge rho_uv >= 0 (R/uv_rho_flip.R): a state at negative rho_uv is
	# saved as its mirror, which has the same likelihood and path prior, and turned back after the save
	.lame_uv_store_mirror <- function() {
		U_cube <<- .lame_uv_mirror(U_cube)
		if (!is.null(V_cube)) V_cube <<- .lame_uv_mirror(V_cube)
		rho_uv <<- -rho_uv
		invisible(NULL)
	}
	# exact scale draws of the rank-likelihood latent state, whole and per period;
	# prior$ordinal_scale_move = FALSE switches them off
	osm_on <- identical(family, "ordinal") && !identical(prior[["ordinal_scale_move"]], FALSE)
	osm_stats <- c(visits = 0, orbit_moved = 0)
	# exact scale draw of a binary probit predictor with the latent array integrated out;
	# controlled by prior$binary_scale_move and prior$binary_scale_every
	bso_on <- identical(family, "binary") && !isTRUE(dynamic_rho) && !identical(prior[["binary_scale_move"]], FALSE)
	bso_stats <- c(visits = 0, evals = 0, moved = 0)
	if (bso_on) bso_every <- max(1L, as.integer(prior[["binary_scale_every"]] %||% 5L))
	# restore after all initializers so the saved state enters the first transition exactly
	if (!is.null(checkpoint_start)) {
		.lame_checkpoint_restore(checkpoint_start, environment(), checkpoint_layout)
	}
	.lame_explicit_ordinal_support(
		family,
		ordinal_cutpoints,
		bip,
		symmetric,
		dcor || isTRUE(dynamic_rho),
		rho
	)
	# stationary-variance limits are joint prior support; start inside it, and a resumed state must already satisfy it
	cap_unit_start <- .lame_cap_unit(family, s2)
	if (dynamic_ab) {
		ab_start <- .lame_ar_start_support(
			rho_ab,
			sigma_ab,
			(prior$ab_var_cap %||% Inf) * cap_unit_start,
			resume = !is.null(checkpoint_start)
		)
		rho_ab <- ab_start$rho
		sigma_ab <- ab_start$sigma
	}
	if (.dyn_uv_has_rank && is.null(L_dyn)) {
		uv_start <- .lame_ar_start_support(
			rho_uv,
			sigma_uv,
			(prior$uv_var_cap %||% Inf) * cap_unit_start,
			sigma_max = prior$sigma_uv_max %||% Inf,
			resume = !is.null(checkpoint_start)
		)
		rho_uv <- uv_start$rho
		sigma_uv <- uv_start$sigma
	}
	if (.dyn_uv_has_rank && !is.null(L_dyn) &&
			is.finite(prior$uv_var_cap %||% Inf) && prior$uv_var_cap * cap_unit_start < 1) {
		cli::cli_abort(
			"The stationary-variance cap excludes the symmetric unit-variance position model at its starting residual scale.", call = NULL
		)
	}
	# symmetric: prior$sigma_uv_max caps the innovation sd sqrt(1 - rho_uv^2), bounding |rho_uv| below;
	# a fresh chain starts inside that bound, a resumed one must already lie inside it
	if (.dyn_uv_has_rank && !is.null(L_dyn) && is.finite(prior$sigma_uv_max %||% Inf)) {
		rho_min <- sqrt(max(0, 1 - prior$sigma_uv_max^2))
		if (rho_min >= 0.99) cli::cli_abort(
			c(
				"{.code prior$sigma_uv_max = {prior$sigma_uv_max}} leaves no persistence for a symmetric fit.",
				"i" = "Its paths have unit variance, so their innovation sd is {.code sqrt(1 - rho_uv^2)}, at least 0.141 with {.code |rho_uv| <= 0.99}."
			),
			call = NULL
		)
		if (abs(rho_uv) < rho_min) {
			if (!is.null(checkpoint_start)) cli::cli_abort(
				"Checkpoint AR hyperparameters lie outside the configured joint prior support; start a new chain.", call = NULL
			)
			rho_uv <- (if (rho_uv < 0) -1 else 1) * (rho_min + 0.99) / 2
			sigma_uv <- .lame_sym_uv_innov_sd(rho_uv)
		}
	}
	if (.dyn_uv_has_rank) {
		uv_start_bound <- as.numeric(prior$uv_max_abs %||% Inf)
		if (is.finite(uv_start_bound) && uv_start_bound > 0) {
			free_max <- if (symmetric) max(abs(U_cube)) else max(abs(U_cube), abs(V_cube))
			if (free_max > uv_start_bound) {
				if (!is.null(checkpoint_start)) cli::cli_abort(
					"The checkpoint coordinates exceed prior$uv_max_abs.", call = NULL
				)
				# initial values are arbitrary; put them strictly inside support
				U_cube <- U_cube * (0.5 * uv_start_bound / free_max)
				if (symmetric && !is.null(L_dyn)) {
					for (t in seq_len(N)) V_cube[, , t] <- matrix(U_cube[, , t], n, R) %*% diag(L_dyn, R)
				} else V_cube <- V_cube * (0.5 * uv_start_bound / free_max)
				U <- apply(U_cube, c(1, 2), mean)
				V <- apply(V_cube, c(1, 2), mean)
			}
		}
	}
	# pointwise log-likelihood of a stored draw per observed dyad, from its predictor EZ
	.lame_ll_row <- function(EZ) {
		n_obs_iter <- if (!is.null(LOG_LIK)) ncol(LOG_LIK) else LOG_LIK_META$n_obs_total
		ll_row <- numeric(n_obs_iter)
		# observed y and matching EZ in the same order
		y_obs <- Y[obs_idx]
		ez_obs <- EZ[obs_idx]
		# explicit ordinal and poisson observations use their fitted marginal laws
		if (use_explicit_cutpoints && !identical(log_lik_method, "augmented")) {
			ll_row <- .lame_explicit_ordinal_loglik(y_obs, ez_obs, alpha, ord_lvls)
		} else if (family == "poisson" && !identical(log_lik_method, "augmented")) {
			exposure_obs <- if (poisson_exposure_active) period_exposure[obs_idx[, 3L]] else rep(1, length(y_obs))
			positive_exposure <- exposure_obs > 0
			ll_row <- numeric(length(y_obs))
			ll_row[positive_exposure] <- .lame_pois_marginal_loglik(
				round(y_obs[positive_exposure]),
				ez_obs[positive_exposure] + log(exposure_obs[positive_exposure]),
				s2
			)
			ll_row[!positive_exposure & y_obs != 0] <- -Inf
		} else if (identical(log_lik_method, "augmented")) {
			# augmented-data contribution: Gaussian density of the latent z around its mean
			ll_row <- dnorm(
				Z[obs_idx],
				mean = ez_obs,
				sd = sqrt(if (length(s2) > 1L) s2[obs_idx[, 3L]] else s2),
				log = TRUE
			)
		} else if (family == "normal") {
			ll_row <- dnorm(y_obs, mean = ez_obs, sd = sqrt(if (length(s2) > 1L) s2[obs_idx[, 3L]] else s2), log = TRUE)
		} else if (family == "binary") {
			# signed log tails keep extreme probit scores
			ll_row <- .binary_pointwise_loglik(y_obs, ez_obs)
		} else if (family == "ordinal") {
			# data-induced ordinal: cumulative-probit log-likelihood with empirical cutpoints
			ll_row <- .ordinal_pointwise_loglik(y_obs, ez_obs)
		}
		ll_row
	}
	# chunked storage: append a draw's values to each chunk file, row-major within its column range
	.lame_ll_write <- function(ll_row) {
		for (cc in seq_len(LOG_LIK_META$n_chunks)) {
			writeBin(
				ll_row[LOG_LIK_META$chunk_starts[cc]:LOG_LIK_META$chunk_ends[cc]],
				LOG_LIK_CONNS[[cc]],
				size = 8L
			)
		}
	}
	# saves the fit so far to out_file: the stored draws and the state for start_vals of a later run
	.lame_periodic_save <- function() {
		# start_vals for future runs
		start_vals <- .lame_snapshot_state()
		rho_now <- .lame_rho_mask_empty(
			if (isTRUE(dynamic_rho)) RHO[seq_len(iter), , drop = FALSE] else NULL,
			if (isTRUE(dynamic_rho)) VE[seq_len(iter), , drop = FALSE] else NULL,
			VC,
			if (isTRUE(dynamic_rho)) .lame_rho_empty_periods(Y) else FALSE
		)
		fit <- get_fit_object(
			APS = APS,
			BPS = BPS,
			UVPS = UVPS,
			YPS = YPS,
			BETA = BETA,
			VC = rho_now$VC,
			GOF = GOF,
			Xlist = Xlist,
			actorByYr = actorByYr,
			colActorByYr = if (bip) colActorByYr else NULL,
			start_vals = start_vals,
			symmetric = symmetric,
			tryErrorChecks = tryErrorChecks,
			model.name = model.name,
			family = family,
			nA = if (bip) nA else NULL,
			nB = if (bip) nB else NULL,
			n_time = N,
			dynamic_uv = dynamic_uv,
			dynamic_ab = dynamic_ab,
			bip = bip,
			G = if (bip) G else NULL,
			dynamic_beta = beta_dyn$any,
			beta_dynamic_mask = beta_dyn_fit$mask,
			beta_dynamic_groups = beta_dyn_fit$groups,
			rho_beta = rho_beta_by_group,
			sigma_beta = sigma_beta_by_group,
			RHO_BETA = RHO_BETA,
			SIGMA_BETA = SIGMA_BETA,
			dynamic_rho = dynamic_rho,
			RHO = rho_now$RHO,
			VE = rho_now$VE,
			period_exposure = period_exposure
		)
		if (!is.null(UV_MEAN)) fit$UV_MEAN <- UV_MEAN
		save(fit, file = out_file)
		invisible(NULL)
	}
	# the compiled core runs the calls it covers (R/lame_core.R); the stored output is built below
	# from the state of every stored draw
	core_uv <- if (bip) isTRUE(RA > 0L && RB > 0L) else isTRUE(R_eff > 0L)
	core_fill <- function(x, v) {
		x[] <- rep_len(as.numeric(v), length(x))
		x
	}
	# moving coefficients drawn by the core's path step, copied into lame()'s variables:
	# paths (coefficients x periods), ar1 means, block and pooled hyperparameters
	core_gen <- .lame_core_gen(environment())
	core_pool_rho <- core_gen && dynamic_beta_pool %in% c("rho", "both") && identical(dynamic_beta_kind, "ar1") &&
		n_ar1_groups >= 2L
	core_beta_set <- function(bdv, mu, rg, sg, pool) {
		beta_dyn_path <<- t(matrix(as.numeric(bdv), length(beta_dyn$dynamic_idx), N))
		beta_mu <<- as.numeric(mu)
		rho_beta_by_group <<- stats::setNames(as.numeric(rg), beta_dyn$group_names)
		sigma_beta_by_group <<- stats::setNames(as.numeric(sg), beta_dyn$group_names)
		if (core_pool_rho) {
			pool_rho_mu <<- as.numeric(pool[2L])
			pool_rho_tau <<- as.numeric(pool[3L])
		}
	}
	# actor-specific slopes (actors x periods), their persistence and innovation variance
	core_pa_set <- function(th, ra, sa2) {
		theta_actor <<- core_fill(theta_actor, th)
		rho_actor <<- as.numeric(ra)
		sigma_actor_sq <<- as.numeric(sa2)
	}
	# the state the core hands back (last or checkpoint state) in lame()'s variables,
	# for start_vals, checkpoints and the chain extension
	core_set_state <- function(fin) {
		# the last state of the chain, for start_vals and the chain extension
		Z[] <<- fin$Z
		Sab <<- core_fill(Sab, fin$Sab)
		rho <<- core_fill(rho, fin$rho)
		# explicit cutpoints and the proposal scale of their marginal step
		if (use_explicit_cutpoints) {
			alpha <<- as.numeric(fin$alpha)
			tau_prop <<- as.numeric(fin$tau_prop)
		}
		s2 <<- core_fill(s2, fin$s2)
		bk <- as.numeric(fin$beta)
		if (core_gen) {
			core_beta_set(fin$bd, fin$mu, fin$rho_g, fin$sig_g, fin$pool)
			beta_static <<- core_fill(beta_static, bk[beta_dyn$static_idx])
			bk[beta_dyn$dynamic_idx] <- beta_dyn_path[N, ]
		}
		if (per_actor_active) core_pa_set(fin$th, fin$rho_a, fin$sig_a2)
		if (dynamic_ab) {
			# with an intercept it is the moving coefficient (beta_dyn); without one nothing moves in beta
			if (beta_dyn$any && !core_gen) {
				beta_dyn_path[, 1L] <<- fin$b0
				beta_static <<- core_fill(beta_static, bk[beta_dyn$static_idx])
				bk[beta_dyn$dynamic_idx] <- fin$b0[N]
				sigma_beta_by_group[1L] <<- fin$sig_b
			}
			a_lev <<- core_fill(a_lev, fin$a)
			b_lev <<- core_fill(b_lev, fin$b)
			a_mat <<- core_fill(a_mat, as.numeric(fin$a) + fin$da)
			b_mat <<- core_fill(b_mat, as.numeric(fin$b) + fin$db)
			a <<- core_fill(a, a_mat)
			b <<- core_fill(b, b_mat)
			rho_ab <<- fin$rho_ab
			sigma_ab <<- fin$sig_ab
		} else {
			a <<- core_fill(a, fin$a)
			b <<- core_fill(b, fin$b)
		}
		beta <<- core_fill(beta, bk)
		if (core_uv) {
			if (.dyn_uv_has_rank) {
				U_cube <<- core_fill(U_cube, fin$Ud)
				V_cube <<- core_fill(V_cube, fin$Vd)
				rho_uv <<- fin$rho_uv
				sigma_uv <<- sqrt(fin$w_uv * (1 - fin$rho_uv^2))
				# symmetric paths: the static weights of V_t = U_t L
				if (symmetric) L_dyn <<- as.numeric(fin$L)
				# the kind's state: local scales (t), resets and their probability (snap)
				if (identical(dynamic_uv_kind, "t")) {
					lambda_u <<- unname(fin$lam_u)
					lambda_v <<- unname(fin$lam_v)
				}
				if (identical(dynamic_uv_kind, "snap")) {
					delta_uv <<- unname(fin$del_u)
					delta_uv_v <<- unname(fin$del_v)
					pi_snap <<- as.numeric(fin$pi_snap)
				}
			} else {
				U <<- core_fill(U, fin$U)
				V <<- core_fill(V, fin$V)
			}
			if (bip) G <<- core_fill(G, fin$G)
		}
		# the state in the form the sampling loop leaves it
		if (symmetric) {
			dimnames(Sab) <<- NULL
		} else if (!bip) {
			dimnames(Sab) <<- if (isTRUE(rvar) && isTRUE(cvar)) list(c("a_inf", "b_inf"), c("a_inf", "b_inf"))
			if (dynamic_uv && identical(family, "normal")) dimnames(Z) <<- dimnames(Y)
		}
		# (with dynamic_rho the actor names stay on U and V)
		if (core_uv && !is.null(U) && !is.null(V) && !isTRUE(dynamic_rho)) {
			U <<- unname(U)
			V <<- unname(V)
		}
		if (.dyn_uv_has_rank) {
			U_cube <<- unname(U_cube)
			V_cube <<- unname(V_cube)
		}
		if (dynamic_ab && .dyn_uv_has_rank) {
			a <<- as.numeric(a_lev)
			b <<- as.numeric(b_lev)
		}
		if (bip) {
			if (!dynamic_ab) {
				a_mat <<- matrix(as.numeric(a), length(a), N)
				b_mat <<- matrix(as.numeric(b), length(b), N)
			}
			# static positions (rank 0: a placeholder column) as identical 3-d slices when the effects
			# are static, a matrix when they move
			if (!.dyn_uv_has_rank && !dynamic_ab && length(dim(U)) >= 2L && length(dim(V)) >= 2L) {
				U <<- array(as.numeric(U), c(dim(U)[1:2], N))
				V <<- array(as.numeric(V), c(dim(V)[1:2], N))
			}
		}
		invisible(NULL)
	}
	# between blocks of sweeps: the progress bar, the time budget (max_seconds) and checkpoints
	# (checkpoint_path, at the first block end after every checkpoint_every sweeps)
	core_bar <- .ame_core_progress(environment(), burn, nscan, isTRUE(verbose))
	core_ckpt_at <- 0L
	core_write_ckpt <- function(done) {
		.ckpt <- list(
			iter = as.integer(done),
			burn_remaining = max(0L, as.integer(burn - done)),
			seed = seed,
			start_vals = .lame_snapshot_state(),
			call_args = mc,
			resolved_prior = prior,
			requested_prior = .lame_input_prior,
			timestamp = Sys.time()
		)
		.ckpt_warned <<- .lame_write_checkpoint(.ckpt, checkpoint_path, .ckpt_warned)
	}
	core_out_of_time <- function() {
		is.finite(max_seconds) && .lame_monotonic_seconds() - .lame_start_time > max_seconds
	}
	core_watch <- is.finite(max_seconds) || !is.null(checkpoint_path)
	core_progress <- if (core_watch) function(s, state) {
		if (!is.null(core_bar)) core_bar(s)
		if (!is.null(checkpoint_path) && s - core_ckpt_at >= checkpoint_every) {
			core_set_state(state)
			core_write_ckpt(s)
			core_ckpt_at <<- s
		}
		!core_out_of_time()
	} else core_bar
	# builds lame()'s stored output from the core's draws: once the chain is done, and at every
	# periodic save on a copy of this frame, leaving the running call as it is
	core_replay <- quote({
		core_pn <- core_out$panel
		core_n <- if (is.null(core_out)) 0L else core_out$n_stored
		.lame_core_grow_stores(environment(), core_n)
		core_state <- function(k) {
			h <- core_pn$hyper[k, ]
			Sab <<- core_fill(Sab, if (bip) c(h[1L], 0, 0, h[3L]) else c(h[1L], h[2L], h[2L], h[3L]))
			rho <<- core_fill(rho, if (isTRUE(dynamic_rho)) core_pn$rhot[k, ] else h[4L])
			if (use_explicit_cutpoints) alpha <<- as.numeric(core_out$ALPHA[k, ])
			s2 <<- core_fill(s2, if (isTRUE(dynamic_rho)) core_pn$s2t[k, ] else h[5L])
			bk <- core_pn$beta[k, ]
			if (core_gen) {
				core_beta_set(
					core_pn$bd[k, ],
					core_pn$mu[k, ],
					core_pn$rho_g[k, ],
					core_pn$sig_g[k, ],
					core_pn$pool[k, ]
				)
				beta_static <<- core_fill(beta_static, bk[beta_dyn$static_idx])
				bk[beta_dyn$dynamic_idx] <- beta_dyn_path[N, ]
			}
			if (per_actor_active) core_pa_set(core_pn$th[, , k], core_pn$pa[k, 1L], core_pn$pa[k, 2L])
			if (dynamic_ab) {
				if (beta_dyn$any && !core_gen) {
					beta_dyn_path[, 1L] <<- core_pn$b0[k, ]
					beta_static <<- core_fill(beta_static, bk[beta_dyn$static_idx])
					bk[beta_dyn$dynamic_idx] <- core_pn$b0[k, N]
					sigma_beta_by_group[1L] <<- h[8L]
				}
				a_lev <<- core_fill(a_lev, core_pn$a[, k])
				b_lev <<- core_fill(b_lev, core_pn$b[, k])
				a_mat <<- core_fill(a_mat, core_pn$a_t[, , k])
				b_mat <<- core_fill(b_mat, core_pn$b_t[, , k])
				a <<- core_fill(a, a_mat)
				b <<- core_fill(b, b_mat)
				rho_ab <<- h[6L]
				sigma_ab <<- h[7L]
			} else {
				a <<- core_fill(a, core_pn$a[, k])
				b <<- core_fill(b, core_pn$b[, k])
			}
			beta <<- core_fill(beta, bk)
			if (core_uv) {
				if (.dyn_uv_has_rank) {
					U_cube <<- core_fill(U_cube, core_pn$U[, , k])
					V_cube <<- core_fill(V_cube, core_pn$V[, , k])
					rho_uv <<- h[9L]
					sigma_uv <<- sqrt(h[10L] * (1 - h[9L]^2))
					if (symmetric) L_dyn <<- as.numeric(core_pn$L[k, ])
					if (identical(dynamic_uv_kind, "snap")) {
						delta_uv <<- matrix(core_pn$del_u[, , k], dim(core_pn$del_u)[1L])
						delta_uv_v <<- matrix(core_pn$del_v[, , k], dim(core_pn$del_v)[1L])
						pi_snap <<- core_pn$pi_snap[k]
					}
				} else {
					U <<- core_fill(U, core_pn$U[, , k])
					V <<- core_fill(V, core_pn$V[, , k])
				}
				if (bip) G <<- core_fill(G, core_pn$G[, , k])
			}
			invisible(NULL)
		}
		# actors present in each period (all when none): the cells over which the intercept carries
		# the average of the position term, and each period's share of the panel's cells
		if (!is.null(UV_MEAN)) {
			uv_present <- function(names_all, names_t, n_all) {
				k <- if (is.null(names_all) || is.null(names_t)) seq_len(n_all) else which(names_all %in% names_t)
				if (length(k) == 0L) seq_len(n_all) else k
			}
			uv_rows <- lapply(seq_len(N), function(t) uv_present(dimnames(Y)[[1L]], actorByYr[[t]], if (bip) nA else n))
			uv_cols <- lapply(
				seq_len(N),
				function(t) uv_present(
					dimnames(Y)[[2L]],
					if (bip) colActorByYr[[t]] else actorByYr[[t]],
					if (bip) nB else n
				)
			)
			uv_w <- lengths(uv_rows) * lengths(uv_cols)
			uv_w <- uv_w / sum(uv_w)
		}
		for (iter in seq_len(core_n)) {
			core_state(iter)
			uv_store_mirror <- .dyn_uv_has_rank && length(rho_uv) == 1L && is.finite(rho_uv) && rho_uv < 0
			if (uv_store_mirror) .lame_uv_store_mirror()
			# actor-specific slopes: their part of the predictor, their draws or running summaries
			if (per_actor_active) {
				per_actor_offset <- .lame_per_actor_offset(theta_actor, per_actor_X, dynamic_beta_per_actor)
				per_actor_offset_sum <- per_actor_offset_sum + per_actor_offset
				if (keep_per_actor %in% c("draws", "auto") && exists("THETA_ACTOR", inherits = FALSE)) {
					THETA_ACTOR[iter, , ] <- theta_actor
				}
				if (keep_per_actor == "summary") {
					theta_actor_n_obs <- theta_actor_n_obs + 1L
					delta_run <- theta_actor - theta_actor_mean
					theta_actor_mean <- theta_actor_mean + delta_run / theta_actor_n_obs
					theta_actor_m2 <- theta_actor_m2 + delta_run * (theta_actor - theta_actor_mean)
				}
				RHO_ACTOR[iter] <- rho_actor
				SIGMA_ACTOR[iter] <- sqrt(sigma_actor_sq)
				FC_STATE$theta[, iter] <- theta_actor[, N]
			}

			# per-period full beta path when dynamic_beta is on, for 3-d BETA storage and summaries
			beta_path_now_store <- if (beta_dyn$any) {
				bp <- matrix(0, N, length(beta))
				for (t in seq_len(N)) {
					bp[t, ] <- assemble_beta_path(
						beta_dyn_path[t, ],
						beta_static,
						beta_dyn$dynamic_idx,
						beta_dyn$static_idx,
						length(beta)
					)
				}
				bp
			} else NULL
			# pointwise log-likelihood of the stored draw, from its predictor (augmented: from the core)
			if ((!is.null(LOG_LIK) || !is.null(LOG_LIK_CONNS)) && !is.null(core_pn$ll_aug)) {
				if (!is.null(LOG_LIK)) LOG_LIK[iter, ] <- core_pn$ll_aug[iter, ] else .lame_ll_write(core_pn$ll_aug[iter, ])
			} else if (!is.null(LOG_LIK) || !is.null(LOG_LIK_CONNS)) {
				EZ <- .lame_saved_predictor(
					Xlist,
					if (beta_dyn$any) beta_path_now_store else matrix(rep(beta, each = N), N, length(beta)),
					if (dynamic_ab) a_mat else matrix(a, dim(Y)[1L], N),
					if (dynamic_ab) b_mat else matrix(b, dim(Y)[2L], N),
					if (.dyn_uv_has_rank) U_cube else U,
					if (.dyn_uv_has_rank) V_cube else V,
					G = if (bip) G else NULL,
					rank_active = R_eff > 0,
					offset = if (per_actor_active) per_actor_offset else NULL
				)
				if (!is.null(LOG_LIK)) {
					LOG_LIK[iter, ] <- .lame_ll_row(EZ)
				} else .lame_ll_write(.lame_ll_row(EZ))
			}
			# reported parameterisation: with static positions the draw is stored in identified form, positions
			# centred over actors with the removed row / column parts added to the effects and the constant to the
			# intercept, leaving the predictor unchanged. dynamic positions and the sampler state are left as they are
			beta_rep <- beta
			beta_path_rep <- beta_path_now_store
			a_rep <- a
			b_rep <- b
			a_mat_rep <- if (dynamic_ab) a_mat else NULL
			b_mat_rep <- if (dynamic_ab) b_mat else NULL
			a_lev_rep <- if (dynamic_ab) a_lev else NULL
			b_lev_rep <- if (dynamic_ab) b_lev else NULL
			U_rep <- U
			V_rep <- V
			if (isTRUE(rvar) && isTRUE(cvar) && !.dyn_uv_has_rank &&
					R_eff > 0 && !is.null(U) && !is.null(V) &&
					NCOL(U) > 0L && NCOL(V) > 0L) {
				U_st <- if (length(dim(U)) == 3L) matrix(U[, , 1L], nrow = dim(U)[1L]) else as.matrix(U)
				V_st <- if (length(dim(V)) == 3L) matrix(V[, , 1L], nrow = dim(V)[1L]) else as.matrix(V)
				G_st <- if (bip && !is.null(G)) G else diag(1, ncol(U_st))
				cen_rep <- if (all(is.finite(U_st)) && all(is.finite(V_st)) && all(is.finite(G_st)) &&
						ncol(U_st) == nrow(G_st) && ncol(V_st) == ncol(G_st) &&
						nrow(U_st) == length(a_rep) && nrow(V_st) == length(b_rep)) {
					.lame_center_uv_period(U_st, V_st, G_st)
				} else NULL
				if (!is.null(cen_rep)) {
					a_row <- cen_rep$a_row
					b_col <- cen_rep$b_col
					cst <- cen_rep$const
					if (symmetric) {
						# one effect per actor: under V = U L the row and column halves are the same vector; averaging keeps
						# that under rounding
						a_row <- (a_row + b_col) / 2
						b_col <- a_row
					}
					if (isTRUE(intercept) && length(beta_rep) > 0L && is.finite(beta_rep[1L])) {
						beta_rep[1L] <- beta_rep[1L] + cst
						if (!is.null(beta_path_rep)) beta_path_rep[, 1L] <- beta_path_rep[, 1L] + cst
					} else if (symmetric) {
						# a shared actor effect appears twice in each predictor
						a_row <- a_row + cst / 2
						b_col <- b_col + cst / 2
					} else {
						a_row <- a_row + cst
					}
					a_rep <- a_rep + a_row
					b_rep <- b_rep + b_col
					if (dynamic_ab) {
						a_mat_rep <- a_mat_rep + a_row
						b_mat_rep <- b_mat_rep + b_col
						a_lev_rep <- a_lev_rep + a_row
						b_lev_rep <- b_lev_rep + b_col
					}
					if (length(dim(U)) == 3L) {
						U_rep <- U
						for (tt in seq_len(dim(U)[3L])) U_rep[, , tt] <- cen_rep$U
					} else U_rep <- cen_rep$U
					if (length(dim(V)) == 3L) {
						V_rep <- V
						for (tt in seq_len(dim(V)[3L])) V_rep[, , tt] <- cen_rep[["V"]]
					} else V_rep <- cen_rep[["V"]]
				}
			}
			# the intercept carries the average of U_t G V_t' over the present actors' cells (identified only
			# together); the reported term has it removed and the coordinates stay as drawn
			uv_shift <- NULL
			if (!is.null(UV_MEAN)) {
				Gm <- if (bip) G else diag(1, R_eff)
				U_st <- if (.dyn_uv_has_rank) NULL else if (length(dim(U)) == 3L) matrix(U[, , 1L], nrow = dim(U)[1L]) else as.matrix(U)
				V_st <- if (.dyn_uv_has_rank) NULL else if (length(dim(V)) == 3L) matrix(V[, , 1L], nrow = dim(V)[1L]) else as.matrix(V)
				uv_avg <- vapply(seq_len(N), function(t) {
					Ut <- if (.dyn_uv_has_rank) matrix(U_cube[uv_rows[[t]], , t], length(uv_rows[[t]])) else
						U_st[uv_rows[[t]], , drop = FALSE]
					Vt <- if (.dyn_uv_has_rank) matrix(V_cube[uv_cols[[t]], , t], length(uv_cols[[t]])) else
						V_st[uv_cols[[t]], , drop = FALSE]
					sum(colMeans(Ut) * (Gm %*% colMeans(Vt)))
				}, numeric(1))
				if (.dyn_uv_has_rank && beta_dyn$any && isTRUE(beta_dyn$mask[1L])) {
					uv_shift <- uv_avg
					beta_path_rep[, 1L] <- beta_path_rep[, 1L] + uv_shift
				} else {
					uv_shift <- rep(sum(uv_w * uv_avg), N)
					beta_rep[1L] <- beta_rep[1L] + uv_shift[1L]
					if (!is.null(beta_path_rep)) beta_path_rep[, 1L] <- beta_path_rep[, 1L] + uv_shift
				}
				UV_MEAN[iter, ] <- uv_shift
			}
			# the summaries the chain policy compares across the run
			.chain_acc <- .lame_chain_acc_update(
				.chain_acc,
				iter,
				core_n,
				if (dynamic_ab) a_mat_rep else a_rep,
				if (dynamic_ab) b_mat_rep else b_rep,
				if (R_eff > 0) { if (.dyn_uv_has_rank) U_cube else U_rep } else NULL,
				if (R_eff > 0) { if (.dyn_uv_has_rank) V_cube else V_rep } else NULL,
				if (bip) G else NULL,
				uv_shift = uv_shift
			)
			FC_STATE$a[, iter] <- if (dynamic_ab) a_mat_rep[, N] else a_rep
			FC_STATE$b[, iter] <- if (dynamic_ab) b_mat_rep[, N] else b_rep
			if (dynamic_ab) {
				FC_STATE$a_level[, iter] <- a_lev_rep
				FC_STATE$b_level[, iter] <- b_lev_rep
			}
			if (!is.null(FC_STATE$U)) {
				FC_STATE$U[, , iter] <- if (.dyn_uv_has_rank) U_cube[, , N] else
				if (length(dim(U_rep)) == 3L) U_rep[, , 1L] else U_rep
				FC_STATE$V[, , iter] <- if (.dyn_uv_has_rank) V_cube[, , N] else
				if (length(dim(V_rep)) == 3L) V_rep[, , 1L] else V_rep
				if (bip) FC_STATE$G[, , iter] <- G
			}
			# store beta and VC, symmetric case
			if (!is.null(A_SAMPLES) && iter %% thin_ab == 0L) {
				ab_idx <- iter %/% thin_ab
				if (dynamic_ab) {
					A_SAMPLES[, , ab_idx] <- a_mat_rep
					B_SAMPLES[, , ab_idx] <- b_mat_rep
					A_LEVEL_SAMPLES[, ab_idx] <- a_lev_rep
					B_LEVEL_SAMPLES[, ab_idx] <- b_lev_rep
				} else {
					A_SAMPLES[, ab_idx] <- a_rep
					B_SAMPLES[, ab_idx] <- b_rep
				}
			}
			if (symmetric) {
				br <- beta_rep[rb] ; bc <- beta_rep[cb] ; bn <- (br + bc) / 2
				# build the exclude index explicitly, since beta[-integer(0)] would be empty when there are no nodal covariates
				excl_idx <- c(if (intercept) 1L else integer(0), rb, cb)
				bint <- if (intercept) beta_rep[1L] else numeric(0)
				bdyad <- if (length(excl_idx) > 0L) beta_rep[-excl_idx] else beta_rep
				sbeta <- c(bint, bn, bdyad)
				if (beta_dyn$any) {
					# 3-d BETA storage: the same rb/cb merge applied to each period's beta
					for (t in seq_len(N)) {
						b_t <- beta_path_rep[t, ]
						brt <- b_t[rb]; bct <- b_t[cb]; bnt <- (brt + bct) / 2
						excl_t <- c(if (intercept) 1L else integer(0), rb, cb)
						bint_t <- if (intercept) b_t[1L] else numeric(0)
						bdyad_t <- if (length(excl_t) > 0L) b_t[-excl_t] else b_t
						st <- c(bint_t, bnt, bdyad_t)
						BETA[iter, , t] <- st
					}
				} else {
					BETA[iter, ] <- sbeta
				}
				VC[iter, ] <- c(Sab[1, 1], s2)
			}
			# store beta and VC, asymmetric case
			if (!symmetric) {
				if (beta_dyn$any) {
					BETA[iter, , ] <- t(beta_path_rep) # p x t slot
				} else {
					BETA[iter, ] <- beta_rep
				}
				rho_store <- if (isTRUE(dynamic_rho)) mean(rho, na.rm = TRUE) else rho
				s2_store <- if (isTRUE(dynamic_rho)) mean(s2, na.rm = TRUE) else s2
				VC[iter, ] <- c(Sab[upper.tri(Sab, diag = TRUE)], rho_store, s2_store)
			}
			# store dynamic parameters
			if (dynamic_ab && !is.null(rho_ab)) {
				RHO_AB[iter] <- rho_ab
				if (!is.null(sigma_ab)) SIGMA_AB[iter] <- sigma_ab
			}
			if (dynamic_uv && !is.null(rho_uv)) {
				RHO_UV[iter] <- rho_uv
				if (!is.null(sigma_uv)) SIGMA_UV[iter] <- sigma_uv
			}
			# optional draw-level storage of the full dynamic cubes (skipped on non-dynamic branches)
			if (!is.null(U_DRAWS) &&
					exists("U_cube", inherits = FALSE) && !is.null(U_cube) &&
					length(dim(U_cube)) == 3L &&
					exists("V_cube", inherits = FALSE) && !is.null(V_cube) &&
					length(dim(V_cube)) == 3L) {
				U_DRAWS[, , , iter] <- U_cube
				V_DRAWS[, , , iter] <- V_cube
			}
			# static latent-position draw storage; a static bipartite U / V held as identical 3-d slices stores slice 1
			if (!is.null(U_SAMPLES)) {
				U_SAMPLES[, , iter] <- if (length(dim(U_rep)) == 3L)
					matrix(U_rep[, , 1L], nrow = dim(U_rep)[1L]) else U_rep
				if (!is.null(V_SAMPLES)) {
					V_SAMPLES[, , iter] <- if (length(dim(V_rep)) == 3L)
						matrix(V_rep[, , 1L], nrow = dim(V_rep)[1L]) else V_rep
				}
			}
			# bipartite G draws accompany the latent draws so U G V' can be rebuilt per draw (as in ame())
			if (!is.null(G_SAMPLES) && !is.null(G) &&
					identical(dim(G), dim(G_SAMPLES)[1:2])) {
				G_SAMPLES[, , iter] <- G
			}
			if (isTRUE(dynamic_rho) && !is.null(RHO)) {
				RHO[iter, ] <- .lame_expand_rho(rho, N)
				VE[iter, ] <- .lame_expand_s2(s2, N)
			}
			if (dynamic_uv && identical(dynamic_uv_kind, "snap") && !is.null(pi_snap)) {
				PI_SNAP[iter] <- pi_snap
			}
			# store dynamic_beta hyperparameters
			if (beta_dyn$any) {
				RHO_BETA[iter, ] <- rho_beta_by_group
				SIGMA_BETA[iter, ] <- sigma_beta_by_group
				if (beta_centred) {
					MU_BETA[iter, ] <- .lame_beta_mean_store(
						beta_mu,
						beta_ar1,
						beta_dyn$dynamic_idx,
						beta_to_store,
						mu_store_cols
					)
				}
			}
			# store explicit ordinal cutpoints alpha_2..alpha_{K-1} (none for K = 2)
			if (use_explicit_cutpoints && !is.null(ALPHA)) {
				ALPHA[iter, ] <- alpha[-1L]
			}
			# update posterior sums of random effects
			if (.dyn_uv_has_rank && !is.null(U_cube) && !is.null(V_cube)) {
				if (!.lame_uv_ok(U_cube, V_cube)) {
					U_cube[!is.finite(U_cube)] <- 0
					V_cube[!is.finite(V_cube)] <- 0
					tryErrorChecks$UV <- tryErrorChecks$UV + 1L
				}
				U_SUM <- U_SUM + U_cube
				V_SUM <- V_SUM + V_cube
				if (exists("U_SUM_SQ")) { U_SUM_SQ <- U_SUM_SQ + U_cube^2 }
				if (exists("V_SUM_SQ")) { V_SUM_SQ <- V_SUM_SQ + V_cube^2 }
				if (exists("L_dyn", inherits = FALSE) && !is.null(L_dyn)) {
					L_SUM <- if (is.null(L_SUM)) L_dyn else L_SUM + L_dyn
					L_N <- L_N + 1L
				}
				if (identical(dynamic_uv_kind, "snap") && !is.null(DELTA_SUM) && !is.null(delta_uv)) {
					du_store <- delta_uv
					du_store[!snap_eligible_u] <- NA_real_
					DELTA_SUM <- DELTA_SUM + ifelse(is.finite(du_store), du_store, 0)
					DELTA_COUNT <- DELTA_COUNT + ifelse(is.finite(du_store), 1L, 0L)
					if (!is.null(DELTA_SUM_V) && !is.null(delta_uv_v)) {
						dv_store <- delta_uv_v
						dv_store[!snap_eligible_v] <- NA_real_
						DELTA_SUM_V <- DELTA_SUM_V + ifelse(is.finite(dv_store), dv_store, 0)
						DELTA_COUNT_V <- DELTA_COUNT_V + ifelse(is.finite(dv_store), 1L, 0L)
					}
					if (!is.null(SNAP_DRAWS)) {
						SNAP_DRAWS[iter, , ] <- du_store
						if (!symmetric && !is.null(SNAP_DRAWS_V) && !is.null(delta_uv_v)) {
							SNAP_DRAWS_V[iter, , ] <- dv_store
						}
					}
				}
				# UV products for each time point
				for (t in 1:N) {
					U_t <- U_cube[, , t, drop = FALSE]
					V_t <- V_cube[, , t, drop = FALSE]
					if (bip) {
						U_t <- matrix(U_t, nrow = nA, ncol = RA)
						V_t <- matrix(V_t, nrow = nB, ncol = RB)
						# the reported term: the average the intercept carries is removed
						UVPS[, , t] <- UVPS[, , t] + (U_t %*% G %*% t(V_t) - if (is.null(uv_shift)) 0 else uv_shift[t])
					} else {
						U_t <- matrix(U_t, nrow = n, ncol = R)
						V_t <- matrix(V_t, nrow = n, ncol = R)
						UVPS[, , t] <- UVPS[, , t] + (U_t %*% t(V_t) - if (is.null(uv_shift)) 0 else uv_shift[t])
					}
				}
			} else if (R_eff > 0) {
				if (bip) {
					# bipartite: 2d slices with the G interaction matrix
					U_2d <- if (length(dim(U_rep)) == 3) U_rep[, , 1] else U_rep
					V_2d <- if (length(dim(V_rep)) == 3) V_rep[, , 1] else V_rep
					UVPS <- UVPS + (U_2d %*% G %*% t(V_2d) - if (is.null(uv_shift)) 0 else uv_shift[1L])
				} else {
					UVPS <- UVPS + (U_rep %*% t(V_rep) - if (is.null(uv_shift)) 0 else uv_shift[1L])
				}
			}
			if (dynamic_ab) {
				# dynamic ab: accumulate time-specific effects
				if (iter == 1) {
					APS_dyn <- a_mat_rep
					BPS_dyn <- b_mat_rep
					# running sums of the actor levels behind the paths
					A_LEV_SUM <- a_lev_rep
					B_LEV_SUM <- b_lev_rep
					# Welford streaming mean and second moment for the per-period posterior sd (fit$a_dynamic_sd, fit$b_dynamic_sd)
					ab_dyn_n <- 0L
					a_dyn_mean <- matrix(0, nrow(a_mat), ncol(a_mat))
					a_dyn_m2 <- matrix(0, nrow(a_mat), ncol(a_mat))
					b_dyn_mean <- matrix(0, nrow(b_mat), ncol(b_mat))
					b_dyn_m2 <- matrix(0, nrow(b_mat), ncol(b_mat))
				} else {
					APS_dyn <- APS_dyn + a_mat_rep
					BPS_dyn <- BPS_dyn + b_mat_rep
					A_LEV_SUM <- A_LEV_SUM + a_lev_rep
					B_LEV_SUM <- B_LEV_SUM + b_lev_rep
				}
				# streaming variance update at every stored draw
				ab_dyn_n <- ab_dyn_n + 1L
				d_a <- a_mat_rep - a_dyn_mean
				a_dyn_mean <- a_dyn_mean + d_a / ab_dyn_n
				a_dyn_m2 <- a_dyn_m2 + d_a * (a_mat_rep - a_dyn_mean)
				d_b <- b_mat_rep - b_dyn_mean
				b_dyn_mean <- b_dyn_mean + d_b / ab_dyn_n
				b_dyn_m2 <- b_dyn_m2 + d_b * (b_mat_rep - b_dyn_mean)
				APS <- APS + rowMeans(a_mat_rep)
				BPS <- BPS + rowMeans(b_mat_rep)
			} else {
				APS <- APS + a_rep
				BPS <- BPS + b_rep
				APS2 <- APS2 + a_rep^2
				BPS2 <- BPS2 + b_rep^2
			}
		}
		iter <- core_n + 1L
		s <- burn + nscan
		# nothing ran when the time budget was gone before the first sweep
		if (!is.null(core_out)) {
			YPS[] <- core_pn$YPS
			if (gof && core_n > 0L) GOF[, , 1L + seq_len(core_n)] <- aperm(core_pn$GOF, c(2L, 3L, 1L))
			core_set_state(core_out$final)
			# records of the family moves the core carries
			core_mv <- core_out$moves
			.lame_cap_env$hits <- as.integer(core_mv[["cap_hits"]])
			.lame_cap_env$draws <- as.integer(core_mv[["cap_draws"]])
			# sweeps with a prior-bound rejection: a path past prior$uv_max_abs or a G draw past its cap
			uv_rail_count <- uv_rail_count + as.integer(core_mv[["uv_rail"]])
			g_rail_count <- g_rail_count + as.integer(core_mv[["g_rail"]])
			tryErrorChecks$UV <- tryErrorChecks$UV + as.integer(core_mv[["uv_rail"]])
			tryErrorChecks$G <- tryErrorChecks$G + as.integer(core_mv[["g_rail"]])
			if (isTRUE(uv_split_on) || isTRUE(uv_split_dyn_on) || isTRUE(uv_split_sym_on) || isTRUE(uv_split_symdyn_on))
				uv_split_stats[] <- c(core_mv[["split_visits"]], core_mv[["split_moved"]])
			if (identical(family, "binary") && isTRUE(bso_on) && core_mv[["scale_visits"]] > 0) {
				bso_stats[] <- c(core_mv[["scale_visits"]], core_mv[["scale_evals"]], core_mv[["scale_moved"]])
			} else bso_on <- FALSE
			if (identical(family, "ordinal") && exists("osm_on", inherits = FALSE) && isTRUE(osm_on) && core_mv[["ord_visits"]] > 0) {
				osm_stats[] <- c(core_mv[["ord_visits"]], core_mv[["ord_moved"]])
			}
		}
	})
	core_frame <- environment()
	core_save <- if (isTRUE(periodic_save) && !is.null(out_file)) function(part) {
		e2 <- .lame_frame_copy(core_frame)
		e2$core_out <- part
		# the log-likelihood files belong to the run itself
		e2$LOG_LIK_CONNS <- NULL
		eval(core_replay, e2)
		e2$.lame_periodic_save()
		invisible(NULL)
	}
	core_extra <- c(
		if (!is.null(core_save)) list(save_at = as.integer(save_points), save = core_save),
		list(lean = .lame_lean)
	)
	if (core_out_of_time()) {
		# the budget ran out before the first sweep: no draws, and a checkpoint of the starting state
		core_out <- NULL
	} else {
		core_out <- .lame_core_sample(environment(), core_progress, progress_state = core_watch, ctl_extra = core_extra)
	}
	if (is.null(core_out) || isTRUE(core_out$stopped)) {
		core_done <- if (is.null(core_out)) 0L else as.integer(core_out$sweeps)
		if (verbose) cli::cli_inform(c(
			"i" = "Reached {.arg max_seconds} = {.val {max_seconds}}s at iteration {core_done + 1L} (of {nscan + burn}); terminating early."
		))
		.lame_terminated_early <- TRUE
		if (!is.null(core_out)) core_set_state(core_out$final)
		if (!is.null(checkpoint_path)) core_write_ckpt(core_done)
	}
	eval(core_replay)
	# the last state of a completed run, for lame_resume(path)
	if (!is.null(core_out) && !isTRUE(core_out$stopped) && !is.null(checkpoint_path)) core_write_ckpt(as.integer(core_out$sweeps))
	if (verbose) {
		cli::cli_progress_done()
		cli::cli_alert_success("MCMC sampling complete")
	}
	total_iters <- nscan + burn
	# a time budget that ran out before the first stored draw leaves nothing to summarise; the fit is
	# still returned so its checkpoint can be resumed
	no_draws_stored <- isTRUE(.lame_terminated_early) &&
		(!exists("iter", inherits = FALSE) || !is.numeric(iter) || iter < 2L)
	if (no_draws_stored) {
		cli::cli_warn(
			c(
				"{.arg max_seconds} elapsed before any draw was stored; the returned fit carries no posterior draws.",
				"i" = "Continue the chains with {.code lame_resume(fit, nscan_more = N, max_seconds = Inf)}, or refit with a larger {.arg max_seconds} or a shorter {.arg burn}."
			),
			class = "lame_no_draws"
		)
	}
	# after an early exit under max_seconds, trim every per-draw store to the draws that exist
	n_planned_draws <- nscan / odens
	n_stored_draws <- n_planned_draws
	if (isTRUE(.lame_terminated_early) && exists("iter", inherits = FALSE) &&
			is.numeric(iter) && iter >= 2L && (iter - 1L) < n_planned_draws) {
		n_stored_draws <- iter - 1L
		keep <- seq_len(n_stored_draws)
		trim_draws <- function(x) {
			if (is.null(x)) return(x)
			nd <- length(dim(x))
			if (nd == 0L && length(x) == n_planned_draws) return(x[keep])
			if (nd == 2L && dim(x)[1L] == n_planned_draws) return(x[keep, , drop = FALSE])
			if (nd == 3L && dim(x)[1L] == n_planned_draws) return(x[keep, , , drop = FALSE])
			x
		}
		for (nm in c(
			"BETA", "VC", "ALPHA", "RHO_AB", "SIGMA_AB", "UV_MEAN",
			"RHO_UV", "SIGMA_UV", "PI_SNAP", "SNAP_DRAWS", "SNAP_DRAWS_V",
			"RHO_BETA", "SIGMA_BETA", "MU_BETA", "RHO", "VE", "LOG_LIK", "THETA_ACTOR",
			"RHO_ACTOR", "SIGMA_ACTOR"
		)) {
			if (exists(nm, inherits = FALSE)) assign(nm, trim_draws(get(nm, inherits = FALSE)))
		}
		if (exists("GOF", inherits = FALSE) && !is.null(GOF) && length(dim(GOF)) == 3L &&
				dim(GOF)[3L] == n_planned_draws + 1L) {
			GOF <- GOF[, , c(1L, keep + 1L), drop = FALSE]
		}
		if (exists("U_DRAWS", inherits = FALSE) && !is.null(U_DRAWS) && length(dim(U_DRAWS)) == 4L &&
				dim(U_DRAWS)[4L] == n_planned_draws) {
			U_DRAWS <- U_DRAWS[, , , keep, drop = FALSE]
			V_DRAWS <- V_DRAWS[, , , keep, drop = FALSE]
		}
		# static position draws and bipartite G draws keep the draw in their last margin
		for (nm in c("U_SAMPLES", "V_SAMPLES", "G_SAMPLES")) {
			x <- if (exists(nm, inherits = FALSE)) get(nm, inherits = FALSE) else NULL
			if (!is.null(x) && length(dim(x)) == 3L && dim(x)[3L] == n_planned_draws) {
				assign(nm, x[, , keep, drop = FALSE])
			}
		}
	}
	# compare the stored predictive-draw average with the observed level (.lame_predictive_level_check)
	.lame_predictive_level_check(
		family,
		(isTRUE(dynamic_ab) || isTRUE(dynamic_uv)) && !isTRUE(.lame_terminated_early),
		if (exists("YPS", inherits = FALSE)) YPS else NULL,
		Y,
		nrow(VC),
		if ("ve" %in% colnames(VC)) mean(VC[, "ve"]) else NA_real_
	)
	# the stationary-variance caps bind without rejecting a draw, so they are reported here rather than in tryErrorChecks
	var_cap_hits <- .lame_cap_env$hits %||% 0L
	var_cap_draws <- .lame_cap_env$draws %||% 0L
	if (var_cap_hits > max(1, round(0.05 * total_iters))) {
		cli::cli_inform(c(
			"i" = "A variance cap removed most of the probability from {var_cap_hits} of {var_cap_draws} conditional updates ({round(100 * var_cap_hits / max(var_cap_draws, 1L))}%).",
			"i" = "The limits ({.arg prior$uv_var_cap}, {.arg prior$ab_var_cap}, {.arg prior$sigma_uv_max}) are part of the prior: the draws are from the posterior under them."
		))
	}
	# a poisson residual variance below 0.1 leaves the dyadic correlation to its prior; say so
	if (identical(family, "poisson") && isTRUE(dcor) && !bip && !symmetric &&
			is.matrix(VC) && "ve" %in% colnames(VC) && nrow(VC) > 0L) {
		.ve_mean <- mean(VC[, "ve"], na.rm = TRUE)
		if (is.finite(.ve_mean) && .ve_mean < 0.1) {
			cli::cli_inform(c(
				"i" = "The residual variance of this Poisson fit is about {signif(.ve_mean, 2)}; with so little latent variation the dyadic correlation {.code rho} rests largely on its prior."
			))
		}
	}
	if (.dyn_uv_has_rank && !.lame_uv_ok(U_cube, V_cube)) {
		U_cube[!is.finite(U_cube)] <- 0
		V_cube[!is.finite(V_cube)] <- 0
		tryErrorChecks$UV <- tryErrorChecks$UV + 1L
	}
	if (dynamic_ab) {
		if (exists("a_mat") && any(!is.finite(a_mat))) {
			a_mat[!is.finite(a_mat)] <- 0
			tryErrorChecks$ab <- tryErrorChecks$ab + 1L
		}
		if (exists("b_mat") && any(!is.finite(b_mat))) {
			b_mat[!is.finite(b_mat)] <- 0
			tryErrorChecks$ab <- tryErrorChecks$ab + 1L
		}
	}
	sampler_health <- .lame_sampler_health(tryErrorChecks, uv_rail_count, g_rail_count)
	.lame_report_sampler_health(sampler_health, total_iters)
	# start_vals for future runs
	start_vals <- .lame_snapshot_state()

	# output
	if (.dyn_uv_has_rank) {
		# 3d arrays for dynamic UV
		n_draws_uv <- n_stored_draws
		U_final <- U_SUM / n_draws_uv
		V_final <- V_SUM / n_draws_uv
		UVPS_final <- UVPS / n_draws_uv
		# posterior sd of latent positions from the running sum of squares
		if (exists("U_SUM_SQ")) {
			U_var <- U_SUM_SQ / n_draws_uv - U_final^2
			U_var[U_var < 0] <- 0
			U_SD <- sqrt(U_var)
		} else { U_SD <- NULL }
		if (exists("V_SUM_SQ")) {
			V_var <- V_SUM_SQ / n_draws_uv - V_final^2
			V_var[V_var < 0] <- 0
			V_SD <- sqrt(V_var)
		} else { V_SD <- NULL }
	} else {
		# the sampler's state gives the ranks; the reported positions are the factors of UVPM
		U_final <- U
		V_final <- V
		UVPS_final <- UVPS / n_stored_draws
	}

	# dynamic additive effects output
	if (dynamic_ab && exists("APS_dyn", inherits = FALSE)) {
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
		L_dyn = if (exists("L_SUM", inherits = FALSE) && !is.null(L_SUM)) L_SUM / max(L_N, 1L) else NULL,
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
	# record whether the dynamic_ab rule made the intercept dynamic
	fit$dynamic_intercept_from_ab <- isTRUE(dynamic_intercept_from_ab) && isTRUE(beta_dyn$any)
	# the average of the position term each draw's intercept carries
	if (!is.null(UV_MEAN)) {
		dimnames(UV_MEAN) <- list(NULL, dimnames(YPS)[[3L]])
		fit$UV_MEAN <- UV_MEAN
	}
	# long-run means of the ar1 coefficient paths: draws and posterior means
	if (!is.null(MU_BETA)) {
		fit$MU_BETA <- MU_BETA
		fit$mu_beta <- if (nrow(MU_BETA) > 0L) colMeans(MU_BETA) else stats::setNames(
			rep(NA_real_, ncol(MU_BETA)),
			colnames(MU_BETA)
		)
	}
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
		fit$log_lik_index <- obs_idx
		fit$log_lik_chunks <- LOG_LIK_META
	}
	# per-period posterior sd of the dynamic additive effects from the streaming second moment;
	# symmetric fits carry only a_dynamic_sd
	if (dynamic_ab && exists("a_dyn_m2", inherits = FALSE) && ab_dyn_n > 1L) {
		.ab_denom <- ab_dyn_n - 1L
		if (!is.null(fit$a_dynamic)) {
			.a_sd <- sqrt(a_dyn_m2 / .ab_denom)
			if (identical(dim(.a_sd), dim(fit$a_dynamic)))
				dimnames(.a_sd) <- dimnames(fit$a_dynamic)
			fit$a_dynamic_sd <- .a_sd
		}
		if (!is.null(fit$b_dynamic)) {
			.b_sd <- sqrt(b_dyn_m2 / .ab_denom)
			if (identical(dim(.b_sd), dim(fit$b_dynamic)))
				dimnames(.b_sd) <- dimnames(fit$b_dynamic)
			fit$b_dynamic_sd <- .b_sd
		}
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
	if (dynamic_ab && exists("A_LEV_SUM", inherits = FALSE)) {
		fit$a_level <- as.numeric(A_LEV_SUM / n_stored_draws)
		fit$b_level <- as.numeric(B_LEV_SUM / n_stored_draws)
		nm_a <- if (is.matrix(fit$a_dynamic)) rownames(fit$a_dynamic) else names(fit$APM)
		nm_b <- if (is.matrix(fit$b_dynamic)) rownames(fit$b_dynamic) else names(fit$BPM)
		if (!is.null(nm_a) && length(nm_a) == length(fit$a_level)) names(fit$a_level) <- nm_a
		if (!is.null(nm_b) && length(nm_b) == length(fit$b_level)) names(fit$b_level) <- nm_b
	}
	if (dynamic_uv && !is.null(SIGMA_UV)) fit$sigma_uv <- SIGMA_UV
	# posterior sd of the dynamic latent positions (same dims as fit$U)
	if (.dyn_uv_has_rank && exists("U_SD") && !is.null(U_SD)) {
		dimnames(U_SD) <- dimnames(fit$U)
		fit$U_sd <- U_SD
	}
	# same for the receiver positions, so latent_positions() reports an sd for the V rows too
	if (.dyn_uv_has_rank && exists("V_SD") && !is.null(V_SD) &&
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
			.snap_summary_from_prob <- function(prob, count_mat) {
				n_mat <- count_mat
				dimnames(n_mat) <- dimnames(prob)
				n_mat[!is.finite(prob)] <- 0
				var_mat <- matrix(NA_real_, nrow(prob), ncol(prob), dimnames = dimnames(prob))
				ok <- is.finite(prob) & n_mat > 1L
				var_mat[ok] <- prob[ok] * (1 - prob[ok]) * n_mat[ok] / (n_mat[ok] - 1L)
				list(n = n_mat, mean = prob, variance = var_mat)
			}
			if (SNAP_DRAWS_MODE %in% c("summary", "draws")) {
				fit$snap_draws_summary <- .snap_summary_from_prob(fit$snap_prob, DELTA_COUNT)
				if (!symmetric && !is.null(fit$snap_prob_v)) {
					fit$snap_draws_summary_v <- .snap_summary_from_prob(fit$snap_prob_v, DELTA_COUNT_V)
				}
			}
			if (!is.null(SNAP_DRAWS)) {
				dimnames(SNAP_DRAWS) <- list(
					draw = paste0("draw", seq_len(dim(SNAP_DRAWS)[1L])),
					actor = rownames(fit$snap_prob),
					time = colnames(fit$snap_prob)
				)
				fit$snap_draws <- SNAP_DRAWS
				if (!symmetric && !is.null(SNAP_DRAWS_V) && !is.null(fit$snap_prob_v)) {
					dimnames(SNAP_DRAWS_V) <- list(
						draw = paste0("draw", seq_len(dim(SNAP_DRAWS_V)[1L])),
						actor = rownames(fit$snap_prob_v),
						time = colnames(fit$snap_prob_v)
					)
					fit$snap_draws_v <- SNAP_DRAWS_V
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
	# explicit ordinal cutpoint posterior on alpha, alpha_1 = 0 not stored; `ordinal_levels` maps
	# categories 1..K back to the observed levels
	fit$ordinal_cutpoints <- ordinal_cutpoints
	if (use_explicit_cutpoints) fit$ordinal_cutpoint_update <-
		if (!symmetric && dcor) "conditional_gibbs" else "marginal_cowles"
	if (use_explicit_cutpoints) {
		fit$ordinal_levels <- ord_lvls
		if (!is.null(ALPHA)) {
			fit$ALPHA <- ALPHA
			fit$alpha_post_mean <- c(0, colMeans(ALPHA, na.rm = TRUE))
		} else {
			# for K = 2 the posterior is a point mass at alpha_1 = 0
			fit$alpha_post_mean <- 0
		}
	}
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
				exists("THETA_ACTOR", inherits = FALSE)) {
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
		}, error = function(e) NULL)
		.pa_periods <- tryCatch(names(fit$YPM), error = function(e) NULL)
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
	if (!dynamic_ab && exists("APS2", inherits = FALSE) && length(APS2) == length(fit$APM)) {
		fit$APM_sd <- stats::setNames(sqrt(pmax(APS2 / nrow(fit$VC) - fit$APM^2, 0)), names(fit$APM))
		if (!is.null(fit$BPM) && length(BPS2) == length(fit$BPM)) {
			fit$BPM_sd <- stats::setNames(sqrt(pmax(BPS2 / nrow(fit$VC) - fit$BPM^2, 0)), names(fit$BPM))
		}
	}
	fit$call <- mc
	fit$refit_options <- .lame_refit_options
	fit$refit_data <- .lame_refit_data
	if (!is.null(dropped_actors)) fit$dropped_actors <- dropped_actors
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
			kind = "dynamic", description = "Dynamic coefficients use the fitted initialization and transition priors; static coefficients keep the panel design prior of a fit without paths, its marginal with precision from sum_t(X_t'X_t) / (T * g[1]), independent of residual s2; the long-run mean of an AR(1) path and the first-period level of an rw2 or matern32 path take the marginal of that prior on their column."
		)
	} else if (bip) {
		list(
			kind = "independent_scaled", description = "Regression coefficients have independent N(0, g_j * s2) priors."
		)
	} else {
		list(
			kind = "panel_design", description = "Regression coefficients have zero-mean Gaussian prior precision sum_t(X_t'X_t) / (T * g[1]), independent of residual s2."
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
	if (isTRUE(.chain_ctx$record)) fit$chain_summary <- .lame_chain_acc_finish(.chain_acc)
	# a block run on the lean schedule is flagged for the chains' policy
	if (isTRUE(.chain_ctx$block) && isTRUE(core_out$lean)) fit$lean_block <- TRUE
	# a run stopped before its first stored draw returns empty draw arrays
	if (no_draws_stored) fit <- .lame_empty_draws(fit)
	# a refused fit carries the class too, so lame_resume() and the methods accept it
	class(fit) <- c("lame", "ame")
	# the chain policy: extend a chain that is still moving, or refuse it
	.chain_out <- .lame_chain_policy(fit, .chain_ctx, environment())
	# plot = TRUE: the fit is plotted when the run ends (as the pooled fit of several chains)
	core_plot <- isTRUE(plot) && !isTRUE(.chain_ctx$block)
	if (isTRUE(.chain_out$done)) {
		if (core_plot) try(plot(.chain_out$fit), silent = TRUE)
		return(.chain_out$fit)
	}
	fit$auto_extend <- .chain_out$record
	.lame_separation_check(fit)
	if (core_plot) try(plot(fit), silent = TRUE)
	return(fit)

}
