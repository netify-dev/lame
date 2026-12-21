# time_index holds one period number per period
.lame_time_index_length <- function(time_index, N) {
	if (!is.null(time_index) && length(time_index) != N) {
		.lame_abort(c(
			"{.arg time_index} must have one entry per period.",
			"i" = "{.arg Y} has {N} period{?s}, but {.arg time_index} has {length(time_index)}."
		), class = "lame_bad_argument")
	}
	invisible(time_index)
}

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
	# built here, so that only the writing of the file is the guarded step
	force(ckpt)
	ok <- .lame_try_write(.lame_write_whole(path, function(tmp) saveRDS(ckpt, tmp)))
	if (!ok && !warned) {
		cli::cli_warn(c(
			"The checkpoint could not be written to {.path {path}}; the run continues without it.",
			"i" = "Check that the directory exists and is writable; {.fn lame_resume} needs the file."
		))
	}
	warned || !ok
}

# a file written whole: `write(tmp)` writes a temporary file beside `path`, which is then renamed over
# `path`, so that `path` holds the previous or the new complete file whenever the run is cut off. The
# file that is there keeps what it is: a symbolic link is followed and stays a link, the new file takes
# the permissions of the old one, and a file that may not be written to is left alone. FALSE when the
# file was not replaced. On Windows a rename does not replace a file, so the previous one is kept as
# `<path>.previous` until the new one is in place
.lame_write_whole <- function(path, write) {
	real <- .lame_link_target(path.expand(path))
	if (dir.exists(real) || (file.exists(real) && file.access(real, 2L) != 0L)) return(FALSE)
	tmp <- tempfile(pattern = .lame_write_stem(real), tmpdir = dirname(real))
	on.exit(unlink(tmp), add = TRUE)
	write(tmp)
	if (file.exists(real)) Sys.chmod(tmp, file.mode(real), use_umask = FALSE)
	if (.Platform$OS.type != "windows" || !file.exists(real)) return(file.rename(tmp, real))
	backup <- paste0(real, ".previous")
	if (file.exists(backup)) unlink(backup)
	if (!file.rename(real, backup)) return(FALSE)
	if (!file.rename(tmp, real)) {
		file.rename(backup, real)
		return(FALSE)
	}
	unlink(backup)
	TRUE
}

# the file a path stands for: a symbolic link is followed to the file it names
.lame_link_target <- function(path) {
	for (i in seq_len(40L)) {
		to <- Sys.readlink(path)
		if (is.na(to) || !nzchar(to)) break
		path <- if (grepl("^([/\\\\]|[A-Za-z]:)", to)) to else file.path(dirname(path), to)
	}
	path
}

# the start of the names of the temporary files written beside the file `real` (.lame_write_whole);
# a file name too long to carry it takes the bare start
.lame_write_stem <- function(real) {
	if (nchar(basename(real), type = "bytes") > 200L) ".lame-write-" else paste0(".lame-write-", basename(real), "-")
}

# TRUE when the expression `write`, which writes a file, runs without an error and does not give
# FALSE; R's warnings about the file are muffled (the caller warns once), and a condition that ends
# the call ends it
.lame_try_write <- function(write) {
	v <- tryCatch(
		withCallingHandlers(write, warning = function(w) invokeRestart("muffleWarning")),
		error = .lame_halt_through(function(e) e)
	)
	!inherits(v, "error") && !isFALSE(v)
}

# the periodic save of the fit so far to `path` (out_file); a save that fails warns once per run
# (`warned`: it warned already) and the run goes on. The new value of `warned`
# close the connections of `conns` that are still the ones opened. R hands the number of a closed
# connection to the next one opened, and close() of the old object would close that one: a connection
# is the same when its identifier is
.lame_close_open <- function(conns) {
	for (cc in conns) {
		live <- tryCatch(getConnection(as.integer(cc)), error = function(e) NULL)
		if (!is.null(live) && identical(attr(live, "conn_id"), attr(cc, "conn_id"))) close(cc)
	}
	invisible(NULL)
}

.lame_save_fit <- function(fit, path, warned) {
	force(fit)
	ok <- .lame_try_write(.lame_write_whole(path, function(tmp) save(fit, file = tmp)))
	if (!ok && !warned) {
		cli::cli_warn(c(
			"The periodic save could not be written to {.path {path}}; the run continues without it.",
			"i" = "Check that the directory exists and is writable."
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
		.lame_abort(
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
	vscale <- .lame_margin_var(a_tmp, b_tmp, 1)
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
# the coefficients a fit withholds (the intercept of a sparse binary panel), by name: the one rule of
# coef(), summary(), confint(), tidy() and trace_plot()
.lame_coef_withheld <- function(fit, coef_names) .lame_ab_coef_hidden_rows(.lame_ab_coef_reason(fit), coef_names)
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
		.lame_abort("Dyadic correlations must be finite and strictly between -1 and 1.")
	}
	if (length(n_time) != 1L || !is.finite(n_time) || n_time < 1 ||
			n_time != as.integer(n_time) || !length(rho) %in% c(1L, n_time)) {
		.lame_abort("Dyadic correlations must have length one or match the number of periods.")
	}
	if (length(rho) == n_time) as.numeric(rho) else rep(as.numeric(rho), n_time)
}
# error variances of a dynamic_rho fit: one per period (a single value is recycled)
.lame_expand_s2 <- function(s2, n_time) {
	if (!is.numeric(s2) || !length(s2) || any(!is.finite(s2)) || any(s2 <= 0)) {
		.lame_abort("Error variances must be finite and positive.")
	}
	if (!length(s2) %in% c(1L, n_time)) {
		.lame_abort("Error variances must have length one or match the number of periods.")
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
#' longitudinal relational data under one of four families (normal, binary,
#' ordinal, poisson). The model supports both unipartite networks (square adjacency
#' matrices) and bipartite networks (rectangular adjacency matrices with
#' distinct row and column node sets) across multiple time points.
#'
#' \strong{The intercept:}
#'
#' \code{lame()} centres the additive effects over the observed actors, so
#' the intercept it reports is the level of this set of actors (the
#' population intercept plus the mean of their effects) and its interval is
#' for that quantity. \code{\link{ame}} leaves the effects uncentred and
#' reports the population intercept, whose interval also carries the
#' uncertainty about the mean effect of the actors: one network gives the
#' same estimate from both and a wider interval from \code{ame()}. On
#' simulated panels of 30 actors the 95\% interval of \code{lame()} held
#' the level of the observed actors in 0.90 to 0.99 of the fits, and that of
#' \code{ame()} held the population intercept in 0.94.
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
#' where \eqn{\epsilon_{i,t}, \eta_{j,t}} are independent \eqn{N(0, \sigma_{ab}^2)}
#' draws. In a model with an intercept, the levels and each period's
#' deviations are centred over the fit's actors (the row actors for
#' \eqn{a}, the column actors for \eqn{b}) and their mean moves into the
#' intercept path: each period's innovations have their mean over the
#' \eqn{n} actors removed, so they sum to zero, one actor's innovation has
#' variance \eqn{\sigma_{ab}^2 (1 - 1/n)}, two actors' innovations have
#' covariance \eqn{-\sigma_{ab}^2 / n}, and a deviation's stationary variance
#' is \eqn{\sigma_{ab}^2 (1 - 1/n) / (1 - \rho_{ab}^2)}. The sampler and
#' \code{predict(h = )} both use this centred law; without an intercept the
#' deviations are not centred and the innovations are the independent draws
#' above. The variance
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
#' says so with a call that continues every chain as printed:
#' \code{lame_resume(fit, nscan_more = K, max_seconds = Inf)}, \code{K} the
#' sweeps the stopped chains had left, or \code{lame_resume(fit, nscan_more = K)},
#' \code{K} one more block, when the chains were not compared. \code{prior = list(chain_extensions = 0)} decides on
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
#' centred: the fitted value of such a tie is computed at the covariate's
#' average over the observed ties of its period. In a symmetric panel a
#' dyad has one covariate value: a hole in one
#' triangle of a dyadic covariate is filled from the other triangle (a message
#' gives the number of values), so the slice stays symmetric and the dyad stays
#' observed, and a dyad missing in both triangles is unobserved. A missing node
#' covariate removes the actor's row and column in that period. A covariate
#' that is missing in every period stops the fit. \code{\link{ame}} and the ALS
#' routes apply the same rule and give the same messages. Where the network is
#' missing and the covariate is not, the covariate's value is what the sampler
#' imputes and predicts the tie from: a code for a missing value there (say
#' -99) is to be given as \code{NA}. Far from the covariate's other values it
#' holds the coefficient's chain in place, and the fit says so (a warning of
#' class \code{lame_unobserved_leverage}).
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
#' fitted, and period indicators that span the intercept take its place: it is left out, with a
#' message. A covariate constant over the observed cells is dropped instead (see
#' \code{intercept}). A column is aliased when it is a combination of the columns before it
#' to a relative 1.5e-7, the collinearity below which the cross products
#' the coefficient updates work with keep fewer than two digits; a design that is only
#' nearly collinear is fitted. \code{method = "als"} refuses with the same
#' condition (fields \code{aliased}, \code{rank} and \code{n_col}) for every
#' estimator and family, from a relative 1e-5: its iteration comes to rest only
#' while those cross products keep about six digits.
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
#' data-induced cutpoints. Explicit cutpoints anchored at zero carry an intercept by default.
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
#' \code{[n_row, n_col, T]}, where T is the number of time periods. The periods
#' are taken in the order of the list (or of the third dimension), whatever
#' their names: give them in time order. Named lists
#' may have changing actor composition; actors are aligned by row and column
#' names. A longitudinal \pkg{netify} object is also accepted and converted with
#' \code{netify::to_lame(lame = TRUE)}. When \code{family} or \code{mode} is
#' omitted, the value inferred by \pkg{netify} is used. See family below for
#' data types; logical matrices are read as 1 (\code{TRUE}) and 0, and fitted as binary when \code{family} is not given (a message says so; class \code{lame_logical_binary}). An actor with no observed cell in any period (unipartite: none
#' as sender and none as receiver; bipartite: a row or a column with none),
#' counting a cell left unobserved by a missing covariate as unobserved,
#' carries no information and is left out of the fit before anything is
#' sampled: a message names it and \code{fit$dropped_actors} lists it.
#' An actor observed on one side only in every period (unipartite: only as
#' sender or only as receiver) stays in the fit; the effect and position of its
#' other side are drawn from their distribution given the rest of the model, and
#' a message names it. An actor absent in some periods, and a period with no
#' observed cell, need nothing further: their cells are drawn with the other
#' missing cells. Matrices without row and column names are taken to hold the
#' same actors in the same order in every period; the actors are then named
#' \code{a01}, \code{a02}, ... (two-mode: \code{row01}, ... and \code{col01},
#' ...), zero-padded so that every output keeps the order of the input, as on
#' every route; \code{fit$dropped_actors} uses those names.
#' @param Xdyad a T length list of n x n x pd arrays of covariates. A one-mode network has no cell on its diagonal: what a dyadic covariate holds there is not read. A lagged-tie covariate absorbs latent structure the model does not capture (moving positions fitted as static or not at all, or a multiplicative term too weak to be recovered on a sparse network), which biases the same-direction lag coefficient upward on both routes, more on the fast route. The covariates of \code{Xdyad}, \code{Xrow} and \code{Xcol} are matched across periods by name (a covariate with no name, or an empty or missing one, takes the name of its place, as in \code{\link{ame}}), and a list named by period is matched to the periods of \code{Y} by name, as \code{\link{list_to_array}} describes.
#' @param Xrow a T length list of n x pr matrices of nodal row covariates, or an n x pr x T array. A data frame is read as its numeric matrix, and one text column of distinct actor names (the id column of a node table read from a file) is taken as its row names, and so is a first column of whole numbers that holds the actor names of the network (country codes, say; a note says so), here and in \code{Xcol}. In a symmetric model (\code{symmetric = TRUE}) each node covariate enters a dyad through both of its actors.
#' @param Xcol a T length list of n x pc matrices of nodal column covariates, or an n x pc x T array. In a symmetric model a node covariate may be given in \code{Xrow}, in \code{Xcol} or in both, and each distinct covariate enters once, as \code{<name>_node}.
#' @param rvar logical: fit row random effects (asymmetric case)?
#'   With \code{method = "als"} and a normal, binary or Poisson dynamic fit by
#'   the empirical-Bayes estimator, \code{rvar}, \code{cvar}, \code{nvar} and
#'   \code{dcor} are honoured (a disabled margin is a point mass at zero, as in
#'   the sampler; see \code{dcor} for the correlation). The fast fit with no
#'   dynamic argument always fits the additive effects: a call that switches one
#'   off there is refused.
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
#' @param R_row integer: for bipartite networks, dimension of row node multiplicative effects (defaults to R). When given, \code{R_row} and \code{R_col} decide the ranks and \code{R} fills only the one not given. A unipartite fit takes \code{R} and refuses \code{R_row} and \code{R_col}.
#' @param R_col integer: for bipartite networks, dimension of column node multiplicative effects (defaults to R, or to \code{R_row} when only that one is given, and likewise for \code{R_row}). The product \code{U G t(V)} has rank \code{min(R_row, R_col)}; a fit with no moving part with \code{method = "als"} estimates it at that rank and says so in a message of class \code{"lame_als_rank_pair"}. With only one of the two positive, a sampler fit drops the multiplicative term and says so in a message of class \code{"lame_rank_pair_dropped"}.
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
#' interaction has rank \code{min(R_row, R_col)}, which is the rank fitted and reported,
#' with a message, as on the static fast route) and undirected networks are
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
#'   \code{va + sigma_ab^2 / (1 - rho_ab^2)}, with the deviation part
#'   \code{sigma_ab^2 (1 - 1/n) / (1 - rho_ab^2)} in a model with an
#'   intercept, where the deviations are centred over the \code{n} actors in
#'   each period (see Details), and \code{rho_ab} describes the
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
#' a \code{"snap"} fit, and the two-chain check monitors them; exact draws of
#' the sign of the paths from a period on (rank one) and of their rotations and
#' reflections (rank two or more; see \code{prior$uv_split_move}) keep the
#' orientations of the periods of a directed fit aligned, and bipartite and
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
#' mean square of its covariate). A moving coefficient turns around the zero of
#' its covariate, which is therefore part of the model: measure the covariate
#' from a meaningful zero, such as its mean (\code{lame()} says so, with a
#' message of class \code{lame_covariate_zero}, when the zero lies more than
#' five standard deviations from the covariate's mean). \eqn{\mu_k} has the prior the coefficient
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
#' \code{dynamic_beta} cannot name the intercept of an ordinal fit with data-induced cutpoints, which has none;
#' with explicit cutpoints the intercept moves as any coefficient.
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
#' the details below; not given, a logical \code{Y} is fitted as "binary" and any
#' other \code{Y} as "normal"
#' @param intercept logical: fit model with an intercept? An ordinal fit with data-induced
#' cutpoints has none, as its cutpoints take its place: \code{intercept = TRUE} leaves it out with a
#' warning. An ordinal fit with explicit cutpoints (anchored at zero) has one unless
#' \code{intercept = FALSE} is given.
#' With \code{intercept = TRUE}, a covariate constant over the observed cells of every period (such as
#' the first slice of \code{YX_bin$X}) is the intercept's: it is dropped before fitting, the fit is the fit
#' without it, \code{fit$dropped_covariates} records it and \code{newdata} may still give it. A message
#' (class \code{lame_constant_covariate}) says so unless the covariate is named \code{intercept} and equals one. A set of covariates that spans the constant
#' across the observed panel (indicators of every period, say) takes the place of the intercept: it is left
#' out with a message (class \code{lame_intercept_collinear}); \code{method = "als"}, which always fits an
#' intercept, refuses such a set (class \code{lame_design_rank}) with the column to drop. A covariate constant
#' within a period that changes over periods is fitted. With
#' \code{intercept = FALSE} a constant covariate is the intercept under its own name.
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
#'         fails or has three or fewer actors observed as senders, or as
#'         receivers; given only \code{eta0} or \code{etaab}, it takes that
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
#'         otherwise, where n is the number of actors (of the larger mode in a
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
#'         error of class \code{"lame_prior_unused"}: a bipartite network and a symmetric one (the fixed
#'         priors of their static positions are stated under \code{Suv0} in \code{\link{ame}}), moving positions (AR(1) paths) and \code{R = 0}.}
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
#'   A fit with moving positions records them in \code{fit$uv_split_move} (visits,
#'   and visits that moved the split or the gauge). \code{FALSE} omits these draws.}
#'   \item{rho_ab_mean}{For dynamic_ab=TRUE: Prior mean for additive effects AR(1)
#'         parameter (default: 0.8). Controls temporal smoothness of sender/receiver effects.}
#'   \item{rho_ab_sd}{For dynamic_ab=TRUE: Prior SD for additive effects AR(1)
#'         parameter (default: 0.15). The prior is the normal with this mean and SD
#'         kept to (-0.99, 0.99), or to [0, 0.99) when the gaps between the
#'         periods are not whole numbers.}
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
#'   \item{snap_pi_a, snap_pi_b}{For \code{dynamic_uv_kind = "snap"}: the two
#'   shape parameters of the Beta prior on the reset rate \code{pi_snap}, the
#'   chance that a position is redrawn between two periods one unit of
#'   \code{time_index} apart. Default 1 and 9, a prior mean of 0.1; both must
#'   be positive.}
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
#'         mean of the Gaussian prior on its first period, one number (default: 0;
#'         for the intercept path of a normal or count fit, the level of the
#'         response, the mean of \code{Y} or the log of the count rate per unit of
#'         exposure). An AR(1) path starts from its stationary law around its long-run mean,
#'         whose prior is that of a static coefficient (see \code{dynamic_beta}; flat
#'         for the intercept of a normal or count fit, see \code{g}),
#'         and the level of an RW2 or Matern 3/2 path has that prior too, so a fit
#'         without an RW1 path refuses \code{beta0_mean} and \code{beta0_var} with
#'         an error of class \code{"lame_prior_unused"}.}
#'   \item{beta0_var}{For an RW1 path: variance of the Gaussian prior on its
#'         first period (default: 10; \code{10 * var(Y)} for the normal family, in
#'         the unit of the response), one positive number. This prior is independent
#'         of the sampled evolution parameters. With \code{method = "als"} the first
#'         period of the intercept path of a normal or count fit has a flat prior.}
#' }
#' Common usage: prior = list(Sab0 = diag(c(1, 1)), eta0 = 10) for stronger
#' shrinkage, or prior = list(rho_uv_mean = 0.95) for higher temporal persistence,
#' or prior = list(rho_beta_mean = 0.95, sigma_beta_scale = 0.01) for very smooth
#' time-varying coefficients with tight innovations.
#' An entry the model at hand does not read is an error of class \code{"lame_prior_unused"} that names it
#' and the part of the model it belongs to (\code{rho_uv_mean} of a fit without moving positions,
#' \code{rho_ab_mean} without \code{dynamic_ab}, \code{s20} of a binary or ordinal fit, asking for a
#' move the fit does not make; an entry set to \code{FALSE} switches a move off and is always taken).
#' With \code{method = "als"} a prior entry the fast route does not read is an error of class
#' \code{"lame_prior_unused"}: a static fit reads only \code{s20} (normal and Poisson); a dynamic fit reads
#' \code{Sab0}, \code{eta0}, \code{etaab}, \code{s20} (normal and Poisson) and the entries of the parts that move
#' (\code{rho_ab_*}, \code{sigma_ab_*}; \code{rho_uv_*}, \code{sigma_uv_*}, \code{t_nu}; \code{sigma_beta_*},
#' \code{rho_beta_*} of an AR(1) path and \code{beta0_var} of an RW1 path).
#' @param g optional positive scalar or vector for g-prior on regression coefficients.
#' Default is \code{n^2}, where \code{n} is the number of actors (\code{nA} for a
#' bipartite fit). The prior of the normal family scales with the response, for
#' every unit of \code{Y}. The static coefficients of a unipartite fit have the
#' panel prior with precision \code{sum_t(crossprod(X_t)) / (T g)}, whatever the
#' residual variance (the cross products, like every mean square of a covariate
#' below, are taken over the cells that hold an outcome: what a covariate holds
#' behind a missing tie does not enter the prior; \code{T} counts the periods that
#' hold an observed cell, so a period of missing values adds nothing to a fit, the
#' weight of its prior included), and take \code{g = n^2 * var(Y)} (\code{n^2} where the
#' link fixes the scale); when other coefficients have paths (\code{dynamic_beta},
#' or the intercept path that \code{dynamic_ab} adds), the static ones keep the
#' marginal of that same prior, so the prior of a static slope does not depend
#' on whether another coefficient moves. The coefficients of a bipartite fit
#' have the prior \code{N(0, g s2)}, whose \code{s2} already carries the unit,
#' and take \code{n^2} divided, for a slope, by the mean square of its
#' covariate, with or without paths (a \code{g} given in the call is per unit
#' of the covariate as given). In both modes, and with \code{method = "als"},
#' the unit of a covariate only rescales its coefficient, and its zero only moves
#' the intercept: a covariate with a constant coefficient enters measured from
#' its mean over the cells that hold an outcome in units of its standard
#' deviation there, and the coefficients are reported for the covariates as
#' given. A covariate in dollars, a year or a logged size far from zero gives
#' the fit of the standardised covariate with the slope per unit and the
#' intercept moved, in every family (the ranks of an ordinal response carry the
#' level; a model without a level keeps the zero and takes the root mean square
#' as the unit), the design is tested for collinearity in those units, and the
#' prior of the intercept of a binary fit applies to the level at the average
#' covariates. A covariate with a moving coefficient keeps its zero, which is
#' part of that model. The intercept of a normal or count fit has a flat
#' prior instead, static or moving: a response measured from another zero, or a
#' count exposure (\code{period_exposure}) written in another unit, gives the
#' same fit with the intercept moved, and the slopes keep the marginal prior
#' they had beside the intercept. The g-prior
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
#'   is seeded internally with this value, so the same call gives the same
#'   draws in any session that uses the same random number generators
#'   (\code{RNGkind()}; R's defaults unless changed), and an external
#'   \code{set.seed()} call has \emph{no} effect on the chain -- pass a
#'   different \code{seed} here to vary the draws (e.g. when running multiple
#'   chains). The caller's \code{.Random.seed} is restored on exit, so fitting
#'   never perturbs your RNG stream.
#'   \code{seed = NULL} draws one seed from the session's random numbers (so a
#'   \code{set.seed()} before the call governs it, and the stream moves on by that
#'   one draw); the fit uses it and records it in its call, so \code{update()} and
#'   \code{lame_resume()} rerun the same chain.
#'   Changing \code{nscan} or \code{burn} changes the whole chain, not only
#'   its length, because the sweep permutations are drawn up front; to
#'   lengthen a finished chain use \code{\link{lame_resume}}.
#' @param nscan number of iterations of the Markov chain (beyond burn-in)
#' @param burn burn in for the Markov chain
#' @param odens output density (thinning interval) for the Markov chain: every
#'   \code{odens}-th iteration after the burn-in is stored. Each stored
#'   iteration also draws a posterior predictive replicate (for \code{YPM} and
#'   the goodness-of-fit statistics) from the chain's random numbers, so runs
#'   with one seed and different \code{odens} are different chains of the same
#'   posterior.
#' @param chains integer: the number of independently seeded chains (default 2,
#'   or \code{getOption("lame.chains")}). Chain \eqn{k} runs with seed
#'   \code{seed + 1000 * (k - 1)}. With \code{chains > 1} the chains are checked,
#'   compared and pooled (see the convergence policy); \code{chains = 1} runs one
#'   chain and the drift check only. ALS fits run one chain.
#' @param cores integer or \code{NULL}: workers for the chains. The chains run
#'   forked on Unix, at most one worker per chain; \code{NULL} uses
#'   \code{getOption("lame.cores")} if set and otherwise all cores but one.
#'   A forked chain whose R session ends (killed, say) stops at its next check
#'   of the time, within a second, and exits. Windows runs the chains one after the other. A chain samples on up to 4
#'   threads once its network has 10000 cells (its share of the free cores while
#'   chains run at once, at most \code{OMP_NUM_THREADS} when that is a positive
#'   whole number and no option is set); \code{options(lame.cores = k)} caps chains and threads
#'   together at \code{k}, and while \code{R CMD check} runs (2 cores) or
#'   \code{OMP_THREAD_LIMIT} is a positive whole number the package stays within
#'   that limit. Inside a forked process (\code{parallel::mclapply()}) the chains
#'   run one after the other on one thread.
#' @param plot logical: plot the results when the run ends?
#' @param verbose logical: print progress while running? Default FALSE.
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#'   A dynamic fit with \code{method = "als"} names each stage as it starts
#'   (the start fit, the position-scale search and its polish), prints a line
#'   every 25 passes (the pass count and budget, the stage, the inner fit, the
#'   largest scaled residual, the objective and the elapsed time), and closes
#'   with the passes and inner fits of the whole fit.
#' @param method character: \code{"mcmc"} (default, the Bayesian MCMC fit) or
#'   \code{"als"} (the fast, MCMC-free empirical-Bayes fit, which reports a
#'   standard error for every estimate). With \code{method = "als"} the settings
#'   of the sampler (\code{nscan}, \code{burn}, \code{start_vals}, ...) are named in a
#'   message of class \code{"lame_als_ignored_args"} and not used, and an argument
#'   that asks for a model the fast fit does not fit (\code{g}, \code{rvar = FALSE},
#'   \code{intercept = FALSE}, \code{dynamic_rho = TRUE}, ...) is refused with class
#'   \code{"lame_als_model_argument"}. With no dynamic
#'   arguments, \code{method = "als"} uses the pooled-static
#'   \code{\link{lame_als}} estimator; when that fit keeps fewer multiplicative
#'   dimensions than \code{R} it says so with a message of class
#'   \code{"lame_als_retirement"} (for a binary panel, that a weaker product may
#'   remain, which \code{method = "mcmc"} resolves). Both methods return named actors
#'   sorted by name: alphabetically without regard to case, digits before letters, in one
#'   order on every machine whatever its locale. For normal, binary,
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
#' @param als_stability character (for \code{method = "als"} with a moving term;
#'   asked of a static fast fit or of the sampler it is refused): \code{"none"} (default), \code{"quick"}, or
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
#'   least-squares regression block of a normal fit, \code{"eigen"}, \code{"qr"}, or \code{"auto"}.
#'   \code{NULL} (default) keeps \code{\link{lame_als}}'s default
#'   (\code{"eigen"}). The dynamic ALS route uses its own path solvers and
#'   aborts if a value is given.
#' @param multistart character (only used when \code{method = "als"} with no
#'   dynamic arguments, and \code{R > 0}): \code{"none"} (default),
#'   \code{"cheap"} (4 starts), or \code{"full"} (8 starts). Forwarded to
#'   \code{\link{lame_als}}, which reruns the block-coordinate fit from
#'   several starts and keeps the one with the lowest objective. The dynamic
#'   ALS route has no multi-start and refuses the argument (class
#'   \code{"lame_als_unused_argument"}); use \code{als_stability} there instead.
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
#'   \code{exp(EZ + ve / 2)}. A binary response reports its paths, levels
#'   and intercept at the same first-order posterior mean, the statistic the
#'   sampler reports. On simulated binary panels with moving effects (40 and
#'   80 actors, 3 and 6 periods, density 0.36, 200 panels a design) the 95
#'   percent interval of the intercept covered the level of the panel in
#'   0.955 to 0.975 of the panels at rank 0, and in 0.91 and 0.90 at ranks 1
#'   and 2 with a strong product. In sparse panels (density 0.08, rank 0) it
#'   covered 0.84: the standard error was 0.033 where the estimates spread
#'   0.042 and the sampler's was 0.043, so the sampler's interval is the one
#'   to report for the level of a sparse binary panel.
#'
#'   A dynamic fit with a factor column that carries no product, or whose
#'   position-scale search ends at the smallest scale searched (the positions
#'   carry nothing the panel resolves), fits rank \code{R - 1} in its place, one
#'   rank at a time, as the static route does: a fit that keeps fewer factors
#'   than asked for is the direct fit of the rank it keeps (a message of class
#'   \code{"lame_als_retirement"}; \code{fit$R_requested} and
#'   \code{fit$eb$retirement}). One whose objective keeps falling to the
#'   largest scale searched (the positions reproduce the panel) is returned at
#'   that scale with a warning of class \code{"lame_als_unsettled"} that counts
#'   the cells fitted with probability 1. A dynamic fit that did not meet its
#'   convergence criterion is returned with the same warning (see
#'   \code{als_max_iter}).
#' @param bootstrap integer (for \code{method = "als"}; a bootstrap, its settings or
#'   \code{multistart} asked of the sampler is an error of class \code{"lame_unused_argument"}): number of
#'   bootstrap replicates. \code{0} (default) skips the bootstrap: every fit
#'   already carries analytic standard errors. \code{N >= 40} runs \code{N}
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
#'   (\code{ceiling(T / bootstrap_block_length)}); on a shorter panel it is
#'   refused before anything is fitted. The block scheme gives no
#'   replicate standard error for the parameters that resampling time slices
#'   cannot vary (see \code{\link{ame_als_bootstrap}}); they keep their
#'   analytic errors.
#' @param bootstrap_block_length integer: block length for the block bootstrap.
#' @param bootstrap_seed optional integer seed for the bootstrap; \code{NULL}
#'   (the default) uses \code{seed}, so the same call gives the same bootstrap.
#'   The seed used is kept in \code{fit$meta$bootstrap_seed}.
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
#'   Every slot holds finite numbers (\code{Z} may hold \code{NA} for cells
#'   started as in a cold start); other values are refused.
#'   The \code{rho_uv}, \code{sigma_uv}, \code{rho_ab} and \code{sigma_ab}
#'   values that \code{\link{als_start_vals}} emits only seed the chain: for the
#'   empirical-Bayes fit of normal, binary and Poisson panels they are the values of its
#'   search under the \code{lame()} hyperprior (\code{fit$eb$uv_dynamics},
#'   \code{fit$eb$ab_dynamics}), estimates where their \code{estimated} flag is
#'   \code{TRUE} and working values otherwise.
#' @param periodic_save logical: save the results so far to \code{out_file} during the run, at the fractions \code{save_interval} of the stored draws.
#' @param out_file path of the file for the periodic save (with \code{periodic_save = TRUE}), an R data file read with \code{load()}; for example \code{out_file = "~/Desktop/ameFit.rda"}. It holds one object, \code{fit}: the fit so far (class \code{ame}: the draws, posterior means and \code{GOF} stored at the save) with \code{start_vals}, the state of the chain at the save, from which a later call continues (\code{start_vals = fit$start_vals}). With several chains (the default) each chain writes its own file, named with \code{_chain1}, \code{_chain2}, ... before the extension. A directory that does not exist is created. Refused before sampling (class \code{lame_bad_argument}): a path that names a directory, a file whose directory cannot be created or written to, and a file that is there and may not be written to. Each save is written whole (to a temporary file beside the file, then renamed over it); a file that is there keeps its permissions, and a symbolic link is followed to the file it names. A save that fails later in the run warns once and the run goes on.
#' @param save_interval quantile interval indicating when to save during the post-burn-in period, a number in (0, 1].
#' @param log_lik_method one of \code{"observed_exact"} (default),
#'   \code{"observed_approx"}, or \code{"augmented"}. Observed marginal scores
#'   are supported for normal, binary, Poisson-lognormal and explicit-cutpoint
#'   ordinal fits. Poisson scores are integrals over the latent count scale,
#'   computed for all cells of a draw at once: Gauss-Hermite rules at each
#'   cell's mode, and for cells those leave open (noise variances above about
#'   2) trapezoid rules between cuts whose omitted tails concavity bounds;
#'   two rules must agree to 1e-10 or better. Data-induced ordinal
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
#'   per-period sum-to-zero constraint on the actor deviations. A model of the
#'   sampler: \code{method = "als"} refuses it.
#'   Their innovation variance defaults to an inverse-Gamma(2, 1) prior
#'   (scale \code{var(Y)} for the normal family: the unit of the response),
#'   configurable through \code{prior$sigma_actor_shape} and
#'   \code{prior$sigma_actor_scale}. The transformed
#'   persistence \eqn{(1 + \rho)/2} defaults to a Beta(2, 2) prior, with
#'   shapes \code{prior$rho_actor_shape1} and \code{prior$rho_actor_shape2}, restricted to
#'   \eqn{-0.99 < \rho < 0.99}, with a stationary initial state. Priors act on
#'   the centered subspace with one fewer dimension than the actor count.
#'   All four hyperparameters must be finite and positive. The covariate enters
#'   in units of its root mean square over the observed cells (it keeps its zero,
#'   which the slopes by actor turn around), so these priors are the same whatever
#'   unit the covariate is given in, and the slopes are reported per unit of the
#'   covariate as given.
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
#'   \code{method = "als"} moves its paths one step per period: evenly
#'   spaced times are fitted with the persistence per period (a message says
#'   so, class \code{lame_als_time_steps}), and times with unequal gaps are
#'   refused (class \code{lame_als_model_argument}): give each missing step
#'   as an all-\code{NA} network, which the paths run through.
#' @param period_exposure optional non-negative numeric vector of length
#'   \eqn{T} giving period-level exposure offsets; a vector named by period is matched to the
#'   periods of \code{Y} by name (other names are refused), an unnamed one is read by position.
#'   **Wired for Poisson:**
#'   when supplied with any value != 1, the Poisson observation
#'   likelihood becomes
#'   \eqn{Y_{ij,t} \sim \text{Poisson}(e_t \cdot \exp(Z_{ij,t}))},
#'   while the latent \eqn{Z} retains its existing semantic of
#'   "unexposed log-rate". For other families, non-trivial
#'   \code{period_exposure} is an error (rescale \code{Y} or use a
#'   covariate offset). \code{NULL} (default) or all-ones uses the
#'   unscaled likelihood path. Zero exposure is supported when all observed
#'   counts in that period are zero; its observed log-likelihood is zero.
#'   A model of the sampler: \code{method = "als"} refuses an exposure other
#'   than one.
#' @param max_seconds optional positive scalar; if the elapsed time of the
#'   call (on the monotonic clock, unaffected by changes of the system time)
#'   exceeds this many seconds, the chain terminates cleanly and
#'   \code{fit$terminated_early} is set to \code{TRUE}. The draw arrays hold
#'   the draws stored until then; when the time runs out during an extension or
#'   a later round of several chains, they hold the last complete block. The
#'   budget bounds the sampling and the scoring of the stored draws' pointwise
#'   log-likelihood (\code{save_log_lik}), which follows the sampling: the
#'   sampling stops early enough to leave time for it, at a cost per draw
#'   measured as the chain runs. The rest of the fit is assembled afterwards,
#'   which takes a little further time in proportion to the draws stored. Chains run one after another (\code{cores = 1}) each sample for
#'   an equal share of the budget; a chain that stored no draw while another
#'   did is named in a warning of class \code{lame_chain_no_draws}. When the
#'   time runs out before the first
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
#'   count, remaining burn-in and original call to this file. A call with more
#'   than one chain (the default) writes one file per chain, with
#'   \code{_chain1}, \code{_chain2}, ... before the extension. Use
#'   \code{\link{lame_resume}} on a chain's file, or on the returned fit for
#'   every chain, or pass a chain's file back as \code{resume_from = path} to
#'   continue. A directory that does not exist is created. Refused before
#'   sampling (class \code{lame_bad_argument}): a path that names a
#'   directory, a file whose directory cannot be created or written to, and
#'   a file that is there and may not be written to. Each file is written
#'   whole (to a temporary file beside it, then renamed over it), so a run
#'   that is cut off leaves the last complete checkpoint; a run that is
#'   killed while it writes also leaves the temporary file, named
#'   \code{.lame-write-} and the name of the file, which can be deleted. A
#'   file that is there keeps its permissions, and a symbolic link is
#'   followed to the file it names. A write that fails later in the run
#'   warns once and the run goes on.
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
#'   \code{thin_UV} is an option of \code{\link{ame}}: \code{lame()} stores
#'   the positions of every kept draw (\code{odens} thins the chain), in step
#'   with the coefficient draws. Requesting latent draw
#'   storage with a zero multiplicative rank warns and stores nothing.
#'   Default \code{NULL}: both samplers then keep every stored draw of the
#'   additive effects and positions, which \code{simulate()}, \code{gof()} and
#'   \code{gof_temporal()} replicate the network from.
#' @param ordinal_cutpoints character: cutpoint convention for
#'   \code{family = "ordinal"}. \code{"data_induced"} (default) uses the
#'   data-induced cutpoints; \code{"explicit"} samples ordered cutpoints with the first fixed at zero and unit latent residual
#'   variance, the free cutpoints under a flat prior on their ordered values. Independent directed and symmetric models use the Cowles (1996)
#'   marginal Metropolis-Hastings update. Directed models with \code{dcor = TRUE}
#'   use cutpoint Gibbs updates conditional on the correlated latent observations,
#'   each followed by a joint move of the cutpoint with the latent values of the
#'   two categories it bounds. A message reports a category with fewer than five
#'   observations, whose cutpoint the data identify only weakly.
#'   Under data-induced cutpoints a constant covariate has no level to explain,
#'   as the cutpoints take the place of an intercept: it is left out of the fit
#'   with a message that names it (class \code{lame_ordinal_constant_covariate});
#'   a symmetric fit leaves out a constant dyadic covariate the same way and
#'   refuses a constant nodal one (it pairs its row and column covariates by
#'   position), with the same class.
#'   Explicit cutpoints are supported for unipartite models; predictions retain
#'   the original numeric category labels and use each saved cutpoint draw.
#'   Ignored for other families.
#' @param log_lik_path directory to write log-lik chunks to when
#'   \code{save_log_lik = "chunked"}. Default \code{NULL} creates a
#'   session-scoped subdirectory under \code{tempdir()}. A relative path is read
#'   from the working directory of the call and recorded in full (as are
#'   \code{checkpoint_path} and \code{out_file}), so the fit and
#'   \code{lame_resume()} find its files from any directory. With several chains,
#'   chain \code{k} writes to its own directory, \code{<log_lik_path>_chain<k>},
#'   and \code{read_log_lik(fit)} returns the chains stacked in the order of the
#'   pooled draws.
#'   \code{lame_resume()} writes the block it adds to
#'   \code{<log_lik_path>_resume<k>}, so the chunks of the fit it continues stay
#'   readable, and \code{update()} of a fit whose chunks are still in the
#'   directory of its call writes to \code{<log_lik_path>_update<k>} for the
#'   same reason. Any other later fit given the same directory writes over the chunks;
#'   when it writes other values, \code{read_log_lik()} of the earlier fit
#'   is refused (class \code{lame_log_lik_overwritten}), so give each fit
#'   its own directory.
#' @param log_lik_chunk_size column-width of each on-disk chunk when
#'   \code{save_log_lik = "chunked"}. Larger chunks mean fewer files (and
#'   one \code{readBin} per chunk on read) but more memory during MCMC.
#'   Default \code{10000L}.
#' @param model.name optional string for model selection output
#' @return \item{auto_extend}{the record of the convergence policy: \code{max_extensions},
#' \code{extensions} (made), \code{discarded_sweeps}, \code{triggers} (a list with
#' the flagged quantities of each extension), \code{settled} (\code{FALSE} when
#' the chain was still moving after the last extension) and the thresholds used.}
#' @return \item{record}{the fit record, one list every reader of the fit goes by:
#'   \code{model} (the model as fitted: family, mode, rank, effects, dynamic
#'   switches, prior, coefficient names), \code{data} (a print of the data as
#'   fitted), \code{chains} (one row per chain: its \code{seed}; \code{burn},
#'   \code{nscan} and \code{odens} as the call gave them; \code{draws}, the
#'   draws the chain holds, which after an automatic extension are those of the
#'   last, longer block (\code{fit$auto_extend}); the seed a continuation starts
#'   from and whether the chain was stopped early) and \code{files} (the full
#'   paths the fit wrote to). \code{fit$n_chains}, \code{fit$chains},
#'   \code{fit$chain_seeds}, \code{fit$chain_indicator} and
#'   \code{fit$terminated_early} are read from it.
#'   \code{\link{combine_ame_chains}}, \code{\link{lame_resume}} and
#'   \code{update()} compare and continue fits by this record.}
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
#' mean of additive column effects b}. With \code{dynamic_ab = TRUE} they are the
#' time averages of the paths in \code{a_dynamic} and \code{b_dynamic}: over every
#' period on the sampler, whose paths are drawn in every period, and on the fast
#' route (\code{method = "als"}) over the periods in which the actor has an
#' observed cell (\code{fit$actor_presence}), whether a period it is not in leaves
#' it out or carries it as a row and column of \code{NA}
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
#'   has one) when the positions are static, stored as an R x R diagonal matrix
#'   by the sampler and as the vector of that diagonal by the fast route; when they are
#'   dynamic, a vector, one diagonal for every period that carries the scale and sign of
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
#' zero variance; see \code{\link{gof_stats}}. Each element is a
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
	sampler = c("gibbs", "tempered"),
	...
) {
	# an argument lame() does not take is refused by name, before anything is read
	.lame_refuse_dots(as.list(match.call(expand.dots = FALSE)$...), "lame")
	.lame_full_paths(c("log_lik_path", "checkpoint_path", "out_file"))
	# the arguments as given, for update() and lame_resume() (.lame_given_args)
	.lame_call_values <- .lame_given_args(environment())
	# a fingerprint of the data arguments, so that update() and lame_resume() can tell whether the
	# names in the saved call still hold the data this fit is built on
	# the data arguments are forced once, here, so that an argument that fails to evaluate stops
	# with its own error and is never forced a second time
	if (!missing(Y)) force(Y)
	force(Xdyad); force(Xrow); force(Xcol)
	# one check per argument the caller gave (R/check_args.R)
	.chk_fit_args()
	# a panel: one data frame is neither a list of networks nor an array of them
	if (!missing(Y) && is.data.frame(Y)) {
		.chk_fail("Y", "a panel: a list of networks (one per period), an actors by actors by periods array or a {.cls netify} object", Y,
			environment(), extra = c("i" = "One network is fitted with {.fn ame}."))
	}
	.core_save_targets_check(method, periodic_save, out_file, checkpoint_path, chains)
	.lame_input_print <- .lame_input_fingerprint(if (!missing(Y)) Y, Xdyad, Xrow, Xcol)
	# the network as the fits read it (.core_entry_network)
	.family_logical <- FALSE
	if (!missing(Y)) {
		.entry <- .core_entry_network(
			Y,
			Xdyad,
			Xrow,
			Xcol,
			family,
			missing(family),
			mode,
			panel = TRUE,
			xdyad_name = .ae_dyad_expr_name(substitute(Xdyad)),
			start_vals = start_vals
		)
		Y <- .entry$Y; Xdyad <- .entry$Xdyad; Xrow <- .entry$Xrow; Xcol <- .entry$Xcol
		if (.entry$logical) { family <- "binary"; .family_logical <- TRUE }
		rm(.entry)
	}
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
		.lame_abort(c(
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
				error = .lame_halt_through(function(e) NULL)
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
	sampler <- .chk_choice(sampler)
	if (identical(sampler, "tempered")) {
		if (missing(burn)) burn <- 15000L
		if (missing(nscan)) nscan <- 200000L
	} else if (is.list(prior) && !is.null(prior[["uv_prior"]])) {
		.lame_abort("{.code prior$uv_prior} is supported only with {.code sampler = \"tempered\"}.")
	}
	# a netify input: the chain extension reruns lame() on the data and options read off it
	.netify_converted <- .core_netify_input(
		environment(),
		Y,
		Xdyad,
		Xrow,
		Xcol,
		mode,
		family,
		missing(mode),
		missing(family),
		symmetric,
		missing(symmetric),
		longitudinal = TRUE,
		caller = "lame",
		method = method
	)
	if (!identical(method[1L], "als") && length(family) == 1L && family %in% c("ordinal", "ord") &&
			!.lame_ordinal_explicit(family, ordinal_cutpoints) && is.character(dynamic_beta) && "intercept" %in% dynamic_beta) {
		.lame_ordinal_dynamic_intercept_abort("ordinal")
	}
	if (!identical(method[1L], "als")) {
		intercept <- if (missing(intercept)) .lame_ordinal_default_intercept(intercept, family, ordinal_cutpoints) else
			.lame_ordinal_intercept(intercept, family, ordinal_cutpoints)
	}
	# capture the call so summary.lame can echo it
	mc <- .lame_call_head(match.call(), "lame")
	# the call records the family a logical network was fitted with, so update() does not ask again
	if (.family_logical) mc$family <- "binary"
	# the chain policy: a continuation block of an extension, or the user's call
	.chain_ctx <- .lame_chain_enter(environment(), mc, parent.frame())
	# the call as evaluated (the ALS start re-evaluates it); a chain's block shows the user's call
	.mc_eval <- mc
	if (isTRUE(.chain_ctx$block)) mc <- .chain_ctx$mc
	# a chain's block keeps the fingerprint of the data the user gave (.lame_with_input_print)
	if (isTRUE(.chain_ctx$block)) .lame_input_print <- .ame_core_env$input_print %||% .lame_input_print
	# one copy of the arguments per fit, on the pooled fit, none per chain
	if (isTRUE(.chain_ctx$block)) .lame_call_values <- NULL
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
	.lame_prior_carried <- .core_prior_carried(prior)
	if (.lame_prior_carried) attr(prior, "lame_prior_carried") <- NULL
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
	step_out <- .lame_check_dynamic_args(
		mode, family, .lame_refit_options, dynamic_beta_kind, dynamic_uv_kind, dynamic_uv, dynamic_rho,
		dynamic_ab, intercept, dynamic_beta, Y, method, Xdyad, Xrow, Xcol, symmetric, .lame_refit_data
	)
	mode <- step_out$mode; bip <- step_out$bip; family <- step_out$family
	.lame_refit_options <- step_out$.lame_refit_options; dynamic_beta_kind <- step_out$dynamic_beta_kind
	dynamic_beta_kind_requested <- step_out$dynamic_beta_kind_requested
	dynamic_uv_kind <- step_out$dynamic_uv_kind
	dynamic_uv_kind_requested <- step_out$dynamic_uv_kind_requested
	dynamic_beta_user <- step_out$dynamic_beta_user; dynamic_beta <- step_out$dynamic_beta
	dynamic_intercept_from_ab <- step_out$dynamic_intercept_from_ab
	dynamic_beta_kind_intercept <- step_out$dynamic_beta_kind_intercept
	dynamic_beta_requested_global <- step_out$dynamic_beta_requested_global; Y <- step_out$Y
	dropped_actors <- step_out$dropped_actors; constant_covariates <- step_out$constant_covariates
	Xdyad <- step_out$Xdyad; Xrow <- step_out$Xrow; Xcol <- step_out$Xcol
	.lame_refit_data <- step_out$.lame_refit_data
	rm(step_out)
	# choose the sampler or the fast route
	method <- .chk_choice(method)
	# the sampler does not do the work of the fast route (a bootstrap, several starts, stability refits)
	if (!identical(method, "als")) {
		.core_mcmc_refuse_fast_requests(bootstrap, bootstrap_type, bootstrap_block_length, bootstrap_seed, multistart, als_stability)
	}
	if (identical(sampler, "tempered")) {
		# keep the draws simulate() and gof() replicate from, as the default sampler does
		if (is.null(posterior_opts)) posterior_opts <- list(save_ab = TRUE, save_UV_draws = TRUE)
		return(.lame_tempered_fit(environment()))
	}
	step_out <- .lame_check_als_args(
		als_stability, als_max_iter, als_tol, als_lowrank_method, als_linear_solver
	)
	als_stability <- step_out$als_stability; als_max_iter <- step_out$als_max_iter
	als_lowrank_method <- step_out$als_lowrank_method; als_linear_solver <- step_out$als_linear_solver
	rm(step_out)
	if (identical(method, "als")) {
		return(.lame_als_route(
			Y, Xdyad, Xrow, Xcol, mode, family, intercept, dynamic_rho, dynamic_uv, bootstrap_type,
			bootstrap, multistart, dynamic_beta, mc, prior, dynamic_beta_per_actor, period_exposure, g,
			dynamic_uv_kind, bip, symmetric, dynamic_ab, R, R_row, R_col, bootstrap_block_length,
			bootstrap_seed, als_linear_solver, dynamic_beta_kind, als_stability, als_estimator, time_index,
			als_max_iter, als_tol, verbose, seed, als_lowrank_method, rvar, cvar, nvar, dcor,
			dynamic_beta_pool, dynamic_beta_kind_intercept, .lame_input_print, .lame_call_values
		))
	}
	# the warm start of moving positions: the dynamic ALS solution, since a cold start can settle on too
	# little persistence
	step_out <- .lame_als_warm_start(
		intercept, dynamic_beta_user, start_vals, dynamic_uv, dynamic_uv_kind, symmetric, mode, family,
		dynamic_rho, dynamic_beta_per_actor, prior, .mc_eval, rvar, cvar, dropped_actors, Y, Xdyad, Xrow,
		Xcol, verbose, parent.frame()
	)
	als_start_used <- step_out$als_start_used; dyn_beta_req <- step_out$dyn_beta_req
	als_start_can <- step_out$als_start_can; start_vals <- step_out$start_vals
	rm(step_out)
	step_out <- .lame_check_run_options(
		log_lik_method, keep_snap_draws, ordinal_cutpoints, family, bip, symmetric, dcor, dynamic_rho,
		save_log_lik, dynamic_beta_pool, time_index, period_exposure, dynamic_beta_per_actor,
		per_actor_identifiability, keep_per_actor, per_actor_covariate_idx, max_seconds, checkpoint_every
	)
	log_lik_method <- step_out$log_lik_method; keep_snap_draws <- step_out$keep_snap_draws
	ordinal_cutpoints <- step_out$ordinal_cutpoints; dynamic_beta_pool <- step_out$dynamic_beta_pool
	poisson_exposure_active <- step_out$poisson_exposure_active
	per_actor_identifiability <- step_out$per_actor_identifiability; keep_per_actor <- step_out$keep_per_actor
	per_actor_active <- step_out$per_actor_active
	rm(step_out)
	.lame_terminated_early <- FALSE
	step_out <- .lame_check_panel(
		Y, Xdyad, nscan, burn, odens, family, dynamic_uv, dynamic_ab, dynamic_rho, prior,
		.lame_input_prior, bip, R, dcor, symmetric, dynamic_beta
	)
	Y <- step_out$Y; Xdyad <- step_out$Xdyad; dynamic_rho <- step_out$dynamic_rho
	.per_actor_period <- step_out$.per_actor_period; .per_actor_total <- step_out$.per_actor_total
	.ab_prior_supplied <- step_out$.ab_prior_supplied; dcor <- step_out$dcor
	.rho_no_pairs <- step_out$.rho_no_pairs
	rm(step_out)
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
		if (!.lame_prior_carried) .core_prior_unknown_keys(prior, known_prior, "lame")
	}
	step_out <- .lame_check_prior_opts(
		prior, posterior_opts, periodic_save, out_file, nscan, odens
	)
	posterior_opts <- step_out$posterior_opts; posterior_opts_default <- step_out$posterior_opts_default
	rm(step_out)
	# set the seed locally and restore the global RNG stream on exit
	.had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
	.old_seed <- if (.had_seed) get(".Random.seed", envir = globalenv()) else NULL
	on.exit(.core_seed_restore(.had_seed, .old_seed), add = TRUE)
	set.seed(seed)
	step_out <- .lame_actor_names(Y, bip, Xdyad, Xrow, Xcol)
	Y <- step_out$Y; Xdyad <- step_out$Xdyad; Xrow <- step_out$Xrow; Xcol <- step_out$Xcol
	rm(step_out)
	step_out <- .lame_actor_sets(Xdyad, Xrow, Xcol, Y, bip)
	nA <- step_out$nA; nB <- step_out$nB; n <- step_out$n; actorSet <- step_out$actorSet
	actorByYr <- step_out$actorByYr; snap_eligible_u <- step_out$snap_eligible_u
	snap_eligible_v <- step_out$snap_eligible_v
	got <- names(step_out)
	if ("colActorByYr" %in% got) colActorByYr <- step_out$colActorByYr
	if ("rowActorSet" %in% got) rowActorSet <- step_out$rowActorSet
	if ("colActorSet" %in% got) colActorSet <- step_out$colActorSet
	rm(step_out, got)
	step_out <- .lame_panel_layout(
		odens, burn, nscan, save_interval, Y, Xdyad, Xrow, Xcol, time_index, period_exposure, bip,
		symmetric, family, prior, R, mode
	)
	save_points <- step_out$save_points; Y <- step_out$Y; N <- step_out$N; pd_labs <- step_out$pd_labs
	.lame_sym_y <- step_out$.lame_sym_y; prior <- step_out$prior
	period_exposure <- step_out$period_exposure
	rm(step_out)
	step_out <- .lame_panel_arrays(
		bip, rowActorSet, colActorSet, Y, Xdyad, Xrow, Xcol, actorSet, symmetric, nA, nB
	)
	Y <- step_out$Y; Xdyad <- step_out$Xdyad; Xrow <- step_out$Xrow; Xcol <- step_out$Xcol
	rm(step_out)
	step_out <- .lame_units_ranks(
		g, n, bip, dynamic_beta_per_actor, Y, family, symmetric, Xdyad, Xcol, Xrow, rvar, cvar, nvar, R,
		nA, nB, R_row, R_col, dcor, dynamic_uv, dynamic_uv_kind, verbose
	)
	g <- step_out$g; g_default <- step_out$g_default; Y <- step_out$Y; unit_var <- step_out$unit_var
	unit_sd <- step_out$unit_sd; weight_prior_var <- step_out$weight_prior_var
	rail_units <- step_out$rail_units; symmetric <- step_out$symmetric
	g_rail_default <- step_out$g_rail_default; beta0_var_default <- step_out$beta0_var_default
	.lame_row_obs_ab <- step_out$.lame_row_obs_ab; .lame_col_obs_ab <- step_out$.lame_col_obs_ab
	Xdyad <- step_out$Xdyad; Xcol <- step_out$Xcol; rvar <- step_out$rvar; cvar <- step_out$cvar
	R <- step_out$R; R_row <- step_out$R_row; R_col <- step_out$R_col; dcor <- step_out$dcor
	RB <- step_out$RB
	got <- names(step_out)
	if ("RA" %in% got) RA <- step_out$RA
	rm(step_out, got)
	step_out <- .lame_design(
		Xrow, n, Xcol, bip, Xdyad, nA, nB, N, intercept, Y, actorSet, symmetric, dynamic_ab, rvar, cvar,
		.lame_sym_y, family, dcor, RA, dynamic_rho, dynamic_beta_per_actor, dynamic_uv,
		dynamic_beta_requested_global, ordinal_cutpoints, g, dynamic_beta = dynamic_beta,
		dynamic_intercept_from_ab = dynamic_intercept_from_ab, per_actor_covariate_idx = per_actor_covariate_idx
	)
	pr <- step_out$pr; pc <- step_out$pc; intercept <- step_out$intercept; Y <- step_out$Y
	# the sampler works on covariates measured from their mean in units of their standard deviation
	# (R/design_centre.R): `x_unit` holds both, as the reported coefficients are written back from them
	# (a design without an intercept has none to move), `Xlist_given` the design as given
	Xlist_given <- step_out$Xlist_given
	x_unit <- .lame_unit(
		length(step_out$x_center),
		if (isTRUE(intercept)) step_out$x_center else numeric(length(step_out$x_center)),
		step_out$x_scale
	)
	dynamic_ab <- step_out$dynamic_ab; g <- step_out$g; pd <- step_out$pd; X <- step_out$X
	# the prior scale of a bipartite coefficient is per unit of its covariate: one the call gave is written
	# for the covariate as given and is carried to the design the sampler works on
	if (bip && !isTRUE(g_default) && length(g) == length(x_unit$scale)) g <- g * x_unit$scale^2
	xxLong <- step_out$xxLong; p <- step_out$p
	got <- names(step_out)
	if ("Xlist" %in% got) Xlist <- step_out$Xlist
	if (".x_slice_sd" %in% got) .x_slice_sd <- step_out$.x_slice_sd
	if ("dropped_covariates" %in% got) dropped_covariates <- step_out$dropped_covariates
	rm(step_out, got)
	step_out <- .lame_prior_resolve(
		prior, Y, family, bip, nA, nB, N, R, symmetric, dynamic_uv, RA, RB, rail_units, dynamic_uv_kind,
		dynamic_ab, rvar, cvar, dynamic_beta_requested_global, unit_sd, Xlist, n
	)
	prior <- step_out$prior; s2_prior_scale <- step_out$s2_prior_scale
	uv_prior_static <- step_out$uv_prior_static; .dyn_uv_has_rank <- step_out$.dyn_uv_has_rank
	Xlist <- step_out$Xlist
	rm(step_out)
	# the log exposure of each period of a count panel
	loff <- if (identical(family, "poisson") && isTRUE(poisson_exposure_active)) log(as.numeric(period_exposure))
	# the warm start is fitted without the exposures (no fast route fits them): its intercept is a log
	# rate per period, and per unit of exposure it is lower by the log of the mean exposure of a cell
	if (isTRUE(als_start_used) && !is.null(loff) && isTRUE(intercept) && length(start_vals[["beta"]])) {
		cells <- apply(is.finite(Y), 3L, sum)
		start_vals[["beta"]][1L] <- start_vals[["beta"]][1L] - log(sum(cells * exp(loff)) / sum(cells))
	}
	# a start written for the covariates as given is carried to the design the sampler works on; the
	# start_vals of a fit say which unit theirs is written for. Named values are read by name
	start_vals <- .lame_start_by_name(start_vals, dimnames(X)[[3L]], dimnames(Y)[[1L]], dimnames(Y)[[2L]])
	start_vals <- .lame_start_beta_unit(start_vals, x_unit)
	step_out <- .lame_start_state(
		start_vals, nA, nB, p, RA, RB, N, bip, Y, family, Xlist, unit_var, dynamic_ab, dynamic_uv, X,
		rvar, cvar, R, .x_slice_sd, symmetric, unit_sd, dcor, dynamic_rho,
		loff = loff, intercept = isTRUE(intercept)
	)
	start_vals <- step_out$start_vals; start_vals_obj <- step_out$start_vals_obj; Z <- step_out$Z
	beta <- step_out$beta; a <- step_out$a; b <- step_out$b; V <- step_out$V; U <- step_out$U; G <- step_out$G
	s2 <- step_out$s2; rho <- step_out$rho; Sab <- step_out$Sab
	got <- names(step_out)
	if ("sigma2_a" %in% got) sigma2_a <- step_out$sigma2_a
	if ("sigma2_b" %in% got) sigma2_b <- step_out$sigma2_b
	rm(step_out, got)
	step_out <- .lame_cutpoint_state(family, ordinal_cutpoints, bip, Y)
	use_explicit_cutpoints <- step_out$use_explicit_cutpoints; Y_int <- step_out$Y_int
	alpha <- step_out$alpha; tau_prop <- step_out$tau_prop; K_ord <- step_out$K_ord
	got <- names(step_out)
	if ("ord_lvls" %in% got) ord_lvls <- step_out$ord_lvls
	rm(step_out, got)
	step_out <- .lame_dynamic_ab_state(
		dynamic_ab, bip, nA, n, nB, a, b, N, prior, unit_sd, symmetric, rvar, cvar, start_vals_obj,
		intercept, beta, .lame_row_obs_ab, .lame_col_obs_ab
	)
	a <- step_out$a; b <- step_out$b; a_mat <- step_out$a_mat; b_mat <- step_out$b_mat
	rho_ab <- step_out$rho_ab; sigma_ab <- step_out$sigma_ab; beta <- step_out$beta
	got <- names(step_out)
	if ("a_lev" %in% got) a_lev <- step_out$a_lev; if ("b_lev" %in% got) b_lev <- step_out$b_lev
	rm(step_out, got)
	step_out <- .lame_dynamic_uv_state(
		.dyn_uv_has_rank, bip, nA, n, nB, RA, R, RB, U, V, N, symmetric, Z, family, prior,
		start_vals_obj, rail_units, dynamic_uv_kind, seen = !is.na(Y)
	)
	U <- step_out$U; V <- step_out$V; U_cube <- step_out$U_cube; V_cube <- step_out$V_cube
	rho_uv <- step_out$rho_uv; sigma_uv <- step_out$sigma_uv; pi_snap <- step_out$pi_snap
	got <- names(step_out)
	if ("n_u" %in% got) n_u <- step_out$n_u; if ("n_v" %in% got) n_v <- step_out$n_v
	if ("R_u" %in% got) R_u <- step_out$R_u; if ("R_v" %in% got) R_v <- step_out$R_v
	if ("L_dyn" %in% got) L_dyn <- step_out$L_dyn; if ("L_SUM" %in% got) L_SUM <- step_out$L_SUM
	if ("L_N" %in% got) L_N <- step_out$L_N
	rm(step_out, got)
	checkpoint_start <- start_vals[["checkpoint_state"]]
	# start values that carry the state slots besides the checkpoint (a fit's start_vals)
	.start_has_slots <- !isTRUE(attr(start_vals, "lame_continue")) && any(c("beta", "a", "b", "U", "V", "Z") %in% names(start_vals))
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
	step_out <- .lame_per_actor_state(
		per_actor_active, unit_var, prior, per_actor_covariate_idx, pd, intercept, bip, pr, pc, Xlist, Y,
		dynamic_beta_per_actor, nA, n, nB, N, nscan, odens, keep_per_actor
	)
	prior <- step_out$prior; keep_per_actor <- step_out$keep_per_actor
	got <- names(step_out)
	if ("per_actor_design_idx" %in% got) per_actor_design_idx <- step_out$per_actor_design_idx
	if ("per_actor_X" %in% got) per_actor_X <- step_out$per_actor_X
	if ("per_actor_offset_sum" %in% got) per_actor_offset_sum <- step_out$per_actor_offset_sum
	if ("n_actors_init" %in% got) n_actors_init <- step_out$n_actors_init
	if ("theta_actor" %in% got) theta_actor <- step_out$theta_actor
	if ("theta_actor_prev" %in% got) theta_actor_prev <- step_out$theta_actor_prev
	if ("rho_actor" %in% got) rho_actor <- step_out$rho_actor
	if ("sigma_actor_sq" %in% got) sigma_actor_sq <- step_out$sigma_actor_sq
	if ("THETA_ACTOR" %in% got) THETA_ACTOR <- step_out$THETA_ACTOR
	if ("theta_actor_mean" %in% got) theta_actor_mean <- step_out$theta_actor_mean
	if ("theta_actor_m2" %in% got) theta_actor_m2 <- step_out$theta_actor_m2
	if ("theta_actor_n_obs" %in% got) theta_actor_n_obs <- step_out$theta_actor_n_obs
	if ("RHO_ACTOR" %in% got) RHO_ACTOR <- step_out$RHO_ACTOR
	if ("SIGMA_ACTOR" %in% got) SIGMA_ACTOR <- step_out$SIGMA_ACTOR
	rm(step_out, got)
	step_out <- .lame_draw_stores(
		bip, Xlist, n_keep, X, pr, symmetric, use_explicit_cutpoints, K_ord, nscan, odens, dynamic_ab,
		dynamic_uv, intercept, R, RA, RB, .dyn_uv_has_rank, rvar, cvar, family, ordinal_cutpoints, N,
		posterior_opts, nA, n, nB, per_actor_active, n_actors_init, posterior_opts_default, n_u, R_u,
		n_v, R_v, dynamic_uv_kind
	)
	VC <- step_out$VC; UV_MEAN <- step_out$UV_MEAN; A_SAMPLES <- step_out$A_SAMPLES
	B_SAMPLES <- step_out$B_SAMPLES; A_LEVEL_SAMPLES <- step_out$A_LEVEL_SAMPLES
	B_LEVEL_SAMPLES <- step_out$B_LEVEL_SAMPLES; ab_draw_index <- step_out$ab_draw_index
	posterior_opts <- step_out$posterior_opts; FC_STATE <- step_out$FC_STATE; U_DRAWS <- step_out$U_DRAWS
	V_DRAWS <- step_out$V_DRAWS; U_SAMPLES <- step_out$U_SAMPLES; V_SAMPLES <- step_out$V_SAMPLES
	G_SAMPLES <- step_out$G_SAMPLES; BETA <- step_out$BETA; ALPHA <- step_out$ALPHA; RHO_AB <- step_out$RHO_AB
	SIGMA_AB <- step_out$SIGMA_AB; RHO_UV <- step_out$RHO_UV; SIGMA_UV <- step_out$SIGMA_UV
	PI_SNAP <- step_out$PI_SNAP
	got <- names(step_out)
	if ("thin_ab" %in% got) thin_ab <- step_out$thin_ab
	rm(step_out, got)
	step_out <- .lame_summary_stores(
		bip, RA, RB, R, keep_snap_draws, dynamic_uv, dynamic_uv_kind, nA, n, N, nB, n_keep, symmetric, U,
		V, rowActorSet, colActorSet, Y, family, VC, Xlist, BETA, intercept, X, pr
	)
	R_eff <- step_out$R_eff; DELTA_SUM <- step_out$DELTA_SUM; DELTA_SUM_V <- step_out$DELTA_SUM_V
	DELTA_COUNT <- step_out$DELTA_COUNT; DELTA_COUNT_V <- step_out$DELTA_COUNT_V
	SNAP_DRAWS <- step_out$SNAP_DRAWS; SNAP_DRAWS_V <- step_out$SNAP_DRAWS_V
	SNAP_DRAWS_MODE <- step_out$SNAP_DRAWS_MODE; YPS <- step_out$YPS; GOF <- step_out$GOF; VC <- step_out$VC
	UVPS <- step_out$UVPS; U <- step_out$U; V <- step_out$V; APS <- step_out$APS; BPS <- step_out$BPS
	APS2 <- step_out$APS2; BPS2 <- step_out$BPS2; BETA <- step_out$BETA
	got <- names(step_out)
	if ("U_SUM" %in% got) U_SUM <- step_out$U_SUM; if ("U_SUM_SQ" %in% got) U_SUM_SQ <- step_out$U_SUM_SQ
	if ("V_SUM" %in% got) V_SUM <- step_out$V_SUM; if ("V_SUM_SQ" %in% got) V_SUM_SQ <- step_out$V_SUM_SQ
	if ("rb" %in% got) rb <- step_out$rb; if ("cb" %in% got) cb <- step_out$cb
	rm(step_out, got)
	step_out <- .lame_dynamic_beta_setup(
		dynamic_beta, BETA, Xrow, Xcol, intercept, symmetric, N, family, dynamic_intercept_from_ab, X,
		rb, pr, cb, n, Xlist, nA, nB, bip, g, g_default, prior, xxLong, dynamic_beta_kind,
		dynamic_beta_kind_intercept, dynamic_beta_pool, beta0_var_default, beta, nscan, odens, pd_labs, Y = Y
	)
	beta_dyn <- step_out$beta_dyn; beta_dyn_fit <- step_out$beta_dyn_fit
	beta_to_store <- step_out$beta_to_store; g <- step_out$g; BETA <- step_out$BETA
	XtX_per_t <- step_out$XtX_per_t; n_dyads_per_t <- step_out$n_dyads_per_t; static_P0 <- step_out$static_P0
	Lambda_full <- step_out$Lambda_full; rho_beta_by_group <- step_out$rho_beta_by_group
	beta_kind_by_group <- step_out$beta_kind_by_group; rw1_group <- step_out$rw1_group
	n_ar1_groups <- step_out$n_ar1_groups; sigma_beta_by_group <- step_out$sigma_beta_by_group
	group_id <- step_out$group_id; rho_by_coef <- step_out$rho_by_coef
	sigma_by_coef <- step_out$sigma_by_coef; beta0_mean <- step_out$beta0_mean
	beta0_cov <- step_out$beta0_cov; beta_dyn_path <- step_out$beta_dyn_path
	beta_static <- step_out$beta_static; beta_ar1 <- step_out$beta_ar1; beta_centred <- step_out$beta_centred
	beta_mu <- step_out$beta_mu; beta_mu_g <- step_out$beta_mu_g; beta_mu_v0 <- step_out$beta_mu_v0
	RHO_BETA <- step_out$RHO_BETA; SIGMA_BETA <- step_out$SIGMA_BETA; MU_BETA <- step_out$MU_BETA
	got <- names(step_out)
	if ("panel_P" %in% got) panel_P <- step_out$panel_P
	if ("pool_rho_mu" %in% got) pool_rho_mu <- step_out$pool_rho_mu
	if ("pool_rho_tau" %in% got) pool_rho_tau <- step_out$pool_rho_tau
	if ("beta0_var" %in% got) beta0_var <- step_out$beta0_var
	if ("mu_store_cols" %in% got) mu_store_cols <- step_out$mu_store_cols
	rm(step_out, got)
	step_out <- .lame_loglik_setup(
		g, g_default, bip, beta_dyn, Xlist, intercept, dynamic_rho, nscan, odens, N, pd_labs,
		save_log_lik, Y, symmetric, n_keep, log_lik_path, log_lik_chunk_size
	)
	g <- step_out$g; RHO <- step_out$RHO; VE <- step_out$VE; obs_idx <- step_out$obs_idx
	LOG_LIK <- step_out$LOG_LIK; LOG_LIK_CONNS <- step_out$LOG_LIK_CONNS
	# a run that stops before its end (an interrupt, an error) leaves no chunk file open
	if (!is.null(LOG_LIK_CONNS)) on.exit(.lame_close_open(LOG_LIK_CONNS), add = TRUE)
	LOG_LIK_META <- step_out$LOG_LIK_META
	got <- names(step_out)
	if ("n_obs_total" %in% got) n_obs_total <- step_out$n_obs_total
	if ("n_stored" %in% got) n_stored <- step_out$n_stored
	if ("n_chunks" %in% got) n_chunks <- step_out$n_chunks
	if ("chunk_starts" %in% got) chunk_starts <- step_out$chunk_starts
	if ("chunk_ends" %in% got) chunk_ends <- step_out$chunk_ends
	rm(step_out, got)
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
	step_out <- .lame_checkpoint_layout_of(
		family, mode, symmetric, Y, R, intercept, rvar, cvar, dynamic_ab, dynamic_uv, dynamic_uv_kind,
		dynamic_rho, beta_dyn_fit, dynamic_beta_kind, dynamic_beta_pool, dynamic_beta_per_actor,
		ordinal_cutpoints, dynamic_beta_kind_intercept, rw1_group, beta_kind_by_group, per_actor_active
	)
	checkpoint_layout <- step_out$checkpoint_layout
	rm(step_out)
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
		# `beta` is the sampler's: written for covariates measured from `design_center` in units `design_scale`
		st <- .lame_unit_stamp(st, x_unit)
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
	# stored draws are kept in the gauge rho_uv >= 0 (R/uv_rho_flip.R): a state at negative rho_uv is
	# saved as its mirror, which has the same likelihood and path prior, and turned back after the save
	.lame_uv_store_mirror <- function() {
		U_cube <<- .lame_uv_mirror(U_cube)
		if (!is.null(V_cube)) V_cube <<- .lame_uv_mirror(V_cube)
		rho_uv <<- -rho_uv
		invisible(NULL)
	}
	step_out <- .lame_move_switches(
		prior, bip, symmetric, R, dynamic_uv, .dyn_uv_has_rank, uv_prior_static, RA, RB, dynamic_uv_kind,
		family, dynamic_rho, .lame_prior_carried, .lame_input_prior, rvar, cvar, dynamic_ab,
		beta_kind_by_group, per_actor_active, als_start_can
	)
	uv_split_on <- step_out$uv_split_on; uv_split_sym_on <- step_out$uv_split_sym_on
	uv_split_dyn_on <- step_out$uv_split_dyn_on; uv_split_symdyn_on <- step_out$uv_split_symdyn_on
	uv_split_stats <- step_out$uv_split_stats; osm_on <- step_out$osm_on; osm_stats <- step_out$osm_stats
	bso_on <- step_out$bso_on; bso_stats <- step_out$bso_stats
	got <- names(step_out)
	if ("bso_every" %in% got) bso_every <- step_out$bso_every
	rm(step_out, got)
	# restore after all initializers so the saved state enters the first transition exactly
	# a fit's start values handed to a model of another layout (another rank, another option) start from
	# their state slots, merged above, and not from its checkpoint (R108); a continuation (lame_resume(),
	# a chain extension) or a checkpoint alone must match
	if (!is.null(checkpoint_start) && .start_has_slots && !identical(checkpoint_start$layout, checkpoint_layout)) checkpoint_start <- NULL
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
	step_out <- .lame_start_support(
		prior, family, s2, dynamic_ab, rho_ab, sigma_ab, checkpoint_start, .dyn_uv_has_rank, L_dyn,
		rho_uv, sigma_uv, symmetric, U_cube, V_cube, N, n, R, U, V
	)
	rho_ab <- step_out$rho_ab; sigma_ab <- step_out$sigma_ab; rho_uv <- step_out$rho_uv
	sigma_uv <- step_out$sigma_uv; U_cube <- step_out$U_cube; V_cube <- step_out$V_cube; U <- step_out$U
	V <- step_out$V
	rm(step_out)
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
	# the fit so far, for the periodic save to out_file: the stored draws and the state for start_vals
	# of a later run
	.lame_periodic_fit <- function() {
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
			Xlist = if (is.null(Xlist_given)) Xlist else Xlist_given,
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
		fit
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
			data_print = .lame_input_print,
			resolved_prior = prior,
			requested_prior = .lame_input_prior,
			log_lik_path = log_lik_path,
			timestamp = Sys.time()
		)
		.ckpt_warned <<- .lame_write_checkpoint(.ckpt, checkpoint_path, .ckpt_warned)
	}
	# the pointwise log-likelihood (save_log_lik, not augmented) is scored from the stored draws after the
	# sampling stops; the time limit keeps room for it: seconds to score one draw, measured on the chain's
	# state whenever the stored draws have grown by a quarter (a state it cannot score leaves the measure as
	# it is: it guides the limit only); the start state's measure sizes the core's blocks. One measure runs
	# from 14 to 90 ms on a 25-actor count panel with wide noise (a pause of the memory manager falls on one
	# measure in six), so the limit reserves the median of the measures, not the last one, times
	# .lame_score_replay: a draw scored while the stores are filled costs a third to a half more than the same
	# scoring between two blocks of sweeps (measured 21 to 24 ms against a median of 18)
	core_score_after <- is.finite(max_seconds) && (!is.null(LOG_LIK) || !is.null(LOG_LIK_CONNS)) &&
		!identical(log_lik_method, "augmented")
	core_score_cost <- 0
	core_score_seen <- numeric(0)
	core_score_next <- 1L
	core_stored <- function(s) max(0L, min((s - burn) %/% odens, nscan %/% odens))
	core_score_time <- function(state = NULL) tryCatch({
		if (!is.null(state)) core_set_state(state)
		t0 <- .lame_monotonic_seconds()
		beta_path <- if (beta_dyn$any) {
			t(vapply(seq_len(N), function(t) assemble_beta_path(
				beta_dyn_path[t, ], beta_static, beta_dyn$dynamic_idx, beta_dyn$static_idx, length(beta)
			), numeric(length(beta))))
		} else matrix(rep(beta, each = N), N, length(beta))
		EZ <- .lame_saved_predictor(
			Xlist,
			beta_path,
			if (dynamic_ab) a_mat else matrix(a, dim(Y)[1L], N),
			if (dynamic_ab) b_mat else matrix(b, dim(Y)[2L], N),
			if (.dyn_uv_has_rank) U_cube else U,
			if (.dyn_uv_has_rank) V_cube else V,
			G = if (bip) G else NULL,
			rank_active = R_eff > 0,
			offset = if (per_actor_active) .lame_per_actor_offset(theta_actor, per_actor_X, dynamic_beta_per_actor)
		)
		.lame_ll_row(EZ)
		core_score_seen <<- c(core_score_seen, .lame_monotonic_seconds() - t0)
		core_score_cost <<- .lame_score_replay * stats::median(core_score_seen)
	}, error = function(e) NULL)
	core_out_of_time <- function(s = 0L) {
		is.finite(max_seconds) &&
			.lame_monotonic_seconds() - .lame_start_time + core_score_cost * core_stored(s) > max_seconds
	}
	core_watch <- is.finite(max_seconds) || !is.null(checkpoint_path)
	core_progress <- if (core_watch) function(s, state) {
		if (!is.null(core_bar)) core_bar(s)
		if (!is.null(checkpoint_path) && s - core_ckpt_at >= checkpoint_every) {
			core_set_state(state)
			core_write_ckpt(s)
			core_ckpt_at <<- s
		}
		if (core_score_after && core_stored(s) >= core_score_next) {
			core_score_time(state)
			core_score_next <<- ceiling(1.25 * core_stored(s))
		}
		!core_out_of_time(s)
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
		# the slopes by actor are drawn per unit of the slice the sampler holds (its root mean square) and
		# stored per unit of the covariate as given
		pa_unit <- if (per_actor_active && length(x_unit$scale) >= per_actor_design_idx) x_unit$scale[per_actor_design_idx] else 1
		for (iter in seq_len(core_n)) {
			core_state(iter)
			uv_store_mirror <- .dyn_uv_has_rank && length(rho_uv) == 1L && is.finite(rho_uv) && rho_uv < 0
			if (uv_store_mirror) .lame_uv_store_mirror()
			# actor-specific slopes: their part of the predictor, their draws or running summaries
			if (per_actor_active) {
				per_actor_offset <- .lame_per_actor_offset(theta_actor, per_actor_X, dynamic_beta_per_actor)
				per_actor_offset_sum <- per_actor_offset_sum + per_actor_offset
				if (keep_per_actor %in% c("draws", "auto") && exists("THETA_ACTOR", inherits = FALSE)) {
					THETA_ACTOR[iter, , ] <- theta_actor / pa_unit
				}
				if (keep_per_actor == "summary") {
					theta_actor_n_obs <- theta_actor_n_obs + 1L
					delta_run <- theta_actor / pa_unit - theta_actor_mean
					theta_actor_mean <- theta_actor_mean + delta_run / theta_actor_n_obs
					theta_actor_m2 <- theta_actor_m2 + delta_run * (theta_actor / pa_unit - theta_actor_mean)
				}
				RHO_ACTOR[iter] <- rho_actor
				SIGMA_ACTOR[iter] <- sqrt(sigma_actor_sq) / pa_unit
				FC_STATE$theta[, iter] <- theta_actor[, N] / pa_unit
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
			# the coefficients are written for the covariates as given (R/design_centre.R)
			beta_rep <- .lame_coef_as_given(beta_rep, x_unit)
			if (!is.null(beta_path_rep)) beta_path_rep <- .lame_coef_as_given(beta_path_rep, x_unit)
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
				if (beta_dyn$any) {
					# 3-d BETA storage: the same rb/cb merge applied to each period's beta
					for (t in seq_len(N)) {
						BETA[iter, , t] <- .core_sym_node_beta(beta_path_rep[t, ], rb, cb, intercept)
					}
				} else {
					BETA[iter, ] <- .core_sym_node_beta(beta_rep, rb, cb, intercept)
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
					mu_row <- .lame_beta_mean_store(
						beta_mu,
						beta_ar1,
						beta_dyn$dynamic_idx,
						beta_to_store,
						mu_store_cols
					)
					# the long-run mean of a moving intercept, for the covariates as given
					if (any(x_unit$center != 0) && length(mu_store_cols) && mu_store_cols[1L] == 1L) {
						mu_row[1L] <- mu_row[1L] - sum(x_unit$center * beta_path_now_store[1L, ] / x_unit$scale)
					}
					MU_BETA[iter, ] <- mu_row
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
				U_SUM_SQ <- U_SUM_SQ + U_cube^2
				V_SUM_SQ <- V_SUM_SQ + V_cube^2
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
			# a period without an observed cell has no statistic, in the data or in a replicate of it
			if (gof) GOF[, which(apply(is.na(Y), 3L, all)), ] <- NA_real_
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
	core_save_warned <- FALSE
	core_save <- if (isTRUE(periodic_save) && !is.null(out_file)) function(part) {
		e2 <- .lame_frame_copy(core_frame)
		e2$core_out <- part
		# the log-likelihood files belong to the run itself
		e2$LOG_LIK_CONNS <- NULL
		eval(core_replay, e2)
		core_save_warned <<- .lame_save_fit(e2$.lame_periodic_fit(), out_file, core_save_warned)
		invisible(NULL)
	}
	# the core ends a block of sweeps early enough to leave room for scoring the draws it stored
	if (core_score_after) core_score_time()
	core_extra <- c(
		if (!is.null(core_save)) list(save_at = as.integer(save_points), save = core_save),
		list(lean = .lame_lean, store_seconds = core_score_cost)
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
	# an extension block cut short is dropped for the last complete block, so it does not warn
	if (no_draws_stored && !(isTRUE(.chain_ctx$block) && isTRUE(.chain_ctx$k > 0L))) {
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
		if (any(!is.finite(a_mat))) {
			a_mat[!is.finite(a_mat)] <- 0
			tryErrorChecks$ab <- tryErrorChecks$ab + 1L
		}
		if (any(!is.finite(b_mat))) {
			b_mat[!is.finite(b_mat)] <- 0
			tryErrorChecks$ab <- tryErrorChecks$ab + 1L
		}
	}
	sampler_health <- .lame_sampler_health(tryErrorChecks, uv_rail_count, g_rail_count)
	.lame_report_sampler_health(sampler_health, total_iters)
	# start_vals for future runs
	start_vals <- .lame_snapshot_state()
	# the fit stores the design as given, which its reported coefficients are written for
	if (!is.null(Xlist_given)) Xlist <- Xlist_given
	# the prior scale of a bipartite coefficient, per unit of its covariate as given (prior_summary())
	if (bip && length(g) == length(x_unit$scale)) g <- g / x_unit$scale^2

	step_out <- .lame_fit_object(
		.dyn_uv_has_rank, n_stored_draws, U_SUM, V_SUM, UVPS, U_SUM_SQ, V_SUM_SQ, U, V, dynamic_ab,
		APS_dyn, BPS_dyn, a_mat, b_mat, VC, APS, BPS, dynamic_rho, RHO, VE, Y, YPS, BETA, GOF, Xlist,
		actorByYr, colActorByYr, bip, start_vals, symmetric, tryErrorChecks, model.name, dynamic_uv,
		RHO_AB, RHO_UV, family, nA, nB, N, G, L_SUM, L_N, beta_dyn, beta_dyn_fit, rho_beta_by_group,
		sigma_beta_by_group, RHO_BETA, SIGMA_BETA, period_exposure,
		c(APS_dyn = exists("APS_dyn", inherits = FALSE), L_SUM = exists("L_SUM", inherits = FALSE))
	)
	VC <- step_out$VC; fit <- step_out$fit; RHO <- step_out$RHO; VE <- step_out$VE
	got <- names(step_out)
	if ("U_SD" %in% got) U_SD <- step_out$U_SD; if ("V_SD" %in% got) V_SD <- step_out$V_SD
	rm(step_out, got)
	fit <- .lame_fit_draws(
		dynamic_ab, fit, dynamic_intercept_from_ab, beta_dyn, UV_MEAN, YPS, MU_BETA, A_SAMPLES,
		ab_draw_index, no_draws_stored, n_stored_draws, B_SAMPLES, A_LEVEL_SAMPLES, B_LEVEL_SAMPLES,
		FC_STATE, LOG_LIK, obs_idx, mode, LOG_LIK_CONNS, LOG_LIK_META, symmetric, a_dyn_m2, ab_dyn_n,
		b_dyn_m2, dynamic_beta_pool, log_lik_method, dynamic_uv, dynamic_uv_kind, dynamic_beta_kind,
		beta_kind_by_group, .dyn_uv_has_rank, SIGMA_AB, A_LEV_SUM, B_LEV_SUM, SIGMA_UV, U_SD, V_SD,
		U_DRAWS, V_DRAWS, pd_labs, U_SAMPLES, V_SAMPLES, G_SAMPLES,
		c(a_dyn_m2 = exists("a_dyn_m2", inherits = FALSE), A_LEV_SUM = exists("A_LEV_SUM", inherits = FALSE))
	)
	fit <- .lame_fit_snap(
		fit, PI_SNAP, DELTA_SUM, DELTA_COUNT, symmetric, DELTA_SUM_V, DELTA_COUNT_V, SNAP_DRAWS_MODE,
		SNAP_DRAWS, SNAP_DRAWS_V
	)
	fit <- .lame_fit_per_actor(
		fit, ordinal_cutpoints, use_explicit_cutpoints, symmetric, dcor, ord_lvls, ALPHA,
		per_actor_active, dynamic_beta_per_actor, prior, theta_actor, per_actor_design_idx,
		per_actor_covariate_idx, per_actor_identifiability, RHO_ACTOR, SIGMA_ACTOR, keep_per_actor,
		THETA_ACTOR, theta_actor_mean, theta_actor_m2, theta_actor_n_obs, Y,
		c(THETA_ACTOR = exists("THETA_ACTOR", inherits = FALSE))
	)
	fit <- .lame_fit_records(
		time_index, fit, period_exposure, max_seconds, .lame_terminated_early, var_cap_hits,
		var_cap_draws, .per_actor_period, .per_actor_total, prior, .ab_prior_supplied, dynamic_uv,
		als_start_used, osm_on, osm_stats, uv_split_on, uv_split_sym_on, uv_split_dyn_on,
		uv_split_symdyn_on, uv_split_stats, bso_on, bso_stats, dynamic_ab, beta_dyn, checkpoint_path,
		per_actor_active, no_draws_stored, N, per_actor_offset_sum, n_stored_draws, Y, APS2, BPS2,
		c(APS2 = exists("APS2", inherits = FALSE))
	)
	fit <- .lame_fit_settings(
		fit, mc, .lame_input_print, .lame_call_values, .lame_refit_options, .lame_refit_data,
		dropped_actors, constant_covariates, dropped_covariates, dynamic_beta_kind, beta_dyn,
		beta_kind_by_group, dynamic_beta_kind_requested, dynamic_uv, dynamic_uv_kind,
		dynamic_uv_kind_requested, freeze_call, .lame_freeze_snapshot, g, prior, dynamic_beta_per_actor,
		bip, symmetric, R, .dyn_uv_has_rank, uv_prior_static, s2_prior_scale, tryErrorChecks,
		sampler_health, total_iters, intercept, rvar, cvar, dcor, .rho_no_pairs, LOG_LIK, LOG_LIK_CONNS,
		family, ordinal_cutpoints, dynamic_rho, obs_idx, rho, RA, RB,
		c(dropped_covariates = exists("dropped_covariates", inherits = FALSE))
	)
	if (isTRUE(.chain_ctx$record)) fit$chain_summary <- .lame_chain_acc_finish(.chain_acc)
	# a block run on the lean schedule is flagged for the chains' policy
	if (isTRUE(.chain_ctx$block) && isTRUE(core_out$lean)) fit$lean_block <- TRUE
	# a run stopped before its first stored draw returns empty draw arrays
	if (no_draws_stored) fit <- .lame_empty_draws(fit)
	# a refused fit carries the class too, so lame_resume() and the methods accept it
	class(fit) <- c("lame", "ame")
	fit$intercept_level <- "observed"
	# the record of the fit (R/fit_record.R): the model as resolved, the data, the chain and the files
	fit <- .lame_record_write(
		fit, "lame", "mcmc",
		extra = list(
			nvar = nvar, R_row = R_row, R_col = R_col, dynamic_beta_per_actor = dynamic_beta_per_actor,
			per_actor_covariate_idx = per_actor_covariate_idx,
			per_actor_identifiability = per_actor_identifiability, sampler = sampler
		),
		run = list(seed = if (is.numeric(seed)) seed else fit$call[["seed"]], burn = burn, nscan = nscan, odens = odens),
		files = list(log_lik_path = log_lik_path, checkpoint_path = checkpoint_path, out_file = out_file)
	)
	# plot = TRUE: the fit is plotted when the run ends (as the pooled fit of several chains); read
	# before the chain policy, which frees this frame when it extends the chain
	core_plot <- isTRUE(plot) && !isTRUE(.chain_ctx$block)
	# the chain policy: extend a chain that is still moving, or refuse it
	.chain_out <- .lame_chain_policy(fit, .chain_ctx, environment())
	if (isTRUE(.chain_out$done)) {
		.chain_fit <- .lame_record_refresh(.chain_out$fit)
		if (core_plot) tryCatch(plot(.chain_fit), error = .lame_halt_through(function(e) NULL))
		return(.chain_fit)
	}
	fit$auto_extend <- .chain_out$record
	fit <- .lame_record_refresh(fit)
	.lame_separation_check(fit)
	if (core_plot) tryCatch(plot(fit), error = .lame_halt_through(function(e) NULL))
	return(fit)

}

# the coefficient-path hyperparameter fields of a sampler fit are the posterior means of the draws
# stored beside them: rho_beta and sigma_beta (one per block) of RHO_BETA and SIGMA_BETA, mu_beta (one
# per ar1 coefficient) of MU_BETA; NA when no draw is stored. The chain's last state is kept in
# fit$start_vals, which lame_resume() continues from; no method reads it from these fields
.lame_hyper_draw_means <- function(fit) {
	fld <- c(rho_beta = "RHO_BETA", sigma_beta = "SIGMA_BETA", mu_beta = "MU_BETA")
	for (f in names(fld)) {
		D <- fit[[fld[[f]]]]
		if (!is.matrix(D) || !ncol(D)) next
		fit[[f]] <- if (nrow(D) > 0L) colMeans(D) else stats::setNames(rep(NA_real_, ncol(D)), colnames(D))
	}
	fit
}

# time to score a stored draw while the stores are filled, over the same scoring between two blocks of sweeps
# (lame(): the room a time limit keeps for the pointwise log-likelihood)
.lame_score_replay <- 1.45
