#' AME model fitting for bipartite (rectangular) networks
#'
#' Internal function that handles AME model fitting for bipartite networks.
#' This function contains the core logic for rectangular adjacency matrices
#' with distinct row and column node sets.
#'
#' @inheritParams ame
#' @param R_row integer: dimension of row node multiplicative effects
#' @param R_col integer: dimension of column node multiplicative effects
#' @return An ame object with posterior samples and estimates
#' @keywords internal
#' @noRd
ame_bipartite <- function(
	Y,
	Xdyad = NULL,
	Xrow = NULL,
	Xcol = NULL,
	rvar = TRUE,
	cvar = TRUE,
	R_row = 0,
	R_col = 0,
	family = "normal",
	intercept = !(family %in% c("ordinal", "ord")),
	prior = list(),
	g = NA,
	seed = 6886,
	nscan = 10000,
	burn = 500,
	odens = 25,
	verbose = TRUE,
	gof = TRUE,
	custom_gof = NULL,
	start_vals = NULL,
	periodic_save = FALSE,
	out_file = NULL,
	save_interval = 0.25,
	model.name = NULL,
	posterior_opts = NULL,
	use_sparse_matrices = FALSE
) {

	# parameter setup
	# seed locally and restore the global RNG stream on exit
	.local_seed(NULL)
	set.seed(seed)
	nA <- nrow(Y)
	nB <- ncol(Y)
	if (is.null(rownames(Y))) {
		rownames(Y) <- .lame_default_actor_names(nA, "row")
	}
	if (is.null(colnames(Y))) {
		colnames(Y) <- .lame_default_actor_names(nB, "col")
	}

	n_eff <- floor(nscan / odens)

	pri <- .ame_bip_prior_start(prior, R_row, R_col, nA, nB)
	Sab0 <- pri$Sab0; eta0 <- pri$eta0; etaab <- pri$etaab; s20 <- pri$s20; R_row <- pri$R_row; R_col <- pri$R_col
	rm(pri)

	# covariate setup
	cov <- .ame_bip_covariates(Y, Xdyad, Xrow, Xcol, intercept, nA, nB)
	Y <- cov$Y; Xdyad <- cov$Xdyad; Xrow <- cov$Xrow; Xcol <- cov$Xcol
	p_dyad <- cov$p_dyad; p_row <- cov$p_row; p_col <- cov$p_col; p <- cov$p; beta_names <- cov$beta_names
	rm(cov)

	# MCMC initialization (named start values read by name)
	start_vals <- .lame_start_by_name(start_vals, beta_names, rownames(Y), colnames(Y))
	st <- .ame_bip_start(Y, family, start_vals, nA, nB, p, beta_names, R_row, R_col, Sab0)
	Z <- st$Z; beta <- st$beta; a <- st$a; b <- st$b; Sab <- st$Sab; sab_start_given <- st$sab_start_given
	s2 <- st$s2; unit_var <- st$unit_var; U <- st$U; V <- st$V; G <- st$G
	rm(st)

	pri <- .ame_bip_effects_prior(prior, Y, family, Sab0, Sab, eta0, etaab, unit_var, sab_start_given)
	prior <- pri$prior; Sab0 <- pri$Sab0; Sab <- pri$Sab; eta0 <- pri$eta0; etaab <- pri$etaab
	rm(pri)

	BETA <- matrix(NA_real_, n_eff, p)
	if (length(beta_names) == p) colnames(BETA) <- beta_names
	VC <- matrix(NA_real_, n_eff, 5)
	# same column order as the unipartite and lame samplers; accessors read ve from the last column
	colnames(VC) <- c("va", "cab", "vb", "rho", "ve")

	# saved draws: positions and G as the core returns them, effect storage per margin
	posterior_opts <- .core_posterior_opts_fill(posterior_opts)
	U_samples <- V_samples <- G_samples <- NULL
	ab_store <- .core_ab_draw_storage(posterior_opts, rvar, cvar, n_eff, nA, nB)
	a_samples <- ab_store$a
	b_samples <- ab_store$b
	rm(ab_store)

	UV_sample_idx <- 0
	ab_sample_idx <- 0
	APS <- rep(0, nA)
	APS2 <- rep(0, nA)
	BPS2 <- rep(0, nB)
	BPS <- rep(0, nB)
	YPS <- array(0, dim = c(nA, nB))
	UVPS <- array(0, dim = c(nA, nB))

	# custom GOF errors are reported once after fitting
	.cg_tracker <- .new_custom_gof_err_tracker()
	if (gof) {
		.cg <- .core_gof_table(custom_gof, Y, family, n_eff, TRUE, .cg_tracker)
		GOF <- .cg$GOF; custom_gof <- .cg$custom_gof; n_custom_stats <- .cg$n_custom_stats
		rm(.cg)
	} else {
		GOF <- NULL
		custom_gof <- NULL
	}

	des <- .ame_bip_design(Y, Xdyad, Xrow, Xcol, intercept, p, p_dyad, p_row, p_col, beta_names, g, nA, nB, family)
	X <- des$X
	g <- des$g
	# the sampler works on covariates measured from their mean in units of their standard deviation
	# (R/design_centre.R): `x_unit` holds both, as the reported coefficients are written back from them, and
	# a start the call gave is carried to that design
	X_given <- des$X_given
	x_unit <- .lame_unit(p, if (isTRUE(intercept)) des$x_center else numeric(p), des$x_scale)
	if (is.list(start_vals) && !is.null(start_vals[["beta"]])) {
		beta <- .lame_start_beta_unit(list(
			beta = as.numeric(beta), design_center = start_vals[["design_center"]], design_scale = start_vals[["design_scale"]]
		), x_unit)$beta
	}
	rm(des)
	# cells without an outcome: the coefficients start from the cells that hold one and a missing tie
	# at its predictor (.lame_start_unobserved); a start the call gave is kept
	if (!is.list(start_vals) || (is.null(start_vals[["beta"]]) && is.null(start_vals[["Z"]]))) {
		.lame_warn_unobserved_pull(Y, X, one_mode = FALSE)
		seen_start <- .lame_start_unobserved(Z, Y, X, one_mode = FALSE, a = a, b = b, rvar = rvar, cvar = cvar)
		if (!is.null(seen_start)) {
			beta <- seen_start$beta
			Z <- seen_start$Z
		}
	}

	start_time <- .core_progress_start(
		verbose,
		"Running MCMC for bipartite network",
		c("Dimensions: {.val {nA}} x {.val {nB}}", "R_row = {.val {R_row}}, R_col = {.val {R_col}}"),
		burn,
		nscan,
		odens,
		environment()
	)

	s2_prior_scale <- .lame_residual_prior_scale(Y, family, prior$s20)
	# coefficient prior N(0, g s20 I): s20 is the response variance for a normal response, 1 on the
	# latent scale of the other families, or the user's prior$s20
	s20_beta <- if (identical(family, "normal") && is.null(prior$s20)) s2_prior_scale else s20

	# count failed conditional proposals over all sweeps
	tryErrorChecks <- list(U = 0L, V = 0L, G = 0L)

	# records of the binary and ordinal scale moves the core carries
	bso_stats <- osm_stats <- NULL

	# MCMC loop
	.chain_acc <- NULL
	core_out <- .ame_core_bipartite(
		Y,
		X,
		p,
		g,
		s20_beta,
		Sab0,
		etaab,
		s2_prior_scale,
		prior,
		family,
		rvar,
		cvar,
		R_row,
		R_col,
		intercept,
		Z,
		beta,
		a,
		b,
		s2,
		Sab,
		U,
		V,
		G,
		burn,
		nscan,
		odens,
		gof,
		posterior_opts,
		environment(),
		verbose,
		custom = if (gof) .ame_core_custom_gof(custom_gof, n_custom_stats, .cg_tracker, Y),
		ctl_extra = if (isTRUE(periodic_save)) .ame_core_save(
			out_file,
			burn,
			nscan,
			odens,
			save_interval,
			BETA,
			VC,
			if (gof) GOF,
			X,
			Y,
			FALSE,
			model.name,
			two_mode = TRUE
		)
	)
	iter_save <- core_out$n_stored
	# average of the product each draw's reported intercept carries (a margin off)
	uv_mean_draws <- core_out$UV_MEAN
	# every draw, for the covariates as given
	BETA <- matrix(core_out$BETA, iter_save, p, dimnames = list(NULL, colnames(BETA)))
	BETA <- .lame_coef_as_given(BETA, x_unit)
	VC <- matrix(core_out$VC, iter_save, 5L, dimnames = list(NULL, colnames(VC)))
	if (gof) GOF[1L + seq_len(iter_save), 1:3] <- core_out$GOF
	if (gof && !is.null(core_out$GOF_custom)) GOF[1L + seq_len(iter_save), 3L + seq_len(ncol(core_out$GOF_custom))] <- core_out$GOF_custom
	.core_take_core_out(core_out, environment())
	if (!is.null(core_out$U_samples)) {
		U_samples <- core_out$U_samples
		V_samples <- core_out$V_samples
		G_samples <- core_out$G_samples
		UV_sample_idx <- dim(U_samples)[3L]
	}
	uv_on <- R_row > 0 && R_col > 0
	.chain_acc <- .ame_core_chain_acc(core_out$chain, n_eff, isTRUE(rvar), isTRUE(cvar), uv_on, uv_on)
	# the last state, to continue the chain (Z, beta, a, b, s2 and Sab taken above)
	if (uv_on) {
		U[] <- core_out$final$U
		V[] <- core_out$final$V
		G[] <- core_out$final$G
	}
	if (identical(family, "binary")) dimnames(Z) <- dimnames(Y)
	mv <- .core_scale_move_stats(core_out$moves)
	bso_stats <- mv$bso
	osm_stats <- mv$osm
	rm(core_out)

	# output assembly
	if (verbose) .core_progress_done(start_time, environment())

	chain_summary <- .lame_chain_acc_finish(.chain_acc)
	APM <- APS / n_eff
	APM_sd <- sqrt(pmax(APS2 / n_eff - APM^2, 0))
	BPM_sd <- sqrt(pmax(BPS2 / n_eff - (BPS / n_eff)^2, 0))
	names(APM) <- rownames(Y)
	BPM <- BPS / n_eff
	names(BPM) <- colnames(Y)
	YPM <- YPS / n_eff
	rownames(YPM) <- rownames(Y)
	colnames(YPM) <- colnames(Y)
	UVPM <- UVPS / n_eff
	rownames(UVPM) <- rownames(Y)
	colnames(UVPM) <- colnames(Y)

	fit <- list(
		BETA = BETA,
		VC = VC,
		APM = APM,
		BPM = BPM,
		# the sampler's positions; replaced below by the factors of UVPM (see .lame_static_positions)
		U = U,
		V = V,
		G = G,
		UVPM = UVPM,
		YPM = YPM,
		GOF = GOF,
		# the design as given, which the reported coefficients are written for
		X = if (is.null(X_given)) X else X_given,
		Y = Y,
		family = family,
		R = max(R_row, R_col),
		R_row = R_row,
		R_col = R_col,
		rvar = rvar,
		cvar = cvar,
		symmetric = FALSE,
		mode = "bipartite",
		nA = nA,
		nB = nB,
		# numerical failures, distinct from ordinary Metropolis rejections
		tryErrorChecks = tryErrorChecks,
		mh_counters = tryErrorChecks,
		sampler_health = .lame_sampler_health(tryErrorChecks),
		sampler_health_iterations = nscan + burn,
		# resolved g (per unit of each covariate as given) and prior, for prior_summary()
		g = if (length(g) == p) g / x_unit$scale^2 else g,
		prior = prior,
		# the chain's final state, to continue it (start_vals of ame())
		start_vals = list(
			Z = Z,
			beta = as.vector(beta),
			a = as.vector(a),
			b = as.vector(b),
			U = U,
			V = V,
			G = G,
			s2 = as.numeric(s2),
			Sab = Sab
		),
		# posterior sd of the additive effects, for simulate()
		APM_sd = APM_sd,
		BPM_sd = BPM_sd
	)
	# `beta` of the final state is the sampler's: written for covariates measured from `design_center` in
	# units `design_scale`
	fit$start_vals <- .lame_unit_stamp(fit$start_vals, x_unit)

	# rank-likelihood scale record: visits and visits at which the whole-state scale moved
	if (!is.null(osm_stats)) fit$ordinal_scale_move <- osm_stats
	if (!is.null(bso_stats)) fit$binary_scale_move <- bso_stats
	if (!is.null(chain_summary)) fit$chain_summary <- chain_summary

	fit <- .core_fit_draws(fit, posterior_opts, U_samples, V_samples, G_samples, UV_sample_idx, a_samples, b_samples,
		ab_sample_idx, rvar, cvar)

	# one post-MCMC warning for errors raised by a user custom_gof
	.maybe_warn_custom_gof(.cg_tracker, where = "GOF")

	.lame_report_sampler_health(fit$sampler_health, fit$sampler_health_iterations)
	fit <- .core_fit_close(fit, s2_prior_scale, uv_mean_draws, family)
	.lame_separation_check(fit)

	if (use_sparse_matrices) {
		fit <- compact_ame(fit, use_sparse_matrices = use_sparse_matrices)
	}

	return(fit)
}

# ame_bipartite(): the effects prior as given (defaults Sab0 = I, eta0 from the actor counts, etaab = eta0,
# s20 = 1) and the ranks of the bilinear term, both zero when only one is positive
.ame_bip_prior_start <- function(prior, R_row, R_col, nA, nB) {
	Sab0 <- prior$Sab0
	if (is.null(Sab0)) Sab0 <- diag(2)
	eta0 <- prior$eta0
	# degrees of freedom as in lame(): round(4 + 3 n / 100), n the actors of the larger mode
	if (is.null(eta0)) eta0 <- .lame_ab_prior_df(nA, nB)
	etaab <- prior$etaab
	if (is.null(etaab)) etaab <- eta0
	s20 <- prior$s20
	if (is.null(s20)) s20 <- 1
	# the bilinear term U G V' needs both ranks positive
	if (xor(R_row > 0L, R_col > 0L)) {
		cli::cli_inform(c(
			"!" = "Only one of {.arg R_row} ({R_row}) / {.arg R_col} ({R_col}) is positive.",
			"i" = "The multiplicative term U G V' needs both ranks > 0; it is dropped from this fit.",
			"i" = "Set both {.arg R_row} and {.arg R_col} (or pass {.arg R}) to include latent factors."
		), class = "lame_rank_pair_dropped")
		R_row <- 0L
		R_col <- 0L
	}
	# bipartite U and V rows have a unit N(0, I) prior with the scale carried by G, so Suv0 is refused
	.lame_refuse_bipartite_suv0(prior)
	list(Sab0 = Sab0, eta0 = eta0, etaab = etaab, s20 = s20, R_row = R_row, R_col = R_col)
}

# ame_bipartite(): the covariates in array and matrix form, their counts and the coefficient names; a cell
# with a missing covariate becomes an unobserved tie of Y
.ame_bip_covariates <- function(Y, Xdyad, Xrow, Xcol, intercept, nA, nB) {
	if (!is.null(Xdyad)) {
		Xdyad <- as.array(Xdyad)
		if (length(dim(Xdyad)) == 2) {
			Xdyad <- array(Xdyad, c(nA, nB, 1))
		}
		p_dyad <- dim(Xdyad)[3]
	} else {
		p_dyad <- 0
	}

	if (!is.null(Xrow)) {
		Xrow <- as.matrix(Xrow)
		p_row <- ncol(Xrow)
	} else {
		p_row <- 0
	}

	if (!is.null(Xcol)) {
		Xcol <- as.matrix(Xcol)
		p_col <- ncol(Xcol)
	} else {
		p_col <- 0
	}

	p <- p_dyad + p_row + p_col + as.numeric(intercept)

	# a cell with a missing covariate becomes an unobserved tie (data-augmented), as in
	# ame_unipartite() and lame(); the covariate then takes its average over the observed ties
	if ((p_dyad + p_row + p_col) > 0) {
		n_na_before <- sum(is.na(Y))
		Y <- .ame_propagate_cov_na(
			Y,
			if (p_row > 0) Xrow,
			if (p_col > 0) Xcol,
			if (p_dyad > 0) Xdyad
		)
		.lame_inform_cov_na(sum(is.na(Y)) - n_na_before)
		seen <- !is.na(Y)
		if (p_dyad > 0 && anyNA(Xdyad)) Xdyad <- .lame_cov_fill(Xdyad, "dyad", seen = seen)
		if (p_row > 0 && anyNA(Xrow)) Xrow <- .lame_cov_fill(Xrow, "node", seen = rowSums(seen))
		if (p_col > 0 && anyNA(Xcol)) Xcol <- .lame_cov_fill(Xcol, "node", seen = colSums(seen))
	}

	# covariate names for the beta columns (.lame_apply_suffix() does not double-suffix)
	beta_names <- character(0)
	if (intercept) beta_names <- c(beta_names, "intercept")
	cov_label <- function(nms, k, kind) .lame_apply_suffix(nms %||% .lame_default_cov_names(k, kind), kind)
	if (p_dyad > 0) beta_names <- c(beta_names, cov_label(dimnames(Xdyad)[[3]], p_dyad, "dyad"))
	if (p_row > 0) beta_names <- c(beta_names, cov_label(colnames(Xrow), p_row, "row"))
	if (p_col > 0) beta_names <- c(beta_names, cov_label(colnames(Xcol), p_col, "col"))
	list(Y = Y, Xdyad = Xdyad, Xrow = Xrow, Xcol = Xcol, p_dyad = p_dyad, p_row = p_row, p_col = p_col, p = p,
		beta_names = beta_names)
}

# ame_bipartite(): the starting state, from the slots of start_vals where given (checked against the
# model by .lame_start_vals_model) and cold-start defaults otherwise
.ame_bip_start <- function(Y, family, start_vals, nA, nB, p, beta_names, R_row, R_col, Sab0) {
	# slots of start_vals replace the cold-start defaults below; .lame_start_vals_model() has checked
	# them against the model (sizes, ranges, positions at the model's rank)
	sv_in <- if (is.list(start_vals)) .lame_start_vals_model(.start_vals_plain(start_vals), nrow(Y), ncol(Y), length(beta_names), R_row, R_col) else list()
	Z <- sv_in[["Z"]]
	if (is.null(Z)) {
		if (family == "normal") {
			Z <- Y
		} else if (family == "binary") {
			Z <- matrix(rnorm(nA * nB), nA, nB)
			# start Z on the side of zero its observed tie implies
			Z[!is.na(Y) & Y == 1] <- abs(Z[!is.na(Y) & Y == 1])
			Z[!is.na(Y) & Y == 0] <- -abs(Z[!is.na(Y) & Y == 0])
		} else if (family == "ordinal") {
			# categories from 0 up start at their normal scores; a network with categories below that
			# (negative values) at the rank-based scores the one-mode sampler uses
			Z <- if (min(Y, na.rm = TRUE) > -0.5) matrix(qnorm((Y + 0.5) / (max(Y, na.rm = TRUE) + 1)), nA, nB) else
				matrix(zscores(Y), nA, nB)
		} else if (family == "poisson") {
			# zero cells start at the mean rate (see .ame_pois_init_z); the square-bipartite diagonal is a real cell
			Z <- .ame_pois_init_z(Y, unipartite = FALSE)
		} else {
			Z <- Y
		}
	}

	beta <- sv_in[["beta"]]
	if (is.null(beta)) {
		beta <- rep(0, p)
		# the intercept of a normal or count fit starts at the level of the response (see .lame_level_free)
		if (p > 0 && .lame_level_free(family, identical(beta_names[1L], "intercept"))) {
			lev <- mean(Z[is.finite(Y)])
			if (is.finite(lev)) beta[1L] <- lev
		}
	}
	a <- sv_in[["a"]] %||% rep(0, nA)
	b <- sv_in[["b"]] %||% rep(0, nB)
	Sab <- .lame_bip_sab_start(sv_in[["Sab"]])
	sab_start_given <- !is.null(Sab)
	if (is.null(Sab)) Sab <- Sab0
	s2 <- sv_in[["s2"]]
	# unit of the response (R/normal_scale.R): 1 where the link fixes the latent scale, the response
	# variance for the normal family; the starting s2, G and the prior variance of G are in this unit
	unit_var <- .lame_unit_var(Y, family)
	unit_sd <- sqrt(unit_var)
	if (is.null(s2)) s2 <- unit_var

	# a supplied slot is kept as is; a drawn one carries the actor names
	U <- .ame_bip_position_init(sv_in[["U"]], nA, R_row, rownames(Y))
	V <- .ame_bip_position_init(sv_in[["V"]], nB, R_col, colnames(Y))

	if (R_row > 0 && R_col > 0) {
		G <- sv_in[["G"]] %||% (diag(min(R_row, R_col), R_row, R_col) * unit_sd)
	} else {
		G <- NULL
	}
	list(Z = Z, beta = beta, a = a, b = b, Sab = Sab, sab_start_given = sab_start_given, s2 = s2, unit_var = unit_var,
		U = U, V = V, G = G)
}

# ame_bipartite(): the additive-effects prior scaled to the data where not given, as the unipartite sampler
# scales it; `prior` is returned with the Sab0, eta0 and etaab the fit used
.ame_bip_effects_prior <- function(prior, Y, family, Sab0, Sab, eta0, etaab, unit_var, sab_start_given) {
	# scale the additive-effects prior to the data, as the unipartite sampler does
	if (is.null(prior$Sab0)) {
		vscale_ab <- switch(
			family,
			normal = .core_normal_effect_scale(Y, "rowmeans"),
			poisson = .ame_pois_effect_scale(Y),
			binary = .lame_binary_probit_scale(Y, one_mode = FALSE)$vscale,
			# ordinal: the probit-moment scale
			{
				sc_ab <- .lame_probit_ab_scale(Y)
				sc_ab$vscale
			}
		)
		if (!is.finite(vscale_ab) || vscale_ab <= 0) vscale_ab <- unit_var
		Sab0 <- diag(2) * vscale_ab
		# a normal response starts its effect covariance at the prior scale of its own unit
		if (identical(family, "normal") && !sab_start_given) Sab <- Sab0
	}

	if (family == "binary" && is.null(prior$eta0)) {
		eta0 <- round(4 * .lame_binary_probit_scale(Y, one_mode = FALSE)$vdfmlt)
		if (is.null(prior$etaab)) etaab <- eta0
	}

	# the fit reports the prior it used
	prior$Sab0 <- Sab0
	prior$eta0 <- eta0
	prior$etaab <- etaab
	list(prior = prior, Sab0 = Sab0, Sab = Sab, eta0 = eta0, etaab = etaab)
}

# ame_bipartite(): the nA x nB x p design (NULL without coefficients), checked for scale and rank, and the
# default prior scale g of each coefficient
.ame_bip_design <- function(Y, Xdyad, Xrow, Xcol, intercept, p, p_dyad, p_row, p_col, beta_names, g, nA, nB,
		family = "normal") {
	X_given <- NULL
	x_center <- numeric(p)
	x_scale <- rep(1, p)
	if (p > 0) {
		X <- array(0, c(nA, nB, p))
		idx <- 1

		if (intercept) {
			X[, , idx] <- 1
			idx <- idx + 1
		}

		if (p_dyad > 0) {
			for (k in 1:p_dyad) {
				X[, , idx] <- Xdyad[, , k]
				idx <- idx + 1
			}
		}

		if (p_row > 0) {
			for (k in 1:p_row) {
				X[, , idx] <- Xrow[, k]
				idx <- idx + 1
			}
		}

		if (p_col > 0) {
			for (k in 1:p_col) {
				for (j in 1:nB) {
					X[, j, idx] <- Xcol[j, k]
				}
				idx <- idx + 1
			}
		}
		# slice names let predict() hold the intercept and nodal slices at their fitted values
		if (length(beta_names) == p) dimnames(X) <- list(rownames(Y), colnames(Y), beta_names)
		.lame_check_covariate_scale(X)
		# the covariates are measured from their mean over the observed cells in units of their standard
		# deviation there (R/design_centre.R): the level is the intercept's, or the ranks' of an ordinal response
		X_given <- X
		scaled <- rep(TRUE, p)
		if (isTRUE(intercept)) scaled[1L] <- FALSE
		cen <- .lame_design_centre(
			X, .lame_design_seen(Y, one_mode = FALSE), cols = scaled & (isTRUE(intercept) || identical(family, "ordinal")), scaled = scaled
		)
		X <- cen$x
		x_center <- cen$center
		x_scale <- cen$scale
		# a covariate constant over the observed cells beside the intercept, or a collinear set, is refused
		.lame_check_design_rank(X, Y, unit = cen)
		# default prior N(0, g s20) per unit of each covariate: g = nA nB over the mean square of a slope's
		# column. `g` is returned for the design the sampler works on; one the call gave is per unit of the
		# covariate as given and is carried there
		if (!(length(g) == 1L && is.na(g))) {
			g <- rep_len(g, p) * x_scale^2
		} else {
			g <- rep(nA * nB, p)
			for (k in setdiff(seq_len(p), if (intercept) 1L else integer(0))) {
				# over the cells that hold an outcome
				ms_k <- mean(X[, , k][!is.na(Y)]^2, na.rm = TRUE)
				if (is.finite(ms_k) && ms_k > 0) g[k] <- g[k] / ms_k
			}
		}
	} else {
		X <- NULL
	}
	list(X = X, g = g, X_given = X_given, x_center = x_center, x_scale = x_scale)
}

# ame_bipartite(): starting positions of one mode: the supplied ones, else n x R draws N(0, 0.1^2) named
# after the actors; NULL when the rank is 0
.ame_bip_position_init <- function(given, n, R, actor_names) {
	U <- if (R > 0) given else NULL
	if (R > 0 && is.null(U)) {
		U <- matrix(rnorm(n * R, 0, 0.1), n, R)
		rownames(U) <- actor_names
	}
	U
}
