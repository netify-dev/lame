#' AME model fitting for unipartite (square) networks
#'
#' Internal function that handles AME model fitting for unipartite networks.
#' This function contains the core logic extracted from the main ame() function
#' specifically for square adjacency matrices.
#'
#' @inheritParams ame
#' @return An ame object with posterior samples and estimates
#' @keywords internal
#' @noRd
ame_unipartite <- function(
	Y,
	Xdyad = NULL,
	Xrow = NULL,
	Xcol = NULL,
	rvar = TRUE,
	cvar = TRUE,
	dcor = !symmetric,
	nvar = TRUE,
	R = 0,
	family = "normal",
	intercept = !(family %in% c("ordinal", "ord")),
	symmetric = FALSE,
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
	use_sparse_matrices = FALSE,
	ordinal_cutpoints = c("data_induced", "explicit")
) {

	# parameter setup
	# seed locally and restore the global RNG stream on exit
	.local_seed(NULL)
	set.seed(seed)
	diag(Y) <- NA
	if (is.element(family, c("binary"))) { Y <- 1 * (Y > 0) }

	n <- nrow(Y)
	if (is.null(rownames(Y))) {
		rownames(Y) <- .lame_default_actor_names(n)
	}
	if (is.null(colnames(Y))) {
		colnames(Y) <- .lame_default_actor_names(n)
	}

	if (symmetric) { Xcol <- Xrow ; rvar <- cvar <- nvar }

	gp <- .ame_uni_g_prior(g, prior, Y, family, n)
	g <- gp$g
	prior <- gp$prior
	rm(gp)

	# design matrix
	des <- .ame_uni_design(Y, Xdyad, Xrow, Xcol, intercept, prior, family, rvar, cvar, dcor, symmetric, R, g, n,
		ordinal_cutpoints)
	Y <- des$Y; X <- des$X; intercept <- des$intercept; pr <- des$pr; prior <- des$prior
	s2_prior_scale <- des$s2_prior_scale; unit_var <- des$unit_var; unit_sd <- des$unit_sd
	normal_rho_certificate <- des$normal_rho_certificate; dropped_covariates <- des$dropped_covariates
	# the sampler works on covariates measured from their mean in units of their standard deviation
	# (R/design_centre.R): `x_unit` holds both, as the reported coefficients are written back from them (a
	# design without an intercept has none to move)
	X_given <- des$X_given
	x_unit <- .lame_unit(length(des$x_center), if (intercept) des$x_center else numeric(length(des$x_center)), des$x_scale)
	x_moved <- any(des$x_center != 0) || any(des$x_scale != 1)
	start_vals <- .lame_start_by_name(start_vals, dimnames(X)[[3L]], rownames(Y), colnames(Y))
	start_vals <- .lame_start_beta_unit(start_vals, x_unit)
	rm(des)

	# count in-loop sampler failures, reported as fit$tryErrorChecks
	tryErrorChecks <- list(beta = 0L, Sab = 0L, s2 = 0L, rho = 0L, UV = 0L)
	st <- .ame_uni_start(Y, X, family, rvar, cvar, dcor, R, symmetric, unit_var, unit_sd, start_vals, prior)
	Z <- st$Z; X <- st$X; beta <- st$beta; s2 <- st$s2; a <- st$a; b <- st$b; rho <- st$rho; Sab <- st$Sab
	U <- st$U; V <- st$V; prior <- st$prior; start_vals <- st$start_vals
	rm(st)

	# storage allocation
	# normalise a partially specified posterior_opts so its flags are never NULL
	posterior_opts <- .core_posterior_opts_fill(posterior_opts)
	# the draws the core stores (.ame_store_sweeps)
	n_samples <- floor(nscan / odens)
	BETA <- matrix(NA_real_, nrow = n_samples, ncol = dim(X)[3] - pr * symmetric)
	VC <- matrix(NA_real_, nrow = n_samples, ncol = 5 - 3 * symmetric)
	U_samples <- NULL ; V_samples <- NULL
	# a symmetric fit has one effect per actor, so b_samples repeats a_samples, as in lame()
	ab_store <- .core_ab_draw_storage(posterior_opts, rvar, cvar, n_samples, n, n)
	a_samples <- ab_store$a
	b_samples <- ab_store$b
	rm(ab_store)

	UV_sample_idx <- 0
	ab_sample_idx <- 0

	UVPS <- U %*% t(V) * 0
	APS <- BPS <- rep(0, nrow(Y))
	# running sums of squares give the per-actor posterior sd of the effects
	APS2 <- BPS2 <- rep(0, nrow(Y))
	YPS <- matrix(0, nrow(Y), ncol(Y)) ; dimnames(YPS) <- dimnames(Y)

	if (gof) {
		# custom_gof failures are counted and reported as one warning at the end of the run
		.cg_tracker <- .new_custom_gof_err_tracker()
		.cg <- .core_gof_table(custom_gof, Y, family, n_samples, FALSE, .cg_tracker)
		GOF <- .cg$GOF; custom_gof <- .cg$custom_gof; n_custom_stats <- .cg$n_custom_stats
		rm(.cg)
	} else {
		GOF <- matrix(gof_stats(Y, mode = "unipartite"), 1, 5)
		rownames(GOF) <- "obs"
		colnames(GOF) <- .core_gof_names_unipartite
		custom_gof <- NULL
	}

	# pre-MCMC setup
	names(APS) <- names(BPS) <- rownames(U) <- rownames(V) <- rownames(Y)

	if (!symmetric) {
		colnames(VC) <- c("va", "cab", "vb", "rho", "ve")
		colnames(BETA) <- dimnames(X)[[3]]
	}

	if (symmetric) {
		colnames(VC) <- c("va", "ve")
		rb <- intercept + seq(1, pr, length.out = pr) ; cb <- intercept + pr + seq(1, pr, length.out = pr)
		colnames(BETA) <- .lame_sym_beta_names(dimnames(X)[[3]], intercept, rb, cb)
	}

	pre <- .ame_uni_precompute(X, n)
	X_precomp <- pre$X_precomp
	# the cross product of the coefficient prior, over the cells that hold an outcome
	mX <- pre$mX
	XX <- .lame_prior_cross(mX, .lame_cells_without_outcome(Y), pre$XX)
	rm(pre)

	# explicit-cutpoint state (ordinal_cutpoints = "explicit"): the explicit-alpha Z sampler
	# plus a Cowles (1996) MH update of alpha after each Z sweep
	ordinal_cutpoints <- .chk_choice(ordinal_cutpoints)
	use_explicit_cutpoints <- (family == "ordinal" &&
			identical(ordinal_cutpoints, "explicit"))
	.lame_explicit_ordinal_support(family, ordinal_cutpoints, FALSE, symmetric, dcor)
	ex <- .ame_uni_explicit_start(Y, start_vals, nscan, odens, use_explicit_cutpoints)
	ord_lvls <- ex$ord_lvls; alpha <- ex$alpha; tau_prop <- ex$tau_prop; ALPHA <- ex$ALPHA
	rm(ex)

	Xbeta_cache <- if (dim(X)[3] > 0) Xbeta(X, beta) else matrix(0, n, n)
	ab_outer_cache <- outer(a, b, "+")
	UV_cache <- U %*% t(V)
	EZ_cache <- Xbeta_cache + ab_outer_cache + UV_cache

	start_time <- .core_progress_start(
		verbose,
		"Running MCMC for unipartite network",
		c("Dimensions: {.val {n}} x {.val {n}} nodes", "R = {.val {R}}, symmetric = {.val {symmetric}}"),
		burn,
		nscan,
		odens,
		environment()
	)

	# records of the moves the core carries: position gauge, binary and ordinal scale moves
	uv_split_stats <- c(visits = 0, moved = 0)
	bso_stats <- osm_stats <- NULL

	.lame_explicit_ordinal_support(family, ordinal_cutpoints, FALSE, symmetric, dcor, rho)
	.chain_acc <- NULL
	# exactly equal reciprocal pairs (normal): one exact draw of coefficients and effects
	# from the starting state moves the chain off the degenerate start
	if (!is.null(normal_rho_certificate)) {
		initial_draw <- .ame_normal_reciprocity_initial_draw(
			Z,
			EZ_cache,
			Sab,
			rho,
			X_precomp,
			s2,
			UV_cache,
			g,
			normal_rho_certificate,
			rvar,
			cvar
		)
		if (!is.null(initial_draw)) {
			beta <- initial_draw$beta
			a <- initial_draw$a * rvar
			b <- initial_draw$b * cvar
		}
	}
	core_out <- .ame_core_unipartite(
		Y,
		X,
		XX,
		mX,
		g,
		prior,
		family,
		rvar,
		cvar,
		dcor,
		R,
		intercept,
		Z,
		beta,
		a,
		b,
		rho,
		s2,
		Sab,
		U,
		V,
		unit_var,
		s2_prior_scale,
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
			symmetric,
			model.name,
			sym_keep = if (symmetric) .ame_core_sym_keep(dim(X)[3L], pr, intercept)
		),
		symmetric = symmetric,
		pr_node = pr,
		explicit = if (use_explicit_cutpoints) list(alpha = alpha, tau_prop = tau_prop, levels = ord_lvls)
	)
	s <- core_out$sweeps
	sample_idx <- core_out$n_stored
	# average of the product each draw's reported intercept carries (a margin off)
	uv_mean_draws <- core_out$UV_MEAN
	if (use_explicit_cutpoints) {
		# the free cutpoints of each draw (alpha_1 = 0 not stored), the last cutpoints and proposal scale
		if (!is.null(ALPHA)) ALPHA[seq_len(sample_idx), ] <- core_out$ALPHA[, -1L, drop = FALSE]
		alpha <- as.numeric(core_out$final$alpha)
		tau_prop <- as.numeric(core_out$final$tau_prop)
	}
	if (symmetric) {
		# one coefficient per node covariate (row and column stored tied) and the variances (va, ve)
		beta_nm <- colnames(BETA)
		BETA <- .lame_coef_as_given(matrix(
			core_out$BETA,
			sample_idx,
			dim(X)[3L]
		), x_unit)[, .ame_core_sym_keep(dim(X)[3L], pr, intercept), drop = FALSE]
		dimnames(BETA) <- list(NULL, beta_nm)
		VC <- matrix(core_out$VC, sample_idx, 5L)[, c(1L, 5L), drop = FALSE]
		dimnames(VC) <- list(NULL, c("va", "ve"))
	} else {
		# every draw, for the covariates as given
		BETA <- matrix(core_out$BETA, sample_idx, dim(X)[3L], dimnames = list(NULL, colnames(BETA)))
		BETA <- .lame_coef_as_given(BETA, x_unit)
		VC <- matrix(core_out$VC, sample_idx, 5L, dimnames = list(NULL, colnames(VC)))
	}
	if (gof) {
		GOF[1L + seq_len(sample_idx), 1:5] <- core_out$GOF
		if (!is.null(core_out$GOF_custom)) GOF[1L + seq_len(sample_idx), 5L + seq_len(ncol(core_out$GOF_custom))] <- core_out$GOF_custom
	}
	.core_take_core_out(core_out, environment())
	YPS[is.nan(YPS)] <- NA
	if (!is.null(core_out$U_samples)) {
		U_samples <- core_out$U_samples
		V_samples <- core_out$V_samples
		UV_sample_idx <- dim(U_samples)[3L]
	}
	.chain_acc <- .ame_core_chain_acc(core_out$chain, floor(nscan / odens), isTRUE(rvar), isTRUE(cvar), R > 0)
	# the last state, to continue the chain (Z, beta, a, b, s2 and Sab taken above)
	U[] <- core_out$final$U
	V[] <- core_out$final$V
	rho <- core_out$final$rho
	# names on the last state (symmetric: none on binary latent values and positions)
	if (symmetric) {
		if (identical(family, "binary")) dimnames(Z) <- NULL
		U <- unname(U)
		V <- unname(V)
	} else {
		if (identical(family, "binary")) dimnames(Z) <- dimnames(Y)
		if (identical(family, "poisson")) dimnames(Z) <- NULL
	}
	if (isTRUE(rvar) && isTRUE(cvar) && !symmetric) {
		sab_nm <- if (identical(family, "binary")) c("a", "b") else c("a_inf", "b_inf")
		dimnames(Sab) <- list(sab_nm, sab_nm)
	}
	mv <- core_out$moves
	if (!is.null(mv[["split_visits"]])) uv_split_stats[] <- c(mv[["split_visits"]], mv[["split_moved"]])
	mv <- .core_scale_move_stats(mv)
	bso_stats <- mv$bso
	osm_stats <- mv$osm
	rm(core_out)

	# output assembly
	if (verbose) .core_progress_done(start_time, environment())

	# trim the cutpoint draws to the actual sample size
	if (sample_idx > 0 && use_explicit_cutpoints && !is.null(ALPHA)) {
		ALPHA <- ALPHA[1:sample_idx, , drop = FALSE]
	}

	# the fit stores the design as given, which its reported coefficients are written for
	if (x_moved) X <- if (is.null(attr(X, "mX"))) X_given else precomputeX(X_given)
	# a symmetric fit keeps its call
	call_sym <- if (symmetric) match.call()
	out <- .ame_uni_fit_list(BETA, VC, APS, BPS, APS2, BPS2, UVPS, YPS, Y, symmetric, R, Z, beta, a, b, U, V, rho, s2,
		Sab, if (use_explicit_cutpoints) list(alpha = alpha, tau_prop = tau_prop), GOF, X, model.name, family,
		call_sym, n, rvar, cvar, dcor, g, prior, tryErrorChecks, x_unit = x_unit)
	fit <- out$fit
	fit <- .core_fit_draws(fit, posterior_opts, U_samples, V_samples, NULL, UV_sample_idx, a_samples, b_samples,
		ab_sample_idx, rvar, cvar)

	# explicit-cutpoint posterior and bookkeeping; alpha_post_mean prepends the anchor 0
	fit$ordinal_cutpoints <- ordinal_cutpoints
	# covariates the fit left out, so that newdata in the form of the data is read (decision R21)
	if (!is.null(dropped_covariates)) fit$dropped_covariates <- dropped_covariates
	if (use_explicit_cutpoints) fit <- .core_explicit_cutpoint_fields(fit, symmetric, dcor, ord_lvls, ALPHA)

	# one post-MCMC warning for errors raised by a user custom_gof
	if (exists(".cg_tracker", inherits = FALSE))
		.maybe_warn_custom_gof(.cg_tracker, where = "GOF")

	fit <- .core_fit_close(fit, s2_prior_scale, uv_mean_draws, family)
	# chain summary, and posterior sd of the additive effects for simulate()
	chain_summary <- .lame_chain_acc_finish(.chain_acc)
	if (!is.null(chain_summary)) fit$chain_summary <- chain_summary
	fit$APM_sd <- out$APM_sd
	if (!is.null(fit$BPM)) fit$BPM_sd <- out$BPM_sd

	if (use_sparse_matrices) {
		fit <- compact_ame(fit, use_sparse_matrices = use_sparse_matrices)
	}

	if (uv_split_stats[["visits"]] > 0) fit$uv_split_move <- uv_split_stats
	# rank-likelihood scale record: visits and visits at which the whole-state scale moved
	if (!is.null(osm_stats)) fit$ordinal_scale_move <- osm_stats
	if (!is.null(bso_stats)) fit$binary_scale_move <- bso_stats
	fit$sampler_health <- .lame_sampler_health(tryErrorChecks)
	fit$sampler_health_iterations <- s
	.lame_report_sampler_health(fit$sampler_health, fit$sampler_health_iterations)
	.lame_separation_check(fit)
	fit
}


# ame_unipartite(): the scalar g-prior scale (default from the observed cells) and the effects prior of a
# normal or Poisson fit scaled to the data where not given; a prior that is not a list is dropped with a
# warning
.ame_uni_g_prior <- function(g, prior, Y, family, n) {
	# `g` is the scalar Zellner g-prior scale that rbeta_ab_fc() expects
	if (length(g) > 1L) {
		.lame_abort(c(
			"{.arg g} must be a single scalar (length {length(g)} supplied).",
			"i" = "Per-coefficient g-priors are not currently supported in the unipartite path."
		), class = "lame_bad_argument")
	}
	if (length(g) == 1L && is.na(g)) {
		if (family == "normal") {
			g <- sum(!is.na(Y)) * var(c(Y), na.rm = TRUE)
		} else {
			g <- sum(!is.na(Y))
		}
	}

	if (!is.list(prior)) {
		if (!is.null(prior)) {
			cli::cli_warn(c(
				"{.arg prior} must be a named list; got {.cls {class(prior)[1]}}.",
				"i" = "Ignoring it and fitting with the default priors."
			))
		}
		prior <- list()
	}
	# etaab is eta0 under its longer name, as the two-mode and panel samplers read it
	if (!is.null(prior$etaab)) prior$eta0 <- prior$etaab
	if (!(family %in% c("binary", "ordinal"))) {
		# scale the additive and multiplicative effects priors to the data, as the binary path does
		if (is.null(prior$Sab0)) {
			if (family == "poisson") {
				# moments on the log-rate scale (the scale of a, b and uv' under the log link)
				vscale_ab <- .ame_pois_effect_scale(Y)
			} else {
				vscale_ab <- .core_normal_effect_scale(Y, "rowmeans")
			}
		}
		if (is.null(prior$Sab0)) {
			prior$Sab0 <- diag(2) * vscale_ab
		}
		if (is.null(prior$eta0)) {
			prior$eta0 <- .lame_ab_prior_df(n, n)
		}
	}
	list(g = g, prior = prior)
}

# ame_unipartite(): the n x n x p design checked for scale, rank and the normal family's reciprocity, with
# missing covariates carried into Y as unobserved ties, the multiplicative-effects prior and the unit of the
# response; dropped_covariates names the constant covariates a data-induced ordinal fit leaves out (NULL
# when none)
.ame_uni_design <- function(Y, Xdyad, Xrow, Xcol, intercept, prior, family, rvar, cvar, dcor, symmetric, R, g, n,
		ordinal_cutpoints) {
	dropped_covariates <- NULL
	pr <- length(Xrow) / n
	pc <- length(Xcol) / n
	pd <- length(Xdyad) / n^2

	# a dyad with a missing covariate is an unobserved tie (data-augmented), as in lame() and
	# the bipartite sampler; a symmetric dyad missing in one triangle is filled from the other
	if ((pr + pc + pd) > 0) {
		if (isTRUE(symmetric) && pd > 0) Xdyad <- .lame_fill_symmetric_dyadic(Xdyad)
		n_na_before <- sum(is.na(Y))
		Y <- .ame_propagate_cov_na(Y, Xrow, Xcol, Xdyad, symmetric = symmetric)
		.lame_inform_cov_na(sum(is.na(Y)) - n_na_before)
	}
	# multiplicative-effects prior shared with lame() (R/uv_prior.R), from the observed cells;
	# a symmetric fit has its own position prior
	if (R > 0 && !isTRUE(symmetric)) {
		# a user's kappa0 / Suv0 replace the default (checked there)
		uv_default <- .lame_uv_prior_user(.lame_uv_prior(Y, family, R), prior, R)
		prior$Suv0 <- uv_default$Suv0
		prior$kappa0 <- uv_default$kappa0
	}

	s2_prior_scale <- .lame_residual_prior_scale(Y, family, prior$s20)
	# unit of the response (R/normal_scale.R): 1 where the link fixes the scale, the response variance
	# for the normal family; the starting values and the eigen-weight prior variance are in this unit
	unit_var <- .lame_unit_var(Y, family)
	unit_sd <- sqrt(unit_var)
	X <- design_array(Xrow, Xcol, Xdyad, intercept, n, warn = FALSE, Y = Y)
	intercept <- isTRUE(intercept) && identical(dimnames(X)[[3L]][1L], "intercept")
	.lame_check_covariate_scale(X)
	.ame_check_normal_g(g, family, dim(X)[3L])
	normal_rho_certificate <- .ame_check_normal_reciprocity(Y, X, rvar, cvar, dcor, symmetric, R, family)


	# a constant covariate of a data-induced ordinal fit has no level to explain (the cutpoints take
	# the place of the intercept): it is left out, with a message that names it
	if (family == "ordinal" && identical(ordinal_cutpoints, "data_induced")) {
		const <- .lame_ordinal_constant_slices(X, 3L, refuse = isTRUE(symmetric))
		if (any(const)) {
			dropped_covariates <- .lame_dropped_covariates(dimnames(X)[[3L]], const)
			X <- X[, , !const, drop = FALSE]
		}
	}
	# the covariates are measured from their mean over the observed cells in units of their standard
	# deviation there (R/design_centre.R); `X_given` is the design as given, which the fit stores
	level_in <- intercept || (family == "ordinal" && identical(ordinal_cutpoints, "data_induced"))
	scaled <- rep(TRUE, dim(X)[3L])
	if (intercept && length(scaled)) scaled[1L] <- FALSE
	# the row and the column slice of a nodal covariate of a symmetric network are one covariate
	tie <- if (isTRUE(symmetric) && pr > 0L && intercept + 2L * pr <= dim(X)[3L]) {
		cbind(intercept + seq_len(pr), intercept + pr + seq_len(pr))
	}
	cen <- .lame_design_centre(X, .lame_design_seen(Y, one_mode = TRUE), cols = scaled & level_in, scaled = scaled, tie = tie)
	# a covariate constant over the observed cells beside the intercept, or a collinear set, is refused
	.lame_check_design_rank(cen$x, Y, unit = cen)
	list(Y = Y, X = cen$x, X_given = X, x_center = cen$center, x_scale = cen$scale, intercept = intercept, pr = pr, prior = prior,
		s2_prior_scale = s2_prior_scale,
		unit_var = unit_var, unit_sd = unit_sd, normal_rho_certificate = normal_rho_certificate,
		dropped_covariates = dropped_covariates)
}

# ame_unipartite(): the starting state, from start_vals where given (checked against the model by
# .lame_start_vals_model, which is returned as start_vals) and from the data otherwise; `prior` is returned
# with the data-scaled effects prior of a binary or ordinal fit
.ame_uni_start <- function(Y, X, family, rvar, cvar, dcor, R, symmetric, unit_var, unit_sd, start_vals, prior) {
	# Z initialization
	if (family == "normal") { Z <- Y }
	if (family == "ordinal") { Z <- matrix(zscores(Y), nrow(Y), ncol(Y)) }
	if (family == "binary") {
		Z <- matrix(zscores(Y), nrow(Y), ncol(Y))
		if (sum(Y == 0, na.rm = TRUE) > 0 && sum(Y == 1, na.rm = TRUE) > 0) {
			z01 <- .5 * (max(Z[Y == 0], na.rm = TRUE) + min(Z[Y == 1], na.rm = TRUE))
			Z <- Z - z01
		}
	}
	if (family == "poisson") {
		# start the latent log-rates near the observed rates, with zero cells at the mean rate (see .ame_pois_init_z)
		Z <- .ame_pois_init_z(Y)
	}

	# MCMC initialization. the level of the response is that of the cells that hold an outcome; a cell
	# without one starts at the additive fit (row mean plus column mean less the level), an actor without
	# a cell at the level, as in get_start_vals(). the starting effects are centred: the level is carried
	# once, by the intercept, or by the effects of a model without one
	has_int <- identical(dimnames(X)[[3L]][1L], "intercept")
	mu <- mean(Z, na.rm = TRUE)
	if (!is.finite(mu)) mu <- 0
	a <- rowMeans(Z, na.rm = TRUE) ; b <- colMeans(Z, na.rm = TRUE)
	a[is.na(a)] <- mu ; b[is.na(b)] <- mu
	ZA <- outer(a, b, "+") - mu
	Z[is.na(Z)] <- ZA[is.na(Z)]
	a <- (a - mu) * rvar ; b <- (b - mu) * cvar

	sv_given <- !is.null(start_vals)
	if (sv_given) {
		# the state is plain numeric: an ALS start carries actor labels (see .start_vals_plain); every
		# element is checked against the model, positions of another rank kept to their leading columns
		start_vals <- .lame_start_vals_model(.start_vals_plain(start_vals), nrow(Y), ncol(Y), dim(X)[3], R)
		# exact `[[` lookups: `$b` would partial-match `beta` and `$rho` would match `rho_uv` / `rho_ab`
		if (!is.null(start_vals[["beta"]])) beta <- start_vals[["beta"]] else {
			beta <- rep(0, dim(X)[3])
			if (has_int) beta[1L] <- mu
		}
		if (!is.null(start_vals[["s2"]])) s2 <- start_vals[["s2"]] else s2 <- unit_var
		if (!is.null(start_vals[["a"]])) a <- start_vals[["a"]]
		if (!is.null(start_vals[["b"]])) b <- start_vals[["b"]]
		if (!is.null(start_vals[["rho"]])) rho <- start_vals[["rho"]] else rho <- 0
		# a missing Sab is seeded from the current a / b spread, as in a cold start
		if (!is.null(start_vals[["Sab"]])) {
			Sab <- start_vals[["Sab"]]
		} else {
			Sab <- matrix(c(max(0.1 * unit_var, var(a)), 0, 0, max(0.1 * unit_var, var(b))), 2, 2)
		}
		if (!is.null(start_vals[["U"]])) U <- start_vals[["U"]] else U <- matrix(0, nrow(Y), R)
		if (!is.null(start_vals[["V"]])) V <- start_vals[["V"]] else V <- matrix(0, nrow(Y), R)
		if (!is.null(start_vals[["Z"]])) Z <- start_vals[["Z"]]
	} else {
		beta <- rep(0, dim(X)[3])
		if (dim(X)[3] > 0 && !all(is.na(Z))) {
			if (is.null(attributes(X)$XX)) {
				X <- precomputeX(X)
			}
			.lame_warn_unobserved_pull(Y, X)
			tryCatch({
				# the start reads the cells that hold an outcome
				gone <- .lame_cells_without_outcome(Y)
				# the ridge of the starting regression leaves the intercept free: shrunk, it left a share of
				# the level of the response in the starting slopes, effects and factors
				ridge <- diag(dim(X)[3])
				if (has_int) ridge[1L, 1L] <- 0
				beta <- if (length(gone)) {
					m_obs <- attributes(X)$mX[-gone, , drop = FALSE]
					solve(crossprod(m_obs) + ridge) %*% crossprod(m_obs, c(Z)[-gone])
				} else {
					solve(attributes(X)$XX + ridge) %*% crossprod(attributes(X)$mX, c(Z))
				}
				beta <- as.vector(beta)
			}, error = .lame_halt_through(function(e) {
				beta <- rep(0, dim(X)[3])
			}))
		}

		s2 <- unit_var

		if (dim(X)[3] > 0) {
			E_tmp <- Z - Xbeta(X, beta)
			# the effects start from the cells that hold an outcome, and a missing tie starts at its
			# predictor under these values, covariates included: the first coefficient draw then meets the
			# cells without an outcome where the start put them
			gone <- .lame_cells_without_outcome(Y)
			if (length(gone)) E_tmp[gone] <- NA
			# the level the starting coefficients leave goes to the intercept, and the effects are centred
			lev <- mean(E_tmp, na.rm = TRUE)
			if (!is.finite(lev)) lev <- 0
			a <- (rowMeans(E_tmp, na.rm = TRUE) - lev) * rvar
			b <- (colMeans(E_tmp, na.rm = TRUE) - lev) * cvar
			a[is.na(a)] <- 0
			b[is.na(b)] <- 0
			if (has_int) beta[1L] <- beta[1L] + lev
			if (length(gone)) Z[gone] <- (Xbeta(X, beta) + outer(a, b, "+") + if (has_int) 0 else lev)[gone]
		}
		# the residual the starting correlation and factors are read from holds neither the level nor the
		# starting effects
		a_c <- a ; b_c <- b
		# a model without an intercept carries the level in its effects
		if (!has_int) {
			lev0 <- if (dim(X)[3] > 0) lev else mu
			if (rvar) a <- a + lev0 else if (cvar) b <- b + lev0
		}

		E_init <- Z - Xbeta(X, beta) - (if (has_int) 0 else if (dim(X)[3] > 0) lev else mu) - outer(a_c, b_c, "+")
		if (dcor && !all(is.na(E_init))) {
			rho <- cor(
				c(E_init[upper.tri(E_init)]),
				c(t(E_init)[upper.tri(E_init)]),
				use = "complete.obs"
			)
			if (is.na(rho)) rho <- 0
			# keep the start strictly inside (-1, 1): an exactly symmetric Y gives rho = 1 and a singular dyadic covariance
			rho <- min(max(rho, -0.9), 0.9)
		} else {
			rho <- 0
		}
		U <- V <- matrix(0, nrow(Y), R)
		if (R > 0) {
			E_init <- Z - mu - outer(a_c, b_c, "+")
			if (!all(is.na(E_init)) && any(E_init != 0, na.rm = TRUE)) {
				E_init[is.na(E_init)] <- 0
				tryCatch({
					svd_E <- svd(E_init)
					# a normal response takes the singular-vector sign that makes the largest coordinate of u positive,
					# so the start is the same for y and c y
					if (identical(family, "normal") && length(svd_E$d) >= R) {
						for (j in seq_len(R)) {
							if (svd_E$u[which.max(abs(svd_E$u[, j])), j] < 0) {
								svd_E$u[, j] <- -svd_E$u[, j]
								svd_E$v[, j] <- -svd_E$v[, j]
							}
						}
					}
					if (length(svd_E$d) >= R) {
						scaling_factor <- 0.5
						# a symmetric fit has unit-free coordinates and weights in the unit of the response (V = U L),
						# so the start splits the singular values that way
						split_u <- if (symmetric) 1 / sqrt(unit_sd) else 1
						split_v <- if (symmetric) sqrt(unit_sd) else 1
						U <- svd_E$u[, 1:R, drop = FALSE] %*% diag(
							sqrt(svd_E$d[1:R] * scaling_factor) * split_u,
							nrow = R
						)
						V <- svd_E$v[, 1:R, drop = FALSE] %*% diag(
							sqrt(svd_E$d[1:R] * scaling_factor) * split_v,
							nrow = R
						)
					}
				}, error = .lame_halt_through(function(e) {
					U <- matrix(0, nrow(Y), R)
					V <- matrix(0, nrow(Y), R)
				}))
			}
		}
	}
	# data-scaled effects prior of binary and ordinal fits (probit moments of Y), equal in every block
	if (family %in% c("binary", "ordinal")) {
		sc <- if (identical(family, "binary")) .lame_binary_probit_scale(Y, one_mode = TRUE) else .lame_probit_ab_scale(Y)
		if (is.null(prior$Sab0)) prior$Sab0 <- diag(2) * sc$vscale
		if (is.null(prior$eta0)) prior$eta0 <- round(4 * sc$vdfmlt)
	}

	if (!sv_given) {
		if (rvar && cvar) {
			Sab <- tryCatch({
				S <- cov(cbind(a, b)) * tcrossprod(c(rvar, cvar))
				# a covariance without a second direction (the two effects of a symmetric network are one)
				# is decided by size, not by the sign rounding leaves in its determinant
				if (any(is.na(S)) || det(S) <= 1e-8 * prod(diag(S))) {
					diag(c(max(0.1 * unit_var, var(a, na.rm = TRUE)), max(0.1 * unit_var, var(b, na.rm = TRUE))))
				} else {
					S
				}
			}, error = .lame_halt_through(function(e) {
				diag(c(0.1, 0.1) * unit_var)
			}))
		} else if (rvar && !cvar) {
			Sab <- matrix(c(max(0.1 * unit_var, var(a)), 0, 0, 0.1 * unit_var), 2, 2)
		} else if (!rvar && cvar) {
			Sab <- matrix(c(0.1 * unit_var, 0, 0, max(0.1 * unit_var, var(b))), 2, 2)
		} else {
			Sab <- diag(c(0.1, 0.1) * unit_var)
		}
	}
	list(Z = Z, X = X, beta = beta, s2 = s2, a = a, b = b, rho = rho, Sab = Sab, U = U, V = V, prior = prior,
		start_vals = start_vals)
}

# ame_unipartite(): the design's row and column sums, cell matrices and cross-products (precomputeX layout)
.ame_uni_precompute <- function(X, n) {
	Xr <- apply(X, c(1, 3), sum)
	Xc <- apply(X, c(2, 3), sum)
	mX <- apply(X, 3, c)
	mXt <- apply(aperm(X, c(2, 1, 3)), 3, c)
	# apply() drops the cell extent of a coefficient-free design; keep it as an n^2 x 0 matrix
	if (dim(X)[3L] == 0L) {
		mX <- mXt <- matrix(numeric(0), nrow = n * n, ncol = 0L)
	}
	XX <- t(mX) %*% mX
	XXt <- t(mX) %*% mXt

	X_precomp <- X
	attributes(X_precomp) <- c(
		attributes(X),
		list(Xr = Xr, Xc = Xc, mX = mX, mXt = mXt, XX = XX, XXt = XXt)
	)
	list(X_precomp = X_precomp, XX = XX, mX = mX)
}

# ame_unipartite(): the state of the explicit cutpoints (ordinal_cutpoints = "explicit"): the observed
# levels, the cutpoints and proposal scale to start from and the storage of their draws; empty otherwise
.ame_uni_explicit_start <- function(Y, start_vals, nscan, odens, use_explicit_cutpoints) {
	ord_lvls <- NULL
	if (use_explicit_cutpoints) {
		ord_lvls <- .core_explicit_levels(Y)
		K_ord <- length(ord_lvls)
		alpha <- .init_alpha_from_data(Y)
		tau_prop <- 0.5
		# a continued chain keeps the cutpoints and proposal scale it stopped with; cutpoints for another
		# number of categories are refused, not replaced (the count is known only here)
		if (is.list(start_vals) && !is.null(start_vals[["alpha"]])) {
			sa <- start_vals[["alpha"]]
			if (!is.numeric(sa) || length(sa) != length(alpha) || anyNA(sa) || any(!is.finite(sa)) || is.unsorted(sa)) {
				.lame_abort(c(
					"{.code start_vals$alpha} does not fit this model.",
					"x" = if (is.numeric(sa) && length(sa) != length(alpha)) "It has {length(sa)} cutpoint{?s}; the observed categories of this network need {length(alpha)}." else "It must be {length(alpha)} finite numbers in increasing order.",
					"i" = "Give the cutpoints of a fit of the same network ({.code fit$start_vals}), or leave {.code alpha} out."
				), class = c("lame_start_vals_shape", "lame_start_vals_invalid", "lame_bad_argument"))
			}
			alpha <- sa
		}
		if (!is.null(start_vals[["tau_prop"]])) tau_prop <- start_vals[["tau_prop"]]
		ALPHA <- if (K_ord >= 3L) {
			matrix(
				NA_real_,
				nrow = nscan / odens,
				ncol = K_ord - 2L,
				dimnames = list(NULL, paste0("alpha_", seq.int(2L, K_ord - 1L)))
			)
		} else NULL
	} else {
		alpha <- numeric(0)
		tau_prop <- NA_real_
		K_ord <- 0L
		ALPHA <- NULL
	}
	list(ord_lvls = ord_lvls, alpha = alpha, tau_prop = tau_prop, ALPHA = ALPHA)
}

# ame_unipartite(): the fit from the sums and draws of the chain: posterior means of the effects, the product
# and the response, the chain's final state (`explicit_final` the cutpoints and proposal scale of an
# explicit-cutpoint fit, else NULL) and the model; `call` is kept by a symmetric fit. list of fit and the
# posterior sds of the row and column effects
.ame_uni_fit_list <- function(BETA, VC, APS, BPS, APS2, BPS2, UVPS, YPS, Y, symmetric, R, Z, beta, a, b, U, V, rho, s2,
		Sab, explicit_final, GOF, X, model.name, family, call, n, rvar, cvar, dcor, g, prior, tryErrorChecks,
		x_unit = .lame_unit(0L)) {
	APM <- APS / nrow(VC)
	BPM <- BPS / nrow(VC)
	APM_sd <- sqrt(pmax(APS2 / nrow(VC) - APM^2, 0))
	BPM_sd <- sqrt(pmax(BPS2 / nrow(VC) - BPM^2, 0))
	UVPM <- UVPS / nrow(VC)
	YPM <- YPS / nrow(VC)
	names(APM) <- names(BPM) <- rownames(UVPM) <- colnames(UVPM) <- dimnames(Y)[[1]]

	dimnames(YPM) <- dimnames(Y)

	if (symmetric) {
		ULUPM <- UVPM
		YPM <- .5 * (YPM + t(YPM))
	}
	# the chain's final state, to continue it (start_vals of ame())
	start_vals_final <- list(
		Z = Z,
		beta = beta,
		a = a,
		b = b,
		U = if (R > 0) U else NULL,
		V = if (R > 0) V else NULL,
		rho = rho,
		s2 = s2,
		Sab = Sab
	)
	# `beta` is the sampler's: written for covariates measured from `design_center` in units `design_scale`
	start_vals_final <- .lame_unit_stamp(start_vals_final, x_unit)
	if (!is.null(explicit_final)) start_vals_final <- c(start_vals_final, explicit_final)
	# the sampler's positions are replaced below by the factors of UVPM (ULUPM when symmetric, see
	# .lame_static_positions); a symmetric fit has no column effects and no V, and keeps its call
	fit <- c(
		list(
			BETA = BETA,
			VC = VC,
			APM = APM,
			BPM = if (symmetric) NULL else BPM,
			U = if (R > 0) U else NULL,
			V = if (!symmetric && R > 0) V else NULL,
			L = NULL
		),
		if (symmetric) list(ULUPM = ULUPM) else list(UVPM = UVPM),
		list(
			YPM = YPM,
			GOF = GOF,
			X = X,
			Y = Y,
			start_vals = start_vals_final,
			model.name = model.name,
			mode = "unipartite",
			family = family,
			symmetric = symmetric,
			R = R
		),
		if (symmetric) list(call = call),
		list(
			n = n,
			p = dim(X)[3],
			rvar = rvar,
			cvar = cvar,
			dcor = dcor,
			# resolved g and prior (with sampler defaults filled in), for prior_summary()
			g = g,
			prior = prior,
			tryErrorChecks = tryErrorChecks,
			mh_counters = tryErrorChecks,
			X_names = colnames(BETA),
			actor_names = rownames(Y)
		)
	)
	list(fit = fit, APM_sd = stats::setNames(APM_sd, names(APM)), BPM_sd = stats::setNames(BPM_sd, names(BPM)))
}

# prior scale of the additive and multiplicative effects of a Poisson fit: the variance across actors
# of the centred log row / column rates, with a half-count pseudo-observation (1 when undefined)
.ame_pois_effect_scale <- function(Y) {
	# Y may be a matrix or an [n, m, t] array; totals run over every dimension but the actor's own
	Y <- pmax(Y, 0)
	obs <- !is.na(Y)
	a_tmp <- log((apply(Y, 1, sum, na.rm = TRUE) + 0.5) / (apply(obs, 1, sum) + 1))
	b_tmp <- log((apply(Y, 2, sum, na.rm = TRUE) + 0.5) / (apply(obs, 2, sum) + 1))
	a_tmp <- a_tmp - mean(a_tmp)
	b_tmp <- b_tmp - mean(b_tmp)
	vscale <- .lame_margin_var(a_tmp, b_tmp)
	if (!is.finite(vscale) || vscale <= 0) vscale <- 1
	vscale
}

# default effects prior of a count sampler: the weight of one actor (eta0 = 1) at the effects
# covariance the fast route estimates for the same call (va, cab, vb of .ae_run(), the engine
# of ame_als() and lame_als(), which never calls the sampler). the log-rate scale
# (.ame_pois_effect_scale) also carries the product and the noise, several times the effect variance,
# and its old weight round(4 + 3 n / 100) held va and vb near it; it remains the centre, at weight
# one, where the fast fit fails, rests on a raised prior weight or its covariance is not positive definite. `prior` is returned with
# Sab0 and eta0 set; the RNG state is left as it was
.ame_pois_effects_prior <- function(prior, Y, Xdyad, Xrow, Xcol, R, mode, symmetric, longitudinal) {
	if (!is.null(prior) && !is.list(prior)) return(prior)
	if (is.null(prior)) prior <- list()
	bip <- identical(mode, "bipartite")
	sym <- isTRUE(symmetric) && !bip
	if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
		rng <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
		on.exit(assign(".Random.seed", rng, envir = globalenv()), add = TRUE)
	} else {
		on.exit(
			if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv()),
			add = TRUE
		)
	}
	notes_top <- .ae_notes_open()
	if (notes_top) on.exit(.ae_notes_close(), add = TRUE)
	# the empirical-bayes fit ame_als() returns; the uncertainty of the
	# factor scale enters its standard errors only, which the centre does not use
	op <- options(lame.eb_scale_uncertainty = FALSE)
	on.exit(options(op), add = TRUE)
	fit <- tryCatch(
		suppressWarnings(suppressMessages(.ae_run(
			Y,
			Xdyad,
			Xrow,
			Xcol,
			R,
			"poisson",
			if (bip) "bipartite" else "unipartite",
			sym,
			200,
			1e-6,
			FALSE,
			6886,
			longitudinal = longitudinal,
			call = quote(ame_als()),
			dcor = .ae_check_dcor(!sym),
			dcor_given = FALSE,
			prior = .ae_check_prior(NULL, "poisson")
		))),
		error = .lame_halt_through(function(e) NULL)
	)
	vc <- if (is.list(fit) && !is.null(fit$VC)) suppressWarnings(
		as.numeric(fit$VC[c("va", "cab", "vb")])
	) else rep(NA_real_, 3L)
	S0 <- if (sym) diag(2) * vc[1L] else if (bip) diag(vc[c(1L, 3L)]) else matrix(vc[c(1L, 2L, 2L, 3L)], 2L)
	# with three or fewer actors observed as senders, or as receivers, the fast covariance rests on the raised
	# weight of its prior (.ae_eb_weight_floor(); the fast count fit has weight one otherwise), not on the data
	raised <- is.list(fit) && isTRUE(fit$eb$eta0 > 1)
	ok <- !raised && all(is.finite(S0)) && isTRUE(
		tryCatch(all(eigen(S0, symmetric = TRUE, only.values = TRUE)$values > 0), error = .lame_halt_through(function(e) FALSE))
	)
	if (!ok) {
		yl <- if (is.list(Y) && !is.data.frame(Y)) simplify2array(lapply(Y, function(y) as.matrix(y))) else Y
		vs <- tryCatch(.ame_pois_effect_scale(yl), error = .lame_halt_through(function(e) 1))
		if (!is.finite(vs) || vs <= 0) vs <- 1
		S0 <- diag(2) * vs
	}
	prior$Sab0 <- S0
	prior$eta0 <- 1
	prior
}

# starting latent log-rates log(y + c), c the mean count capped at 1; missing cells and a
# unipartite diagonal start at the mean log-rate
.ame_pois_init_z <- function(Y, unipartite = TRUE) {
	ybar <- mean(Y, na.rm = TRUE)
	if (!is.finite(ybar) || ybar <= 0) ybar <- 1
	cc <- min(ybar, 1)
	Z <- log(pmax(Y, 0) + cc)
	Z[is.na(Z)] <- log(cc)
	if (unipartite && nrow(Z) == ncol(Z)) diag(Z) <- log(cc)
	Z
}
