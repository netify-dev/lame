# the run-once phases of lame_dynamic_als(): argument checks, data preparation, the rank and
# coefficient layouts, the empirical-Bayes route, the penalised route's settings and the last
# steps of its fit

# the sampler's switches (NULL when unset): the EB estimator honours rvar, cvar, nvar, dcor and
# dynamic_beta_pool; the penalised route refuses an effect switched off or a pooling, and names a
# dcor = TRUE it does not fit. nothing is read from `...` (`dots`), so an argument there was meant
# for a control this route does not have; say so. returns the pooling
.lda_check_switches <- function(rvar, cvar, nvar, dcor, dynamic_beta_pool, dots) {
	vals <- list(rvar = rvar, cvar = cvar, nvar = nvar, dcor = dcor)
	for (sw in c("rvar", "cvar", "nvar", "dcor")) {
		v <- vals[[sw]]
		if (!is.null(v) && !(is.logical(v) && length(v) == 1L && !is.na(v))) {
			.lame_abort("{.arg {sw}} must be {.code TRUE} or {.code FALSE}.")
		}
	}
	if (!is.null(dynamic_beta_pool)) {
		dynamic_beta_pool <- .chk_choice(dynamic_beta_pool, c("none", "rho", "sigma", "both"))
	}
	if (length(dots) > 0L) {
		dot_names <- names(dots)
		if (is.null(dot_names)) dot_names <- rep("", length(dots))
		dot_names[!nzchar(dot_names)] <- "<unnamed>"
		static_only <- intersect(
			dot_names,
			c(
				"linear_solver", "multistart"
			)
		)
		hint <- if (length(static_only) > 0L) {
			"{.arg {static_only}} {?is/are} a static ALS control; the dynamic route solves whole-path blocks with its own solver."
		} else {
			"Check the argument names against {.fn lame}."
		}
		.lame_abort(c(
			"The fast route of {.fn lame} does not accept {.arg {dot_names}}.",
			"i" = hint,
			"i" = "Use {.fn lame} with {.code method = \"als\"} for the documented dynamic ALS entry point."
		))
	}
	dynamic_beta_pool
}

# names the sampler switches the dynamic penalised route does not act on
.lda_warn_ignored_switches <- function(names_) {
	if (!length(names_)) return(invisible(NULL))
	ignored_text <- paste(names_, collapse = ", ")
	cli::cli_inform(c(
		"{.fn lame} {.arg method} = {.val als}: ignored MCMC-only arguments on the dynamic ALS route: {ignored_text}.",
		"i" = "Use {.code method = \"mcmc\"} if you need those sampler controls."
	), class = "lame_als_ignored_args")
}

# the family (amen-era aliases and exact matching, as in ame() and lame(), R/core_entry.R), the
# kinds of moving parts this route fits, the bootstrap count and the start jitter; returns the
# family, its link and the bootstrap count
.lda_check_model <- function(
	family,
	Y,
	Xdyad,
	Xrow,
	Xcol,
	link,
	mode,
	dynamic_uv,
	dynamic_uv_kind,
	dynamic_beta_kind,
	bootstrap,
	bias_correct,
	start_jitter
) {
	family <- .core_family_alias(family)
	if (length(family) != 1L || !is.character(family) ||
			!family %in% c("normal", "binary", "poisson")) {
		.lame_abort(c(
			"The fast route of {.fn lame} currently supports {.val normal}, {.val binary}, and {.val poisson}.",
			"i" = "Use {.code method = \"mcmc\"} for dynamic {.val {family}} models."
		), class = "lame_als_model_argument")
	}
	# Poisson responses must be non-negative integer counts, as in ame()/lame()
	if (identical(family, "poisson")) .lame_check_poisson_counts(Y)
	if (identical(family, "poisson")) link <- "log"
	if (isTRUE(dynamic_uv) && identical(dynamic_uv_kind, "snap")) {
		.lame_abort(c(
			"The fast route of {.fn lame} supports smooth {.arg dynamic_uv_kind} values {.val ar1} and {.val t}.",
			"i" = "The snap kind has no ALS route; use {.code dynamic_uv_kind = \"snap\"} with {.code method = \"mcmc\"}, or {.val ar1} here."
		), class = "lame_als_model_argument")
	}
	if (isTRUE(dynamic_uv) && identical(dynamic_uv_kind, "t") &&
			identical(mode, "bipartite")) {
		.lda_refuse_bipartite_t(caller = "lame_dynamic_als")
	}
	if (identical(dynamic_beta_kind, "matern32")) {
		.lame_abort(c(
			"{.arg dynamic_beta_kind = \"matern32\"} is not yet supported by the fast route of {.fn lame}.",
			"i" = "Use {.val ar1}, {.val rw1}, or {.val rw2}, or fit with {.code method = \"mcmc\"}."
		), class = "lame_als_model_argument")
	}
	if (!is.numeric(bootstrap) || bootstrap < 0L ||
			!isTRUE(all.equal(bootstrap, round(bootstrap)))) {
		.lame_abort("{.arg bootstrap} must be a non-negative integer.")
	}
	bootstrap <- as.integer(bootstrap)
	# a dynamic empirical-Bayes fit carries its own standard errors: a requested bootstrap is refused
	# before anything is fitted
	if (bootstrap > 0L && is.null(bias_correct)) .lda_refuse_unused("bootstrap")
	if (!is.numeric(start_jitter) || length(start_jitter) != 1L ||
			!is.finite(start_jitter) || start_jitter < 0) {
		.lame_abort("{.arg start_jitter} must be a non-negative finite number.")
	}
	list(family = family, link = link, bootstrap = bootstrap)
}

# the prepared panel (R/ame_als_prepare.R) with the family's response checks and the time gaps of
# the moving parts; a bipartite network is never symmetric. returns the response as read, the
# panel, the symmetry used and the gaps
.lda_prepare_data <- function(
	Y,
	Xdyad,
	Xrow,
	Xcol,
	mode,
	family,
	symmetric,
	sym_node_legacy,
	time_index,
	dynamic_uv,
	dynamic_uv_kind,
	dynamic_ab
) {
	Y <- .ae_binary_input(Y, family)
	prep <- .ae_prepare(
		Y,
		Xdyad,
		Xrow,
		Xcol,
		mode,
		longitudinal = TRUE,
		node_time_policy = "quiet",
		symmetric = isTRUE(symmetric),
		sym_node_merge = !isTRUE(sym_node_legacy)
	)
	# family and data checks
	prep$Yarr <- .ae_check_als_response(prep$Yarr, family)
	.lame_refuse_constant(prep$Yarr, family)
	if (mode == "unipartite" && prep$nr != prep$nc) {
		.lame_abort("Unipartite dynamic ALS requires square network slices.")
	}
	if (symmetric && prep$bip) {
		cli::cli_warn("{.arg symmetric} is ignored for bipartite networks.")
		symmetric <- FALSE
	}
	# time gaps of time_index for the gap-aware transitions of ar1 position paths; NULL when all are 1
	time_gaps <- .lda_time_gaps(time_index, prep$Tt)
	prep$uv_gaps <- if (isTRUE(dynamic_uv) && identical(dynamic_uv_kind, "ar1")) time_gaps else NULL
	# the deviations of moving effects and random-walk coefficient paths take the gaps likewise
	prep$ab_gaps <- if (isTRUE(dynamic_ab)) time_gaps else NULL
	prep$beta_gaps <- time_gaps
	if (symmetric && prep$nr != prep$nc) {
		.lame_abort("Symmetric dynamic ALS requires a square network.")
	}
	if (symmetric && prep$nr == prep$nc) .fast_check_symmetric_y(prep$Yarr, prep$Tt)
	list(Y = Y, prep = prep, symmetric = symmetric, time_gaps = time_gaps)
}

# a rank argument as a single non-negative integer
.lda_validate_rank <- function(x, nm) {
	if (length(x) != 1L || anyNA(x) || x < 0 ||
			!isTRUE(all.equal(x, round(x)))) {
		.lame_abort("{.arg {nm}} must be a single non-negative integer.")
	}
	as.integer(x)
}

# the panel's length and the latent ranks: R, the two ranks of a bipartite network (a one-sided
# pair fits without the term) and the largest of them, each smaller than the network
.lda_check_ranks <- function(prep, R, R_row, R_col, dynamic_uv) {
	if (prep$Tt < 2L) {
		.lame_abort("The fast route of {.fn lame} requires at least 2 time periods.")
	}
	if (length(R) != 1L || anyNA(R) || R < 0 ||
			!isTRUE(all.equal(R, round(R)))) {
		.lame_abort("{.arg R} must be a single non-negative integer.")
	}
	R <- as.integer(R)
	if (prep$bip) {
		rp <- .lame_rank_pair(R, R_row, R_col)
		R_row_eff <- .lda_validate_rank(rp[1L], "R_row")
		R_col_eff <- .lda_validate_rank(rp[2L], "R_col")
		# the bilinear term U G V' needs both ranks positive: a one-sided pair fits without it, as the sampler does
		if (xor(R_row_eff > 0L, R_col_eff > 0L)) {
			cli::cli_inform(c(
				"!" = "Only one of {.arg R_row} ({R_row_eff}) / {.arg R_col} ({R_col_eff}) is positive.",
				"i" = "The multiplicative term U G V' needs both ranks > 0; it is dropped from this fit.",
				"i" = "Set both {.arg R_row} and {.arg R_col} (or pass {.arg R}) to include latent factors."
			), class = "lame_rank_pair_dropped")
			R_row_eff <- 0L
			R_col_eff <- 0L
		}
		# the interaction U G V' has rank min(R_row, R_col): that rank is fitted and reported, as on the static route
		if (R_row_eff != R_col_eff) {
			.core_als_rank_pair_note(R_row_eff, R_col_eff)
			R_row_eff <- R_col_eff <- min(R_row_eff, R_col_eff)
		}
	} else {
		if (!is.null(R_row) || !is.null(R_col)) {
			.lame_abort(c(
				"{.arg R_row} and {.arg R_col} set the two ranks of a bipartite network.",
				"i" = "Use {.arg R} for the rank of a unipartite network."
			), class = "lame_bad_argument")
		}
		R_row_eff <- R
		R_col_eff <- R
	}
	R_eff <- if (prep$bip) max(R_row_eff, R_col_eff) else R
	if (isTRUE(dynamic_uv) &&
			(R_row_eff <= 0L || R_col_eff <= 0L)) {
		.lame_abort(c(
			"Dynamic multiplicative ALS requires a positive multiplicative latent rank.",
			"i" = if (prep$bip) {
				"Set positive {.arg R_row} and {.arg R_col} values, or set {.arg R} > 0 for both."
			} else {
				"Set {.arg R} to at least 1, or turn off {.arg dynamic_uv}."
			}
		))
	}
	if (prep$bip) {
		if (R_row_eff >= prep$nr) {
			.lame_abort("{.arg R_row} = {R_row_eff} must be smaller than n_row = {prep$nr}.")
		}
		if (R_col_eff >= prep$nc) {
			.lame_abort("{.arg R_col} = {R_col_eff} must be smaller than n_col = {prep$nc}.")
		}
	} else {
		rmax <- min(prep$nr, prep$nc)
		if (R >= rmax) {
			.lame_abort("{.arg R} = {R} must be smaller than min(n_row, n_col) = {rmax}.")
		}
	}
	list(R = R, R_row_eff = R_row_eff, R_col_eff = R_col_eff, R_eff = R_eff)
}

# the coefficients of the fit and which of them move: the layout with node covariates, the
# dynamic_beta selection read on it (a moving node coefficient moves the intercept too), the
# coefficients kept (every static one and the moving node ones) and their moving mask; exactly
# collinear design columns are refused
.lda_beta_setup <- function(prep, dynamic_beta, family, symmetric) {
	base_layout <- .lda_coef_layout(prep, include_nodes = FALSE)
	full_layout <- .lda_coef_layout(prep, include_nodes = TRUE)
	dynamic_beta_parse <- dynamic_beta
	if (is.logical(dynamic_beta) && length(dynamic_beta) > 1L &&
			length(dynamic_beta) == length(base_layout$names) &&
			length(full_layout$names) > length(base_layout$names)) {
		dynamic_beta_parse <- c(
			dynamic_beta,
			rep(
				FALSE,
				length(full_layout$names) -
					length(base_layout$names)
			)
		)
	}
	beta_dyn_full <- parse_dynamic_beta(
		dynamic_beta_parse,
		full_layout$names,
		full_layout$block,
		Tn = prep$Tt
	)
	node_dynamic <- beta_dyn_full$mask &
		full_layout$block %in% c("row", "col")
	if (any(node_dynamic) && "intercept" %in% full_layout$names) {
		beta_dyn_full$mask[match("intercept", full_layout$names)] <- TRUE
		beta_dyn_full <- .lda_beta_dyn_from_mask(
			beta_dyn_full$mask,
			full_layout$names,
			full_layout$block
		)
	}
	base_idx <- which(!full_layout$block %in% c("row", "col"))
	node_idx <- which(full_layout$block %in% c("row", "col"))
	include_idx <- sort(unique(c(base_idx, node_idx[beta_dyn_full$mask[node_idx]])))
	coef_names <- full_layout$names[include_idx]
	coef_block <- full_layout$block[include_idx]
	beta_dyn <- .lda_beta_dyn_from_mask(
		beta_dyn_full$mask[include_idx],
		coef_names,
		coef_block
	)
	# refuse exactly collinear design columns (node covariates included) for
	# both the EB and the penalised estimators
	.lda_check_design_rank(
		prep, full_layout$names, symmetric = isTRUE(symmetric),
		static = !beta_dyn_full$mask & full_layout$names != "intercept"
	)
	# the smoothness weight of a moving coefficient is per unit of its covariate: lambda_beta times its mean square
	if (beta_dyn$any) beta_dyn$ms <- .lda_design_ms(prep, coef_names, isTRUE(symmetric))
	list(
		full_layout = full_layout,
		dynamic_beta_parse = dynamic_beta_parse,
		coef_names = coef_names,
		beta_dyn = beta_dyn
	)
}

# the empirical-Bayes fit of a moving binary, Poisson or normal panel (lame_dynamic_als_eb.R): the
# settings it reads (link, rank, dyadic correlation, effect switches, moving coefficients, prior
# entries) checked and passed on; eb_budget is its pass budget. The fit is returned through
# .ae_notes_attach(), which evaluates the fit first and then reads the numerical record of the call
.lda_fit_eb <- function(
	prep,
	family,
	mode,
	symmetric,
	link,
	prior,
	eb_budget,
	tol,
	verbose,
	seed,
	call,
	call_args,
	start,
	start_jitter,
	stability,
	time_gaps,
	R_eff,
	R_row_eff,
	R_col_eff,
	lowrank_user,
	lowrank_method,
	dcor,
	rvar,
	cvar,
	nvar,
	beta_dyn,
	full_layout,
	dynamic_beta_parse,
	dynamic_beta_kind,
	beta_kind_intercept,
	dynamic_beta_pool,
	dynamic_ab,
	dynamic_uv,
	dynamic_uv_kind,
	notes_top
) {
	pln_eb <- identical(family, "poisson")
	nrm_eb <- identical(family, "normal")
	if (nrm_eb) {
		# the Gaussian cell: identity link (the penalised fit's link argument is unused)
		link <- "identity"
	}
	# the paths use period-specific node values, so the static-mean warnings
	# below do not apply
	.lame_inform_cov_na(prep$cov_na$n)
	# the empirical-Bayes paths move one step per period: unequal gaps refused, equal ones a message
	.lda_time_steps(time_gaps)
	.lde_check_supported(
		prep,
		dynamic_uv,
		dynamic_uv_kind,
		beta_dyn,
		dynamic_beta_kind,
		link
	)
	if (isTRUE(lowrank_user) && R_eff > 0L) {
		cli::cli_warn(c(
			"{.arg als_lowrank_method} = {.val {lowrank_method}} does not apply to the empirical-Bayes estimator.",
			"i" = "It solves the latent factors jointly with the other effects by Gauss-Newton."
		))
	}
	# a bipartite pair of ranks is equal here (.lda_check_ranks fits min(R_row, R_col))
	R_eb <- R_eff
	# a directed network's dyadic correlation is the sampler's dcor: a dyad's two
	# cells form one bivariate probit observation with one correlation for all
	# periods (lame_dynamic_als_eb_pair.R); undirected and bipartite networks have
	# no cell pairs
	dcor_eb <- if (is.null(dcor)) !symmetric else isTRUE(dcor)
	dcor_eb <- dcor_eb && !symmetric && !isTRUE(prep$bip)
	if (dcor_eb && identical(link, "logit") && !pln_eb) {
		if (!is.null(dcor)) {
			.lame_abort(
				c(
					"{.code dcor = TRUE} needs the probit link.",
					"i" = "The dyadic correlation is the correlation of the latent normal errors of the two cells of a dyad, as in {.fn lame}; use {.code link = \"probit\"} or {.code dcor = FALSE}."
				),
				class = c("lame_dynamic_eb_unsupported", "lame_als_eb")
			)
		}
		dcor_eb <- FALSE
	}
	# an undirected network has one effect per actor, switched by nvar (the
	# sampler overrides rvar and cvar with it)
	rvar_eff <- if (symmetric) isTRUE(.ae_default(nvar, TRUE)) else isTRUE(.ae_default(rvar, TRUE))
	cvar_eff <- if (symmetric) rvar_eff else isTRUE(.ae_default(cvar, TRUE))
	# the moving coefficients over the whole design, node covariates included
	beta_mask <- if (isTRUE(beta_dyn$any)) {
		parse_dynamic_beta(
			dynamic_beta_parse,
			full_layout$names,
			full_layout$block,
			Tn = prep$Tt
		)$mask
	} else NULL
	# refuses prior entries this route does not read for the parts that move
	# (rw2 fits give every path the rw2 precision, .lde_beta_layout)
	beta_kinds <- character(0)
	if (!is.null(beta_mask) && any(beta_mask)) {
		beta_kinds <- rep(dynamic_beta_kind, sum(beta_mask))
		if (!is.null(beta_kind_intercept) && !identical(dynamic_beta_kind, "rw2")) {
			beta_kinds[full_layout$block[beta_mask] == "intercept"] <- beta_kind_intercept
		}
	}
	.ae_refuse_unused_prior(
		prior,
		c(
			"Sab0",
			"eta0",
			"etaab",
			if (pln_eb || nrm_eb) "s20",
			if (isTRUE(dynamic_ab)) c("rho_ab_mean", "rho_ab_sd", "sigma_ab_shape", "sigma_ab_scale"),
			if (isTRUE(dynamic_uv)) c(
				"rho_uv_mean",
				"rho_uv_sd",
				"sigma_uv_shape",
				"sigma_uv_scale",
				if (identical(dynamic_uv_kind, "t")) "t_nu"
			),
			if (any(beta_kinds == "ar1")) c("rho_beta_mean", "rho_beta_sd", "rho_beta_lower", "rho_beta_upper"),
			if (length(beta_kinds)) c("sigma_beta_shape", "sigma_beta_scale", "sigma_beta_init"),
			if (any(beta_kinds == "rw1")) "beta0_var"
		),
		"dynamic fast (ALS) estimator"
	)
	# a replay of this call (ame_als_refit, stability restarts) must not read as a
	# user choice of solver, which the EB estimator does not use
	if (!isTRUE(lowrank_user)) call_args$lowrank_method <- NULL
	# replays keep the budget the fit used
	call_args$max_iter <- eb_budget
	# dcor = FALSE: no dyadic correlation in the model, as on the samplers (.ae_dcor_off())
	.ae_notes_attach(.ae_dcor_off(
		.lde_dynamic_fit(
			prep,
			family,
			mode,
			symmetric,
			link,
			prior,
			eb_budget,
			tol,
			verbose,
			seed,
			call,
			call_args,
			start = start,
			start_jitter = start_jitter,
			stability = stability,
			R = R_eb,
			beta_mask = beta_mask,
			beta_kind = dynamic_beta_kind,
			dynamic_ab = isTRUE(dynamic_ab),
			rvar = rvar_eff,
			cvar = cvar_eff,
			R_row = if (isTRUE(prep$bip)) R_row_eff,
			R_col = if (isTRUE(prep$bip)) R_col_eff,
			beta_pool = .ae_default(dynamic_beta_pool, "none"),
			dynamic_uv = isTRUE(dynamic_uv),
			dynamic_uv_kind = dynamic_uv_kind,
			dcor = dcor_eb,
			beta_kind_by_block = if (!is.null(beta_kind_intercept)) c(intercept = beta_kind_intercept)
		),
		isFALSE(dcor)
	), notes_top)
}

# the penalised route and the static fit below always fit the additive effects and pool no moving
# coefficients: a switch that turns an effect off, or a pooling of coefficient paths, is a model
# they do not fit (R97); a switch at its default changes nothing and is not named. the time gaps
# reach the paths that take them, and node covariates that vary in time enter at their means
# unless their coefficients move
.lda_pen_checks <- function(
	prep,
	symmetric,
	rvar,
	cvar,
	nvar,
	dcor,
	beta_dyn,
	dynamic_beta_pool,
	dynamic_beta_kind,
	beta_kind_intercept,
	dynamic_uv,
	dynamic_uv_kind,
	time_gaps
) {
	.core_als_refuse_model_args(c(
		.core_als_effects_off(rvar, cvar, nvar, symmetric),
		dynamic_beta_pool = isTRUE(beta_dyn$any) && !is.null(dynamic_beta_pool) && !identical(dynamic_beta_pool, "none")
	), "lame")
	# dcor = FALSE is honoured: the fit reports no dyadic correlation (.ae_dcor_off())
	.lda_warn_ignored_switches(if (!is.null(dcor) && !isFALSE(dcor)) "dcor")
	# the gaps reach ar1 position paths, the effects' paths and random-walk coefficient paths
	beta_rw_only <- !isTRUE(beta_dyn$any) || identical(dynamic_beta_kind, "rw1") ||
		(identical(dynamic_beta_kind, "ar1") && identical(beta_kind_intercept, "rw1") &&
				identical(names(beta_dyn$mask)[beta_dyn$mask], "intercept"))
	# the other paths (coefficient paths of kind ar1 or rw2, positions of kind t) move one step per
	# period: unequal gaps refused, equal ones a message (.lda_time_steps())
	step_paths <- c(
		if (!beta_rw_only) paste("coefficient paths of kind", dynamic_beta_kind),
		if (isTRUE(dynamic_uv) && is.null(prep$uv_gaps)) paste("positions of kind", dynamic_uv_kind)
	)
	if (length(step_paths)) .lda_time_steps(time_gaps, paste(step_paths, collapse = " and "))

	dyn_node_names <- .lda_dynamic_node_names(beta_dyn)
	vary_row_static <- setdiff(
		.lda_node_varies_names(prep, "row"),
		dyn_node_names
	)
	vary_col_static <- setdiff(
		.lda_node_varies_names(prep, "col"),
		dyn_node_names
	)
	if (length(vary_row_static) > 0L) {
		cli::cli_inform(c(
			"Some row node covariates vary within actor across time slices.",
			"i" = "The fast route of {.fn lame} uses period-specific row values only for row coefficients selected by {.arg dynamic_beta}.",
			"i" = "Using per-actor means for static row coefficient{?s}: {.val {vary_row_static}}."
		), class = "lame_als_node_mean")
	}
	if (length(vary_col_static) > 0L) {
		cli::cli_inform(c(
			"Some column node covariates vary within actor across time slices.",
			"i" = "The fast route of {.fn lame} uses period-specific column values only for column coefficients selected by {.arg dynamic_beta}.",
			"i" = "Using per-actor means for static column coefficient{?s}: {.val {vary_col_static}}."
		), class = "lame_als_node_mean")
	}
	invisible(NULL)
}

# the penalties of the penalised route. unit of a normal response: directed and undirected
# position rows carry its square root, so their penalties carry the unit; bipartite rows are unit
# free (the interaction matrix carries the unit), so theirs carry its square. the convergence tests
# are relative to the unit. returns the unit, the position unit, the three smoothness weights, the
# three AR(1) persistences and the moving-coefficient layout (an rw1 intercept among ar1 blocks
# takes rho = 1)
.lda_pen_settings <- function(
	prep,
	family,
	prior,
	lambda_ab,
	lambda_beta,
	lambda_uv,
	beta_dyn,
	beta_kind_intercept,
	dynamic_beta_kind
) {
	unit_sd <- .lame_unit_sd(prep$Yarr, family)
	uv_unit <- if (!identical(family, "normal")) 1 else if (prep$bip) unit_sd^2 else unit_sd
	lambda_uv_default <- is.null(lambda_uv)
	lams <- .lda_default_lambdas(
		prep,
		lambda_ab = lambda_ab,
		lambda_beta = lambda_beta,
		lambda_uv = lambda_uv
	)
	lambda_ab <- as.numeric(lams$ab)
	lambda_beta <- as.numeric(lams$beta)
	lambda_uv <- as.numeric(lams$uv)
	if (lambda_uv_default) lambda_uv <- lambda_uv * uv_unit
	# AR(1) persistence of each penalty is not estimated: it sits at the MCMC prior mean;
	# the penalised route reads these three prior entries and no other
	.ae_refuse_unused_prior(prior, c("rho_ab_mean", "rho_beta_mean", "rho_uv_mean"), "penalised dynamic fast estimator")
	rho_ab <- .lda_clip_rho(prior$rho_ab_mean, 0.8)
	rho_beta <- .lda_clip_rho(prior$rho_beta_mean, 0.8)
	# an rw1 intercept among ar1 blocks takes the ar1 path penalty at rho = 1
	if (isTRUE(beta_dyn$any) && identical(beta_kind_intercept, "rw1") && identical(dynamic_beta_kind, "ar1")) {
		beta_dyn$rho_k <- ifelse(names(beta_dyn$mask) == "intercept", 1, rho_beta)
	}
	rho_uv <- .lda_clip_rho(prior$rho_uv_mean, 0.9)
	list(
		unit_sd = unit_sd,
		uv_unit = uv_unit,
		lambda_ab = lambda_ab,
		lambda_beta = lambda_beta,
		lambda_uv = lambda_uv,
		rho_ab = rho_ab,
		rho_beta = rho_beta,
		rho_uv = rho_uv,
		beta_dyn = beta_dyn
	)
}

# the header a verbose penalised fit prints
.lda_print_header <- function(prep, R, R_row_eff, R_col_eff, family, link, dynamic_uv, dynamic_ab, beta_dyn) {
	cli::cli_h3("Dynamic ALS / MAP point fit")
	rank_msg <- if (prep$bip) {
		paste0("R_row = ", R_row_eff, ", R_col = ", R_col_eff)
	} else paste0("R = ", R)
	shown <- .ae_orient_dims(prep$nr, prep$nc)
	cli::cli_text("Network: {shown[1]} x {shown[2]}, {prep$Tt} time slices, {rank_msg}")
	cli::cli_text("Family: {.field {family}}{ifelse(identical(family, 'normal'), '', paste0(' / ', link, ' IWLS'))}")
	cli::cli_text("Dynamic UV: {.val {isTRUE(dynamic_uv)}} | Dynamic additive effects: {.val {isTRUE(dynamic_ab)}} | Dynamic beta: {.val {isTRUE(beta_dyn$any)}}")
}

# the last steps of a penalised fit (pf, from .lda_fit_penalised()): its diagnostics (score, joint refinement, IRLS line search,
# static seed, descent guard), the refusal of a fit that stalled or did not converge (the fit in
# the condition), its bias-correction and refit records, the restart check and the data's records
.lda_finish_fit <- function(
	pf,
	prep,
	seed_pass,
	max_iter,
	bias_correct,
	call_args,
	seed,
	stability,
	data_print,
	call_values,
	dcor,
	notes_top,
	dropped_actors,
	constant_covariates,
	input_grid
) {
	fit_out <- pf$fit_out
	stationarity <- pf$stationarity
	guard_log <- pf$guard_log
	converged <- pf$converged
	stop_reason <- pf$stop_reason
	max_iter_run <- pf$max_iter_run
	fit_out$diagnostics$stationarity <- stationarity[c("pass", "max_score", "threshold", "by_block")]
	fit_out$diagnostics$joint_refinement <- pf$refinement
	fit_out$diagnostics$irls_line_search <- pf$line_search_trace
	fit_out$diagnostics$static_seed <- seed_pass
	# descent guard record (active = FALSE when no block solve raised the objective)
	fit_out$diagnostics$descent_guard <- list(
		active = pf$guard_on,
		first_iteration = guard_log$iteration,
		sweeps_redone = guard_log$redone,
		blocks_halved = guard_log$halved,
		blocks_rolled_back = guard_log$rolled_back,
		blocks = guard_log$blocks,
		stalled = guard_log$stalled
	)
	if (isTRUE(guard_log$stalled)) {
		fit_out$diagnostics$message <- "Stopped: a block update could not lower the penalized objective and the others had nothing left to lower."
		.lame_abort(
			c(
				"The fast route of {.fn lame} stopped without converging: a block update could not lower the penalized objective.",
				"x" = "The {.field {guard_log$blocks}} block update raised the objective at every step the descent guard tried (it first intervened at iteration {guard_log$iteration}), and the other blocks had nothing left to lower.",
				"i" = "The last state that lowered the objective is in the {.field fit} field of the condition; its score is in {.code fit$diagnostics$stationarity}."
			),
			class = "lame_als_convergence",
			fit = fit_out
		)
	}
	if (!converged) {
		st_fin <- fit_out$diagnostics$stationarity
		blk <- if (length(st_fin$by_block)) names(st_fin$by_block)[which.max(st_fin$by_block)] else NA_character_
		limit <- identical(stop_reason, "iteration limit")
		fit_out$diagnostics$message <- if (limit) {
			"Stopped at the iteration limit before the convergence criteria were reached."
		} else {
			"Stopped: the reweighted solve could not lower the penalized deviance."
		}
		.lame_abort(
			c(
				"The fast route of {.fn lame} did not reach its convergence criterion within {.arg max_iter} = {max_iter}{if (limit && max_iter_run > max_iter) paste0(' (raised once to ', max_iter_run, ')') else ''}.",
				"x" = "It stopped on the {stop_reason} after {fit_out$iterations} sweep{?s}: the largest scaled first-order score is {signif(st_fin$max_score, 3)} against a threshold of {signif(st_fin$threshold, 3)}, in the block {.field {blk}}.",
				"i" = if (limit) {
					"Increase {.arg max_iter}; for {.code R > 0} the objective is non-convex and a flat one converges slowly, so a lower {.arg R} may also finish it."
				} else {
					"The reweighted solve could not lower the penalized deviance, so a larger {.arg max_iter} does not help: lower {.arg R}."
				},
				"i" = "The last iterate is in the {.field fit} field of the condition."
			),
			class = "lame_als_convergence",
			kind = "bcd",
			state = st_fin,
			max_iter = max_iter,
			retry = FALSE,
			fit = fit_out
		)
	}
	fit_out$bias_correct <- list(
		method = "none",
		applied = FALSE,
		requested = bias_correct,
		reason = if (!converged) "the full fit has not converged" else "explicitly disabled"
	)
	# everything a refit needs except the data, which the fit already carries
	fit_out$als_refit <- list(
		fitter = "lame_dynamic_als",
		args = call_args[setdiff(
			names(call_args),
			c("Y", "Xdyad", "call")
		)],
		seed = seed
	)
	if (!identical(stability, "none")) {
		fit_out$stability <- .lda_dynamic_stability(
			fit_out,
			starts = stability,
			seed = seed,
			call_args = call_args
		)
	}
	fit_out$data_print <- data_print
	fit_out$call_values <- call_values
	# dcor = FALSE: no dyadic correlation in the model, as on the samplers (.ae_dcor_off())
	fit_out <- .ae_dcor_off(fit_out, isFALSE(dcor))
	# with the record of the fit (R/fit_record.R)
	.lame_record_fast(
		.ae_with_grid(.lame_with_dropped(.ae_notes_attach(fit_out, notes_top), dropped_actors, constant_covariates), input_grid, prep$cov_na$cells),
		dcor
	)
}
