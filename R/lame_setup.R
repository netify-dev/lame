# the run-once steps of lame(): each takes the values it reads as arguments and returns the values it
# sets as a named list, which lame() places in its own frame (list2env)

# the variables among `names` that a step's frame `env` holds, as a named list: a variable the step
# leaves unset stays unset in lame()'s frame
.lame_step_set <- function(env, names) {
	names <- names[vapply(names, exists, logical(1L), envir = env, inherits = FALSE)]
	mget(names, envir = env)
}

# the choices of a lame() argument whose default lists them, for .chk_choice() in a step: read from the
# formals of the running lame() call, the frame that called the step
.lame_arg_choices <- function(arg) eval(formals(sys.function(sys.parent(2L)))[[arg]])

# whether the model has multiplicative effects: both bipartite ranks, or the unipartite rank R
.lame_has_uv_rank <- function(bip, R, RA, RB) {
	if (isTRUE(bip)) return(isTRUE(RA > 0L) && isTRUE(RB > 0L))
	isTRUE(R > 0L)
}

# posterior sd of static additive effects from their running sum of squares `S2` over `n` draws and
# their posterior mean `M`
.lame_static_ab_sd <- function(S2, n, M) {
	stats::setNames(sqrt(pmax(S2 / n - M^2, 0)), names(M))
}

# the network mode, the family alias, the kinds of the dynamic terms, the intercept the dynamic_ab rule
# makes dynamic, and the actors with no observed cell (left out of a sampled fit)
.lame_check_dynamic_args <- function(
	mode, family, .lame_refit_options, dynamic_beta_kind, dynamic_uv_kind, dynamic_uv, dynamic_rho,
	dynamic_ab, intercept, dynamic_beta, Y, method, Xdyad, Xrow, Xcol, symmetric, .lame_refit_data
) {
	mode <- .chk_choice(mode, .lame_arg_choices("mode"))
	bip <- identical(mode, "bipartite")
	# validate the family early so every route, ALS included, gets the same amen-era aliases
	.family_given <- family
	family <- .core_family_alias(family)
	if (!identical(family, .family_given)) .lame_refit_options$family <- family
	rm(.family_given)
	# dynamic_beta_kind, with "random_walk" as an alias for "rw1"
	if (length(dynamic_beta_kind) > 1L) dynamic_beta_kind <- dynamic_beta_kind[[1L]]
	if (identical(dynamic_beta_kind, "random_walk")) dynamic_beta_kind <- "rw1"
	if (!dynamic_beta_kind %in% c("ar1", "rw1", "rw2", "matern32")) {
		.lame_abort(c(
			"{.arg dynamic_beta_kind} must be one of {.val ar1}, {.val rw1}, {.val rw2}, {.val matern32}.",
			"i" = "Got {.val {dynamic_beta_kind}}.",
			"i" = "{.val random_walk} is accepted as an alias for {.val rw1}."
		))
	}
	dynamic_beta_kind_requested <- dynamic_beta_kind
	# dynamic_uv_kind: "ar1" smooth drift, or the "snap" and "t" transition models
	dynamic_uv_kind <- .chk_choice(dynamic_uv_kind, .lame_arg_choices("dynamic_uv_kind"))
	if (!isTRUE(dynamic_uv) && !identical(dynamic_uv_kind, "ar1")) {
		.lame_abort(c(
			"{.arg dynamic_uv_kind = \"{dynamic_uv_kind}\"} requires {.arg dynamic_uv = TRUE}.",
			"i" = "Set {.arg dynamic_uv = TRUE} or leave {.arg dynamic_uv_kind} at {.val ar1}."
		))
	}
	dynamic_uv_kind_requested <- dynamic_uv_kind
	if (!is.logical(dynamic_rho) || length(dynamic_rho) != 1L || is.na(dynamic_rho)) {
		.lame_abort("{.arg dynamic_rho} must be TRUE or FALSE.")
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
	dropped_actors <- constant_covariates <- NULL
	if (!identical(method[1L], "als")) {
		dropped <- .lame_drop_empty_actors(Y, Xdyad, Xrow, Xcol, bip, symmetric, longitudinal = TRUE, intercept = intercept)
		if (!is.null(dropped$dropped) || !is.null(dropped$constant)) {
			Y <- dropped$Y
			Xdyad <- dropped$Xdyad
			Xrow <- dropped$Xrow
			Xcol <- dropped$Xcol
			.lame_refit_data <- list(Xdyad = Xdyad, Xrow = Xrow, Xcol = Xcol)
			dropped_actors <- dropped$dropped
			constant_covariates <- dropped$constant
		}
		rm(dropped)
	}
	list(
		mode = mode, bip = bip, family = family, .lame_refit_options = .lame_refit_options,
		dynamic_beta_kind = dynamic_beta_kind, dynamic_beta_kind_requested = dynamic_beta_kind_requested,
		dynamic_uv_kind = dynamic_uv_kind, dynamic_uv_kind_requested = dynamic_uv_kind_requested,
		dynamic_beta_user = dynamic_beta_user, dynamic_beta = dynamic_beta,
		dynamic_intercept_from_ab = dynamic_intercept_from_ab,
		dynamic_beta_kind_intercept = dynamic_beta_kind_intercept,
		dynamic_beta_requested_global = dynamic_beta_requested_global, Y = Y,
		dropped_actors = dropped_actors, constant_covariates = constant_covariates, Xdyad = Xdyad,
		Xrow = Xrow, Xcol = Xcol, .lame_refit_data = .lame_refit_data
	)
}

# the fast route's settings (als_stability, als_max_iter, als_tol and the tuning knobs), checked
# whatever the method
.lame_check_als_args <- function(
	als_stability, als_max_iter, als_tol, als_lowrank_method, als_linear_solver
) {
	als_stability <- .chk_choice(als_stability, .lame_arg_choices("als_stability"))
	if (!is.numeric(als_max_iter) || length(als_max_iter) != 1L ||
			anyNA(als_max_iter) || als_max_iter <= 0 ||
			!isTRUE(all.equal(als_max_iter, round(als_max_iter)))) {
		.lame_abort("{.arg als_max_iter} must be a positive integer.")
	}
	als_max_iter <- as.integer(als_max_iter)
	if (!is.null(als_tol) &&
			(!is.numeric(als_tol) || length(als_tol) != 1L ||
					!is.finite(als_tol) || als_tol <= 0)) {
		.lame_abort("{.arg als_tol} must be NULL or a positive finite number.")
	}
	# ALS tuning knobs default to NULL so each route keeps its own default and refuses values it cannot honour
	als_opt <- function(value, arg, allowed) {
		if (is.null(value)) return(NULL)
		if (!is.character(value) || length(value) != 1L || !value %in% allowed) {
			.lame_abort("{.arg {arg}} must be NULL or one of {.val {allowed}}.")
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
	list(
		als_stability = als_stability, als_max_iter = als_max_iter,
		als_lowrank_method = als_lowrank_method, als_linear_solver = als_linear_solver
	)
}

# lame(method = "als"): the fast fit of the call, by the dynamic fast route (lame_dynamic_als()) when a
# term moves and by lame_als() otherwise
.lame_als_route <- function(
	Y, Xdyad, Xrow, Xcol, mode, family, intercept, dynamic_rho, dynamic_uv, bootstrap_type, bootstrap,
	multistart, dynamic_beta, mc, prior, dynamic_beta_per_actor, period_exposure, g, dynamic_uv_kind,
	bip, symmetric, dynamic_ab, R, R_row, R_col, bootstrap_block_length, bootstrap_seed,
	als_linear_solver, dynamic_beta_kind, als_stability, als_estimator, time_index, als_max_iter,
	als_tol, verbose, seed, als_lowrank_method, rvar, cvar, nvar, dcor, dynamic_beta_pool,
	dynamic_beta_kind_intercept, .lame_input_print, .lame_call_values
) {
	# the fast route returns actors as the sampler does, sorted by name
	als_sorted <- .ae_sort_panel_actors(Y, Xdyad, Xrow, Xcol, identical(mode, "bipartite"))
	Y <- als_sorted$Y
	Xdyad <- als_sorted$Xdyad
	Xrow <- als_sorted$Xrow
	Xcol <- als_sorted$Xcol
	# check family support before the intercept guard, since the ordinal default sets intercept = FALSE itself
	if (!family %in% .ae_supported_families) {
		supported <- .ae_supported_families
		.lame_abort(c(
			"family = {.val {family}} is not supported by the ALS estimator.",
			"i" = "Supported families: {.val {supported}}.",
			"i" = "Use {.code method = \"mcmc\"} to fit {.val {family}} models longitudinally."
		), class = "lame_als_model_argument")
	}
	# poisson responses are counts on the ALS route too
	if (identical(family, "poisson")) .lame_check_poisson_counts(Y)
	if (isTRUE(dynamic_rho)) {
		.lame_abort(
			c(
				"{.arg dynamic_rho = TRUE} is not supported with {.code method = \"als\"}.",
				"i" = "ALS uses one pooled residual dyadic correlation; its per-period correlations are residual diagnostics.",
				"i" = "Use {.code method = \"mcmc\"} with static latent positions ({.code dynamic_uv = FALSE}) for period-specific reciprocity."
			),
			class = c("lame_als_dynamic_rho", "lame_als_model_argument")
		)
	}
	if (!isTRUE(intercept)) {
		.lame_abort(c(
			"{.fn lame} {.arg method} = {.val als} does not currently support {.code intercept = FALSE}.",
			"i" = "Use {.code method = \"mcmc\"} for a no-intercept longitudinal fit, or keep the ALS intercept and center covariates as needed."
		), class = "lame_als_model_argument")
	}
	bootstrap_type <- .chk_choice(bootstrap_type, .lame_arg_choices("bootstrap_type"))
	if (!is.numeric(bootstrap) || length(bootstrap) != 1L || bootstrap < 0L ||
			!isTRUE(all.equal(bootstrap, round(bootstrap)))) {
		.lame_abort("{.arg bootstrap} must be a non-negative integer (0 = no bootstrap).")
	}
	bootstrap <- as.integer(bootstrap)
	multistart <- .chk_choice(multistart, .lame_arg_choices("multistart"))
	dynamic_beta_requested <- !is.null(dynamic_beta) &&
		!(is.logical(dynamic_beta) && length(dynamic_beta) == 1L && isFALSE(dynamic_beta))
	als_user_args <- names(as.list(mc))[-1L]
	# per-actor coefficients, period exposures and a prior scale of the coefficients change the model; no
	# fast route fits them (R97, R110a)
	als_model_args <- c(
		dynamic_beta_per_actor = !is.null(dynamic_beta_per_actor) && !isFALSE(dynamic_beta_per_actor),
		period_exposure = !is.null(period_exposure) && any(period_exposure != 1, na.rm = TRUE),
		.core_als_g_asked(g, "g" %in% als_user_args)
	)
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
	if (dynamic_beta_requested) {
		dyn_requested <- c(dyn_requested, "dynamic_beta")
	}
	# static lame_als() uses one latent rank
	R_als <- R
	R_row_als <- R_row
	R_col_als <- R_col
	if (!is.null(R_row) || !is.null(R_col)) {
		rp <- .lame_rank_pair(R, R_row, R_col); rr <- rp[1L]; rc <- rp[2L]
		# the moving route fits U G V' with both ranks; the static one the rank of that product,
		# min(R_row, R_col) (?lame, argument R_row)
		static_pair <- rr != rc && !(length(dyn_requested) > 0L && identical(mode, "bipartite"))
		if (static_pair) .core_als_rank_pair_note(rr, rc)
		# R_row and R_col decide when given; R fills only the one not given (as ame() does)
		R_als <- if (static_pair) min(rr, rc) else max(rr, rc)
		R_row_als <- rr
		R_col_als <- rc
	}
	if (length(dyn_requested) > 0L) {
		.core_als_refuse_model_args(als_model_args, "lame")
		# settings of the sampler the user supplied (.core_als_sampler_settings)
		.core_als_ignored_note(intersect(als_user_args, .core_als_sampler_settings), "lame")
		# a bootstrap, its settings and multistart are not acted on by this route: refused before fitting
		.lda_refuse_unused(c(
			if (is.numeric(bootstrap) && length(bootstrap) == 1L && isTRUE(bootstrap > 0)) "bootstrap",
			intersect(als_user_args, c("bootstrap_type", "bootstrap_block_length", "bootstrap_seed")),
			if (!identical(multistart, "none")) "multistart"
		))
		if (!is.null(als_linear_solver)) {
			.lame_abort(c(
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
		# pass the sampler switches only when the caller set them; a route of lame_dynamic_als() that cannot honour one refuses it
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
		fit$data_print <- .lame_input_print
		fit$call_values <- .lame_call_values
		if (is.null(als_estimator)) .ae_coef_separation_warn(fit)
		if (!is.null(dynamic_beta_kind_intercept)) {
			fit$dynamic_beta_kind_by_block <- fit$dynamic$beta_kind_by_block %||%
				c(intercept = dynamic_beta_kind_intercept)
		}
		# with the record of the fit (R/fit_record.R), as the call of lame() gave it
		return(.lame_record_fast(fit, dcor, prior))
	}
	.core_als_refuse_model_args(c(.core_als_effects_off(rvar, cvar, nvar, symmetric), als_model_args), "lame")
	# the stability refits belong to the dynamic fast route; a static fast fit does not run them
	if (!identical(als_stability, "none")) {
		.lame_abort(c(
			"{.fn lame} with {.code method = \"als\"} and no moving term does not run {.arg als_stability}.",
			"i" = "Drop {.arg als_stability}; {.arg multistart} checks a static fast fit's sensitivity to its start."
		), class = c("lame_als_unused_argument", "lame_bad_argument"), call = NULL)
	}
	# settings of the sampler the user supplied (.core_als_sampler_settings)
	.core_als_ignored_args(names(as.list(mc))[-1L], .core_als_forwarded_lame, "lame")
	# the periods of a static fit are exchangeable: time_index is checked and kept, as on the sampler
	.lame_time_index_length(time_index, if (is.list(Y) && !is.data.frame(Y)) length(Y) else if (length(dim(Y)) == 3L) dim(Y)[3L] else 1L)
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
	if (!is.null(time_index)) fit$time_index <- time_index
	fit$call <- mc
	fit$data_print <- .lame_input_print
	fit$call_values <- .lame_call_values
	.lame_record_fast(fit, dcor, prior)
}

# the warm start of moving "ar1" and "t" positions: the dynamic ALS solution of the call (`als_call`,
# re-evaluated in `caller`) as start_vals, unless start values are given, prior$als_start = FALSE,
# or the start is not finite or leaves prior$uv_max_abs
.lame_als_warm_start <- function(
	intercept, dynamic_beta_user, start_vals, dynamic_uv, dynamic_uv_kind, symmetric, mode, family,
	dynamic_rho, dynamic_beta_per_actor, prior, .mc_eval, rvar, cvar, dropped_actors, Y, Xdyad, Xrow,
	Xcol, verbose, caller
) {
	als_start_used <- FALSE
	# a rule-added dynamic intercept keeps the ALS start (its path starts flat at the ALS level)
	dyn_beta_req <- !is.null(dynamic_beta_user) &&
		!(is.logical(dynamic_beta_user) && length(dynamic_beta_user) == 1L && isFALSE(dynamic_beta_user))
	als_start_can <- is.null(start_vals) && isTRUE(dynamic_uv) && dynamic_uv_kind %in% c("ar1", "t") &&
		!isTRUE(symmetric) && !identical(mode, "bipartite") &&
		(family %in% c("normal", "poisson", "binary") && isTRUE(intercept) || identical(family, "ordinal")) &&
		!isTRUE(dynamic_rho) &&
		is.null(dynamic_beta_per_actor) && !dyn_beta_req
	if (als_start_can && !isFALSE(prior[["als_start"]])) {
		als_call <- .mc_eval
		als_call$method <- "als"
		# a "t" chain starts from the AR(1) solution
		als_call$dynamic_uv_kind <- "ar1"
		# moving effects with both margins off run as the fit without them (below), and so does their start
		if (!isTRUE(rvar) && !isTRUE(cvar)) als_call$dynamic_ab <- NULL
		# the start fits every effect, unpooled (the penalised route refuses these switches); the chain
		# applies them
		for (nm in intersect(names(als_call), c("rvar", "cvar", "nvar", "dynamic_beta_pool"))) als_call[[nm]] <- NULL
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
				"bootstrap_type", "multistart", "prior", "period_exposure"
			)
		)) {
			als_call[[nm]] <- NULL
		}
		# the start is the penalised point estimate of the dynamic fast route, asked for on prior
		als_call$prior <- structure(list(), lame_als_estimator = "none")
		# its paths take the gaps of time_index as the sampler's do
		t_als <- .lame_monotonic_seconds()
		# a fit that stops short of its criterion still gives a usable start; the checks below drop unusable ones
		# computed once for all chains of a multi-chain call (.lame_startup_value)
		als_env <- caller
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
		# the start is fitted on covariates measured from their mean in units of their standard deviation
		# (R/design_centre.R): a covariate far from zero would otherwise start the chain with the level of the
		# network carried by its coefficient, and one in large units with a slope the penalty holds at zero.
		# `u_design` holds the means and units in the layout of the coefficients (intercept, row, column, dyadic)
		cen <- .lame_cov_centred(Xdyad, Xrow, Xcol)
		u_design <- .lame_unit(0L, c(0, cen$r$m, cen$c$m, cen$d$m), c(1, cen$r$s, cen$c$s, cen$d$s))
		if (.lame_unit_moved(u_design)) {
			if (identical(als_env, caller)) als_env <- new.env(parent = caller)
			assign(".lame_als_xdyad", cen$d$x, envir = als_env)
			assign(".lame_als_xrow", cen$r$x, envir = als_env)
			assign(".lame_als_xcol", cen$c$x, envir = als_env)
			als_call$Xdyad <- as.name(".lame_als_xdyad")
			als_call$Xrow <- as.name(".lame_als_xrow")
			als_call$Xcol <- as.name(".lame_als_xcol")
		}
		rm(cen)
		als_fit <- .lame_startup_value(
			"als_start",
			als_call,
			function() tryCatch(
				suppressWarnings(suppressMessages(eval(als_call, als_env))),
				lame_als_convergence = function(e) e$fit,
				error = .lame_halt_through(function(e) NULL)
			)
		)
		if (!is.null(als_fit)) {
			sv <- tryCatch(als_start_vals(als_fit), error = .lame_halt_through(function(e) NULL))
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
				# the coefficients of the start, written for the covariates as given
				if (is.numeric(sv[["beta"]]) && length(sv[["beta"]]) == length(u_design$center)) {
					sv[["beta"]] <- .lame_coef_as_given(sv[["beta"]], u_design)
				}
				start_vals <- sv
				als_start_used <- TRUE
				if (isTRUE(verbose)) {
					cli::cli_inform("Dynamic positions start from a dynamic ALS fit ({round(.lame_monotonic_seconds() - t_als, 1)} s).")
				}
			}
		}
		rm(als_call, als_fit)
	}
	list(
		als_start_used = als_start_used, dyn_beta_req = dyn_beta_req, als_start_can = als_start_can,
		start_vals = start_vals
	)
}

# the sampler's run options: the log-likelihood and cutpoint settings, time_index, period_exposure,
# the actor-specific paths, max_seconds and checkpoint_every
.lame_check_run_options <- function(
	log_lik_method, keep_snap_draws, ordinal_cutpoints, family, bip, symmetric, dcor, dynamic_rho,
	save_log_lik, dynamic_beta_pool, time_index, period_exposure, dynamic_beta_per_actor,
	per_actor_identifiability, keep_per_actor, per_actor_covariate_idx, max_seconds, checkpoint_every
) {
	log_lik_method <- .chk_choice(log_lik_method, .lame_arg_choices("log_lik_method"))
	keep_snap_draws <- .chk_choice(keep_snap_draws, .lame_arg_choices("keep_snap_draws"))
	# ordinal cutpoints use either data-induced thresholds or explicit MH updates
	ordinal_cutpoints <- .core_ordinal_cutpoints_family(.chk_choice(ordinal_cutpoints, .lame_arg_choices("ordinal_cutpoints")), family)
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
	dynamic_beta_pool <- .chk_choice(dynamic_beta_pool, .lame_arg_choices("dynamic_beta_pool"))
	# dynamic_beta_pool "none" runs per-block updates; "rho", "sigma" and "both" add a hierarchical pool across blocks
	if (!is.null(time_index)) {
		if (!is.numeric(time_index)) {
			.lame_abort("{.arg time_index} must be numeric.", class = "lame_bad_argument")
		}
		if (any(diff(time_index) <= 0)) {
			.lame_abort("{.arg time_index} must be strictly increasing.")
		}
		# unequal gaps use the joint Gaussian sampler
	}
	if (!is.null(period_exposure)) {
		if (!is.numeric(period_exposure) || any(!is.finite(period_exposure)) ||
				any(period_exposure < 0)) {
			.lame_abort("{.arg period_exposure} must be a non-negative finite numeric vector.")
		}
		if (family != "poisson" && any(period_exposure != 1)) {
			.lame_abort(c(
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
	per_actor_identifiability <- .chk_choice(per_actor_identifiability, .lame_arg_choices("per_actor_identifiability"))
	keep_per_actor <- .chk_choice(keep_per_actor, .lame_arg_choices("keep_per_actor"))
	per_actor_active <- !is.null(dynamic_beta_per_actor)
	if (per_actor_active) {
		if (!is.character(dynamic_beta_per_actor) ||
				!dynamic_beta_per_actor %in% c("row", "col")) {
			.lame_abort("{.arg dynamic_beta_per_actor} must be one of {.val NULL}, {.val row}, or {.val col}.")
		}
		if (isTRUE(symmetric)) .lame_abort("Actor-specific row or column coefficient paths require a directed or bipartite model.")
		if (!is.null(time_index) && any(abs(diff(as.numeric(time_index)) - 1) > 1e-10))
			.lame_abort("Actor-specific coefficient paths currently require unit-spaced periods.")
		if (!is.numeric(per_actor_covariate_idx) || length(per_actor_covariate_idx) != 1L ||
				!is.finite(per_actor_covariate_idx) || per_actor_covariate_idx != floor(per_actor_covariate_idx) ||
				per_actor_covariate_idx < 1L) {
			.lame_abort("{.arg per_actor_covariate_idx} must be a positive integer.")
		}
	}
	# max_seconds and checkpointing
	if (!is.null(max_seconds) && (!is.numeric(max_seconds) || max_seconds <= 0)) {
		.lame_abort("{.arg max_seconds} must be a positive number or {.val Inf}.")
	}
	if (!is.numeric(checkpoint_every) || checkpoint_every <= 0) {
		.lame_abort("{.arg checkpoint_every} must be a positive integer.")
	}
	list(
		log_lik_method = log_lik_method, keep_snap_draws = keep_snap_draws,
		ordinal_cutpoints = ordinal_cutpoints, dynamic_beta_pool = dynamic_beta_pool,
		poisson_exposure_active = poisson_exposure_active,
		per_actor_identifiability = per_actor_identifiability, keep_per_actor = keep_per_actor,
		per_actor_active = per_actor_active
	)
}

# the panel as lists of periods (a 3-D Y and a 4-D Xdyad are split), checked against the family and
# the dynamic terms, with the notices about what the data cannot inform
.lame_check_panel <- function(
	Y, Xdyad, nscan, burn, odens, family, dynamic_uv, dynamic_ab, dynamic_rho, prior,
	.lame_input_prior, bip, R, dcor, symmetric, dynamic_beta
) {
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
		.lame_abort(c(
			"{.arg Y} must be a non-empty list of relational matrices (or a 3D array).",
			"i" = if (is.matrix(Y)) "One network is fitted with {.fn ame}; a panel of one period is {.code list(Y)}."
		), class = "lame_bad_argument")
	}
	obs_y <- unlist(lapply(Y, function(y) y[is.finite(y)]), use.names = FALSE)
	if (length(obs_y) == 0L) {
		.lame_abort("{.arg Y} has no observed (non-missing, finite) values.")
	}
	.core_check_iterations(nscan, burn, odens)
	# poisson responses are non-negative integer counts
	if (family == "poisson") .lame_check_poisson_counts(obs_y)
	# a constant response cannot be fit under any family (as in ame())
	.lame_refuse_constant(obs_y, family)
	# binary threshold via 1*(y>0) (a warning when counts are collapsed); binary-looking normal data
	.core_response_family_notes(obs_y, family)
	.core_burn_note(burn, nscan)
	# AR(1) dynamics need at least two time slices
	if ((isTRUE(dynamic_uv) || isTRUE(dynamic_ab) || isTRUE(dynamic_rho)) && length(Y) < 2L) {
		.lame_abort(c(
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
		# a period with no observed cell carries no rate
		.observed_period <- vapply(Y, function(m) any(!is.na(as.matrix(m))), logical(1))
		.events_per_actor_period <- ifelse(
			.rows_per_period > 0 & .observed_period,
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
		.lame_abort(c(
			"{.arg dynamic_rho} is not available with {.arg dynamic_uv = TRUE}.",
			"i" = "The dynamic position kernel whitens each dyad pair by a single {.code rho}; fit static positions ({.code dynamic_uv = FALSE}) for a period-varying {.code rho}."
		))
	}
	# no dyad observed in both directions in any period: fit as dcor = FALSE, with one notice (R111)
	.rho_no_pairs <- isTRUE(dcor) && !isTRUE(bip) && !isTRUE(symmetric) && .lame_no_cell_pairs(Y)
	if (.rho_no_pairs) {
		dcor <- FALSE
		dynamic_rho <- FALSE
		.lame_inform_rho_no_pairs()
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
			.lame_abort("{.arg dynamic_rho} is for directed unipartite models with {.arg dcor = TRUE}.")
		}
		if (!identical(family, "normal")) {
			.lame_abort("{.arg dynamic_rho} is for {.code family = \"normal\"}.")
		}
	}
	# dynamic_beta needs at least two periods, like the other dynamics
	if (!is.null(dynamic_beta) &&
			!(is.logical(dynamic_beta) && length(dynamic_beta) == 1L && isFALSE(dynamic_beta)) &&
			length(Y) < 2L) {
		.lame_abort(c(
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
	list(
		Y = Y, Xdyad = Xdyad, dynamic_rho = dynamic_rho, .per_actor_period = .per_actor_period,
		.per_actor_total = .per_actor_total, .ab_prior_supplied = .ab_prior_supplied, dcor = dcor,
		.rho_no_pairs = .rho_no_pairs
	)
}

# the prior switches and posterior_opts, checked; posterior_opts defaults to keeping the additive and
# latent draws
.lame_check_prior_opts <- function(
	prior, posterior_opts, periodic_save, out_file, nscan, odens
) {
	.core_prior_switches(prior)
	# posterior_opts: warn on unknown keys and accept save_UV (as in ame()) as an alias for save_UV_draws
	if (!is.null(posterior_opts)) {
		.core_posterior_opts_keys(posterior_opts)
		if (isTRUE(posterior_opts$save_UV)) {
			posterior_opts$save_UV_draws <- TRUE
		}
		if (isTRUE(posterior_opts$save_ab)) {
			thin_ab <- posterior_opts[["thin_ab"]] %||% 1L
			if (!is.numeric(thin_ab) || length(thin_ab) != 1L ||
					!is.finite(thin_ab) || thin_ab < 1 || thin_ab != floor(thin_ab)) {
				.lame_abort("{.code posterior_opts$thin_ab} must be a positive integer.")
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
	.core_periodic_save_check(periodic_save, out_file)
	if (nscan %% odens != 0) { .lame_abort("{.arg nscan} must be a multiple of {.arg odens}.")}
	list(
		posterior_opts = posterior_opts, posterior_opts_default = posterior_opts_default
	)
}

# actors are identified by the row and column names of Y: unnamed slices get generated names, and
# covariates without dimnames take those of Y
.lame_actor_names <- function(
	Y, bip, Xdyad, Xrow, Xcol
) {
	# actors are identified by the row/column names of Y; unnamed matrices get default names,
	# assuming a fixed actor composition
	y_named <- vapply(Y, function(y) {
		!is.null(rownames(y)) || !is.null(colnames(y))
	}, logical(1))
	if (!any(y_named)) {
		# give Y and every covariate array the same default actor names
		# zero-padded, so that the sort by name keeps the order of the input
		nr0 <- nrow(Y[[1]]); nc0 <- ncol(Y[[1]])
		pad_names <- function(prefix, n) sprintf("%s%0*d", prefix, nchar(n), seq_len(n))
		row_names_def <- pad_names(if (bip) "row" else "a", nr0)
		col_names_def <- if (bip) pad_names("col", nc0) else row_names_def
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
		.lame_abort(c(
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
	list(
		Y = Y, Xdyad = Xdyad, Xrow = Xrow, Xcol = Xcol
	)
}

# covariates that are NA throughout, per-period checks of Y, the actor sets and their presence by
# period, and the cells a snap may visit
.lame_actor_sets <- function(
	Xdyad, Xrow, Xcol, Y, bip
) {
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
				.lame_abort(c(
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
			.lame_abort(c(
				"{.arg Y} period {tt} is rectangular ({nrow(Y[[tt]])} x {ncol(Y[[tt]])}) but {.arg mode} = {.val unipartite}.",
				"i" = "Pass {.code mode = \"bipartite\"} for two-mode (rectangular) networks."
			))
		}
		dup <- unique(c(
			rownames(Y[[tt]])[duplicated(rownames(Y[[tt]]))],
			colnames(Y[[tt]])[duplicated(colnames(Y[[tt]]))]
		))
		if (length(dup) > 0L) {
			.lame_abort(c(
				"{.arg Y} period {tt} has duplicated actor name{?s}: {.val {head(dup, 5)}}.",
				"i" = "Actors are aligned by name across periods; every actor needs a unique name."
			))
		}
	}
	# actor sets
	if (bip) {
		row_actor_by_yr <- lapply(Y, rownames)
		colActorByYr <- lapply(Y, colnames)
		rowActorSet <- .lame_sort_names(unique(unlist(row_actor_by_yr)))
		colActorSet <- .lame_sort_names(unique(unlist(colActorByYr)))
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
		actorSet <- .lame_sort_names(unique(unlist(actorByYr)))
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

	c(
		list(),
		.lame_step_set(environment(), c(
			"colActorByYr", "rowActorSet", "colActorSet", "nA", "nB", "n", "actorSet", "actorByYr",
			"snap_eligible_u", "snap_eligible_v"
		))
	)
}

# the save points, the period count and labels, the exposures, whether Y is exactly symmetric,
# and the count sampler's default effects prior
.lame_panel_layout <- function(
	odens, burn, nscan, save_interval, Y, Xdyad, Xrow, Xcol, time_index, period_exposure, bip,
	symmetric, family, prior, R, mode
) {
	# save points
	save_points <- .ame_sweeps_every(odens, burn, nscan + burn)
	save_points <- save_points[round(quantile(1:length(save_points), probs = seq(save_interval, 1, save_interval)))]

	check_format(Y = Y, Xdyad = Xdyad, Xrow = Xrow, Xcol = Xcol)

	N <- length(Y) ; pd_labs <- names(Y)
	# time_index and period_exposure need one entry per period
	.lame_time_index_length(time_index, N)
	if (!is.null(period_exposure) && length(period_exposure) != N) {
		.lame_abort(c(
			"{.arg period_exposure} must have one entry per period.",
			"i" = "{.arg Y} has {N} period{?s}, but {.arg period_exposure} has {length(period_exposure)}."
		), class = "lame_bad_argument")
	}
	period_exposure <- .lame_vector_by_period(period_exposure, pd_labs, "period_exposure")
	if (!is.null(period_exposure)) for (t in which(period_exposure == 0)) {
		observed <- Y[[t]]
		if (!bip) diag(observed) <- NA_real_
		if (any(observed != 0, na.rm = TRUE))
			.lame_abort(c(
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
	list(
		save_points = save_points, Y = Y, N = N, pd_labs = pd_labs, .lame_sym_y = .lame_sym_y,
		prior = prior, period_exposure = period_exposure
	)
}

# the panel as arrays on the full actor set ([actors, actors, periods] and design arrays), with
# missing covariates set to their average after a notice
.lame_panel_arrays <- function(
	bip, rowActorSet, colActorSet, Y, Xdyad, Xrow, Xcol, actorSet, symmetric, nA, nB
) {
	# convert into large array format
	if (bip) {
		arrayObj <- list_to_array_bipartite(rowActorSet, colActorSet, Y, Xdyad, Xrow, Xcol)
	} else {
		arrayObj <- .support_stack_panel(actorSet, actorSet, Y, Xdyad, Xrow, Xcol, bip = FALSE)
	}
	Y <- arrayObj$Y ; Xdyad <- arrayObj$Xdyad ; Xrow <- arrayObj$Xrow
	Xcol <- arrayObj$Xcol ; rm(arrayObj)
	# symmetric = TRUE needs a symmetric Y; a dyad observed in one cell only has that value in both
	if (symmetric && !bip) Y <- .lame_symmetric_y(Y)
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
		# with its covariates at their period's average (.lame_cov_fill), as in the unipartite design builder
		n_na_before <- sum(is.na(Y))
		if (is.array(Xdyad) && length(dim(Xdyad)) == 4L && anyNA(Xdyad)) {
			for (tt in seq_len(dim(Xdyad)[4L])) {
				Xt <- Xdyad[, , , tt, drop = FALSE]
				na_cov <- apply(is.na(Xt), c(1L, 2L), any)
				if (any(na_cov)) {
					Yt <- Y[, , tt]
					Yt[na_cov] <- NA
					Y[, , tt] <- Yt
				}
			}
		}
		if (is.array(Xrow) && length(dim(Xrow)) == 3L && anyNA(Xrow)) Y <- .core_node_na_to_y(Y, Xrow, "row")
		if (is.array(Xcol) && length(dim(Xcol)) == 3L && anyNA(Xcol)) Y <- .core_node_na_to_y(Y, Xcol, "col")
		.lame_inform_cov_na(sum(is.na(Y)) - n_na_before)
		# the averages run over the observed ties, once every missing covariate has left its mark on Y
		seen <- !is.na(Y)
		if (is.array(Xdyad) && length(dim(Xdyad)) == 4L) Xdyad <- .lame_cov_fill(Xdyad, "dyad", seen = seen)
		if (is.array(Xrow) && length(dim(Xrow)) == 3L) Xrow <- .lame_cov_fill(Xrow, "node", seen = apply(seen, c(1L, 3L), sum))
		if (is.array(Xcol) && length(dim(Xcol)) == 3L) Xcol <- .lame_cov_fill(Xcol, "node", seen = apply(seen, c(2L, 3L), sum))
	}
	list(
		Y = Y, Xdyad = Xdyad, Xrow = Xrow, Xcol = Xcol
	)
}

# the g-prior default, the unit of the response, the binary threshold, the observed-cell counts per
# actor, and the latent ranks checked against the actor sets
.lame_units_ranks <- function(
	g, n, bip, dynamic_beta_per_actor, Y, family, symmetric, Xdyad, Xcol, Xrow, rvar, cvar, nvar, R,
	nA, nB, R_row, R_col, dcor, dynamic_uv, dynamic_uv_kind, verbose
) {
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

	if (symmetric && !bip) {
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
		.core_check_rank(get(rr_nm, inherits = FALSE), rr_nm, rmax_of[[rr_nm]])
	}
	# rank dimensions
	if (bip) {
		rp <- .lame_rank_pair(R, R_row, R_col)
		RA <- rp[1L]
		RB <- rp[2L]
		dcor <- FALSE # no dyadic correlation in bipartite
		# the bilinear term U G V' needs both ranks positive
		# (moving positions need both: that call is refused below, without this message)
		if (xor(RA > 0L, RB > 0L) && !isTRUE(dynamic_uv)) {
			cli::cli_inform(c(
				"!" = "Only one of {.arg R_row} ({RA}) / {.arg R_col} ({RB}) is positive.",
				"i" = "The multiplicative term U G V' needs both ranks > 0; it is dropped from this fit.",
				"i" = "Set both {.arg R_row} and {.arg R_col} (or pass {.arg R}) to include latent factors."
			), class = "lame_rank_pair_dropped")
			# the fit has rank 0, as ame() gives it
			RA <- RB <- 0L
			R <- R_row <- R_col <- 0L
		}
	} else {
		.core_refuse_two_mode_ranks(R_row, R_col)
		RA <- RB <- as.integer(R %||% 0L)
	}
	if (isTRUE(dynamic_uv) && !.lame_has_uv_rank(bip, R, RA, RB)) {
		.lame_abort(c(
			"{.arg dynamic_uv = TRUE} requires a positive multiplicative latent rank.",
			"i" = if (bip) {
				"Set positive {.arg R_row} and {.arg R_col} values, or set {.arg R} > 0 for both."
			} else {
				"Set {.arg R} > 0 or disable {.arg dynamic_uv}."
			}
		), class = "lame_bad_argument")
	}
	if (isTRUE(dynamic_uv) && isTRUE(bip) &&
			identical(dynamic_uv_kind, "t")) {
		.lame_abort(c(
			"{.arg dynamic_uv_kind = \"{dynamic_uv_kind}\"} is not available for this bipartite MCMC path.",
			"i" = "Use {.arg dynamic_uv_kind = \"ar1\"} or {.val snap}; the ALS route refuses bipartite t as well."
		), class = "lame_dynamic_uv_kind_unsupported")
	}
	# the symmetric product's unit-variance coordinates do not hold their scale under the scale-mixture
	# transitions
	if (isTRUE(dynamic_uv) && isTRUE(symmetric) && !isTRUE(bip) &&
			identical(dynamic_uv_kind, "t")) {
		.lame_abort(c(
			"{.arg dynamic_uv_kind = \"{dynamic_uv_kind}\"} is not available for symmetric fits on the MCMC path.",
			"i" = "Use {.arg dynamic_uv_kind = \"ar1\"} or {.val snap}, which also follow paths with heavy-tailed steps or resets."
		), class = "lame_dynamic_uv_kind_unsupported")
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
	c(
		list(
			g = g, g_default = g_default, Y = Y, unit_var = unit_var, unit_sd = unit_sd,
			weight_prior_var = weight_prior_var, rail_units = rail_units, symmetric = symmetric,
			g_rail_default = g_rail_default, beta0_var_default = beta0_var_default,
			.lame_row_obs_ab = .lame_row_obs_ab, .lame_col_obs_ab = .lame_col_obs_ab, Xdyad = Xdyad,
			Xcol = Xcol, rvar = rvar, cvar = cvar, R = R, R_row = R_row, R_col = R_col, dcor = dcor
		),
		.lame_step_set(environment(), c(
			"RA", "RB"
		))
	)
}

# the design array X of every period (intercept, dyadic, row and column covariates), with the checks
# of an aliased design, a reciprocity bound and the constant covariates of a data-induced ordinal fit
.lame_design <- function(
	Xrow, n, Xcol, bip, Xdyad, nA, nB, N, intercept, Y, actorSet, symmetric, dynamic_ab, rvar, cvar,
	.lame_sym_y, family, dcor, RA, dynamic_rho, dynamic_beta_per_actor, dynamic_uv,
	dynamic_beta_requested_global, ordinal_cutpoints, g, dynamic_beta = NULL, dynamic_intercept_from_ab = FALSE,
	per_actor_covariate_idx = NULL
) {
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
				dyad_names <- .lame_default_cov_names(n_cov_d, "dyad")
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
		if (!is.null(Xrow) && length(Xrow) > 0) Xlist <- .core_nodal_slices(Xlist, Xrow, "row", N, nA, nB)
		if (!is.null(Xcol) && length(Xcol) > 0) Xlist <- .core_nodal_slices(Xlist, Xcol, "col", N, nA, nB)
	} else {
		# unipartite networks
		pd <- length(Xdyad[, , , 1]) / n^2
	}
	# use the whole observed panel to decide whether the intercept is redundant
	if (bip && isTRUE(intercept) && length(Xlist) > 0L && dim(Xlist[[1L]])[3L] > 1L) {
		covariates <- lapply(Xlist, function(Xt) Xt[, , -1L, drop = FALSE])
		if (.lame_panel_intercept_redundant(covariates, Y)) {
			cli::cli_inform(c(
				"i" = "The covariates are collinear with the intercept across the observed panel.",
				"i" = "The intercept is dropped; the covariates carry the level."
			), class = "lame_intercept_collinear")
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
		xxLong <- design_obj$xxLong
		intercept <- design_obj$intercept ; rm(design_obj)
		.x_slice_sd <- .lame_check_covariate_scale(X)
	} else {
		# bipartite: Xlist was built above
		X <- Xdyad
		.lame_check_covariate_scale(Xlist)
		xxLong <- NULL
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
					.lame_abort(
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
			.lame_reciprocity_refuse(bound, class = "lame_symmetric_y")
		}
	}
	# an exactly symmetric Y under the directed model that passes the bound: say what it is
	if (.lame_sym_y) .lame_inform_symmetric_y(dcor, panel = TRUE)

	# a constant covariate of a data-induced ordinal fit has no level to explain (the cutpoints take
	# the place of the intercept): it is left out, with a message that names it
	if (!bip && is.element(family, c("ordinal")) && identical(ordinal_cutpoints, "data_induced") &&
			!is.null(X) && length(dim(X)) == 4) {
		const <- .lame_ordinal_constant_slices(X, 3L, refuse = isTRUE(symmetric))
		if (any(const)) {
			dropped_covariates <- .lame_dropped_covariates(dimnames(X)[[3L]], const)
			X <- X[, , !const, , drop = FALSE]
			if (is.list(Xlist)) Xlist <- lapply(Xlist, function(x) x[, , !const, drop = FALSE])
			# what was computed from the design before goes with it: its cross products and slice scales
			if (is.list(xxLong)) {
				xxLong <- lapply(xxLong, function(m) if (nrow(m) == length(const)) m[!const, !const, drop = FALSE] else m)
			} else if (length(dim(xxLong)) == 3L && dim(xxLong)[1L] == length(const)) {
				xxLong <- xxLong[!const, !const, , drop = FALSE]
			}
			if (length(.x_slice_sd) == length(const)) .x_slice_sd <- .x_slice_sd[!const]
		}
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

	# covariates with a constant coefficient are measured from their mean over the observed cells in units
	# of their standard deviation there (R/design_centre.R): `x_center` is that mean and `x_scale` that unit
	# (zero and one for the intercept and for a covariate left as given) and `Xlist_given` the design as
	# given, which the fit stores
	x_center <- numeric(p)
	x_scale <- rep(1, p)
	Xlist_given <- NULL
	if (p > 0L && is.list(Xlist) && length(Xlist) > 0L && dim(Xlist[[1L]])[3L] == p) {
		has_int <- isTRUE(intercept)
		nm <- dimnames(Xlist[[1L]])[[3L]]
		if (is.null(nm)) nm <- c(if (has_int) "intercept", .lame_default_cov_names(p - has_int, "dyad"))
		static <- .lame_design_static_cols(
			dynamic_beta, nm, Xrow, Xcol, has_int, isTRUE(symmetric) && !bip, pr, N
		)
		mom <- .lame_design_moments(Xlist, .lame_design_seen(Y, one_mode = !bip))
		moving <- !static
		in_unit <- integer(0)
		if (!is.null(dynamic_beta_per_actor) && length(per_actor_covariate_idx) == 1L && is.finite(per_actor_covariate_idx)) {
			at <- as.integer(has_int) + (if (bip) 0L else pr + pc) + as.integer(per_actor_covariate_idx)
			# the slopes by actor multiply this slice as the sampler holds it: it keeps its zero, and is held in
			# units of its root mean square, which the prior of those slopes is per unit of
			if (at >= 1L && at <= p) { moving[at] <- TRUE; static[at] <- FALSE; in_unit <- at }
		}
		if (has_int) moving[1L] <- static[1L] <- FALSE
		.lame_inform_far_zero(mom, moving)
		level_in <- has_int || (identical(family, "ordinal") && identical(ordinal_cutpoints, "data_induced"))
		# the row and the column slice of a nodal covariate of a symmetric network are one covariate
		tie <- if (isTRUE(symmetric) && !bip && pr > 0L && has_int + 2L * pr <= p) {
			cbind(has_int + seq_len(pr), has_int + pr + seq_len(pr))
		}
		cen <- .lame_design_centre(
			Xlist, .lame_design_seen(Y, one_mode = !bip), cols = static & level_in,
			scaled = static | seq_len(p) %in% in_unit, tie = tie
		)
		if (.lame_unit_moved(cen)) {
			Xlist_given <- Xlist
			x_center <- cen$center
			x_scale <- cen$scale
			Xlist <- cen$x
			if (!bip && length(dim(X)) == 4L && dim(X)[3L] == p) {
				X <- .lame_design_to_unit(X, x_center, x_scale)
				xxLong <- .lame_design_cross(X, Y)
			}
			# a slice in units of its own spread starts its slope as it is (.lame_start_state)
			if (!bip && length(.x_slice_sd) == p) .x_slice_sd[x_scale != 1] <- 1
		}
		rm(cen)
	}
	# a design aliased over the observed panel has coefficients the data cannot separate
	.lame_check_design_rank(Xlist, Y, unit = if (any(x_center != 0) || any(x_scale != 1)) list(center = x_center, scale = x_scale))

	c(
		list(
			pr = pr, pc = pc, intercept = intercept, Y = Y, dynamic_ab = dynamic_ab, g = g,
			x_center = x_center, x_scale = x_scale, Xlist_given = Xlist_given
		),
		.lame_step_set(environment(), c(
			"Xlist", "pd", "X", "xxLong", ".x_slice_sd", "dropped_covariates", "p"
		))
	)
}

# the prior list with its defaults resolved for this call: the effects prior, eta0, the static and
# dynamic position priors, and the dynamic effect and coefficient priors
.lame_prior_resolve <- function(
	prior, Y, family, bip, nA, nB, N, R, symmetric, dynamic_uv, RA, RB, rail_units, dynamic_uv_kind,
	dynamic_ab, rvar, cvar, dynamic_beta_requested_global, unit_sd, Xlist, n
) {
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
				# variance per side (a and b can differ in length in bipartite)
				vscale_ab <- .core_normal_effect_scale(Y, "apply")
			}
			prior$Sab0 <- diag(2) * vscale_ab
		} else if (family == "binary") {
			# the probit-moment scale of ame(), read off the first period with an observed cell
			prior$Sab0 <- diag(2) * .lame_binary_probit_scale(.core_first_observed_period(Y), one_mode = !bip)$vscale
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
		# the first period with an observed cell, as for Sab0
		prior$eta0 <- round(4 * .lame_binary_probit_scale(.core_first_observed_period(Y), one_mode = !bip)$vdfmlt)
	} else if (is.null(prior$eta0) && family %in% "ordinal") {
		# prior degrees of freedom inflated by the inverse Bernoulli information, as for the binary family
		prior$eta0 <- round(4 * .lame_probit_ab_scale(Y)$vdfmlt)
	} else if (is.null(prior$eta0)) {
		prior$eta0 <- .lame_ab_prior_df(nA, nB)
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
				.lame_abort(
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

	c(
		list(
			prior = prior, s2_prior_scale = s2_prior_scale, uv_prior_static = uv_prior_static,
			.dyn_uv_has_rank = .dyn_uv_has_rank
		),
		.lame_step_set(environment(), c(
			"Xlist"
		))
	)
}

# the starting state of the chain (coefficients, effects, positions, variances, latent Z) from start
# values or from the data
.lame_start_state <- function(
	start_vals, nA, nB, p, RA, RB, N, bip, Y, family, Xlist, unit_var, dynamic_ab, dynamic_uv, X,
	rvar, cvar, R, .x_slice_sd, symmetric, unit_sd, dcor, dynamic_rho, loff = NULL, intercept = FALSE
) {
	# starting values for MCMC (without the labels of their source, see .start_vals_plain), every element
	# checked against the model, positions of another rank kept to their leading columns
	start_vals <- .lame_start_vals_model(.start_vals_plain(start_vals), nA, nB, p, RA, RB, N)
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
			unit_var = unit_var,
			loff = loff,
			intercept = intercept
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
			unit_var = unit_var,
			intercept = identical(dimnames(X)[[3]][1L], "intercept"),
			loff = loff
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
			UV0 <- .lame_signed_sym_start(Z, R, unit_sd = unit_sd, canonical_sign = identical(family, "normal"), seen = !is.na(Y))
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
	# cells without an outcome: the coefficients start from the cells that hold one and a missing tie
	# at its predictor (.lame_start_unobserved); a start the call gave is kept
	if (is.null(start_vals[["beta"]]) && is.null(start_vals[["Z"]])) {
		.lame_warn_unobserved_pull(Y, Xlist, one_mode = !bip)
		seen_start <- .lame_start_unobserved(Z, Y, Xlist, one_mode = !bip, a = a, b = b, rvar = rvar, cvar = cvar)
		if (!is.null(seen_start)) {
			beta <- seen_start$beta
			Z <- seen_start$Z
		}
	}
	c(
		list(
			start_vals = start_vals
		),
		.lame_step_set(environment(), c(
			"start_vals_obj", "Z", "beta", "a", "b", "V", "U", "G", "sigma2_a", "sigma2_b", "s2",
			"rho", "Sab"
		))
	)
}

# explicit ordinal cutpoints: Y_int, the 1..K recoded array; alpha, the free cutpoints anchored at
# alpha[1] = 0; tau_prop, the random-walk proposal sd in delta space
.lame_cutpoint_state <- function(
	family, ordinal_cutpoints, bip, Y
) {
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
		ord_lvls <- .core_explicit_levels(Y)
		K_ord <- length(ord_lvls)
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
	c(
		list(
			use_explicit_cutpoints = use_explicit_cutpoints
		),
		.lame_step_set(environment(), c(
			"Y_int", "alpha", "tau_prop", "ord_lvls", "K_ord"
		))
	)
}

# the starting paths and AR(1) parameters of moving additive effects
.lame_dynamic_ab_state <- function(
	dynamic_ab, bip, nA, n, nB, a, b, N, prior, unit_sd, symmetric, rvar, cvar, start_vals_obj,
	intercept, beta, .lame_row_obs_ab, .lame_col_obs_ab
) {
	# dynamic ab parameters
	if (dynamic_ab) {
		n_a <- if (bip) nA else n
		n_b <- if (bip) nB else n
		# a and b as n_a x N and n_b x N matrices; a margin given as a path is kept, one given as levels
		# (or not at all) is spread over the periods
		a_path <- is.matrix(a) && ncol(a) == N
		b_path <- is.matrix(b) && ncol(b) == N
		lev_of <- function(v) if (any(is.finite(v))) mean(v[is.finite(v)]) else 0
		# a start of another size was refused by .lame_start_vals_model()
		if (!a_path) {
			a_mat <- matrix(rep(as.numeric(a), N), nrow = n_a, ncol = N)
			b_mat <- if (b_path) b else matrix(rep(b, N), nrow = n_b, ncol = N)
			# small random variation across time, around the level the starting effects carry: the
			# spread shrinks the differences between the actors, and a level shrunk with them left the
			# later periods off the response
			a_bar <- lev_of(a_mat[, 1L])
			b_bar <- if (b_path) 0 else lev_of(b_mat[, 1L])
			for (t in 2:N) {
				a_mat[, t] <- a_bar + prior$rho_ab_mean * (a_mat[, t - 1] - a_bar) + rnorm(n_a, 0, 0.1 * unit_sd)
				if (!b_path) b_mat[, t] <- b_bar + prior$rho_ab_mean * (b_mat[, t - 1] - b_bar) + rnorm(n_b, 0, 0.1 * unit_sd)
			}
		} else {
			a_mat <- a
			if (b_path) {
				b_mat <- b
			} else if (symmetric) {
				b_mat <- a
			} else {
				b_mat <- matrix(rep(if (length(b) == n_b) as.numeric(b) else numeric(n_b), N), nrow = n_b, ncol = N)
				b_bar <- lev_of(b_mat[, 1L])
				for (t in 2:N) b_mat[, t] <- b_bar + prior$rho_ab_mean * (b_mat[, t - 1] - b_bar) + rnorm(n_b, 0, 0.1 * unit_sd)
			}
		}
		# disabled margins are fixed at zero, including their initial paths
		if (!symmetric) {
			if (!isTRUE(rvar)) { a_mat[] <- 0; a[] <- 0 }
			if (!isTRUE(cvar)) { b_mat[] <- 0; b[] <- 0 }
		}
		# AR(1) parameters
		rho_ab <- start_vals_obj$rho_ab %||% prior$rho_ab_mean %||% 0.8
		sigma_ab <- start_vals_obj$sigma_ab %||% (0.1 * unit_sd)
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

	c(
		list(),
		.lame_step_set(environment(), c(
			"a", "b", "a_mat", "b_mat", "rho_ab", "sigma_ab", "beta", "a_lev", "b_lev"
		))
	)
}

# the starting position paths and AR(1) parameters of moving positions
.lame_dynamic_uv_state <- function(
	.dyn_uv_has_rank, bip, nA, n, nB, RA, R, RB, U, V, N, symmetric, Z, family, prior, start_vals_obj,
	rail_units, dynamic_uv_kind, seen = NULL
) {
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
				# with dyads that hold no outcome the residual is read from the cells that hold one
				# (.lame_sym_start_residual): the start value of a missing tie is not data
				if (!is.null(seen) && identical(dim(seen), dim(Z)) && any(!seen & array(!diag(n_u), dim(seen)))) {
					Zc <- .lame_sym_start_residual(Z, seen) %||% Zc
				}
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
		rho_uv <- start_vals_obj$rho_uv %||% prior$rho_uv_mean %||% 0.9
		# the coordinate innovation sd carries the unit of the coordinates (rail_units$uv)
		sigma_uv <- start_vals_obj$sigma_uv %||% (0.1 * rail_units$uv)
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

	c(
		list(),
		.lame_step_set(environment(), c(
			"n_u", "n_v", "R_u", "R_v", "U", "V", "U_cube", "V_cube", "L_dyn", "L_SUM", "L_N",
			"rho_uv", "sigma_uv", "pi_snap"
		))
	)
}

# the starting state of the actor-specific slopes
.lame_per_actor_state <- function(
	per_actor_active, unit_var, prior, per_actor_covariate_idx, pd, intercept, bip, pr, pc, Xlist, Y,
	dynamic_beta_per_actor, nA, n, nB, N, nscan, odens, keep_per_actor
) {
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
				.lame_abort("{.code prior${nm}} must be a finite positive number.")
		}
		if (per_actor_covariate_idx > pd) .lame_abort("{.arg per_actor_covariate_idx} exceeds the number of dyadic covariates.")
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
	c(
		list(
			prior = prior, keep_per_actor = keep_per_actor
		),
		.lame_step_set(environment(), c(
			"per_actor_design_idx", "per_actor_X", "per_actor_offset_sum", "n_actors_init",
			"theta_actor", "theta_actor_prev", "rho_actor", "sigma_actor_sq", "THETA_ACTOR",
			"theta_actor_mean", "theta_actor_m2", "theta_actor_n_obs", "RHO_ACTOR", "SIGMA_ACTOR"
		))
	)
}

# the per-draw stores of the fit: coefficients, variances, cutpoints, dynamic parameters, the
# forecast states and the optional additive and latent draws
.lame_draw_stores <- function(
	bip, Xlist, n_keep, X, pr, symmetric, use_explicit_cutpoints, K_ord, nscan, odens, dynamic_ab,
	dynamic_uv, intercept, R, RA, RB, .dyn_uv_has_rank, rvar, cvar, family, ordinal_cutpoints, N,
	posterior_opts, nA, n, nB, per_actor_active, n_actors_init, posterior_opts_default, n_u, R_u, n_v,
	R_v, dynamic_uv_kind
) {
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

	c(
		list(
			VC = VC, UV_MEAN = UV_MEAN, A_SAMPLES = A_SAMPLES, B_SAMPLES = B_SAMPLES,
			A_LEVEL_SAMPLES = A_LEVEL_SAMPLES, B_LEVEL_SAMPLES = B_LEVEL_SAMPLES,
			ab_draw_index = ab_draw_index, posterior_opts = posterior_opts, FC_STATE = FC_STATE,
			U_DRAWS = U_DRAWS, V_DRAWS = V_DRAWS, U_SAMPLES = U_SAMPLES, V_SAMPLES = V_SAMPLES,
			G_SAMPLES = G_SAMPLES
		),
		.lame_step_set(environment(), c(
			"BETA", "ALPHA", "RHO_AB", "SIGMA_AB", "RHO_UV", "SIGMA_UV", "thin_ab", "PI_SNAP"
		))
	)
}

# coefficient names of a symmetric fit from its design-slice names `bnames`: the intercept, one
# <v>_node name per nodal covariate (row slices `rb`; the column copies `cb` are dropped), then the
# dyadic slices
.lame_sym_beta_names <- function(bnames, intercept, rb, cb) {
	# build the exclude index explicitly: `-c(0, integer(0))` would silently empty the vector
	excl_idx <- c(if (intercept) 1L else integer(0), rb, cb)
	bni <- if (intercept) bnames[1L] else character(0)
	bnn <- if (length(rb) > 0L) .lame_node_name(bnames[rb]) else character(0)
	bnd <- if (length(excl_idx) > 0L) bnames[-excl_idx] else bnames
	c(bni, bnn, bnd)
}

# the running sums of the fit (positions, effects, predictions, snap indicators), the GOF array and
# the parameter names
.lame_summary_stores <- function(
	bip, RA, RB, R, keep_snap_draws, dynamic_uv, dynamic_uv_kind, nA, n, N, nB, n_keep, symmetric, U,
	V, rowActorSet, colActorSet, Y, family, VC, Xlist, BETA, intercept, X, pr
) {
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
		uv_dims <- if (bip) c(nA, nB, RA, RB) else c(n, n, R_eff, R_eff)
		UVPS <- array(0, dim = c(uv_dims[1L], uv_dims[2L], N))
		U_SUM <- U_SUM_SQ <- array(0, dim = c(uv_dims[1L], uv_dims[3L], N))
		V_SUM <- V_SUM_SQ <- array(0, dim = c(uv_dims[2L], uv_dims[4L], N))
		rm(uv_dims)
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
	# GOF storage: the unipartite statistics, or for a bipartite panel actor heterogeneity and
	# family-appropriate rectangle dependence
	gof_names <- if (!bip) c("sd.rowmean", "sd.colmean", "dyad.dep", "cycle.dep", "trans.dep") else .lame_bipartite_gof_names(family)
	GOF <- array(NA, dim = c(length(gof_names), N, n_keep + 1))
	dimnames(GOF)[[1]] <- gof_names
	if (!is.null(dimnames(Y)[[3]])) { dimnames(GOF)[[2]] <- dimnames(Y)[[3]] }
	dimnames(GOF)[[3]] <- c('obs', seq_len(n_keep))
	GOF[, , 1] <- if (!bip) apply(Y, 3, gof_stats, mode = "unipartite") else apply(Y, 3, gof_stats_bipartite, warn_square = FALSE, family = family)
	rm(gof_names)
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
						c("intercept", .lame_default_cov_names(n_extra, "dyad"))
					} else if (intercept) {
						"intercept"
					} else {
						.lame_default_cov_names(nc, "dyad")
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
		rb <- intercept + seq(1, pr, length.out = pr) ; cb <- intercept + pr + seq(1, pr, length.out = pr)
		colnames(BETA) <- .lame_sym_beta_names(dimnames(X)[[3]], intercept, rb, cb)
	}

	c(
		list(
			R_eff = R_eff, DELTA_SUM = DELTA_SUM, DELTA_SUM_V = DELTA_SUM_V, DELTA_COUNT = DELTA_COUNT,
			DELTA_COUNT_V = DELTA_COUNT_V, SNAP_DRAWS = SNAP_DRAWS, SNAP_DRAWS_V = SNAP_DRAWS_V,
			SNAP_DRAWS_MODE = SNAP_DRAWS_MODE, YPS = YPS, GOF = GOF, VC = VC
		),
		.lame_step_set(environment(), c(
			"UVPS", "U_SUM", "U_SUM_SQ", "V_SUM", "V_SUM_SQ", "U", "V", "APS", "BPS", "APS2",
			"BPS2", "BETA", "rb", "cb"
		))
	)
}

# moving coefficients: the parsed dynamic_beta, its state and the design caches the path sampler
# needs; with dynamic_beta = FALSE every branch falls through to the static path
.lame_dynamic_beta_setup <- function(
	dynamic_beta, BETA, Xrow, Xcol, intercept, symmetric, N, family, dynamic_intercept_from_ab, X, rb,
	pr, cb, n, Xlist, nA, nB, bip, g, g_default, prior, xxLong, dynamic_beta_kind,
	dynamic_beta_kind_intercept, dynamic_beta_pool, beta0_var_default, beta, nscan, odens, pd_labs, Y = NULL
) {
	# dynamic_beta: parse, initialise state and build the design caches the FFBS sampler needs;
	# with dynamic_beta = FALSE every branch falls through to the static path
	beta_dyn_labels <- .lame_coef_blocks(colnames(BETA), Xrow, Xcol, intercept, symmetric)
	beta_dyn <- parse_dynamic_beta(
		dynamic_beta = dynamic_beta,
		coef_names = colnames(BETA),
		coef_block = beta_dyn_labels,
		Tn = N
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
			# the prior scales read the cells that hold an outcome (.lame_prior_cross)
			gone <- if (is.null(Y)) integer(0) else .lame_cells_without_outcome(.lame_period_cells(Y, t), one_mode = !bip)
			XtX_per_t[[t]] <- crossprod(Xmat)
			n_dyads_per_t[[t]] <- n_long
			if (length(gone) && length(gone) < n_long) {
				XtX_per_t[[t]] <- crossprod(Xmat[-gone, , drop = FALSE])
				n_dyads_per_t[[t]] <- n_long - length(gone)
			}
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
		panel_P <- if (!bip) .lame_replicated_prior(xxLong, as.numeric(g[1L]), dim(xxLong)[1L], N, empty = .lame_rho_empty_periods(Y))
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
	c(
		list(
			beta_dyn = beta_dyn, beta_dyn_fit = beta_dyn_fit, beta_to_store = beta_to_store, g = g
		),
		.lame_step_set(environment(), c(
			"BETA", "XtX_per_t", "n_dyads_per_t", "panel_P", "static_P0", "Lambda_full",
			"rho_beta_by_group", "beta_kind_by_group", "rw1_group", "n_ar1_groups",
			"sigma_beta_by_group", "pool_rho_mu", "pool_rho_tau", "group_id", "rho_by_coef",
			"sigma_by_coef", "beta0_mean", "beta0_var", "beta0_cov", "beta_dyn_path",
			"beta_static", "beta_ar1", "beta_centred", "beta_mu", "beta_mu_g", "beta_mu_v0",
			"RHO_BETA", "SIGMA_BETA", "mu_store_cols", "MU_BETA"
		))
	)
}

# the per-unit default g of a bipartite slope, the per-period dyadic correlations, and the storage of
# the pointwise log-likelihood
.lame_loglik_setup <- function(
	g, g_default, bip, beta_dyn, Xlist, intercept, dynamic_rho, nscan, odens, N, pd_labs,
	save_log_lik, Y, symmetric, n_keep, log_lik_path, log_lik_chunk_size
) {
	# per-unit default g of a bipartite slope: g over the mean square of its design column
	if (g_default && bip && !isTRUE(beta_dyn$any) && length(Xlist) > 0L) {
		# over the cells that hold an outcome
		seen <- lapply(seq_along(Xlist), function(t) !is.na(.lame_period_cells(Y, t)))
		ok <- all(vapply(seq_along(Xlist), function(t) identical(dim(seen[[t]]), dim(Xlist[[t]])[1:2]) && any(seen[[t]]), logical(1)))
		n_cells <- if (ok) sum(vapply(seen, sum, numeric(1))) else sum(vapply(Xlist, function(x) prod(dim(x)[1:2]), numeric(1)))
		for (k in setdiff(seq_along(g), if (intercept) 1L else integer(0))) {
			ms_k <- sum(vapply(seq_along(Xlist), function(t) {
				x <- Xlist[[t]][, , k]
				sum((if (ok) x[seen[[t]]] else x)^2, na.rm = TRUE)
			}, numeric(1))) / max(n_cells, 1)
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

	c(
		list(
			g = g
		),
		.lame_step_set(environment(), c(
			"RHO", "VE", "obs_idx", "n_obs_total", "n_stored", "LOG_LIK", "LOG_LIK_CONNS",
			"LOG_LIK_META", "n_chunks", "chunk_starts", "chunk_ends"
		))
	)
}

# the layout a checkpoint records, which a continuation must match
.lame_checkpoint_layout_of <- function(
	family, mode, symmetric, Y, R, intercept, rvar, cvar, dynamic_ab, dynamic_uv, dynamic_uv_kind,
	dynamic_rho, beta_dyn_fit, dynamic_beta_kind, dynamic_beta_pool, dynamic_beta_per_actor,
	ordinal_cutpoints, dynamic_beta_kind_intercept, rw1_group, beta_kind_by_group, per_actor_active
) {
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
	list(
		checkpoint_layout = checkpoint_layout
	)
}

# the gauge and scale moves the sampler makes (prior$uv_split_move, prior$ordinal_scale_move,
# prior$binary_scale_move), and the refusal of a prior entry the model does not read
.lame_move_switches <- function(
	prior, bip, symmetric, R, dynamic_uv, .dyn_uv_has_rank, uv_prior_static, RA, RB, dynamic_uv_kind,
	family, dynamic_rho, .lame_prior_carried, .lame_input_prior, rvar, cvar, dynamic_ab,
	beta_kind_by_group, per_actor_active, als_start_can
) {
	# gauge draws of the positions (scale split of U and V, factors against eigen-weights, paths);
	# prior$uv_split_move = FALSE switches them off
	uv_split_has <- c(
		static = !bip && !symmetric && R > 0L && !isTRUE(dynamic_uv) && !isTRUE(.dyn_uv_has_rank) && !is.null(uv_prior_static),
		sym = !bip && symmetric && R > 0L && !isTRUE(dynamic_uv) && !isTRUE(.dyn_uv_has_rank),
		dyn = !symmetric && isTRUE(dynamic_uv) && (bip && RA > 0 && RB > 0 || !bip && R > 0),
		symdyn = symmetric && !bip && isTRUE(dynamic_uv) && R > 0L && dynamic_uv_kind %in% c("ar1", "snap")
	)
	uv_split_asked <- !identical(prior[["uv_split_move"]], FALSE)
	uv_split_on <- uv_split_has[["static"]] && uv_split_asked
	uv_split_sym_on <- uv_split_has[["sym"]] && uv_split_asked
	uv_split_dyn_on <- uv_split_has[["dyn"]] && uv_split_asked
	uv_split_symdyn_on <- uv_split_has[["symdyn"]] && uv_split_asked
	uv_split_stats <- c(visits = 0, moved = 0)
	# exact scale draws of the rank-likelihood latent state, whole and per period;
	# prior$ordinal_scale_move = FALSE switches them off
	osm_on <- identical(family, "ordinal") && !identical(prior[["ordinal_scale_move"]], FALSE)
	osm_stats <- c(visits = 0, orbit_moved = 0)
	# exact scale draw of a binary probit predictor with the latent array integrated out;
	# controlled by prior$binary_scale_move and prior$binary_scale_every
	bso_on <- identical(family, "binary") && !isTRUE(dynamic_rho) && !identical(prior[["binary_scale_move"]], FALSE)
	bso_stats <- c(visits = 0, evals = 0, moved = 0)
	if (bso_on) bso_every <- max(1L, as.integer(prior[["binary_scale_every"]] %||% 5L))
	# an entry of the prior list the model does not read is refused, never taken and ignored
	if (!.lame_prior_carried) .core_prior_unused(.lame_input_prior, list(
		additive = isTRUE(rvar) || isTRUE(cvar),
		noise = family %in% c("normal", "poisson"),
		sparse_start = !isTRUE(dynamic_ab) && !symmetric && !bip,
		dynamic_uv = isTRUE(.dyn_uv_has_rank),
		uv_variance = isTRUE(.dyn_uv_has_rank) && !symmetric,
		snap = isTRUE(.dyn_uv_has_rank) && identical(dynamic_uv_kind, "snap"),
		t_kind = isTRUE(.dyn_uv_has_rank) && identical(dynamic_uv_kind, "t"),
		interaction = bip && RA > 0 && RB > 0,
		dynamic_ab = isTRUE(dynamic_ab),
		moving_coef = length(beta_kind_by_group) > 0L,
		ar1_coef = any(beta_kind_by_group == "ar1"),
		matern_coef = any(beta_kind_by_group == "matern32"),
		per_actor = isTRUE(per_actor_active),
		split_move = any(uv_split_has),
		binary_move = identical(family, "binary") && !isTRUE(dynamic_rho),
		ordinal_move = identical(family, "ordinal"),
		als_start = isTRUE(als_start_can)
	))
	c(
		list(
			uv_split_on = uv_split_on, uv_split_sym_on = uv_split_sym_on, uv_split_dyn_on = uv_split_dyn_on,
			uv_split_symdyn_on = uv_split_symdyn_on, uv_split_stats = uv_split_stats, osm_on = osm_on,
			osm_stats = osm_stats, bso_on = bso_on, bso_stats = bso_stats
		),
		.lame_step_set(environment(), c(
			"bso_every"
		))
	)
}

# the starting AR(1) parameters and coordinates inside the joint prior support (the stationary-variance
# caps, prior$sigma_uv_max, prior$uv_max_abs); a resumed state must already lie inside it
.lame_start_support <- function(
	prior, family, s2, dynamic_ab, rho_ab, sigma_ab, checkpoint_start, .dyn_uv_has_rank, L_dyn,
	rho_uv, sigma_uv, symmetric, U_cube, V_cube, N, n, R, U, V
) {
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
		.lame_abort(
			"The stationary-variance cap excludes the symmetric unit-variance position model at its starting residual scale.", call = NULL
		)
	}
	# symmetric: prior$sigma_uv_max caps the innovation sd sqrt(1 - rho_uv^2), bounding |rho_uv| below;
	# a fresh chain starts inside that bound, a resumed one must already lie inside it
	if (.dyn_uv_has_rank && !is.null(L_dyn) && is.finite(prior$sigma_uv_max %||% Inf)) {
		rho_min <- sqrt(max(0, 1 - prior$sigma_uv_max^2))
		if (rho_min >= 0.99) .lame_abort(
			c(
				"{.code prior$sigma_uv_max = {prior$sigma_uv_max}} leaves no persistence for a symmetric fit.",
				"i" = "Its paths have unit variance, so their innovation sd is {.code sqrt(1 - rho_uv^2)}, at least 0.141 with {.code |rho_uv| <= 0.99}."
			),
			call = NULL
		)
		if (abs(rho_uv) < rho_min) {
			if (!is.null(checkpoint_start)) .lame_abort(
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
				if (!is.null(checkpoint_start)) .lame_abort(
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
	c(
		list(),
		.lame_step_set(environment(), c(
			"rho_ab", "sigma_ab", "rho_uv", "sigma_uv", "U_cube", "V_cube", "U", "V"
		))
	)
}
