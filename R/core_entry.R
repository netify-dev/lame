# entry steps that the sampler entry points ame() and lame() and the cross-sectional samplers
# ame_unipartite() and ame_bipartite() share, one copy each

#' Restore the global random-number stream on exit of a fit
#'
#' @param had_seed whether `.Random.seed` existed when the fit started
#' @param old_seed its value then
#' @keywords internal
#' @noRd
.core_seed_restore <- function(had_seed, old_seed) {
	if (had_seed) {
		assign(".Random.seed", old_seed, envir = globalenv())
	} else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
		rm(".Random.seed", envir = globalenv())
	}
}

#' The network as the fits read it
#'
#' The data forms of every route (R/entry_data.R); a logical network (TRUE / FALSE ties) is read as
#' 1 / 0, and as binary when family is not given; unnamed actors take the default names of every
#' route (a01, ...; row01, ... and col01, ...).
#' @return list of Y, Xdyad, Xrow, Xcol and `logical` (TRUE when the family is to be read as binary)
#' @keywords internal
#' @noRd
.core_entry_network <- function(Y, Xdyad, Xrow, Xcol, family, family_missing, mode, panel, xdyad_name = NULL,
		start_vals = NULL, call = parent.frame()) {
	force(family_missing)
	# the default names of the chain the call starts from, for the length of the entry point's call
	.core_names_as_begun(start_vals, envir = call)
	forms <- .lame_entry_forms(Y, Xdyad, Xrow, Xcol, panel = panel, xdyad_name = xdyad_name, family = family, bip = .lame_mode_bip(mode),
		call = call)
	Y <- forms$Y; Xdyad <- forms$Xdyad; Xrow <- forms$Xrow; Xcol <- forms$Xcol
	rm(forms)
	logical_y <- family_missing && .lame_logical_binary(Y)
	Y <- .lame_logical_numeric(Y)
	if (!inherits(Y, "netify")) {
		named <- .lame_name_network(Y, Xdyad, Xrow, Xcol, identical(mode[1L], "bipartite"))
		Y <- named$Y; Xdyad <- named$Xdyad; Xrow <- named$Xrow; Xcol <- named$Xcol
	}
	list(Y = Y, Xdyad = Xdyad, Xrow = Xrow, Xcol = Xcol, logical = logical_y)
}

#' A netify network read into the entry point's frame
#'
#' Runs .lame_prepare_netify_input() and, when the input was converted, assigns Y, the covariates,
#' mode, family and symmetric in `env`.
#' @return TRUE when the input was a netify object (invisibly)
#' @keywords internal
#' @noRd
.core_netify_input <- function(env, Y, Xdyad, Xrow, Xcol, mode, family, mode_missing, family_missing, symmetric,
		symmetric_missing, longitudinal, caller, method) {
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
		longitudinal = longitudinal,
		caller = caller,
		fit_method = if (identical(method[1L], "als")) "als" else "gibbs"
	)
	if (isTRUE(netify_input$converted)) {
		for (nm in c("Y", "Xdyad", "Xrow", "Xcol", "mode", "family", "symmetric")) {
			assign(nm, netify_input[[nm]], envir = env)
		}
	}
	invisible(isTRUE(netify_input$converted))
}

#' Explicit cutpoints asked for on a family that has none: one warning, data-induced kept
#' @keywords internal
#' @noRd
.core_ordinal_cutpoints_family <- function(ordinal_cutpoints, family) {
	if (identical(ordinal_cutpoints, "explicit") && family != "ordinal") {
		cli::cli_warn(c(
			"{.arg ordinal_cutpoints} = {.val explicit} only takes effect when {.code family = \"ordinal\"}.",
			"i" = "Argument ignored for {.code family = \"{family}\"}."
		))
		ordinal_cutpoints <- "data_induced"
	}
	ordinal_cutpoints
}

#' The arguments of ame() and lame() that their fast route takes (the static route of lame(); its
#' dynamic route passes its own list on to lame_dynamic_als()). `model.name` is a label of the fit
#' @keywords internal
#' @noRd
.core_als_forwarded_ame <- c(
	"Y", "Xdyad", "Xrow", "Xcol", "R", "R_row", "R_col", "family", "mode", "symmetric", "rvar", "cvar", "nvar",
	"bootstrap", "bootstrap_type", "bootstrap_block_length", "bootstrap_seed", "multistart", "dcor",
	"verbose", "seed", "method", "intercept", "prior", "model.name"
)
.core_als_forwarded_lame <- c(
	.core_als_forwarded_ame,
	# refused when they change the model (.core_als_refuse_model_args())
	"period_exposure", "dynamic_beta_per_actor",
	"als_stability", "als_max_iter", "als_tol", "als_lowrank_method", "als_linear_solver",
	# the dynamic flags choose between the static and dynamic fast routes
	"dynamic_uv", "dynamic_ab", "dynamic_rho", "dynamic_beta", "dynamic_beta_kind", "dynamic_uv_kind"
)

#' Every other argument of ame() and lame() is in one of two lists (decision R110a). Settings of the
#' sampler: the length of its chains and how they are run, what it stores and prints, and where it
#' starts. Given with method = "als" they get the notice of .core_als_ignored_note(): the fast fit does
#' not depend on them
#' @keywords internal
#' @noRd
.core_als_sampler_settings <- c(
	# length and running of the chains
	"nscan", "burn", "odens", "chains", "cores", "sampler", "use_sparse_matrices", "max_seconds",
	# storage
	"periodic_save", "out_file", "save_interval", "checkpoint_path", "checkpoint_every", "resume_from",
	"freeze_call", "save_log_lik", "log_lik_method", "log_lik_path", "log_lik_chunk_size", "posterior_opts",
	"keep_snap_draws", "keep_per_actor", "gof", "custom_gof",
	# printing
	"plot",
	# starting values
	"start_vals"
)

#' Parts of the model: refused with class "lame_als_model_argument" (.core_als_refuse_model_args()) when
#' given with a value that changes the model the sampler fits. `g`, the prior scale of the coefficients,
#' always does (.core_als_g_asked()); the cutpoints of an ordinal model and the settings of per-actor
#' coefficients change only a model the fast route refuses as a whole (the ordinal family,
#' dynamic_beta_per_actor), and the pooling and time spacing of moving coefficients only a model of the
#' dynamic route, which takes them
#' @keywords internal
#' @noRd
.core_als_model_parts <- c(
	"g", "ordinal_cutpoints", "per_actor_covariate_idx", "per_actor_identifiability", "dynamic_beta_pool", "time_index"
)

#' TRUE (named g) when the call gave a prior scale `g` of the coefficients other than the default NA
#' @keywords internal
#' @noRd
.core_als_g_asked <- function(g, given) {
	c(g = isTRUE(given) && !(length(g) == 1L && is.na(g)))
}

#' The one message that names the sampler arguments a fast-route call ignores: the settings of the sampler
#' (.core_als_sampler_settings) among the arguments given that the route does not take
#' @param fn the entry point's name
#' @keywords internal
#' @noRd
.core_als_ignored_args <- function(user_args, forwarded, fn) {
	.core_als_ignored_note(intersect(setdiff(user_args, forwarded), .core_als_sampler_settings), fn)
}

#' The notice itself: `dropped` are settings of the sampler (its length, storage, starting values),
#' which leave the model of the fast fit as it was asked for
#' @keywords internal
#' @noRd
.core_als_ignored_note <- function(dropped, fn) {
	if (length(dropped) > 0L) {
		cli::cli_inform(c(
			"{cli::qty(length(dropped))}{.fn {fn}} {.arg method} = {.val als}: {.arg {dropped}} {?is a setting/are settings} of the sampler and {?is/are} not used.",
			"i" = "{cli::qty(length(dropped))}The fast fit does not depend on {?it/them}. Use {.code method = \"mcmc\"} (the default) if you need {?it/them}."
		), class = "lame_als_ignored_args")
	}
	invisible(NULL)
}

#' The notice of a static fast fit of a two-mode product with ranks `rr` and `rc`: U G V' has rank at
#' most min(rr, rc), the rank the fast fit takes
#' @keywords internal
#' @noRd
.core_als_rank_pair_note <- function(rr, rc) {
	cli::cli_inform(c("i" = "{.arg R_row} = {rr} and {.arg R_col} = {rc}: the product {.code U G V'} has rank at most {min(rr, rc)}, the rank of the fast fit."), class = "lame_als_rank_pair")
}

#' Arguments that change the model and that a fast route does not fit are refused, never dropped with a
#' notice (decision R97): the fit would be of another model than the one asked for. `asked`: named
#' logical, TRUE for each such argument the call sets to a value that changes the model; `route`: the
#' route's name in the message; `call`, the frame of the entry point the refusal names
#' @keywords internal
#' @noRd
.core_als_refuse_model_args <- function(asked, fn, route = "the fast route", call = parent.frame()) {
	bad <- names(asked)[asked]
	if (!length(bad)) return(invisible(NULL))
	.lame_abort(c(
		"{cli::qty(length(bad))}{.fn {fn}} with {.code method = \"als\"}: {route} does not fit the model that {.arg {bad}} ask{?s/} for.",
		"i" = "{cli::qty(length(bad))}Use {.code method = \"mcmc\"} (the default) for that model, or leave {.arg {bad}} at {?its/their} default{?/s} for the fast fit."
	), class = "lame_als_model_argument", call = call)
}

#' The static fast route always fits the additive actor effects: TRUE for each switch that turns one off
#' (an undirected model has one effect, switched by `nvar`; the others by `rvar` and `cvar`)
#' @keywords internal
#' @noRd
.core_als_effects_off <- function(rvar, cvar, nvar, symmetric) {
	sym <- isTRUE(symmetric)
	c(rvar = !sym && isFALSE(rvar), cvar = !sym && isFALSE(cvar), nvar = sym && isFALSE(nvar))
}

#' posterior_opts must be a list; unknown keys warn
#' @keywords internal
#' @noRd
.core_posterior_opts_keys <- function(posterior_opts, call = parent.frame()) {
	if (!is.list(posterior_opts)) {
		.lame_abort(c(
			"{.arg posterior_opts} must be a list.",
			"i" = "Build it with {.fn posterior_options}, e.g. {.code posterior_opts = posterior_options(save_UV = TRUE)}."
		), call = call)
	}
	known_posterior_opts <- c(
		"save_UV", "save_UV_draws", "save_ab",
		"thin_UV", "thin_ab"
	)
	# a switch is TRUE or FALSE, as posterior_options() checks it: another value would store nothing without a word
	for (k in intersect(c("save_UV", "save_UV_draws", "save_ab"), names(posterior_opts))) {
		v <- posterior_opts[[k]]
		if (!is.null(v) && !(is.logical(v) && length(v) == 1L && !is.na(v))) .lame_abort(c(
			"{.code posterior_opts${k}} must be {.code TRUE} or {.code FALSE}.",
			"i" = "Build the list with {.fn posterior_options}."
		), class = "lame_bad_argument", call = call)
	}
	bad_opts <- setdiff(names(posterior_opts), known_posterior_opts)
	if (length(bad_opts) > 0L) {
		cli::cli_warn(c(
			"Unknown {.arg posterior_opts} list element{?s}: {.val {bad_opts}}.",
			"i" = "Recognised names: {.val {known_posterior_opts}}."
		))
	}
	invisible(NULL)
}

#' The family, with the short amen spellings as aliases (announced once per session)
#' @return the family; an unrecognised one stops
#' @keywords internal
#' @noRd
.core_family_alias <- function(family, call = parent.frame()) {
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
			), class = "lame_family_alias")
			.lame_state$family_alias_msg_shown <- TRUE
		}
		family <- new_family
	}
	if (length(family) != 1L || !is.character(family) ||
			!family %in% valid_families) {
		.lame_abort(c(
			"{.arg family} = {.val {family}} is not a recognised family.",
			"i" = "Choose one of: {.val {valid_families}}."
		), class = "lame_bad_argument", call = call)
	}
	family
}

#' nscan, burn and odens of a sampler call
#' @keywords internal
#' @noRd
.core_check_iterations <- function(nscan, burn, odens, call = parent.frame()) {
	if (length(nscan) != 1L || anyNA(nscan) || nscan < 1L) {
		.lame_abort("{.arg nscan} must be a positive integer (post-burn-in iterations).", call = call)
	}
	if (length(burn) != 1L || anyNA(burn) || burn < 0L) {
		.lame_abort("{.arg burn} must be a non-negative integer.", call = call)
	}
	if (length(odens) != 1L || anyNA(odens) || odens < 1L || odens > nscan) {
		.lame_abort(c(
			"{.arg odens} must be a positive integer no greater than {.arg nscan} = {nscan}.",
			"i" = "Otherwise no posterior draws would be stored."
		), class = "lame_bad_argument", call = call)
	}
	invisible(NULL)
}

#' Notes on the observed responses: a binary family thresholds values other than 0 / 1 at zero
#' (warning); 0 / 1 values under the normal family are pointed at the binary family (note)
#' @keywords internal
#' @noRd
.core_response_family_notes <- function(obs_y, family) {
	if (family %in% "binary") {
		uy <- unique(obs_y)
		if (any(!uy %in% c(0, 1))) {
			cli::cli_warn(c(
				"{.arg family} = {.val {family}} but {.arg Y} contains values other than 0/1.",
				"i" = "{.arg Y} will be thresholded to {.code 1 * (Y > 0)}; if you meant counts, use {.val poisson}, or {.val ordinal}/{.val normal} as appropriate."
			), class = c("lame_binary_thresholded", "lame_als_thresholded"))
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
	invisible(NULL)
}

#' A burn-in longer than the stored run warns
#' @keywords internal
#' @noRd
.core_burn_note <- function(burn, nscan) {
	if (burn > nscan) {
		cli::cli_warn(c(
			"{.arg burn} = {burn} is greater than {.arg nscan} = {nscan}.",
			"i" = "Most iterations will be discarded; consider {.arg burn} <= {.arg nscan}."
		))
	}
	invisible(NULL)
}

# a continuation (lame_resume() of a fit or of a checkpoint, a later block of a chain) carries the
# prior of the call it continues. That call was judged when it was made, by the release that made
# it: a name it was allowed to carry is not judged again, so a fit of an earlier release continues
.core_prior_carried <- function(prior) {
	!is.null(attr(prior, "lame_checkpoint_input_prior", exact = TRUE)) || isTRUE(attr(prior, "lame_prior_carried", exact = TRUE))
}

#' Unknown prior-list keys (a typo, or a switch an earlier version had) are refused: a prior that is
#' not read is not the prior the fit was asked for
#' @param fn the entry point's name
#' @keywords internal
#' @noRd
.core_prior_unknown_keys <- function(prior, known_prior, fn) {
	bad <- setdiff(names(prior), known_prior)
	if (length(bad) > 0L) {
		.lame_abort(c(
			"Unknown {.arg prior} list element{?s}: {.val {bad}}.",
			"i" = "Recognised names: {.val {known_prior}}.",
			"i" = if ("g" %in% bad) "{.code g} is a top-level argument to {.fn {fn}}, not a {.arg prior} entry." else "Remove {cli::qty(length(bad))}{?it/them} from {.arg prior}."
		), class = "lame_prior_unknown", call = NULL)
	}
	invisible(NULL)
}

# requests only the fast route carries out, given to the sampler: a bootstrap, several starts, stability
# refits. The sampler does none of them, so the call is refused, where the fast route names the settings of
# the sampler it does not use (decision R110a). A choice left at its default arrives as the vector of its
# choices
.core_mcmc_refuse_fast_requests <- function(bootstrap = 0L, bootstrap_type = "parametric", bootstrap_block_length = 1L,
		bootstrap_seed = NULL, multistart = "none", als_stability = "none") {
	choice <- function(x, none) length(x) == 1L && !identical(as.character(x), none)
	number <- function(x, none) length(x) != 1L || is.na(x) || !identical(as.numeric(x), none)
	asked <- c(
		bootstrap = number(bootstrap, 0),
		bootstrap_type = choice(bootstrap_type, "parametric"),
		bootstrap_block_length = number(bootstrap_block_length, 1),
		bootstrap_seed = !is.null(bootstrap_seed),
		multistart = choice(multistart, "none"),
		als_stability = choice(als_stability, "none")
	)
	bad <- names(asked)[asked]
	if (!length(bad)) return(invisible(NULL))
	.lame_abort_unused(c(
		"{.arg {bad}} {?asks/ask} for work of the fast route, which the sampler does not do.",
		"i" = "{cli::qty(length(bad))}Add {.code method = \"als\"} for the fast fit, or drop {?it/them}: a sampler fit takes its intervals from the posterior draws."
	), bad)
}

# the refusal of arguments a function does not take or a route does not read (`bad`, kept in the condition)
# the files a fit writes are recorded with their full path, so that the fit, update() and lame_resume()
# find them from any working directory: a relative path given to a fit function is read from the
# working directory of that call, once
.lame_full_paths <- function(nms, env = parent.frame()) {
	for (nm in nms) {
		if (eval(base::call("missing", as.name(nm)), envir = env)) next
		p <- get(nm, envir = env)
		if (is.character(p) && length(p) == 1L && !is.na(p) && nzchar(p) && !grepl("^([/\\\\~]|[A-Za-z]:)", p)) {
			assign(nm, file.path(getwd(), p), envir = env)
		}
	}
	invisible(NULL)
}

.lame_abort_unused <- function(message, bad, .envir = parent.frame()) {
	.lame_abort(message, class = c("lame_unused_argument", "lame_bad_argument"), given = bad, call = NULL, .envir = .envir)
}

# the two ranks of a two-mode fit, given for a one-mode network
.core_refuse_two_mode_ranks <- function(R_row, R_col) {
	if (is.null(R_row) && is.null(R_col)) return(invisible(NULL))
	.lame_abort(c(
		"{.arg R_row} and {.arg R_col} set the two ranks of a bipartite network.",
		"i" = "Use {.arg R} for the rank of a unipartite network."
	), class = "lame_bad_argument", call = NULL)
}

# the entries of the samplers' prior list by the element of the model that reads them, with what a
# fit without that element is told; an entry whose element the fit does not have is refused
# (.core_prior_unused()), never taken and ignored. Suv0 and kappa0 (R/uv_prior.R) and beta0_mean and
# beta0_var (R/dynamic_beta_mean.R) have their own refusals of the same class
.core_prior_readers <- list(
	additive = list(c("Sab0", "eta0", "etaab"),
		"the model has no additive effects (rvar and cvar, or nvar of a symmetric fit, are FALSE)"),
	noise = list("s20", "the family has no residual variance (normal and Poisson fits have one)"),
	sparse_start = list("ab_min_observed",
		"it shrinks the starting values of the static sender and receiver effects of a directed one-mode fit, which this fit does not have"),
	dynamic_uv = list(c("rho_uv_mean", "rho_uv_sd", "uv_max_abs", "sigma_uv_max", "uv_var_cap"),
		"the model has no moving latent positions (dynamic_uv = TRUE with a rank)"),
	uv_variance = list(c("sigma_uv_shape", "sigma_uv_scale", "uv_var_shape", "uv_var_scale"),
		"the model has no moving latent positions with a variance of their own (dynamic_uv = TRUE with a rank; the positions of a symmetric fit have unit variance and their scale is in the eigen-weights)"),
	snap = list(c("snap_kappa", "snap_pi_a", "snap_pi_b"), "the model has no positions of the snap kind (dynamic_uv_kind = \"snap\")"),
	t_kind = list("t_nu", "the model has no positions of the t kind (dynamic_uv_kind = \"t\")"),
	interaction = list("G_max", "the model has no interaction matrix (a two-mode fit with R_row and R_col has one)"),
	dynamic_ab = list(c("rho_ab_mean", "rho_ab_sd", "sigma_ab_shape", "sigma_ab_scale", "ab_var_cap"),
		"the model has no moving additive effects (dynamic_ab = TRUE)"),
	moving_coef = list(c("sigma_beta_shape", "sigma_beta_scale", "sigma_beta_init"),
		"the model has no moving coefficient (dynamic_beta, or the intercept path dynamic_ab adds)"),
	ar1_coef = list(c("rho_beta_mean", "rho_beta_sd", "rho_beta_lower", "rho_beta_upper"),
		"the model has no moving coefficient of the ar1 kind"),
	matern_coef = list("matern32_length_scale", "the model has no moving coefficient of the matern32 kind"),
	per_actor = list(c("sigma_actor_shape", "sigma_actor_scale", "rho_actor_shape1", "rho_actor_shape2"),
		"the model has no per-actor slopes (dynamic_beta_per_actor)"),
	split_move = list("uv_split_move",
		"the fit makes no gauge draws of latent positions (fits with a rank make them, a static two-mode fit does not)"),
	binary_move = list(c("binary_scale_move", "binary_scale_every"), "the fit makes no binary scale draw (binary fits without dynamic_rho make it)"),
	ordinal_move = list("ordinal_scale_move", "the fit makes no ordinal scale draw (ordinal fits make it)"),
	als_start = list("als_start",
		"the fit takes no fast start (directed one-mode dynamic_uv fits of the ar1 and t kinds take one when no start values are given)")
)

# `has`: for each element of .core_prior_readers the calling fit function knows, whether the fit has it.
# an entry set to FALSE switches a move off and asks for nothing, so it is taken by a fit that does not
# make the move
.core_prior_unused <- function(prior, has) {
	given <- names(prior)[!vapply(prior, isFALSE, logical(1))]
	if (!length(given)) return(invisible(NULL))
	stopifnot(all(names(has) %in% names(.core_prior_readers)))
	for (el in names(has)) {
		if (isTRUE(has[[el]])) next
		bad <- intersect(given, .core_prior_readers[[el]][[1L]])
		if (!length(bad)) next
		why <- .core_prior_readers[[el]][[2L]]
		.lame_abort(c(
			"{.field {bad}} of {.arg prior} {?does/do} not apply: {why}.",
			"i" = "Remove {cli::qty(length(bad))}{?it/them} from {.arg prior}."
		), class = "lame_prior_unused", given = bad, call = NULL)
	}
	invisible(NULL)
}

#' The chain-extension entry, the switch-valued entries and the shape of Sab0 of a prior list
#' @keywords internal
#' @noRd
.core_prior_switches <- function(prior, call = parent.frame()) {
	.lame_chain_check_prior(prior)
	S0 <- prior[["Sab0"]]
	if (!is.null(S0) && !(is.numeric(S0) && is.matrix(S0) && identical(dim(S0), c(2L, 2L)) && all(is.finite(S0)))) {
		given <- .chk_describe(S0)
		.lame_abort(c(
			"{.code prior$Sab0} must be a 2 x 2 matrix of finite numbers (the prior scale of the row and column effects).",
			"x" = "It is {given}.",
			"i" = "For example {.code prior = list(Sab0 = diag(2))}."
		), class = c("lame_prior_invalid", "lame_bad_argument"), call = call)
	}
	.lame_prior_values(prior, call)
	for (nm_ in c("uv_split_move", "ordinal_scale_move", "binary_scale_move")) {
		if (!is.null(prior[[nm_]]) && (!is.logical(prior[[nm_]]) || length(prior[[nm_]]) != 1L || is.na(prior[[nm_]])))
			.lame_abort(paste0("prior$", nm_, " must be TRUE or FALSE."), call = call)
	}
	if (!is.null(prior[["binary_scale_every"]]) &&
			(!is.numeric(prior[["binary_scale_every"]]) || length(prior[["binary_scale_every"]]) != 1L ||
					!is.finite(prior[["binary_scale_every"]]) || prior[["binary_scale_every"]] < 1 ||
					prior[["binary_scale_every"]] != floor(prior[["binary_scale_every"]])))
		.lame_abort("prior$binary_scale_every must be a positive whole number.", call = call)
	invisible(NULL)
}

#' The range of every numeric prior element the samplers read (decision R108): Sab0 symmetric positive
#' definite, degrees of freedom, scales, shapes, standard deviations and caps positive (a cap may be
#' Inf), correlation means inside (-1, 1), the bounds of the coefficient persistence inside [-1, 1] and
#' ordered; Suv0 and kappa0 are checked with the rank (.lame_uv_prior), the others where they are read
#' @keywords internal
#' @noRd
.lame_prior_values <- function(prior, call = parent.frame()) {
	if (!is.list(prior) || !length(prior)) return(invisible(NULL))
	refuse <- function(nm, words) {
		given <- .chk_describe(prior[[nm]])
		.lame_abort(c(
			paste0("{.code prior$", nm, "} must be ", words, "."),
			"x" = "It is {given}."
		), class = c("lame_prior_invalid", "lame_bad_argument"), call = call)
	}
	num <- function(x) is.numeric(x) && length(x) >= 1L && !anyNA(x)
	# s20, snap_kappa, uv_var_shape, uv_var_scale, beta0_mean and beta0_var are checked where they are read
	positive <- c("eta0", "etaab", "rho_uv_sd", "rho_ab_sd", "rho_beta_sd", "sigma_uv_shape", "sigma_uv_scale",
		"sigma_ab_shape", "sigma_ab_scale", "sigma_actor_shape", "sigma_actor_scale",
		"rho_actor_shape1", "rho_actor_shape2", "sigma_beta_shape", "sigma_beta_scale", "sigma_beta_init",
		"matern32_length_scale", "snap_pi_a", "snap_pi_b", "t_nu")
	caps <- c("uv_max_abs", "G_max", "sigma_uv_max", "ab_var_cap", "uv_var_cap")
	for (nm in intersect(positive, names(prior))) {
		x <- prior[[nm]]
		if (!(num(x) && all(is.finite(x)) && all(x > 0))) refuse(nm, "a finite positive number")
	}
	for (nm in intersect(caps, names(prior))) {
		x <- prior[[nm]]
		if (!(num(x) && all(x > 0))) refuse(nm, "a positive number (or {.code Inf})")
	}
	for (nm in intersect(c("rho_uv_mean", "rho_ab_mean", "rho_beta_mean"), names(prior))) {
		x <- prior[[nm]]
		if (!(num(x) && all(abs(x) < 1))) refuse(nm, "a correlation inside (-1, 1)")
	}
	for (nm in intersect(c("rho_beta_lower", "rho_beta_upper"), names(prior))) {
		x <- prior[[nm]]
		if (!(num(x) && length(x) == 1L && abs(x) <= 1)) refuse(nm, "a number in [-1, 1]")
	}
	if (!is.null(prior[["rho_beta_lower"]]) && !is.null(prior[["rho_beta_upper"]]) && prior[["rho_beta_lower"]] >= prior[["rho_beta_upper"]]) {
		refuse("rho_beta_upper", "above {.code prior$rho_beta_lower}")
	}
	if (!is.null(prior[["ab_min_observed"]])) {
		x <- prior[["ab_min_observed"]]
		if (!(num(x) && length(x) == 1L && is.finite(x) && x >= 0 && x == round(x))) refuse("ab_min_observed", "a whole number of at least 0")
	}
	S0 <- prior[["Sab0"]]
	if (!is.null(S0) && (max(abs(S0 - t(S0))) > 1e-8 * max(1, abs(S0)) ||
			min(eigen(0.5 * (S0 + t(S0)), symmetric = TRUE, only.values = TRUE)$values) <= 0)) {
		refuse("Sab0", "a symmetric positive definite 2 x 2 matrix (the prior scale of the row and column effects)")
	}
	invisible(NULL)
}

#' periodic_save needs a file
#' @keywords internal
#' @noRd
.core_periodic_save_check <- function(periodic_save, out_file, call = parent.frame()) {
	if (isTRUE(periodic_save) && is.null(out_file)) {
		.lame_abort(c(
			"{.arg periodic_save} = TRUE requires an {.arg out_file} path.",
			"i" = "Supply {.arg out_file} or set {.arg periodic_save} = FALSE."
		), call = call)
	}
	invisible(NULL)
}

#' The files a sampling run writes (the periodic save's out_file, checkpoint_path), one per chain when
#' there are several: each is checked before any sampling (.core_save_target_check); the fast route
#' writes none
#' @keywords internal
#' @noRd
.core_save_targets_check <- function(method, periodic_save, out_file, checkpoint_path = NULL, chains = 1L, call = parent.frame()) {
	if (identical(method[1L], "als")) return(invisible(NULL))
	n_chains <- if (is.numeric(chains) && length(chains) == 1L && isTRUE(chains > 1)) as.integer(chains) else 1L
	targets <- list(out_file = if (isTRUE(periodic_save)) out_file, checkpoint_path = checkpoint_path)
	for (arg in names(targets)) {
		given <- targets[[arg]]
		if (is.null(given)) next
		paths <- if (n_chains > 1L) vapply(seq_len(n_chains), function(k) .lame_chain_path(given, k), "") else given
		for (path in paths) .core_save_target_check(arg, given, path, call)
	}
	invisible(NULL)
}

#' One file a sampling run writes: `given` is the argument's value and `path` the file (that of one
#' chain when there are several). Refused: a value that names a directory, a file whose directory
#' cannot be created or written to, and a file that is there and may not be written to. A directory
#' that does not exist is created, and a symbolic link is read as the file it names
#' @keywords internal
#' @noRd
.core_save_target_check <- function(arg, given, path, call) {
	real <- .lame_link_target(path.expand(path))
	dir <- dirname(real)
	why <- if (.lame_names_directory(given) || dir.exists(real)) {
		"It names a directory; name a file, as in {.code file.path(directory, \"run.rds\")}."
	} else {
		if (!dir.exists(dir)) dir.create(dir, recursive = TRUE, showWarnings = FALSE)
		if (!dir.exists(dir)) {
			"Its directory {.path {dir}} does not exist and could not be created; name a file in a directory you can write to."
		} else if (file.access(dir, 2L) != 0L) {
			"Its directory {.path {dir}} cannot be written to; name a file in a directory you can write to."
		} else if (file.exists(real) && file.access(real, 2L) != 0L) {
			"The file is there and may not be written to; name another file, or allow writing to this one."
		}
	}
	if (!is.null(why)) .lame_abort(c("{.arg {arg}} cannot be written: {.path {path}}.", "i" = why), class = "lame_bad_argument", call = call)
	invisible(NULL)
}

#' The observed categories of an ordinal response fitted with explicit cutpoints (at least two)
#' @keywords internal
#' @noRd
.core_explicit_levels <- function(Y, call = parent.frame()) {
	ord_lvls <- sort(unique(c(Y[is.finite(Y)])))
	K_ord <- length(ord_lvls)
	if (K_ord < 2L) {
		.lame_abort(c(
			"{.arg ordinal_cutpoints} = {.val explicit} requires at least 2 distinct observed categories.",
			"i" = "Found {K_ord}; check {.arg Y} or use a different family."
		), call = call)
	}
	ord_lvls
}

#' The explicit-cutpoint record of a fit: the update used, the levels, the draws of the free cutpoints
#' and their posterior mean with the anchor alpha_1 = 0 prepended (a point mass at 0 for K = 2)
#' @keywords internal
#' @noRd
.core_explicit_cutpoint_fields <- function(fit, symmetric, dcor, ord_lvls, ALPHA) {
	fit$ordinal_cutpoint_update <- if (!symmetric && dcor) "conditional_gibbs" else "marginal_cowles"
	fit$ordinal_levels <- ord_lvls
	if (!is.null(ALPHA)) {
		fit$ALPHA <- ALPHA
		fit$alpha_post_mean <- c(0, colMeans(ALPHA, na.rm = TRUE))
	} else {
		fit$alpha_post_mean <- 0
	}
	fit
}

#' A latent rank: a single non-negative whole number below the dimension it is bounded by
#'
#' `null_ok` lets a rank that was not given pass; a logical or other non-numeric rank is refused
#' @keywords internal
#' @noRd
.core_check_rank <- function(rv, nm, rmax, null_ok = TRUE, call = parent.frame()) {
	if (null_ok && is.null(rv)) return(invisible(NULL))
	if (!is.numeric(rv) || length(rv) != 1L || anyNA(rv) || rv < 0 ||
			!isTRUE(all.equal(as.numeric(rv), round(as.numeric(rv))))) {
		.lame_abort("{.arg {nm}} must be a single non-negative integer.", class = "lame_bad_argument", call = call)
	}
	if (rv >= rmax) {
		.lame_abort("{.arg {nm}} = {rv} must be smaller than the network dimension ({rmax}).", call = call)
	}
	invisible(NULL)
}
