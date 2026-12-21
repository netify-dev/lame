# transition state that survives a checkpoint, excluding posterior accumulators
.lame_checkpoint_fields <- function() {
	c(
		"Z", "beta", "a", "b", "a_mat", "b_mat", "a_lev", "b_lev",
		"U", "V", "U_cube", "V_cube", "L_dyn", "G", "rho", "s2", "Sab",
		"rho_ab", "sigma_ab", "rho_uv", "sigma_uv", "sigma2_a", "sigma2_b",
		"beta_dyn_path", "beta_static", "beta_mu", "rho_beta_by_group", "sigma_beta_by_group",
		"rho_by_coef", "sigma_by_coef", "pool_rho_mu", "pool_rho_tau", "pi_snap", "delta_uv", "delta_uv_v",
		"lambda_u", "lambda_v", "alpha", "tau_prop",
		"theta_actor", "theta_actor_prev", "rho_actor", "sigma_actor_sq"
	)
}

.lame_checkpoint_capture <- function(envir, layout) {
	fields <- .lame_checkpoint_fields()
	fields <- fields[vapply(
		fields,
		exists,
		logical(1),
		envir = envir,
		inherits = FALSE
	)]
	list(
		version = 1L,
		layout = layout,
		values = mget(fields, envir = envir, inherits = FALSE)
	)
}

# the one chain of an earlier release that does not continue (.lame_resume_as_begun): unnamed actors
# with an empty one left out were numbered after it was left out (a1, ..., a11 of twelve), and here
# they are numbered as given (a1, ..., a12 less the one left out). nothing but the names differs
.lame_checkpoint_renumbered <- function(chain, call) {
	if (!is.list(chain) || !is.list(call)) return(FALSE)
	rest <- function(l) l[names(l) != "names_y"]
	if (!identical(rest(chain), rest(call))) return(FALSE)
	num <- function(x) if (is.character(x) && length(x) && all(grepl("^(a|row|col)[1-9][0-9]*$", x))) as.integer(sub("^[a-z]+", "", x))
	one <- function(a, b) {
		na <- num(a); nb <- num(b)
		!is.null(na) && !is.null(nb) && length(na) == length(nb) && setequal(na, seq_along(na)) && max(nb) > length(nb)
	}
	a <- chain[["names_y"]]; b <- call[["names_y"]]
	is.list(a) && is.list(b) && length(a) >= 2L && length(b) >= 2L && (one(a[[1L]], b[[1L]]) || one(a[[2L]], b[[2L]]))
}

.lame_checkpoint_restore <- function(state, envir, layout) {
	if (!is.list(state) || !identical(state$version, 1L) ||
			!is.list(state$values) || is.null(names(state$values)) ||
			anyDuplicated(names(state$values))) {
		.lame_abort(
			"The checkpoint carries an invalid sampler state.",
			class = "lame_checkpoint_state"
		)
	}
	if (!identical(state$layout, layout)) {
		.lame_abort(
			if (.lame_checkpoint_renumbered(state$layout, layout)) c(
				"The chain was begun by an earlier version on unnamed actors, some of them left out for having no observed cell. That version numbered the actors it kept and this one numbers them as they are given, so the chain cannot continue under its names.",
				"i" = "Refit the model."
			) else c(
				"The checkpoint's model layout differs from this call.",
				"i" = "Resume with the original actors, periods and model options. For a different model, remove {.code start_vals$checkpoint_state} and supply a new burn-in."
			),
			class = "lame_checkpoint_layout"
		)
	}
	# only the transition-state fields of the checkpoint layout are copied into the sampler's frame
	state$values <- state$values[names(state$values) %in% .lame_checkpoint_fields()]
	# fields a checkpoint may lack keep their initialized values
	required <- setdiff(names(.lame_checkpoint_capture(envir, layout)$values), "beta_mu")
	if (!all(required %in% names(state$values)) ||
			!all(vapply(state$values, function(x) is.null(x) || is.numeric(x), logical(1)))) {
		.lame_abort(
			"The checkpoint carries incomplete or invalid transition variables.",
			class = "lame_checkpoint_state"
		)
	}
	for (nm in names(state$values)) assign(nm, state$values[[nm]], envir = envir)
	invisible(NULL)
}
