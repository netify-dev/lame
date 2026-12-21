# the fit of ame_als() and lame_als(). the steps that read the exported function's frame
# (.lame_given_args(), the logical network, forcing the data arguments, .chk_fit_args()) run in that frame
# (R/ame_als.R), which hands every argument on, unevaluated, together with its frame `env` (refusals name the exported function), its
# matched call `cl` and which of the arguments with a default were not given (`missing_args`: missing()
# reads FALSE here for an argument that has a default there). `longitudinal` is FALSE for ame_als(), TRUE for lame_als().
# dcor has no default here: when the caller did not give it, it is !symmetric read after a netify network
# has set symmetric, as the default of the exported functions was.
#' @keywords internal
#' @noRd
.fast_als_entry <- function(
	Y,
	Xdyad,
	Xrow,
	Xcol,
	R,
	family,
	mode = c("unipartite", "bipartite"),
	symmetric,
	max_iter,
	tol,
	link = c("probit", "logit"),
	linear_solver = c("eigen", "qr", "auto"),
	multistart = c("none", "cheap", "full"),
	bootstrap,
	bootstrap_type = c("parametric", "block"),
	bootstrap_block_length,
	bootstrap_seed,
	verbose,
	seed,
	dcor,
	prior,
	longitudinal,
	env,
	cl,
	family_logical,
	call_values,
	xdyad_name,
	missing_args
) {
	# a missing Y is not forced here, where an error would be absorbed: it fails once, below
	data_print <- .lame_input_fingerprint(if (!missing(Y)) Y, Xdyad, Xrow, Xcol)
	family_missing <- missing_args[["family"]] && !family_logical
	mode_missing <- missing_args[["mode"]]
	symmetric_missing <- missing_args[["symmetric"]]
	dcor_given <- !missing_args[["dcor"]]
	# the data forms every route takes, read into the forms the fits use (R/entry_data.R); a panel names a
	# single 2-d dyadic covariate here, a cross-section below
	if (!missing(Y)) {
		forms <- if (longitudinal) {
			.lame_entry_forms(Y, Xdyad, Xrow, Xcol, panel = TRUE, xdyad_name = xdyad_name, family = family, bip = .lame_mode_bip(mode), call = env)
		} else {
			.lame_entry_forms(Y, Xdyad, Xrow, Xcol, panel = FALSE, family = family, bip = .lame_mode_bip(mode), call = env)
		}
		Y <- forms$Y; Xdyad <- forms$Xdyad; Xrow <- forms$Xrow; Xcol <- forms$Xcol
	}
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
		caller = if (longitudinal) "lame_als" else "ame_als",
		fit_method = "als"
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

	mode <- .chk_choice(mode)
	# unnamed actors take the default names before any is left out (R13), and the data's actor grid is
	# kept for unnamed newdata (R14)
	# an actor with no observed cell (in any period of a panel), once covariate missingness is carried into
	# Y, leaves the fit
	dropped <- .fast_name_and_drop(Y, Xdyad, Xrow, Xcol, mode, symmetric, longitudinal, R)
	Y <- dropped$Y
	Xdyad <- dropped$Xdyad
	Xrow <- dropped$Xrow
	Xcol <- dropped$Xcol
	input_grid <- dropped$input_grid
	dropped_actors <- dropped$dropped
	constant_covariates <- dropped$constant
	rm(dropped)
	# a sparse or dense binary network warns (.lame_fast_binary_warn); a separated coefficient as the fit returns
	.lame_fast_binary_warn(Y, family, mode, if (longitudinal) "lame" else "ame")
	on.exit(.ae_coef_separation_warn(returnValue()), add = TRUE)
	if (longitudinal) {
		sorted <- .ae_sort_panel_actors(Y, Xdyad, Xrow, Xcol, identical(mode, "bipartite"))
		Y <- sorted$Y
		Xdyad <- sorted$Xdyad
		Xrow <- sorted$Xrow
		Xcol <- sorted$Xcol
	}
	link <- .chk_choice(link)
	linear_solver <- .chk_choice(linear_solver)
	multistart <- .chk_choice(multistart)
	bootstrap_type <- .chk_choice(bootstrap_type)
	if (!is.numeric(bootstrap) || length(bootstrap) != 1L || bootstrap < 0L ||
			!isTRUE(all.equal(bootstrap, round(bootstrap)))) {
		.lame_abort("{.arg bootstrap} must be a non-negative integer (0 = no bootstrap).", call = env)
	}
	bootstrap <- as.integer(bootstrap)
	.ae_check_bootstrap_n(bootstrap)
	# a block bootstrap of too few periods is refused before anything is fitted
	if (bootstrap > 0L && identical(bootstrap_type, "block")) {
		Tt <- if (!longitudinal) 1L else if (is.array(Y) && length(dim(Y)) == 3L) dim(Y)[3L] else if (is.list(Y) && !inherits(Y, "netify")) length(Y) else NA_integer_
		if (!is.na(Tt)) .ae_check_boot_blocks(Tt, bootstrap_block_length, call = env)
	}
	# name a single 2-d dyadic covariate after the argument, as ame() does
	if (!longitudinal && !is.null(Xdyad) && is.matrix(Xdyad) && !is.null(xdyad_name) &&
			!isTRUE(netify_input$converted)) {
		Xdyad <- .ae_name_dyad_slice(Xdyad, xdyad_name)
		if (verbose) {
			cli::cli_inform(c(
				"i" = "{.arg Xdyad} was a 2-D matrix; wrapping as {.code array(., dim = c(n, n, 1))} with slice name {.val {xdyad_name}}."
			))
		}
	}
	dcor <- .ae_check_dcor(if (dcor_given) dcor else !symmetric)
	prior <- .ae_check_prior(prior, family)
	notes_top <- .ae_notes_open()
	if (notes_top) on.exit(.ae_notes_close(), add = TRUE)
	# a two-mode network is fitted, and bootstrapped, in its canonical orientation and the fit is returned
	# in the orientation given (R/ame_als_orientation.R)
	orient <- if (.ae_orient_decide(Y, mode)) .ae_orient_data(Y, Xdyad, Xrow, Xcol)
	if (!is.null(orient)) {
		Y <- orient$Y
		Xdyad <- orient$Xdyad
		Xrow <- orient$Xrow
		Xcol <- orient$Xcol
		shown_old <- .ae_orient_show(orient$info)
		on.exit(.ae_orient_unshow(shown_old), add = TRUE)
	}
	fit <- .ae_run(
		Y,
		Xdyad,
		Xrow,
		Xcol,
		R,
		family,
		mode,
		symmetric,
		max_iter,
		tol,
		verbose,
		seed,
		longitudinal = longitudinal,
		# the call records the family a logical network was fitted with, so update() does not ask again
		call = .lame_seed_in_call(if (family_logical) .lame_call_set(cl, family = "binary") else cl, env),
		link = link,
		linear_solver = linear_solver,
		multistart = multistart,
		dcor = dcor,
		dcor_given = dcor_given,
		prior = prior,
		bootstrap = bootstrap > 0L
	)
	# dcor = FALSE: no dyadic correlation in the model, as on the samplers
	fit <- .ae_dcor_off(fit, dcor_given && isFALSE(dcor))
	# a one-mode fit reports its coefficients in the samplers' order
	fit <- .ae_report_order(fit)
	if (bootstrap > 0L) {
		fit <- .ae_attach_bootstrap(
			fit,
			bootstrap,
			bootstrap_type,
			bootstrap_block_length,
			# no bootstrap seed follows the fit's seed, so the same call gives the same bootstrap
			bootstrap_seed %||% seed,
			verbose
		)
	}
	if (!is.null(orient)) fit <- .ae_orient_flip(fit, orient$info)
	# APM and BPM are the reported effects, whichever step set a and b last
	fit$APM <- fit$a
	fit$BPM <- fit$b
	fit$data_print <- data_print
	fit$call_values <- call_values
	fit$input_grid <- input_grid
	# with the record of the fit (R/fit_record.R)
	.lame_record_fast(.lame_with_dropped(.ae_notes_attach(fit, notes_top), dropped_actors, constant_covariates), dcor, prior)
}

# the default names of unnamed actors, the data's actor grid (for unnamed newdata) and the actors left out
# for having no observed cell, as every fast route takes them: Y and the covariates after both steps,
# `input_grid` and `dropped`
#' @keywords internal
#' @noRd
.fast_name_and_drop <- function(Y, Xdyad, Xrow, Xcol, mode, symmetric, longitudinal, R) {
	# a symmetric network: a dyad observed in one cell only has that value in both (.lame_symmetric_y())
	if (isTRUE(symmetric) && !.lame_mode_bip(mode)) Y <- .lame_symmetric_y(Y)
	named <- .ae_default_names(Y, Xdyad, Xrow, Xcol, mode)
	input_grid <- .ae_input_grid(named$Y)
	dropped <- .lame_fast_drop(named$Y, named$Xdyad, named$Xrow, named$Xcol, mode, symmetric, longitudinal = longitudinal, R)
	list(Y = dropped$Y, Xdyad = dropped$Xdyad, Xrow = dropped$Xrow, Xcol = dropped$Xcol, input_grid = input_grid,
		dropped = dropped$dropped, constant = dropped$constant)
}

# a symmetric fit needs a symmetric Y (.lame_symmetric_y(), the rule of every route): every period of the
# response array `Yarr` is checked (its holes were filled at entry, .fast_name_and_drop()); the refusal
# names the caller
#' @keywords internal
#' @noRd
.fast_check_symmetric_y <- function(Yarr, Tt, call = parent.frame()) {
	.lame_symmetric_y(Yarr[, , seq_len(Tt), drop = FALSE], call = call)
	invisible(NULL)
}
