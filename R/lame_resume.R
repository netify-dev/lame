# resume a lame() run from its checkpoint (sampler state, seed and original call), finishing
# any burn-in and advancing the seed by the completed iterations

#' Resume a `lame()` MCMC run from a checkpoint
#'
#' For a fit started with \code{lame(..., checkpoint_path = "X.rds")}
#' that terminated early (either via \code{max_seconds} or an external
#' interruption), continues the chain from the most recent checkpoint.
#' The checkpoint holds the full sampler state (latent matrix,
#' coefficients, additive and multiplicative effects, variance
#' components, dynamic coefficient paths, auxiliary states and adapted
#' proposal scales) together with the seed
#' and the original call. The continuation re-invokes \code{lame()} with
#' that state as \code{start_vals}, completing any unfinished burn-in,
#' and with \code{seed} advanced by the number of
#' completed iterations, so it does not replay the first run's random
#' stream. The result is a fresh fit whose stored draws start where the
#' checkpointed chain stopped; draws stored before the interruption are
#' not carried over. Its \code{call} is the original model call with the
#' original burn-in (the checkpoint state is not part of it), so
#' \code{update()} refits the model and \code{lame_resume(fit)} continues
#' the chain again from the fit's final state. \code{nscan_more} requests additional production sweeps;
#' the saved thinning setting \code{odens} determines how many draws are retained.
#'
#' \strong{Equivalent consolidated entry point.}
#' \code{lame(resume_from = path, ...)} short-circuits to this
#' function with the user-supplied overrides forwarded; pass
#' \code{nscan = K} on the resume call to request \code{K}
#' additional post-burn sweeps. A fit carries its data, so resuming from a fit
#' needs nothing else; a checkpoint file does not, so there the objects the
#' original call names must still be in the caller's frame. A missing one is
#' named in the error; the data can then be passed to \code{lame_resume()} by
#' argument name. A chain is continued on its own data: data given there that
#' are not the data the chain was run on are refused (class
#' \code{lame_resume_other_data}); \code{update()} fits the model to other
#' data.
#'
#' Use \code{nscan_more = K} to override the \code{nscan} value to
#' \code{K} for the continuation. A fit continued from the object runs with the
#' arguments of its call, \code{max_seconds} included: a fit that stopped at its
#' time limit stops again at the same limit unless \code{max_seconds = Inf} is passed.
#' The continuation holds \code{nscan_more / odens} draws per chain
#' (\code{chains * nscan_more / odens} pooled) when it runs to the end, plus one
#' block of each extension. Other arguments can be overridden by
#' passing them to \code{...}. Older checkpoints without the complete
#' transition state are treated as warm starts with a fresh burn-in and a
#' warning. A \code{start_vals}, \code{burn} or
#' \code{seed} passed there replaces the checkpoint's choice.
#'
#' @param path Checkpoint RDS file path, as written through
#' \code{checkpoint_path}, or a fitted \code{lame} / \code{ame} object
#' (for instance a fit returned with \code{fit$auto_extend$settled = FALSE}).
#' A fit is continued from the state it stopped in, with the arguments of the
#' call that produced it (evaluated and kept in \code{fit$auto_extend$call_args}
#' when the fit is returned unsettled, so the data need not be at hand; the call
#' itself otherwise), \code{burn = 0} and the seed moved past the run: by
#' \code{burn + nscan} of the fit, also when a time limit stopped it early (the
#' value is \code{fit$record$chains$next_seed}).
#' For a pooled multi-chain fit every chain is continued from its own final state,
#' with seeds beyond every seed the fit has used, so that no chain repeats the
#' random numbers of another, and the chains are checked and compared again
#' (see \code{\link{ame}}).
#' @param nscan_more Optional integer, the new \code{nscan} for the
#'   continuation. If \code{NULL}, the original \code{nscan} is used.
#' @param ... Additional arguments forwarded to \code{lame()} (override
#'   the saved values).
#' @param .envir Environment in which to evaluate the saved call's data
#'   arguments. Defaults to the caller's frame; used internally when
#'   \code{lame()} forwards a resume.
#'
#' @return A fitted \code{lame} object.
#'
#' @examples
#' \donttest{
#' ck <- tempfile(fileext = ".rds")
#' data(YX_bin_list)
#' # a run that writes a checkpoint for each chain as it goes
#' fit1 <- lame(lapply(YX_bin_list$Y, function(y) 1 * (y > 0)), YX_bin_list$X,
#'              family = "binary", R = 0, nscan = 100, burn = 20, odens = 5,
#'              checkpoint_path = ck, checkpoint_every = 50L, verbose = FALSE)
#' # each chain has its own file (ck with _chain1, _chain2 before the
#' # extension): continue one chain from its file
#' fit2 <- lame_resume(sub(".rds", "_chain1.rds", ck, fixed = TRUE), nscan_more = 50)
#' dim(fit2$BETA)
#' # or every chain from the returned fit
#' fit3 <- lame_resume(fit1, nscan_more = 50)
#' nrow(fit3$BETA)  # 2 chains * 50 / 5 = 20
#' # a run stopped by max_seconds (fit$terminated_early) continues the same way;
#' # max_seconds = Inf lifts the time limit of the original call
#' }
#'
#' @details
#' The continuation uses the data the fit or checkpoint was built on: an
#' argument of the saved call whose names the session does not hold, or a data
#' argument whose name now holds other data, is taken from the arguments the
#' fit carries (\code{fit$call_values}). A checkpoint file, or a fit saved by
#' an earlier version, does not carry them: there such an argument is refused
#' (class \code{lame_update_data_changed} for other data,
#' \code{lame_resume_missing_object} for a name the session no longer holds);
#' pass it by name to \code{lame_resume()}.
#'
#' Tempered checkpoints restore every replica and the complete primary and
#' auxiliary RNG streams, completing any unfinished original burn-in. The
#' returned fit contains only newly retained draws, which exactly continue an
#' uninterrupted run. Data, priors, seed, thinning and sampler changes are
#' refused; start a new fit to change the model. Output settings, time limits
#' and the number of additional production sweeps may be changed.
#'
#' Checkpoints retain resolved priors independently of the original call.
#' Where the checkpoint type permits a \code{prior} override, it can be supplied
#' explicitly. Otherwise a continuation uses those
#' settings even if a caller variable or a package default has changed.
#' The original user settings are retained separately for training-window refits.
#' Complete older Gaussian bipartite AR(1) checkpoints without frozen priors
#' retain their former persistence defaults (mean 0.9, SD 0.1) when the saved
#' call did not supply them.
#'
#' A fit or a checkpoint of an earlier version continues as it was made. Where
#' its call carries what a new call refuses because it has no effect (a
#' \code{prior} entry the model does not read, or a bootstrap asked of the
#' sampler), the chain continues without it; the same request given to
#' \code{lame_resume()} itself is refused as in a new call. Unnamed actors keep
#' the names the chain was begun under (\code{a1}, \code{a2}, ...), in
#' \code{update()} and in new data given to the continued fit as well. One
#' chain is refitted instead: that of unnamed actors with one left out for
#' having no observed cell, which earlier versions numbered after leaving it
#' out (an error of class \code{"lame_checkpoint_layout"} says so).
#'
#' @export
lame_resume <- function(path, nscan_more = NULL, ..., .envir = NULL) {
	# argument checks (R/check_args.R)
	.chk_count(nscan_more, min = 1, null_ok = TRUE)
	# a string is the path of a checkpoint file, read below
	if (!is.character(path)) .refuse_fast_fit(path, "lame_resume", "A fast fit is not a chain to continue: refit with {.fn update} and a larger {.arg als_max_iter}, or with {.code method = \"mcmc\"}.")
	if (inherits(path, "ame")) {
		.core_names_as_begun(if (is.null(path$chain_start_vals)) path$start_vals else path$chain_start_vals[[1L]])
		# the continuation is of the data the fit was built on: it keeps their fingerprint, unless data are given anew
		usr <- list(...)
		kept_print <- if (!any(c("Y", "Xdyad", "Xrow", "Xcol") %in% names(usr))) path[["data_print", exact = TRUE]]
		res <- .lame_with_input_print(kept_print, .lame_resume_fit(path, nscan_more, usr, if (is.null(.envir)) parent.frame() else .envir))
		if (inherits(res, "ame") && !is.null(kept_print)) res$data_print <- kept_print
		# a pooled fit's evaluated arguments stay with the continuation
		if (inherits(res, "ame") && is.list(path[["call_values", exact = TRUE]]) && is.null(res[["call_values", exact = TRUE]])) {
			res$call_values <- path$call_values
		}
		return(res)
	}
	# another object (a multi-panel fit) carries no chain state to continue
	if (!is.character(path) || length(path) != 1L || is.na(path)) {
		.lame_abort(c(
			"{.fn lame_resume} continues an {.fn ame} or {.fn lame} fit, or a checkpoint file; this is {.cls {class(path)[1L]}}.",
			"i" = "Refit it with a longer chain, as in {.code update(fit, nscan = )}."
		), class = "lame_resume_not_a_chain", call = NULL)
	}
	if (!file.exists(path)) {
		# a multi-chain run writes one checkpoint per chain (.lame_chain_path)
		per_chain <- vapply(seq_len(64L), function(k) .lame_chain_path(path, k), "")
		per_chain <- per_chain[file.exists(per_chain)]
		if (length(per_chain)) {
			.lame_abort(
				c(
					"Checkpoint file {.file {path}} not found; the run wrote one checkpoint per chain.",
					"i" = "Resume one chain from its file ({.file {per_chain}}); a run that returned its fit continues every chain with {.code lame_resume(fit, nscan_more = )}."
				),
				class = "lame_resume_chain_files",
				files = per_chain
			)
		}
		.lame_abort("Checkpoint file {.file {path}} not found.")
	}
	ck <- tryCatch(suppressWarnings(readRDS(path)), error = .lame_halt_through(function(e) {
		.lame_abort(
			c(
				"{.file {path}} cannot be read as a checkpoint.",
				"x" = "{conditionMessage(e)}",
				"i" = "A checkpoint is the file named by {.arg checkpoint_path} in the original call, as {.fn lame} wrote it."
			),
			class = "lame_resume_not_checkpoint"
		)
	}))
	if (is.list(ck) && identical(ck$type, "lame_tempered"))
		return(.lame_tempered_resume(ck, nscan_more, list(...)))
	# a fit saved with saveRDS() is not a checkpoint: it is resumed as an object
	if (inherits(ck, c("ame", "lame", "ame_als"))) {
		.lame_abort(
			c(
				"{.file {path}} holds a fitted object, not a checkpoint.",
				"i" = "Read it and continue the fit itself: {.code lame_resume(readRDS(path), nscan_more = N)}."
			),
			class = "lame_resume_fit_file"
		)
	}
	if (!is.list(ck) || is.null(ck$call_args)) {
		.lame_abort(
			c(
				"{.file {path}} is not a checkpoint written by {.fn lame} (it holds no {.code call_args}).",
				"i" = "A checkpoint is the file named by {.arg checkpoint_path} in the original call (one file per chain, with {.code _chain1}, {.code _chain2} before the extension)."
			),
			class = "lame_resume_not_checkpoint"
		)
	}
	cl <- ck$call_args
	.core_names_as_begun(ck$start_vals)

	usr <- list(...)
	if (!is.null(nscan_more)) usr$nscan <- as.integer(nscan_more)
	.lame_resume_same_data(usr, ck[["data_print"]])
	# drop the checkpoint arguments from the saved call, then apply user overrides
	cl2 <- .lame_resume_family(.lame_resume_legacy(cl, TRUE), ck$start_vals, usr)
	cl2$checkpoint_path <- NULL
	cl2$max_seconds <- NULL
	cl2$resume_from <- NULL
	# a checkpoint is one chain
	cl2$chains <- 1L
	for (nm in names(usr)) cl2[[nm]] <- usr[[nm]]
	# an interrupted burn-in is completed before storing new draws
	if (!"burn" %in% names(usr)) {
		remaining <- ck[["burn_remaining"]]
		if (is.numeric(remaining) && length(remaining) == 1L &&
				is.finite(remaining) && remaining >= 0) {
			cl2$burn <- as.integer(remaining)
		} else {
			cl2$burn <- 0L
		}
	}
	if (is.null(ck$start_vals[["checkpoint_state"]]) && !"start_vals" %in% names(usr)) {
		if (!"burn" %in% names(usr)) {
			cl2$burn <- if (!is.null(cl$burn)) cl$burn else formals(lame)$burn
		}
		cli::cli_warn(
			c(
				"This older checkpoint lacks the complete transition state.",
				"i" = "It is used as a warm start with a fresh burn-in; supply {.arg burn} to choose its length."
			),
			class = "lame_checkpoint_legacy"
		)
	}
	# advance the saved seed by the completed iterations so the continuation does not replay the first run
	if (!"seed" %in% names(usr)) {
		base_seed <- if (is.numeric(ck$seed) && length(ck$seed) == 1L &&
				is.finite(ck$seed)) ck$seed else 6886
		iter_done <- if (is.numeric(ck$iter) && length(ck$iter) == 1L &&
				is.finite(ck$iter)) ck$iter else 0
		cl2$seed <- as.integer(base_seed + iter_done)
	}
	# evaluate in the user's frame; a call through lame(resume_from = ) must pass `.envir`, since Y is
	# a missing promise there
	use_env <- if (!is.null(.envir)) .envir else parent.frame()
	if (!"prior" %in% names(usr)) {
		resume_prior <- .lame_checkpoint_prior(ck, use_env)
		if (!is.null(resume_prior)) cl2$prior <- resume_prior
	}
	# the saved state enters start_vals through a binding in a child frame, so fit$call holds a name,
	# not the state
	eval_env <- new.env(parent = use_env)
	.lame_bind_own(cl2, eval_env)
	if (!"start_vals" %in% names(usr)) {
		if (is.list(ck$start_vals)) {
			assign(".lame_resume_state", .lame_continue_state(ck$start_vals), envir = eval_env)
			cl2$start_vals <- as.name(".lame_resume_state")
		} else {
			cli::cli_warn(c(
				"Checkpoint at {.file {path}} carries no sampler state; the continuation starts from fresh start values.",
				"i" = "Pass {.arg start_vals} to seed it yourself."
			))
		}
	}
	# the likelihood chunks of the continuation go beside those of the run the checkpoint was written
	# in, which the fit of that run still reads
	if (!"log_lik_path" %in% names(usr) && !is.null(cl2$log_lik_path)) {
		ll_args <- list(
			save_log_lik = .lame_resume_eval(cl2$save_log_lik, use_env),
			log_lik_path = ck[["log_lik_path"]] %||% .lame_resume_eval(cl2$log_lik_path, use_env)
		)
		cl2["log_lik_path"] <- list(.lame_resume_log_lik_path(ll_args, usr))
	}
	# the data the checkpoint was written for, unless given anew
	for (nm in .lame_data_changed(NULL, cl2, names(usr), use_env, print = ck[["data_print"]], unresolved = FALSE)) .lame_refuse_data_changed(nm, "lame_resume")
	fit <- .lame_resume_eval(cl2, eval_env)
	# the state binding lives only in this call's frame: the call kept on the fit is the model's call,
	# with the original burn-in, so update() refits it and lame_resume() continues from fit$start_vals
	if (inherits(fit, "ame") && is.call(fit$call) &&
			identical(fit$call$start_vals, as.name(".lame_resume_state"))) {
		fit$call$start_vals <- NULL
		if (!"burn" %in% names(usr)) fit$call["burn"] <- list(cl$burn)
	}
	fit
}

# names a call saved by an earlier release may carry: print (now verbose), n_chains (now chains,
# which a resume sets), an ame() save_log_lik = "chunked" (now TRUE), and requests earlier releases
# took from the sampler without acting on them (work of the fast route, the two ranks of a bipartite
# network in a one-mode call, a name that is no argument of ame()). The chain continues without them;
# given to lame_resume() itself they are judged as in a new call
.lame_resume_legacy <- function(args, is_lame) {
	if (is.null(args$verbose)) args$verbose <- args$print
	args$print <- NULL
	args$n_chains <- NULL
	if (!is_lame && identical(args$save_log_lik, "chunked")) args$save_log_lik <- TRUE
	args[c("bootstrap", "bootstrap_type", "bootstrap_block_length", "bootstrap_seed", "multistart", "als_stability")] <- NULL
	if (identical(args$mode %||% "unipartite", "unipartite")) args[c("R_row", "R_col")] <- NULL
	# an argument ame() does not have, which earlier releases let pass with a warning
	if (!is_lame) args <- args[names(args) %in% names(formals(ame))]
	args
}

# what a chain was begun with and its call does not say, read from the layout its state carries:
# releases before 1.4.5 named unnamed actors a1, a2, ... (row1, col1) and the state is in the order of
# those names, and they fitted a logical network as normal when no family was given. The continuation
# names unnamed data the same way (for the length of the call: `unpadded`) and takes the chain's family
.lame_resume_as_begun <- function(state) {
	layout <- if (is.list(state)) state[["checkpoint_state"]][["layout"]]
	if (!is.list(layout)) return(list(unpadded = FALSE, family = NULL))
	old <- function(x) is.character(x) && length(x) && all(grepl("^(a|row|col)[1-9][0-9]*$", x)) && any(grepl("[0-9]{2}$", x))
	nm <- layout[["names_y"]]
	list(unpadded = is.list(nm) && length(nm) >= 2L && (old(nm[[1L]]) || old(nm[[2L]])),
		family = if (is.character(layout[["family"]]) && length(layout[["family"]]) == 1L) layout[["family"]])
}

# the family of the chain, where neither the saved call nor the call of lame_resume() names one
.lame_resume_family <- function(args, state, usr) {
	fam <- .lame_resume_as_begun(state)$family
	if (is.null(args$family) && !"family" %in% names(usr) && !is.null(fam)) args$family <- fam
	args
}

# the saved arguments of a fit's call, evaluated in `env`; one whose names `env` does not hold is
# taken from the evaluated arguments the fit carries (fit$call_values), when it carries them
.lame_resume_saved_args <- function(fit, cl, env) {
	saved <- fit[["call_values", exact = TRUE]]
	# a fit made with freeze_call = TRUE continues on its data snapshot, as update() refits on it
	snap <- if (isTRUE(fit$freeze_call)) fit[["data_snapshot", exact = TRUE]]
	frozen <- if (is.list(snap)) intersect(names(cl), names(Filter(Negate(is.null), snap))) else character(0)
	# a data argument whose names now hold other data is taken from the saved values, or refused
	changed <- .lame_data_changed(fit, as.call(c(list(as.name("lame")), cl)), frozen, env, unresolved = FALSE)
	for (nm in setdiff(changed, names(saved))) .lame_refuse_data_changed(nm, "lame_resume")
	# the files of the fit are where it recorded them, whatever directory the session now works in
	paths <- if (is.list(saved)) intersect(c("log_lik_path", "checkpoint_path", "out_file"), names(saved))
	out <- lapply(names(cl), function(nm) {
		if (nm %in% frozen) return(snap[[nm]])
		if (nm %in% c(changed, paths)) return(saved[[nm]])
		if (is.list(saved) && nm %in% names(saved) && is.language(cl[[nm]]) &&
				!.lame_names_held(cl[[nm]], env)) return(saved[[nm]])
		.lame_resume_eval(cl[[nm]], env)
	})
	stats::setNames(out, names(cl))
}

# evaluate a saved call or argument; an object it names that the session no longer holds is
# reported by name with the remedy
.lame_resume_eval <- function(expr, env) {
	withCallingHandlers(
		eval(expr, envir = env),
		error = function(e) {
			vars <- all.vars(expr)
			gone <- vars[!vapply(vars, exists, logical(1), envir = env, inherits = TRUE)]
			named <- function(v) grepl(
				paste0("(^|[^[:alnum:]._])", v, "($|[^[:alnum:]._])"),
				conditionMessage(e)
			)
			gone <- gone[vapply(gone, named, logical(1))]
			if (length(gone)) {
				.lame_abort(
					c(
						"The saved call refers to {.code {gone}}, which this session does not hold.",
						"i" = "Recreate the data under {cli::qty(length(gone))}{?that name/those names}, or pass {cli::qty(length(gone))}{?it/them} to {.fn lame_resume} by argument name (as in {.code Y = }): arguments given there replace the saved ones."
					),
					class = "lame_resume_missing_object",
					objects = gone
				)
			}
		}
	)
}

# a chain is continued on its own data: data given to lame_resume() by name stand in for a name the
# session no longer holds, and are the data the chain was run on (by the fingerprint the fit or the
# checkpoint carries); a model is fitted to other data with update()
.lame_resume_same_data <- function(usr, print) {
	if (!is.list(print)) return(invisible(NULL))
	for (nm in intersect(names(usr), names(print))) {
		same <- tryCatch(.lame_same_print(.lame_data_print(usr[[nm]]), print[[nm]]), error = .lame_halt_through(function(e) FALSE))
		if (!isTRUE(same)) {
			.lame_abort(
				c(
					"{.arg {nm}} given to {.fn lame_resume} is not the {.arg {nm}} this chain was run on.",
					"i" = "A chain is continued on its own data (the same values, names and form). To fit the model to other data use {.code update(fit, {nm} = ...)}."
				),
				class = c("lame_resume_other_data", "lame_bad_argument"),
				call = NULL
			)
		}
	}
	invisible(NULL)
}

# continue a fitted object from its final state; a fit returned unsettled by the chain policy carries its
# evaluated arguments in fit$auto_extend$call_args, any other fit re-evaluates fit$call in `env`
.lame_resume_fit <- function(fit, nscan_more, usr, env) {
	.lame_resume_same_data(usr, fit[["data_print", exact = TRUE]])
	# the chains the fit holds, by its record (R/fit_record.R)
	chain_rows <- .lame_record(fit)[["chains"]]
	if (is.data.frame(chain_rows) && nrow(chain_rows) > 1L) {
		if (length(fit$chain_start_vals) != nrow(chain_rows)) {
			.lame_abort(
				c(
					"The fit pools {nrow(chain_rows)} chains and does not hold the state each of them stopped in.",
					"i" = "Continue the fits it was pooled from with {.fn lame_resume}, or run the call again with a larger {.arg nscan}."
				),
				class = "lame_resume_no_state"
			)
		}
		return(.lame_resume_chains(fit, nscan_more, usr, env))
	}
	if (is.null(.lame_chain_state(fit))) {
		.lame_abort("The fit carries no sampler state ({.code fit$start_vals}) to continue from.")
	}
	is_lame <- inherits(fit, "lame")
	args <- .lame_resume_family(.lame_resume_base_args(fit, usr, env), fit$start_vals, usr)
	args$chains <- 1L
	args$start_vals <- .lame_chain_state(fit)
	args$burn <- 0L
	if (!is.null(nscan_more)) args$nscan <- as.integer(nscan_more)
	# the seed the continuation starts from, by the record of the chain
	seed0 <- args$seed %||% 6886
	next_seed <- chain_rows$next_seed[1L]
	args$seed <- if (isTRUE(is.finite(next_seed))) as.integer(next_seed) else as.integer(seed0)
	if (is_lame && is.null(usr$prior)) {
		pr <- fit$prior
		attr(pr, "lame_checkpoint_input_prior") <- fit$refit_options$prior %||% args$prior %||% list()
		args$prior <- pr
	}
	# the prior of the saved ame() call is carried, not written anew (.core_prior_carried)
	if (!is_lame && is.null(usr$prior) && is.list(args$prior)) attr(args$prior, "lame_prior_carried") <- TRUE
	args <- .lame_resume_user_args(args, usr)
	do.call(if (is_lame) lame else ame, args, envir = env)
}

# the arguments of the run a fit came from: those a fit returned unsettled carries, else its saved
# call re-evaluated in `env` without the arguments given to lame_resume()
.lame_resume_base_args <- function(fit, usr, env, call = parent.frame()) {
	args <- fit$auto_extend$call_args
	if (is.null(args)) {
		if (is.null(fit$call)) .lame_abort("The fit carries neither its call nor its arguments.", call = call)
		# arguments given to lame_resume() replace the saved ones and are not evaluated; nor is the saved
		# start_vals, which the state of the fit replaces (a fit an earlier release continued from a
		# checkpoint kept there a name of the frame that continued it)
		cl <- as.list(fit$call)[-1L]
		cl <- cl[!names(cl) %in% c(names(usr), "start_vals")]
		args <- .lame_resume_saved_args(fit, cl, env)
	}
	.lame_resume_legacy(args, inherits(fit, "lame"))
}

# arguments given to lame_resume() replace the saved ones; max_seconds = NULL lifts the limit
.lame_resume_user_args <- function(args, usr) {
	for (nm in names(usr)) args[nm] <- list(usr[[nm]])
	if ("max_seconds" %in% names(usr) && is.null(usr$max_seconds)) args$max_seconds <- Inf
	args$log_lik_path <- .lame_resume_log_lik_path(args, usr)
	args
}

# a resumed block writes its likelihood chunks beside the directory of the fit it continues
.lame_resume_log_lik_path <- function(args, usr) {
	path <- args$log_lik_path
	if (!identical(args$save_log_lik, "chunked") || is.null(path) || "log_lik_path" %in% names(usr)) return(path)
	.lame_path_beside(path, "_resume")
}

# continue every chain of a pooled fit from its own final state, checked and extended together
.lame_resume_chains <- function(fit, nscan_more, usr, env) {
	is_lame <- inherits(fit, "lame")
	args <- .lame_resume_family(.lame_resume_base_args(fit, usr, env), fit$chain_start_vals[[1L]], usr)
	for (nm in c("chains", "cores", "start_vals", "burn", "seed")) args[[nm]] <- NULL
	if (!is.null(nscan_more)) args$nscan <- as.integer(nscan_more)
	if (!is_lame && is.null(usr$prior) && is.list(args$prior)) attr(args$prior, "lame_prior_carried") <- TRUE
	args <- .lame_resume_user_args(args, usr)
	# every chain of the fit, with the seed its continuation starts from, by the record (R/fit_record.R)
	chain_rows <- .lame_record(fit)[["chains"]]
	chains <- nrow(chain_rows)
	seeds <- ifelse(is.finite(chain_rows$next_seed), chain_rows$next_seed, chain_rows$seed)
	# several chains: every chain starts beyond every seed the fit has used. The chains of one fit are 1000 apart and
	# all advance by the sweeps run, so without this a continuation of 1000 sweeps would hand chain 1 the seed chain 2
	# has just used, and with the same random numbers the two blocks are near copies
	if (!is.null(usr$seed)) {
		# a seed given anew is used as a fit uses it: chain k runs with seed + 1000 * (k - 1)
		.chk_seed(usr$seed, "seed", call = env)
		seeds <- as.numeric(usr$seed) + 1000 * (seq_len(chains) - 1L)
	} else if (chains > 1L && all(is.finite(seeds))) {
		# chains pooled from fits run with one seed are copies of each other: continued with one seed they would
		# stay copies and read as chains that agree. Each copy gets a seed of its own, 1000 beyond the last
		dup <- which(duplicated(seeds))
		for (j in dup) seeds[j] <- max(seeds) + 1000
		if (length(dup)) {
			shown <- as.character(dup)
			cli::cli_inform(c(
				"i" = "Chain{?s} {shown} had the seed of an earlier chain and {?was a copy/were copies} of it up to here: continued with {?a seed/seeds} of {?its/their} own, {?it is a/they are} separate chain{?s} from here on."
			), class = "lame_resume_copies")
		}
		seeds <- seeds + (max(seeds) - min(seeds))
	}
	resolved <- if (is_lame) fit$prior else NULL
	input_prior <- if (is_lame) (fit$refit_options$prior %||% args$prior %||% list()) else NULL
	args$verbose <- isTRUE(args$verbose)
	.lame_chains_run(
		if (is_lame) "lame" else "ame",
		args,
		chains,
		as.numeric(seeds),
		fit$call,
		cores = NULL,
		caller = env,
		start_list = fit$chain_start_vals,
		resolved = resolved,
		input_prior = input_prior
	)
}
