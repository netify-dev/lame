# original fit call with the arguments in `...` overwritten
#' @noRd
.update_ame_call <- function(object, ...) {
	if (is.null(object$call)) {
		.lame_abort(c(
			"No {.code call} stored on the fit object.",
			"i" = "{.fn update} needs the original call. Refit explicitly with the new arguments."
		))
	}
	cl <- object$call
	dots <- list(...)
	if (length(dots) > 0L) {
		nms <- names(dots)
		if (is.null(nms) || any(nms == "")) {
			.lame_abort("All arguments to {.fn update} must be named.")
		}
		cl <- .lame_update_args(cl, dots)
	}
	cl
}

# a saved call with the arguments of update() in their place. One given as NULL is taken out of the
# call, so that its default applies (as stats::update() does), whether or not the call held it;
# `seed = NULL` is passed on, since there NULL is a value of its own (a seed is drawn)
#' @noRd
.lame_update_args <- function(cl, args) {
	# one given as NULL never reaches the function of the call, which would refuse a name it does not take
	.lame_update_unknown(cl, names(args)[vapply(args, is.null, logical(1))], passed_on = FALSE)
	# nor is a name the function does not take left to R's own "unused argument"
	.lame_update_unknown(cl, names(args))
	for (nm in names(args)) {
		if (is.null(args[[nm]]) && !identical(nm, "seed")) {
			if (nm %in% names(cl)) cl[[nm]] <- NULL
		} else cl[nm] <- list(args[[nm]])
	}
	cl
}

# the name of the function a call is of (`f` of f(), pkg::f() and pkg:::f()), "" for any other head
#' @noRd
.lame_call_fn <- function(cl) {
	h <- cl[[1L]]
	if (is.call(h) && length(h) == 3L && as.character(h[[1L]]) %in% c("::", ":::")) h <- h[[3L]]
	if (is.name(h)) as.character(h) else ""
}

# the fitting functions a saved call may be of
.lame_fit_functions <- c("ame", "lame", "ame_als", "lame_als", "lame_multi", "ame_als_bootstrap")

# an argument given to update() that the function of the saved call does not take is refused by name
# (ame(), lame() and lame_multi() refuse it themselves, `passed_on`: all but one given as NULL, which
# is taken out of the call and never reaches them)
#' @noRd
.lame_update_unknown <- function(cl, nms, passed_on = TRUE) {
	head <- .lame_call_fn(cl)
	if (!head %in% .lame_fit_functions) return(invisible(NULL))
	takes <- names(formals(get(head, envir = asNamespace("lame"), inherits = FALSE)))
	# lame_multi() hands its `...` to lame(); the `...` of lame() and of the fast fits only refuses
	if (identical(head, "lame_multi")) takes <- union(takes, names(formals(lame)))
	if (head != "ame") takes <- setdiff(takes, "...")
	bad <- setdiff(nms, takes)
	if (("..." %in% takes && passed_on) || !length(bad)) return(invisible(NULL))
	.lame_abort_unused(c(
		"{.fn {head}} does not take {.arg {bad}}.",
		"i" = "See its help page for the arguments it takes; in {.fn update} they are named in full."
	), bad)
}

# the fitting function a saved call names is lame's own wherever the call is evaluated: another
# package attached under the same name (amen has an ame()), or lame not being attached, changes nothing
#' @noRd
.lame_bind_own <- function(cl, env) {
	h <- cl[[1L]]
	if (is.name(h) && as.character(h) %in% .lame_fit_functions) {
		assign(as.character(h), get(as.character(h), envir = asNamespace("lame"), inherits = FALSE), envir = env)
	}
	invisible(NULL)
}

# evaluate the call of update(): an object a saved argument names that no frame holds, and that the
# fit does not carry, is reported by name with the remedy
#' @noRd
.lame_update_eval <- function(cl, env, fn = "update") {
	withCallingHandlers(
		eval(cl, envir = env),
		error = function(e) {
			if (inherits(e, "rlang_error")) return(invisible(NULL))
			args <- as.list(cl)[-1L]
			named <- function(v) grepl(paste0("(^|[^[:alnum:]._])", v, "($|[^[:alnum:]._])"), conditionMessage(e))
			for (nm in names(args)) {
				if (!nzchar(nm) || !is.language(args[[nm]])) next
				vars <- .lame_expr_names(args[[nm]])
				gone <- vars[!vapply(vars, exists, logical(1), envir = env, inherits = TRUE)]
				if (any(vapply(gone, named, logical(1)))) .lame_refuse_data_missing(nm, args[[nm]], env, fn)
			}
		}
	)
}

# call plus the environment to evaluate it in: one holding the data snapshot
# when the fit used `freeze_call = TRUE`, otherwise the caller's frame
.update_ame_eval_setup <- function(object, dots, caller_env) {
	cl <- do.call(.update_ame_call, c(list(object = object), dots))
	# a fit continued from a checkpoint by an earlier release kept, as start_vals, a name of the
	# frame that continued it: the refit starts as the model's call does
	if (!"start_vals" %in% names(dots) && identical(cl$start_vals, as.name(".lame_resume_state"))) cl$start_vals <- NULL
	if (isTRUE(object$freeze_call) && !is.null(object$data_snapshot)) {
		# point the call at the frozen data, overriding any Y, Xdyad, Xrow or
		# Xcol passed through `...`
		snap_env <- new.env(parent = caller_env)
		snap_env$.lame_frozen_Y <- object$data_snapshot$Y
		snap_env$.lame_frozen_Xdyad <- object$data_snapshot$Xdyad
		snap_env$.lame_frozen_Xrow <- object$data_snapshot$Xrow
		snap_env$.lame_frozen_Xcol <- object$data_snapshot$Xcol
		cl$Y <- quote(.lame_frozen_Y)
		if (!is.null(object$data_snapshot$Xdyad)) cl$Xdyad <- quote(.lame_frozen_Xdyad)
		if (!is.null(object$data_snapshot$Xrow)) cl$Xrow <- quote(.lame_frozen_Xrow)
		if (!is.null(object$data_snapshot$Xcol)) cl$Xcol <- quote(.lame_frozen_Xcol)
		# the other arguments: what the session does not hold is taken from those the fit carries (a frozen fit
		# made inside a function)
		frozen <- c("Y", names(Filter(Negate(is.null), object$data_snapshot)))
		setup <- .fit_saved_values_env(object, cl, unique(c(names(dots), frozen)), snap_env)
		setup$values <- NULL
		setup
	} else {
		.fit_saved_values_env(object, cl, names(dots), caller_env)
	}
}

# the arguments a fitting call was given, evaluated, as given (before any reading of the input): called
# on the first line of each fit function; update() and lame_resume() take from them what the session
# does not hold (a fit made inside a function, an lapply or lame_multi())
.lame_given_args <- function(env) {
	nms <- setdiff(names(formals(sys.function(sys.parent()))), "...")
	given <- nms[!vapply(nms, function(n) eval(call("missing", as.name(n)), env), logical(1))]
	out <- stats::setNames(lapply(given, function(n) get(n, envir = env)), given)
	dots <- tryCatch(eval(quote(list(...)), env), error = .lame_halt_through(function(e) list()))
	if (length(dots) && !is.null(names(dots))) out <- c(out, dots[nzchar(names(dots))])
	lapply(out, .lame_light_function)
}

# a function given to a fit (custom_gof) is stored with it, so that update() and lame_resume() run it
# wherever the fit goes. One made inside a function call carries that call's frame and all the frame
# holds. It is stored with a frame of its own that holds only the objects its code names, as symbols
# or as strings, so the fit does not carry the rest. A function that looks names up while it runs
# (get(), eval(), do.call() ...) can reach anything in its frame and is stored as it is
.lame_lookup_calls <- strsplit(paste("get get0 mget dynGet exists eval evalq eval.parent parent.frame parent.env environment",
	"sys.call sys.function sys.frame sys.frames assign do.call match.fun UseMethod NextMethod as.environment attach source"), " ", fixed = TRUE)[[1L]]

# a frame: not the workspace, a package or base R
.lame_env_is_frame <- function(env) {
	!identical(env, globalenv()) && !identical(env, emptyenv()) && !.lame_env_is_package(env)
}

# every symbol and every string in a piece of code
.lame_code_names <- function(e) {
	if (is.symbol(e)) return(as.character(e))
	if (is.character(e)) return(e)
	if (!(is.call(e) || is.pairlist(e) || is.expression(e))) return(NULL)
	out <- character(0)
	for (i in seq_along(e)) {
		if (identical(e[[i]], quote(expr = ))) next
		out <- c(out, .lame_code_names(e[[i]]))
	}
	out
}

# `seen` pairs each frame met with the light frame that stands for it, so that functions of one
# frame share one and a function that names itself ends
.lame_light_function <- function(x, seen = NULL) {
	if (is.null(seen)) {
		seen <- new.env(parent = emptyenv())
		seen$old <- list()
		seen$new <- list()
	}
	if (is.list(x) && !is.object(x) && is.null(dim(x)) && any(vapply(x, is.function, logical(1L)))) {
		x[] <- lapply(x, .lame_light_function, seen = seen)
		return(x)
	}
	if (!is.function(x) || is.primitive(x)) return(x)
	env <- environment(x)
	if (!.lame_env_is_frame(env)) return(x)
	used <- unique(c(.lame_code_names(formals(x)), .lame_code_names(body(x))))
	if (any(used %in% .lame_lookup_calls)) return(x)
	at <- which(vapply(seen$old, identical, logical(1L), env))
	if (length(at)) {
		light <- seen$new[[at[1L]]]
	} else {
		top <- env
		while (.lame_env_is_frame(top)) top <- parent.env(top)
		light <- new.env(parent = top)
		seen$old <- c(seen$old, list(env))
		seen$new <- c(seen$new, list(light))
	}
	none <- quote(.lame_no_binding)
	for (v in setdiff(used[nzchar(used)], "...")) {
		if (exists(v, envir = light, inherits = FALSE)) next
		frame <- env
		while (.lame_env_is_frame(frame)) {
			if (exists(v, envir = frame, inherits = FALSE)) {
				# an argument of the frame's function that was never given has no value to keep
				val <- tryCatch(get(v, envir = frame, inherits = FALSE), error = .lame_halt_through(function(e) none))
				if (!identical(val, none)) {
					assign(v, val, envir = light)
					assign(v, .lame_light_function(val, seen), envir = light)
				}
				break
			}
			frame <- parent.env(frame)
		}
	}
	environment(x) <- light
	x
}

# an environment of a package or of base R (a namespace, its imports, an attached package), as against
# a frame, the workspace or an attached data object
.lame_env_is_package <- function(env) {
	if (identical(env, globalenv())) return(FALSE)
	if (isNamespace(env) || identical(env, baseenv())) return(TRUE)
	nm <- attr(env, "name", exact = TRUE)
	is.character(nm) && length(nm) == 1L && grepl("^(package|imports|tools):|^Autoloads$", nm)
}

# whether every name in an expression is held by the session as seen from `env`: bound in a frame,
# the workspace or an attached data object. A name only a package or base R holds (the `D` of stats,
# where the saved argument was a path kept under the name D) is not held
.lame_names_held <- function(expr, env) {
	all(vapply(.lame_expr_names(expr), function(v) {
		at <- env
		while (!identical(at, emptyenv())) {
			if (exists(v, envir = at, inherits = FALSE)) return(!.lame_env_is_package(at))
			at <- parent.env(at)
		}
		FALSE
	}, logical(1)))
}

# a saved argument whose names the caller's frame does not hold is taken from the evaluated
# arguments every fit carries (fit$call_values); a data argument whose names now hold other data than
# the fit was built on is taken from there too, and refused when the fit does not carry it (a fit
# saved by an earlier version)
.fit_saved_values_env <- function(object, cl, given, caller_env, fn = "update") {
	saved <- object[["call_values", exact = TRUE]]
	if (!is.list(saved) || is.null(names(saved))) saved <- NULL
	out <- list(cl = cl, envir = caller_env, user_call = cl, values = saved)
	env <- new.env(parent = caller_env)
	.lame_bind_own(cl, env)
	use_saved <- function(nm) {
		key <- paste0(".lame_saved_", nm)
		assign(key, saved[[nm]], envir = env)
		cl[[nm]] <<- as.name(key)
	}
	for (nm in setdiff(intersect(names(saved), names(cl)[-1L]), given)) {
		if (!.lame_names_held(cl[[nm]], caller_env)) use_saved(nm)
	}
	for (nm in .lame_data_changed(object, cl, given, caller_env)) {
		if (nm %in% names(saved)) use_saved(nm) else if (!.lame_names_resolve(cl[[nm]], caller_env)) {
			.lame_refuse_data_missing(nm, cl[[nm]], caller_env, fn)
		} else .lame_refuse_data_changed(nm, fn)
	}
	out$cl <- cl
	out$envir <- env
	out
}

# whether every name in an expression is held by `env`
.lame_names_resolve <- function(expr, env) {
	v <- .lame_expr_names(expr)
	all(vapply(v, exists, logical(1), envir = env, inherits = TRUE))
}

# the object names an expression reads: not the function names of its calls, nor the element names
# after $ or @ (all.vars() would count the `Y` of `dat$Y`)
.lame_expr_names <- function(e) {
	if (is.name(e)) return(setdiff(as.character(e), ""))
	if (!is.call(e)) return(character(0))
	if (identical(e[[1L]], as.name("$")) || identical(e[[1L]], as.name("@"))) return(.lame_expr_names(e[[2L]]))
	unique(unlist(lapply(as.list(e)[-1L], .lame_expr_names)))
}

# the data arguments (Y, Xdyad, Xrow, Xcol) of a saved call, not given anew, whose expression no
# longer evaluates to the data the fit was built on (by the fingerprint fit$data_print); a fit
# without a fingerprint is not checked; with unresolved = FALSE a name the session no longer holds
# is left to the caller (lame_resume() reports it as a missing object)
.lame_data_changed <- function(object, cl, given, env, print = object[["data_print", exact = TRUE]], unresolved = TRUE) {
	if (!is.list(print)) return(character(0))
	# the data arguments the fingerprint names (Y, Xdyad, Xrow, Xcol; Y_list, Xdyad_list of lame_multi())
	nms <- setdiff(intersect(names(print), names(cl)[-1L]), given)
	nms[vapply(nms, function(nm) {
		expr <- cl[[nm]]
		# arguments passed on through `...` (`..1`) have their own refusal
		if (!is.language(expr) || any(grepl("^\\.\\.[0-9]+$", all.names(expr)))) return(FALSE)
		# evaluate first: an expression may carry names of its own (the `y` of `function(y) ...`) that
		# the session does not hold and does not need
		val <- tryCatch(eval(expr, envir = env), error = .lame_halt_through(function(e) e))
		if (inherits(val, "error")) return(if (.lame_names_resolve(expr, env)) TRUE else unresolved)
		# a value that has no fingerprint (a function of the same name) is other data
		!isTRUE(tryCatch(.lame_same_print(.lame_data_print(val), print[[nm]]), error = .lame_halt_through(function(e) FALSE)))
	}, logical(1))]
}

.lame_refuse_data_changed <- function(nm, fn) {
	.lame_abort(
		c(
			"{.fn {fn}} would refit on other data: {.arg {nm}} in the saved call no longer names the data this fit was built on.",
			"i" = "Pass the data by name, as in {.code {fn}(fit, {nm} = <the data>)}; arguments given there replace the saved ones."
		),
		class = "lame_update_data_changed",
		call = NULL
	)
}

# a data argument of the saved call whose names the session no longer holds
.lame_refuse_data_missing <- function(nm, expr, env, fn) {
	v <- .lame_expr_names(expr)
	gone <- v[!vapply(v, exists, logical(1), envir = env, inherits = TRUE)]
	.lame_abort(
		c(
			"{.arg {nm}} in the saved call refers to {.code {gone}}, which this session does not hold.",
			"i" = "Recreate {cli::qty(length(gone))}{?it/them} under {cli::qty(length(gone))}{?that name/those names}, or pass {.arg {nm}} by name, as in {.code {fn}(fit, {nm} = ...)}."
		),
		class = "lame_update_missing_object",
		objects = gone,
		call = NULL
	)
}

# a fingerprint of data: dimensions, names, the count of missing values and three weighted sums,
# enough to tell whether a name still holds the data a fit was built on
.lame_data_print <- function(x) {
	if (is.null(x)) return(NULL)
	if (is.list(x) && !is.data.frame(x) && is.null(dim(x))) return(lapply(x, .lame_data_print))
	v <- suppressWarnings(as.numeric(unlist(x, use.names = FALSE)))
	ok <- !is.na(v)
	w <- ((seq_along(v) * 7919) %% 10007) / 10007
	list(dim = dim(x) %||% length(v), dimnames = dimnames(x), n_na = sum(!ok),
		sums = c(sum(v[ok]), sum(v[ok] * w[ok]), sum(abs(v[ok]))))
}

# the fingerprint of the data arguments of a fit call, NULL when one of them cannot be read
.lame_input_fingerprint <- function(Y, Xdyad, Xrow, Xcol) {
	tryCatch(.lame_data_print(list(Y = Y, Xdyad = Xdyad, Xrow = Xrow, Xcol = Xcol)), error = .lame_halt_through(function(e) NULL))
}

.lame_same_print <- function(a, b) isTRUE(all.equal(a, b, tolerance = 1e-10))

#' Update an AME / LAME fit
#'
#' S3 method for \code{\link[stats]{update}} that re-fits the model with
#' modified arguments. Reuses the original call recorded in \code{fit$call}.
#' If the fit was produced with \code{freeze_call = TRUE}, the data snapshot
#' on \code{fit$data_snapshot} is used in place of looking up names in the
#' caller's environment. A fit made inside a function that passed its
#' arguments on through \code{...} records them as \code{..1}, \code{..2},
#' ...; \code{update()} then asks for those arguments by name.
#'
#' The refit uses the data the fit was built on. An argument of the saved
#' call whose names the session does not hold (a fit made inside a function,
#' an \code{lapply()}, a loop or \code{\link{lame_multi}}) is taken from the
#' arguments the fit carries (\code{fit$call_values}, its arguments as
#' given). A data argument (\code{Y}, \code{Xdyad}, \code{Xrow},
#' \code{Xcol}) not given anew whose name now holds other data (the index of a
#' finished loop, data changed since) is taken from there too: the refit is on
#' the data the fit was built on; pass new data by name, as in
#' \code{update(fit, Y = Y_new)}. A fit that does not carry its arguments (one
#' saved by an earlier version) is refused with an error of class
#' \code{lame_update_data_changed} that asks for the data by name.
#' \code{lame_resume()} follows the same rule.
#'
#' @param object A fitted \code{ame} or \code{lame} object.
#' @param ... Named arguments to overwrite in the original call (e.g.
#'   \code{nscan = 5000}, \code{dynamic_beta = TRUE}, \code{R = 2}). An
#'   argument given as \code{NULL} is taken out of the call, so that its default
#'   applies; \code{seed = NULL} is passed on (a seed is drawn and recorded in
#'   the call of the refit).
#' @param evaluate Logical: if \code{TRUE} (default), evaluate the updated
#'   call and return the new fit; if \code{FALSE}, return the unevaluated
#'   call.
#'
#' @return A new fitted object, or (when \code{evaluate = FALSE}) the
#'   modified call. A saved call that holds arguments passed on through
#'   \code{...} by the function that made the fit is refused (class
#'   \code{lame_update_dots}); pass those arguments by name. When the fit
#'   wrote log-likelihood chunks (\code{save_log_lik = "chunked"}) to a
#'   directory named in its call and they are still there, the refit writes
#'   its own to \code{<log_lik_path>_update<k>}, so the original fit stays
#'   readable; a \code{log_lik_path} given anew is used as given.
#'
#' @examples
#' \donttest{
#' data(YX_bin_list)
#' # chains = 1 keeps the example short; the default runs two chains and compares them
#' fit <- lame(lapply(YX_bin_list$Y, function(y) 1 * (y > 0)), YX_bin_list$X, family = "binary",
#'             burn = 5, nscan = 20, odens = 1, verbose = FALSE, chains = 1)
#' # toggle dynamic_beta on without rewriting the whole call
#' fit_dyn <- update(fit, dynamic_beta = "dyad")
#' dim(fit_dyn$BETA)  # 3-D now
#' }
#'
#' @method update ame
#' @export
update.ame <- function(object, ..., evaluate = TRUE) {
	# argument checks (R/check_args.R)
	.chk_flag(evaluate)
	# called inline so parent.frame() is the user's frame and names such as
	# `dat$Y` resolve
	setup <- .update_ame_eval_setup(object, list(...), parent.frame())
	# the refit writes its likelihood chunks beside those of the fit it is made from, never over them
	beside <- .lame_update_beside(object, setup$cl, names(list(...)), setup$envir)
	if (!is.null(beside)) setup$cl["log_lik_path"] <- list(beside)
	if (!isTRUE(evaluate)) return(setup$cl)
	.update_ame_refuse_dots(setup$cl)
	res <- .lame_update_eval(setup$cl, setup$envir)
	# the refit keeps the user's call and the evaluated arguments, so it can be updated again
	if (!is.null(setup$values) && inherits(res, "ame") && is.call(res$call)) {
		res$call <- .lame_update_user_call(setup$user_call, res$call)
		vals <- setup$values
		# with the directory its chunks went to
		if (!is.null(beside)) {
			res$call["log_lik_path"] <- list(beside)
			vals["log_lik_path"] <- list(beside)
		}
		dots <- list(...)
		for (nm in names(dots)) {
			if (is.null(dots[[nm]]) && !identical(nm, "seed")) vals[[nm]] <- NULL else vals[nm] <- list(dots[[nm]])
		}
		# `seed = NULL` given to update(): the seed that was drawn, as the refit's call records it
		if ("seed" %in% names(dots) && is.null(dots[["seed"]]) && is.numeric(res$call$seed)) vals["seed"] <- list(res$call$seed)
		res$call_values <- vals
	}
	res
}

# update(): the directory a refit writes its likelihood chunks to when the saved call would send them
# to the directory of the fit it is made from (the files that fit recorded, R/fit_record.R, still on
# disk) and no path is given anew: <log_lik_path>_update<k>, beside the original. NULL otherwise
#' @noRd
.lame_update_beside <- function(object, cl, given, env) {
	if ("log_lik_path" %in% given || is.null(cl[["log_lik_path"]])) return(NULL)
	strip <- function(p) sub("[/\\\\]+$", "", p)
	# the sampler fits the object holds: itself, or the panels of lame_multi()
	fits <- if (inherits(object, "ame")) list(object) else Filter(function(f) inherits(f, "ame"), unclass(object)[["fits"]])
	own <- strip(unique(unlist(lapply(fits, function(f) .lame_record(f)[["files"]][["log_lik_path"]]))))
	own <- own[file.exists(own)]
	if (!length(own)) return(NULL)
	path <- tryCatch(eval(cl[["log_lik_path"]], envir = env), error = .lame_halt_through(function(e) NULL))
	if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path)) return(NULL)
	full <- strip(if (grepl("^([/\\\\~]|[A-Za-z]:)", path)) path else file.path(getwd(), path))
	# the directory of the call, or that of one of its panels and chains (<path>_panel<k>_chain<k>)
	untag <- function(p) sub("(_panel[0-9]+)?(_chain[0-9]+)?((\\.[^./\\\\]+)?)$", "\\3", p)
	if (!full %in% c(own, untag(own))) return(NULL)
	.lame_path_beside(sub("_update[0-9]+$", "", full), "_update")
}

# a path beside `path` that no file or directory holds yet: <path><tag><k> for the first free k
#' @noRd
.lame_path_beside <- function(path, tag) {
	path <- sub("[/\\\\]+$", "", path)
	taken <- list.files(dirname(path))
	k <- 1L
	while (any(startsWith(taken, paste0(basename(path), tag, k)))) k <- k + 1L
	paste0(path, tag, k)
}

# the call a refit keeps: the call as the user wrote it, with the seed that was drawn for the refit
# where the user asked for one (seed = NULL), as the fitting functions record it
#' @noRd
.lame_update_user_call <- function(user_call, evaluated) {
	if ("seed" %in% names(user_call) && is.null(user_call$seed) && is.call(evaluated) && !is.null(evaluated$seed)) {
		user_call["seed"] <- list(evaluated$seed)
	}
	user_call
}

# a fit made inside a function that passed its arguments on through `...` records `..1`, `..2`, ...
# in its call, which no frame of the user's session holds: name the arguments to pass by name
.update_ame_refuse_dots <- function(cl) {
	args <- as.list(cl)[-1L]
	dotted <- vapply(args, function(a) any(grepl("^\\.\\.[0-9]+$", all.names(a))), logical(1))
	if (!any(dotted)) return(invisible(NULL))
	nms <- names(args)[dotted]
	.lame_abort(c(
		"The saved call holds {.arg {nms}} as passed on through {.code ...} by the function that made the fit, so {.fn update} cannot find {?it/them}.",
		"i" = "Pass {.arg {nms}} to {.fn update} by name (as in {.code update(fit, {nms[1]} = ...)}); arguments given there replace the saved ones."
	), class = "lame_update_dots", call = NULL)
}

#' @rdname update.ame
#' @method update lame
#' @export
update.lame <- update.ame

# a logical matrix or array, or a list of them, as numbers (TRUE 1, FALSE 0, NA kept)
.lame_logical_numeric <- function(Y) {
	num <- function(y) {
		if (is.logical(y) && !is.null(dim(y))) storage.mode(y) <- "double"
		y
	}
	if (is.list(Y) && is.null(dim(Y)) && !inherits(Y, "netify")) {
		at <- attributes(Y)
		Y <- lapply(Y, num)
		attributes(Y) <- at
		return(Y)
	}
	num(Y)
}
