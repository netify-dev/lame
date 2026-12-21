# safe evaluation of user-supplied `custom_gof` functions; failures are counted and reported once
# after fitting

#' @noRd
.new_custom_gof_err_tracker <- function() {
	env <- new.env(parent = emptyenv())
	env$count <- 0L
	env$first_msg <- NULL
	env
}

#' @noRd
.record_custom_gof_err <- function(tracker, e) {
	tracker$count <- tracker$count + 1L
	if (is.null(tracker$first_msg)) {
		tracker$first_msg <- conditionMessage(e)
	}
}

# warn at most once per fit location so a broken custom_gof does not flood the console
#' @noRd
.maybe_warn_custom_gof <- function(tracker, where = "MCMC") {
	if (!is.environment(tracker) || isTRUE(tracker$count == 0L)) return(invisible(NULL))
	.custom_gof_failed_warn(tracker$count, tracker$first_msg, where)
}

# the warning of a statistic that failed on `count` calls; it carries the count, the first error and
# the place, so the chains of one fit give one warning with their total (.lame_chains_resignal)
#' @noRd
.custom_gof_failed_warn <- function(count, first_msg, where) {
	cli::cli_warn(c(
		"!" = "{.arg custom_gof} failed on {.val {count}} {where} {cli::qty(count)}call{?s}; affected GOF entries set to {.val NA}.",
		"i" = "First error: {first_msg}",
		"i" = "Check your {.arg custom_gof} function: it must accept a single matrix {.arg Y} and return a numeric scalar (or named numeric vector for multi-statistic mode)."
	), class = "lame_custom_gof_failed", count = count, first_msg = first_msg, where = where)
	invisible(NULL)
}

# the fit `expr` gives, with the warning of failed custom statistics it raised kept on it and not yet
# said: an automatic extension replaces the fit of one block by that of a later one, and the warning
# said is that of the fit returned (.custom_gof_warn_kept)
#' @noRd
.custom_gof_keep_warning <- function(expr) {
	kept <- NULL
	fit <- withCallingHandlers(expr, lame_custom_gof_failed = function(w) {
		kept <<- w
		invokeRestart("muffleWarning")
	})
	if (!is.null(kept) && is.list(fit)) attr(fit, "lame_custom_gof_failed") <- kept[c("count", "first_msg", "where")]
	fit
}

# the fit without the kept warning, which is said now
#' @noRd
.custom_gof_warn_kept <- function(fit) {
	kept <- attr(fit, "lame_custom_gof_failed", exact = TRUE)
	if (is.null(kept)) return(fit)
	attr(fit, "lame_custom_gof_failed") <- NULL
	.custom_gof_failed_warn(kept$count, kept$first_msg, kept$where)
	fit
}

# whether `v` is what a custom statistic may return: numbers in a plain vector, `n` of them when `n` is given
#' @noRd
.custom_gof_numbers <- function(v, n = NULL) {
	is.numeric(v) && is.null(dim(v)) && length(v) >= 1L && (is.null(n) || length(v) == n)
}

# the value of the user's statistic `fun` on the network `Y`; anything but `n` numbers is an error that
# says what came back, so every caller counts it as a failed call
#' @noRd
.custom_gof_value <- function(fun, Y, n = NULL) {
	v <- fun(Y)
	if (!.custom_gof_numbers(v, n)) {
		want <- if (is.null(n)) "numbers" else if (n == 1L) "one number" else paste(n, "numbers")
		stop("custom_gof returned ", .chk_describe(v), " instead of ", want, ".", call. = FALSE)
	}
	v
}

# `custom_gof` (a function or a list of functions) with a random-number stream of its own: each call
# draws from that stream, which goes on from call to call, and leaves the stream of the fit as it was,
# so the draws of a fit are the same whatever the statistics draw
#' @noRd
.custom_gof_own_stream <- function(custom_gof) {
	own <- NULL
	wrap <- function(fun) {
		if (!is.function(fun)) return(fun)
		function(Y) {
			had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
			old_seed <- if (had_seed) get(".Random.seed", envir = globalenv(), inherits = FALSE)
			on.exit({
				own <<- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
				.core_seed_restore(had_seed, old_seed)
			})
			# the first call starts the stream from a seed drawn off the fit's stream, which is then put back
			if (is.null(own)) set.seed(.lame_seed_draw()) else assign(".Random.seed", own, envir = globalenv())
			fun(Y)
		}
	}
	if (is.function(custom_gof)) wrap(custom_gof) else if (is.list(custom_gof)) lapply(custom_gof, wrap) else custom_gof
}
