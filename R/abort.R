# every deliberate stop of the package goes through here and carries the class `lame_error`, so
# a caller (and the test harness) can tell a refusal of the package from an error inside R. the stop is
# reported as coming from the function the user called (.lame_user_frame), not from the helper that
# found the problem
.lame_abort <- function(message, ..., class = NULL, call = .envir, .envir = parent.frame()) {
	if (is.environment(call)) call <- .lame_user_frame(call)
	cli::cli_abort(message, ..., class = c(class, "lame_error"), call = call, .envir = .envir)
}

# the frame of the function the user called: the outermost frame on the stack whose function belongs
# to this package (an S3 method's frame carries the call to its generic); `default` when there is none
.lame_user_frame <- function(default = parent.frame()) {
	ns <- topenv(environment(.lame_abort))
	for (i in seq_len(sys.nframe())) {
		env <- environment(sys.function(i))
		if (is.environment(env) && identical(topenv(env), ns)) return(sys.frame(i))
	}
	default
}

# TRUE for a condition that ends the call wherever it is raised: a user interrupt (R's, or the sampler's
# of class lame_interrupted) and a time limit reached (setTimeLimit(), setSessionTimeLimit()), an error of
# R recognised by its message as R translates it, also where R hands the message on inside another
# error's (a namespace whose loading the limit stopped: ".onLoad failed in loadNamespace() ... error:
# reached elapsed time limit"); also a condition that carries one of these up its chain of `parent`
# conditions (an error of another package raised around it, as rlang's)
.lame_halts <- function(cnd) {
	limits <- gettext(c(
		"reached elapsed time limit", "reached CPU time limit",
		"reached session elapsed time limit", "reached session CPU time limit"
	), domain = "R")
	while (inherits(cnd, "condition")) {
		if (inherits(cnd, c("interrupt", "lame_interrupted"))) return(TRUE)
		if (inherits(cnd, "error")) {
			msg <- paste(conditionMessage(cnd), collapse = "\n")
			for (lim in limits) if (grepl(lim, msg, fixed = TRUE, useBytes = TRUE)) return(TRUE)
		}
		cnd <- cnd$parent
	}
	FALSE
}

# a handler for tryCatch(error = ) that raises again a condition that ends the call (.lame_halts) and
# hands every other error to `handler`
.lame_halt_through <- function(handler) {
	force(handler)
	function(e) {
		if (.lame_halts(e)) stop(e)
		handler(e)
	}
}

# TRUE when package `pkg` is available: its namespace is loaded, else loads (as requireNamespace(pkg,
# quietly = TRUE)); FALSE when loading it fails. A condition that ends the call (.lame_halts) and
# strikes as it loads ends the call here too. R can also report a time limit that stops the loading as
# a failure of the load ("unable to load R code in package ..."), which says nothing about the
# package: when the package loads at a second attempt, the first failure ends the call as R raised it
.lame_has_pkg <- function(pkg) {
	if (isNamespaceLoaded(pkg)) return(TRUE)
	load <- function() tryCatch({
		loadNamespace(pkg)
		TRUE
	}, error = .lame_halt_through(function(e) e))
	first <- load()
	if (isTRUE(first)) return(TRUE)
	if (isTRUE(load())) stop(first)
	FALSE
}

# a step that needs the suggested package `pkg` is refused when the package cannot be loaded: it is not
# installed, or it is installed and something it needs is missing. `what` ends the first sentence
# ("for ...", "to ...")
.lame_need_pkg <- function(pkg, what) {
	if (.lame_has_pkg(pkg)) return(invisible(NULL))
	.lame_abort(c(
		"The {.pkg {pkg}} package is needed {what} and could not be loaded.",
		"i" = "Install it with {.code install.packages(\"{pkg}\")}; when it is installed, {.code library({pkg})} shows what is missing."
	), class = "lame_package_needed", call = NULL)
}
