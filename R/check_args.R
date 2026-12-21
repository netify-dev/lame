# typed checks of the arguments of the exported functions and methods
#
# a value of the wrong kind stops at the entry point with the classes `lame_bad_argument` and
# `lame_error`, a message that names the argument, says what it accepts and what it was given.
# each check returns its value invisibly (`.chk_choice()` returns the matched choice), so a
# function can validate in place or assign the normalised value

# a short description of a value for the message; a classed value (a date, a time, a time difference,
# a factor, a data frame) is named by its class
.chk_describe <- function(x) {
	n_of <- function(k) sprintf("%d value%s", k, if (k == 1L) "" else "s")
	out <- if (is.null(x)) {
		"`NULL`"
	} else if (is.function(x)) {
		"a function"
	} else if (is.factor(x)) {
		sprintf("a factor of %s with %d level%s", n_of(length(x)), nlevels(x), if (nlevels(x) == 1L) "" else "s")
	} else if (inherits(x, c("Date", "POSIXt", "difftime"))) {
		cls <- if (inherits(x, "POSIXct")) "POSIXct" else if (inherits(x, "POSIXlt")) "POSIXlt" else class(x)[1L]
		first <- if (length(x)) paste0(", the first ", format(x[1L])) else ""
		sprintf("a %s vector of %s%s", cls, n_of(length(x)), first)
	} else if (is.data.frame(x)) {
		sprintf("a data frame with %d row%s", nrow(x), if (nrow(x) == 1L) "" else "s")
	} else if (is.list(x)) {
		sprintf("a list of length %d", length(x))
	} else if (is.array(x) && length(dim(x)) >= 2L) {
		sprintf("a %s %s %s", paste(dim(x), collapse = " x "), typeof(x), if (length(dim(x)) == 2L) "matrix" else "array")
	} else if (is.atomic(x) && !is.null(dim(x))) {
		# one dimension: a table of counts, or an array
		sprintf("a %s of %s", if (inherits(x, "table")) "table" else paste("one-dimensional", typeof(x), "array"), n_of(length(x)))
	} else if (is.atomic(x) && length(x) == 0L) {
		sprintf("an empty %s vector", typeof(x))
	} else if (is.atomic(x) && length(x) == 1L) {
		if (is.na(x)) {
			if (is.character(x)) "`NA_character_`" else "`NA`"
		} else if (is.character(x)) {
			sprintf("the string \"%s\"", substr(x, 1L, 40L))
		} else if (is.logical(x)) {
			sprintf("`%s`", x)
		} else if (is.numeric(x)) {
			sprintf("the number %s", format(x, digits = 6L))
		} else {
			sprintf("a %s value", typeof(x))
		}
	} else if (is.atomic(x) && is.object(x)) {
		sprintf("a %s vector of %s", class(x)[1L], n_of(length(x)))
	} else if (is.atomic(x)) {
		sprintf("a %s vector of length %d", typeof(x), length(x))
	} else {
		sprintf("an object of class %s", paste(class(x), collapse = "/"))
	}
	# the text goes through cli, so braces in a user's string are escaped
	gsub("}", "}}", gsub("{", "{{", out, fixed = TRUE), fixed = TRUE)
}

# the refusal of every check
.chk_fail <- function(arg, what, x, call, extra = NULL, env = parent.frame(), class = NULL) {
	e <- new.env(parent = env)
	e$arg <- arg
	e$given <- .chk_describe(x)
	.lame_abort(
		c(paste0("{.arg {arg}} must be ", what, "."), "x" = "It is {given}.", extra),
		class = c(class, "lame_bad_argument"),
		call = call,
		.envir = e
	)
}

# the object a function works on, a fit or another result of the package, is a list: any other value
# is refused by what it is, before the function reads from it
.chk_fit_object <- function(x, arg = deparse(substitute(x)), what = "a fit of {.fn ame} or {.fn lame}", call = parent.frame()) {
	if (is.list(x) && !is.data.frame(x)) return(invisible(x))
	.chk_fail(arg, what, x, call, class = "lame_not_a_fit")
}

# a list of sampler fits, one per chain; one fit, or a list that holds anything else, is refused
.chk_fit_list <- function(x, arg = deparse(substitute(x)), call = parent.frame()) {
	is_fit <- function(f) inherits(f, c("ame", "lame"))
	what <- "a list of fits of {.fn ame} or {.fn lame}, one per chain"
	if (is_fit(x)) {
		.chk_fail(arg, what, x, call, class = "lame_not_a_fit",
			extra = c("i" = "This is one fit. A fit of several chains ({.code chains = 2} or more) is returned with its chains combined."))
	}
	if (!is.list(x) || is.data.frame(x) || !all(vapply(x, is_fit, logical(1L)))) .chk_fail(arg, what, x, call, class = "lame_not_a_fit")
	invisible(x)
}

# one network as a numeric matrix: a matrix, a matrix of the Matrix package or a numeric data frame
.chk_one_network <- function(x, arg = deparse(substitute(x)), call = parent.frame()) {
	# the name is read before the value is replaced
	force(arg)
	x <- .lame_plain_one(x)
	if (is.matrix(x)) .lame_require_numeric_Y(x)
	if (!((is.numeric(x) || is.logical(x)) && is.matrix(x) && all(dim(x) > 0L))) .chk_fail(arg, "one network: a numeric matrix", x, call)
	x
}

# a vector of one value per actor
.chk_actor_vector <- function(x, arg = deparse(substitute(x)), what = "a numeric vector with one value per actor", call = parent.frame()) {
	if (!(is.atomic(x) && is.null(dim(x)) && !is.null(x))) .chk_fail(arg, what, x, call)
	invisible(x)
}

# a single number of the given kind; `NA` is never a number here. a length-one number with a dim
# attribute (array(1), a 1 x 1 matrix) is a number
.chk_is_number <- function(x) {
	is.numeric(x) && !is.factor(x) && length(x) == 1L && (is.null(dim(x)) || all(dim(x) == 1L)) && !is.na(x)
}

# one value of a type with a dim attribute (array("normal"), a 1 x 1 logical matrix): read as the
# value itself, as a number is (.chk_is_number)
.chk_is_one_with_dim <- function(x, is_type) {
	is_type(x) && length(x) == 1L && !is.null(dim(x)) && all(dim(x) == 1L)
}

# such a value read as the plain value, in `x` and in the caller's variable (.chk_drop_dim)
.chk_undim <- function(x, is_type, arg, call) {
	if (.chk_is_one_with_dim(x, is_type)) .chk_drop_dim(x, arg, call) else x
}

# a length-one number with a dim attribute read as a plain number in the caller's variable of that
# name (in `call`, the caller's frame), as .chk_flag() does for 0 and 1
.chk_drop_dim <- function(x, arg, call) {
	if (is.null(dim(x))) return(x)
	v <- as.vector(x)
	names(v) <- NULL
	.chk_set_in(arg, x, v, call)
}

# the caller's variable `arg` (in `call`, the caller's frame) set to `v` when it still holds `x`; gives `v`
.chk_set_in <- function(arg, x, v, call) {
	if (is.environment(call) && exists(arg, envir = call, inherits = FALSE) &&
			identical(get(arg, envir = call), x)) assign(arg, v, envir = call)
	v
}

# one TRUE or FALSE; the numbers 0 and 1 are read as FALSE and TRUE, and the caller's variable of
# that name (in `call`, the caller's frame) is set to the logical so the code below reads it as one
.chk_flag <- function(x, arg = deparse(substitute(x)), null_ok = FALSE, call = parent.frame()) {
	force(arg)
	if (null_ok && is.null(x)) return(invisible(x))
	x <- .chk_undim(x, is.logical, arg, call)
	if (.chk_is_number(x) && x %in% c(0, 1)) {
		return(invisible(.chk_set_in(arg, x, as.vector(x) == 1, call)))
	}
	if (!(is.logical(x) && length(x) == 1L && is.null(dim(x)) && !is.na(x))) {
		.chk_fail(arg, paste0("{.code TRUE} or {.code FALSE}", if (null_ok) " or {.code NULL}"), x, call)
	}
	invisible(x)
}

# a user's GOF statistic (a function, or a list of functions of one number each) called once on
# the observed network (of the period `period` when given) before any draw: an error, or anything
# but numbers, stops here; a failure on a later replicate is skipped and counted. Returns the
# observed value of a function, NULL for a list
.chk_custom_gof_obs <- function(custom_gof, Y, arg = "custom_gof", call = parent.frame(), period = NULL) {
	if (is.null(custom_gof)) return(invisible(NULL))
	funs <- if (is.function(custom_gof)) list(custom_gof) else custom_gof
	scalar <- !is.function(custom_gof)
	net <- if (is.null(period)) "the observed network" else paste0("the observed network of period ", period)
	for (i in seq_along(funs)) {
		e <- new.env(parent = baseenv())
		e$arg <- if (scalar) sprintf("%s[[%d]]", arg, i) else arg
		e$want <- if (scalar) "one number" else "a numeric vector"
		e$net <- net
		out <- tryCatch(funs[[i]](Y), error = .lame_halt_through(function(err) err))
		if (inherits(out, "error")) {
			e$msg <- conditionMessage(out)
			.lame_abort(c("{.arg {arg}} must return {want} for {net}.",
				"x" = "It failed on {net}: {msg}"), class = "lame_bad_argument", call = call, .envir = e)
		}
		if (!.custom_gof_numbers(out, if (scalar) 1L)) {
			e$given <- .chk_describe(out)
			.lame_abort(c("{.arg {arg}} must return {want} for {net}.",
				"x" = "On {net} it returned {given}."), class = "lame_bad_argument", call = call, .envir = e)
		}
	}
	invisible(if (scalar) NULL else out)
}

# a NULL seed: one seed drawn from the session's random numbers, so an outer set.seed() governs it
.lame_seed_draw <- function() sample.int(.Machine$integer.max, 1L)

# a fit's call with a NULL seed records the seed drawn for it (`seed` of `env`), so update() and
# lame_resume() rerun the same chain
.lame_seed_in_call <- function(cl, env = parent.frame()) {
	if ("seed" %in% names(cl) && is.null(cl[["seed"]])) {
		s <- get0("seed", envir = env, inherits = FALSE)
		if (is.numeric(s) && length(s) == 1L) cl[["seed"]] <- s
	}
	cl
}

# a finite number, optionally within bounds (open or closed)
.chk_number <- function(x, arg = deparse(substitute(x)), lower = -Inf, upper = Inf, lower_open = FALSE,
		upper_open = FALSE, finite = TRUE, null_ok = FALSE, na_ok = FALSE, call = parent.frame()) {
	if (null_ok && is.null(x)) return(invisible(x))
	if (na_ok && length(x) == 1L && is.atomic(x) && !is.factor(x) && is.na(x) && !is.nan(x) && !is.character(x)) return(invisible(x))
	ok <- .chk_is_number(x) && (!finite || is.finite(x)) &&
		(if (lower_open) x > lower else x >= lower) && (if (upper_open) x < upper else x <= upper)
	if (!isTRUE(ok)) {
		what <- .chk_range_text("a single", if (finite) "finite number" else "number", lower, upper, lower_open, upper_open)
		if (null_ok) what <- paste0(what, " or {.code NULL}")
		if (na_ok) what <- paste0(what, " or {.code NA}")
		.chk_fail(arg, what, x, call)
	}
	invisible(.chk_drop_dim(x, arg, call))
}

# a whole number at least `min` (and at most `max`)
.chk_count <- function(x, arg = deparse(substitute(x)), min = 0, max = Inf, null_ok = FALSE, inf_ok = FALSE,
		call = parent.frame()) {
	if (null_ok && is.null(x)) return(invisible(x))
	ok <- .chk_is_number(x) && !is.nan(x) && x >= min && x <= max &&
		(if (is.infinite(x)) inf_ok else x == round(x))
	if (!isTRUE(ok)) {
		what <- paste0(
			if (is.finite(max)) sprintf("a single integer from %s to %s", format(min), format(max))
			else if (min == 0) "a single non-negative integer (at least 0)" else if (min == 1) "a single positive integer (at least 1)"
			else sprintf("a single integer of at least %s", format(min)),
			if (inf_ok) " (or {.code Inf})", if (null_ok) " or {.code NULL}")
		.chk_fail(arg, what, x, call)
	}
	invisible(.chk_drop_dim(x, arg, call))
}

# digits of a print or summary method: NULL stands for the method's default, as in base R
.chk_digits <- function(x, arg = deparse(substitute(x)), call = parent.frame()) {
	if (is.null(x)) {
		v <- eval(formals(sys.function(sys.parent()))[[arg]], envir = call)
		if (is.null(v)) v <- getOption("digits")
		assign(arg, v, envir = call)
		return(invisible(v))
	}
	.chk_count(x, arg, call = call)
}

# a probability (closed, or open at either end)
.chk_prob <- function(x, arg = deparse(substitute(x)), lower_open = FALSE, upper_open = FALSE, null_ok = FALSE,
		call = parent.frame()) {
	.chk_number(x, arg = arg, lower = 0, upper = 1, lower_open = lower_open, upper_open = upper_open,
		null_ok = null_ok, call = call)
}

# numbers (a vector), each finite and within bounds
.chk_numbers <- function(x, arg = deparse(substitute(x)), lower = -Inf, upper = Inf, lower_open = FALSE,
		upper_open = FALSE, len = NULL, min_len = 1L, null_ok = FALSE, whole = FALSE, call = parent.frame()) {
	if (null_ok && is.null(x)) return(invisible(x))
	ok <- is.numeric(x) && !is.factor(x) && is.null(dim(x)) && length(x) >= min_len &&
		(is.null(len) || length(x) == len) && !anyNA(x) && all(is.finite(x)) &&
		all(if (lower_open) x > lower else x >= lower) && all(if (upper_open) x < upper else x <= upper) &&
		(!whole || all(x == round(x)))
	if (!isTRUE(ok)) {
		what <- .chk_range_text(if (is.null(len)) "a vector of" else sprintf("a vector of %d", len),
			if (whole) "whole numbers" else "finite numbers", lower, upper, lower_open, upper_open)
		if (null_ok) what <- paste0(what, " or {.code NULL}")
		.chk_fail(arg, what, x, call)
	}
	invisible(x)
}

.chk_range_text <- function(lead, noun, lower, upper, lower_open, upper_open) {
	if (identical(lower, 0) && !is.finite(upper)) {
		return(paste0(lead, " ", if (lower_open) "positive " else "non-negative ", noun))
	}
	rng <- if (is.finite(lower) && is.finite(upper)) {
		sprintf(" in %s%s, %s%s", if (lower_open) "(" else "[", format(lower), format(upper), if (upper_open) ")" else "]")
	} else if (is.finite(lower)) {
		sprintf(" %s %s", if (lower_open) "above" else "of at least", format(lower))
	} else if (is.finite(upper)) {
		sprintf(" %s %s", if (upper_open) "below" else "of at most", format(upper))
	} else ""
	paste0(lead, " ", noun, rng)
}

# one string (no NA, optionally not empty)
.chk_string <- function(x, arg = deparse(substitute(x)), null_ok = FALSE, nonempty = TRUE, call = parent.frame()) {
	force(arg)
	if (null_ok && is.null(x)) return(invisible(x))
	x <- .chk_undim(x, is.character, arg, call)
	if (!(is.character(x) && length(x) == 1L && is.null(dim(x)) && !is.na(x) && (!nonempty || nzchar(x)))) {
		.chk_fail(arg, paste0("a single ", if (nonempty) "non-empty ", "string", if (null_ok) " or {.code NULL}"), x, call)
	}
	invisible(x)
}

# `x` as character, given back also to the caller's argument `arg` in `call` when it still holds `x`
.chk_as_character_in <- function(x, arg, call) .chk_set_in(arg, x, as.character(x), call)

# strings (a character vector without NA)
.chk_strings <- function(x, arg = deparse(substitute(x)), null_ok = FALSE, min_len = 1L, call = parent.frame()) {
	force(arg)
	if (null_ok && is.null(x)) return(invisible(x))
	# a factor is read as its labels, and an empty selection of any type (integer(0), what which()
	# returns) as character(0) where an empty selection is taken
	if ((is.factor(x) && is.null(dim(x))) || (min_len == 0L && !is.null(x) && is.atomic(x) && !length(x) && !is.character(x))) {
		x <- .chk_as_character_in(x, arg, call)
	}
	if (!(is.character(x) && is.null(dim(x)) && length(x) >= min_len && !anyNA(x))) {
		.chk_fail(arg, paste0("a character vector without {.code NA}", if (null_ok) " or {.code NULL}"), x, call)
	}
	invisible(x)
}

# a seed: one whole number in the integer range
.chk_seed <- function(x, arg = deparse(substitute(x)), null_ok = FALSE, call = parent.frame()) {
	if (null_ok && is.null(x)) return(invisible(x))
	ok <- .chk_is_number(x) && is.finite(x) && x == round(x) && abs(x) <= .Machine$integer.max
	if (!isTRUE(ok)) .chk_fail(arg, paste0("a single integer (a seed)", if (null_ok) " or {.code NULL}"), x, call)
	invisible(x)
}

# a list (or NULL); a data frame is not a list here
# a list whose entries are read by name names each entry once: a second entry of one name would be read in
# place of the first or beside it (two columns of one name), so it is refused
.chk_names_once <- function(x, arg, what, call) {
	nm <- names(x)
	if (!is.list(x) || is.null(nm)) return(invisible(x))
	dup <- unique(nm[nzchar(nm) & duplicated(nm)])
	if (length(dup)) {
		e <- new.env()
		e$arg <- arg; e$dup <- dup; e$what <- what
		.lame_abort(c(
			"Each {what} of {.arg {arg}} needs its own name; {.val {dup}} {?is/are} used more than once.",
			"i" = "Give each {what} once, under its own name."
		), class = "lame_bad_argument", call = call, .envir = e)
	}
	invisible(x)
}

.chk_list <- function(x, arg = deparse(substitute(x)), null_ok = FALSE, call = parent.frame()) {
	if (null_ok && is.null(x)) return(invisible(x))
	if (!is.list(x) || is.data.frame(x)) .chk_fail(arg, paste0("a list", if (null_ok) " or {.code NULL}"), x, call)
	invisible(x)
}

# one of a set of strings, the replacement of match.arg(): without `choices` the choices are the
# default of the caller's formal, and a value equal to that default (or NULL) is its first element
.chk_choice <- function(x, choices = NULL, arg = deparse(substitute(x)), null_ok = FALSE, several_ok = FALSE,
		call = parent.frame()) {
	force(arg)
	if (is.null(choices)) {
		sys_p <- sys.parent()
		fml <- formals(sys.function(sys_p))
		choices <- eval(fml[[arg]], envir = sys.frame(sys_p))
	}
	if (is.null(x)) return(if (null_ok) NULL else choices[1L])
	x <- .chk_undim(x, is.character, arg, call)
	if (!several_ok && is.character(x) && identical(x, choices)) return(choices[1L])
	ok <- is.character(x) && is.null(dim(x)) && length(x) >= 1L && !anyNA(x) && (several_ok || length(x) == 1L)
	i <- if (ok) pmatch(x, choices, nomatch = 0L, duplicates.ok = TRUE) else 0L
	if (!ok || any(i == 0L)) {
		what <- paste0(if (several_ok) "one or more of " else "one of ", "{.or {.val {choices}}}")
		if (null_ok) what <- paste0(what, " or {.code NULL}")
		.chk_fail(arg, what, x, call)
	}
	choices[i]
}

# an argument without a default that the caller did not give
.chk_present <- function(arg, what, call = parent.frame()) {
	if (eval(base::call("missing", as.name(arg)), envir = call)) {
		.lame_abort(c(paste0("{.arg {arg}} is required: ", what, "."), "x" = "It is missing."), class = "lame_bad_argument", call = call)
	}
	invisible(TRUE)
}

# the arguments shared by the fit functions (ame, lame, ame_als, lame_als): one check per argument
# the caller gave; a missing argument keeps its default and is not forced here, so missing() and
# match.call() of the caller are unchanged
.chk_fit_specs <- list(
	Y = function(x, a, cl) .chk_network(.lame_plain_data(x), a, call = cl),
	Xdyad = function(x, a, cl) .chk_covariate(.lame_plain_data(x), a, "dyad", Y = .lame_plain_data(.chk_get0("Y", cl)), call = cl),
	Xrow = function(x, a, cl) {
		Y <- .lame_plain_data(.chk_get0("Y", cl))
		.chk_covariate(.lame_plain_data(.chk_number_ids(x, Y, 1L)), a, "row", Y = Y, call = cl)
	},
	Xcol = function(x, a, cl) {
		Y <- .lame_plain_data(.chk_get0("Y", cl))
		.chk_covariate(.lame_plain_data(.chk_number_ids(x, Y, 2L)), a, "col", Y = Y, call = cl)
	},
	rvar = function(x, a, cl) .chk_flag(x, a, call = cl),
	cvar = function(x, a, cl) .chk_flag(x, a, call = cl),
	dcor = function(x, a, cl) .chk_flag(x, a, call = cl),
	nvar = function(x, a, cl) .chk_flag(x, a, call = cl),
	R = function(x, a, cl) .chk_count(x, a, call = cl),
	R_row = function(x, a, cl) .chk_count(x, a, null_ok = TRUE, call = cl),
	R_col = function(x, a, cl) .chk_count(x, a, null_ok = TRUE, call = cl),
	family = function(x, a, cl) .chk_string(x, a, call = cl),
	intercept = function(x, a, cl) .chk_flag(x, a, call = cl),
	symmetric = function(x, a, cl) .chk_flag(x, a, call = cl),
	prior = function(x, a, cl) {
		.chk_list(x, a, null_ok = TRUE, call = cl)
		.chk_names_once(x, a, "entry", cl)
	},
	g = function(x, a, cl) {
		if (length(x) == 1L && is.atomic(x) && !is.factor(x) && !is.character(x) && is.na(x) && !is.nan(x)) return(invisible(x))
		ok <- is.numeric(x) && !is.factor(x) && is.null(dim(x)) && length(x) >= 1L && !anyNA(x) && all(is.finite(x)) && all(x > 0)
		if (!ok) {
			# the normal family's refusal keeps its own class as well (R/ame_normal_reciprocity.R)
			fam <- .chk_get0("family", cl)
			.chk_fail(a, "{.code NA} (the default), a finite positive scalar, or a vector of them", x, cl,
				class = if (is.null(fam) || identical(fam, "normal")) "lame_invalid_normal_g")
		}
		invisible(x)
	},
	seed = function(x, a, cl) {
		.chk_seed(x, a, null_ok = TRUE, call = cl)
		if (is.null(x)) assign(a, .lame_seed_draw(), envir = cl)
	},
	nscan = function(x, a, cl) .chk_count(x, a, min = 1, call = cl),
	burn = function(x, a, cl) .chk_count(x, a, call = cl),
	odens = function(x, a, cl) .chk_count(x, a, min = 1, call = cl),
	plot = function(x, a, cl) .chk_flag(x, a, call = cl),
	verbose = function(x, a, cl) .chk_flag(x, a, call = cl),
	gof = function(x, a, cl) .chk_flag(x, a, call = cl),
	custom_gof = function(x, a, cl) {
		if (is.null(x) || is.function(x) || (is.list(x) && length(x) > 0L && all(vapply(x, is.function, logical(1L))))) {
			return(invisible(.chk_names_once(x, a, "statistic", cl)))
		}
		.chk_fail(a, "a function, a list of functions or {.code NULL}", x, cl)
	},
	# a tempered fit also takes its own replica matrix fit$start_vals
	start_vals = function(x, a, cl) {
		tempered <- identical(.chk_get0("sampler", cl), "tempered")
		if (is.list(x) && !is.data.frame(x)) return(invisible(.chk_start_values(x, a, cl)))
		if (is.null(x) || (tempered && is.numeric(x) && is.matrix(x))) return(invisible(x))
		.chk_fail(a, "a list of starting values (or a tempered fit's {.code start_vals} matrix) or {.code NULL}", x, cl)
	},
	periodic_save = function(x, a, cl) .chk_flag(x, a, call = cl),
	out_file = function(x, a, cl) .chk_string(x, a, null_ok = TRUE, call = cl),
	save_interval = function(x, a, cl) .chk_prob(x, a, lower_open = TRUE, call = cl),
	model.name = function(x, a, cl) .chk_string(x, a, null_ok = TRUE, call = cl),
	save_log_lik = function(x, a, cl) {
		if (identical(unname(x), "chunked")) return(invisible(x))
		if (.chk_is_number(x) && x %in% c(0, 1)) return(assign(a, x == 1, envir = cl))
		if (!(is.logical(x) && length(x) == 1L && is.null(dim(x)) && !is.na(x))) {
			.chk_fail(a, "{.code TRUE}, {.code FALSE} or {.val chunked}", x, cl)
		}
		invisible(x)
	},
	posterior_opts = function(x, a, cl) .chk_list(x, a, null_ok = TRUE, call = cl),
	log_lik_path = function(x, a, cl) .chk_string(x, a, null_ok = TRUE, call = cl),
	log_lik_chunk_size = function(x, a, cl) .chk_count(x, a, min = 1, call = cl),
	freeze_call = function(x, a, cl) .chk_flag(x, a, call = cl),
	dynamic_uv = function(x, a, cl) .chk_flag(x, a, call = cl),
	dynamic_ab = function(x, a, cl) .chk_flag(x, a, call = cl),
	dynamic_rho = function(x, a, cl) .chk_flag(x, a, call = cl),
	dynamic_beta = function(x, a, cl) {
		ok <- is.null(x) || ((is.logical(x) || is.character(x) || (is.numeric(x) && !is.factor(x))) &&
			is.null(dim(x)) && !anyNA(x) && (!is.numeric(x) || (all(is.finite(x)) && all(x >= 1) && all(x == round(x)))))
		if (!ok) .chk_fail(a, "{.code TRUE}, {.code FALSE}, {.code NULL}, coefficient names or blocks, whole column indices, or a logical mask", x, cl)
		invisible(x)
	},
	# "random_walk" is an alias of "rw1" (?lame)
	dynamic_beta_kind = function(x, a, cl) {
		# the whole default vector, as a re-evaluated call passes it, is the default
		if (identical(x, c("ar1", "rw1", "rw2", "matern32"))) return(invisible(x))
		assign(a, .chk_choice(x, c("ar1", "rw1", "rw2", "matern32", "random_walk"), a, call = cl), envir = cl)
	},
	dynamic_beta_per_actor = function(x, a, cl) assign(a, .chk_choice(x, c("row", "col"), a, null_ok = TRUE, call = cl), envir = cl),
	per_actor_covariate_idx = function(x, a, cl) .chk_count(x, a, min = 1, call = cl),
	time_index = function(x, a, cl) {
		# dates and times are not period numbers: the refusal names the cure
		if (inherits(x, c("Date", "POSIXt"))) {
			.chk_fail(a, "a vector of finite numbers or {.code NULL}", x, cl, extra = c(
				"i" = "Give the period numbers of the dates {.code d}: {.code seq_along(d)} for evenly spaced periods, or the time since the first date in the unit of one period, as in {.code as.numeric(difftime(d, d[1], units = \"weeks\"))} for weekly data."
			))
		}
		.chk_numbers(x, a, null_ok = TRUE, call = cl)
		# one rule on every route: each period later than the one before
		if (length(x) > 1L && any(diff(as.numeric(x)) <= 0)) {
			.chk_fail(a, "strictly increasing", x, cl, class = "lame_time_index", extra = c(
				"i" = "Each period needs a number larger than the one before it; sort the periods of {.arg Y} in time order and give their numbers, or leave {.arg time_index} out for evenly spaced periods."
			))
		}
	},
	period_exposure = function(x, a, cl) .chk_numbers(x, a, lower = 0, null_ok = TRUE, call = cl),
	max_seconds = function(x, a, cl) .chk_number(x, a, lower = 0, lower_open = TRUE, finite = FALSE, call = cl),
	checkpoint_path = function(x, a, cl) .chk_string(x, a, null_ok = TRUE, call = cl),
	checkpoint_every = function(x, a, cl) .chk_count(x, a, min = 1, inf_ok = TRUE, call = cl),
	resume_from = function(x, a, cl) .chk_string(x, a, null_ok = TRUE, call = cl),
	als_max_iter = function(x, a, cl) .chk_count(x, a, min = 1, call = cl),
	als_tol = function(x, a, cl) .chk_number(x, a, lower = 0, lower_open = TRUE, null_ok = TRUE, call = cl),
	als_lowrank_method = function(x, a, cl) assign(a, .chk_choice(x, c("mm", "als", "hybrid"), a, null_ok = TRUE, call = cl), envir = cl),
	als_linear_solver = function(x, a, cl) assign(a, .chk_choice(x, c("eigen", "qr", "auto"), a, null_ok = TRUE, call = cl), envir = cl),
	max_iter = function(x, a, cl) .chk_count(x, a, min = 1, call = cl),
	tol = function(x, a, cl) .chk_number(x, a, lower = 0, lower_open = TRUE, call = cl),
	bootstrap = function(x, a, cl) .chk_count(x, a, call = cl),
	bootstrap_block_length = function(x, a, cl) .chk_count(x, a, min = 1, call = cl),
	bootstrap_seed = function(x, a, cl) .chk_seed(x, a, null_ok = TRUE, call = cl),
	cores = function(x, a, cl) .chk_count(x, a, min = 1, null_ok = TRUE, call = cl),
	use_sparse_matrices = function(x, a, cl) .chk_flag(x, a, call = cl)
)

# the numeric slots of a start_vals list the samplers take hold finite numbers; Z may hold NA, which
# marks a cell started as in a cold start
.chk_start_values <- function(x, arg, call) {
	slots <- c("beta", "a", "b", "U", "V", "G", "rho", "s2", "Sab", "rho_uv", "sigma_uv", "rho_ab", "sigma_ab",
		"alpha", "tau_prop")
	finite <- function(v, na_ok = FALSE) (is.numeric(v) || (is.logical(v) && na_ok)) &&
		all(is.finite(v) | (na_ok & is.na(v) & !is.nan(v)))
	bad <- slots[vapply(slots, function(nm) !is.null(x[[nm]]) && !finite(x[[nm]]), logical(1L))]
	if (!is.null(x[["Z"]]) && !finite(x[["Z"]], na_ok = TRUE)) bad <- c(bad, "Z")
	if (length(bad)) {
		e <- new.env()
		e$arg <- arg
		e$bad <- bad
		.lame_abort(c(
			"{.arg {arg}} must hold finite numbers.",
			"x" = "{.code {paste0(arg, '$', bad)}} hold{?s/} a value that is not a finite number ({.val NA}, {.val NaN}, {.val Inf} or not numeric).",
			"i" = "Give finite start values, or leave the slot out to start it as in a cold start ({.code Z} may hold {.val NA} for cells to start that way)."
		), class = c("lame_start_vals_invalid", "lame_bad_argument"), call = call, .envir = e)
	}
	x
}

# the start values against the model they start (decision R108): every element the samplers read, its
# size, its range and, for Sab, positive semidefiniteness; positions and G of another rank keep their
# leading columns (zeros where the rank asked for is larger, as in a cold start). `n_row`, `n_col` actors,
# `p` coefficients, ranks `R_row`, `R_col`, `T` periods (a panel may give a, b, rho and s2 per period).
# Returns the start values with the positions at the model's rank; refuses with lame_start_vals_invalid
.lame_start_vals_model <- function(sv, n_row, n_col, p, R_row, R_col = R_row, T = 1L) {
	if (!is.list(sv) || !length(sv)) return(sv)
	size <- function(x) if (is.null(dim(x))) as.character(length(x)) else paste(dim(x), collapse = " x ")
	# a refusal of a size carries the class lame_start_vals_shape as well
	refuse <- function(nm, what, shape = FALSE) {
		e <- new.env()
		e$nm <- nm
		e$what <- what
		.lame_abort(c(
			"{.code start_vals${nm}} does not fit this model.",
			"x" = "{what}",
			"i" = "Give start values of a fit of the same data and model (its {.code fit$start_vals}), or leave {.code {nm}} out to start it as in a cold start."
		), class = c(if (shape) "lame_start_vals_shape", "lame_start_vals_invalid", "lame_bad_argument"), call = NULL, .envir = e)
	}
	fits <- function(x, shapes) any(vapply(shapes, function(d) {
		if (length(d) == 1L) is.null(dim(x)) && length(x) == d else identical(as.integer(dim(x)), as.integer(d))
	}, logical(1L)))
	need <- function(nm, shapes, words) {
		x <- sv[[nm]]
		if (is.null(x) || fits(x, shapes)) return(invisible(NULL))
		refuse(nm, sprintf("It has size %s; the model needs %s.", size(x), words), shape = TRUE)
	}
	in_range <- function(nm, ok, words) {
		x <- sv[[nm]]
		if (!is.null(x) && !all(ok(x))) refuse(nm, sprintf("It must be %s.", words))
	}
	# effects given as one column are one value per actor
	for (nm in c("a", "b")) {
		x <- sv[[nm]]
		if (is.numeric(x) && length(dim(x)) == 2L && ncol(x) == 1L) sv[[nm]] <- stats::setNames(as.numeric(x), rownames(x))
	}
	# the start of a panel fit (lame()'s fit$start_vals: values per period) starts a model of one network at
	# its means over the periods
	if (T == 1L) {
		Tp <- if (length(dim(sv[["Z"]])) == 3L) dim(sv[["Z"]])[3L] else if (length(dim(sv[["a"]])) == 2L) ncol(sv[["a"]]) else NA
		for (nm in c("a", "b")) if (is.numeric(sv[[nm]]) && length(dim(sv[[nm]])) == 2L) sv[[nm]] <- rowMeans(sv[[nm]])
		for (nm in c("Z", "U", "V")) {
			x <- sv[[nm]]
			if (is.numeric(x) && length(dim(x)) == 3L) sv[[nm]] <- matrix(rowMeans(x, dims = 2L), dim(x)[1L], dim(x)[2L], dimnames = dimnames(x)[1:2])
		}
		for (nm in c("rho", "s2")) {
			x <- sv[[nm]]
			if (is.numeric(x) && is.null(dim(x)) && length(x) > 1L && identical(length(x), as.integer(Tp))) sv[[nm]] <- mean(x)
		}
	}
	# the model holds one s2: one per period starts at their mean
	if (T > 1L && is.numeric(sv[["s2"]]) && is.null(dim(sv[["s2"]])) && length(sv[["s2"]]) == T) sv[["s2"]] <- mean(sv[["s2"]])
	per <- if (T > 1L) sprintf(" (or one per period, %d)", T) else ""
	need("beta", list(p), sprintf("length %d, one per coefficient", p))
	need("a", c(list(n_row), if (T > 1L) list(c(n_row, T))), sprintf("length %d, one per row actor%s", n_row, if (T > 1L) sprintf(", or %d x %d", n_row, T) else ""))
	need("b", c(list(n_col), if (T > 1L) list(c(n_col, T))), sprintf("length %d, one per column actor%s", n_col, if (T > 1L) sprintf(", or %d x %d", n_col, T) else ""))
	need("Z", if (T > 1L) list(c(n_row, n_col, T)) else list(c(n_row, n_col)), sprintf("%d x %d%s", n_row, n_col, if (T > 1L) sprintf(" x %d", T) else ""))
	need("rho", c(list(1L), if (T > 1L) list(T)), sprintf("one number%s", per))
	need("s2", list(1L), "one number")
	need("Sab", list(c(2L, 2L)), "2 x 2")
	for (nm in c("rho_uv", "sigma_uv", "rho_ab", "sigma_ab", "tau_prop")) need(nm, list(1L), "one number")
	in_range("rho", function(x) abs(x) < 1, "inside (-1, 1)")
	for (nm in c("rho_uv", "rho_ab")) in_range(nm, function(x) abs(x) < 1, "inside (-1, 1)")
	for (nm in c("s2", "sigma_uv", "sigma_ab", "tau_prop")) in_range(nm, function(x) x > 0, "positive")
	S <- sv[["Sab"]]
	if (!is.null(S) && (max(abs(S - t(S))) > 1e-8 * max(1, abs(S)) ||
			min(eigen(0.5 * (S + t(S)), symmetric = TRUE, only.values = TRUE)$values) < -1e-10 * max(1, abs(S)))) {
		refuse("Sab", "It must be a symmetric positive semidefinite 2 x 2 matrix (the covariance of the row and column effects).")
	}
	# positions: actors x rank (x periods); another rank keeps its leading columns
	at_rank <- function(nm, n, r) {
		x <- sv[[nm]]
		if (is.null(x)) return(invisible(NULL))
		d <- dim(x)
		if (!is.numeric(x) || !length(d) %in% 2:3 || d[1L] != n || (length(d) == 3L && d[3L] != T)) {
			refuse(nm, sprintf("It has size %s; the model needs %d x %d%s.", size(x), n, r, if (T > 1L) sprintf(" (or %d x %d x %d)", n, r, T) else ""), shape = TRUE)
		}
		if (d[2L] == r) return(invisible(NULL))
		k <- seq_len(min(d[2L], r))
		if (length(d) == 2L) {
			out <- matrix(0, n, r, dimnames = list(rownames(x), NULL))
			out[, k] <- x[, k]
		} else {
			out <- array(0, c(n, r, d[3L]))
			out[, k, ] <- x[, k, , drop = FALSE]
		}
		sv[[nm]] <<- out
	}
	at_rank("U", n_row, R_row)
	at_rank("V", n_col, R_col)
	G <- sv[["G"]]
	if (!is.null(G)) {
		d <- dim(G)
		if (!is.numeric(G) || !length(d) %in% 2:3 || (length(d) == 3L && d[3L] != T)) {
			refuse("G", sprintf("It has size %s; the model needs %d x %d.", size(G), R_row, R_col), shape = TRUE)
		}
		if (!identical(as.integer(d[1:2]), as.integer(c(R_row, R_col)))) {
			kr <- seq_len(min(d[1L], R_row)); kc <- seq_len(min(d[2L], R_col))
			if (length(d) == 2L) {
				out <- matrix(0, R_row, R_col)
				out[kr, kc] <- G[kr, kc]
			} else {
				out <- array(0, c(R_row, R_col, d[3L]))
				out[kr, kc, ] <- G[kr, kc, , drop = FALSE]
			}
			sv$G <- out
		}
	}
	sv
}

# a value of the caller that may be missing
.chk_get0 <- function(nm, env) {
	if (!exists(nm, envir = env, inherits = FALSE)) return(NULL)
	if (eval(base::call("missing", as.name(nm)), envir = env)) return(NULL)
	get(nm, envir = env)
}

# the arguments with a fixed set of values are read from the caller's formals
.chk_fit_args <- function(skip = character(), env = parent.frame()) {
	fn <- sys.function(sys.parent())
	fml <- formals(fn)
	for (nm in names(fml)) {
		if (nm == "..." || nm %in% skip) next
		if (eval(base::call("missing", as.name(nm)), envir = env)) next
		spec <- .chk_fit_specs[[nm]]
		def <- fml[[nm]]
		if (is.null(spec) && is.call(def) && identical(def[[1L]], as.name("c")) && all(vapply(as.list(def)[-1L], is.character, logical(1L)))) {
			# the matched choice replaces the value as given (NULL stands for the default, as with
			# match.arg(); a partial or named value is the choice it names)
			assign(nm, .chk_choice(get(nm, envir = env), eval(def), nm, call = env), envir = env)
		} else if (!is.null(spec)) {
			spec(get(nm, envir = env), nm, env)
		}
		# a single value taken from a named vector is the value it holds: names on a flag, a count or a
		# string would fail every identical() test and travel into dims and labels
		x <- get(nm, envir = env)
		if (!nm %in% .chk_named_args && is.atomic(x) && length(x) == 1L && !is.null(names(x))) {
			assign(nm, unname(x), envir = env)
		}
	}
	invisible(TRUE)
}

# the fit arguments whose names carry meaning (data, periods, lists by entry), kept as given
.chk_named_args <- c("Y", "Xdyad", "Xrow", "Xcol", "prior", "start_vals", "posterior_opts", "custom_gof",
	"period_exposure", "time_index", "g", "dynamic_beta")

# a network: a matrix, an array, a list of matrices, a data frame (edge list) or a netify object
.chk_network <- function(x, arg = deparse(substitute(x)), call = parent.frame()) {
	# a data frame is read as an adjacency matrix: one with a column that is not numbers is not a network
	if (is.data.frame(x) && !.lame_is_numeric_frame(x)) {
		.chk_fail(arg, "numbers: a data frame given as a network holds one numeric column per actor", x, call,
			extra = c("i" = "A data frame with a text column is usually an edge list: build the network with {.fn el2sm} or {.fn netify::netify}."))
	}
	ok <- inherits(x, "netify") || is.data.frame(x) ||
		((is.numeric(x) || is.logical(x)) && is.array(x) && length(dim(x)) %in% 2:3) ||
		(is.list(x) && length(x) > 0L && all(vapply(x, function(z) inherits(z, "netify") || ((is.numeric(z) || is.logical(z)) && is.matrix(z)), logical(1L))))
	if (!ok) .chk_fail(arg, "a numeric matrix, a 3-d array, a list of numeric matrices or a {.cls netify} object", x, call)
	invisible(x)
}

# a node table as the entry of a fit reads it, for the checks before it: a first column of the actors'
# numbers as its row names (.lame_frame_number_ids, which notes it there)
.chk_number_ids <- function(x, Y, side) {
	if (!is.data.frame(x)) return(x)
	actors <- if (is.array(Y)) dimnames(Y)[[side]] else if (is.list(Y) && !is.data.frame(Y)) {
		unique(unlist(lapply(Y, function(y) if (length(dim(y)) == 2L) dimnames(y)[[side]])))
	}
	.lame_frame_number_ids(x, actors, "x", quiet = TRUE)
}

# a covariate: NULL, a numeric vector, matrix or array, a data frame, a netify object, or a list of
# these (one per period); a dyadic covariate has two or three dimensions. against a plain matrix
# network, an unnamed covariate has one row per actor
.chk_covariate <- function(x, arg = deparse(substitute(x)), kind = c("dyad", "row", "col"), Y = NULL,
		call = parent.frame()) {
	kind <- .chk_choice(kind)
	one <- function(z) {
		is.null(z) || is.data.frame(z) || inherits(z, "netify") ||
			((is.numeric(z) || is.logical(z)) && !is.factor(z) && length(z) > 0L &&
				(if (kind == "dyad") length(dim(z)) %in% 2:4 else length(dim(z)) <= 2L)) ||
			# several dyadic covariates of one period as a list of n x n matrices
			(kind == "dyad" && is.list(z) && !is.data.frame(z) && is.null(dim(z)) && length(z) > 0L &&
				all(vapply(z, function(w) is.data.frame(w) || ((is.numeric(w) || is.logical(w)) && length(dim(w)) == 2L), logical(1L))))
	}
	ok <- one(x) || (is.list(x) && !is.data.frame(x) && !inherits(x, "netify") && length(x) > 0L &&
		all(vapply(x, one, logical(1L)))) ||
		# the node covariates of a panel as an actors x covariates x periods array
		(kind != "dyad" && (is.numeric(x) || is.logical(x)) && !is.factor(x) && length(dim(x)) == 3L && length(x) > 0L &&
			((is.list(Y) && !is.data.frame(Y) && !inherits(Y, "netify")) || (is.array(Y) && length(dim(Y)) == 3L)))
	.chk_covariate_numeric(x, arg, kind, call)
	what <- if (kind == "dyad") {
		"{.code NULL}, a numeric n x n matrix or n x n x p array, or a list of them (one per period)"
	} else {
		"{.code NULL}, a numeric vector or matrix with one row per actor, a list of them (one per period) or, for a panel, an actors by covariates by periods array"
	}
	if (!ok) .chk_fail(arg, what, x, call)
	# the number of rows against a plain network, when the covariate has no names to align by
	dY <- if (inherits(Y, "netify") || is.data.frame(Y)) NULL else if (is.array(Y)) dim(Y)[1:2] else if (is.list(Y) &&
		length(Y) > 0L && all(vapply(Y, is.matrix, logical(1L))) && length(unique(lapply(Y, dim))) == 1L) dim(Y[[1L]])
	if (length(dY) == 2L && (is.numeric(x) || is.logical(x))) {
		n_need <- if (kind == "col") dY[2L] else dY[1L]
		n_have <- if (is.null(dim(x))) length(x) else dim(x)[1L]
		named <- !is.null(if (is.null(dim(x))) names(x) else dimnames(x)[[1L]])
		if (kind == "dyad" && !named) n_have <- c(n_have, dim(x)[2L])
		if (kind == "dyad" && !named) n_need <- dY
		if (!named && any(n_have != n_need)) {
			n_need_txt <- paste(n_need, collapse = " x ")
			n_have_txt <- paste(n_have, collapse = " x ")
			.lame_abort(c(
				"The dimensions of {.arg {arg}} ({n_have_txt}) do not match the network ({n_need_txt}{if (length(n_need) == 1L) ' actors' else ''}).",
				"i" = "Give one row per actor, or name the rows and columns by actor."
			), class = "lame_bad_argument", call = call)
		}
	}
	invisible(x)
}

# a covariate with a factor or text column is refused on every route, naming the columns and the cure
# (indicator columns); `x` is the covariate as given or a list of its periods
.chk_covariate_numeric <- function(x, arg, kind, call) {
	bad_of <- function(z) {
		if (is.data.frame(z)) {
			# the one text column of a node table that holds the actor names is its row names (.lame_frame_ids)
			if (kind != "dyad") z <- .lame_frame_ids(z)
			nn <- !vapply(z, function(v) (is.numeric(v) || is.logical(v)) && !is.factor(v), logical(1L))
			if (!any(nn)) return(character())
			# beside another column that is not numeric, the one text column of distinct values holds the
			# actor names and is read as such once that column is numeric: it is not named as a fault
			if (kind != "dyad" && sum(nn) > 1L) {
				id <- which(nn & vapply(z, function(v) is.character(v) && !anyNA(v) && !anyDuplicated(v), logical(1L)))
				if (length(id) == 1L) nn[id] <- FALSE
			}
			nm <- names(z) %||% paste0("column ", seq_along(z))
			return(paste0(nm[nn], " (", vapply(z[nn], function(v) class(v)[1L], character(1L)), ")"))
		}
		if (is.factor(z)) return("a factor")
		if (is.character(z)) {
			cn <- if (length(dim(z)) >= 2L) dimnames(z)[[length(dim(z))]] else NULL
			return(if (is.null(cn) || kind == "dyad") "text values" else paste0(cn, " (character)"))
		}
		if (is.list(z) && !inherits(z, "netify")) return(unlist(lapply(z, bad_of), use.names = FALSE))
		character()
	}
	bad <- unique(bad_of(x))
	if (!length(bad)) return(invisible(NULL))
	e <- new.env(parent = baseenv())
	e$arg <- arg
	e$bad_txt <- paste(bad, collapse = ", ")
	cure <- if (kind == "dyad") {
		"A categorical dyadic covariate enters as 0/1 slices, one per category but the first (which the intercept stands for); numbers stored as text need {.code as.numeric()}."
	} else {
		"A factor enters as indicator columns: {.code model.matrix(~ f, data)[, -1, drop = FALSE]} gives one per level but the first (which the intercept stands for); numbers stored as text need {.code as.numeric()}."
	}
	# a date or a duration is a number already: it needs no indicator columns
	dated <- grepl("\\((Date|difftime|POSIXct|POSIXlt)\\)$", bad)
	.lame_abort(c(
		"{.arg {arg}} must be numeric.",
		"x" = "Not numeric: {bad_txt}.",
		if (!all(dated)) c("i" = cure),
		if (any(dated)) c("i" = "A date or a duration enters as a number: {.code as.numeric()} gives its days or its units.")
	), class = c("lame_covariate_type", "lame_bad_argument"), call = call, .envir = e)
}

# a period: NULL, one whole number of at least 1, or one string (a period name or a keyword the
# function names)
.chk_time_point <- function(x, arg = deparse(substitute(x)), call = parent.frame()) {
	if (is.null(x)) return(invisible(x))
	ok <- (.chk_is_number(x) && is.finite(x) && x >= 1 && x == round(x)) ||
		(is.character(x) && length(x) == 1L && is.null(dim(x)) && !is.na(x) && nzchar(x))
	if (!ok) .chk_fail(arg, "{.code NULL}, one whole number of at least 1 or one string", x, call)
	invisible(x)
}

# a selection: NULL, names (a character vector without NA) or whole indices of at least 1
.chk_select <- function(x, arg = deparse(substitute(x)), null_ok = TRUE, call = parent.frame()) {
	force(arg)
	if (null_ok && is.null(x)) return(invisible(x))
	# a factor is read as its names
	if (is.factor(x)) x <- .chk_as_character_in(x, arg, call)
	# an empty selection selects nothing
	if ((is.character(x) || is.numeric(x) || is.logical(x)) && is.null(dim(x)) && length(x) == 0L) return(invisible(x))
	ok <- (is.character(x) || (is.numeric(x) && !is.factor(x))) && is.null(dim(x)) && length(x) >= 1L &&
		!anyNA(x) && (is.character(x) || (all(is.finite(x)) && all(x >= 1) && all(x == round(x))))
	if (!ok) .chk_fail(arg, paste0("names or whole indices of at least 1", if (null_ok) " or {.code NULL}"), x, call)
	invisible(x)
}

# a numeric matrix, or with `periods = TRUE` also an n x R x T array of positions (or NULL)
.chk_matrix <- function(x, arg = deparse(substitute(x)), null_ok = TRUE, periods = FALSE, call = parent.frame()) {
	if (null_ok && is.null(x)) return(invisible(x))
	if (!((is.numeric(x) || is.logical(x)) && length(dim(x)) %in% (if (periods) 2:3 else 2L))) {
		.chk_fail(arg, paste0("a numeric matrix", if (periods) " or an n x R x T array", if (null_ok) " or {.code NULL}"), x, call)
	}
	invisible(x)
}

# new data for a prediction or simulation: NULL, a numeric array or matrix, or a list of them
.chk_newdata <- function(x, arg = deparse(substitute(x)), call = parent.frame()) {
	ok <- is.null(x) || ((is.numeric(x) || is.logical(x)) && !is.null(dim(x))) ||
		(is.list(x) && !is.data.frame(x))
	if (!ok) .chk_fail(arg, "{.code NULL}, a numeric array or matrix, or a list of them (one per period)", x, call)
	invisible(x)
}

# one colour that grDevices knows (a name, a hex code or a palette number)
.chk_colour <- function(x, arg = deparse(substitute(x)), call = parent.frame()) {
	ok <- length(x) == 1L && is.null(dim(x)) &&
		((is.character(x) && !is.na(x)) || (.chk_is_number(x) && is.finite(x) && x >= 0 && x == round(x))) &&
		!inherits(tryCatch(grDevices::col2rgb(x), error = .lame_halt_through(function(e) e)), "error")
	if (!ok) .chk_fail(arg, "one colour: a name, a hex code or a palette number", x, call)
	invisible(x)
}

# the new covariates of a simulation: NULL or a list with elements Xdyad, Xrow and Xcol
.chk_sim_newdata <- function(x, arg = deparse(substitute(x)), call = parent.frame()) {
	if (is.null(x)) return(invisible(x))
	if (!is.list(x) || is.data.frame(x) || (length(x) && (is.null(names(x)) || !all(names(x) %in% c("Xdyad", "Xrow", "Xcol"))))) {
		.chk_fail(arg, "{.code NULL} or a list with elements {.code Xdyad}, {.code Xrow} and {.code Xcol}", x, call)
	}
	invisible(x)
}

# the two ranks of a two-mode fit from R, R_row and R_col: a rank given for one mode only is taken
# for the other mode too (the product U G V' needs both), unless a positive R gives it
.lame_rank_pair <- function(R, R_row, R_col) {
	base <- if (!is.null(R) && isTRUE(R > 0)) R else (R_row %||% R_col %||% R %||% 0L)
	c(R_row %||% base, R_col %||% base)
}
