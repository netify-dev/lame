# the data forms every route takes, read at entry into the forms the fits use
#
# networks and dyadic covariates: a matrix of the Matrix package (what igraph::as_adjacency_matrix()
# returns) and a numeric data frame are read with as.matrix(). covariates of a panel: one per period
# (a list, or the n x n x p x T array for Xdyad), or given once (a matrix, array, data frame or
# vector) and then used for every period, with one message of class "lame_covariate_recycled"

# a matrix of the Matrix package (no dependency: the class is read, the package's own as.matrix()
# method does the conversion)
.lame_is_Matrix <- function(x) isS4(x) && inherits(x, "Matrix")

# a data frame of numbers (or TRUE / FALSE) only
.lame_is_numeric_frame <- function(x) {
	is.data.frame(x) && ncol(x) > 0L && all(vapply(x, function(v) (is.numeric(v) || is.logical(v)) && !is.factor(v), logical(1L)))
}

# one object as a plain matrix or array where it is a Matrix matrix or a numeric data frame
.lame_plain_one <- function(x) {
	if (.lame_is_Matrix(x)) return(as.matrix(x))
	if (.lame_is_numeric_frame(x)) {
		m <- as.matrix(x)
		# automatic row names of a data frame are not actor names
		if (.row_names_info(x) < 0L) rownames(m) <- NULL
		return(m)
	}
	x
}

# an array whose last dimension is the periods, as a list of its periods (named by the dimnames of that
# dimension), each with the array's other dimensions and their names: actors x actors x covariates x
# periods for dyadic covariates (`nd` 4), actors x covariates x periods for node covariates (`nd` 3);
# anything else unchanged
.lame_array_periods <- function(x, nd = 4L) {
	if (!is.array(x) || length(dim(x)) != nd) return(x)
	d <- dim(x)
	lead <- seq_len(nd - 1L)
	n <- prod(d[lead])
	xs <- lapply(seq_len(d[nd]), function(t) array(x[(t - 1L) * n + seq_len(n)], d[lead], dimnames = dimnames(x)[lead]))
	if (!is.null(dimnames(x)[[nd]])) names(xs) <- dimnames(x)[[nd]]
	xs
}

# the same over the periods of a list (not a data frame, not a netify object)
.lame_plain_data <- function(x) {
	if (is.list(x) && !is.data.frame(x) && !inherits(x, "netify") && is.null(dim(x))) {
		return(.lame_keep_names(lapply(x, .lame_plain_data), x))
	}
	.lame_plain_one(x)
}

.lame_keep_names <- function(out, x) {
	names(out) <- names(x)
	out
}

# a named list of n x n matrices (several dyadic covariates of one period) as one n x n x p array; the
# matrices are matched to each other (and to `rows`, `cols` where given) by actor name
.lame_dyad_stack <- function(x, rows = NULL, cols = NULL, arg = "Xdyad", where = "", call = parent.frame()) {
	if (!(is.list(x) && !is.data.frame(x) && is.null(dim(x)) && length(x) > 0L)) return(x)
	x <- lapply(x, .lame_plain_one)
	if (!all(vapply(x, function(z) is.matrix(z) && (is.numeric(z) || is.logical(z)), logical(1L)))) return(x)
	ref <- dimnames(x[[1L]]) %||% list(NULL, NULL)
	ref_r <- rows %||% ref[[1L]]
	ref_c <- cols %||% ref[[2L]]
	x <- lapply(x, function(z) {
		z <- .lame_align_axis(z, 1L, ref_r, if (is.null(ref_r)) nrow(x[[1L]]) else length(ref_r), arg, where, call, keep_names = TRUE)
		.lame_align_axis(z, 2L, ref_c, if (is.null(ref_c)) ncol(x[[1L]]) else length(ref_c), arg, where, call, keep_names = TRUE)
	})
	if (length(unique(lapply(x, dim))) != 1L) return(x)
	d <- dim(x[[1L]])
	dn <- dimnames(x[[1L]]) %||% list(NULL, NULL)
	array(unlist(x, use.names = FALSE), c(d, length(x)), dimnames = list(dn[[1L]], dn[[2L]], names(x)))
}

# one axis of a covariate matched to the network's actors (R42): with names on both sides by name, the
# covariate's other actors dropped and an actor it lacks or names twice refused; without names on one
# side by position, at the network's size. A named covariate on an unnamed network loses its names
# (they could not match the default names) unless keep_names
.lame_align_axis <- function(x, k, want, n_want, arg, where = "", call = parent.frame(), keep_names = FALSE) {
	if (is.null(x) || !(is.numeric(x) || is.logical(x))) return(x)
	is_vec <- is.null(dim(x))
	if (!is_vec && length(dim(x)) < k) return(x)
	have <- if (is_vec) names(x) else dimnames(x)[[k]]
	size <- if (is_vec) length(x) else dim(x)[k]
	refuse <- function(what, extra = NULL) {
		e <- new.env(parent = baseenv())
		e$arg <- arg; e$where <- where; e$what <- what
		.lame_abort(c("{.arg {arg}}{where} {what}.", extra), class = c("lame_covariate_actors", "lame_bad_argument"),
			call = call, .envir = e)
	}
	if (!is.null(have) && !is.null(want)) {
		bad <- have[is.na(have) | !nzchar(have) | duplicated(have)]
		if (length(bad)) {
			refuse(sprintf("names an actor more than once or not at all (%s)", paste(utils::head(unique(ifelse(is.na(bad), "NA", bad)), 3L), collapse = ", ")),
				c("i" = "Each actor is named once in a covariate."))
		}
		miss <- setdiff(want, have)
		if (length(miss)) {
			refuse(sprintf("lacks %d actor%s of the network: %s%s", length(miss), if (length(miss) == 1L) "" else "s",
				paste(utils::head(miss, 3L), collapse = ", "), if (length(miss) > 3L) ", ..." else ""),
				c("i" = "A covariate gives a value for every actor of the network (NA where it is not known); it is matched by its actor names."))
		}
		idx <- match(want, have)
	} else {
		if (!is.null(n_want) && size != n_want) {
			refuse(sprintf("has %d %s where the network has %d actors", size, if (is_vec) "values" else c("rows", "columns", "slices")[k], n_want),
				c("i" = "Without actor names on both sides a covariate is read by position, one entry per actor; name the actors to match them by name."))
		}
		idx <- seq_len(size)
		if (is.null(want) && !is.null(have) && !keep_names) {
			if (is_vec) names(x) <- NULL else { dn <- dimnames(x); dn[k] <- list(NULL); dimnames(x) <- dn }
			return(x)
		}
	}
	if (identical(idx, seq_len(size))) return(x)
	if (is_vec) return(x[idx])
	sel <- lapply(dim(x), seq_len)
	sel[[k]] <- idx
	do.call(`[`, c(list(x), sel, list(drop = FALSE)))
}

# a covariate of one period matched to that period's actors (rows and, for a dyadic one, columns)
.lame_align_cov <- function(x, kind, rows, cols, n_r, n_c, arg, where = "", call = parent.frame()) {
	if (is.null(x)) return(x)
	if (kind == "dyad") {
		x <- .lame_align_axis(x, 1L, rows, n_r, arg, where, call)
		.lame_align_axis(x, 2L, cols, n_c, arg, where, call)
	} else {
		.lame_align_axis(x, 1L, if (kind == "row") rows else cols, if (kind == "row") n_r else n_c, arg, where, call)
	}
}

# a node table as files give it: a data frame with one text column of distinct actor names beside its
# other columns, its rows numbered (row numbers, also those left by a subset) or named as the column
# says. the names become its row names, so that the rows are matched to the actors by name
.lame_frame_ids <- function(x) {
	if (!is.data.frame(x) || ncol(x) < 2L) return(x)
	txt <- which(vapply(x, function(v) is.character(v) || is.factor(v), logical(1L)))
	if (length(txt) != 1L) return(x)
	id <- as.character(x[[txt]])
	if (anyNA(id) || anyDuplicated(id)) return(x)
	if (!is.integer(attr(x, "row.names")) && !identical(id, rownames(x))) return(x)
	x <- as.data.frame(x[-txt])
	rownames(x) <- id
	x
}

# a node table whose actor names are numbers (country codes, say): a first column of distinct whole
# numbers that hold every actor name of the network (`actors`) is read as the row names, with a note,
# where the rows are numbered or named as the column says; any other table is returned as it is
.lame_frame_number_ids <- function(x, actors, arg, call = parent.frame(), quiet = FALSE) {
	if (!is.data.frame(x) || ncol(x) < 2L || !length(actors)) return(x)
	v <- x[[1L]]
	if (!is.numeric(v) || is.factor(v) || !length(v) || any(!is.finite(v)) || any(v != floor(v)) || anyDuplicated(v)) return(x)
	id <- sprintf("%.0f", v)
	if (!all(actors %in% id)) {
		# actor names that are these numbers written otherwise ("01" for 1)
		num <- suppressWarnings(as.numeric(actors))
		if (anyNA(num) || anyDuplicated(num) || !all(num %in% v)) return(x)
		hit <- match(v, num)
		id[!is.na(hit)] <- actors[hit[!is.na(hit)]]
	}
	if (!is.integer(attr(x, "row.names")) && !identical(id, rownames(x))) return(x)
	if (!quiet) {
		e <- new.env(parent = baseenv()); e$arg <- arg; e$col <- names(x)[1L]
		cli::cli_inform(c("i" = "The first column of {.arg {arg}} ({.val {col}}) holds the actor names of the network: it is read as the row names, not as a covariate."),
			class = "lame_covariate_ids", .envir = e)
	}
	x <- as.data.frame(x[-1L])
	rownames(x) <- id
	x
}

# a node covariate of one period as a matrix with one row per actor
.lame_node_matrix <- function(x) {
	x <- .lame_plain_one(.lame_frame_ids(x))
	if (is.null(dim(x)) && (is.numeric(x) || is.logical(x)) && !is.factor(x)) {
		return(matrix(x, ncol = 1L, dimnames = list(names(x), NULL)))
	}
	x
}

# a one-mode network has no cell from an actor to itself: what a dyadic covariate holds there is not read.
# It is set to a missing value, whatever it held, and every route then treats the cell as it treats a cell
# without a covariate value: it takes the covariate's average over the observed ties (.lame_cov_fill),
# which leaves every summary of the covariate where its cells put it (a constant covariate stays constant)
# and gives the cell no pull on a coefficient when the sampler imputes it. The cells are found by the
# actors' names (`rows`, `cols`) when the network has them (its columns may come in another order than its
# rows), by position otherwise
.lame_dyad_no_self <- function(x, bip, rows = NULL, cols = NULL) {
	if (isTRUE(bip) || !(is.numeric(x) || is.logical(x))) return(x)
	d <- dim(x)
	if (!length(d) %in% 2:3 || d[1L] != d[2L] || d[1L] < 2L) return(x)
	self <- if (length(rows) == d[1L] && length(cols) == d[2L]) {
		outer(as.character(rows), as.character(cols), "==")
	} else diag(d[1L]) == 1
	at <- rep(as.vector(self), length(x) / (d[1L] * d[2L]))
	if (!any(at) || all(is.na(x[at]))) return(x)
	x[at] <- NA
	x
}

# a dyadic covariate of one period as an n x n x p array
.lame_dyad_array <- function(x, nm = NULL) {
	x <- .lame_dyad_stack(.lame_plain_one(x))
	if (is.matrix(x)) {
		dn <- dimnames(x) %||% list(NULL, NULL)
		x <- array(x, c(dim(x), 1L), dimnames = list(dn[[1L]], dn[[2L]], nm))
	}
	x
}

# the periods of a network: their number, names and actor names (NULL for a form read elsewhere)
.lame_panel_shape <- function(Y) {
	if (is.list(Y) && !is.data.frame(Y) && is.null(dim(Y)) && length(Y) > 0L &&
			all(vapply(Y, function(y) length(dim(y)) == 2L, logical(1L)))) {
		return(list(T = length(Y), names = names(Y), rows = lapply(Y, rownames), cols = lapply(Y, colnames)))
	}
	if (is.array(Y) && length(dim(Y)) == 3L) {
		dn <- dimnames(Y) %||% list(NULL, NULL, NULL)
		TT <- dim(Y)[3L]
		return(list(T = TT, names = dn[[3L]], rows = rep(list(dn[[1L]]), TT), cols = rep(list(dn[[2L]]), TT)))
	}
	NULL
}

# a binary response with values other than 0 and 1 is read as 1 * (Y > 0) on every route and mode,
# with one warning (the classes of the samplers' and the fast routes' warning)
.lame_binary_threshold <- function(Y) {
	slices <- if (is.list(Y) && !is.data.frame(Y) && is.null(dim(Y))) Y else list(Y)
	other <- any(vapply(slices, function(y) {
		v <- if (is.numeric(y) || is.logical(y)) as.vector(y) else numeric(0)
		v <- v[!is.na(v)]
		any(!v %in% c(0, 1))
	}, logical(1L)))
	if (!other) return(Y)
	.lame_warn_thresholded()
	cut0 <- function(y) {
		if (!(is.numeric(y) || is.logical(y))) return(y)
		z <- 1 * (y > 0)
		attributes(z) <- attributes(y)
		z
	}
	if (is.list(Y) && !is.data.frame(Y) && is.null(dim(Y))) .lame_keep_names(lapply(Y, cut0), Y) else cut0(Y)
}

.lame_warn_thresholded <- function() {
	cli::cli_warn(c(
		"{.arg family} = {.val binary} but {.arg Y} contains values other than 0/1.",
		"i" = "{.arg Y} will be thresholded to {.code 1 * (Y > 0)}; if you meant counts, use {.val poisson}, or {.val ordinal}/{.val normal} as appropriate."
	), class = c("lame_binary_thresholded", "lame_als_thresholded"))
}

# a covariate with no observed value (in every period of a panel) is refused in words that name it
.lame_check_all_na_covariates <- function(Xdyad, Xrow, Xcol, call = parent.frame()) {
	cols_of <- function(x, dyad) {
		x <- .lame_plain_one(x)
		if (!(is.numeric(x) || is.logical(x))) return(NULL)
		if (is.null(dim(x))) return(list(all_na = all(is.na(x)), names = NULL))
		k <- if (dyad && length(dim(x)) == 3L) 3L else if (!dyad && length(dim(x)) == 2L) 2L else 0L
		if (k == 0L) return(list(all_na = all(is.na(x)), names = NULL))
		list(all_na = apply(x, k, function(s) all(is.na(s))), names = dimnames(x)[[k]])
	}
	for (a in c("Xdyad", "Xrow", "Xcol")) {
		x <- switch(a, Xdyad = Xdyad, Xrow = Xrow, Xcol = Xcol)
		if (is.null(x) || inherits(x, "netify")) next
		parts <- if (is.list(x) && !is.data.frame(x) && is.null(dim(x))) x else list(x)
		parts <- lapply(Filter(Negate(is.null), parts), cols_of, dyad = a == "Xdyad")
		parts <- Filter(Negate(is.null), parts)
		if (!length(parts) || length(unique(lengths(lapply(parts, `[[`, "all_na")))) != 1L) next
		bad <- Reduce(`&`, lapply(parts, `[[`, "all_na"))
		if (!any(bad)) next
		nms <- parts[[1L]]$names
		e <- new.env(parent = baseenv())
		e$a <- a
		e$idx <- which(bad)
		e$nms <- if (!is.null(nms)) nms[bad] else NULL
		e$where <- if (length(parts) > 1L) " in every period" else ""
		e$word <- if (length(e$idx) > 1L) "covariates" else "covariate"
		e$verb <- if (length(e$idx) > 1L) "are" else "is"
		.lame_abort(c(
			"{.arg {a}} {word} {idx} {verb} entirely NA{where}.",
			"i" = if (!is.null(e$nms)) "That is {.val {nms}}.",
			"i" = "An all-NA covariate cannot be identified; drop it or supply values."
		), class = "lame_bad_argument", call = call, .envir = e)
	}
	invisible(TRUE)
}

# actor names of a network: unique, not NA and not empty on every axis that carries them
.lame_check_actor_names <- function(Y, call = parent.frame()) {
	slices <- if (is.list(Y) && !is.data.frame(Y) && is.null(dim(Y))) Y else list(Y)
	for (t in seq_along(slices)) {
		y <- slices[[t]]
		dn <- dimnames(y)
		if (is.null(dn)) next
		for (k in seq_len(min(2L, length(dn)))) {
			nm <- dn[[k]]
			if (is.null(nm)) next
			bad <- anyNA(nm) || any(!nzchar(nm)) || anyDuplicated(nm) > 0L
			if (!bad) next
			e <- new.env(parent = baseenv())
			e$side <- if (k == 1L) "row" else "column"
			e$where <- if (length(slices) > 1L) sprintf(" in period %d", t) else ""
			e$what <- if (anyNA(nm)) "a missing (NA) actor name" else if (any(!nzchar(nm))) "an empty actor name" else
				sprintf("a duplicated actor name \"%s\"", nm[anyDuplicated(nm)])
			.lame_abort(c(
				"{.arg Y} has invalid {side} names{where}: {what}.",
				"i" = "Actor names must be unique, non-missing, and non-empty."
			), class = "lame_bad_actor_names", call = call, .envir = e)
		}
	}
	invisible(TRUE)
}

# values a fit cannot read: an integer64 object (read as bit patterns), and Inf, -Inf or NaN in the
# network or a covariate (R45); one refusal each at entry, on every route
.lame_check_values <- function(Y, Xdyad, Xrow, Xcol, call = parent.frame()) {
	walk <- function(x, f) if (is.list(x) && !is.data.frame(x) && !inherits(x, "netify") && is.null(dim(x))) any(vapply(x, walk, logical(1L), f = f)) else f(x)
	args <- list(Y = Y, Xdyad = Xdyad, Xrow = Xrow, Xcol = Xcol)
	# a test on the numbers of one object; anything else passes
	on_numbers <- function(test) function(z) {
		z <- .lame_plain_one(z)
		if (!is.numeric(z) || is.factor(z)) return(FALSE)
		test(z)
	}
	refuse <- function(a, message, class) {
		e <- new.env(parent = baseenv()); e$a <- a
		.lame_abort(message, class = c(class, "lame_bad_argument"), call = call, .envir = e)
	}
	nonfinite <- on_numbers(function(z) any(is.infinite(z) | is.nan(z)))
	# a value whose square overflows double precision cannot enter any likelihood
	huge <- on_numbers(function(z) any(abs(z) > 1e150, na.rm = TRUE))
	for (a in names(args)) {
		x <- args[[a]]
		if (is.null(x)) next
		if (walk(x, function(z) inherits(z, "integer64") || (is.data.frame(z) && any(vapply(z, inherits, logical(1L), "integer64"))))) {
			refuse(a, c("{.arg {a}} holds 64-bit integers (class {.cls integer64}), which R reads as bit patterns.",
				"i" = "Convert them first, e.g. {.code as.numeric()}."), "lame_integer64")
		}
		if (walk(x, nonfinite)) {
			refuse(a, c("{.arg {a}} holds {.code Inf}, {.code -Inf} or {.code NaN}.",
				"i" = "Give finite values, and {.code NA} where a value is missing."), "lame_nonfinite_data")
		}
		if (walk(x, huge)) {
			refuse(a, c("{.arg {a}} holds a value above 1e150 in size, whose square overflows double precision.",
				"i" = "Rescale it (e.g. divide by a power of ten, or take logs)."), "lame_nonfinite_data")
		}
	}
	invisible(TRUE)
}

# period names of a panel: unique, not NA and not empty where the periods are named (R43)
.lame_check_period_names <- function(nms, call = parent.frame()) {
	if (is.null(nms)) return(invisible(TRUE))
	bad <- nms[is.na(nms) | !nzchar(nms) | duplicated(nms)]
	if (length(bad)) {
		e <- new.env(parent = baseenv())
		e$bad <- utils::head(unique(ifelse(is.na(bad), "NA", ifelse(nzchar(bad), bad, "(empty)"))), 3L)
		.lame_abort(c("The periods of {.arg Y} must have unique, non-missing, non-empty names.",
			"x" = "Repeated or missing: {.val {bad}}."), class = "lame_bad_period_names", call = call, .envir = e)
	}
	invisible(TRUE)
}

# a per-period list of a covariate placed on the periods of the network: by period name where both
# are named (any order; other names refused), else by position at the number of periods
.lame_match_periods <- function(x, periods, TT, arg, call = parent.frame()) {
	e <- new.env(parent = baseenv()); e$arg <- arg; e$TT <- TT; e$k <- length(x)
	if (!is.null(names(x)) && !is.null(periods)) {
		nx <- names(x)
		if (length(nx) != TT || anyNA(nx) || anyDuplicated(nx) || !setequal(nx, periods)) {
			e$other <- utils::head(setdiff(nx, periods), 3L)
			e$lack <- utils::head(setdiff(periods, nx), 3L)
			.lame_abort(c(
				"The names of {.arg {arg}} are not the periods of {.arg Y}.",
				"x" = if (length(e$other)) "Not a period: {.val {other}}.",
				"x" = if (length(e$lack)) "Missing period: {.val {lack}}.",
				"i" = "A list named by period is matched to the periods of {.arg Y} by name; an unnamed list is read by position."
			), class = c("lame_covariate_periods", "lame_bad_argument"), call = call, .envir = e)
		}
		return(x[periods])
	}
	if (length(x) != TT) {
		.lame_abort(c(
			"{.arg {arg}} given as a list has one entry per period: the network has {TT} period{?s}, {.arg {arg}} has {k}.",
			"i" = "Give a covariate that does not change over time once (a matrix or n x n x p array for {.arg Xdyad}; a vector, matrix or data frame with one row per actor for {.arg Xrow} and {.arg Xcol})."
		), class = c("lame_covariate_periods", "lame_bad_argument"), call = call, .envir = e)
	}
	x
}

# a per-period vector (period_exposure) placed on the periods of Y: by period name where both are named
# (any order; other names refused), else by position
.lame_vector_by_period <- function(x, periods, arg, call = parent.frame()) {
	if (is.null(x) || is.null(names(x)) || is.null(periods)) return(x)
	nx <- names(x)
	if (length(nx) != length(periods) || anyNA(nx) || anyDuplicated(nx) || !setequal(nx, periods)) {
		e <- new.env(parent = baseenv()); e$arg <- arg; e$periods <- periods
		e$other <- utils::head(setdiff(nx, periods), 3L)
		.lame_abort(c(
			"The names of {.arg {arg}} are not the periods of {.arg Y}.",
			"x" = if (length(e$other)) "Not a period: {.val {other}}.",
			"i" = "A named vector is matched to the periods of {.arg Y} ({.val {periods}}) by name; an unnamed one is read by position."
		), class = c("lame_period_names", "lame_bad_argument"), call = call, .envir = e)
	}
	x[periods]
}

# a per-period covariate list with an empty (NULL) entry is refused (R56): a period where the
# covariate is not known is a matrix of NA
.lame_refuse_empty_periods <- function(xs, arg, call = parent.frame()) {
	empty <- which(vapply(xs, is.null, logical(1L)))
	if (!length(empty)) return(invisible(TRUE))
	e <- new.env(parent = baseenv())
	e$arg <- arg
	e$p <- if (is.null(names(xs))) empty else names(xs)[empty]
	.lame_abort(c(
		"{.arg {arg}} has an empty ({.code NULL}) entry for period{?s} {.val {p}}.",
		"i" = "Every period needs its covariate; give a matrix of {.code NA} for a period where the covariate is not known."
	), class = c("lame_covariate_periods", "lame_bad_argument"), call = call, .envir = e)
}

# the entry forms of the data of a fit. panel = FALSE (ame, ame_als): one period. panel = TRUE (lame,
# lame_als): the covariates become one entry per period. every covariate is matched to the network's
# actors (by name where both carry names) and, on a panel, to its periods. `xdyad_name` names a matrix
# Xdyad given once
.lame_entry_forms <- function(Y, Xdyad = NULL, Xrow = NULL, Xcol = NULL, panel = FALSE, xdyad_name = NULL,
		family = NULL, bip = FALSE, call = parent.frame()) {
	out <- list(Y = Y, Xdyad = Xdyad, Xrow = Xrow, Xcol = Xcol)
	if (inherits(Y, "netify")) return(out)
	# node tables as files give them: a text column of actor names becomes the row names (.lame_frame_ids)
	ids <- function(x) {
		if (is.data.frame(x)) return(.lame_frame_ids(x))
		if (is.list(x) && is.null(dim(x)) && !is.object(x)) x[] <- lapply(x, .lame_frame_ids)
		x
	}
	out$Xrow <- Xrow <- ids(Xrow)
	out$Xcol <- Xcol <- ids(Xcol)
	.lame_check_values(Y, Xdyad, Xrow, Xcol, call)
	out$Y <- Y <- .lame_plain_data(Y)
	# a one-mode network (and a dyadic covariate of one) named on one side only: the one set of names
	# names both sides (.lame_one_side_names()), before any covariate is matched to the actors
	out$Y <- Y <- .lame_one_side_names(Y, bip)
	one_side <- function(x) {
		x <- if (is.list(x) && !is.data.frame(x) && is.null(dim(x))) lapply(x, .lame_plain_one) else .lame_plain_one(x)
		.lame_one_side_names(x, bip)
	}
	.lame_check_actor_names(Y, call)
	# a one-mode network's columns are matched to its rows by actor name (R55)
	col_order <- .lame_column_order(Y, bip, call)
	fam <- if (is.character(family) && length(family) == 1L) switch(family, bin = "binary", pois = "poisson", ord = "ordinal", family) else NULL
	if (identical(fam, "binary")) out$Y <- Y <- .lame_binary_threshold(Y)
	# a constant network is refused before any route reads it
	if (!is.null(fam) && fam %in% c("binary", "poisson", "ordinal", "normal")) {
		off_diag <- function(y) {
			if (!(is.numeric(y) || is.logical(y))) return(NULL)
			d <- dim(y)
			if (length(d) >= 2L && d[1L] == d[2L] && d[1L] > 1L) {
				keep <- rep(row(matrix(0, d[1L], d[2L])) != col(matrix(0, d[1L], d[2L])), length(y) / (d[1L] * d[2L]))
				return(as.vector(y)[keep])
			}
			as.vector(y)
		}
		vals <- if (is.list(Y) && !is.data.frame(Y) && is.null(dim(Y))) unlist(lapply(Y, off_diag), use.names = FALSE) else off_diag(Y)
		if (length(vals)) .lame_refuse_constant(as.numeric(vals), fam, call = call)
	}
	# a panel's covariates are checked once they are matched across periods by name (below)
	if (!panel) {
		.lame_check_all_na_covariates(Xdyad, Xrow, Xcol, call)
		if (!(is.matrix(Y) && (is.numeric(Y) || is.logical(Y)))) return(out)
		dn <- dimnames(Y) %||% list(NULL, NULL)
		rows <- dn[[1L]]; cols <- dn[[2L]]
		out$Xrow <- Xrow <- .lame_frame_number_ids(Xrow, rows, "Xrow", call)
		out$Xcol <- Xcol <- .lame_frame_number_ids(Xcol, cols, "Xcol", call)
		if (!is.null(Xdyad)) {
			x <- .lame_dyad_stack(one_side(Xdyad), rows, cols, "Xdyad", call = call)
			out$Xdyad <- .lame_dyad_no_self(.lame_align_cov(x, "dyad", rows, cols, nrow(Y), ncol(Y), "Xdyad", call = call), bip, rows, cols)
		}
		if (!is.null(Xrow)) out$Xrow <- .lame_align_cov(.lame_plain_one(Xrow), "row", rows, cols, nrow(Y), ncol(Y), "Xrow", call = call)
		if (!is.null(Xcol)) out$Xcol <- .lame_align_cov(.lame_plain_one(Xcol), "col", rows, cols, nrow(Y), ncol(Y), "Xcol", call = call)
		# a name is one covariate from here on (.lame_cov_unique)
		for (a in c("Xdyad", "Xrow", "Xcol")) if (!is.null(out[[a]])) out[a] <- list(.lame_cov_unique(out[[a]], a))
		return(.lame_apply_column_order(out, col_order[[1L]], panel = FALSE))
	}
	shape <- .lame_panel_shape(Y)
	if (is.null(shape)) {
		.lame_check_all_na_covariates(Xdyad, Xrow, Xcol, call)
		return(out)
	}
	TT <- shape$T
	.lame_check_period_names(shape$names, call)
	n_r <- if (is.list(Y) && is.null(dim(Y))) lapply(Y, nrow) else rep(list(dim(Y)[1L]), TT)
	n_c <- if (is.list(Y) && is.null(dim(Y))) lapply(Y, ncol) else rep(list(dim(Y)[2L]), TT)
	where_t <- function(t) if (TT > 1L) sprintf(" (period %s)", shape$names[t] %||% t) else ""
	per_period <- function(x) is.list(x) && !is.data.frame(x) && !inherits(x, "netify") && is.null(dim(x))
	recycled <- character(0)
	# Xdyad
	if (!is.null(Xdyad) && !inherits(Xdyad, "netify")) {
		xs <- NULL
		if (per_period(Xdyad)) {
			xs <- .lame_match_periods(Xdyad, shape$names, TT, "Xdyad", call)
			.lame_refuse_empty_periods(xs, "Xdyad", call)
		} else {
			x <- .lame_plain_one(Xdyad)
			if (is.array(x) && length(dim(x)) == 4L) {
				xs <- .lame_match_periods(.lame_array_periods(x), shape$names, TT, "Xdyad", call)
			} else if ((is.numeric(x) || is.logical(x)) && length(dim(x)) %in% 2:3) {
				if (length(dim(x)) == 3L && !is.null(shape$names) && identical(dimnames(x)[[3L]], shape$names)) {
					.lame_abort(c(
						"{.arg Xdyad} is an n x n x p array whose third dimension is named by the periods of the network.",
						"i" = "An n x n x p array is read as p covariates given once for every period. A covariate that changes over time is a list with one n x n matrix per period, or an n x n x p x T array."
					), class = "lame_bad_argument", call = call)
				}
				xs <- rep(list(.lame_dyad_array(x, xdyad_name)), TT)
				names(xs) <- shape$names
				recycled <- c(recycled, "Xdyad")
			}
		}
		if (!is.null(xs)) {
			# a covariate is matched across periods by its name here, at the one door of every route,
			# before anything reads a slice or a column by its place (.lame_cov_by_name)
			out$Xdyad <- .lame_cov_by_name(.lame_cov_unique(.lame_keep_names(lapply(seq_len(TT), function(t) {
				z <- xs[[t]]
				if (is.null(z)) return(z)
				z <- .lame_dyad_stack(one_side(z), shape$rows[[t]], shape$cols[[t]], "Xdyad", where_t(t), call)
				if (is.matrix(z)) z <- .lame_dyad_array(z)
				.lame_dyad_no_self(.lame_align_cov(z, "dyad", shape$rows[[t]], shape$cols[[t]], n_r[[t]], n_c[[t]], "Xdyad", where_t(t), call), bip,
					shape$rows[[t]], shape$cols[[t]])
			}), xs), "Xdyad"), "Xdyad", TRUE, call)
		}
	}
	# Xrow, Xcol
	for (a in c("Xrow", "Xcol")) {
		x <- out[[a]]
		if (is.null(x) || inherits(x, "netify")) next
		kind <- if (a == "Xrow") "row" else "col"
		xs <- NULL
		# node covariates of a panel as one actors x covariates x periods array
		if (is.numeric(x) || is.logical(x)) x <- .lame_array_periods(x, 3L)
		who <- if (kind == "row") shape$rows else shape$cols
		if (per_period(x)) {
			xs <- .lame_match_periods(x, shape$names, TT, a, call)
			.lame_refuse_empty_periods(xs, a, call)
			# a first column of the actors' numbers is the row names of its period's table; noted once
			told <- FALSE
			for (t in seq_len(TT)) {
				z <- .lame_frame_number_ids(xs[[t]], who[[t]], a, call, quiet = told)
				if (!identical(z, xs[[t]])) { xs[[t]] <- z; told <- TRUE }
			}
		} else {
			z <- .lame_node_matrix(.lame_frame_number_ids(x, unique(unlist(who)), a, call))
			if ((is.numeric(z) || is.logical(z)) && length(dim(z)) == 2L) {
				xs <- stats::setNames(rep(list(z), TT), shape$names)
				recycled <- c(recycled, a)
			}
		}
		if (!is.null(xs)) {
			out[[a]] <- .lame_cov_by_name(.lame_cov_unique(.lame_keep_names(lapply(seq_len(TT), function(t) {
				z <- xs[[t]]
				if (is.null(z)) return(z)
				.lame_align_cov(.lame_node_matrix(z), kind, shape$rows[[t]], shape$cols[[t]], n_r[[t]], n_c[[t]], a, where_t(t), call)
			}), xs), a), a, FALSE, call)
		}
	}
	.lame_check_all_na_covariates(out$Xdyad, out$Xrow, out$Xcol, call)
	if (length(recycled)) {
		e <- new.env(parent = baseenv()); e$recycled <- recycled; e$TT <- TT
		cli::cli_inform(c("i" = "{.arg {recycled}} {?is/are} given once and used for each of the {TT} periods."),
			class = "lame_covariate_recycled", .envir = e)
	}
	.lame_apply_column_order(out, col_order, panel = TRUE)
}

# whether a mode argument as given (partial matching as in .chk_choice) asks for a two-mode fit
.lame_mode_bip <- function(mode) {
	is.character(mode) && length(mode) >= 1L && identical(pmatch(mode[1L], c("unipartite", "bipartite")), 2L)
}

# the order that puts the columns of each period of a one-mode network in the order of its rows
# (NULL where they already are or carry no names); a square one-mode period whose row and column
# names are different actor sets is refused. One entry per period, one for a single network
.lame_column_order <- function(Y, bip, call = parent.frame()) {
	if (isTRUE(bip)) return(NULL)
	one <- function(dn, d, where) {
		rn <- dn[[1L]]
		cn <- dn[[2L]]
		if (is.null(rn) || is.null(cn) || d[1L] != d[2L] || identical(rn, cn)) return(NULL)
		if (!setequal(rn, cn)) {
			e <- new.env(parent = baseenv())
			e$where <- where
			e$only_r <- utils::head(setdiff(rn, cn), 3L)
			e$only_c <- utils::head(setdiff(cn, rn), 3L)
			.lame_abort(c(
				"{.arg Y}{where} is a one-mode network, but its row and column names are different sets of actors.",
				"x" = "Only among the rows: {.val {only_r}}; only among the columns: {.val {only_c}}.",
				"i" = "A network between two different sets of actors is two-mode: fit it with {.code mode = \"bipartite\"}."
			), class = c("lame_one_mode_actor_sets", "lame_bad_actor_names", "lame_bad_argument"), call = call, .envir = e)
		}
		match(rn, cn)
	}
	if (is.list(Y) && !is.data.frame(Y) && is.null(dim(Y))) {
		return(lapply(seq_along(Y), function(t) {
			y <- Y[[t]]
			if (length(dim(y)) != 2L) return(NULL)
			one(dimnames(y) %||% list(NULL, NULL), dim(y), if (length(Y) > 1L) sprintf(" (period %s)", names(Y)[t] %||% t) else "")
		}))
	}
	if ((is.numeric(Y) || is.logical(Y)) && length(dim(Y)) %in% 2:3) {
		perm <- one(dimnames(Y) %||% list(NULL, NULL), dim(Y), "")
		return(if (length(dim(Y)) == 3L) rep(list(perm), dim(Y)[3L]) else list(perm))
	}
	NULL
}

# the network's columns, the columns of its dyadic covariates and the rows of its receiver
# covariates put in the order of the network's rows (.lame_column_order): `perm` is one order for a
# single network, one per period for a panel
.lame_apply_column_order <- function(out, perm, panel) {
	if (is.null(perm) || (is.list(perm) && all(vapply(perm, is.null, logical(1L))))) return(out)
	cols <- function(x, p) {
		if (is.null(p) || is.null(x) || !(is.numeric(x) || is.logical(x))) return(x)
		d <- length(dim(x))
		if (d == 2L) x[, p, drop = FALSE] else if (d == 3L) x[, p, , drop = FALSE] else if (d == 4L) x[, p, , , drop = FALSE] else x
	}
	rows <- function(x, p) {
		if (is.null(p) || is.null(x) || !(is.numeric(x) || is.logical(x))) return(x)
		if (is.null(dim(x))) x[p] else if (length(dim(x)) == 2L) x[p, , drop = FALSE] else x
	}
	if (!panel) {
		out$Y <- cols(out$Y, perm)
		out$Xdyad <- cols(out$Xdyad, perm)
		out$Xcol <- rows(out$Xcol, perm)
		return(out)
	}
	per <- function(x, f) {
		if (!(is.list(x) && !is.data.frame(x) && is.null(dim(x)))) return(x)
		.lame_keep_names(lapply(seq_along(x), function(t) f(x[[t]], perm[[min(t, length(perm))]])), x)
	}
	Y <- out$Y
	out$Y <- if (is.list(Y) && !is.data.frame(Y) && is.null(dim(Y))) per(Y, cols) else cols(Y, perm[[1L]])
	out$Xdyad <- per(out$Xdyad, cols)
	out$Xcol <- per(out$Xcol, rows)
	out
}

# newdata of one period in the forms the fit routes take (R44): a Matrix matrix, a numeric data frame,
# a named list of n x n matrices (stacked by name) or a matrix for a dyadic covariate; a vector, matrix
# or data frame for a node covariate. Where the newdata and the data both carry actor names, the
# newdata is read by name: actors the data did not hold are dropped and the rest put in the data's
# order. strict (predict and simulate, every route): an actor of the period the newdata lacks is
# refused, as at fit time; else (forecast periods, which have no fitted actors) a subset stays a subset.
# `arg` names the argument in a refusal
.lame_newdata_one <- function(x, fit, t = 1L, role = c("dyad", "row", "col"), strict = FALSE, arg = "newdata") {
	role <- .chk_choice(role)
	if (is.null(x) || inherits(x, "netify")) return(x)
	if (role != "dyad" && is.data.frame(x)) {
		g0 <- .lame_input_grid(fit, t, defaults = FALSE)
		x <- .lame_frame_number_ids(x, if (role == "row") g0$rows else g0$cols, arg, call = NULL)
	}
	x <- .lame_plain_one(x)
	if (role == "dyad") {
		x <- tryCatch(.lame_dyad_stack(x, call = NULL), error = .lame_halt_through(function(e) x))
		if (is.matrix(x) && (is.numeric(x) || is.logical(x))) {
			dn <- dimnames(x) %||% list(NULL, NULL)
			x <- array(x, c(dim(x), 1L), dimnames = list(dn[[1L]], dn[[2L]], NULL))
		}
	} else {
		x <- .lame_node_matrix(x)
	}
	if (!(is.numeric(x) || is.logical(x)) || is.null(dim(x))) return(x)
	# a covariate the fit left out is left out here too (.lame_newdata_drop_covariates())
	x <- .lame_newdata_drop_covariates(x, fit, role)
	g <- .lame_input_grid(fit, t, defaults = FALSE)
	if (is.null(g)) return(x)
	axes <- switch(role, dyad = list(c(1L, 1L), c(2L, 2L)), row = list(c(1L, 1L)), col = list(c(1L, 2L)))
	for (a in axes) {
		k <- a[1L]
		want <- if (a[2L] == 1L) g$rows else g$cols
		have <- dimnames(x)[[k]]
		if (strict && !is.null(want) && !is.null(have)) {
			# the actors the fit left out (no observed cell) may be given or not
			dropped <- fit[["dropped_actors", exact = TRUE]]
			dropped <- if (is.list(dropped)) dropped[[if (a[2L] == 1L) "row" else "col"]] else dropped
			want <- setdiff(want, dropped)
			x <- .lame_align_axis(x, k, want, length(want), arg, if (t > 1L && t < .Machine$integer.max) sprintf(" (period %d)", t) else "",
				call = NULL, keep_names = TRUE)
			next
		}
		if (is.null(want) || is.null(have) || anyNA(have) || anyDuplicated(have)) next
		idx <- match(want[want %in% have], have)
		if (identical(idx, seq_len(dim(x)[k]))) next
		sel <- lapply(dim(x), seq_len)
		sel[[k]] <- idx
		x <- do.call(`[`, c(list(x), sel, list(drop = FALSE)))
	}
	x
}

# newdata of a panel fit: a per-period list (matched to the fit's periods by name where named, else by
# position), an actors x actors x covariates x periods array (read as the list of its periods, named
# by its fourth dimnames) or a covariate given once, used for each of the n periods; each period read
# as above. A list stays a list; NULL stays NULL
.lame_newdata_panel <- function(x, fit, n, role = c("dyad", "row", "col"), forecast = FALSE, strict = FALSE, arg = "newdata") {
	role <- .chk_choice(role)
	if (is.null(x) || inherits(x, "netify")) return(x)
	if (role == "dyad") x <- .lame_array_periods(x)
	periods <- names(fit[["YPM"]]) %||% names(fit[["EZ"]]) %||% fit[["time_names", exact = TRUE]]
	if (is.list(x) && !is.data.frame(x) && is.null(dim(x))) {
		if (forecast) return(.lame_keep_names(lapply(x, .lame_newdata_one, fit = fit, t = .Machine$integer.max, role = role), x))
		tt <- if (!is.null(names(x)) && !is.null(periods) && all(names(x) %in% periods)) match(names(x), periods) else seq_along(x)
		return(.lame_keep_names(lapply(seq_along(x), function(i) .lame_newdata_one(x[[i]], fit, tt[i], role, strict, arg)), x))
	}
	if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 1) return(x)
	one <- .lame_newdata_one(x, fit, if (forecast) .Machine$integer.max else 1L, role)
	if (!(is.numeric(one) || is.logical(one)) || length(dim(one)) != (if (role == "dyad") 3L else 2L)) return(x)
	if (forecast) return(rep(list(one), n))
	lapply(seq_len(n), function(t) .lame_newdata_one(x, fit, t, role, strict, arg))
}

# a constant response cannot be fit under any family: one refusal on every route (samplers, fast
# routes, the dynamic fast route). `y` is the response as the family reads it or before thresholding
.lame_refuse_constant <- function(y, family, call = parent.frame()) {
	obs_y <- y[is.finite(y)]
	if (!length(obs_y)) return(invisible(NULL))
	eff_y <- if (family %in% "binary") 1 * (obs_y > 0) else obs_y
	if (length(unique(eff_y)) != 1L) return(invisible(NULL))
	hint <- if (family %in% "binary") {
		c(
			"i" = "All observed cells threshold to {.val {unique(eff_y)}}.",
			"i" = "If your edgelist lists only the ties that occurred, absent dyads should enter as 0s (in {.pkg netify}, revisit {.arg missing_to_zero}), not be missing."
		)
	} else {
		c("i" = "Every observed cell equals {.val {unique(eff_y)}}.")
	}
	.lame_abort(c(
		"{.arg Y} is constant; there is no relational variation to model.",
		hint
	), class = "lame_constant_network", call = call)
}
