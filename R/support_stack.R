# the panel stacker behind list_to_array() (one-mode) and list_to_array_bipartite() (two-mode): each
# period read with the reader's own functions (R/entry_data.R), then stacked on the actor sets
# `rows` and `cols`. The network is placed by its actor names, or by position when it carries none
# and its size matches; a name outside the sets is refused. A covariate is matched to its period's
# network by .lame_align_cov() (R42: its other actors dropped, an actor it lacks refused, by
# position without names) and read by .lame_plain_one(); an empty covariate period is refused;
# covariate names come from period 1, and a period that names the same covariates in another order
# is put in that order (.lame_cov_by_name). `bip` sets only the form of the result: one-mode returns
# Xdyad as an [n, n, p, T] array with the covariates' own names, two-mode as a list of [nA, nB, p]
# arrays with default names and the _dyad / _row / _col suffix
#' @noRd
.support_stack_panel <- function(rows, cols, Y, Xdyad, Xrow, Xcol, bip, call = parent.frame()) {
	N <- length(Y)
	labs <- names(Y)
	where_t <- function(t) sprintf(" (period %s)", labs[t] %||% t)
	# a covariate list named by period is placed on the periods of Y by name; unnamed, by position
	by_period <- function(X, what) if (is.list(X) && !is.data.frame(X)) .lame_match_periods(X, labs, N, what, call) else X
	Xdyad <- by_period(Xdyad, "Xdyad"); Xrow <- by_period(Xrow, "Xrow"); Xcol <- by_period(Xcol, "Xcol")
	refuse <- function(message, class, ...) {
		e <- new.env(parent = baseenv())
		vals <- list(...)
		for (nm in names(vals)) assign(nm, vals[[nm]], envir = e)
		.lame_abort(message, class = class, call = call, .envir = e)
	}
	# one name in two Unicode forms is two actors: said, never changed
	for (set in unique(list(rows, cols))) {
		twins <- .lame_unicode_twins(set, set, "")
		if (length(twins)) cli::cli_inform(c(
			"The actor set holds names that look the same and are two actors:",
			twins,
			"i" = "Write each name in one Unicode form (NFC, for instance) to make it one actor."
		), class = "lame_unicode_forms")
	}
	# the network of period t: its actor names on each axis, checked against the sets
	Y <- lapply(Y, .lame_plain_one)
	axes <- lapply(seq_len(N), function(t) {
		lapply(1:2, function(k) {
			set <- list(rows, cols)[[k]]
			have <- dimnames(Y[[t]])[[k]]
			if (is.null(have)) {
				if (dim(Y[[t]])[k] != length(set)) {
					refuse(c(
						"{.arg Y}{where} has no actor names on its {side}s and {d} of them where the actor set has {n}.",
						"i" = "A network without actor names is read by position, one entry per actor; name the actors to match them by name."
					), c("lame_bad_actor_names", "lame_bad_argument"),
						where = where_t(t), side = c("row", "column")[k], d = dim(Y[[t]])[k], n = length(set))
				}
				return(set)
			}
			out <- have[!have %in% set]
			if (length(out)) {
				refuse(c(
					"{.arg Y}{where} names actors that are not in the actor set: {.val {out}}.",
					.lame_unicode_twins(utils::head(out, 3L), set, "of the actor set"),
					"i" = "Every actor of the network is in the actor set given."
				), c("lame_bad_actor_names", "lame_bad_argument"), where = where_t(t), out = utils::head(out, 3L))
			}
			have
		})
	})
	# a slice whose leading axes carry the actors `nms` (one vector per axis) placed on `sets`
	place <- function(x, nms, sets) {
		d <- dim(x)
		dst <- lapply(d, seq_len)
		for (k in seq_along(sets)) dst[[k]] <- match(nms[[k]], sets[[k]])
		out <- array(NA, c(lengths(sets), d[-seq_along(sets)]))
		if (any(lengths(dst) == 0L)) return(out)
		do.call(`[<-`, c(list(out), dst, list(value = x)))
	}
	# every period of a covariate list, present, read as numbers and matched to its period's network
	periods_of <- function(X, what, kind, read) {
		empty <- which(vapply(X, is.null, logical(1L)))
		if (length(empty)) {
			refuse(c(
				"{.arg {what}} has an empty ({.code NULL}) entry for period{?s} {.val {p}}.",
				"i" = "Every period needs its covariate; give a matrix of {.code NA} for a period where the covariate is not known."
			), c("lame_covariate_periods", "lame_bad_argument"), what = what, p = if (is.null(names(X))) empty else names(X)[empty])
		}
		lapply(seq_len(N), function(t) {
			x <- read(X[[t]])
			if (is.data.frame(x)) {
				refuse(c(
					"{.arg {what}} contains non-numeric columns.",
					"i" = "Convert factors/characters to numeric indicators before fitting."
				), "lame_bad_argument", what = what)
			}
			yt <- Y[[t]]
			.lame_align_cov(x, kind, rownames(yt), colnames(yt), nrow(yt), ncol(yt), what, where_t(t), call)
		})
	}
	sfx <- function(nms, role) if (bip) .lame_apply_suffix(nms, role) else nms

	Y_out <- array(NA, c(length(rows), length(cols), N), dimnames = list(rows, cols, labs))
	for (t in seq_len(N)) Y_out[, , t] <- place(Y[[t]], axes[[t]], list(rows, cols))

	if (!is.null(Xdyad)) {
		Xdyad <- .lame_cov_by_name(.coerce_Xdyad_3d(periods_of(Xdyad, "Xdyad", "dyad", .lame_plain_one)), "Xdyad", TRUE, call)
		nms <- dimnames(Xdyad[[1L]])[[3L]] %||% .lame_default_cov_names(dim(Xdyad[[1L]])[3L], "dyad")
		nms <- sfx(nms, "dyad")
		slices <- lapply(seq_len(N), function(t) {
			z <- place(Xdyad[[t]], axes[[t]], list(rows, cols))
			dimnames(z) <- list(rows, cols, nms)
			z
		})
		Xdyad <- if (bip) slices else array(
			unlist(slices, use.names = FALSE),
			c(length(rows), length(cols), length(nms), N),
			dimnames = list(rows, cols, nms, labs)
		)
	}

	node <- function(X, k, role, what) {
		if (is.null(X)) return(NULL)
		set <- list(rows, cols)[[k]]
		X <- .lame_cov_by_name(periods_of(X, what, role, .lame_node_matrix), what, FALSE, call)
		p <- ncol(X[[1L]])
		nms <- colnames(X[[1L]])
		if (bip) nms <- sfx(nms %||% .lame_default_cov_names(p, role), role)
		out <- array(NA, c(length(set), p, N), dimnames = list(set, nms, labs))
		for (t in seq_len(N)) out[, , t] <- place(X[[t]], axes[[t]][k], list(set))
		out
	}
	Xrow <- node(Xrow, 1L, "row", "Xrow")
	Xcol <- node(Xcol, 2L, "col", "Xcol")

	list(Y = Y_out, Xdyad = Xdyad, Xrow = Xrow, Xcol = Xcol)
}

# the covariate names of one period: the third dimension of a dyadic array, the columns of a node matrix
.lame_cov_names_of <- function(x, dyadic) {
	dn <- dimnames(x)
	if (is.null(dn)) return(NULL)
	if (dyadic) { if (length(dim(x)) == 3L) dn[[3L]] else NULL } else if (length(dn) >= 2L) dn[[2L]] else NULL
}

# a covariate name is one covariate everywhere past the entry door: designs, coefficients, their units
# and new data are matched by name. Covariates of one argument that share a name (as the design names
# them: "x" and "x_dyad" are one name) are therefore renamed in the order given, as data.frame() renames
# repeated columns ("x", "x.1"). returns the names, with the repeated ones in the attribute `repeated`
.lame_cov_names_unique <- function(nms, role) {
	if (is.null(nms)) return(nms)
	ok <- !is.na(nms) & nzchar(nms)
	key <- .lame_apply_suffix(nms[ok], role)
	if (!anyDuplicated(key)) return(nms)
	stem <- sub(paste0("_", role, "$"), "", key)
	again <- key %in% key[duplicated(key)]
	nms[ok][again] <- make.unique(stem)[again]
	attr(nms, "repeated") <- unique(stem[duplicated(key)])
	nms
}

# the covariates of one argument (`arg`: Xdyad, Xrow or Xcol; one array or matrix, or a list of them by
# period) under names that are one covariate each (.lame_cov_names_unique), said once; a slice with an
# empty or missing name gets the default name of its place
.lame_cov_unique <- function(x, arg) {
	role <- switch(arg, Xdyad = "dyad", Xrow = "row", Xcol = "col")
	said <- NULL
	one <- function(z) {
		d <- dim(z)
		k <- if (role == "dyad") 3L else 2L
		if (is.null(d) || length(d) != k || is.null(dimnames(z)[[k]])) return(z)
		# a slice with no name among named ones takes the default name of its place (Xdyad2, Xrow1)
		nms <- dimnames(z)[[k]]
		blank <- is.na(nms) | !nzchar(nms)
		if (any(blank)) {
			nms[blank] <- .lame_default_cov_names(d[k], role)[blank]
			dimnames(z)[[k]] <- nms
		}
		new <- .lame_cov_names_unique(nms, role)
		if (is.null(attr(new, "repeated"))) return(z)
		if (is.null(said)) said <<- list(rep = attr(new, "repeated"), new = as.vector(new))
		dimnames(z)[[k]] <- as.vector(new)
		z
	}
	if (is.list(x) && !is.data.frame(x) && is.null(dim(x))) x[] <- lapply(x, one) else x <- one(x)
	if (!is.null(said)) {
		e <- new.env(parent = baseenv()); e$arg <- arg; e$rep <- said$rep; e$new <- said$new
		cli::cli_inform(c(
			"i" = "{.arg {arg}} gives more than one covariate the name {.val {rep}}; they are read in the order given, as {.val {new}}."
		), class = "lame_covariate_names_unique", .envir = e)
	}
	x
}

# the covariate names of the named periods of a covariate list against those of the first named
# period. the same names in another order: matched by name (`by_name`). other names: read in the order
# given under the first period's names, with a warning unless `quiet` (`renamed`), where no name the
# two periods share sits at another place; refused where one does, since a name is one covariate
.lame_cov_names_check <- function(X, what, dyadic, call = parent.frame(), quiet = FALSE) {
	nms <- lapply(X, .lame_cov_names_of, dyadic = dyadic)
	named <- which(!vapply(nms, is.null, logical(1L)))
	out <- list(named = named, ref = NULL, by_name = integer(0), renamed = integer(0))
	if (length(named) < 2L) return(out)
	ref <- nms[[named[1L]]]
	out$ref <- ref
	e <- new.env(parent = baseenv())
	e$what <- what; e$ref <- ref; e$p0 <- names(X)[named[1L]] %||% named[1L]
	for (t in named[-1L]) {
		got <- nms[[t]]
		if (identical(got, ref)) next
		if (length(got) == length(ref) && !anyDuplicated(ref) && !anyDuplicated(got) && setequal(got, ref)) {
			out$by_name <- c(out$by_name, t)
			next
		}
		same <- length(got) == length(ref) && all(!is.na(got) & !is.na(ref))
		if (!same || any(got != ref & (got %in% ref | ref %in% got))) {
			e$got <- got; e$p <- names(X)[t] %||% t
			.lame_abort(c(
				"{.arg {what}} names other covariates in period {.val {p}} ({.val {got}}) than in period {.val {p0}} ({.val {ref}}).",
				"i" = "Every period carries the same covariates; a period that names them in another order is matched by name."
			), class = c("lame_covariate_names", "lame_bad_argument"), call = call, .envir = e)
		}
		out$renamed <- c(out$renamed, t)
	}
	if (length(out$renamed) && !quiet) {
		t <- out$renamed[1L]
		e$got <- nms[[t]]; e$p <- names(X)[t] %||% t
		cli::cli_warn(c(
			"{.arg {what}} names its covariates {.val {got}} in period {.val {p}} and {.val {ref}} in period {.val {p0}}.",
			"i" = "They are read in the order given, under the names of period {.val {p0}}."
		), class = "lame_covariate_renamed", .envir = e)
	}
	out
}

# a covariate list with every named period in the covariate order, and under the names, of the first
# named period
.lame_cov_by_name <- function(X, what, dyadic, call = parent.frame()) {
	if (is.null(X) || !is.list(X)) return(X)
	chk <- .lame_cov_names_check(X, what, dyadic, call)
	for (t in chk$by_name) {
		X[[t]] <- if (dyadic) X[[t]][, , chk$ref, drop = FALSE] else X[[t]][, chk$ref, drop = FALSE]
	}
	# a period read in the order given carries the first period's names from here on
	for (t in chk$renamed) {
		if (dyadic) dimnames(X[[t]])[[3L]] <- chk$ref else colnames(X[[t]]) <- chk$ref
	}
	X
}

# names of `x` that differ from a name of `y` only in Unicode form (composed "\u00e9" against "e" and a
# combining accent), as message lines that show the code points of both; character(0) when none.
# the decomposition is that of R/nfd_table.R; a name is never changed
.lame_unicode_twins <- function(x, y, where) {
	wide <- function(v) unique(v[!is.na(v) & grepl("[^\\x01-\\x7f]", v, perl = TRUE, useBytes = TRUE)])
	x <- wide(x); y <- wide(y)
	if (!length(x) || !length(y)) return(character(0))
	kx <- vapply(x, .lame_nfd_key, ""); ky <- vapply(y, .lame_nfd_key, "")
	esc <- function(s) gsub("}", "}}", gsub("{", "{{", s, fixed = TRUE), fixed = TRUE)
	cps <- function(s) paste(sprintf("U+%04X", utf8ToInt(enc2utf8(s))), collapse = " ")
	out <- character(0)
	seen <- character(0)
	for (i in seq_along(x)) {
		for (jj in which(ky == kx[i] & !is.na(ky) & !is.na(kx[i]) & y != x[i])) {
			# a pair within one set is said once
			pair <- paste(sort(c(cps(x[i]), cps(y[jj])), method = "radix"), collapse = "|")
			if (pair %in% seen) next
			seen <- c(seen, pair)
			out <- c(out, paste0(
				"\"", esc(x[i]), "\" (", cps(x[i]), ") and \"", esc(y[jj]), "\"", if (nzchar(where)) " ", where, " (", cps(y[jj]),
				") differ only in Unicode form."
			))
		}
	}
	out <- utils::head(out, 3L)
	stats::setNames(out, rep("!", length(out)))
}

# the canonical decomposition of a name as text of its code points; NA for a name that is not UTF-8
.lame_nfd_key <- function(s) {
	v <- suppressWarnings(utf8ToInt(enc2utf8(s)))
	if (anyNA(v)) return(NA_character_)
	k <- match(v, .lame_nfd_cp)
	ends <- cumsum(.lame_nfd_len)
	parts <- lapply(seq_along(v), function(i) {
		if (is.na(k[i])) v[i] else .lame_nfd_seq[(ends[k[i]] - .lame_nfd_len[k[i]] + 1L):ends[k[i]]]
	})
	paste(unlist(parts), collapse = " ")
}
