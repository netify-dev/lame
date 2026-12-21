# default actor names and the data's actor grid, shared by every route

# actor, period, group and level names in one order on every machine. sort() follows LC_COLLATE, so the
# same data had another actor order, and with it another chain, under another locale. the order is fixed
# here and is the one sort() gives on a standard UTF-8 installation: punctuation, then digits, then
# letters without regard to case or accent; on a tie plain before accented, then lower case before upper
# case; any other character after those, by code point (R/name_order_table.R). numbers sort as numbers
.lame_sort_names <- function(x) {
	if (is.null(x)) return(NULL)
	if (!is.character(x)) return(sort(x, method = "radix"))
	x <- x[!is.na(x)]
	x[.lame_name_order(x)]
}

# the permutation that puts character names in that order (NA last)
.lame_name_order <- function(x) {
	x <- enc2utf8(as.character(x))
	n <- length(x)
	prim <- sec <- ter <- rep(NA_character_, n)
	for (i in seq_len(n)) {
		if (is.na(x[i])) next
		v <- suppressWarnings(utf8ToInt(x[i]))
		# a string that is not valid UTF-8 is ordered by its bytes
		if (anyNA(v)) {
			prim[i] <- x[i]
			sec[i] <- ter[i] <- ""
			next
		}
		ascii <- v < 128L
		fold <- match(v, .lame_fold_cp)
		folded <- !is.na(fold)
		piece <- intToUtf8(v, multiple = TRUE)
		piece[ascii] <- intToUtf8(.lame_ascii_rank[v[ascii] + 1L], multiple = TRUE)
		piece[folded] <- .lame_fold_key[fold[folded]]
		prim[i] <- paste(piece, collapse = "")
		sec[i] <- paste(as.integer(folded), collapse = "")
		ter[i] <- paste(as.integer((ascii & v >= 65L & v <= 90L) | (folded & .lame_fold_upper[fold])), collapse = "")
	}
	order(prim, sec, ter, x, method = "radix")
}

# a factor whose levels are the names in that order (factor() would follow LC_COLLATE)
.lame_name_factor <- function(x) if (is.factor(x)) x else factor(x, levels = .lame_sort_names(unique(x)))

# one rule for unnamed actors on every route: one-mode actors a01, a02, ..., two-mode actors
# row01, ... and col01, ..., zero-padded to the width of the count so that a sort by name keeps
# the order of the input
.lame_default_actor_names <- function(n, side = c("actor", "row", "col")) {
	side <- .chk_choice(side)
	prefix <- switch(side, actor = "a", row = "row", col = "col")
	if (!length(n) || n < 1L) return(character(0))
	# a chain begun by a release that named them a1, a2, ... continues under those names (.lame_resume_as_begun)
	if (isTRUE(.ame_core_env$unpadded_names)) return(paste0(prefix, seq_len(n)))
	sprintf("%s%0*d", prefix, nchar(n), seq_len(n))
}

# a call that starts from the state of a chain begun under the default names of an earlier release
# (.lame_resume_as_begun) names unnamed data as that chain did, for the length of the calling function:
# lame_resume(), update() of a continued fit, a call given its start values
.core_names_as_begun <- function(start_vals, envir = parent.frame()) {
	if (!.lame_resume_as_begun(start_vals)$unpadded) return(invisible(FALSE))
	was <- .ame_core_env$unpadded_names
	.ame_core_env$unpadded_names <- TRUE
	do.call(on.exit, list(substitute(.ame_core_env$unpadded_names <- w, list(w = was)), add = TRUE), envir = envir)
	invisible(TRUE)
}

# the default names of n unnamed actors as a fit holds them: the padded ones, or a1, a2, ... (row1,
# col1) where the fit's actors carry those (a chain begun by a release before 1.4.5 and continued)
.lame_fit_default_names <- function(fit, n, side) {
	nm <- .lame_default_actor_names(n, side)
	plain <- sub("^([a-z]+)0+", "\\1", nm)
	if (identical(plain, nm)) return(nm)
	ord <- .fit_actor_order(fit)
	held <- if (side == "col") ord$cols else ord$rows
	if (sum(plain %in% held) > sum(nm %in% held)) plain else nm
}

# a one-mode network named on one side only: the one set of names names both sides, on every period.
# Y is a matrix, an array (actor x actor x ...) or a list of them; a two-mode or rectangular slice, and
# a slice named on both sides or on neither, are left as given
.lame_one_side_names <- function(Y, bip = FALSE) {
	fill <- function(y) {
		d <- dim(y)
		if (bip || is.data.frame(y) || length(d) < 2L || d[1L] != d[2L]) return(y)
		dn <- dimnames(y)
		if (is.null(dn) || is.null(dn[[1L]]) == is.null(dn[[2L]])) return(y)
		if (is.null(dn[[1L]])) dn[[1L]] <- dn[[2L]] else dn[[2L]] <- dn[[1L]]
		dimnames(y) <- dn
		y
	}
	if (is.list(Y) && !is.data.frame(Y) && is.null(dim(Y))) {
		Y[] <- lapply(Y, fill)
		return(Y)
	}
	fill(Y)
}

# give an unnamed network and its covariates the default actor names. Y is a matrix, a 3-d array
# (actor x actor x period) or a list of matrices; a network that carries any actor name is returned
# as it is. covariates take the names on the axes whose size is the network's: dyadic arrays on
# their first two axes, node covariates on their first
.lame_name_network <- function(Y, Xdyad = NULL, Xrow = NULL, Xcol = NULL, bip = FALSE) {
	Y <- .lame_one_side_names(Y, bip)
	out <- list(Y = Y, Xdyad = Xdyad, Xrow = Xrow, Xcol = Xcol)
	slices <- if (is.list(Y) && !is.data.frame(Y) && is.null(dim(Y))) Y else list(Y)
	if (!length(slices) || any(vapply(slices, function(y) is.null(dim(y)) || length(dim(y)) < 2L, logical(1))))
		return(out)
	if (any(vapply(slices, function(y) !is.null(dimnames(y)[[1L]]) || !is.null(dimnames(y)[[2L]]), logical(1))))
		return(out)
	n <- max(vapply(slices, nrow, integer(1))); m <- max(vapply(slices, ncol, integer(1)))
	# a rectangular network is two-mode whatever the mode argument says
	bip <- bip || any(vapply(slices, function(y) nrow(y) != ncol(y), logical(1)))
	rows <- .lame_default_actor_names(n, if (bip) "row" else "actor")
	cols <- if (bip) .lame_default_actor_names(m, "col") else .lame_default_actor_names(m, "actor")
	name_axes <- function(x, axes) {
		if (is.null(x) || is.data.frame(x)) return(x)
		if (is.list(x) && is.null(dim(x))) return(lapply(x, name_axes, axes = axes))
		if (is.null(dim(x))) {
			if (is.numeric(x) && is.null(names(x)) && length(x) == length(axes[[1L]])) names(x) <- axes[[1L]]
			return(x)
		}
		dn <- dimnames(x) %||% vector("list", length(dim(x)))
		for (k in seq_along(axes)) {
			if (k <= length(dim(x)) && is.null(dn[[k]]) && dim(x)[k] == length(axes[[k]])) dn[[k]] <- axes[[k]]
		}
		dimnames(x) <- dn
		x
	}
	name_y <- function(y) {
		dn <- dimnames(y) %||% vector("list", length(dim(y)))
		dn[[1L]] <- rows[seq_len(nrow(y))]
		dn[[2L]] <- cols[seq_len(ncol(y))]
		dimnames(y) <- dn
		y
	}
	out$Y <- if (is.list(Y) && is.null(dim(Y))) lapply(Y, name_y) else name_y(Y)
	out$Xdyad <- name_axes(Xdyad, list(rows, cols))
	out$Xrow <- name_axes(Xrow, list(rows))
	out$Xcol <- name_axes(Xcol, list(cols))
	out
}

# the actor grid of the data of period t as the user gave it at fit time, read from the fit's
# fingerprint of its input (fit$data_print): the row and column names, or the default names of an
# unnamed network; NULL for a fit without the fingerprint. defaults = FALSE gives the names as the
# data carried them (NULL where they carried none)
.lame_input_grid <- function(fit, t = 1L, defaults = TRUE) {
	dp <- fit[["data_print", exact = TRUE]]
	dp <- if (is.list(dp)) dp[["Y"]] else NULL
	if (is.null(dp)) return(NULL)
	bip <- identical(fit[["mode"]], "bipartite")
	if (is.null(dp[["dim"]])) {
		# a list of periods: by the fit's period name, else by position
		if (!length(dp)) return(NULL)
		periods <- names(fit[["YPM"]]) %||% names(fit[["EZ"]])
		k <- if (!is.null(names(dp)) && !is.null(periods) && t <= length(periods)) match(periods[t], names(dp)) else t
		if (is.na(k) || k > length(dp)) return(NULL)
		dp <- dp[[k]]
		if (!is.list(dp) || is.null(dp[["dim"]])) return(NULL)
	}
	d <- dp[["dim"]]; dn <- dp[["dimnames"]]
	if (!defaults) return(list(rows = if (length(dn) >= 1L) dn[[1L]], cols = if (length(dn) >= 2L) dn[[2L]]))
	if (length(d) < 2L) return(NULL)
	rows <- dn[[1L]] %||% (if (!bip && d[1L] == d[2L]) dn[[2L]]) %||% .lame_fit_default_names(fit, d[1L], if (bip) "row" else "actor")
	cols <- dn[[2L]] %||% if (bip) .lame_fit_default_names(fit, d[2L], "col") else (dn[[1L]] %||% .lame_fit_default_names(fit, d[2L], "actor"))
	list(rows = rows, cols = cols)
}

# newdata of one role (dyad, row or col) placed on the data's actor grid (decision R14): an unnamed
# axis the size of the data's actors at fit time takes their names, so it is read in the order the
# data were given; then the actors the fit left out are removed by name
.lame_newdata_on_grid <- function(x, fit, t = 1L, role = c("dyad", "row", "col")) {
	role <- .chk_choice(role)
	if (is.null(x) || is.data.frame(x)) return(x)
	if (is.null(dim(x))) {
		if (role == "dyad" || !is.numeric(x)) return(x)
		x <- matrix(x, ncol = 1L, dimnames = list(names(x), NULL))
	}
	grid <- .lame_input_grid(fit, t)
	dropped <- fit[["dropped_actors", exact = TRUE]]
	drop_r <- if (is.list(dropped)) dropped$row else dropped
	drop_c <- if (is.list(dropped)) dropped$col else dropped
	axes <- switch(
		role,
		dyad = list(list(1L, grid$rows, drop_r), list(2L, grid$cols, drop_c)),
		row = list(list(1L, grid$rows, drop_r)),
		col = list(list(1L, grid$cols, drop_c))
	)
	dn <- dimnames(x) %||% vector("list", length(dim(x)))
	idx <- lapply(dim(x), seq_len)
	for (a in axes) {
		k <- a[[1L]]
		if (is.null(dn[[k]]) && !is.null(a[[2L]]) && dim(x)[k] == length(a[[2L]])) dn[[k]] <- a[[2L]]
		if (!is.null(dn[[k]]) && length(a[[3L]])) idx[[k]] <- which(!dn[[k]] %in% a[[3L]])
	}
	dimnames(x) <- dn
	x <- do.call(`[`, c(list(x), idx, list(drop = FALSE)))
	x <- .lame_newdata_drop_covariates(x, fit, role)
	x
}

# the covariates a fit left out (a constant covariate of a data-induced ordinal fit): their design
# names, and the positions of the dyadic ones among the dyadic covariates the user gave
.lame_dropped_covariates <- function(design_names, const) {
	is_dyad <- grepl("_dyad$", design_names)
	list(
		names = design_names[const],
		dyad_index = which(const[is_dyad]),
		n_dyad = sum(is_dyad)
	)
}

# newdata in the form of the fitted data (decision R21), on every route and reader: a slice (dyadic)
# or column (node) of a covariate the fit left out (`dropped_covariates`: a constant covariate the
# intercept carries, .lame_drop_constant_covariates(), or one of a data-induced ordinal fit) is matched
# by name (with or without its role suffix), or by position when unnamed and as many as the data's,
# and left out
.lame_newdata_drop_covariates <- function(x, fit, role = c("dyad", "row", "col")) {
	role <- .chk_choice(role)
	dc <- fit[["dropped_covariates", exact = TRUE]]
	idx <- dc[[paste0(role, "_index")]]
	if (is.null(dc) || !length(idx) || !(is.numeric(x) || is.logical(x))) return(x)
	k <- if (role == "dyad") 3L else 2L
	if (role == "dyad" && length(dim(x)) == 2L) x <- array(x, c(dim(x), 1L), dimnames = c(dimnames(x) %||% list(NULL, NULL), list(NULL)))
	if (role != "dyad" && is.null(dim(x))) x <- matrix(x, ncol = 1L, dimnames = list(names(x), NULL))
	if (length(dim(x)) != k) return(x)
	nd <- dimnames(x)[[k]]
	suffix <- paste0("_", role)
	gone <- grep(paste0(suffix, "$"), dc$names, value = TRUE)
	drop <- if (!is.null(nd)) {
		which(nd %in% c(gone, substr(gone, 1L, nchar(gone) - nchar(suffix))))
	} else if (identical(as.integer(dim(x)[k]), as.integer(dc[[paste0("n_", role)]]))) {
		idx
	} else {
		integer(0)
	}
	if (!length(drop)) return(x)
	if (k == 3L) x[, , -drop, drop = FALSE] else x[, -drop, drop = FALSE]
}

# place of each covariate of the fit (`want`, its design names) among the slices (dyadic) or columns
# (nodal) of a newdata named `got` (decisions R96, R107; the rule R14 gives periods): names that are the
# fit's names in any order are placed by name, with or without the role suffix; unnamed slices by
# position; when the fit's covariates carry the package's default names (the user gave none,
# .lame_is_default_cov_names) and the counts agree, by position whatever the newdata calls them; other
# names are refused. One rule for predict(), simulate() and the forecasts of every route
.lame_dyad_slice_index <- function(got, want, where = "", role = c("dyad", "row", "col", "node")) {
	role <- .chk_choice(role)
	if (is.null(got) || is.null(want)) return(seq_along(want))
	sfx <- paste0("_", role, "$")
	# names given twice are read as the entry door reads them (.lame_cov_names_unique)
	got <- as.vector(.lame_cov_names_unique(got, role))
	have <- .lame_apply_suffix(got, role)
	need <- .lame_apply_suffix(want, role)
	if (!anyDuplicated(have) && setequal(have, need)) return(match(need, have))
	if (length(got) == length(want) && .lame_is_default_cov_names(sub(sfx, "", need), role)) {
		return(seq_along(want))
	}
	what <- switch(role, dyad = "dyadic-covariate", row = "row-covariate", col = "column-covariate", node = "node-covariate")
	arg <- switch(role, dyad = "Xdyad", row = "Xrow", col = "Xcol", node = "Xrow")
	.lame_abort(c(
		"{.arg newdata}{where} has {what} names that do not match the fit.",
		"x" = "It names {.val {got}}; the fit has {.val {sub(sfx, '', need)}}.",
		"i" = "Use the covariate names of the fitted {.arg {arg}}, or leave them unnamed to place them in the fit's order."
	), class = "lame_newdata_covariates")
}

# the covariates of one role of a newdata (`k` of them, named `got`) placed among the fit's of that role
# (`want`, its design names), the one reader of predict(), simulate() and the forecasts of the samplers
# (decisions R96, R106, R107): as many as the fit holds, then by name or by position as
# .lame_dyad_slice_index() rules; a newdata with another count is refused
.lame_newdata_cov_index <- function(got, k, want, where = "", role = c("dyad", "row", "col", "node")) {
	role <- .chk_choice(role)
	if (k != length(want)) {
		what <- switch(role, dyad = "dyadic slice", row = "row-covariate column", col = "column-covariate column", node = "node-covariate column")
		fitted <- sub(paste0("_", role, "$"), "", .lame_apply_suffix(want, role))
		.lame_abort(c(
			"{.arg newdata}{where} has {k} {what}{?s} but the model has {length(want)}{if (length(want)) paste0(' (', paste(fitted, collapse = ', '), ')') else ''}.",
			"i" = "Supply one {what} per covariate of that kind in the fit; the intercept and the covariates of a kind not given are held at their fitted values."
		), class = "lame_newdata_covariates")
	}
	.lame_dyad_slice_index(got, want, where, role)
}

# a list of per-period newdata placed by period (decision R14): named with the fit's period names,
# by name; unnamed, by position; names the fit does not hold are refused
.lame_newdata_periods <- function(x, fit, what = "newdata") {
	if (!is.list(x) || is.data.frame(x) || !is.null(dim(x))) return(x)
	nm <- names(x)
	periods <- names(fit[["YPM"]]) %||% names(fit[["EZ"]])
	if (is.null(nm) || all(!nzchar(nm)) || is.null(periods) || !is.list(fit[["YPM"]] %||% fit[["EZ"]])) return(x)
	if (!anyDuplicated(nm) && all(nm %in% periods)) {
		if (length(nm) == length(periods)) return(x[periods])
		return(x[periods[periods %in% nm]])
	}
	.lame_abort(
		c(
			"{.arg {what}} names periods the fit does not hold: {.val {setdiff(nm, periods)}}.",
			"i" = "Name its elements with the fit's periods ({.val {periods}}), or leave them unnamed to place them by position."
		),
		class = "lame_newdata_periods",
		call = NULL
	)
}

# the per-period newdata of a panel fit with `n_fit` periods, read for `n` periods (predict(): the
# fitted ones; simulate(): its n_time), placed by period as .lame_newdata_periods() places it: an
# unnamed list gives one element per fitted period or one per period read; a list named with the fit's
# periods must hold every fitted period read (the first n of them, all when n exceeds n_fit). Other
# lists are refused. The elements of the n periods are returned; past the fitted periods the fitted
# periods' elements repeat in turn, as the fit's own covariates do (unnamed: placed by position)
.lame_newdata_period_list <- function(x, fit, n_fit, n = n_fit, what = "newdata", role = "dyad") {
	x <- .lame_newdata_periods(x, fit, what)
	k <- length(x)
	periods <- names(fit[["YPM"]]) %||% names(fit[["EZ"]])
	named <- !is.null(names(x)) && any(nzchar(names(x))) && !is.null(periods)
	need <- if (named) periods[seq_len(min(n, n_fit))] else character()
	ok <- if (named) all(need %in% names(x)) else k == n_fit || k == n
	if (!ok) {
		thing <- switch(role, dyad = "dyadic covariate array", row = "row covariate matrix", col = "column covariate matrix")
		if (n == n_fit) .lame_abort(c(
			"{.arg {what}} has {k} slice{?s} but the fit has {.val {n_fit}}.",
			"i" = "Supply one {thing} per time period."
		), class = "lame_bad_argument")
		.lame_abort(c(
			"{.arg {what}} has {k} slice{?s} but the fit has {.val {n_fit}} period{?s} and the simulation {.val {n}}.",
			"i" = if (named) "A list named by period must hold the periods simulated: {.val {need}}." else "Supply one {thing} per fitted period or one per simulated period."
		), class = "lame_bad_argument")
	}
	if (named) x <- x[need]
	if (length(x) > n) x <- x[seq_len(n)]
	if (length(x) < n) x <- unname(x)[(seq_len(n) - 1L) %% length(x) + 1L]
	x
}

# a logical network with `family` not given is fitted as binary (decision R15), with one message;
# TRUE when Y is such a network
.lame_logical_binary <- function(Y) {
	slices <- if (is.list(Y) && is.null(dim(Y)) && !inherits(Y, "netify")) Y else list(Y)
	if (!length(slices) || !all(vapply(slices, function(y) is.logical(y) && !is.null(dim(y)), logical(1)))) return(FALSE)
	cli::cli_inform(
		c("i" = "{.arg Y} is a logical network, so it is fitted with {.code family = \"binary\"} (TRUE is a tie); pass {.arg family} to choose another."),
		class = "lame_logical_binary"
	)
	TRUE
}

# design slices (along `along`) that are constant over the observed cells, for a data-induced
# ordinal fit, whose cutpoints take the place of the intercept; their names are given in a message
.lame_ordinal_constant_slices <- function(X, along = 3L, refuse = FALSE) {
	p <- dim(X)[along]
	if (!length(p) || p == 0L) return(logical(0))
	const <- vapply(seq_len(p), function(k) {
		idx <- lapply(dim(X), seq_len); idx[[along]] <- k
		v <- do.call(`[`, c(list(X), idx))
		v <- v[is.finite(v)]
		length(v) > 0L && all(v == v[1L])
	}, logical(1))
	if (any(const)) {
		nm <- dimnames(X)[[along]] %||% paste0("covariate ", seq_len(p))
		# a symmetric fit pairs its node covariates by position, so one cannot be left out there; a
		# dyadic one is left out as on a directed fit
		nodal <- const & !grepl("_dyad$", nm)
		if (refuse && any(nodal)) .lame_abort(c(
			"{cli::qty(sum(nodal))}Covariate{?s} {.val {nm[nodal]}} {?is/are} constant, and a data-induced ordinal fit has no level for {?it/them} to explain: its cutpoints take the place of an intercept.",
			"i" = "{cli::qty(sum(nodal))}Leave {?it/them} out of the covariates, or use {.code ordinal_cutpoints = \"explicit\"} to estimate a level."
		), class = "lame_ordinal_constant_covariate", call = NULL)
		cli::cli_inform(c(
			"i" = "{cli::qty(sum(const))}Covariate{?s} {.val {nm[const]}} {?is/are} constant, and a data-induced ordinal fit has no level for {?it/them} to explain: its cutpoints take the place of an intercept. {?It is/They are} left out of the fit.",
			"i" = "Use {.code ordinal_cutpoints = \"explicit\"} to estimate a level."
		), class = "lame_ordinal_constant_covariate")
	}
	const
}

# a call with some arguments set to given values (the call a fit keeps for update())
.lame_call_set <- function(cl, ...) {
	v <- list(...)
	for (nm in names(v)) cl[[nm]] <- v[[nm]]
	cl
}

# default names of unnamed covariates on every route (decision R21), as the sampler has always named
# them: Xdyad1, Xdyad2, ... for dyadic slices, Xrow1, ... and Xcol1, ... for nodal columns, Xnode1, ...
# for the pooled nodal columns of a symmetric fit; the coefficient adds the role (Xdyad1_dyad)
.lame_default_cov_names <- function(p, role = c("dyad", "row", "col", "node")) {
	role <- .chk_choice(role)
	if (!length(p) || p < 1L) return(character(0))
	paste0(switch(role, dyad = "Xdyad", row = "Xrow", col = "Xcol", node = "Xnode"), seq_len(p))
}

# are these the names the package gave covariates the user left unnamed? the names above, or those of
# fits saved by earlier builds: the fast route named a matrix Xdyad "Xdyad" and unnamed covariates
# dyad1, ..., row1, ..., col1, ...; the sampler of lame() named unnamed dyadic slices X1, X2, ...
.lame_is_default_cov_names <- function(x, role = c("dyad", "row", "col", "node")) {
	role <- .chk_choice(role)
	p <- length(x)
	given <- list(.lame_default_cov_names(p, role))
	if (role != "node") given <- c(given, list(paste0(role, seq_len(p))))
	if (role == "dyad") given <- c(given, list(paste0("X", seq_len(p))), if (p == 1L) list("Xdyad"))
	any(vapply(given, identical, logical(1), x))
}
