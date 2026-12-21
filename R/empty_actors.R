# actors with no observed cell

# rows of a node covariate that are missing for the actors `nms` (n of them); a named covariate is
# matched by name, an unnamed one by position; names matching no actor are left to the name checks
.lame_node_cov_missing <- function(x, nms, n) {
	m <- if (is.null(dim(x))) matrix(x, ncol = 1L, dimnames = list(names(x), NULL)) else as.matrix(x)
	bad <- !stats::complete.cases(m)
	rn <- rownames(m)
	if (!is.null(nms) && !is.null(rn) && !identical(rn, as.character(seq_len(nrow(m))))) {
		i <- match(nms, rn)
		if (all(is.na(i))) return(rep(FALSE, length(nms)))
		out <- rep(TRUE, length(nms))
		out[!is.na(i)] <- bad[i[!is.na(i)]]
		return(out)
	}
	if (nrow(m) == n) bad else rep(FALSE, n)
}

# observed cells of one period, with covariate missingness carried in as the samplers carry it
.lame_covariate_observed_cells <- function(y, xd, xr, xc, bip, symmetric) {
	obs <- matrix(is.finite(y), nrow(y), ncol(y))
	if (!bip && nrow(y) == ncol(y)) diag(obs) <- FALSE
	rn <- rownames(y)
	cn <- colnames(y) %||% (if (!bip) rn)
	# a node covariate of a symmetric network enters every dyad of its actor
	sym <- isTRUE(symmetric) && nrow(y) == ncol(y)
	if (!is.null(xr)) {
		bad <- .lame_node_cov_missing(xr, rn, nrow(y))
		obs[bad, ] <- FALSE
		if (sym) obs[, bad] <- FALSE
	}
	if (!is.null(xc)) {
		bad <- .lame_node_cov_missing(xc, cn, ncol(y))
		obs[, bad] <- FALSE
		if (sym) obs[bad, ] <- FALSE
	}
	if (!is.null(xd)) {
		if (length(dim(xd)) == 2L) {
			xd <- array(
				xd,
				c(dim(xd), 1L),
				dimnames = c(dimnames(xd) %||% list(NULL, NULL), list(NULL))
			)
		}
		miss <- rowSums(is.na(xd), dims = 2L) > 0
		dn <- dimnames(xd)
		if (!is.null(rn) && !is.null(dn[[1L]])) {
			ri <- match(rn, dn[[1L]])
			ci <- match(cn, if (bip) dn[[2L]] else dn[[1L]])
			placed <- matrix(!all(is.na(ri)) && !all(is.na(ci)), nrow(y), ncol(y))
			placed[!is.na(ri), !is.na(ci)] <- miss[ri[!is.na(ri)], ci[!is.na(ci)]]
			miss <- placed
		} else if (!identical(dim(miss), dim(obs))) {
			miss <- matrix(FALSE, nrow(y), ncol(y))
		}
		# a symmetric dyad missing in one triangle is filled from the other one
		if (sym) miss <- miss & t(miss)
		obs[miss] <- FALSE
	}
	obs
}

# actor keys of a period: names, or positions for an unnamed slice
.lame_actor_keys <- function(nms, n) nms %||% as.character(seq_len(n))

# the row and column actors without an observed cell in any period; a one-mode actor counts as
# observed when it has a cell as sender or as receiver
.lame_empty_actors <- function(Y, Xdyad, Xrow, Xcol, bip, symmetric) {
	row_seen <- col_seen <- row_obs <- col_obs <- character(0)
	for (t in seq_along(Y)) {
		y <- Y[[t]]
		obs <- .lame_covariate_observed_cells(y, Xdyad[[t]], Xrow[[t]], Xcol[[t]], bip, symmetric)
		rk <- .lame_actor_keys(rownames(y), nrow(y))
		ck <- .lame_actor_keys(colnames(y) %||% (if (!bip) rownames(y)), ncol(y))
		row_seen <- union(row_seen, rk)
		col_seen <- union(col_seen, ck)
		row_obs <- union(row_obs, rk[rowSums(obs) > 0])
		col_obs <- union(col_obs, ck[colSums(obs) > 0])
	}
	if (bip) {
		return(list(
			row = setdiff(row_seen, row_obs),
			col = setdiff(col_seen, col_obs),
			n_row = length(row_seen),
			n_col = length(col_seen)
		))
	}
	seen <- union(row_seen, col_seen)
	empty <- setdiff(seen, union(row_obs, col_obs))
	list(
		row = empty,
		col = empty,
		n_row = length(seen),
		n_col = length(seen),
		sender_only = setdiff(row_obs, col_obs),
		receiver_only = setdiff(col_obs, row_obs)
	)
}

# keep the rows (and columns) of x that are not dropped, by name when x is named and by the
# position of its period's actors otherwise
.lame_keep_actors <- function(x, drop_row, drop_col = NULL, keep_r, keep_c = NULL) {
	if (is.null(x)) return(x)
	d <- dim(x)
	if (is.null(d)) return(if (length(x) == length(keep_r)) x[keep_r] else x)
	rn <- rownames(x)
	named <- !is.null(rn) && !identical(rn, as.character(seq_len(d[1L])))
	ir <- if (named) !(rn %in% drop_row) else if (d[1L] == length(keep_r)) keep_r else rep(TRUE, d[1L])
	if (is.null(keep_c) || is.data.frame(x)) return(x[ir, , drop = FALSE])
	cn <- colnames(x)
	ic <- if (named && !is.null(cn)) {
		!(cn %in% drop_col)
	} else if (d[2L] == length(keep_c)) keep_c else rep(TRUE, d[2L])
	.lame_cut_rows_cols(x, ir, ic)
}

# x[ri, ci] on the first two margins of a matrix or a 3-d or 4-d array, the other margins kept whole
.lame_cut_rows_cols <- function(x, ri, ci) {
	switch(
		length(dim(x)) - 1L,
		x[ri, ci, drop = FALSE],
		x[ri, ci, , drop = FALSE],
		x[ri, ci, , , drop = FALSE]
	)
}

# the periods of a network as a list of matrices: a list stays, a 3-d array is cut along its third
# dimension, a single matrix is one period
.lame_period_slices <- function(Y) {
	if (is.list(Y) && !is.data.frame(Y)) Y else if (length(dim(Y)) == 3L) lapply(seq_len(dim(Y)[3L]), function(t) Y[, , t]) else list(Y)
}

# a panel input as a list of periods: a list stays, an array is cut along its last dimension
.lame_period_list <- function(x, nd) {
	if (is.null(x) || (is.list(x) && !is.data.frame(x))) return(x)
	d <- dim(x)
	if (length(d) != nd) return(NULL)
	lapply(seq_len(d[nd]), function(t) {
		if (nd == 3L) return(x[, , t])
		array(x[, , , t], dim(x)[1:3], dimnames = dimnames(x)[1:3])
	})
}

# the data without the actors that have no observed cell, and their names (NULL when none); Y is one
# matrix, or a panel as a list of matrices or a 3-d array with Xdyad a list or 4-d array
.lame_drop_cell_less_actors <- function(Y, Xdyad, Xrow, Xcol, bip, symmetric, longitudinal) {
	none <- list(Y = Y, Xdyad = Xdyad, Xrow = Xrow, Xcol = Xcol, dropped = NULL)
	y_array <- longitudinal && is.array(Y) && !is.list(Y)
	as_list <- function(x) if (is.list(x) && !is.data.frame(x)) x
	if (longitudinal) {
		Yl <- .lame_period_list(Y, 3L)
		if (y_array) {
			dn <- dimnames(Y)
			Yl <- lapply(Yl, function(y) {
				dimnames(y) <- dn[1:2]
				y
			})
		}
		Xdl <- .lame_period_list(Xdyad, 4L)
		Xrl <- as_list(Xrow)
		Xcl <- as_list(Xcol)
	} else {
		Yl <- list(Y)
		Xdl <- if (!is.null(Xdyad)) list(Xdyad)
		Xrl <- if (!is.null(Xrow)) list(Xrow)
		Xcl <- if (!is.null(Xcol)) list(Xcol)
	}
	two_d <- vapply(Yl, function(y) length(dim(y)) == 2L, logical(1))
	if (!is.list(Yl) || !length(Yl) || !all(two_d)) return(none)
	if (length(Xdl) != length(Yl)) Xdl <- NULL
	if (length(Xrl) != length(Yl)) Xrl <- NULL
	if (length(Xcl) != length(Yl)) Xcl <- NULL
	empty <- .lame_empty_actors(Yl, Xdl, Xrl, Xcl, bip, symmetric)
	any_empty <- length(empty$row) || length(empty$col)
	if (any_empty) .lame_inform_dropped(if (bip) empty[c("row", "col")] else empty$row, longitudinal)
	if (!bip && !isTRUE(symmetric)) {
		.lame_inform_one_sided(empty$sender_only, "sender", longitudinal)
		.lame_inform_one_sided(empty$receiver_only, "receiver", longitudinal)
	}
	if (!any_empty) return(none)
	n_row <- empty$n_row - length(empty$row)
	n_col <- empty$n_col - length(empty$col)
	if (n_row < 3L || n_col < 3L) {
		.lame_abort(c(
			"Too few actors have an observed cell to fit the model.",
			"i" = "{n_row} row and {n_col} column actors have one; at least 3 per mode are needed.",
			"i" = "Give more observed cells (a tie value that is not {.code NA}, with covariates that are not {.code NA}) so that at least 3 actors on each side have one."
		), class = "lame_too_few_actors")
	}
	# the actors kept in period t, on the rows and on the columns
	keep_r <- function(t) {
		y <- Yl[[t]]
		!(.lame_actor_keys(rownames(y), nrow(y)) %in% empty$row)
	}
	keep_c <- function(t) {
		y <- Yl[[t]]
		!(.lame_actor_keys(colnames(y) %||% (if (!bip) rownames(y)), ncol(y)) %in% empty$col)
	}
	if (!longitudinal) {
		Y <- Y[keep_r(1L), keep_c(1L), drop = FALSE]
	} else if (y_array) {
		Y <- Y[keep_r(1L), keep_c(1L), , drop = FALSE]
	} else {
		Y[] <- lapply(seq_along(Y), function(t) Y[[t]][keep_r(t), keep_c(t), drop = FALSE])
	}
	dyad_cut <- function(x, t) .lame_keep_actors(x, empty$row, empty$col, keep_r(t), keep_c(t))
	if (!longitudinal || (is.array(Xdyad) && !is.list(Xdyad))) {
		Xdyad <- dyad_cut(Xdyad, 1L)
	} else if (!is.null(as_list(Xdyad))) {
		Xdyad[] <- lapply(seq_along(Xdyad), function(t) dyad_cut(Xdyad[[t]], t))
	}
	# node covariates follow their side: Xrow the row actors, Xcol the column actors
	node_cut <- function(X, drop, keep) {
		if (!longitudinal) return(.lame_keep_actors(X, drop, NULL, keep(1L)))
		if (is.null(as_list(X))) return(X)
		X[] <- lapply(seq_along(X), function(t) .lame_keep_actors(X[[t]], drop, NULL, keep(t)))
		X
	}
	Xrow <- node_cut(Xrow, empty$row, keep_r)
	Xcol <- node_cut(Xcol, empty$col, keep_c)
	dropped <- if (bip) list(row = empty$row, col = empty$col) else empty$row
	list(Y = Y, Xdyad = Xdyad, Xrow = Xrow, Xcol = Xcol, dropped = dropped)
}

# the data as every route fits it: without the actors that have no observed cell
# (.lame_drop_cell_less_actors(); `dropped` names them) and, in a model with an intercept, without the
# covariates constant over the observed cells (.lame_drop_constant_covariates(); `constant` records them
# as a fit's `dropped_covariates`)
.lame_drop_empty_actors <- function(Y, Xdyad, Xrow, Xcol, bip, symmetric, longitudinal, intercept = FALSE) {
	out <- .lame_drop_cell_less_actors(Y, Xdyad, Xrow, Xcol, bip, symmetric, longitudinal)
	cc <- .lame_drop_constant_covariates(out$Y, out$Xdyad, out$Xrow, out$Xcol, bip, symmetric, longitudinal, intercept)
	if (is.null(cc)) return(out)
	out["Xdyad"] <- list(cc$Xdyad)
	out["Xrow"] <- list(cc$Xrow)
	out["Xcol"] <- list(cc$Xcol)
	out$constant <- cc$constant
	out
}

# a covariate constant (and not zero) over the observed cells of every period duplicates the model's
# intercept: with intercept = TRUE it is dropped before fitting, with one message, and the intercept
# carries it, so the fit is the fit without it. Returns NULL when none is dropped, else the covariates
# and `constant`, the record a fit keeps as `dropped_covariates` (.lame_dropped_covariates(): the design
# names, and per argument the positions dropped among the slices or columns given and their count),
# which .lame_newdata_drop_covariates() reads
.lame_drop_constant_covariates <- function(Y, Xdyad, Xrow, Xcol, bip, symmetric, longitudinal, intercept) {
	if (!isTRUE(intercept)) return(NULL)
	as_list <- function(x) if (is.list(x) && !is.data.frame(x)) x
	node <- function(x) if (!is.null(x) && is.null(dim(x))) matrix(x, ncol = 1L, dimnames = list(names(x), NULL)) else x
	if (longitudinal) {
		Yl <- .lame_period_list(Y, 3L)
		Xdl <- .lame_period_list(Xdyad, 4L)
		Xrl <- lapply(as_list(Xrow), node)
		Xcl <- lapply(as_list(Xcol), node)
	} else {
		Yl <- list(Y)
		Xdl <- if (!is.null(Xdyad)) list(if (length(dim(Xdyad)) == 2L) array(Xdyad, c(dim(Xdyad), 1L)) else Xdyad)
		Xrl <- if (!is.null(Xrow)) list(node(Xrow))
		Xcl <- if (!is.null(Xcol)) list(node(Xcol))
	}
	ok <- function(xl, k) {
		length(xl) == length(Yl) && all(vapply(xl, function(x) (is.numeric(x) || is.logical(x)) && length(dim(x)) == k, logical(1L))) &&
			length(unique(vapply(xl, function(x) dim(x)[k], integer(1L)))) == 1L
	}
	if (!is.list(Yl) || !length(Yl) || !all(vapply(Yl, function(y) length(dim(y)) == 2L, logical(1L)))) return(NULL)
	if (!ok(Xdl, 3L)) Xdl <- NULL
	if (!ok(Xrl, 2L)) Xrl <- NULL
	if (!ok(Xcl, 2L)) Xcl <- NULL
	if (is.null(Xdl) && is.null(Xrl) && is.null(Xcl)) return(NULL)
	obs <- lapply(seq_along(Yl), function(t) .lame_covariate_observed_cells(Yl[[t]], Xdl[[t]], Xrl[[t]], Xcl[[t]], bip, symmetric))
	sym <- isTRUE(symmetric) && !bip
	# the values a column takes on the observed cells (dyadic) or on the actors with one (node)
	values <- function(xl, k, j, side) {
		unlist(lapply(seq_along(xl), function(t) {
			o <- obs[[t]]
			if (k == 3L) return(xl[[t]][, , j][o])
			seen <- if (sym) rowSums(o) > 0 | colSums(o) > 0 else if (side == "row") rowSums(o) > 0 else colSums(o) > 0
			xl[[t]][seen, j]
		}), use.names = FALSE)
	}
	constant_at <- function(xl, k, side) {
		if (is.null(xl)) return(integer(0))
		which(vapply(seq_len(dim(xl[[1L]])[k]), function(j) {
			v <- as.numeric(values(xl, k, j, side))
			v <- v[!is.na(v)]
			length(v) > 0L && v[1L] != 0 && all(abs(v - v[1L]) <= 1e-10 * abs(v[1L]))
		}, logical(1L)))
	}
	hit <- list(Xdyad = constant_at(Xdl, 3L, "dyad"), Xrow = constant_at(Xrl, 2L, "row"), Xcol = constant_at(Xcl, 2L, "col"))
	hit <- hit[lengths(hit) > 0L]
	if (!length(hit)) return(NULL)
	xls <- list(Xdyad = Xdl, Xrow = Xrl, Xcol = Xcl)
	given <- list(Xdyad = Xdyad, Xrow = Xrow, Xcol = Xcol)
	labels <- character(0)
	constant <- list(names = character(0))
	role <- c(Xdyad = "dyad", Xrow = "row", Xcol = "col")
	# a covariate named for the intercept and equal to one is the intercept by its own declaration (a
	# model matrix's first column, the first slice of the shipped YX_bin$X and YX_nrm$X): its effect is
	# reported under the name it was given, and the message below is for the others
	declared <- TRUE
	for (a in names(hit)) {
		k <- if (a == "Xdyad") 3L else 2L
		x1 <- xls[[a]][[1L]]
		nm <- dimnames(x1)[[k]] %||% paste0(a, seq_len(dim(x1)[k]))
		j <- hit[[a]]
		ones <- vapply(j, function(jj) {
			v <- as.numeric(values(xls[[a]], k, jj, role[[a]]))
			v <- v[!is.na(v)]
			all(abs(v - 1) <= 1e-10)
		}, logical(1L))
		declared <- declared && all(ones & tolower(nm[j]) %in% c("intercept", "(intercept)"))
		constant$names <- c(constant$names, paste0(nm[j], "_", role[[a]]))
		constant[[paste0(role[[a]], "_index")]] <- j
		constant[[paste0("n_", role[[a]])]] <- dim(x1)[k]
		labels <- c(labels, sprintf("%s (%s)", nm[j], a))
		keep <- setdiff(seq_len(dim(x1)[k]), j)
		cut <- function(x) {
			if (!length(keep)) return(NULL)
			if (k == 2L) return(x[, keep, drop = FALSE])
			if (length(dim(x)) == 4L) return(x[, , keep, , drop = FALSE])
			x[, , keep, drop = FALSE]
		}
		x <- given[[a]]
		given[a] <- list(if (!longitudinal || !is.list(x) || is.data.frame(x)) {
			if (k == 2L) cut(node(x)) else if (length(dim(x)) == 2L) NULL else cut(x)
		} else {
			cx <- lapply(x, function(z) cut(node(z)))
			if (all(vapply(cx, is.null, logical(1L)))) NULL else cx
		})
	}
	e <- new.env(parent = baseenv())
	e$labels <- labels
	if (!declared) cli::cli_inform(c(
		"i" = "{cli::qty(length(labels))}Covariate{?s} {.val {labels}} {?is/are} constant over the observed cells, so the model's intercept carries {?it/them}: {?it is/they are} dropped and the effect is reported as {.code intercept}.",
		"i" = "With {.code intercept = FALSE} a constant covariate is the intercept under its own name."
	), class = "lame_constant_covariate", .envir = e)
	list(Xdyad = given$Xdyad, Xrow = given$Xrow, Xcol = given$Xcol, constant = constant)
}

# the fast route's drop: the reduced data, with the actors left out (NULL when none)
.lame_fast_drop <- function(Y, Xdyad, Xrow, Xcol, mode, symmetric, longitudinal, R) {
	# the fast routes always fit an intercept
	bip <- identical(mode, "bipartite")
	# a covariate missing everywhere is refused first, as in ame() and lame()
	as_cov <- function(X, dyadic) {
		if (is.null(X)) return(NULL)
		if (!is.list(X) || is.data.frame(X)) X <- list(X)
		lapply(X, function(x) {
			if (dyadic) return(if (length(dim(x)) == 2L) array(x, c(dim(x), 1L)) else x)
			if (is.null(dim(x))) matrix(x, ncol = 1L) else x
		})
	}
	.ae_check_all_na_cov(as_cov(Xdyad, TRUE), as_cov(Xrow, FALSE), as_cov(Xcol, FALSE), longitudinal)
	dropped <- .lame_drop_empty_actors(Y, Xdyad, Xrow, Xcol, bip, symmetric, longitudinal, intercept = TRUE)
	if (!is.null(dropped$dropped)) {
		y1 <- if (is.list(dropped$Y)) dropped$Y[[1L]] else dropped$Y
		n_min <- min(dim(y1)[1:2])
		if (is.numeric(R) && length(R) == 1L && !is.na(R) && R >= n_min) {
			.lame_abort(
				"{.arg R} = {R} must be smaller than the network dimension ({n_min}) once the actors without an observed cell are left out."
			)
		}
	}
	dropped
}

# a fit with the actors it left out and the constant covariates it dropped recorded
.lame_with_dropped <- function(fit, dropped, constant = NULL) {
	if (!is.null(dropped)) fit$dropped_actors <- dropped
	if (length(constant)) fit$dropped_covariates <- constant
	fit
}

# the message naming the dropped actors: up to ten names, then a count
.lame_inform_dropped <- function(dropped, longitudinal) {
	label <- if (is.list(dropped)) {
		c(
			if (length(dropped$row)) paste0(dropped$row, " (row)"),
			if (length(dropped$col)) paste0(dropped$col, " (column)")
		)
	} else dropped
	k <- length(label)
	shown <- .lame_names_shown(label)
	where <- if (longitudinal) " in any period" else ""
	cli::cli_inform(c(
		"i" = "{k} actor{?s} with no observed cell{where} left out of the fit: {shown}.",
		"i" = "The list is in {.code fit$dropped_actors}."
	))
	invisible(NULL)
}

# up to ten names, then a count of the others ("a, b, ... and 3 more")
.lame_names_shown <- function(x) {
	k <- length(x)
	paste0(paste(utils::head(x, 10L), collapse = ", "), if (k > 10L) paste0(" and ", k - 10L, " more") else "")
}

# the line naming the actors observed on one side only: up to ten names, then a count
.lame_inform_one_sided <- function(actors, side, longitudinal) {
	# a network without actor names has none to list
	actors <- actors[!is.na(actors)]
	k <- length(actors)
	if (!k) return(invisible(NULL))
	shown <- .lame_names_shown(actors)
	where <- if (longitudinal) " in every period" else ""
	cli::cli_inform(c("i" = "{k} actor{?s} observed only as {side}{where}: {shown}."))
	invisible(NULL)
}

# one line for print() and summary() of a fit that left actors out
.lame_dropped_line <- function(dropped) {
	if (is.null(dropped)) return(NULL)
	if (is.list(dropped)) {
		n_row <- length(dropped$row)
		n_col <- length(dropped$col)
		if (n_row + n_col == 0L) return(NULL)
		return(sprintf(
			"Left out (no observed cell): %d row actor%s and %d column actor%s; see fit$dropped_actors.",
			n_row,
			if (n_row == 1L) "" else "s",
			n_col,
			if (n_col == 1L) "" else "s"
		))
	}
	if (!length(dropped)) return(NULL)
	shown <- paste(utils::head(dropped, 10L), collapse = ", ")
	more <- if (length(dropped) > 10L) sprintf(" and %d more", length(dropped) - 10L) else ""
	sprintf("Left out (no observed cell): %s%s.", shown, more)
}

# newdata named with the actors of the data loses the actors the fit left out
.lame_newdata_kept <- function(newdata, dropped) {
	if (is.null(dropped) || is.null(newdata)) return(newdata)
	drop_r <- if (is.list(dropped)) dropped$row else dropped
	drop_c <- if (is.list(dropped)) dropped$col else dropped
	cut <- function(x) {
		dn <- dimnames(x)
		if (is.null(dn) || length(dim(x)) < 2L) return(x)
		ir <- if (is.null(dn[[1L]])) rep(TRUE, dim(x)[1L]) else !(dn[[1L]] %in% drop_r)
		ic <- if (is.null(dn[[2L]])) rep(TRUE, dim(x)[2L]) else !(dn[[2L]] %in% drop_c)
		if (all(ir) && all(ic)) return(x)
		switch(
			length(dim(x)) - 1L,
			x[ir, ic, drop = FALSE],
			x[ir, ic, , drop = FALSE],
			x[ir, ic, , , drop = FALSE]
		)
	}
	if (is.list(newdata)) lapply(newdata, cut) else cut(newdata)
}
