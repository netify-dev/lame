# two-mode fast fits in one canonical orientation.
#
# a two-mode fit of the fast routes holds one mode's factor at unit scale and estimates the scale of the
# other's (R/ame_als.R, "Details"), so the estimator is not symmetric in the two modes. the fit is made a
# property of the data, not of the orientation the user gave: the mode with fewer actors is the one held
# at unit scale (the columns of the canonical orientation, the receiver side the core holds when the columns
# are not the larger mode, .ae_fixed_side, and the side its reported factors keep at unit scale); with equal
# numbers, the mode ahead on the sorted means of its observed cells by actor (compared from the smallest),
# then on the sorted second moments; a data set tied on all of them is fitted as given. a network given in the other orientation is transposed
# (with its dyadic covariates, and the row and column covariates exchanged), fitted, bootstrapped when
# asked, and the fit is transposed back (.ae_orient_flip). the fit records this in fit$orientation, and
# the computations that start again from the fitted state (refits, bootstraps, simulations, predictive
# distributions) run on the fit transposed back to the canonical orientation (.ae_orient_canonical), so
# a fit of t(Y) is the transpose of the fit of Y to the last digit

# state of the orientation rule: `hold` while a computation already in its canonical orientation runs
# (refits and bootstraps keep the orientation of the fit they start from), `shown` while a transposed
# fit runs (its progress lines give the dimensions as the user gave them)
.ae_orient <- new.env(parent = emptyenv())

# run `expr` with the orientation rule held: a fit started inside keeps the orientation it is given
.ae_orient_held <- function(expr) {
	old <- .ae_orient$hold
	.ae_orient$hold <- TRUE
	on.exit(.ae_orient$hold <- old, add = TRUE)
	expr
}

# mark a transposed fit as running: its progress lines and its refusals name dimensions, sides and
# covariates as the user gave them (`names`: the user's name of each canonical covariate name); returns
# the state to put back with .ae_orient_unshow()
.ae_orient_show <- function(info) {
	old <- list(shown = .ae_orient$shown, names = .ae_orient$names)
	.ae_orient$shown <- TRUE
	.ae_orient$names <- stats::setNames(info$user, info$canon)
	old
}

.ae_orient_unshow <- function(old) {
	.ae_orient$shown <- old$shown
	.ae_orient$names <- old$names
	invisible(NULL)
}

# covariate names as the user gave them while a transposed fit runs
.ae_orient_user_names <- function(nm) {
	m <- .ae_orient$names
	if (!isTRUE(.ae_orient$shown) || is.null(m) || is.null(nm)) return(nm)
	k <- nm %in% names(m)
	nm[k] <- unname(m[nm[k]])
	nm
}

# the dimensions a progress line shows: as the user gave them while a transposed fit runs
.ae_orient_dims <- function(nr, nc) if (isTRUE(.ae_orient$shown)) c(nc, nr) else c(nr, nc)

# the slices of a network as a list of matrices (a matrix, a 3-d array or a list of matrices)
.ae_orient_slices <- function(Y) {
	if (is.null(Y)) return(list())
	if (is.list(Y) && !is.data.frame(Y)) return(Filter(Negate(is.null), lapply(Y, as.matrix)))
	d <- dim(Y)
	if (length(d) == 3L) return(lapply(seq_len(d[3L]), function(t) Y[, , t]))
	if (length(d) == 2L) return(list(as.matrix(Y)))
	list()
}

# observed-cell sums, sums of squares and counts per actor of one margin, pooled over the slices. the
# cells of a row are added in the order a column of the transposed network gives them, so the sums of
# Y's rows are those of t(Y)'s columns to the last digit
.ae_orient_moments <- function(sl, margin) {
	keys <- character(0); s1 <- numeric(0); s2 <- numeric(0); n <- numeric(0)
	for (k in seq_along(sl)) {
		y <- sl[[k]]
		storage.mode(y) <- "double"
		m <- dim(y)[margin]
		nm <- dimnames(y)[[margin]]
		if (is.null(nm)) nm <- as.character(seq_len(m))
		for (i in seq_len(m)) {
			v <- if (margin == 1L) y[i, ] else y[, i]
			v <- v[!is.na(v)]
			j <- match(nm[i], keys)
			if (is.na(j)) {
				keys <- c(keys, nm[i]); s1 <- c(s1, 0); s2 <- c(s2, 0); n <- c(n, 0)
				j <- length(keys)
			}
			s1[j] <- s1[j] + sum(v)
			s2[j] <- s2[j] + sum(v * v)
			n[j] <- n[j] + length(v)
		}
	}
	list(n_actor = length(keys), s1 = s1, s2 = s2, n = n)
}

# -1, 0 or 1: the lexicographic order of two sorted vectors, then their lengths
.ae_orient_compare <- function(x, y) {
	x <- sort(x); y <- sort(y)
	k <- min(length(x), length(y))
	d <- which(x[seq_len(k)] != y[seq_len(k)])
	if (length(d)) return(if (x[d[1L]] > y[d[1L]]) 1L else -1L)
	as.integer(sign(length(x) - length(y)))
}

# TRUE when the canonical orientation of a two-mode network is its transpose: fewer row actors than
# column actors, or as many and the rows ahead on the sorted means, then on the sorted second moments,
# of their observed cells. FALSE for a one-mode network and while the rule is held
.ae_orient_decide <- function(Y, mode) {
	if (!identical(mode, "bipartite") || isTRUE(.ae_orient$hold)) return(FALSE)
	sl <- .ae_orient_slices(Y)
	if (!length(sl)) return(FALSE)
	r <- .ae_orient_moments(sl, 1L)
	cc <- .ae_orient_moments(sl, 2L)
	if (r$n_actor != cc$n_actor) return(r$n_actor < cc$n_actor)
	ok_r <- r$n > 0; ok_c <- cc$n > 0
	o <- .ae_orient_compare(r$s1[ok_r] / r$n[ok_r], cc$s1[ok_c] / cc$n[ok_c])
	if (o == 0L) o <- .ae_orient_compare(r$s2[ok_r] / r$n[ok_r], cc$s2[ok_c] / cc$n[ok_c])
	o > 0L
}

# the first two dimensions of a matrix or array exchanged; a list is taken element by element
.ae_orient_t <- function(x) {
	if (is.null(x)) return(NULL)
	if (is.list(x) && !is.data.frame(x)) {
		out <- lapply(x, .ae_orient_t)
		attributes(out) <- attributes(x)
		return(out)
	}
	d <- dim(x)
	if (length(d) < 2L) return(x)
	if (length(d) == 2L) return(t(x))
	aperm(x, c(2L, 1L, seq.int(3L, length(d))))
}

# node covariates with their column names set, unnamed columns taking the names the fit gives them in
# the user's orientation (`role` "row" or "col"); a vector becomes a one-column matrix
.ae_orient_name_nodes <- function(x, role) {
	if (is.null(x)) return(NULL)
	if (is.list(x) && !is.data.frame(x)) {
		out <- lapply(x, .ae_orient_name_nodes, role = role)
		attributes(out) <- attributes(x)
		return(out)
	}
	if (is.null(dim(x))) x <- matrix(x, ncol = 1L, dimnames = list(names(x), NULL))
	if (is.null(colnames(x))) colnames(x) <- .lame_default_cov_names(ncol(x), role)
	x
}

# column names of the first slice of node covariates
.ae_orient_node_names <- function(x) {
	if (is.null(x)) return(character(0))
	if (is.list(x) && !is.data.frame(x)) x <- x[[which(!vapply(x, is.null, logical(1)))[1L]]]
	if (is.null(x)) character(0) else colnames(x)
}

# the data of a two-mode fit in its canonical orientation: the network and the dyadic covariates
# transposed, the row and column covariates exchanged, and the pairs of coefficient names of the node
# covariates (`canon`, as the transposed fit names them; `user`, as a fit in the user's orientation
# does), from which .ae_orient_flip renames the coefficients
.ae_orient_data <- function(Y, Xdyad, Xrow, Xcol) {
	Xrow <- .ae_orient_name_nodes(Xrow, "row")
	Xcol <- .ae_orient_name_nodes(Xcol, "col")
	br <- .ae_orient_node_names(Xrow)
	bc <- .ae_orient_node_names(Xcol)
	list(
		Y = .ae_orient_t(Y),
		Xdyad = .ae_orient_t(Xdyad),
		Xrow = Xcol,
		Xcol = Xrow,
		info = list(
			transposed = TRUE,
			# canonical row block (the user's column covariates), then canonical column block
			canon = c(.lame_apply_suffix(bc, "row"), .lame_apply_suffix(br, "col")),
			user = c(.lame_apply_suffix(bc, "col"), .lame_apply_suffix(br, "row")),
			canon_row = .lame_apply_suffix(bc, "row"),
			canon_col = .lame_apply_suffix(br, "col")
		)
	)
}

# a fit transposed between the canonical orientation and the user's: an involution, so a fit taken to
# the canonical orientation and back is the fit to the last digit. `info` (from .ae_orient_data) is
# given to take a canonical fit to the user's orientation; a fit carrying fit$orientation is taken back
.ae_orient_flip <- function(fit, info = NULL) {
	to_user <- is.null(fit$orientation)
	or <- if (to_user) info else fit$orientation
	if (is.null(or)) return(fit)
	from <- if (to_user) or$canon else or$user
	to <- if (to_user) or$user else or$canon
	# the coefficient names of the fit before and after, in the order the fit after reports them: the
	# intercept and dyadic coefficients, then the row block, then the column block
	cf_from <- names(fit$coefficients)
	node_from <- intersect(cf_from, from)
	lead <- setdiff(cf_from, from)
	pres <- if (to_user) node_from else or$canon[match(node_from, or$user)]
	crow <- intersect(or$canon_row, pres)
	ccol <- intersect(or$canon_col, pres)
	node_to <- if (to_user) or$user[match(c(ccol, crow), or$canon)] else c(crow, ccol)
	ctx <- list(
		from = from,
		to = to,
		cf_set = c(lead, node_from),
		cf_order = c(lead, node_to),
		actors = unique(c(fit$row_names, fit$col_names))
	)
	out <- .ae_orient_walk(unclass(fit), ctx, path = "")
	attributes(out) <- attributes(fit)
	names(out) <- .ae_orient_walk_names(fit)
	out$orientation <- if (to_user) or else NULL
	out
}

# names of the top level of a fit after the walk (the walk keeps a pair's names in place)
.ae_orient_walk_names <- function(x) {
	nm <- names(x)
	sw <- .ae_orient_swap_name(nm)
	ifelse(sw %in% nm, nm, sw)
}

# fields the walk leaves as they are: the call and the printed data (the user's), and the states a
# refit restarts from, which only a computation in the canonical orientation reads
.ae_orient_opaque <- c("$call", "$data_print", "$orientation", "$eb$restart", "$als_refit", "$eb$predictive",
	"$bootstrap$call")

# fields holding cells of the network (row actor by column actor), transposed
.ae_orient_cells <- c("Y", "X", "EZ", "fitted", "YPM", "residuals", "working_residuals", "UVPM", "UVPM_sd", "ULUPM", "Omat", "Oarr",
	"obs_weights")

# whole-name pairs of fields that exchange with the modes, beside the token pairs of .ae_orient_swap_name
.ae_orient_pairs <- c(APM = "BPM", BPM = "APM", Sig = "Om", Om = "Sig", Sig_mf = "Om_mf", Om_mf = "Sig_mf",
	su = "sv", sv = "su", rows = "cols", cols = "rows")

# a name with its mode tokens exchanged (a and b, U and V, u and v, row and col between underscores)
.ae_orient_swap_name <- function(nm) {
	if (is.null(nm)) return(nm)
	tok <- c(a = "b", b = "a", U = "V", V = "U", u = "v", v = "u", row = "col", col = "row")
	vapply(nm, function(n) {
		if (is.na(n) || !nzchar(n)) return(n)
		if (n %in% names(.ae_orient_pairs)) return(.ae_orient_pairs[[n]])
		p <- strsplit(n, "_", fixed = TRUE)[[1L]]
		if (!length(p)) return(n)
		hit <- p %in% names(tok)
		if (!any(hit)) return(n)
		p[hit] <- tok[p[hit]]
		paste(p, collapse = "_")
	}, character(1), USE.NAMES = FALSE)
}

# labels of a margin of an atomic object with the modes exchanged: the coefficient names, the labels of
# a pair (va and vb, a and b, sender and receiver, U and V, row and col) and the dimension names of the
# factors (row_dim and col_dim). returns the new labels and the order to take the margin in
.ae_orient_labels <- function(lab, ctx, key = "") {
	if (is.null(lab) || !length(lab) || anyNA(lab)) return(NULL)
	# a margin of actors keeps its labels
	if (all(lab %in% ctx$actors)) return(NULL)
	if (all(lab %in% ctx$cf_set) && any(lab %in% ctx$from)) {
		new <- lab
		k <- lab %in% ctx$from
		new[k] <- ctx$to[match(lab[k], ctx$from)]
		ord <- match(intersect(ctx$cf_order, new), new)
		if (length(ord) != length(new)) ord <- seq_along(new)
		return(list(labels = new[ord], order = ord))
	}
	# blocks of coefficients (dynamic_beta groups): the row and column blocks exchange names
	if (all(lab %in% c("intercept", "dyad", "row", "col")) && any(lab %in% c("row", "col"))) {
		new <- lab
		new[lab == "row"] <- "col"
		new[lab == "col"] <- "row"
		return(list(labels = new, order = seq_along(lab)))
	}
	pairs <- list(c("va", "vb"), c("sender", "receiver"), c("row", "col"))
	if (key %in% c("centre", "centre_path")) pairs <- c(pairs, list(c("a", "b")))
	if (identical(key, "largest")) pairs <- c(pairs, list(c("U", "V")))
	for (pr in pairs) {
		if (all(pr %in% lab)) {
			# the values of the pair exchange, the labels keep their places
			ord <- seq_along(lab)
			i <- match(pr[1L], lab); j <- match(pr[2L], lab)
			ord[i] <- j; ord[j] <- i
			return(list(labels = lab, order = ord))
		}
	}
	if (any(grepl("^(row|col)_dim[0-9]+$", lab))) {
		new <- ifelse(grepl("^row_dim", lab), sub("^row_dim", "col_dim", lab), sub("^col_dim", "row_dim", lab))
		return(list(labels = new, order = seq_along(lab)))
	}
	NULL
}

# an atomic object with its labelled margins put in the other orientation
.ae_orient_atomic <- function(x, ctx, key = "") {
	d <- dim(x)
	if (is.null(d)) {
		if (is.character(x) && is.null(names(x)) && all(x %in% ctx$cf_set) && any(x %in% ctx$from)) {
			# a vector of coefficient names (bootstrap param_names)
			r <- .ae_orient_labels(x, ctx)
			return(r$labels)
		}
		r <- .ae_orient_labels(names(x), ctx, key)
		if (is.null(r)) return(x)
		out <- x[r$order]
		names(out) <- r$labels
		return(out)
	}
	dn <- dimnames(x)
	if (is.null(dn)) return(x)
	idx <- lapply(d, seq_len)
	for (k in seq_along(d)) {
		r <- .ae_orient_labels(dn[[k]], ctx, key)
		if (!is.null(r)) { idx[[k]] <- r$order; dn[[k]] <- r$labels }
	}
	out <- do.call(`[`, c(list(x), idx, list(drop = FALSE)))
	dimnames(out) <- dn
	out
}

# a data frame whose `parameter` column names coefficients, variance components or effects
.ae_orient_frame <- function(x, ctx) {
	# label columns: a coefficient, a variance component or an effect (parameter, component)
	sw <- c(va = "vb", vb = "va", a = "b", b = "a", U = "V", V = "U")
	for (col in intersect(c("parameter", "component"), names(x))) {
		p <- as.character(x[[col]])
		k <- p %in% ctx$from
		p[k] <- ctx$to[match(p[k], ctx$from)]
		j <- !k & p %in% names(sw)
		p[j] <- sw[p[j]]
		x[[col]] <- p
	}
	x
}

.ae_orient_walk <- function(x, ctx, path, key = "") {
	if (path %in% .ae_orient_opaque) return(x)
	if (is.data.frame(x)) return(.ae_orient_frame(x, ctx))
	if (is.list(x)) {
		nm <- names(x)
		if (is.null(nm)) {
			out <- lapply(seq_along(x), function(i) .ae_orient_walk(x[[i]], ctx, paste0(path, "[[", i, "]]")))
			attributes(out) <- attributes(x)
			return(out)
		}
		sw <- .ae_orient_swap_name(nm)
		out <- x
		new_nm <- nm
		for (i in seq_along(x)) {
			# a field whose partner is present takes the partner's value; one without takes the partner's name
			src <- if (sw[i] %in% nm && !identical(sw[i], nm[i])) match(sw[i], nm) else i
			if (!(sw[i] %in% nm)) new_nm[i] <- sw[i]
			val <- x[[src]]
			key <- new_nm[i]
			if (key %in% .ae_orient_cells && !is.null(val)) val <- .ae_orient_t(val)
			# the cell weights of the second-order evidence term (.ae_pln_second_order)
			if (key %in% c("w", "t") && is.matrix(val) && grepl("\\$second_order$", path)) val <- t(val)
			if (identical(key, "G") && is.matrix(val)) val <- t(val)
			if (key %in% c("sab", "Sab0") && is.matrix(val) && all(dim(val) == 2L) && is.null(dimnames(val))) val <- val[2:1, 2:1]
			if (identical(key, "beta_dynamic_groups") && is.character(val)) {
				g <- val
				val[g == "row"] <- "col"
				val[g == "col"] <- "row"
			}
			out[i] <- list(.ae_orient_walk(val, ctx, paste0(path, "$", nm[src]), key))
		}
		attributes(out) <- attributes(x)
		names(out) <- new_nm
		return(out)
	}
	if (is.atomic(x)) return(.ae_orient_atomic(x, ctx, key))
	x
}

# a boot_ame object, or the result of a computation on a fit, in the orientation of a fit: what the
# canonical computation returned for `canon` (a fit in its canonical orientation) taken to the
# orientation of `user` (the fit as the user holds it)
.ae_orient_back <- function(res, user) {
	or <- user$orientation
	if (is.null(or)) return(res)
	if (inherits(res, "ame_als")) return(.ae_orient_flip(res, or))
	if (inherits(res, "boot_ame")) {
		holder <- list(coefficients = res$point_est, row_names = res$dims$col_names, col_names = res$dims$row_names, bootstrap = res)
		holder <- .ae_orient_flip(holder, or)
		return(holder$bootstrap)
	}
	res
}

# a fit as the canonical computations take it: in its canonical orientation
.ae_orient_canonical <- function(object) {
	if (is.null(object$orientation)) return(object)
	.ae_orient_flip(object)
}

# `dynamic_beta` of a two-mode call put in the canonical orientation: the blocks "row" and "col" and the
# names of the node coefficients exchanged, and a mask or indices over the intercept, dyadic, row and
# column coefficients taken in the order of the transposed design
.ae_orient_dynamic_beta <- function(db, Xdyad, info) {
	if (is.null(db) || (is.logical(db) && length(db) == 1L)) return(db)
	if (is.character(db)) {
		out <- db
		out[db == "row"] <- "col"
		out[db == "col"] <- "row"
		k <- db %in% info$user
		out[k] <- info$canon[match(db[k], info$user)]
		return(out)
	}
	if (!is.numeric(db) && !is.logical(db)) return(db)
	x <- if (is.list(Xdyad) && !is.data.frame(Xdyad)) Xdyad[[1L]] else Xdyad
	pd <- if (is.null(x)) 0L else if (length(dim(x)) >= 3L) dim(x)[3L] else 1L
	# the user's row covariates are the canonical column block, and the other way round
	pr <- length(info$canon_col)
	pc <- length(info$canon_row)
	p_full <- 1L + pd + pr + pc
	mask <- if (is.logical(db)) db else {
		m <- logical(p_full)
		i <- as.integer(db)
		m[i[i >= 1L & i <= p_full]] <- TRUE
		if (any(i < 1L | i > p_full)) return(db)
		m
	}
	if (length(mask) != p_full) return(db)
	perm <- c(seq_len(1L + pd), 1L + pd + pr + seq_len(pc), 1L + pd + seq_len(pr))
	out <- mask[perm]
	if (is.logical(db)) out else which(out)
}
