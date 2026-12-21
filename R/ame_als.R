# fast empirical-Bayes estimation for the AME model by iterative block coordinate descent
# (BCD), adapted from the social influence regression estimator of Minhas and
# Hoff (2025, political analysis) as implemented in sir::sir_alsfit()

# internal helpers

.ae_default <- function(x, y) if (is.null(x) || length(x) == 0L) y else x

# pairwise symmetrization that keeps a dyad observed in only one direction;
# only dyads missing in both directions stay NA
.ae_symmetrize <- function(M) {
	Mt <- t(M)
	out <- M
	both <- is.finite(M) & is.finite(Mt)
	onlyt <- !is.finite(M) & is.finite(Mt)
	out[both] <- (M[both] + Mt[both]) / 2
	out[onlyt] <- Mt[onlyt]
	out
}

# minimum-norm solution of a symmetric positive semidefinite system A x = b by
# eigendecomposition, dropping negligible eigenvalues; MASS::ginv() is the
# fallback when eigen() fails
.ae_safe_solve <- function(A, bvec) {
	if (!length(bvec)) return(numeric(0))
	A <- (A + t(A)) / 2
	eg <- tryCatch(eigen(A, symmetric = TRUE), error = .lame_halt_through(function(e) NULL))
	if (is.null(eg)) {
		out <- tryCatch(
			as.numeric(MASS::ginv(A) %*% bvec),
			error = .lame_halt_through(function(e) .lame_abort(
				c('A linear system of the ALS fit could not be solved.', 'x' = '{conditionMessage(e)}'),
				class = 'lame_als_numerical',
				call = NULL
			))
		)
		return(as.numeric(out))
	}
	lam <- eg$values
	thr <- max(lam, 0) * sqrt(.Machine$double.eps)
	keep <- is.finite(lam) & lam > thr
	if (!any(keep)) return(rep(0, length(bvec)))
	Qk <- eg$vectors[, keep, drop = FALSE]
	as.numeric(Qk %*% (crossprod(Qk, bvec) / lam[keep]))
}

# .ae_safe_solve with the eigendecomposition done once; returns a function of
# the right-hand side, for a matrix that is fixed across BCD sweeps
.ae_safe_solver <- function(A) {
	A <- (A + t(A)) / 2
	eg <- tryCatch(eigen(A, symmetric = TRUE), error = .lame_halt_through(function(e) NULL))
	if (is.null(eg)) return(function(bvec) .ae_safe_solve(A, bvec))
	lam <- eg$values
	thr <- max(lam, 0) * sqrt(.Machine$double.eps)
	keep <- is.finite(lam) & lam > thr
	if (!any(keep)) return(function(bvec) rep(0, length(bvec)))
	Qk <- eg$vectors[, keep, drop = FALSE]
	lk <- lam[keep]
	function(bvec) as.numeric(Qk %*% (crossprod(Qk, bvec) / lk))
}

# families the BCD estimator supports
.ae_supported_families <- c("normal", "binary", "poisson")

# fewest resampling blocks for a block bootstrap; with fewer the ends of its interval would be the
# extreme replicates, so a block bootstrap of fewer is refused before anything is fitted, naming the cure
.ae_min_boot_blocks <- 10L

# a block bootstrap of `Tt` periods in blocks of `blk`: refused when it gives fewer than
# .ae_min_boot_blocks blocks. `type_arg` and `len_arg` name the arguments of the function called
.ae_check_boot_blocks <- function(Tt, blk, type_arg = "bootstrap_type", len_arg = "bootstrap_block_length", call = parent.frame()) {
	min_blocks <- .ae_min_boot_blocks
	n_blocks <- as.integer(ceiling(Tt / blk))
	if (n_blocks >= min_blocks) return(invisible(n_blocks))
	fit_len <- floor(Tt / min_blocks)
	.lame_abort(
		c(
			"A block bootstrap needs at least {.val {min_blocks}} resampling blocks; {Tt} period{?s} in blocks of {blk} give{?s/} {n_blocks}.",
			"x" = "With fewer blocks the ends of its interval would be the extreme replicates.",
			"i" = if (fit_len >= 1) {
				"Use {.code {type_arg} = \"parametric\"} (the default), or {.code {len_arg} = {fit_len}}."
			} else "Use {.code {type_arg} = \"parametric\"} (the default)."
		),
		class = c("lame_als_bootstrap_block_short", "lame_bad_argument"),
		call = call
	)
}

# fn(j) for j in seq_len(n) on `workers` prescheduled forked workers, each piece with the warnings,
# messages, notes (.ae_notes) and error it raised, for .ae_fork_take() in the order of j
.ae_fork_map <- function(n, fn, workers) {
	# after a piece that ends in an interrupt or a time limit (.lame_halts), the worker runs no further
	# piece: each gives that condition, which .ae_fork_take() raises
	halt <- NULL
	one <- function(j) {
		if (!is.null(halt)) return(list(value = halt, conds = list(), failures = list(), fallbacks = numeric(0)))
		.ae_notes$failures <- list()
		.ae_notes$fallbacks <- numeric(0)
		out <- .lame_collect_conditions(
			fn(j),
			function(e) structure(list(.lame_condition_text(e)), class = "ae_fork_error")
		)
		if (inherits(out$value, "ae_fork_error") && .lame_halts(out$value[[1L]])) halt <<- out$value
		list(value = out$value, conds = out$conds, failures = .ae_notes$failures, fallbacks = .ae_notes$fallbacks)
	}
	# a worker forks no workers of its own
	was <- .ame_core_env$chains_running
	.ame_core_env$chains_running <- as.integer(workers)
	on.exit(.ame_core_env$chains_running <- was, add = TRUE)
	parallel::mclapply(seq_len(n), one, mc.cores = workers, mc.preschedule = TRUE, mc.set.seed = FALSE)
}

# piece j of .ae_fork_map(), its notes, warnings, messages and error raised here as if run here;
# a piece whose worker did not return is run here
.ae_fork_take <- function(rec, fn, j) {
	if (!is.list(rec) || !identical(names(rec), c("value", "conds", "failures", "fallbacks"))) return(fn(j))
	if (isTRUE(.ae_notes$open)) {
		for (site in names(rec$failures)) {
			if (is.null(.ae_notes$failures[[site]])) .ae_notes$failures[[site]] <- rec$failures[[site]]
		}
		for (site in names(rec$fallbacks)) {
			counts <- .ae_notes$fallbacks
			counts[site] <- (if (site %in% names(counts)) counts[[site]] else 0) + rec$fallbacks[[site]]
			.ae_notes$fallbacks <- counts
		}
	}
	for (cnd in rec$conds) {
		if (inherits(cnd, "warning")) warning(cnd) else .lame_message_resignal(cnd)
	}
	if (inherits(rec$value, "ae_fork_error")) stop(rec$value[[1L]])
	rec$value
}

# identify node-covariate effects by orthogonality: regress the additive effect
# e on [1, W] over the active actors (those with observed dyads) and return the
# slopes and the residual heterogeneity, orthogonal to 1 and W
.ae_decompose <- function(e, W, active = NULL) {
	if (is.null(W) || ncol(W) == 0L) {
		return(list(intercept = 0, beta = numeric(0), resid = e))
	}
	if (is.null(active)) active <- rep(1, length(e))
	D <- cbind(1, W)
	Dw <- D * active
	g <- .ae_safe_solve(crossprod(Dw, D), crossprod(Dw, e))
	bcoef <- g[-1]
	names(bcoef) <- colnames(W)
	list(intercept = g[1], beta = bcoef, resid = as.numeric(e - D %*% g))
}

# connected components of the observed-dyad graph (union-find), as labels for
# row and column nodes; a bipartite graph has n_row + n_col nodes
.ae_components <- function(obs_count, bip) {
	nr <- nrow(obs_count); ncc <- ncol(obs_count)
	if (bip) {
		n <- nr + ncc
		ij <- which(obs_count > 0, arr.ind = TRUE)
		edges <- if (nrow(ij) == 0L) matrix(0L, 0, 2) else
			cbind(ij[, 1], nr + ij[, 2])
	} else {
		n <- nr
		adj <- (obs_count > 0) | t(obs_count > 0)
		adj[lower.tri(adj, diag = TRUE)] <- FALSE
		ij <- which(adj, arr.ind = TRUE)
		edges <- if (nrow(ij) == 0L) matrix(0L, 0, 2) else ij
	}
	parent <- seq_len(n)
	find <- function(x) {
		root <- x
		while (parent[root] != root) root <- parent[root]
		while (parent[x] != root) { nx <- parent[x]; parent[x] <<- root; x <- nx }
		root
	}
	for (e in seq_len(nrow(edges))) {
		ri <- find(edges[e, 1]); rj <- find(edges[e, 2])
		if (ri != rj) parent[ri] <- rj
	}
	root <- vapply(seq_len(n), find, integer(1))
	lab <- match(root, unique(root))
	if (bip) {
		list(
			row = lab[seq_len(nr)],
			col = lab[nr + seq_len(ncc)],
			n = length(unique(lab))
		)
	} else {
		list(row = lab, col = lab, n = length(unique(lab)))
	}
}

# number of connected components
.ae_n_components <- function(obs_count, bip) .ae_components(obs_count, bip)$n

# per-component additive gauge for directed networks: on a disconnected graph
# each component's free shift a += d, b -= d is set to its precision-weighted
# minimum-norm value, so a, b, va, vb and node coefficients are reproducible
.ae_component_gauge <- function(a, b, comp, w_row, w_col) {
	if (comp$n <= 1L) return(list(a = a, b = b))
	for (k in seq_len(comp$n)) {
		ri <- which(comp$row == k); ci <- which(comp$col == k)
		den <- sum(w_row[ri]) + sum(w_col[ci])
		if (den <= 0) next
		d <- (sum(w_col[ci] * b[ci]) - sum(w_row[ri] * a[ri])) / den
		a[ri] <- a[ri] + d
		b[ci] <- b[ci] - d
	}
	list(a = a, b = b)
}

# Gaussian working response on the latent scale: exact for normal, the sampler
# start-value transforms (see get_start_vals.R) otherwise
.ae_working_response <- function(Yarr, family) {
	d <- dim(Yarr)
	if (family == "normal") {
		return(Yarr)
	}
	if (family == "poisson") {
		return(log(Yarr + 1))
	}
	# binary: rank-based normal scores within each slice
	Z <- array(NA_real_, dim = d)
	for (t in seq_len(d[3])) {
		Yt <- Yarr[, , t]
		zt <- matrix(zscores(c(Yt)), d[1], d[2])
		if (family == "binary") {
			has0 <- any(Yt == 0, na.rm = TRUE)
			has1 <- any(Yt == 1, na.rm = TRUE)
			if (has0 && has1) {
				z01 <- 0.5 * (max(zt[Yt == 0], na.rm = TRUE) +
						min(zt[Yt == 1], na.rm = TRUE))
				zt <- zt - z01
			}
		}
		Z[, , t] <- zt
	}
	Z
}

# name a 2-d Xdyad slice after the argument expression, as ame() does; only a
# plain variable name is used, otherwise the positional "dyad<k>" default
.ae_dyad_expr_name <- function(expr) {
	if (!is.symbol(expr)) return(NULL)
	nm <- as.character(expr)
	if (length(nm) != 1L || is.na(nm) || !nzchar(nm) || nchar(nm) >= 40L) {
		return(NULL)
	}
	nm
}

# wrap a 2-d xdyad as a 1-slice 3-d array carrying `nm` as the slice name
.ae_name_dyad_slice <- function(x, nm) {
	if (is.null(x) || is.null(nm) || !is.matrix(x)) return(x)
	.ae_matrix_slab(x, nm)
}

# a matrix as an n_row x n_col x 1 array, its third dimension named `nm` (NULL: unnamed)
.ae_matrix_slab <- function(x, nm) {
	dn <- dimnames(x)
	out <- array(x, dim = c(nrow(x), ncol(x), 1L))
	dimnames(out) <- list(
		if (!is.null(dn)) dn[[1L]] else NULL,
		if (!is.null(dn)) dn[[2L]] else NULL,
		nm
	)
	out
}

# coerce one dyadic covariate slice to an n_row x n_col x pd array
.ae_dyad_to_3d <- function(x) {
	if (is.null(x)) return(NULL)
	if (length(dim(x)) == 3L) return(x)
	if (is.matrix(x)) return(.ae_matrix_slab(x, NULL))
	.lame_abort("Each {.arg Xdyad} element must be a matrix or a 3D array.")
}

.ae_check_names <- function(nm, arg, slice, margin) {
	if (is.null(nm)) {
		.lame_abort(c(
			"Changing actor composition requires named network slices.",
			"i" = "{.arg {arg}} slice {slice} is missing {margin} names."
		))
	}
	if (anyNA(nm) || any(!nzchar(nm)) || anyDuplicated(nm)) {
		.lame_abort(c(
			"{.arg {arg}} slice {slice} has invalid {margin} names.",
			"i" = "Actor names must be unique, non-missing, and non-empty."
		), class = "lame_bad_actor_names")
	}
	nm
}

.ae_union_names <- function(nms, sort_names = FALSE) {
	out <- unique(unlist(nms, use.names = FALSE))
	if (sort_names) .lame_sort_names(out) else out
}

# the panel fitters return actors in the samplers' order, sorted by name: lame_als() and lame(method = "als")
# sort the data they are given on entry, and data already sorted keep their order

# a panel whose slices share one actor order, sorted by name; a covariate named with the same actors moves by
# name, any other by position. panels whose actors change are sorted when their slices are aligned
.ae_sort_panel_actors <- function(Y, Xdyad, Xrow, Xcol, bip) {
	out <- list(Y = Y, Xdyad = Xdyad, Xrow = Xrow, Xcol = Xcol)
	arr <- is.array(Y) && length(dim(Y)) == 3L
	if (!arr && !(is.list(Y) && !is.data.frame(Y) && length(Y) > 0L)) return(out)
	rn <- if (arr) dimnames(Y)[[1L]] else rownames(Y[[1L]])
	cn <- if (arr) dimnames(Y)[[2L]] else colnames(Y[[1L]])
	if (is.null(rn) || is.null(cn) || anyNA(rn) || anyNA(cn) ||
			anyDuplicated(rn) > 0L || anyDuplicated(cn) > 0L) {
		return(out)
	}
	shared <- arr || all(vapply(Y, function(y) {
		identical(rownames(y), rn) && identical(colnames(y), cn)
	}, logical(1)))
	if (!shared || (!bip && !identical(rn, cn))) return(out)
	row_sorted <- .lame_sort_names(rn)
	col_sorted <- if (bip) .lame_sort_names(cn) else row_sorted
	if (identical(row_sorted, rn) && identical(col_sorted, cn)) return(out)
	nr <- length(rn)
	nc <- length(cn)
	# where each sorted actor sits on a margin of x
	index <- function(nms, from, to) {
		if (!is.null(nms) && !anyNA(nms) && anyDuplicated(nms) == 0L && setequal(nms, from)) {
			match(to, nms)
		} else match(to, from)
	}
	sort_dyad <- function(x) {
		if (is.null(x)) return(x)
		if (is.list(x) && !is.data.frame(x)) return(lapply(x, sort_dyad))
		d <- dim(x)
		if (length(d) < 2L || length(d) > 4L || d[1L] != nr || d[2L] != nc) return(x)
		ri <- index(rownames(x), rn, row_sorted)
		ci <- index(colnames(x), cn, col_sorted)
		.lame_cut_rows_cols(x, ri, ci)
	}
	sort_node <- function(x, from, to) {
		if (is.null(x)) return(x)
		if (is.list(x) && !is.data.frame(x)) return(lapply(x, sort_node, from = from, to = to))
		d <- dim(x)
		if (is.null(d)) {
			if (length(x) != length(from)) return(x)
			return(x[index(names(x), from, to)])
		}
		if (length(d) > 3L || d[1L] != length(from)) return(x)
		i <- index(rownames(x), from, to)
		if (length(d) == 3L) x[i, , , drop = FALSE] else x[i, , drop = FALSE]
	}
	ri <- match(row_sorted, rn)
	ci <- match(col_sorted, cn)
	list(
		Y = if (arr) Y[ri, ci, , drop = FALSE] else lapply(Y, function(y) y[ri, ci, drop = FALSE]),
		Xdyad = sort_dyad(Xdyad),
		Xrow = sort_node(Xrow, rn, row_sorted),
		Xcol = sort_node(Xcol, cn, col_sorted)
	)
}

.ae_covariate_names <- function(x, p, prefix) {
	nm <- colnames(as.matrix(x))
	if (is.null(nm)) .lame_default_cov_names(p, prefix) else nm
}

.ae_xdyad_list_for_balance <- function(Xdyad, Tt) {
	if (is.null(Xdyad)) return(NULL)
	if (is.array(Xdyad) && length(dim(Xdyad)) == 4L) {
		.lame_abort(c(
			"Changing actor composition with dyadic covariates requires {.arg Xdyad} as a per-period list.",
			"i" = "A 4D array has one fixed actor layout, so it cannot be aligned to changing actor sets."
		))
	}
	if (is.array(Xdyad) && length(dim(Xdyad)) == 3L && !is.list(Xdyad)) {
		.lame_abort(c(
			"{.arg Xdyad} for changing-composition longitudinal ALS is ambiguous as a 3D array.",
			"i" = "Supply a list of {Tt} matrices/arrays, one per time slice."
		))
	}
	if (!is.list(Xdyad)) Xdyad <- list(Xdyad)
	if (length(Xdyad) != Tt) {
		.lame_abort("{.arg Xdyad} must have one entry per time slice ({Tt}).", class = "lame_bad_argument")
	}
	lapply(Xdyad, .ae_dyad_to_3d)
}

.ae_node_list_for_balance <- function(Xn, Tt, arg) {
	if (is.null(Xn)) return(NULL)
	if (!is.list(Xn)) Xn <- list(Xn)
	if (length(Xn) != Tt) {
		.lame_abort("{.arg {arg}} must have one entry per time slice ({Tt}).", class = "lame_bad_argument")
	}
	lapply(Xn, as.matrix)
}

.ae_match_cov_names <- function(got, expected, arg, slice, margin) {
	if (is.null(got)) return(expected)
	if (!setequal(got, expected)) {
		.lame_abort(c(
			"{.arg {arg}} slice {slice} has {margin} names that do not match {.arg Y}.",
			"i" = "Covariates must be named with the same actors as the corresponding network slice."
		))
	}
	got
}

.ae_balance_longitudinal_inputs <- function(Ylist, Xdyad, Xrow, Xcol, bip, sort_names = FALSE) {
	Tt <- length(Ylist)
	dims <- vapply(Ylist, function(y) paste(dim(y), collapse = "x"), character(1))
	same_dims <- all(dims == dims[1L])
	rnames <- lapply(Ylist, rownames)
	cnames <- lapply(Ylist, colnames)
	all_named <- all(vapply(seq_len(Tt), function(t) {
		!is.null(rnames[[t]]) && !is.null(cnames[[t]])
	}, logical(1)))
	any_named <- any(vapply(seq_len(Tt), function(t) {
		!is.null(rnames[[t]]) || !is.null(cnames[[t]])
	}, logical(1)))
	names_same <- all_named && all(vapply(seq_len(Tt), function(t) {
		identical(rnames[[t]], rnames[[1L]]) &&
			identical(cnames[[t]], cnames[[1L]])
	}, logical(1)))
	unipartite_margin_mismatch <- !bip && all_named &&
		any(vapply(seq_len(Tt), function(t) {
			!identical(rnames[[t]], cnames[[t]])
		}, logical(1)))
	# whether every period holds the actors of the first, on one side
	sets_same <- function(nm) all_named && all(vapply(seq_len(Tt), function(t) setequal(nm[[t]], nm[[1L]]), logical(1)))
	row_sets_same <- sets_same(rnames)
	col_sets_same <- sets_same(cnames)
	actor_sets_change <- !same_dims || (all_named && !(row_sets_same && col_sets_same))
	needs_balance <- !same_dims || (all_named && !names_same) ||
		unipartite_margin_mismatch

	if (!needs_balance) {
		# one slice has nothing to align across
		if (Tt > 1L && any_named && !all_named) {
			cli::cli_warn(c(
				"Some network slices have actor names and others do not.",
				"i" = "ALS will use positional matching because the dimensions are fixed; give every slice names to align by actor."
			))
		}
		nr <- nrow(Ylist[[1L]])
		nc <- ncol(Ylist[[1L]])
		time_names <- .ae_default(names(Ylist), paste0("t", seq_len(Tt)))
		row_presence <- matrix(
			TRUE,
			nr,
			Tt,
			dimnames = list(rownames(Ylist[[1L]]), time_names)
		)
		col_presence <- matrix(
			TRUE,
			nc,
			Tt,
			dimnames = list(colnames(Ylist[[1L]]), time_names)
		)
		return(list(
			Y = Ylist,
			Xdyad = Xdyad,
			Xrow = Xrow,
			Xcol = Xcol,
			changing_composition = FALSE,
			row_presence = row_presence,
			col_presence = col_presence,
			actor_presence = if (!bip && nr == nc) row_presence else NULL
		))
	}

	if (!all_named) {
		.lame_abort(c(
			"Changing actor composition requires row and column names on every network slice.",
			"i" = "Slice dimensions or actor names differ across time, so actors must be matched by name."
		))
	}
	for (t in seq_len(Tt)) {
		rnames[[t]] <- .ae_check_names(rnames[[t]], "Y", t, "row")
		cnames[[t]] <- .ae_check_names(cnames[[t]], "Y", t, "column")
		if (!bip && !setequal(rnames[[t]], cnames[[t]])) {
			.lame_abort(c(
				"A unipartite network has the same actors in its rows and its columns.",
				"x" = if (Tt > 1L) "The row and column names of period {t} do not match." else "The row and column names of {.arg Y} do not match.",
				"i" = "A network of two sets of actors is fitted with {.code mode = \"bipartite\"}."
			))
		}
	}

	row_names <- .ae_union_names(rnames, sort_names)
	col_names <- if (bip) .ae_union_names(cnames, sort_names) else row_names
	time_names <- .ae_default(names(Ylist), paste0("t", seq_len(Tt)))
	nr <- length(row_names)
	nc <- length(col_names)
	row_presence <- matrix(FALSE, nr, Tt, dimnames = list(row_names, time_names))
	col_presence <- matrix(FALSE, nc, Tt, dimnames = list(col_names, time_names))

	Ybal <- vector("list", Tt)
	names(Ybal) <- names(Ylist)
	for (t in seq_len(Tt)) {
		yt <- as.matrix(Ylist[[t]])
		storage.mode(yt) <- "double"
		out <- matrix(NA_real_, nr, nc, dimnames = list(row_names, col_names))
		ri <- match(rnames[[t]], row_names)
		ci <- match(cnames[[t]], col_names)
		out[ri, ci] <- yt
		Ybal[[t]] <- out
		row_presence[ri, t] <- TRUE
		col_presence[ci, t] <- TRUE
	}

	Xdyad_bal <- NULL
	if (!is.null(Xdyad)) {
		# a slice that names the same covariates in another order is matched by name (.lame_cov_by_name)
		Xd <- .lame_cov_by_name(.ae_xdyad_list_for_balance(Xdyad, Tt), "Xdyad", TRUE)
		pd1 <- dim(Xd[[1L]])[3L]
		dn1 <- dimnames(Xd[[1L]])
		xn <- if (length(dn1) >= 3L && !is.null(dn1[[3L]])) {
			dn1[[3L]]
		} else .lame_default_cov_names(pd1, "dyad")
		Xdyad_bal <- vector("list", Tt)
		names(Xdyad_bal) <- names(Ylist)
		for (t in seq_len(Tt)) {
			xt <- Xd[[t]]
			dd <- dim(xt)
			if (dd[1L] != nrow(Ylist[[t]]) || dd[2L] != ncol(Ylist[[t]])) {
				.lame_abort(c(
					"{.arg Xdyad} dimensions must match {.arg Y} before actor-set balancing.",
					"i" = "Y slice {t} is {nrow(Ylist[[t]])}x{ncol(Ylist[[t]])}; Xdyad slice {t} is {dd[1L]}x{dd[2L]}."
				))
			}
			if (dd[3L] != pd1) {
				.lame_abort(c(
					"All {.arg Xdyad} slices must hold the same number of covariates.",
					"i" = "Slice 1 has {pd1}; slice {t} has {dd[3L]}."
				))
			}
			dn <- dimnames(xt)
			xdn <- if (length(dn) >= 3L) dn[[3L]] else NULL
			if (!is.null(xdn) && !identical(xdn, xn)) {
				.lame_abort(c(
					"All {.arg Xdyad} slices must have the same covariate names in the same order.",
					"i" = "Slice {t} has different covariate names than slice 1."
				))
			}
			xr <- if (length(dn) >= 1L) dn[[1L]] else NULL
			xc <- if (length(dn) >= 2L) dn[[2L]] else NULL
			xr <- .ae_match_cov_names(xr, rnames[[t]], "Xdyad", t, "row")
			xc <- .ae_match_cov_names(xc, cnames[[t]], "Xdyad", t, "column")
			out <- array(
				0,
				dim = c(nr, nc, pd1),
				dimnames = list(row_names, col_names, xn)
			)
			out[match(xr, row_names), match(xc, col_names), ] <- xt
			Xdyad_bal[[t]] <- out
		}
	}

	pad_node <- function(Xn, arg, actor_names_t, actor_union, prefix) {
		if (is.null(Xn)) return(NULL)
		Xn <- .lame_cov_by_name(.ae_node_list_for_balance(Xn, Tt, arg), arg, FALSE)
		p1 <- ncol(Xn[[1L]])
		xn <- .ae_covariate_names(Xn[[1L]], p1, prefix)
		out_list <- vector("list", Tt)
		names(out_list) <- names(Ylist)
		for (t in seq_len(Tt)) {
			xt <- as.matrix(Xn[[t]])
			if (nrow(xt) != length(actor_names_t[[t]]) || ncol(xt) != p1) {
				.lame_abort(c(
					"{.arg {arg}} dimensions must match the corresponding {.arg Y} actor margin before balancing.",
					"i" = "Slice {t} should be {length(actor_names_t[[t]])} x {p1}; got {nrow(xt)} x {ncol(xt)}."
				))
			}
			got_cols <- colnames(xt)
			if (!is.null(got_cols) && !identical(got_cols, xn)) {
				.lame_abort(c(
					"All {.arg {arg}} slices must have the same covariate columns.",
					"i" = "Slice {t} has different column names than slice 1."
				))
			}
			xr <- rownames(xt)
			xr <- .ae_match_cov_names(xr, actor_names_t[[t]], arg, t, "actor")
			out <- matrix(
				NA_real_,
				length(actor_union),
				p1,
				dimnames = list(actor_union, xn)
			)
			out[match(xr, actor_union), ] <- xt
			out_list[[t]] <- out
		}
		out_list
	}
	Xrow_bal <- pad_node(Xrow, "Xrow", rnames, row_names, "row")
	Xcol_bal <- pad_node(Xcol, "Xcol", cnames, col_names, "col")

	list(
		Y = Ybal,
		Xdyad = Xdyad_bal,
		Xrow = Xrow_bal,
		Xcol = Xcol_bal,
		changing_composition = isTRUE(actor_sets_change),
		row_presence = row_presence,
		col_presence = col_presence,
		actor_presence = if (!bip) row_presence else NULL
	)
}

# refuse a covariate that is missing everywhere, with the messages of ame()
# (cross-section) and lame() (panel)
.ae_check_all_na_cov <- function(Xdyad, Xrow, Xcol, longitudinal) {
	check <- function(Xl, nm, dyadic) {
		if (is.null(Xl)) return(invisible(NULL))
		p <- if (dyadic) dim(Xl[[1L]])[3L] else ncol(Xl[[1L]])
		all_na <- vapply(seq_len(p), function(k) {
			all(vapply(Xl, function(x) {
				if (dyadic) all(is.na(x[, , k])) else all(is.na(x[, k]))
			}, logical(1L)))
		}, logical(1L))
		bad <- which(all_na)
		if (!length(bad)) return(invisible(NULL))
		if (longitudinal) {
			j <- bad[1L]
			.lame_abort(c(
				"{.arg {nm}} covariate {.val {j}} is entirely NA in every period.",
				"i" = "An all-NA covariate cannot be identified; drop it or supply values."
			))
		}
		what <- if (length(bad) == 1L) "covariate" else "covariates"
		verb <- if (length(bad) == 1L) "is" else "are"
		.lame_abort(c(
			"{.arg {nm}} {what} {.val {bad}} {verb} entirely NA.",
			"i" = "An all-NA covariate cannot be identified; drop it or supply values."
		))
	}
	check(Xdyad, "Xdyad", TRUE)
	check(Xrow, "Xrow", FALSE)
	check(Xcol, "Xcol", FALSE)
	invisible(NULL)
}

# cells whose dyadic, sender or receiver covariate is missing in their period,
# [n_row, n_col, t]; as in ame() and lame() these cells are unobserved. a
# symmetric fit drops a dyad when either of its cells is missing
.ae_cov_na_cells <- function(Xdyad, Xrow, Xcol, nr, nc, Tt, symmetric = FALSE) {
	miss <- array(FALSE, dim = c(nr, nc, Tt))
	for (tp in seq_len(Tt)) {
		m <- matrix(FALSE, nr, nc)
		if (!is.null(Xdyad)) m <- m | (rowSums(is.na(Xdyad[[tp]]), dims = 2L) > 0)
		if (!is.null(Xrow)) m <- m | (rowSums(is.na(Xrow[[tp]])) > 0)
		if (!is.null(Xcol)) {
			m <- m | matrix(rowSums(is.na(Xcol[[tp]])) > 0, nr, nc, byrow = TRUE)
		}
		if (symmetric && nr == nc) m <- m | t(m)
		miss[, , tp] <- m
	}
	miss
}

# canonical covariate representation: dyadic covariates form the design array
# X (n_row x n_col x pd x t); node covariates stay as per-actor matrices W_row
# and W_col, since they are collinear with the additive effects and are
# estimated afterwards in .ae_assemble() by between-actor regression
.ae_build_design <- function(
	Xdyad,
	Xrow,
	Xcol,
	nr,
	nc,
	Tt,
	node_time_policy = c("mean", "quiet"),
	row_presence = NULL,
	col_presence = NULL,
	row_source = NULL,
	one_mode = FALSE,
	seen = NULL,
	symmetric = FALSE
) {
	node_time_policy <- .chk_choice(node_time_policy)
	# a period that names the same covariates in another order is matched by name; other names are refused
	if (is.list(Xdyad)) Xdyad <- .lame_cov_by_name(Xdyad, "Xdyad", TRUE)
	if (is.list(Xrow) && !is.data.frame(Xrow)) Xrow <- .lame_cov_by_name(Xrow, "Xrow", FALSE)
	if (is.list(Xcol) && !is.data.frame(Xcol)) Xcol <- .lame_cov_by_name(Xcol, "Xcol", FALSE)
	# dyadic covariates to the design array
	dcols <- list(); dnms <- character(0)
	if (!is.null(Xdyad)) {
		pd <- dim(Xdyad[[1]])[3]
		dn0 <- dimnames(Xdyad[[1]])
		dnm <- if (length(dn0) >= 3L) dn0[[3]] else NULL
		raw_dnm <- .ae_default(dnm, .lame_default_cov_names(pd, "dyad"))
		for (t in seq_len(Tt)) {
			dnt <- dimnames(Xdyad[[t]])
			dnmt <- if (length(dnt) >= 3L) dnt[[3]] else NULL
			if (!is.null(dnmt) && !identical(dnmt, raw_dnm)) {
				.lame_abort(c(
					"All {.arg Xdyad} slices must have the same covariate names in the same order.",
					"i" = "Slice {t} has different covariate names than slice 1."
				))
			}
		}
		for (k in seq_len(pd)) {
			arr <- array(0, dim = c(nr, nc, Tt))
			for (t in seq_len(Tt)) arr[, , t] <- Xdyad[[t]][, , k]
			dcols[[length(dcols) + 1L]] <- arr
			# dyadic covariate names follow the MCMC suffix convention
			base_nm <- .ae_default(dnm[k], .lame_default_cov_names(pd, "dyad")[k])
			dnms <- c(dnms, .lame_apply_suffix(base_nm, "dyad"))
		}
	}
	pd <- length(dcols)
	X <- array(0, dim = c(nr, nc, pd, Tt))
	for (k in seq_len(pd)) X[, , k, ] <- dcols[[k]]
	# missing covariate cells are unobserved (.ae_cov_na_cells), so the value moves no estimate: it is
	# what the cell's fitted value is computed at, the covariate's average over the observed ties of the
	# period (.lame_cov_fill)
	X <- .lame_cov_fill(X, "dyad", seen = seen, one_mode = one_mode)
	if (pd > 0) dimnames(X) <- list(NULL, NULL, dnms, NULL)

	# node covariates to per-actor means, plus period arrays. An actor's mean runs over its observed
	# cells on the side the covariate enters (`cells`, actors by periods: the cells it sends for Xrow,
	# those it receives for Xcol, both for a symmetric network): a period in which the actor holds no
	# observed cell does not enter, whether the period leaves the actor out or carries it as NA, and the
	# part of the covariate the mean leaves out sums to zero over the cells the fit reads. An actor with
	# no observed cell on that side keeps the plain mean of its values (it moves no estimate);
	# an actor missing in every period gets the average of the other actors (0 when none has a value)
	# `source` names the argument each column came from (a symmetric fit merges Xrow and Xcol)
	cells_of <- function(margin) {
		if (is.null(seen) || length(dim(seen)) != 3L) return(NULL)
		sent <- apply(seen, c(1L, 3L), sum)
		got <- apply(seen, c(2L, 3L), sum)
		if (isTRUE(symmetric)) sent + got else if (identical(margin, "row")) sent else got
	}
	node_means <- function(Xn, n, suffix, lbl, presence = NULL, source = NULL, cells = NULL) {
		if (is.null(Xn)) return(NULL)
		p <- ncol(as.matrix(Xn[[1]]))
		nm0 <- colnames(as.matrix(Xn[[1]]))
		W <- matrix(0, n, p)
		W_arr <- array(0, dim = c(n, p, length(Xn)))
		varies <- FALSE
		for (k in seq_len(p)) {
			vals <- matrix(
				vapply(Xn, function(m) as.matrix(m)[, k], numeric(n)),
				n,
				length(Xn)
			)
			# missing values of present actors (absent actors are padded, not missing)
			miss <- !is.finite(vals)
			if (!is.null(presence) && all(dim(presence) == dim(vals))) {
				miss <- miss & presence
			}
			W[, k] <- rowMeans(vals, na.rm = TRUE)
			if (!is.null(cells) && all(dim(cells) == dim(vals))) {
				# an actor with the same number of cells in each of its periods keeps the plain mean
				fin <- is.finite(vals)
				wt <- cells * fin
				uneven <- apply(ifelse(fin, cells, -Inf), 1L, max) > apply(ifelse(fin, cells, Inf), 1L, min)
				held <- uneven & rowSums(wt) > 0
				W[held, k] <- (rowSums(wt * replace(vals, !fin, 0)) / rowSums(wt))[held]
			}
			W_arr[, k, ] <- vals
			if (any(miss)) {
				W[!is.finite(W[, k]), k] <- if (any(is.finite(W[, k]))) mean(W[is.finite(W[, k]), k]) else 0
				filled <- vals
				filled[miss] <- matrix(W[, k], n, ncol(vals))[miss]
				W_arr[, k, ] <- filled
			}
			# flag within-actor variation over time that the per-actor mean discards
			if (length(Xn) > 1L && !varies) {
				within <- mean(
					apply(vals, 1, stats::sd, na.rm = TRUE),
					na.rm = TRUE
				)
				# against the spread of the covariate, whatever its unit
				if (is.finite(within) && within > 1e-8 * stats::sd(as.vector(vals), na.rm = TRUE)) {
					varies <- TRUE
					if (!is.null(source)) lbl <- source[k]
				}
			}
		}
		if (varies && !identical(node_time_policy, "quiet")) {
			msg <- c(
				"A {lbl} covariate varies within actor across time slices.",
				"i" = "ALS summarises each node covariate by its per-actor mean, so within-actor covariate changes are not used.",
				"i" = "Use {.fn lame} with {.arg method = \"als\"} and a node block in {.arg dynamic_beta} for period-specific node values on the dynamic ALS path."
			)
			# information on the model fitted, not a doubt about it (stated in ?ame_als)
			cli::cli_inform(msg, class = "lame_als_node_mean")
		}
		W[!is.finite(W)] <- 0
		W_arr[!is.finite(W_arr)] <- 0
		# add row/col suffixes without doubling existing ones
		base_nm <- .ae_default(nm0, .lame_default_cov_names(p, lbl))
		colnames(W) <- .lame_apply_suffix(base_nm, sub("^_", "", suffix))
		dimnames(W_arr) <- list(NULL, colnames(W), NULL)
		list(mean = W, arr = W_arr)
	}
	row_node <- node_means(Xrow, nr, "_row", "row", row_presence, row_source, cells_of("row"))
	col_node <- node_means(Xcol, nc, "_col", "col", col_presence, cells = cells_of("col"))
	W_row <- if (is.null(row_node)) NULL else row_node$mean
	W_col <- if (is.null(col_node)) NULL else col_node$mean
	W_row_arr <- if (is.null(row_node)) NULL else row_node$arr
	W_col_arr <- if (is.null(col_node)) NULL else col_node$arr

	list(
		X = X,
		p_dyad = pd,
		x_names_dyad = dnms,
		W_row = W_row,
		W_col = W_col,
		W_row_arr = W_row_arr,
		W_col_arr = W_col_arr
	)
}

# the design of a static fast fit as it is fitted (intercept, node covariates at their per-actor
# means, dyadic covariates) checked for rank before any fitting, by the check of the samplers
# (R/design_rank.R): a covariate constant over the observed cells, or a collinear set, is refused
# with the column to drop. A node covariate that changes only over periods is constant at its
# per-actor means: its cure is to give it where its period values are kept
.ae_check_design_rank <- function(prep, symmetric = FALSE, x_unit = NULL) {
	xlist <- .ae_design_xlist(prep, symmetric)
	if (is.null(xlist) || dim(xlist[[1L]])[3L] < 2L) return(invisible(NULL))
	# the unit the covariates are fitted in (.ae_prep_unit), by column of this design
	unit <- if (!is.null(x_unit)) {
		at <- match(dimnames(xlist[[1L]])[[3L]], names(x_unit$scale))
		list(center = ifelse(is.na(at), 0, x_unit$lift[at]), scale = ifelse(is.na(at), 1, x_unit$scale[at]))
	}
	# a node covariate that changes within actors over periods keeps those values on the dynamic route
	moving <- function(A) {
		if (is.null(A) || dim(A)[3L] < 2L) return(character())
		dimnames(A)[[2L]][vapply(seq_len(dim(A)[2L]), function(k) {
			ref <- stats::sd(as.vector(A[, k, ]))
			is.finite(ref) && any(apply(A[, k, , drop = FALSE], 1L, function(v) diff(range(v)) > 1e-8 * ref))
		}, logical(1L))]
	}
	mv <- c(moving(prep$W_row_arr), moving(prep$W_col_arr))
	cures <- if (length(mv)) stats::setNames(paste0(
		"`", mv, "` changes over periods, but `method = \"als\"` enters a node covariate by each actor's mean over the periods, where it carries nothing the intercept does not: give it in `Xdyad` (one value per cell and period), or move the node coefficients with `dynamic_beta`, which keeps its period values."
	), mv)
	.lame_check_design_rank(xlist, prep$Yarr, tol = .lame_fast_design_tol, cures = cures, unit = unit)
}

# the design of a static fast fit, one nr x nc x p array per period: the intercept, the node
# covariates at their per-actor means (x_i + x_j on a symmetric fit) and the dyadic covariates
.ae_design_xlist <- function(prep, symmetric = FALSE) {
	nr <- prep$nr; nc <- prep$nc
	cols <- list(intercept = matrix(1, nr, nc))
	node_cols <- function(W, by_row) {
		if (is.null(W) || !ncol(W)) return(list())
		stats::setNames(lapply(seq_len(ncol(W)), function(k) {
			w <- W[, k]
			if (symmetric && by_row) outer(w, w, "+") else if (by_row) matrix(w, nr, nc) else matrix(w, nr, nc, byrow = TRUE)
		}), colnames(W))
	}
	cols <- c(cols, node_cols(prep$W_row, TRUE), node_cols(prep$W_col, FALSE))
	p_dyad <- prep$p_dyad %||% 0L
	nm <- c(names(cols), if (p_dyad > 0L) dimnames(prep$X)[[3L]] %||% paste0("x", seq_len(p_dyad), "_dyad"))
	p <- length(nm)
	lapply(seq_len(prep$Tt), function(t) {
		x <- array(0, c(nr, nc, p), dimnames = list(NULL, NULL, nm))
		for (k in seq_along(cols)) x[, , k] <- cols[[k]]
		if (p_dyad > 0L) x[, , length(cols) + seq_len(p_dyad)] <- prep$X[, , , t]
		x
	})
}

# each of the `Tt` slices of a node covariate list `Xn` (the argument `arg`) has `n` rows, one per
# `side` node, and the columns of the first slice
.ae_check_node_slices <- function(Xn, Tt, n, arg, side) {
	p1 <- ncol(Xn[[1]])
	for (t in seq_len(Tt)) {
		if (nrow(Xn[[t]]) != n || ncol(Xn[[t]]) != p1) {
			.lame_abort(c(
				"All {.arg {arg}} slices must be {n} x {p1} (rows = {side} nodes).",
				"i" = "Slice {t} is {nrow(Xn[[t]])} x {ncol(Xn[[t]])}."
			))
		}
	}
}
# the network `Y` of a fit as a list of period matrices: a cross-section is one matrix, a panel a list of
# matrices or a 3-d array
.ae_prep_ylist <- function(Y, longitudinal) {
	if (longitudinal) {
		if (is.array(Y) && length(dim(Y)) == 3L) {
			Ylist <- lapply(seq_len(dim(Y)[3]), function(t) Y[, , t])
			names(Ylist) <- dimnames(Y)[[3]]
		} else if (is.list(Y)) {
			Ylist <- Y
		} else {
			.lame_abort(c(
				"{.arg Y} for {.fn lame_als} must be a list of matrices or a 3D array.",
				"i" = "Received an object of class {.cls {class(Y)[1]}}."
			), class = "lame_bad_argument")
		}
	} else {
		if (!is.matrix(Y)) {
			.lame_abort(c(
				"{.arg Y} for {.fn ame_als} must be a matrix.",
				"i" = "For longitudinal data use {.fn lame_als}."
			))
		}
		Ylist <- list(Y)
	}
	Ylist
}

# every period of `Ylist` has the actor names it may have checked, the dimensions nr x nc of the first and,
# in a panel, the first period's actor order
.ae_prep_check_slices <- function(Ylist, Tt, nr, nc, longitudinal) {
	rn1 <- rownames(Ylist[[1]]); cn1 <- colnames(Ylist[[1]])
	for (t in seq_len(Tt)) {
		rnt_check <- rownames(Ylist[[t]])
		cnt_check <- colnames(Ylist[[t]])
		if (!is.null(rnt_check)) {
			.ae_check_names(rnt_check, "Y", t, "row")
		}
		if (!is.null(cnt_check)) {
			.ae_check_names(cnt_check, "Y", t, "column")
		}
		if (nrow(Ylist[[t]]) != nr || ncol(Ylist[[t]]) != nc) {
			.lame_abort(c(
				"All network slices must share the same dimensions.",
				"i" = "Slice 1 is {nr}x{nc} but slice {t} is {nrow(Ylist[[t]])}x{ncol(Ylist[[t]])}."
			))
		}
		if (longitudinal && t > 1L) {
			rnt <- rownames(Ylist[[t]]); cnt <- colnames(Ylist[[t]])
			if ((!is.null(rn1) && !is.null(rnt) && !identical(rnt, rn1)) ||
					(!is.null(cn1) && !is.null(cnt) && !identical(cnt, cn1))) {
				.lame_abort(c(
					"Network slices were not aligned to a common actor order.",
					"i" = "This is an internal input-preparation error; please report it."
				))
			}
		}
	}
}

# the periods of `Ylist` as the canonical nr x nc x Tt array, the unipartite diagonal blanked and every
# dimension named; a period with no observed entry is reported
.ae_prep_yarr <- function(Ylist, nr, nc, Tt, bip, row_names, col_names, time_names) {
	Yarr <- array(NA_real_, dim = c(nr, nc, Tt))
	for (t in seq_len(Tt)) {
		yt <- as.matrix(Ylist[[t]])
		storage.mode(yt) <- "double"
		if (!bip) diag(yt) <- NA_real_
		Yarr[, , t] <- yt
	}
	dimnames(Yarr) <- list(row_names, col_names, time_names)

	# warn on a period with no observed off-diagonal entries
	if (Tt > 1L) {
		empty <- which(vapply(
			seq_len(Tt),
			function(t) !any(is.finite(Yarr[, , t])),
			logical(1)
		))
		if (length(empty) > 0L) {
			# the period names (text: a numeric vector is not a count for the plural)
			empty_lab <- dimnames(Yarr)[[3L]][empty] %||% as.character(empty)
			cli::cli_inform(c(
				"Time slice{?s} {.val {empty_lab}} {?has/have} no observed entries.",
				"i" = "Empty slices contribute nothing to the fit; check for an all-missing network."
			), class = "lame_als_empty_period")
		}
	}
	Yarr
}

# the covariates of a fit as lists of `Tt` periods (dyadic slices nr x nc x p, node slices one row per actor),
# aligned by name to the actors of `Ylist` where both carry names, with their dimensions checked. returns
# list(Xdyad, Xrow, Xcol)
.ae_prep_covariates <- function(Xdyad, Xrow, Xcol, Ylist, longitudinal, Tt, nr, nc, row_names, col_names) {
	norm_dyad <- function(Xd) {
		if (is.null(Xd)) return(NULL)
		if (!longitudinal) {
			Xd <- list(Xd)
		} else if (is.array(Xd) && length(dim(Xd)) == 4L) {
			Xd <- lapply(seq_len(dim(Xd)[4]), function(t) Xd[, , , t])
		} else if (is.array(Xd) && length(dim(Xd)) == 3L && !is.list(Xd)) {
			# a 3-d array is ambiguous for a panel (covariates or time?)
			.lame_abort(c(
				"{.arg Xdyad} for {.fn lame_als} is a 3D array, which is ambiguous.",
				"i" = "Supply a list of {Tt} matrices/arrays (one per time slice),",
				"i" = "or a 4D array {.code [n_row, n_col, p, T]}."
			))
		} else if (!is.list(Xd)) {
			Xd <- list(Xd)
		}
		if (length(Xd) != Tt) {
			.lame_abort("{.arg Xdyad} must have one entry per time slice ({Tt}).", class = "lame_bad_argument")
		}
		lapply(Xd, .ae_dyad_to_3d)
	}
	norm_node <- function(Xn, arg) {
		if (is.null(Xn)) return(NULL)
		if (!longitudinal || !is.list(Xn)) Xn <- list(Xn)
		if (length(Xn) != Tt) {
			.lame_abort("{.arg {arg}} must have one entry per time slice ({Tt}).", class = "lame_bad_argument")
		}
		lapply(Xn, function(x) {
			m <- as.matrix(x)
			if (!is.null(m) && !is.numeric(m) && !is.logical(m)) .lame_abort("{.arg {arg}} must be numeric.", class = "lame_bad_argument")
			m
		})
	}

	Xdyad <- norm_dyad(Xdyad)
	Xrow <- norm_node(Xrow, "Xrow")
	Xcol <- norm_node(Xcol, "Xcol")

	y_has_row_names <- !is.null(rownames(Ylist[[1L]]))
	y_has_col_names <- !is.null(colnames(Ylist[[1L]]))
	align_dyad_slice <- function(xt, t) {
		dn <- dimnames(xt)
		xr <- if (length(dn) >= 1L) dn[[1L]] else NULL
		xc <- if (length(dn) >= 2L) dn[[2L]] else NULL
		if (is.null(xr) && is.null(xc)) return(xt)
		if (!y_has_row_names || !y_has_col_names) return(xt)
		if (is.null(xr) || is.null(xc)) {
			.lame_abort(c(
				"{.arg Xdyad} slice {t} has incomplete dyad names.",
				"i" = "Provide both row and column names, or provide neither and use the same order as {.arg Y}."
			))
		}
		.ae_match_cov_names(xr, row_names, "Xdyad", t, "row")
		.ae_match_cov_names(xc, col_names, "Xdyad", t, "column")
		xt[row_names, col_names, , drop = FALSE]
	}
	align_node_slice <- function(xn, expected, arg, t, margin, y_named) {
		got <- rownames(xn)
		if (is.null(got)) return(xn)
		if (!y_named) return(xn)
		.ae_match_cov_names(got, expected, arg, t, margin)
		xn[expected, , drop = FALSE]
	}
	if (!is.null(Xdyad)) {
		Xdyad <- lapply(seq_len(Tt), function(t) align_dyad_slice(Xdyad[[t]], t))
	}
	# every period's node slices of one side, aligned to the side's actors
	align_node_side <- function(X, side_names, arg, margin, y_has_names) {
		lapply(seq_len(Tt), function(t) align_node_slice(X[[t]], side_names, arg, t, margin, y_has_names))
	}
	if (!is.null(Xrow)) Xrow <- align_node_side(Xrow, row_names, "Xrow", "row", y_has_row_names)
	if (!is.null(Xcol)) Xcol <- align_node_side(Xcol, col_names, "Xcol", "column", y_has_col_names)

	if (!is.null(Xdyad)) {
		pd1 <- dim(Xdyad[[1]])[3]
		for (t in seq_len(Tt)) {
			dd <- dim(Xdyad[[t]])
			if (dd[1] != nr || dd[2] != nc) {
				.lame_abort(c(
					"{.arg Xdyad} dimensions must match {.arg Y}.",
					"i" = "Y is {nr}x{nc}; Xdyad slice {t} is {dd[1]}x{dd[2]}."
				))
			}
			if (dd[3] != pd1) {
				.lame_abort(c(
					"All {.arg Xdyad} slices must hold the same number of covariates.",
					"i" = "Slice 1 has {pd1}; slice {t} has {dd[3]}."
				))
			}
		}
	}
	if (!is.null(Xrow)) .ae_check_node_slices(Xrow, Tt, nr, "Xrow", "row/sender")
	if (!is.null(Xcol)) .ae_check_node_slices(Xcol, Tt, nc, "Xcol", "column/receiver")
	list(Xdyad = Xdyad, Xrow = Xrow, Xcol = Xcol)
}

# cells of `Yarr` whose covariates are missing are left unobserved: returns list(Yarr, cov_na), cov_na the
# count of those cells, the cells by actor and period names (so a refit on new data leaves them out as well)
# and the actors left with no cell. `sym_cells` marks a symmetric unipartite fit
.ae_prep_cov_na <- function(Xdyad, Xrow, Xcol, Yarr, nr, nc, Tt, sym_cells, row_names, col_names, time_names) {
	cov_na <- list(n = 0L, row = integer(0), col = integer(0))
	if (any(vapply(c(Xdyad, Xrow, Xcol), anyNA, logical(1L)))) {
		miss <- .ae_cov_na_cells(
			Xdyad,
			Xrow,
			Xcol,
			nr,
			nc,
			Tt,
			symmetric = sym_cells
		)
		lost <- miss & !is.na(Yarr)
		if (any(lost)) {
			obs0 <- !is.na(Yarr)
			Yarr[lost] <- NA_real_
			obs1 <- !is.na(Yarr)
			cov_na$n <- sum(lost)
			# the cells, by actor and period names, so a refit on new data leaves them out as well
			ix <- which(lost, arr.ind = TRUE)
			cov_na$cells <- cbind(row = row_names[ix[, 1L]], col = col_names[ix[, 2L]], time = time_names[ix[, 3L]])
			cov_na$row <- unname(which(rowSums(obs0) > 0 & rowSums(obs1) == 0))
			cov_na$col <- unname(which(
				rowSums(colSums(obs0)) > 0 &
					rowSums(colSums(obs1)) == 0
			))
		}
	}
	list(Yarr = Yarr, cov_na = cov_na)
}

# the design `des` of .ae_build_design() named by the actors and periods; the node coefficients of a
# symmetric fit (`sym_node`) are named as the samplers name them from `node_stems` (`x_row` becomes `x_node`)
.ae_prep_name_design <- function(des, sym_node, node_stems, row_names, col_names, time_names) {
	if (!is.null(des$X) && length(dim(des$X)) == 4L) {
		dimnames(des$X) <- list(
			row_names,
			col_names,
			dimnames(des$X)[[3L]],
			time_names
		)
	}
	# symmetric node coefficients are named as the samplers name them (`x_row` becomes `x_node`)
	if (sym_node && !is.null(des$W_row)) {
		node_nms <- paste0(node_stems, "_node")
		colnames(des$W_row) <- node_nms
		dimnames(des$W_row_arr)[[2L]] <- node_nms
	}
	if (!is.null(des$W_row)) rownames(des$W_row) <- row_names
	if (!is.null(des$W_col)) rownames(des$W_col) <- col_names
	if (!is.null(des$W_row_arr)) {
		dimnames(des$W_row_arr) <- list(
			row_names,
			dimnames(des$W_row_arr)[[2L]],
			time_names
		)
	}
	if (!is.null(des$W_col_arr)) {
		dimnames(des$W_col_arr) <- list(
			col_names,
			dimnames(des$W_col_arr)[[2L]],
			time_names
		)
	}
	des
}

# normalize raw inputs to the canonical representation:
#   Yarr : n_row x n_col x t (unipartite diagonal set to NA)
#   X    : n_row x n_col x p x t
.ae_prepare <- function(
	Y,
	Xdyad,
	Xrow,
	Xcol,
	mode,
	longitudinal,
	node_time_policy = c("mean", "quiet"),
	symmetric = FALSE,
	sym_node_merge = TRUE
) {
	node_time_policy <- .chk_choice(node_time_policy)

	# Y to a list of matrices (.ae_prep_ylist())
	Ylist <- .ae_prep_ylist(Y, longitudinal)
	Tt <- length(Ylist)
	if (Tt < 1L) .lame_abort("{.arg Y} contains no network slices.")

	bip <- identical(mode, "bipartite")
	# a rectangular one-mode slice without names on both sides cannot be aligned to a square one:
	# refused here, before the alignment speaks about its names
	rect <- which(vapply(Ylist, function(y) nrow(y) != ncol(y) && (is.null(rownames(y)) || is.null(colnames(y))), logical(1L)))
	if (!bip && length(rect)) {
		d <- dim(Ylist[[rect[1L]]])
		.lame_abort(c(
			"Network is rectangular ({d[1L]}x{d[2L]}) but mode = {.val unipartite}.",
			"i" = "Use mode = {.val bipartite} for rectangular networks."
		))
	}
	# a panel whose actors change is aligned to their names in the samplers' order, sorted
	panel <- .ae_balance_longitudinal_inputs(Ylist, Xdyad, Xrow, Xcol, bip, sort_names = longitudinal)
	Ylist <- panel$Y
	Xdyad <- panel$Xdyad
	Xrow <- panel$Xrow
	Xcol <- panel$Xcol

	nr <- nrow(Ylist[[1]]); nc <- ncol(Ylist[[1]])
	.ae_prep_check_slices(Ylist, Tt, nr, nc, longitudinal)

	row_names <- .ae_default(rownames(Ylist[[1]]), paste0("row", seq_len(nr)))
	col_names <- .ae_default(colnames(Ylist[[1]]), paste0("col", seq_len(nc)))
	time_names <- .ae_default(names(Ylist), paste0("t", seq_len(Tt)))

	# a square unipartite network has one node set; rectangular inputs are left
	# for the later mode and dimension checks
	if (!bip && nr == nc) col_names <- row_names
	if (!is.null(panel$row_presence)) {
		dimnames(panel$row_presence) <- list(row_names, time_names)
	}
	if (!is.null(panel$col_presence)) {
		dimnames(panel$col_presence) <- list(col_names, time_names)
	}
	if (!bip && nr == nc && !is.null(panel$actor_presence)) {
		dimnames(panel$actor_presence) <- list(row_names, time_names)
	}
	# an actor is in a period when it has an observed cell there, whether the period leaves it out or
	# carries it as a row and column of NA; the periods' own actor sets stay for the outputs cut to them
	row_listed <- panel$row_presence
	col_listed <- panel$col_presence
	seen <- .ae_presence_observed(Ylist, !bip && nr == nc, row_listed, col_listed)
	panel$row_presence <- seen$row
	panel$col_presence <- seen$col
	if (!is.null(panel$actor_presence)) panel$actor_presence <- seen$row

	# Y to the canonical array with the unipartite diagonal blanked (.ae_prep_yarr())
	Yarr <- .ae_prep_yarr(Ylist, nr, nc, Tt, bip, row_names, col_names, time_names)

	# covariates to per-period lists, aligned to the actors of Y and checked (.ae_prep_covariates())
	cv <- .ae_prep_covariates(Xdyad, Xrow, Xcol, Ylist, longitudinal, Tt, nr, nc, row_names, col_names)
	Xdyad <- cv$Xdyad; Xrow <- cv$Xrow; Xcol <- cv$Xcol

	# covariate missingness: refuse covariates missing everywhere, otherwise mark
	# cells with a missing covariate unobserved and record actors left with no cell
	.ae_check_all_na_cov(Xdyad, Xrow, Xcol, longitudinal)
	# a symmetric fit has one effect per actor and a node covariate enters through both members
	# of a dyad: as in ame() and lame(), each distinct covariate of Xrow and Xcol is used once
	# (a refit of a fit saved before 1.4.3, which kept Xcol apart as W_col, keeps that layout)
	sym_node <- isTRUE(symmetric) && !bip && !(is.null(Xrow) && is.null(Xcol)) && isTRUE(sym_node_merge)
	row_source <- NULL
	if (sym_node) {
		sym_cov <- .lame_symmetric_node_covariates(Xrow, Xcol)
		pr <- if (is.null(Xrow)) 0L else ncol(as.matrix(Xrow[[1L]]))
		Xrow <- sym_cov$X
		Xcol <- NULL
		row_source <- rep(c("row", "col"), c(pr, ncol(as.matrix(Xrow[[1L]])) - pr))
	}
	# a symmetric fit needs symmetric dyadic covariates: fill a hole in one triangle
	# from the other and refuse a slice that stays asymmetric
	if (isTRUE(symmetric) && !bip && !is.null(Xdyad)) {
		slice_nms <- dimnames(Xdyad[[1L]])
		xs <- array(
			unlist(Xdyad, use.names = FALSE),
			c(dim(Xdyad[[1L]]), length(Xdyad)),
			dimnames = list(NULL, NULL, if (length(slice_nms) >= 3L) slice_nms[[3L]], time_names)
		)
		if (any(vapply(Xdyad, anyNA, logical(1L)))) {
			xs <- .lame_fill_symmetric_dyadic(xs)
			for (t in seq_along(Xdyad)) Xdyad[[t]][] <- xs[, , , t]
		}
		.lame_check_symmetric_xdyad(
			if (length(Xdyad) > 1L) xs else
				array(xs, dim(xs)[1:3], dimnames = dimnames(xs)[1:3])
		)
	}
	# cells with a missing covariate (.ae_prep_cov_na())
	cn <- .ae_prep_cov_na(Xdyad, Xrow, Xcol, Yarr, nr, nc, Tt, isTRUE(symmetric) && !bip, row_names, col_names, time_names)
	Yarr <- cn$Yarr; cov_na <- cn$cov_na

	des <- .ae_build_design(
		Xdyad,
		Xrow,
		Xcol,
		nr,
		nc,
		Tt,
		node_time_policy = node_time_policy,
		row_presence = panel$row_presence,
		col_presence = panel$col_presence,
		row_source = row_source,
		one_mode = !bip && nr == nc,
		seen = is.finite(Yarr),
		symmetric = isTRUE(symmetric) && !bip
	)
	des <- .ae_prep_name_design(des, sym_node, if (sym_node) sym_cov$stems, row_names, col_names, time_names)

	list(
		Yarr = Yarr,
		X = des$X,
		p_dyad = des$p_dyad,
		x_names_dyad = des$x_names_dyad,
		W_row = des$W_row,
		W_col = des$W_col,
		W_row_arr = des$W_row_arr,
		W_col_arr = des$W_col_arr,
		cov_na = cov_na,
		nr = nr,
		nc = nc,
		Tt = Tt,
		bip = bip,
		row_names = row_names,
		col_names = col_names,
		time_names = time_names,
		changing_composition = panel$changing_composition,
		row_listed = row_listed,
		col_listed = col_listed,
		row_presence = panel$row_presence,
		col_presence = panel$col_presence,
		actor_presence = panel$actor_presence
	)
}

# the actors of each period that have an observed cell in it, among those the period lists: a row
# or a column for a one-mode network (its diagonal is not a cell), the row or the column of a two-mode one
.ae_presence_observed <- function(Ylist, one_mode, row_listed, col_listed) {
	if (is.null(row_listed) || is.null(col_listed)) return(list(row = row_listed, col = col_listed))
	for (t in seq_along(Ylist)) {
		seen <- !is.na(as.matrix(Ylist[[t]]))
		if (one_mode) diag(seen) <- FALSE
		r <- rowSums(seen) > 0
		cc <- colSums(seen) > 0
		if (one_mode) r <- cc <- r | cc
		row_listed[, t] <- row_listed[, t] & r
		col_listed[, t] <- col_listed[, t] & cc
	}
	list(row = row_listed, col = col_listed)
}

# core estimator: iterative block coordinate descent

# exact solve of the two-way weighted additive normal equations
#   [ diag(cnt_row)  wsum         ] [a]   [base_rs]
#   [ wsum'          diag(cnt_col)] [b] = [base_cs]
# (symmetric: (diag(cnt_row) + wsum) a = base_rs, b = a), the fallback when
# Gauss-Seidel crawls under very unbalanced weights. the system has a one-
# dimensional gauge; the eigen pseudo-inverse gives the minimum-norm solution
.ae_additive_solve <- function(
	base_rs,
	base_cs,
	wsum,
	cnt_row,
	cnt_col,
	symmetric
) {
	# one solve with the solver below (the same system, decomposed for this right-hand side only)
	.ae_additive_exact_solver(wsum, cnt_row, cnt_col, symmetric)(base_rs, base_cs)
}

# Cholesky factor (one column effect pinned) for a direct start of the additive
# block, since the weights are fixed within a BCD fit. the solution is moved
# along the gauge (a_i + t, b_j - t) to keep the count-weighted column sum of the
# Gauss-Seidel recursion. returns NULL for a disconnected graph or a large,
# singular or ill-conditioned system, and the caller uses the plain recursion
.ae_additive_factor <- function(
	wsum,
	cnt_row,
	cnt_col,
	symmetric,
	max_dim = 2500L,
	min_rcond = 2e-4
) {
	rows <- which(cnt_row > 0)
	factor_ok <- function(K) {
		ch <- tryCatch(chol(K), error = .lame_halt_through(function(e) NULL))
		if (is.null(ch)) return(NULL)
		rc <- tryCatch(rcond(ch, triangular = TRUE), error = .lame_halt_through(function(e) 0))
		if (!is.finite(rc) || rc < min_rcond) return(NULL)
		ch
	}
	if (symmetric) {
		if (!length(rows) || length(rows) > max_dim) return(NULL)
		K <- wsum[rows, rows, drop = FALSE]
		diag(K) <- diag(K) + cnt_row[rows]
		ch <- factor_ok(K)
		if (is.null(ch)) return(NULL)
		return(list(ch = ch, rows = rows))
	}
	cols <- which(cnt_col > 0)
	if (!length(rows) || !length(cols) ||
			length(rows) + length(cols) - 1L > max_dim) return(NULL)
	pin <- cols[which.max(cnt_col[cols])]
	free <- cols[cols != pin]
	nrow_act <- length(rows); ncol_free <- length(free)
	K <- matrix(0, nrow_act + ncol_free, nrow_act + ncol_free)
	r_idx <- seq_len(nrow_act); c_idx <- nrow_act + seq_len(ncol_free)
	K[cbind(r_idx, r_idx)] <- cnt_row[rows]
	K[cbind(c_idx, c_idx)] <- cnt_col[free]
	if (ncol_free) {
		wf <- wsum[rows, free, drop = FALSE]
		K[r_idx, c_idx] <- wf
		K[c_idx, r_idx] <- t(wf)
	}
	ch <- factor_ok(K)
	if (is.null(ch)) return(NULL)
	list(ch = ch, rows = rows, free = free, cols = cols, cnt_act = cnt_col[cols])
}

# .ae_additive_solve with its eigendecomposition computed once per BCD fit
.ae_additive_exact_solver <- function(wsum, cnt_row, cnt_col, symmetric) {
	np <- length(cnt_row); nq <- length(cnt_col)
	if (symmetric) {
		K <- diag(x = cnt_row, nrow = np) + wsum
	} else {
		K <- matrix(0, np + nq, np + nq)
		K[seq_len(np), seq_len(np)] <- diag(x = cnt_row, nrow = np)
		K[np + seq_len(nq), np + seq_len(nq)] <- diag(x = cnt_col, nrow = nq)
		K[seq_len(np), np + seq_len(nq)] <- wsum
		K[np + seq_len(nq), seq_len(np)] <- t(wsum)
	}
	eg <- eigen((K + t(K)) / 2, symmetric = TRUE)
	thr <- max(abs(eg$values)) * sqrt(.Machine$double.eps)
	keep <- abs(eg$values) > thr
	Qk <- eg$vectors[, keep, drop = FALSE]
	lam <- eg$values[keep]
	function(base_rs, base_cs) {
		if (symmetric) {
			a <- as.vector(Qk %*% (crossprod(Qk, base_rs) / lam))
			a[cnt_row == 0] <- 0
			return(list(a = a, b = a))
		}
		sol <- as.vector(Qk %*% (crossprod(Qk, c(base_rs, base_cs)) / lam))
		a <- sol[seq_len(np)]; b <- sol[np + seq_len(nq)]
		a[cnt_row == 0] <- 0; b[cnt_col == 0] <- 0
		list(a = a, b = b)
	}
}
# max_iter and tol of a BCD fit, checked before they reach the low-level code
.ae_bcd_check_controls <- function(max_iter, tol) {
	if (length(max_iter) != 1L || !is.finite(max_iter) || max_iter < 1) {
		.lame_abort("{.arg max_iter} must be a single positive integer.")
	}
	if (length(tol) != 1L || !is.finite(tol) || tol <= 0) {
		.lame_abort("{.arg tol} must be a single positive number.")
	}
}

# observation weights of a BCD fit on the cells `mask` of an array of dimension `d`: unit by default, the
# family working weights under IRLS, zero where a cell is unobserved or its weight is not finite or negative
.ae_bcd_weights <- function(weights, mask, d) {
	Warr <- array(0, dim = d)
	if (is.null(weights)) {
		Warr[mask] <- 1
	} else {
		ww <- weights
		ww[!mask | !is.finite(ww)] <- 0
		ww[ww < 0] <- 0
		Warr <- ww
	}
	Warr
}

# the starting state of a BCD fit: the warm start `init` where it gives a value of the right length, zero
# otherwise. returns list(mu, beta, a, b, U, V, L, Omat)
.ae_bcd_start <- function(init, p, nr, nc, R, symmetric) {
	mu <- .ae_default(init$mu, 0)
	beta <- .ae_default(init$beta, rep(0, p))
	if (length(beta) != p) beta <- rep(0, p)
	a <- .ae_default(init$a, rep(0, nr))
	b <- .ae_default(init$b, rep(0, nc))
	if (length(a) != nr) a <- rep(0, nr)
	if (length(b) != nc) b <- rep(0, nc)
	U <- init$U; V <- init[["V"]]; L <- init$L
	Omat <- .fast_init_product(U, V, L, R, symmetric, nr, nc)
	list(mu = mu, beta = beta, a = a, b = b, U = U, V = V, L = L, Omat = Omat)
}

# the refusal of an exactly rank-deficient pooled regression design of a BCD fit, naming the aliased columns:
# the shared refusal of ame() and lame() (R/design_rank.R), intercept first, or this one when that check
# passes at its own tolerance
.ae_bcd_refuse_rank <- function(X, Z, mask, xtx, p, nr, nc, Tt) {
	cn <- c(
		"intercept",
		if (length(dimnames(X)) >= 3L && length(dimnames(X)[[3L]]) == p) dimnames(X)[[3L]] else if (p > 0L) .lame_default_cov_names(p, "dyad")
	)
	# the shared refusal of ame() and lame() (R/design_rank.R), intercept first
	xlist <- lapply(seq_len(Tt), function(t) {
		xt <- array(1, c(nr, nc, p + 1L), dimnames = list(NULL, NULL, cn))
		if (p > 0L) xt[, , seq_len(p) + 1L] <- X[, , , t]
		xt
	})
	yobs <- Z; yobs[!mask] <- NA_real_
	.lame_check_design_rank(xlist, yobs)
	# fallback refusal when that check passes at its own tolerance
	qx <- qr(xtx / max(diag(xtx), 1e-300), tol = 1e-10)
	aliased <- .ae_orient_user_names(cn[qx$pivot[-seq_len(qx$rank)]])
	# the solver's own count of directions found one fewer than this factorisation: the column it leans on least
	if (!length(aliased)) aliased <- .ae_orient_user_names(cn[which.min(abs(diag(qr.R(qx)))[order(qx$pivot)])])
	.lame_abort(
		c(
			"The regression design (intercept + dyadic covariates) is exactly rank-deficient.",
			"x" = "Aliased column{?s}: {.val {aliased}}.",
			"i" = "Drop a constant covariate (the intercept already covers it) or one covariate of each linearly dependent set; a design that is only nearly collinear is fitted."
		),
		class = "lame_design_rank"
	)
}

# the factor block of one BCD sweep: the weighted low-rank fit of the mean residual `Rbar` by
# `lowrank_method` without `uv_prior`, and with it the penalised MAP update (the sender scale held at 1 on
# the transposed table when uv_prior$fixed_side is "sender"). returns the update with the factor prior
# scales sig2_u and sig2_v it ends at (unchanged without `uv_prior`)
.ae_bcd_factor_update <- function(Omat, Rbar, wsum, obs_dyad, off_dyad, R, symmetric, lowrank_method, unit_rules,
		uv_prior, ab_prior, U, V, sig2_u, sig2_v) {
	if (is.null(uv_prior)) {
		# normal least squares measures low-rank tolerances in the response's units
		lr <- .ae_lowrank_update(
			Omat,
			Rbar,
			wsum,
			obs_dyad,
			R,
			symmetric,
			lowrank_method,
			rel = unit_rules
		)
	} else if (identical(uv_prior$fixed_side, "sender")) {
		# the sender scale is held at 1: the update with the receiver scale held, on the
		# transposed table with the factors exchanged
		lr <- .ae_lowrank_update_pen(
			t(Omat),
			t(Rbar),
			t(wsum),
			t(obs_dyad),
			R,
			symmetric,
			V,
			U,
			sig2_v,
			sig2_u,
			uv_prior$suv0,
			uv_prior$kappa0,
			off = which(!t(obs_dyad)),
			second_moment = !is.null(ab_prior),
			cfloor = if (!is.null(ab_prior) && identical(ab_prior$family, "normal")) 0 else 1,
			fixed_receiver = TRUE,
			unit = uv_prior$unit
		)
		lr <- list(U = lr[["V"]], V = lr$U, L = lr$L, Omat = t(lr$Omat), sig2_u = lr$sig2_v, sig2_v = lr$sig2_u)
		sig2_u <- lr$sig2_u; sig2_v <- lr$sig2_v
	} else {
		lr <- .ae_lowrank_update_pen(
			Omat,
			Rbar,
			wsum,
			obs_dyad,
			R,
			symmetric,
			U,
			V,
			sig2_u,
			sig2_v,
			uv_prior$suv0,
			uv_prior$kappa0,
			off = off_dyad,
			second_moment = !is.null(ab_prior),
			cfloor = if (!is.null(ab_prior) && identical(ab_prior$family, "normal")) 0 else 1,
			fixed_receiver = identical(uv_prior$fixed_side, "receiver"),
			unit = if (is.null(uv_prior$unit)) 1 else uv_prior$unit
		)
		sig2_u <- lr$sig2_u; sig2_v <- lr$sig2_v
	}
	lr$sig2_u <- sig2_u
	lr$sig2_v <- sig2_v
	lr
}

# Z        : n_row x n_col x t Gaussian working response (NA = unobserved)
# X        : n_row x n_col x p x t design array
# uv_prior : NULL (unpenalized factors), or list(suv0, kappa0, sig2_u, sig2_v,
#            fixed_side, unit) for the penalized MAP factor block with EM-updated
#            scales (IRLS); fixed_side "receiver" or "sender" holds that side's scale
#            at 1 and the other side's factors carry the unit `unit`
# ab_prior : NULL (unpenalized additive effects), or the EB actor-effect prior
#            (the empirical-Bayes fit): regression and additive blocks are solved
#            jointly and Sab is updated by EM across calls
# returns  : list(mu, beta, a, b, u, v, l, omat, sig2_u, sig2_v, sse,
#                 iterations, converged, dev_history)
# the sweeps use only sums over time and cells, formed once by ae_bcd_stats_cpp
.ae_bcd_fit <- function(
	Z,
	X,
	R,
	symmetric,
	max_iter,
	tol,
	init = NULL,
	lowrank_method = "mm",
	weights = NULL,
	linear_solver = "eigen",
	uv_prior = NULL,
	certify = FALSE,
	ab_prior = NULL,
	unit_rules = FALSE
) {

	# validate tol and max_iter before they reach the low-level code
	.ae_bcd_check_controls(max_iter, tol)

	d <- dim(Z)
	nr <- d[1]; nc <- d[2]; Tt <- d[3]
	p <- dim(X)[3]

	mask <- is.finite(Z)
	if (!any(mask)) {
		.lame_abort(c(
			"No observed cells: the working response is entirely missing.",
			"i" = "Check that {.arg Y} has observed (non-NA, off-diagonal) entries."
		))
	}
	Zf <- Z; Zf[!mask] <- 0

	# observation weights: unit by default, family working weights under IRLS
	Warr <- .ae_bcd_weights(weights, mask, d)
	# weighted observed-cell total per dyad
	wsum <- rowSums(Warr, dims = 2L)
	cnt_row <- rowSums(wsum)
	cnt_col <- colSums(wsum)

	# initialization, warm started when supplied
	st0 <- .ae_bcd_start(init, p, nr, nc, R, symmetric)
	mu <- st0$mu; beta <- st0$beta; a <- st0$a; b <- st0$b; U <- st0$U; V <- st0$V; L <- st0$L; Omat <- st0$Omat
	# EM-updated factor prior scales, carried across IRLS calls
	sig2_u <- uv_prior$sig2_u
	sig2_v <- uv_prior$sig2_v

	pa <- p + 1L
	# sums of the fixed data over time and cells:
	# sz  : sum_t w z                      (n_row x n_col)
	# gm  : sum_t w [1, x_1, ..., x_p]     (n_row * n_col x (p + 1)); first column wsum
	# xtz : X'W z over all cells, with X = [1, x_1, ..., x_p]
	# zz  : sum w z^2 ;  xtx : X'W X
	# gr, gc, szr, szc : row and column totals of gm and sz (all a rank-0 sweep needs)
	# unobserved cells have zero weight
	st <- ae_bcd_stats_cpp(Warr, Zf, X, nr, nc, Tt, p, .ae_threads())
	sz <- st$sz; gm <- st$gm; xtz <- st$xtz; zz <- st$zz; xtx <- st$xtx
	gr <- st$gr; gc <- st$gc; szr <- st$szr; szc <- st$szc

	# regression-block solver for [intercept | dyadic covariates], factored once
	# because the design and mask are fixed across sweeps
	lin <- .ae_linsolver(linear_solver, X, mask, Warr, p, XtX = xtx)
	# refuse an exactly rank-deficient pooled design, naming the aliased columns
	if (lin$rank_deficient) .ae_bcd_refuse_rank(X, Z, mask, xtx, p, nr, nc, Tt)

	# EB actor-effect prior: normal equations of the stacked linear parameters,
	# the sums the Laplace correction needs, and the EM state of Sab
	eb_ctx <- NULL
	sab <- gamma <- eb_kd <- hpg <- NULL
	sab_change <- 0
	if (!is.null(ab_prior)) {
		eb_ctx <- .ae_eb_context(ab_prior, st, wsum, p)
		sab <- ab_prior$sab
		gamma <- ab_prior$gamma
		if (!is.null(ab_prior$hprime)) {
			hpg <- .ae_eb_hprime_sums(ab_prior$hprime, X, nr, nc, Tt, p)
		}
	}

	# weighted residual sum of squares from the cells, used for the final value and
	# when the sums-based form would lose digits
	sse_arrays <- function(mu, beta, cmat) {
		ae_bcd_sse_exact_cpp(Warr, Zf, X, nr, nc, Tt, p, mu, beta, cmat)
	}

	obs_dyad <- wsum > 0
	off_dyad <- which(!obs_dyad)
	# floor of the relative change in sse, so a perfect fit does not divide by zero;
	# on the response's own scale for a normal least-squares fit, 0.1 otherwise
	sse_floor <- if (unit_rules) 0.1 * zz / max(sum(wsum), 1) else 0.1
	sse_old <- Inf
	coef_mb_old <- rep(Inf, pa)
	dev_history <- numeric(0)
	converged <- FALSE
	add_converged <- TRUE # whether the final additive solve converged
	iter <- 0L
	# direct additive-block solver, factored once the fit has run long enough to repay it
	add_direct <- NULL
	add_direct_tried <- FALSE
	add_exact <- NULL # exact re-solve of the additive block, built if needed

	for (iter in seq_len(max_iter)) {

		if (!is.null(eb_ctx)) {
			# EB path: intercept, coefficients and penalized actor
			# effects are solved jointly, then Sab is updated by EM; the penalty fixes the
			# level of the effects, so there is no centering
			stp <- .ae_eb_step(eb_ctx, ab_prior, if (R > 0L) Omat, st, sab, hpg)
			coef_mb <- stp$theta
			coef_delta <- max(abs(coef_mb - coef_mb_old))
			coef_mb_old <- coef_mb
			mu <- coef_mb[1]
			beta <- coef_mb[-1]
			a <- stp$a; b <- stp$b; gamma <- stp$gamma
			eb_kd <- stp$kd
			sab_change <- max(
				abs(log(diag(stp$sab_new) / diag(sab))),
				if (identical(ab_prior$kind, "directed"))
					abs(stp$sab_new[1, 2] - sab[1, 2]) / sqrt(prod(diag(sab))) else 0
			)
			sab <- stp$sab_new
			add_converged <- TRUE
			coef_fit <- coef_mb
			dmu <- 0
			if (R > 0L) rs <- list(phi = matrix(gm %*% coef_mb, nr, nc))
		} else {
			# intercept and regression coefficients by joint weighted least squares, so a
			# constant covariate shows as collinear with the intercept; the solver maps the
			# dyad-level sums to (mu, beta)
			coef_mb <- if (is.null(lin$solve_xty)) {
				lin$solve(Zf - c(outer(a, b, "+") + Omat)) # broadcast over t
			} else if (R == 0L) {
				lin$solve_xty(xtz - as.vector(crossprod(gr, a) + crossprod(gc, b)))
			} else {
				lin$solve_xty(xtz - ae_bcd_gtc_cpp(a, b, Omat, gm))
			}
			# change in the gauge-invariant (mu, beta), a second convergence signal
			coef_delta <- max(abs(coef_mb - coef_mb_old))
			coef_mb_old <- coef_mb
			mu <- coef_mb[1]
			beta <- coef_mb[-1]

			# additive sender and receiver effects: row and column totals of the weighted
			# residual without a and b, sz - gm [mu, beta] - wsum * o
			if (R == 0L) {
				base_rs <- szr - as.vector(gr %*% coef_mb)
				base_cs <- szc - as.vector(gc %*% coef_mb)
			} else {
				rs <- ae_bcd_rs_cpp(coef_mb, gm, sz, wsum, Omat)
				base_rs <- rs$base_rs
				base_cs <- rs$base_cs
			}
			# Gauss-Seidel sweeps over observed cells to the exact additive minimizer
			# (single-vector recursion when symmetric), started after a few sweeps from the
			# direct solution of the factored system
			if (!add_direct_tried && iter > 8L) {
				add_direct_tried <- TRUE
				add_direct <- .ae_additive_factor(wsum, cnt_row, cnt_col, symmetric)
			}
			add <- ae_additive_cpp(
				wsum,
				base_rs,
				base_cs,
				a,
				b,
				cnt_row,
				cnt_col,
				symmetric,
				add_direct
			)
			a <- add$a; b <- add$b
			add_scale <- add$scale
			add_resid <- add$resid
			# fall back to an exact direct solve when Gauss-Seidel crawls under very
			# unbalanced weights
			if (add_resid > 1e-6 * add_scale) {
				if (is.null(add_exact)) {
					add_exact <- .ae_additive_exact_solver(
						wsum,
						cnt_row,
						cnt_col,
						symmetric
					)
				}
				adir <- add_exact(base_rs, base_cs)
				a <- adir$a; b <- adir$b
				add_resid <- ae_additive_resid_cpp(
					wsum,
					base_rs,
					base_cs,
					a,
					b,
					cnt_row,
					cnt_col
				)
			}
			# stop when the normal-equation residual stays above tolerance after the exact solve
			if (!isTRUE(add_resid <= 1e-6 * add_scale)) {
				.lame_abort(
					c(
						"The additive sender and receiver effects could not be solved exactly.",
						"x" = "The residual of their normal equations after the exact solve was {signif(add_resid, 3)} against a tolerance of {signif(1e-6 * add_scale, 3)}.",
						"i" = "The observed-dyad weights make the system numerically singular beyond what its pseudo-inverse resolves; check for actors whose cells carry (nearly) no weight."
					),
					class = "lame_als_numerical"
				)
			}
			add_converged <- TRUE
			# sum-to-zero effects, with their means folded into mu
			mean_a <- mean(a); mean_b <- mean(b)
			mu <- mu + mean_a + mean_b
			a <- a - mean_a
			b <- b - mean_b
			coef_fit <- c(mu, beta)
			dmu <- mu - coef_mb[1] # the grand mean folded into the intercept
		}

		# multiplicative factors: minimize the weighted low-rank objective
		#   sum_ij c_ij (rbar_ij - o_ij)^2 ,  rank(o) <= r,
		# with c_ij = wsum[i,j] and rbar the weighted mean residual per dyad. without
		# `uv_prior` the solver is `lowrank_method` ("mm" or "als"/"hybrid"); with it
		# (IRLS) the block solves the penalized MAP problem, since the unpenalized
		# rank-r MLE diverges under quasi-separation (see ame_als_lowrank.R)
		if (R > 0) {
			Rbar <- ae_bcd_rbar_cpp(a, b, rs$phi, dmu, sz, wsum)
			# EB: remove the Laplace cell correction from the factor target
			if (!is.null(eb_kd)) Rbar[obs_dyad] <- Rbar[obs_dyad] - eb_kd[obs_dyad] / wsum[obs_dyad]
			lr <- .ae_bcd_factor_update(Omat, Rbar, wsum, obs_dyad, off_dyad, R, symmetric, lowrank_method, unit_rules,
				uv_prior, ab_prior, U, V, sig2_u, sig2_v)
			sig2_u <- lr$sig2_u; sig2_v <- lr$sig2_v
			U <- lr$U; V <- lr[["V"]]; L <- lr$L; Omat <- lr$Omat
		}

		# convergence on the relative change in weighted sse, expanded as
		#   zz - 2 theta'xtz + theta'X'WX theta - 2 c'(sz - gm theta) + c'(wsum * c)
		# with c = a_i + b_j + o_ij; the arrays are used when that loses digits
		cross <- if (R == 0L) {
			# c = a_i + b_j: both sums reduce to row and column totals
			c(
				sum(a * (szr - as.vector(gr %*% coef_fit))) +
					sum(b * (szc - as.vector(gc %*% coef_fit))),
				sum(cnt_row * a * a) + 2 * sum(a * as.vector(wsum %*% b)) +
					sum(cnt_col * b * b)
			)
		} else {
			ae_bcd_sse_cpp(a, b, Omat, rs$phi, dmu, sz, wsum)
		}
		sse <- zz - 2 * sum(coef_fit * xtz) +
			sum(coef_fit * (xtx %*% coef_fit)) - 2 * cross[1] + cross[2]
		if (!is.finite(sse) || sse < 1e-4 * zz) {
			sse <- sse_arrays(mu, beta, outer(a, b, "+") + Omat)
		}
		dev_history <- c(dev_history, sse)
		# from the second sweep, converge on an sse plateau with stable (mu, beta), so
		# a flat-sse saddle with drifting coefficients does not stop the fit
		coef_stable <- coef_delta <= tol * 100 * (max(abs(coef_mb)) + 1e-8)
		if (iter > 1L && is.finite(sse) && coef_stable &&
				abs(sse_old - sse) / (abs(sse_old) + sse_floor) < tol) {
			converged <- TRUE
			sse_old <- sse
			break
		}
		sse_old <- sse
	}

	# reported objective: the final sse from the arrays
	sse_old <- sse_arrays(mu, beta, outer(a, b, "+") + Omat)
	dev_history[length(dev_history)] <- sse_old

	out <- list(
		mu = mu,
		beta = beta,
		a = a,
		b = b,
		U = U,
		V = V,
		L = L,
		Omat = Omat,
		sig2_u = sig2_u,
		sig2_v = sig2_v,
		sse = sse_old,
		iterations = iter,
		converged = converged,
		add_converged = add_converged,
		dev_history = dev_history
	)
	if (!is.null(ab_prior)) {
		out$sab <- sab; out$gamma <- gamma; out$sab_change <- sab_change
	}
	# certificate for the unweighted, unpenalized objective only
	if (isTRUE(certify)) {
		if (!is.null(weights) || !is.null(uv_prior)) {
			.lame_abort("The Gaussian convergence certificate requires an unweighted, unpenalized fit.")
		}
		out <- .ae_gaussian_certify(out, Z, X, R, symmetric, max_iter, tol)
	}
	out
}

# mean-model degrees of freedom: regression block, gauged additive effects and
# the rank-r factor manifold; used for the df-corrected residual variance and
# by the bootstrap
.ae_df_mean <- function(p_dyad, n_row_active, n_col_active, R, symmetric) {
	df_reg <- p_dyad + 1L
	df_add <- if (symmetric) {
		max(n_row_active - 1L, 0L)
	} else {
		max(n_row_active - 1L, 0L) + max(n_col_active - 1L, 0L)
	}
	df_mult <- if (R > 0L) {
		if (symmetric) {
			R * n_row_active - R * (R + 1L) %/% 2L
		} else {
			R * (n_row_active + n_col_active - R)
		}
	} else {
		0L
	}
	df_reg + df_add + df_mult
}

# reported variance components: noise-corrected additive variances and the
# latent-scale error variance of a Poisson IRLS fit

# centered trace of a sampling covariance, trace(P S P) / (n - 1) with
# P = I - 11'/n: the excess that var() of centered estimates carries
.ae_centered_trace <- function(S) {
	n <- nrow(S)
	if (n < 2L) return(NA_real_)
	(sum(diag(S)) - sum(S) / n) / (n - 1L)
}

# inverse of an additive-block matrix that is singular in the gauge directions;
# `null_vec` spans the a_i + d / b_j - d shift, whose projector stabilizes the
# solve without changing the centered trace. a Cholesky factor with pivots
# spread beyond the eigenvalue cutoff (a disconnected graph) is refused and the
# minimum-norm pseudo-inverse used instead
.ae_gauge_inverse <- function(K, null_vec = NULL) {
	n <- nrow(K)
	scale <- mean(diag(K))
	if (!is.finite(scale) || scale <= 0) return(NULL)
	Kg <- K
	if (!is.null(null_vec)) {
		Kg <- Kg + (scale / n) * tcrossprod(null_vec)
	}
	ch <- tryCatch(chol(Kg), error = .lame_halt_through(function(e) NULL))
	if (!is.null(ch)) {
		pivot <- diag(ch)^2
		if (all(is.finite(pivot)) && min(pivot) > 1e-10 * max(pivot)) {
			return(chol2inv(ch))
		}
	}
	# minimum-norm pseudo-inverse, the gauge of the reported a, b
	eg <- tryCatch(eigen(Kg, symmetric = TRUE), error = .lame_halt_through(function(e) .lame_abort(
		c('The additive-effect information of the ALS fit could not be decomposed.', 'x' = '{conditionMessage(e)}'),
		class = 'lame_als_numerical',
		call = NULL
	)))
	keep <- eg$values > 1e-10 * max(eg$values)
	if (!any(keep)) return(NULL)
	eg$vectors[, keep, drop = FALSE] %*%
		(t(eg$vectors[, keep, drop = FALSE]) / eg$values[keep])
}

# first-order sampling variance of the estimated additive effects, removed from
# var(a) and var(b) to report va and vb. the additive normal equations have
#   K = [[diag(rowsums(w)), w], [w', diag(colsums(w))]]   (a_i + b_j)
#   K = diag(rowsums(w)) + w                              (symmetric a_i + a_j)
# with w the pooled observed-cell weights, so the excess is the centered trace
# of ve * K^+, conditional on the other blocks. a directed or bipartite K is
# factored by blocks (.ae_gauge_traces()); the dense pseudo-inverse is used
# where that factor fails the test of .ae_gauge_inverse(), and above `max_dim`
# actors there (and for an undirected K) the diagonal approximation
# ve * mean(1 / rowsums(w))
.ae_effect_noise_var <- function(
	mask,
	Wobs,
	ve,
	symmetric,
	active_row,
	active_col,
	max_dim = 2000L
) {
	out <- list(va = NA_real_, vb = NA_real_)
	if (!is.finite(ve) || ve <= 0) return(out)
	d <- dim(mask)
	if (is.null(d) || length(d) != 3L) return(out)
	nr <- d[1L]; nc <- d[2L]; Tt <- d[3L]
	W <- matrix(0, nr, nc)
	for (t in seq_len(Tt)) {
		wt <- if (is.null(Wobs)) matrix(1, nr, nc) else matrix(Wobs[, , t], nr, nc)
		wt[!mask[, , t]] <- 0
		wt[!is.finite(wt)] <- 0
		W <- W + wt
	}
	ia <- which(active_row == 1)
	ib <- which(active_col == 1)
	diag_only <- function(w_tot) {
		w_tot <- w_tot[w_tot > 0]
		if (length(w_tot) < 2L) return(NA_real_)
		ve * mean(1 / w_tot)
	}
	if (symmetric) {
		if (length(ia) < 2L) return(out)
		Ws <- W[ia, ia, drop = FALSE]
		rs <- rowSums(Ws)
		if (length(ia) > max_dim) {
			out$va <- diag_only(rs)
			return(out)
		}
		K <- diag(rs, nrow = length(ia)) + Ws
		S <- .ae_gauge_inverse(K)
		if (is.null(S)) return(out)
		out$va <- ve * .ae_centered_trace(S)
		return(out)
	}
	if (length(ia) < 2L && length(ib) < 2L) return(out)
	Wab <- W[ia, ib, drop = FALSE]
	na <- length(ia); nb <- length(ib)
	rs <- rowSums(Wab); cs <- colSums(Wab)
	centred <- function(tr, n) if (n < 2L) NA_real_ else (tr[["trace"]] - tr[["sum"]] / n) / (n - 1L)
	tr <- .ae_gauge_traces(rs, cs, Wab)
	if (!is.null(tr)) {
		if (na > 1L) out$va <- ve * centred(tr$a, na)
		if (nb > 1L) out$vb <- ve * centred(tr$b, nb)
		return(out)
	}
	if (na + nb > max_dim) {
		out$va <- if (na > 1L) diag_only(rs) else NA_real_
		out$vb <- if (nb > 1L) diag_only(cs) else NA_real_
		return(out)
	}
	K <- rbind(
		cbind(diag(rs, nrow = na), Wab),
		cbind(t(Wab), diag(cs, nrow = nb))
	)
	S <- .ae_gauge_inverse(K, null_vec = c(rep(1, na), rep(-1, nb)))
	if (is.null(S)) return(out)
	if (na > 1L) out$va <- ve * .ae_centered_trace(S[seq_len(na), seq_len(na), drop = FALSE])
	if (nb > 1L) out$vb <- ve * .ae_centered_trace(S[na + seq_len(nb), na + seq_len(nb), drop = FALSE])
	out
}

# the trace and the sum of the entries of the row and column blocks of Kg^-1, Kg = K + c v v' the
# matrix of .ae_gauge_inverse() for K = [diag(rs), W; W', diag(cs)] and v = (1, -1), c = mean(diag(K)) / n.
# the larger side (the rows when equal) is eliminated first: its block diag(d1) + c 11' has the
# inverse diag(u) - u u' / (1 / c + sum(u)), u = 1 / d1, and leaves the Schur complement S2 of the other
# side. NULL when the pivots of Kg in its own order (rows, then columns) fail the test of
# .ae_gauge_inverse()
.ae_gauge_traces <- function(rs, cs, W) {
	na <- length(rs); nb <- length(cs)
	n <- na + nb
	scale <- mean(c(rs, cs))
	if (!is.finite(scale) || scale <= 0 || !na || !nb) return(NULL)
	cc <- scale / n
	rows <- na >= nb
	d1 <- if (rows) rs else cs
	d2 <- if (rows) cs else rs
	B <- (if (rows) W else t(W)) - cc
	if (!all(is.finite(d1)) || any(d1 <= 0)) return(NULL)
	u <- 1 / d1
	den <- 1 / cc + sum(u)
	# G = A^-1 B, A = diag(d1) + c 11'
	G <- u * B - outer(u, colSums(u * B)) / den
	S2 <- diag(d2, length(d2)) + cc - crossprod(B, G)
	L2 <- tryCatch(chol((S2 + t(S2)) / 2), error = .lame_halt_through(function(e) NULL))
	if (is.null(L2)) return(NULL)
	# the pivots: the rows (diag(rs) + c 11'), then the columns given them
	p_a <- ae_dlr_pivots_cpp(rs, matrix(1, 1L, na), matrix(cc))
	p_b <- if (rows) diag(L2)^2 else {
		ua <- 1 / rs
		Ai <- -(diag(ua, na) - tcrossprod(ua) / (1 / cc + sum(ua)))
		P0 <- matrix(0, na + 1L, na + 1L)
		P0[seq_len(na), seq_len(na)] <- Ai
		P0[na + 1L, na + 1L] <- cc
		ae_dlr_pivots_cpp(cs, rbind(W - cc, rep(1, nb)), P0)
	}
	p <- c(p_a, p_b)
	if (!(all(is.finite(p)) && min(p) > 1e-10 * max(p))) return(NULL)
	S2i <- chol2inv(L2)
	g1 <- colSums(G)
	t1 <- list(
		trace = sum(u) - sum(u^2) / den + sum((G %*% S2i) * G),
		sum = sum(u) - sum(u)^2 / den + sum(g1 * as.vector(S2i %*% g1))
	)
	t2 <- list(trace = sum(diag(S2i)), sum = sum(S2i))
	if (rows) list(a = t1, b = t2) else list(a = t2, b = t1)
}

# lag-k cross-actor covariance profile of a per-period path matrix (actors by
# periods), over actors present in both periods
.ae_path_lag_profile <- function(M, presence = NULL) {
	Tt <- ncol(M)
	if (is.null(presence) || !all(dim(presence) == dim(M))) {
		presence <- matrix(TRUE, nrow(M), Tt)
	}
	S <- matrix(NA_real_, Tt, Tt)
	for (s in seq_len(Tt)) for (t in s:Tt) {
		ok <- presence[, s] & presence[, t] & is.finite(M[, s]) & is.finite(M[, t])
		if (sum(ok) > 2L) {
			v <- stats::cov(M[ok, s], M[ok, t])
			S[s, t] <- v
			S[t, s] <- v
		}
	}
	g <- rep(NA_real_, Tt)
	cnt <- rep(0L, Tt)
	for (k in seq_len(Tt) - 1L) {
		idx <- cbind(seq_len(Tt - k), seq_len(Tt - k) + k)
		v <- S[idx]
		v <- v[is.finite(v)]
		if (length(v)) {
			g[k + 1L] <- mean(v)
			cnt[k + 1L] <- length(v)
		}
	}
	list(g = g, cnt = cnt)
}

# AR(1) persistence of within-actor variation from the decay of successive lag
# differences, g_k - g_(k+1) = tau2 rho^k (1 - rho), which do not involve the
# level; clipped away from the boundary, where the level is unstable
.ae_path_decay_rho <- function(profiles, lower = 0.05, upper = 0.85) {
	num <- 0; den <- 0
	for (pf in profiles) {
		g <- pf$g
		g <- g[-1L] # lag 0 carries the white noise
		g <- g[is.finite(g)]
		if (length(g) < 3L) next
		dd <- -diff(g)
		num <- num + sum(dd[-1L])
		den <- den + sum(dd[-length(dd)])
	}
	if (!is.finite(num) || !is.finite(den) || den <= 0) return(NA_real_)
	min(max(num / den, lower), upper)
}

# level variance of a fitted additive path: the intercept of a count-weighted
# regression of lag-k covariances (k >= 1) on rho^k under
#   cov(a_.s, a_.t) = va + tau2 rho^|s-t|   for s != t,
# which nets out estimation noise; with two periods the lag-1 covariance is returned
.ae_path_level_var <- function(profile, rho) {
	g <- profile$g; cnt <- profile$cnt
	Tt <- length(g)
	ks <- seq_len(Tt - 1L)
	ok <- is.finite(g[ks + 1L]) & cnt[ks + 1L] > 0L
	ks <- ks[ok]
	if (!length(ks)) return(list(va = NA_real_, tau2 = NA_real_, rho = rho))
	gk <- g[ks + 1L]; w <- cnt[ks + 1L]
	if (length(ks) < 2L || !is.finite(rho)) {
		return(list(va = max(sum(w * gk) / sum(w), 0), tau2 = NA_real_, rho = rho))
	}
	D <- cbind(1, rho^ks)
	WD <- D * w
	sol <- tryCatch(
		solve(crossprod(D, WD), crossprod(WD, gk)),
		error = .lame_halt_through(function(e) NULL)
	)
	if (is.null(sol) || anyNA(sol)) {
		.ae_note_fallback("path_level_var_pooled")
		return(list(va = max(sum(w * gk) / sum(w), 0), tau2 = NA_real_, rho = rho))
	}
	if (sol[2L] < 0) { # tau2 >= 0: a flat profile is all level
		return(list(va = max(sum(w * gk) / sum(w), 0), tau2 = 0, rho = rho))
	}
	list(va = max(sol[1L], 0), tau2 = sol[2L], rho = rho)
}

# latent-scale error variance of a Poisson IRLS fit: the lognormal-Poisson
# model has var[y] = mu + (exp(ve) - 1) mu^2, so ve is the root in
# phi = exp(ve) - 1 of the pearson identity
#   sum (y - mu)^2 / (mu + phi mu^2) = n_obs - df
.ae_pois_latent_var <- function(Yarr, EZ, mask, df_mean) {
	y <- as.vector(Yarr)
	eta <- unlist(EZ, use.names = FALSE)
	ok <- as.vector(mask) & is.finite(y) & is.finite(eta)
	y <- y[ok]
	eta <- eta[ok]
	n_obs <- length(y)
	if (n_obs < 3L) return(NA_real_)
	target <- log(max(n_obs - df_mean, 1))
	# work on the log scale so large means neither cap the rate nor overflow
	log_residual <- eta
	positive <- y > 0
	log_y <- log(y[positive])
	log_residual[positive] <- pmax(log_y, eta[positive]) +
		log(-expm1(-abs(log_y - eta[positive])))
	pearson <- function(variance) {
		log_phi <- if (variance == 0) -Inf else if (variance > 50) variance else log(expm1(variance))
		other <- log_phi + 2 * eta
		largest <- pmax(eta, other)
		log_denominator <- largest + log1p(exp(-abs(eta - other)))
		terms <- 2 * log_residual - log_denominator
		peak <- max(terms)
		if (peak == -Inf) return(-Inf)
		peak + log(sum(exp(terms - peak))) - target
	}
	if (pearson(0) <= 0) return(0)
	hi <- 1
	while (pearson(hi) > 0) {
		hi <- 2 * hi
		if (!is.finite(hi)) return(NA_real_)
	}
	# pearson(0) > 0 >= pearson(hi) brackets the root
	root <- stats::uniroot(pearson, c(0, hi), tol = 1e-10)$root
	if (is.finite(root)) max(root, 0) else NA_real_
}

# assemble the fitted-model object from a BCD solution
# Wobs: final IRLS weights (NULL = unit), for the working-scale dispersion
# estimate_rho: FALSE skips the reciprocity estimate (multistart summaries)
.ae_assemble <- function(
	fit,
	prep,
	family,
	mode,
	symmetric,
	R,
	longitudinal,
	call,
	Zwork = NULL,
	link = NULL,
	Wobs = NULL,
	estimate_rho = TRUE
) {

	nr <- prep$nr; nc <- prep$nc; Tt <- prep$Tt
	# an EB fit keeps its penalized optimum: no re-gauging, node coefficients from the joint solve
	eb <- !is.null(fit$sab)
	# `Zwork`, the final IRLS working response, overrides the one-shot transform
	Z <- if (is.null(Zwork)) .ae_working_response(prep$Yarr, family) else Zwork
	# symmetrize the working response as the symmetric fit does
	if (symmetric) for (t in seq_len(Tt)) {
		Z[, , t] <- .ae_symmetrize(Z[, , t])
	}
	mask <- is.finite(Z)

	mu <- fit$mu
	beta_dyad <- fit$beta # dyadic-covariate coefficients
	a_raw <- fit$a; b_raw <- fit$b # raw additive effects (absorb node structure)
	if (length(beta_dyad) > 0) names(beta_dyad) <- prep$x_names_dyad

	U <- fit$U; V <- fit[["V"]]; L <- fit$L
	Omat <- fit$Omat

	# gauge: double-center the product o and fold its row means into a, column
	# means into b and grand mean into mu, which leaves EZ unchanged and makes
	# a, b, u, v unique whichever BCD fixed point was reached
	if (R > 0 && !is.null(Omat) && !eb) {
		g <- .ae_asm_regauge(Omat, mu, a_raw, b_raw, R, symmetric, nr, nc)
		Omat <- g$Omat; mu <- g$mu; a_raw <- g$a_raw; b_raw <- g$b_raw; U <- g$U; V <- g$V; L <- g$L
	}
	U <- .fast_uv_dimnames(U, prep$row_names)
	V <- .fast_uv_dimnames(V, prep$col_names)

	# active actors (with observed dyads, symmetrized when undirected) and the
	# per-component additive gauge
	obs_count <- apply(!is.na(prep$Yarr), c(1, 2), sum)
	if (symmetric) obs_count <- obs_count + t(obs_count)
	cnt_row <- rowSums(obs_count); cnt_col <- colSums(obs_count)
	active_row <- as.numeric(cnt_row > 0)
	active_col <- as.numeric(cnt_col > 0)
	# pin each component's free shift of a directed fit (.ae_component_gauge)
	if (!symmetric && !eb) {
		comp <- .ae_components(obs_count, prep$bip)
		if (comp$n > 1L) {
			cg <- .ae_component_gauge(a_raw, b_raw, comp, cnt_row, cnt_col)
			a_raw <- cg$a; b_raw <- cg$b
		}
	}

	# linear predictor on the link scale from the raw additive effects (.ae_asm_predictor())
	lp <- .ae_asm_predictor(Z, mask, prep, mu, beta_dyad, a_raw, b_raw, Omat, Wobs)
	EZ <- lp$EZ; resid_list <- lp$resid_list; ve_num <- lp$ve_num; ve_den <- lp$ve_den; vew_num <- lp$vew_num
	# df-corrected residual variance sse / (n_obs - df_mean), the counterpart of the
	# MCMC posterior mean s2; symmetric fits count each dyad twice, so df is doubled
	df_mean <- .ae_df_mean(
		prep$p_dyad,
		sum(active_row),
		sum(active_col),
		R,
		symmetric
	)
	if (symmetric) df_mean <- 2L * df_mean
	ve <- if (ve_den > 0) ve_num / max(ve_den - df_mean, 1) else NA_real_
	# dispersion of the weighted working problem, the scale of the additive-block
	# sampling covariance; under IRLS the weighted mean square (quasi-likelihood dispersion)
	ve_noise <- .fast_ve_noise(ve_num, vew_num, ve_den, df_mean, !is.null(Wobs), ve)
	# the working-scale dispersion of an IRLS fit, a diagnostic (R/fast_assemble.R)
	ve_working <- if (!is.null(link)) .fast_ve_working(resid_list, Wobs, family)
	# binary IRLS: the link fixes the latent error variance at 1
	if (identical(family, "binary") && !is.null(link)) {
		ve <- 1
	}
	# a normal EB fit estimates the noise variance as a hyperparameter (ame_als_gauss.R)
	if (eb && identical(family, "normal") && is.finite(fit$ve)) {
		ve <- fit$ve
		ve_noise <- ve
	}
	# Poisson IRLS fits the marginal log-mean, the latent predictor plus ve / 2: ve
	# comes from the count overdispersion and the level is moved to the latent scale
	# by subtracting ve / 2, so response-scale predictions are unchanged
	pois_latent_var <- 0
	if (identical(family, "poisson") && identical(link, "log")) {
		if (eb && is.finite(fit$ve)) {
			# an EB fit estimates the lognormal variance in the Poisson-lognormal model
			# (ame_als_pln.R), with its predictor already on the latent scale
			ve <- fit$ve
			pois_latent_var <- ve
		} else {
			ve_lat <- .ae_pois_latent_var(prep$Yarr, EZ, mask, df_mean)
			if (is.finite(ve_lat)) {
				ve <- ve_lat
				pois_latent_var <- ve_lat
				mu <- mu - ve_lat / 2
				for (t in seq_len(Tt)) EZ[[t]] <- EZ[[t]] - ve_lat / 2
			}
		}
	}

	# node-covariate coefficients by the orthogonality constraint: between-actor
	# regression slopes, with a and b the residual heterogeneity
	# (.ae_asm_node_coefs())
	nc_out <- .ae_asm_node_coefs(fit, prep, eb, symmetric, longitudinal, mu, a_raw, b_raw, beta_dyad, active_row, active_col)
	a <- nc_out$a; b <- nc_out$b; mu <- nc_out$mu; mu_population <- nc_out$mu_population; beta <- nc_out$beta
	names(a) <- prep$row_names
	names(b) <- prep$col_names

	# variance components, with VC columns as in ame() and lame(); va and vb are
	# variances of the covariate-orthogonal effects over non-isolated actors (R/fast_assemble.R)
	mom <- .fast_vc_moments(a, b, active_row, active_col, symmetric, prep$bip)
	va_raw <- mom$va_raw
	vb_raw <- mom$vb_raw
	# subtract the first-order sampling variance so va and vb estimate the effect
	# variances; the empirical values are kept as vc_raw
	vc_noise <- .ae_effect_noise_var(
		mask,
		Wobs,
		ve_noise,
		symmetric,
		active_row,
		active_col
	)
	va <- if (is.finite(va_raw) && is.finite(vc_noise$va)) {
		max(va_raw - vc_noise$va, 0)
	} else va_raw
	vb <- if (is.finite(vb_raw) && is.finite(vc_noise$vb)) {
		max(vb_raw - vc_noise$vb, 0)
	} else vb_raw
	# no sender-receiver covariance for symmetric or bipartite networks
	cab <- mom$cab
	if (eb) {
		# EB: the actor-effect covariance is the variance component itself
		va <- fit$sab[1L, 1L]
		vb <- if (symmetric) NA_real_ else fit$sab[2L, 2L]
		cab <- if (symmetric || prep$bip) NA_real_ else fit$sab[1L, 2L]
	}
	# pool (i,j) and (j,i) residual pairs across periods (R/fast_assemble.R)
	rho <- if (!prep$bip && !symmetric) .fast_resid_rho(resid_list, Tt, prep$time_names)$rho else 0
	VC <- c(va = va, cab = cab, vb = vb, rho = rho, ve = ve)

	# response-scale fitted values with the unipartite diagonal blanked; IRLS fits
	# use their link, the transform path its own inverse maps
	fv <- .ae_asm_fitted(EZ, resid_list, prep, family, link, pois_latent_var)
	EZ <- fv$EZ; fitted_list <- fv$fitted_list; resid_list <- fv$resid_list
	# deviance of the reported fit
	dev_reported <- .ae_fit_deviance(
		prep$Yarr,
		fitted_list,
		resid_list,
		family,
		link,
		eta = EZ,
		latent_var = pois_latent_var
	)

	coefficients <- c(intercept = mu, beta)

	approx_note <- .ae_asm_approx_note(family, eb, R, fit, link)

	# point estimate of the double-centered multiplicative surface, named as in the MCMC fits; zero at rank 0
	uvpm <- if (R > 0 && !is.null(fit$Omat)) {
		m <- Omat
		if (!is.null(prep$row_names) && nrow(m) == length(prep$row_names))
			rownames(m) <- prep$row_names
		if (!is.null(prep$col_names) && ncol(m) == length(prep$col_names))
			colnames(m) <- prep$col_names
		m
	} else .fast_zero_product(prep$row_names, prep$col_names)
	out <- c(
	# the model, the effects, the multiplicative term (the double-centered U L U' when symmetric, U V'
	# otherwise), the fitted values and the residuals under the samplers' names (R/fast_assemble.R)
	.fast_fit_shared_fields(call, family, mode, symmetric, R, R, R, longitudinal, prep, a, b, uvpm, fitted_list,
		resid_list), list(
		mu = mu,
		beta = beta,
		a = a,
		b = b,
		U = U,
		V = V,
		L = L,
		G = if (prep$bip && R > 0) diag(R) else NULL,
		coefficients = coefficients,
		VC = VC,
		s2 = ve,
		ve_working = ve_working,
		# empirical variances before the noise correction, and the correction
		vc_raw = c(va = va_raw, vb = vb_raw),
		vc_noise = c(va = vc_noise$va, vb = vc_noise$vb),
		pois_latent_var = if (pois_latent_var > 0) pois_latent_var else NULL,
		# mean-model df of the corrected variances and the Poisson overdispersion test
		df_mean = df_mean,
		EZ = EZ,
		iterations = fit$iterations,
		converged = fit$converged,
		deviance = dev_reported,
		objective = fit$sse,
		dev_history = fit$dev_history,
		n_time = Tt,
		dims = list(n_row = nr, n_col = nc, p = length(coefficients))
	),
	# the data fields of every fast fit (R/fast_assemble.R); a panel's node covariates are given per period
	.fast_fit_data_fields(prep, names(beta), arrays = isTRUE(longitudinal)), list(
		# the link of the response model ("identity" for a normal fit), set by .ae_run()
		link = if (identical(family, "normal")) "identity" else link,
		dynamic_uv = FALSE,
		dynamic_ab = FALSE,
		dynamic_beta = FALSE,
		dynamic = list(
			uv = FALSE,
			uv_kind = NULL,
			ab = FALSE,
			ab_kind = NULL,
			beta = FALSE,
			beta_kind = NULL,
			snap_model_estimated = FALSE,
			t_model_estimated = FALSE,
			mode = mode
		),
		meta = list(
			sampler = "bcd",
			algorithm = "iterative block coordinate descent (Minhas & Hoff SIR estimator)",
			uncertainty_available = FALSE,
			approximation_note = approx_note
		)
	))
	if (eb) out <- .ae_asm_eb(out, fit, prep, family, symmetric, longitudinal, R, mu_population)
	# longitudinal fits are "lame_als" and both inherit from "ame_als"
	out$cov_na_cells <- prep$cov_na$cells
	class(out) <- if (isTRUE(longitudinal)) c("lame_als", "ame_als") else "ame_als"
	out$intercept_level <- if (isTRUE(longitudinal)) "observed" else "population"
	if (isTRUE(estimate_rho)) out <- .ae_update_response_rho(out, link)
	# the identified report of an empirical-bayes fit, last so every step above reads the fitted state
	if (!eb) return(out)
	.ae_eb_attach_se(.ae_report_fold(out), fit$eb_vcov$report_se, longitudinal)
}

# the R eigenpairs of the symmetrised M largest in absolute value: list(vectors, values)
.ae_top_eigen <- function(M, R) {
	eg <- eigen((M + t(M)) / 2, symmetric = TRUE)
	idx <- order(abs(eg$values), decreasing = TRUE)[seq_len(R)]
	list(vectors = eg$vectors[, idx, drop = FALSE], values = eg$values[idx])
}

# the gauge of a transform fit (.ae_assemble()): the product `Omat` double-centred, its row means folded into
# a, its column means into b and its grand mean into mu, which leaves EZ unchanged and makes a, b, u, v unique
# whichever BCD fixed point was reached. returns list(Omat, mu, a_raw, b_raw, U, V, L)
.ae_asm_regauge <- function(Omat, mu, a_raw, b_raw, R, symmetric, nr, nc) {
	rmn <- rowMeans(Omat); cmn <- colMeans(Omat); gmn <- mean(Omat)
	Omat <- Omat - outer(rmn, rep(1, nc)) - outer(rep(1, nr), cmn) + gmn
	a_raw <- a_raw + rmn
	b_raw <- b_raw + cmn
	mu <- mu - gmn
	# re-impose sum-to-zero, folding the grand mean into mu
	mu <- mu + mean(a_raw) + mean(b_raw)
	a_raw <- a_raw - mean(a_raw)
	b_raw <- b_raw - mean(b_raw)
	# refactor the double-centered o, which keeps rank <= r (o = u v', or u l u' when symmetric)
	if (symmetric) {
		eg <- .ae_top_eigen(Omat, R)
		U <- eg$vectors
		L <- eg$values
		V <- U
	} else {
		uv <- .fast_svd_factors(Omat, R)
		U <- uv$U
		V <- uv[["V"]]
		L <- NULL
	}
	# keep the product equal to its factors after truncation
	O_R <- if (symmetric) U %*% (L * t(U)) else tcrossprod(U, V)
	if (max(abs(Omat - O_R)) > 1e-8 * max(1, max(abs(Omat)))) Omat <- O_R
	list(Omat = Omat, mu = mu, a_raw = a_raw, b_raw = b_raw, U = U, V = V, L = L)
}

# the linear predictor EZ of each period on the link scale from the raw additive effects, the residuals of
# the working response `Z` and the sums of squares of the observed cells (`mask`), weighted by `Wobs` when
# given. returns list(EZ, resid_list, ve_num, ve_den, vew_num)
.ae_asm_predictor <- function(Z, mask, prep, mu, beta_dyad, a_raw, b_raw, Omat, Wobs) {
	nr <- prep$nr; nc <- prep$nc; Tt <- prep$Tt
	EZ <- vector("list", Tt)
	ab_raw <- outer(a_raw, b_raw, "+")
	resid_list <- vector("list", Tt)
	# vew_num: the weighted (IRLS dispersion) numerator
	vs <- list(ve_num = 0, ve_den = 0, vew_num = 0)
	for (t in seq_len(Tt)) {
		xb <- matrix(0, nr, nc)
		if (prep$p_dyad > 0) for (k in seq_len(prep$p_dyad)) {
			xb <- xb + beta_dyad[k] * prep$X[, , k, t]
		}
		ez <- mu + xb + ab_raw + Omat
		EZ[[t]] <- ez
		r <- Z[, , t] - ez
		resid_list[[t]] <- r
		vs <- .fast_ve_sums(vs, r, mask[, , t], if (!is.null(Wobs)) Wobs[, , t])
	}
	c(list(EZ = EZ, resid_list = resid_list), vs)
}

# the node-covariate coefficients of .ae_assemble(), by the orthogonality constraint for a transform fit
# (between-actor regression slopes, with a and b the residual heterogeneity) and from the joint solve for an
# empirical-Bayes fit. returns list(a, b, mu, mu_population, beta); mu_population is NULL for a transform fit
.ae_asm_node_coefs <- function(fit, prep, eb, symmetric, longitudinal, mu, a_raw, b_raw, beta_dyad, active_row, active_col) {
	mu_population <- NULL
	if (eb) {
		# EB: node coefficients are fixed effects of the joint solve; effects keep
		# their prior mean and are not re-centered
		ab_p <- fit$ab_prior
		pr <- if (is.null(ab_p$Wr)) 0L else ncol(ab_p$Wr)
		pc <- if (is.null(ab_p$Wc)) 0L else ncol(ab_p$Wc)
		g_r <- fit$gamma[seq_len(pr)]; g_c <- fit$gamma[pr + seq_len(pc)]
		if (pr) names(g_r) <- colnames(prep$W_row)
		if (pc) names(g_c) <- colnames(prep$W_col)
		if (symmetric) {
			# symmetric: one effect per actor, the covariate enters through both members of a dyad
			Mn <- .ae_eb_mean_design(ab_p)
			a <- a_raw - if (is.null(Mn)) 0 else as.vector(Mn %*% fit$gamma)
			# actors with no observed cell keep the prior mean
			a[!ab_p$act_a] <- 0
			mu <- mu - 2 * (sum(ab_p$wbar_r * g_r) + sum(ab_p$wbar_c * g_c))
			mu_population <- mu
			# a longitudinal fit reports the effects at mean zero over the observed actors, as lame()
			# does, and the intercept takes the mean; a cross-sectional fit keeps the population intercept
			if (isTRUE(longitudinal)) {
				abar <- if (any(ab_p$act_a)) mean(a[ab_p$act_a]) else 0
				a[ab_p$act_a] <- a[ab_p$act_a] - abar
				mu <- mu + 2 * abar
			}
			b <- a
		} else {
			a <- a_raw - if (pr) as.vector(ab_p$Wr %*% g_r) else 0
			b <- b_raw - if (pc) as.vector(ab_p$Wc %*% g_c) else 0
			a[!ab_p$act_a] <- 0
			b[!ab_p$act_b] <- 0
			mu <- mu - sum(ab_p$wbar_r * g_r) - sum(ab_p$wbar_c * g_c)
			mu_population <- mu
			if (isTRUE(longitudinal)) {
				abar <- if (any(ab_p$act_a)) mean(a[ab_p$act_a]) else 0
				bbar <- if (any(ab_p$act_b)) mean(b[ab_p$act_b]) else 0
				a[ab_p$act_a] <- a[ab_p$act_a] - abar
				b[ab_p$act_b] <- b[ab_p$act_b] - bbar
				mu <- mu + abar + bbar
			}
		}
		beta <- c(beta_dyad, g_r, g_c)
	} else if (symmetric) {
		W_node <- prep$W_row
		if (!is.null(prep$W_col)) {
			W_node <- if (is.null(W_node)) prep$W_col else cbind(W_node, prep$W_col)
		}
		dec <- .ae_decompose(a_raw, W_node, active_row)
		a <- dec$resid; b <- dec$resid
		mu <- mu + 2 * dec$intercept # the intercept enters g_i and g_j
		beta <- c(beta_dyad, dec$beta)
	} else {
		dec_r <- .ae_decompose(a_raw, prep$W_row, active_row)
		dec_c <- .ae_decompose(b_raw, prep$W_col, active_col)
		a <- dec_r$resid; b <- dec_c$resid
		mu <- mu + dec_r$intercept + dec_c$intercept
		beta <- c(beta_dyad, dec_r$beta, dec_c$beta)
	}
	list(a = a, b = b, mu = mu, mu_population = mu_population, beta = beta)
}

# response-scale fitted values of .ae_assemble(), with the unipartite diagonal blanked (also in EZ) and every
# period named. returns list(EZ, fitted_list, resid_list)
.ae_asm_fitted <- function(EZ, resid_list, prep, family, link, pois_latent_var) {
	Tt <- prep$Tt
	fitted_list <- vector("list", Tt)
	for (t in seq_len(Tt)) {
		# EZ is on the latent scale, so the count mean of the log link adds ve / 2
		fitted_list[[t]] <- .ae_link_inverse(EZ[[t]], family, link, pois_latent_var)
		# self-ties are undefined
		pn <- .fast_period_named(EZ[[t]], fitted_list[[t]], !prep$bip, prep)
		EZ[[t]] <- pn$ez
		fitted_list[[t]] <- pn$fv
		dimnames(resid_list[[t]]) <- list(prep$row_names, prep$col_names)
	}
	names(EZ) <- prep$time_names
	names(fitted_list) <- prep$time_names
	names(resid_list) <- prep$time_names
	list(EZ = EZ, fitted_list = fitted_list, resid_list = resid_list)
}

# the approximation note of a fast fit (meta$approximation_note): which estimator produced the point estimate
.ae_asm_approx_note <- function(family, eb, R, fit, link) {
	if (family == "normal" && eb) {
		paste0(
			"Empirical-Bayes estimate (normal family): the posterior means of the actor effects",
			if (R > 0) " and the latent factors (a Gaussian variational posterior)" else "",
			", the coefficients, the variance of the noise and the variance components by empirical Bayes",
			if (!is.null(fit$eb_mf$record$pair)) "; the two cells of a dyad are a bivariate normal pair with the dyadic correlation rho" else "",
			". Posterior draws come from ame()/lame() (MCMC)."
		)
	} else if (family == "normal") {
		if (R > 0) {
			paste0(
				"Least-squares (independent-error Gaussian ML) AME point ",
				"estimate; with R > 0 the low-rank term is non-convex, so this ",
				"is a local optimum."
			)
		} else {
			paste0(
				"Least-squares (independent-error Gaussian ML) AME point ",
				"estimate; the global solution for R = 0."
			)
		}
	} else if (eb && !is.null(fit$eb_mf)) {
		paste0(
			"Empirical-Bayes variational estimate (",
			family,
			", ",
			link,
			" link): ",
			"the posterior means of the actor effects and the latent factors under ",
			"a Gaussian variational posterior, the coefficients and the variance ",
			"components by empirical Bayes",
			if (family == "poisson") "; a count is Poisson with a lognormal noise of variance ve" else "",
			if (!is.null(fit$eb_mf$record$pair)) {
				paste0(
					"; the two cells of a dyad are a bivariate ",
					if (family == "poisson") "Poisson-lognormal" else "probit",
					" pair with the dyadic correlation rho"
				)
			} else "",
			". Posterior draws come from ",
			"ame()/lame() (MCMC)."
		)
	} else if (eb) {
		paste0(
			"Empirical-Bayes point estimate: penalised iteratively reweighted ",
			"least squares (",
			family,
			", ",
			link,
			" link) with a Gaussian prior ",
			"on the actor effects, its covariance estimated by EM, and ",
			"Laplace-marginal coefficients. Posterior draws come from ",
			"ame()/lame() (MCMC)."
		)
	} else {
		paste0(
			"Working-response point estimate: iterative block coordinate descent ",
			"run on a Gaussian working response (latent ",
			family,
			" scores). For calibrated family-specific inference use ame()/lame() (MCMC)."
		)
	}
}

# the record `out$eb` of an empirical-Bayes fit (.ae_assemble()): the prior, the hyperparameters, the Laplace
# covariance and standard errors, the population intercept, the separation of the coefficients, any
# retirement and the variational posterior. returns `out`
.ae_asm_eb <- function(out, fit, prep, family, symmetric, longitudinal, R, mu_population) {
	ev <- fit$eb_vcov
	# the intercept of the centred effects for a longitudinal fit (see .ae_eb_vcov)
	if (isTRUE(longitudinal) && !is.null(ev$vcov_centred)) {
		ev$vcov <- ev$vcov_centred
		ev$vcov_cond <- ev$vcov_cond_centred
	}
	gam <- fit$gamma
	if (length(gam) == length(c(colnames(prep$W_row), colnames(prep$W_col)))) {
		names(gam) <- c(colnames(prep$W_row), colnames(prep$W_col))
	}
	out$eb <- list(
		sab = fit$sab,
		Sab0 = fit$ab_prior$Sab0,
		eta0 = fit$ab_prior$eta0,
		coef_prior = fit$ab_prior$coef,
		gamma = gam,
		sab_change = fit$sab_change,
		sig2_u = fit$sig2_u,
		sig2_v = fit$sig2_v,
		mu_int = fit$mu,
		a_raw = fit$a,
		b_raw = fit$b,
		log_marginal = if (!is.null(ev$evidence)) ev$evidence$log_marginal else NA_real_,
		vcov = ev$vcov,
		vcov_cond = ev$vcov_cond,
		se = if (!is.null(ev$vcov)) sqrt(diag(ev$vcov)) else NULL,
		se_method = if (is.null(fit$eb_mf)) {
			"laplace (penalised fisher information, factors included)"
		} else {
			"laplace (penalised expected information at the variational posterior, factor second moments included)"
		},
		# the estimated hyperparameters whose uncertainty vcov carries
		vcov_includes = ev$vcov_includes,
		vcov_error = if (is.null(ev$vcov)) attr(ev, "message") else NULL,
		vcov_singular = ev$singular,
		estimator = if (is.null(fit$eb_mf)) "laplace" else "variational"
	)
	# a binary or count fit records the coefficient combinations its data do not bound (.ae_coef_separation)
	if (family %in% c("binary", "poisson")) {
		sep_des <- .ae_sep_design(prep$Yarr, if (prep$p_dyad > 0L) prep$X, prep$W_row, prep$W_col, symmetric,
			c("intercept", prep$x_names_dyad, colnames(prep$W_row), colnames(prep$W_col)))
		out$eb$coef_separation <- .ae_coef_separation(sep_des$D, sep_des$y, family)
	}
	# the population intercept (the level of a dyad between two actors with zero effects and
	# positions) and its covariance, beside the reported one
	out$eb$population <- list(
		intercept = mu_population,
		vcov = if (!is.null(fit$eb_vcov$vcov_population)) fit$eb_vcov$vcov_population else fit$eb_vcov$vcov
	)
	if (!is.null(out$eb$vcov_error)) {
		.ae_note_failure("eb_vcov", "the Laplace coefficient covariance", out$eb$vcov_error)
	}
	# columns retired for lack of support (R/ame_als_retire.R)
	if (!is.null(fit$retirement)) out$eb$retirement <- fit$retirement
	if (!is.null(fit$eb_mf)) {
		out$eb$variational <- fit$eb_mf$record
		out$eb$laplace <- ev$evidence
		if (R > 0L) {
			out$eb$factor_posterior <- fit$eb_mf$posterior
			out$eb$suv <- fit$eb_mf$posterior$prior$Suv
		}
		# dyadic correlation of a directed network
		pr <- fit$eb_mf$record$pair
		if (!is.null(pr)) {
			out$eb$pair <- c(pr, list(cross = fit$eb_mf$cross))
		}
	}
	out$meta$algorithm <- "iterative block coordinate descent with an empirical-bayes actor-effect prior"
	# count network: lognormal variance and the Laplace marginal likelihood profile it was chosen on
	if (!is.null(fit$ve)) out$eb$ve <- fit$ve
	if (!is.null(fit$ve_search)) out$eb$ve_search <- fit$ve_search
	if (!is.null(fit$ab_prior$ve_prior)) out$eb$ve_prior <- fit$ab_prior$ve_prior
	out
}

# attach a bootstrap result to a fresh fit, for the `bootstrap = n` argument
.ae_attach_bootstrap <- function(
	fit,
	R_boot,
	type,
	block_length,
	seed,
	verbose
) {
	# refuse too few replicates before running
	.ae_check_bootstrap_n(R_boot)
	# a bootstrap that cannot run leaves the fit with its analytic standard errors
	bt <- tryCatch(
		ame_als_bootstrap(
			fit,
			R = R_boot,
			type = type,
			block_length = block_length,
			seed = seed,
			verbose = verbose
		),
		error = .lame_halt_through(function(e) e)
	)
	if (inherits(bt, "error")) {
		.ae_note_boot_not_run(conditionMessage(bt))
		fit$meta$bootstrap_not_run <- conditionMessage(bt)
		return(fit)
	}
	# made inside the fit, the bootstrap is rerun by updating the fit (update.boot_ame)
	bt$call <- NULL
	fit$bootstrap <- bt
	# record the attached bootstrap for confint, summary and print
	if (is.null(fit$meta)) fit$meta <- list()
	fit$meta$uncertainty_available <- TRUE
	fit$meta$uncertainty_source <- "bootstrap"
	fit$meta$bootstrap_R <- R_boot
	# the scheme that ran, which differs from the request on a panel too short for blocks
	fit$meta$bootstrap_type <- bt$type
	fit$meta$bootstrap_seed <- seed
	fit
}

# one note for a requested bootstrap that did not run; the fit keeps its analytic errors
.ae_note_boot_not_run <- function(why) {
	why <- gsub("}", "}}", gsub("{", "{{", cli::ansi_strip(why), fixed = TRUE), fixed = TRUE)
	why <- strsplit(why, "\n", fixed = TRUE)[[1L]][1L]
	cli::cli_inform(
		c(
			"i" = "The bootstrap did not run on this fit, which reports its analytic standard errors.",
			" " = why
		),
		class = "lame_als_bootstrap_not_run"
	)
}

# validate the dyadic correlation switch of ame_als() and lame_als()
.ae_check_dcor <- function(dcor) {
	if (!is.logical(dcor) || length(dcor) != 1L || is.na(dcor)) {
		.lame_abort("{.arg dcor} must be {.val TRUE} or {.val FALSE}.")
	}
	dcor
}

# validate the prior list of the static estimators; only s20, the inverse-gamma
# prior scale of the noise variance, is used, and other keys are reported
.ae_check_prior <- function(prior, family) {
	if (is.null(prior)) return(NULL)
	if (!is.list(prior) || (length(prior) > 0L && is.null(names(prior)))) {
		.lame_abort("{.arg prior} must be NULL or a named list.", class = "lame_bad_argument")
	}
	read <- if (family %in% c("poisson", "pois", "normal", "nrm")) "s20" else character(0)
	.ae_refuse_unused_prior(prior, read, "fast (ALS) estimator of a static fit")
	if (!is.null(prior$s20)) prior$s20 <- .lame_validate_s20(prior$s20)
	prior
}

# shared driver for ame_als() and lame_als(). estimator "eb" is the empirical-Bayes fit they
# return; "transform" is the uncorrected Gaussian fit to the working response that seeds the
# penalised dynamic fit of lame_dynamic_als() (the sampler's warm start)
.ae_run <- function(
	Y,
	Xdyad,
	Xrow,
	Xcol,
	R,
	family,
	mode,
	symmetric,
	max_iter,
	tol,
	verbose,
	seed,
	longitudinal,
	call,
	lowrank_method = "mm",
	estimator = c("eb", "transform"),
	link = "probit",
	linear_solver = "eigen",
	multistart = "none",
	node_time_policy = c("mean", "quiet"),
	report_cov_na = TRUE,
	dcor = FALSE,
	dcor_given = FALSE,
	prior = NULL,
	bootstrap = FALSE
) {
	node_time_policy <- .chk_choice(node_time_policy)
	estimator <- .chk_choice(estimator)

	# amen-era family aliases and exact family matching, as in ame() and lame() (R/core_entry.R)
	family <- .core_family_alias(family)
	if (!family %in% .ae_supported_families) {
		supported <- .ae_supported_families
		.lame_abort(c(
			"family = {.val {family}} is not supported by the ALS estimator.",
			"i" = "Supported families: {.val {supported}}.",
			"i" = "{.val {family}} is a rank likelihood with no well-defined Gaussian working response; use {.fn ame} or {.fn lame} (MCMC) instead."
		), class = "lame_als_model_argument")
	}
	mode <- .chk_choice(mode, c("unipartite", "bipartite"))
	# BCD is deterministic; `seed` only drives the random starts of `multistart`

	# the response and covariates (.ae_run_check_data())
	.ae_run_check_data(Y, Xdyad, Xrow, Xcol, family)

	Y <- .ae_binary_input(Y, family)
	prep <- .ae_prepare(
		Y,
		Xdyad,
		Xrow,
		Xcol,
		mode,
		longitudinal,
		node_time_policy = node_time_policy,
		symmetric = isTRUE(symmetric)
	)
	# family and data checks
	prep$Yarr <- .ae_check_als_response(prep$Yarr, family)
	if (isTRUE(report_cov_na)) .lame_inform_cov_na(prep$cov_na$n)

	if (mode == "unipartite" && prep$nr != prep$nc) {
		.lame_abort(c(
			"Network is rectangular ({prep$nr}x{prep$nc}) but mode = {.val unipartite}.",
			"i" = "Use mode = {.val bipartite} for rectangular networks."
		))
	}
	if (symmetric && prep$bip) {
		cli::cli_warn("{.arg symmetric} is ignored for bipartite networks.")
		symmetric <- FALSE
	}
	if (symmetric && prep$nr != prep$nc) {
		.lame_abort("Symmetric models require a square network.")
	}
	# a symmetric fit needs a symmetric Y
	if (symmetric && prep$nr == prep$nc) .fast_check_symmetric_y(prep$Yarr, prep$Tt)

	if (length(R) != 1L || anyNA(R) || R < 0 ||
			!isTRUE(all.equal(R, round(R)))) {
		.lame_abort("{.arg R} must be a single non-negative integer.")
	}
	R <- as.integer(R)
	rmax <- min(prep$nr, prep$nc)
	if (R >= rmax) {
		.lame_abort(c(
			"{.arg R} = {R} must be smaller than min(n_row, n_col) = {rmax}."
		))
	}

	# symmetrize dyadic covariates so beta' x_ij is symmetric
	if (symmetric && prep$p_dyad > 0) prep <- .fast_symmetrize_x(prep)

	# EB actor-effect prior (ame_als_eb.R) for binary, Poisson and normal fits; a normal
	# fit uses the Gaussian cell of ame_als_gauss.R
	use_eb <- identical(estimator, "eb")

	# warn on a disconnected observed-dyad graph (.ae_run_components())
	.ae_run_components(prep, use_eb)

	obs_y <- prep$Yarr[is.finite(prep$Yarr)]
	# unit of the size below which a factor column carries no product (.ae_zero_columns): the sd of a normal
	# response, the unit of its product, as the variational stage measures it (.ae_mf_context); 1 where the link fixes the scale
	zero_unit <- if (identical(family, "normal")) max(stats::sd(obs_y), .Machine$double.eps) else 1
	# a constant response cannot be fit under any family, on this route as on the samplers
	.lame_refuse_constant(obs_y, family)
	# a normal response whose spread is outside the conditioning of the compiled factor updates is
	# fitted in units of its standard deviation and returned in its own (R/ame_als_rescale.R)
	if (use_eb && identical(family, "normal") && length(obs_y) > 1L) {
		ysd <- stats::sd(obs_y)
		if (!.ae_normal_in_range(ysd)) {
			fit_s <- .ae_run(
				.ae_rescale_response(Y, ysd), Xdyad, Xrow, Xcol, R, family, mode, symmetric, max_iter, tol, verbose, seed,
				longitudinal, call, lowrank_method = lowrank_method, estimator = estimator, link = link,
				linear_solver = linear_solver, multistart = multistart, node_time_policy = node_time_policy,
				report_cov_na = report_cov_na, dcor = dcor, dcor_given = dcor_given,
				prior = .ae_rescale_prior(prior, ysd), bootstrap = bootstrap
			)
			return(.ae_unscale_normal(fit_s, ysd))
		}
	}

	# a binary period with a single observed value is reported (.ae_inform_constant_periods())
	.ae_inform_constant_periods(prep, family)

	# the fit runs on the covariates in units of their spread and is returned for the covariates as given
	# (.ae_prep_unit(), R/ame_als_rescale.R)
	x_unit <- .ae_prep_unit(prep, symmetric)
	prep <- x_unit$prep
	x_unit <- x_unit$unit
	# a covariate constant over the observed cells, or a collinear set, is refused before fitting
	.ae_check_design_rank(prep, symmetric, x_unit)

	Z <- .ae_working_response(prep$Yarr, family)
	if (symmetric) for (t in seq_len(prep$Tt)) {
		Z[, , t] <- .ae_symmetrize(Z[, , t])
	}

	if (verbose) .ae_run_header(prep, family, symmetric, R)

	# als and hybrid low-rank solvers are for directed or bipartite networks only
	if (symmetric && lowrank_method != "mm" && R > 0) {
		cli::cli_warn(c(
			"{.arg lowrank_method} = {.val {lowrank_method}} is not available for symmetric models.",
			"i" = "The symmetric eigenmodel uses the majorise-minimise solver."
		))
		lowrank_method <- "mm"
	}

	# the empirical-Bayes fit reweights on the likelihood (IRLS); the transform fit does not
	use_irls <- use_eb
	eff_link <- if (family == "poisson") "log" else if (use_eb && identical(family, "normal")) "identity" else link
	# a penalized factor block has its own inner solvers (see ame_als_lowrank.R);
	# record the one used
	if (use_irls && R > 0L) {
		lowrank_method <- if (symmetric) "mm" else "als"
	}

	# an EB fit is refined from its posterior mode to the variational posterior
	# (ame_als_meanfield.R); the certificate is the mode's, the reported convergence
	# the refinement's
	vb_follows <- use_eb
	# the dyadic correlation of the variational stage (.ae_run_pair_cfg())
	pair_cfg <- .ae_run_pair_cfg(dcor, dcor_given, family, symmetric, mode, eff_link, vb_follows, prep, R)
	# the fit object of the iteration `ir` at rank R (.ae_run_build())
	build <- function(ir, fit, R) {
		.ae_run_build(ir, fit, R, prep, family, mode, symmetric, longitudinal, call, use_eb, use_irls, eff_link,
			lowrank_method, linear_solver, multistart)
	}
	# requested rank; unsupported columns may be retired (R/ame_als_retire.R)
	R_requested <- R
	retirement <- NULL
	if (use_irls) {
		res <- .ae_run_irls(prep, family, eff_link, R, symmetric, max_iter, tol, lowrank_method, linear_solver, prior,
			pair_cfg, vb_follows, zero_unit, bootstrap, build, multistart, Z, seed, verbose, mode, longitudinal, call)
		ir <- res$ir; fit <- res$fit; R <- res$R; retirement <- res$retirement; alternative <- res$alternative
	} else {
		# the transform fit: one deterministic start, its own certificate in the dynamic fit
		fit <- .ae_bcd_fit(
			Z,
			prep$X,
			R,
			symmetric,
			max_iter,
			tol,
			lowrank_method = lowrank_method,
			linear_solver = linear_solver,
			certify = FALSE,
			unit_rules = identical(family, "normal")
		)
	}

	# a rank kept unsettled for its lower bound is returned with a warning (R/ame_als_retire.R)
	unsettled <- if (use_irls) ir$unsettled
	# convergence of the posterior mode, or of the whole fit when no variational stage follows
	mode_ok <- if (vb_follows) isTRUE(ir$stationarity$pass) else isTRUE(fit$converged)
	if (verbose) {
		if (mode_ok) {
			n_it <- if (use_irls) ir$irls_iters else fit$iterations
			cli::cli_alert_success("Converged in {n_it} iteration{?s}.")
		} else {
			cli::cli_alert_warning("Did not converge in {max_iter} iterations.")
		}
	}
	if (!mode_ok && is.null(unsettled)) {
		if (vb_follows) {
			# the rank evidence is the Laplace marginal likelihood at the mode, so an
			# unsettled mode is refused
			stz <- ir$stationarity
			# name the requested rank and the last one tried when columns were retired
			rank_note <- if (is.null(retirement)) sprintf("rank %d", R) else {
				k <- R_requested - R
				sprintf(
					"rank %d requested; %d column%s retired, the last attempt was at rank %d",
					R_requested,
					k,
					if (k == 1L) "" else "s",
					R
				)
			}
			# a mode that ran out of steps may only need more; one that found no step to take has no finite
			# solution on these data (an unsettled fit whose estimates can all be formed is returned with a
			# warning, .ae_mark_unsettled, so this one's cannot)
			at_limit <- is.null(stz$termination) || identical(stz$termination, "iteration limit")
			.lame_abort(
				c(
					"The posterior mode did not reach its likelihood and variance convergence criteria within {.arg max_iter} = {max_iter} reweighting steps ({rank_note}).",
					"x" = "It stopped at {.val {if (is.null(stz$termination)) \"the iteration limit\" else stz$termination}} after {ir$irls_iters} steps; the Laplace marginal likelihood at the mode, which the rank evidence reads, is not defined.",
					if (!at_limit) c("x" = "Its estimates, standard errors and fitted values cannot all be formed at the last iterate: the observed cells do not determine a finite fast fit (too few cells for the actor effects and their variance, or outcomes that some effects fit without bound)."),
					"i" = if (at_limit) "Increase {.arg max_iter}, fit a smaller rank, or use {.fn ame} / {.fn lame} (MCMC) at this rank." else
						"{.code method = \"mcmc\"} in {.fn ame} / {.fn lame} fits this model under its priors{if (R > 0L) '; a smaller rank may settle on the fast route' else ''}."
				),
				class = "lame_als_convergence"
			)
		} else {
			# the static pass that seeds a dynamic fit has its own certificate
			cli::cli_warn(
				c(
					"Block coordinate descent did not converge within {.arg max_iter} = {max_iter} iterations.",
					"i" = "Inspect {.code fit$gaussian_diagnostics} and increase {.arg max_iter}."
				),
				class = "lame_als_convergence"
			)
		}
	}

	if (vb_follows) {
		rec <- fit$eb_mf$record
		if (verbose) {
			cli::cli_alert_info("Variational posterior: {rec$iterations} iteration{?s}, {rec$termination}; lower bound {round(rec$elbo, 3)}.")
		}
		if (!isTRUE(rec$converged) && is.null(unsettled)) .ae_mf_refuse(rec, R, R_requested)
	}

	# the fit at the rank it kept (R/ame_als_retire.R)
	out <- build(ir, fit, R)
	# requested rank, when fewer columns were supported
	if (!is.null(retirement)) out$R_requested <- R_requested
	if (!is.null(unsettled)) out <- .ae_mark_unsettled(out, unsettled, family)
	# an empirical-Bayes fit reports standard errors for every estimate, so a covariance that
	# cannot be formed, even on the equilibrated information, is an error
	if (use_eb && (is.null(out$eb$vcov) || !is.null(out$eb$vcov_singular))) {
		why <- .ae_default(out$eb$vcov_singular, .ae_default(out$eb$vcov_error, "the information matrix could not be inverted"))
		.lame_abort(
			c(
				"The Laplace covariance of this empirical-Bayes fit could not be formed, so it has no standard errors.",
				"x" = "{why}.",
				"i" = "A coefficient the data do not inform (a covariate constant over the observed cells, or collinear with the others) is the usual cause: drop it, and the fit has its standard errors."
			),
			class = "lame_als_vcov"
		)
	}
	if (use_irls && !is.null(alternative)) out$multistart_alternative <- .ae_multistart_compare(out, alternative)
	.ae_inform_retirement(out$eb$retirement, family)
	if (!is.null(unsettled)) {
		# a binary fit whose latent factors alone fit some observed cells with certainty is separated there
		if (identical(family, "binary")) {
			unsettled$separated <- .ae_separated_cells(out, eff_link)
			out$eb$unsettled <- unsettled
		}
		.ae_warn_unsettled(unsettled, !is.finite(out$eb$log_marginal))
	}
	.ae_fit_as_given(out, x_unit)
}


# the response and covariates of .ae_run(): numeric, finite or NA, Poisson counts non-negative integers
.ae_run_check_data <- function(Y, Xdyad, Xrow, Xcol, family) {
	# Y must be numeric with no Inf or NaN
	y_vals <- if (is.list(Y)) unlist(Y, use.names = FALSE) else Y
	.lame_require_numeric_Y(y_vals)
	if (any(is.infinite(y_vals) | is.nan(y_vals))) {
		.lame_abort(c(
			"{.arg Y} contains infinite or NaN values.",
			"i" = "Only finite values and {.val NA} (missing) are allowed."
		), class = "lame_bad_argument")
	}
	# Poisson responses must be non-negative integer counts
	if (identical(family, "poisson")) .lame_check_poisson_counts(Y)
	# refuse Inf or NaN in covariates
	for (cov_nm in c("Xdyad", "Xrow", "Xcol")) {
		cov_val <- get(cov_nm, inherits = FALSE)
		if (!is.null(cov_val)) {
			vals <- if (is.list(cov_val)) {
				unlist(lapply(cov_val, function(z) as.numeric(z)), use.names = FALSE)
			} else as.numeric(cov_val)
			if (any(is.infinite(vals) | is.nan(vals))) {
				.lame_abort(c(
					"{.arg {cov_nm}} contains infinite or NaN values.",
					"i" = "Only finite values and {.val NA} (missing) are allowed."
				), class = "lame_bad_argument")
			}
		}
	}
	invisible(NULL)
}

# warn on a disconnected observed-dyad graph, where each component has its own additive level; the
# empirical-Bayes prior pins each level, so only the transform fit (`use_eb` FALSE) warns
.ae_run_components <- function(prep, use_eb) {
	obs_count <- apply(!is.na(prep$Yarr), c(1, 2), sum)
	# actors left without a cell by missing covariates are not components of their own
	if (length(prep$cov_na$row) || length(prep$cov_na$col)) {
		gone_r <- prep$cov_na$row; gone_c <- prep$cov_na$col
		if (!prep$bip) gone_r <- gone_c <- intersect(gone_r, gone_c)
		obs_count <- obs_count[!seq_len(prep$nr) %in% gone_r,
			!seq_len(prep$nc) %in% gone_c, drop = FALSE]
	}
	ncomp <- .ae_n_components(obs_count, prep$bip)
	if (ncomp > 1L && !use_eb) {
		cli::cli_warn(c(
			"The observed-dyad graph has {ncomp} disconnected components.",
			"i" = "Additive effects are identified only up to a per-component level shift; compare fitted values / predictions rather than raw a, b across components."
		))
	}
}

# a binary period with a single observed value carries no within-period rank information: reported
.ae_inform_constant_periods <- function(prep, family) {
	if (family == "binary") {
		for (t in seq_len(prep$Tt)) {
			yt <- prep$Yarr[, , t]
			if (length(unique(yt[is.finite(yt)])) == 1L) {
				cli::cli_inform(c(
					"Time slice {t} has a single distinct observed {family} value.",
					"i" = "A degenerate slice carries no within-slice rank information; its working-response scores are constant."
				), class = "lame_als_constant_period")
			}
		}
	}
}

# the opening lines of a verbose .ae_run(): the network, the family and the number of covariates
.ae_run_header <- function(prep, family, symmetric, R) {
	p_total <- prep$p_dyad +
		(if (is.null(prep$W_row)) 0L else ncol(prep$W_row)) +
		(if (is.null(prep$W_col)) 0L else ncol(prep$W_col))
	cli::cli_h3("AME exploration (iterative block coordinate descent)")
	shown <- .ae_orient_dims(prep$nr, prep$nc)
	cli::cli_text("Network: {shown[1]} x {shown[2]} {ifelse(prep$bip, 'bipartite', 'unipartite')}, {prep$Tt} time slice{?s}, R = {R}")
	cli::cli_text("Family: {.field {family}}{ifelse(symmetric, ' (symmetric)', '')} | Covariates: {p_total}")
}

# the dyadic correlation of the variational stage of a directed unipartite fit (`dcor`), NULL when it has
# none: list() for a binary probit fit, whose two cells of a dyad are one observation (ame_als_pair.R),
# list(count = TRUE) for a count fit (ame_als_pln_pair.R) and list(gauss = TRUE) for a normal fit, its dyads
# bivariate normal with the correlation estimated with the other hyperparameters (ame_als_gauss_pair.R)
.ae_run_pair_cfg <- function(dcor, dcor_given, family, symmetric, mode, eff_link, vb_follows, prep, R) {
	# dyadic correlation of a directed binary probit fit: the variational stage
	# treats the two cells of a dyad as one observation (ame_als_pair.R)
	pair_cfg <- NULL
	if (isTRUE(dcor) && family == "binary" && !symmetric && identical(mode, "unipartite")) {
		if (identical(eff_link, "logit")) {
			if (dcor_given) {
				.lame_abort(c(
					"{.code dcor = TRUE} needs the probit link.",
					"i" = "The dyadic correlation is the correlation of the latent normal errors of the two cells of a dyad, as in {.fn ame} and {.fn lame}; use {.code link = \"probit\"} or {.code dcor = FALSE}."
				))
			}
		} else if (vb_follows) {
			pair_cfg <- list()
		}
	}
	# directed count network: dyadic correlation at the fitted state (ame_als_pln_pair.R)
	if (isTRUE(dcor) && family == "poisson" && !symmetric && identical(mode, "unipartite") && vb_follows) {
		pair_cfg <- list(count = TRUE)
	}
	# directed normal network: bivariate normal dyads, correlation estimated with
	# the other hyperparameters (ame_als_gauss_pair.R)
	if (isTRUE(dcor) && family == "normal" && !symmetric && identical(mode, "unipartite") && vb_follows) {
		.ae_gauss_check_reciprocity(prep, R)
		pair_cfg <- list(gauss = TRUE)
	}
	pair_cfg
}

# the fit object of .ae_run() from the iteration `ir` (an empirical-Bayes fit, `use_irls`) and its `fit` at
# rank R: the assembled fit (.ae_assemble()) with the record of the estimator, the solvers and any multistart
.ae_run_build <- function(ir, fit, R, prep, family, mode, symmetric, longitudinal, call, use_eb, use_irls, eff_link,
		lowrank_method, linear_solver, multistart) {
	out <- if (use_irls) {
		.ae_assemble(
			fit,
			prep,
			family,
			mode,
			symmetric,
			R,
			longitudinal,
			call,
			Zwork = ir$Z,
			link = eff_link,
			Wobs = ir$W
		)
	} else {
		.ae_assemble(fit, prep, family, mode, symmetric, R, longitudinal, call)
	}
	# final objective: for IRLS the penalized deviance at the stopping iterate
	if (use_irls) {
		out$objective <- ir$best_obj
		out$irls_iterations <- ir$irls_iters
		out$irls_diagnostics <- ir$stationarity
		# EB: iterations count the reweighting steps
		out$iterations <- ir$irls_iters
	}
	out$gaussian_diagnostics <- fit$gaussian_diagnostics
	out$lowrank_method <- lowrank_method
	out$meta$lowrank_method <- lowrank_method
	out$non_normal_method <- if (use_irls) "irls" else "transform"
	out["link"] <- list(if (use_irls) eff_link else if (identical(family, "normal")) "identity" else NULL)
	out$linear_solver <- linear_solver
	out$multistart <- multistart
	# final IRLS weights (NULL = unit)
	out$obs_weights <- if (use_irls) ir$W else NULL
	if (!is.null(fit$multistart_sse)) {
		out$multistart_sse <- fit$multistart_sse
		if (!is.null(fit$multistart_deviance)) {
			out$multistart_deviance <- fit$multistart_deviance
			out$multistart_distance <- fit$multistart_distance
		}
		out$multistart_coefficients <- fit$multistart_coefficients
		out$multistart_product_distance <- fit$multistart_product_distance
		out$multistart_selected <- fit$multistart_selected
		out$multistart_converged <- fit$multistart_converged
		out$multistart_criterion <- fit$multistart_criterion
		out$multistart_gaussian_diagnostics <- fit$multistart_gaussian_diagnostics
	}

	# the transform fit records its estimator; the empirical-Bayes fit carries no record
	if (!use_eb) out$bias_correct <- list(method = "none", applied = FALSE, requested = "none")
	out
}

# the empirical-Bayes fit of .ae_run() at rank R (the requested rank): the posterior mode and its variational
# refinement (.ae_irls_engine()), from every start of `multistart` (.ae_irls_multistart()) or from the cold
# start, with columns the data do not support retired. `build` is the assembler of .ae_run(). returns
# list(ir, fit, R, retirement, alternative): the kept iteration, its fit, the rank after any retirement, the
# retirement record and the best start at a materially different mode (NULL when there is none)
.ae_run_irls <- function(prep, family, eff_link, R, symmetric, max_iter, tol, lowrank_method, linear_solver, prior,
		pair_cfg, vb_follows, zero_unit, bootstrap, build, multistart, Z, seed, verbose, mode, longitudinal, call) {
	# the EB prior keeps every actor, with finite effects for actors without ties
	ab_prior <- .ae_eb_prior(prep, symmetric, family, s20 = prior$s20)
	# count network: noise variance maximizes the Laplace marginal likelihood
	# (.ae_pln_ve_search), found by continuation
	pln_ve <- identical(family, "poisson")
	eng <- .ae_irls_engine(prep, family, eff_link, R, symmetric, max_iter, tol, lowrank_method, linear_solver,
		ab_prior, pln_ve, pair_cfg, vb_follows, zero_unit, bootstrap, build)
	# the best converged start at a materially different mode, when there is one (.ae_multistart_compare)
	alternative <- NULL
	if (multistart != "none" && R > 0) {
		ms <- .ae_irls_multistart(eng, ab_prior, prep, family, eff_link, R, symmetric, multistart, Z, seed, verbose,
			vb_follows, mode, longitudinal, call)
		ir <- ms$ir; fit <- ms$fit; alternative <- ms$alternative
	} else {
		ir <- eng$irls_finish(eng$settle(eng$irls_once(NULL)))
		fit <- ir$fit
	}
	if (verbose) {
		cli::cli_alert_info("IRLS ({family}, {eff_link} link): {ir$irls_iters} reweighting iteration{?s}.")
	}
	# rank of the fit, after any retirement
	retirement <- ir$retirement
	if (!is.null(retirement)) {
		R <- retirement$effective_rank
		fit$retirement <- retirement
	}
	list(ir = ir, fit = fit, R = R, retirement = retirement, alternative = alternative)
}

# the posterior mode at rank Rr from `init` (the cold start when NULL), where a fit starts its variational
# stage: of the engine of a fit (.ae_irls_engine, which gives its cached rank-0 mode as `mode0`) and of a
# bootstrap replicate no refit start settles (.ae_mf_refit)
.ae_mode_at_rank <- function(prep, family, eff_link, Rr, symmetric, max_iter, tol, lowrank_method, linear_solver,
		ab_prior, pln_ve, init = NULL, mode0 = NULL) {
	if (pln_ve) {
		run <- function(ve, from) {
			.ae_irls_run(
				prep,
				family,
				eff_link,
				Rr,
				symmetric,
				max_iter,
				tol,
				lowrank_method = lowrank_method,
				init = if (is.null(from)) init else .ae_pln_mode_init(from$fit, ve),
				linear_solver = linear_solver,
				warm = !is.null(from),
				ab_prior = ab_prior,
				ve_fixed = ve,
				warm_retry = FALSE,
				vcov_mode = "coef"
			)
		}
		sr <- .ae_pln_ve_search(run, .ae_pln_ve_lo, ve_prior = ab_prior$ve_prior)
		ir <- sr$ir
		ir$fit$ve_search <- sr[c("ve", "objective", "curve", "evaluations")]
	} else {
		# normal: the first mode starts the variational stage, and the mode at its
		# settled noise variance is the one certified (.ae_gauss_evidence)
		gauss_start <- identical(family, "normal")
		# a binary rank of a directed one-mode network starts from the rank-0 mode, its factors at the leading singular pairs of that
		# mode's weighted working residual, or at the factors of a multistart start: the cold start
		# shrinks a product of moderate strength to zero, a fixed point the iteration does not leave
		spectral <- identical(family, "binary") && !symmetric && !isTRUE(prep$bip) && Rr > 0L && is.null(init$mu)
		if (spectral) init <- .ae_spectral_start(if (is.null(mode0)) .ae_mode_at_rank(prep, family, eff_link, 0L, symmetric, max_iter, tol, lowrank_method, linear_solver, ab_prior, pln_ve) else mode0(), Rr, init)
		ir <- .ae_irls_run(
			prep,
			family,
			eff_link,
			Rr,
			symmetric,
			max_iter,
			tol,
			lowrank_method = lowrank_method,
			init = init,
			linear_solver = linear_solver,
			warm = spectral,
			ab_prior = ab_prior,
			irls_maxit = if (gauss_start) min(max_iter, .ae_gauss_start_iters),
			vcov_mode = if (gauss_start) "none" else "coef"
		)
		if (gauss_start) {
			ir$stationarity$start_pass <- ir$stationarity$pass
			ir$stationarity$pass <- TRUE
			ir$fit$converged <- TRUE
		}
	}
	ir
}

# the iterations of an empirical-Bayes fit at the requested rank R, as closures that share the cached rank-0
# modes: mode0() (the rank-0 mode of the cold start), mode_rank(init, Rr) (the posterior mode at rank Rr),
# irls_once_from(init, mode) (refinement and retirement from a computed mode), irls_once(init) (the same from
# a start), settle(ir) (an iteration that did not settle continued) and irls_finish(ir) (the factor-scale
# uncertainty added)
.ae_irls_engine <- function(prep, family, eff_link, R, symmetric, max_iter, tol, lowrank_method, linear_solver,
		ab_prior, pln_ve, pair_cfg, vb_follows, zero_unit, bootstrap, build) {
	rank0 <- list()
	# the rank-0 posterior mode of the cold start, computed once: it is the rank-0 fit of a
	# retirement and the start of every binary rank of a directed one-mode network (.ae_spectral_start)
	rank0_mode <- NULL
	mode0 <- function() {
		if (is.null(rank0_mode)) rank0_mode <<- mode_rank(NULL, 0L)
		rank0_mode
	}
	# the posterior mode at rank Rr from `init`
	mode_rank <- function(init, Rr) {
		if (Rr == 0L && is.null(init) && !is.null(rank0_mode)) return(rank0_mode)
		.ae_mode_at_rank(prep, family, eff_link, Rr, symmetric, max_iter, tol, lowrank_method, linear_solver, ab_prior,
			pln_ve, init, mode0)
	}
	# the refinement of the mode `ir` at rank Rr
	refine_rank <- function(ir, Rr, mi = max_iter) {
		# every rank, settled or not, takes its refinement: retirement compares the lower bounds
		# of neighbouring ranks (R/ame_als_retire.R); the mode is kept for a longer refinement (settle)
		mode <- ir
		ir <- .ae_mf_stage(
			prep,
			ir,
			ab_prior,
			Rr,
			symmetric,
			eff_link,
			mi,
			tol,
			pair = pair_cfg,
			ve_fixed = pln_ve,
			defer_uncertainty = TRUE
		)
		# normal: evidence of the mode at the settled noise variance
		if (identical(family, "normal")) {
			ir <- .ae_gauss_evidence(
				prep,
				ir,
				ab_prior,
				Rr,
				symmetric,
				eff_link,
				max_iter,
				tol,
				lowrank_method,
				linear_solver
			)
		}
		ir$mode <- mode
		ir
	}
	# the iteration at rank Rr: posterior mode and its refinement; rank-0 iterations are cached
	# per start and shared
	irls_once_rank <- function(init, Rr) {
		if (Rr == 0L) {
			for (m in rank0) if (identical(m$init, init)) return(m$ir)
		}
		ir <- refine_rank(mode_rank(init, Rr), Rr)
		if (Rr == 0L) rank0[[length(rank0) + 1L]] <<- list(init = init, ir = ir)
		ir
	}
	# the iteration of a start (refinement and retirement) from its computed mode
	irls_once_from <- function(init, mode) {
		first <- TRUE
		run <- function(i0, Rr) {
			if (first && Rr == R) {
				first <<- FALSE
				return(refine_rank(mode, Rr))
			}
			irls_once_rank(i0, Rr)
		}
		.ae_retire_columns(run, init, R, symmetric, vb_follows, max_iter, formed = formed, unit = zero_unit)
	}
	# add the factor-scale uncertainty to the reported iteration only
	irls_finish <- function(ir) {
		if (!isTRUE(ir$stationarity$pass) || !isTRUE(ir$fit$eb_mf$record$converged)) {
			ir$mf_pending <- NULL
			return(ir)
		}
		.ae_mf_finish(ir)
	}
	# an unsettled rank kept for its lower bound, with the factor-scale uncertainty added, when
	# every quantity the fit reports can be formed at its last iterate; NULL otherwise, and
	# "bootstrap" when the call asks for a bootstrap, which needs a settled fit
	formed <- function(z, boot_ok = FALSE) {
		if (isTRUE(bootstrap) && !boot_ok) return("bootstrap")
		notes <- function() mget(c("failures", "fallbacks"), envir = .ae_notes, ifnotfound = list(NULL, NULL))
		put <- function(kept) for (k in names(kept)) assign(k, kept[[k]], envir = .ae_notes)
		# separated cells of the binary iterate, whose uncertainty refits have no optimum (.ae_mf_finish);
		# the notes of this trial assembly are dropped
		sep <- 0L
		if (identical(family, "binary")) {
			kept <- notes()
			pre <- tryCatch(build(z, z$fit, .ae_fit_rank(z$fit)), error = .lame_halt_through(function(e) NULL))
			put(kept)
			if (!is.null(pre)) sep <- .ae_separated_cells(pre, eff_link)
		}
		before <- notes()
		z <- .ae_mf_finish(z, separated = sep)
		after <- notes()
		out <- tryCatch(build(z, z$fit, .ae_fit_rank(z$fit)), error = .lame_halt_through(function(e) NULL))
		ok <- suppressWarnings(suppressMessages(.ae_fit_formed(out)))
		put(if (ok) after else before)
		if (ok) z
	}
	# retire the weakest column and refit until the iteration settles (R/ame_als_retire.R)
	irls_once <- function(init) {
		.ae_retire_columns(irls_once_rank, init, R, symmetric, vb_follows, max_iter, formed = formed, unit = zero_unit)
	}
	# an iteration that neither settled nor was kept by retirement: an unsettled mode is continued with
	# the reweighting map relaxed (.ae_irls_relax) and refined again, and a refinement stopped at its
	# iteration limit is run again with .ae_mf_extend times the budget; when that does not settle either,
	# the last iterate is the fit, with the record `unsettled` (a requested bootstrap then does not run)
	refine_more <- function(m, Rr, again = TRUE) {
		z <- if (again) refine_rank(m, Rr)
		rec <- z$fit$eb_mf$record
		if (is.null(z) || (!isTRUE(rec$converged) && identical(rec$termination, "iteration limit"))) {
			z <- refine_rank(m, Rr, mi = .ae_mf_extend * max_iter)
			z$fit$eb_mf$record$extended <- .ae_mf_extend
		}
		z
	}
	settle <- function(ir) {
		if (.ae_ir_settled(ir, vb_follows) || !is.null(ir$unsettled)) return(ir)
		Rr <- .ae_fit_rank(ir$fit)
		cand <- ir
		if (isTRUE(ir$stationarity$pass) && !is.null(ir$mode) &&
				identical(ir$fit$eb_mf$record$termination, "iteration limit")) {
			cand <- refine_more(ir$mode, Rr, again = FALSE)
			cand$retirement <- ir$retirement
			if (.ae_ir_settled(cand, vb_follows)) return(cand)
		}
		if (!isTRUE(ir$stationarity$pass) && !identical(family, "normal")) {
			# the relaxed loop continues the mode's own last iterate, not its refinement
			m0 <- if (is.null(ir$mode)) ir else ir$mode
			m <- .ae_irls_relax(m0, function(from, omega) {
				.ae_irls_run(
					prep,
					family,
					eff_link,
					Rr,
					symmetric,
					max_iter,
					tol,
					lowrank_method = lowrank_method,
					init = from,
					linear_solver = linear_solver,
					warm = TRUE,
					ab_prior = ab_prior,
					ve_fixed = if (pln_ve) m0$fit$ve,
					warm_retry = FALSE,
					vcov_mode = "coef",
					omega0 = omega
				)
			})
			if (!is.null(m)) {
				if (pln_ve) m$fit$ve_search <- m0$fit$ve_search
				cand <- refine_more(m, Rr)
				cand$retirement <- ir$retirement
				if (.ae_ir_settled(cand, vb_follows)) return(cand)
			}
		}
		stop_now <- .ae_ir_stop(cand)
		done <- formed(cand, boot_ok = TRUE)
		if (!is.list(done)) return(ir)
		done$unsettled <- c(
			list(rank = Rr, iterations = .ae_ir_stop_iterations(cand, stop_now$stage)),
			stop_now,
			list(elbo = .ae_ir_elbo(cand), elbo_lower = NA_real_, lower = "none")
		)
		done
	}
	list(mode0 = mode0, mode_rank = mode_rank, irls_once_from = irls_once_from, irls_once = irls_once,
		settle = settle, irls_finish = irls_finish)
}

# multistart on the IRLS path (.ae_run_irls()): the starts of .ae_multistart_starts(), compared and refined with
# the closures of .ae_irls_engine() `eng`. returns list(ir, fit, alternative): the kept iteration, its fit with
# the multistart record, and the best converged start at a materially different mode (NULL when there is none)
.ae_irls_multistart <- function(eng, ab_prior, prep, family, eff_link, R, symmetric, multistart, Z, seed, verbose,
		vb_follows, mode, longitudinal, call) {
	mode0 <- eng$mode0; mode_rank <- eng$mode_rank; irls_once_from <- eng$irls_once_from
	irls_finish <- eng$irls_finish; settle <- eng$settle
	alternative <- NULL
	# multistart on the IRLS path: keep the converged start with the lowest
	# objective at its own scales (.ae_irls_objective), or the highest Laplace
	# marginal likelihood for EB; raw deviance would favour the least-shrunk optimum
	n_starts <- if (multistart == "full") 8L else 4L
	starts <- .ae_multistart_starts(Z, R, symmetric, n_starts, seed)
	# a binary or count start is compared at its posterior mode, which is where its criterion is
	# formed (the Laplace marginal likelihood of the mode, or its objective), and only the kept start
	# is refined (with its retirement); when its refinement does not settle at the rank asked for,
	# the next start in the order of the criterion is refined. a normal start's evidence is formed
	# after its refinement (.ae_gauss_evidence), so every normal start is refined
	# the starts run on forked workers where cores are free, and are taken in their order
	ms_workers <- .ame_core_workers(n_starts)
	each_start <- function(fn) {
		if (ms_workers <= 1L) return(lapply(seq_len(n_starts), fn))
		recs <- .ae_fork_map(n_starts, fn, ms_workers)
		lapply(seq_len(n_starts), function(j) .ae_fork_take(recs[[j]], fn, j))
	}
	# the rank-0 mode the binary starts set out from, formed ahead of the starts
	if (ms_workers > 1L && identical(family, "binary") && !symmetric && !isTRUE(prep$bip) &&
			any(vapply(starts, function(s) is.null(s$mu), logical(1)))) mode0()
	modes <- each_start(function(j) mode_rank(starts[[j]], Rr = R))
	if (identical(family, "normal")) modes <- each_start(function(j) irls_once_from(starts[[j]], modes[[j]]))
	sel <- .ae_irls_select(modes, ab_prior)
	obj <- sel$value
	converged <- sel$converged
	irs <- modes
	order_j <- order(!converged, ifelse(is.finite(obj), obj, Inf))
	best <- order_j[1L]
	refined <- integer(0)
	for (j in if (identical(family, "normal")) integer(0) else order_j) {
		# a converged mode that coincides with one already refined (.ae_mode_same) has the same
		# refinement, which did not settle, so it is not refined again
		if (converged[j] && any(vapply(refined, function(i) converged[i] &&
				.ae_irls_distance(modes[[j]], modes[[i]]) < .ae_mode_same, logical(1)))) next
		refined <- c(refined, j)
		irs[[j]] <- irls_once_from(starts[[j]], modes[[j]])
		if (is.null(irs[[j]]$retirement) && .ae_ir_settled(irs[[j]], vb_follows)) {
			best <- j
			break
		}
	}
	if (identical(family, "normal")) best <- sel$best
	ir <- irls_finish(settle(irs[[best]]))
	fit <- ir$fit
	fit$multistart_sse <- obj
	fit$multistart_deviance <- vapply(modes, function(z) z$data_deviance, numeric(1))
	fit$multistart_distance <- vapply(modes, .ae_irls_distance, numeric(1), ref = modes[[best]])
	# the kept start reports the fit's coefficients, every other start those of the mode it was
	# compared at
	assemble_start <- function(z) {
		.ae_assemble(
			z$fit,
			prep,
			family,
			mode,
			symmetric,
			.ae_fit_rank(z$fit),
			longitudinal,
			call,
			Zwork = z$Z,
			link = eff_link,
			Wobs = z$W,
			estimate_rho = FALSE
		)
	}
	# the summary reads the coefficients and the product of each start
	start_summary <- function(j) {
		a <- assemble_start(if (j == best) irs[[best]] else modes[[j]])
		list(coefficients = a$coefficients, UVPM = a$UVPM)
	}
	pre <- if (ms_workers > 1L) .ae_fork_map(n_starts, start_summary, ms_workers)
	summ <- .ae_multistart_summary(function(j) {
		if (is.null(pre)) start_summary(j) else .ae_fork_take(pre[[j]], start_summary, j)
	}, n_starts, best)
	fit$multistart_coefficients <- summ$coefficients
	fit$multistart_product_distance <- summ$product_distance
	fit$multistart_selected <- best
	fit$multistart_converged <- converged
	fit$multistart_criterion <- sel$criterion
	# the warning compares the modes with the kept start's
	different <- converged & is.finite(fit$multistart_distance) & fit$multistart_distance > .ae_multistart_material
	sel$material <- any(different)
	sel$different <- different
	sel$excess <- obj - obj[best]
	if (verbose) {
		cli::cli_alert_info("Multi-start IRLS: {n_starts} starts; kept start {best}.")
	}
	# a converged start is a different optimum when its fitted predictor differs by more than one
	# deviance unit from the kept start's; the best of them is refined as the kept start was (a normal
	# start already is) once the kept fit is final, outside its record, and its reported coefficients
	# are compared with the kept fit's when that is assembled (.ae_multistart_compare)
	if (sel$material) {
		far <- which(sel$different)
		j_alt <- far[order(ifelse(is.finite(obj[far]), obj[far], Inf))[1L]]
		z_alt <- if (identical(family, "normal") || j_alt %in% refined) irs[[j_alt]] else
			tryCatch(.ae_notes_isolated(irls_once_from(starts[[j_alt]], modes[[j_alt]])), error = .lame_halt_through(function(e) NULL))
		coef_alt <- if (!is.null(z_alt)) tryCatch(.ae_notes_isolated(suppressWarnings(assemble_start(z_alt)$coefficients)), error = .lame_halt_through(function(e) NULL))
		alternative <- list(
			start = j_alt,
			coefficients = coef_alt,
			distance = fit$multistart_distance[j_alt],
			excess = sel$excess[j_alt],
			n_far = sum(sel$different),
			n_cmp = sum(sel$converged) - 1L,
			criterion = sel$criterion,
			gap = max(sel$excess[sel$different]),
			gap_log = max(sel$log_marginal[sel$best] - sel$log_marginal[sel$different])
		)
	}
	list(ir = ir, fit = fit, alternative = alternative)
}

# public estimators

#' Fast (MCMC-free) AME estimation for a cross-sectional network
#'
#' @description
#' Fits an additive and multiplicative effects (AME) model to a single
#' cross-sectional network without MCMC, producing fast estimates with standard
#' errors. The estimator is an empirical-Bayes / variational
#' estimator of the model that \code{\link{ame}} samples (see
#' \strong{Empirical-Bayes estimator} in Details); its \code{vcov()} and \code{confint()} are Laplace
#' approximations, and every reported variance component, actor effect, latent
#' position and product cell carries a standard error.
#'
#' Its iteration, which updates the coefficients and additive effects and the
#' latent factors in turn, adapts the \emph{iterative block coordinate
#' descent} estimator of the Social Influence Regression (SIR) model of
#' Minhas & Hoff (the algorithm implemented in \code{sir::sir_alsfit()} and
#' nicknamed "ALS" in that package) to the AME model. It is a port and
#' adaptation, not original \pkg{lame} methodology.
#'
#' @details
#' \strong{Sparse and dense binary networks.} A binary network whose observed density \eqn{d} (the share of
#' observed cells that are ties, the diagonal of a one-mode network left out, pooled over the periods of a panel)
#' has \eqn{\min(d, 1 - d) < 0.20} is fitted by the fast route with a warning (class
#' \code{"lame_fast_binary_density"}): there its slopes are pulled toward zero, its intercept is biased and its
#' intervals cover less often than stated, and the sampler (\code{\link{ame}}) is the better choice.
#'
#' The AME decomposition
#' \deqn{z_{ij} = \mu + \beta' x_{ij} + a_i + b_j + u_i' v_j + \epsilon_{ij}}
#' is conditionally linear: for fixed multiplicative factors \eqn{(U, V)} it is
#' linear in \eqn{(\mu, \beta, a, b)}, and for fixed \eqn{(\mu, \beta, a, b)}
#' each factor row solves a ridge regression under the factor prior. The fit
#' updates the two blocks in turn: the intercept, the coefficients and all the
#' additive effects, solved jointly and exactly in one system under the prior of
#' the effects (a design whose columns are aliased, or equal to a relative 1e-5, is
#' refused with an error of class \code{"lame_design_rank"} that names the aliased
#' columns and the one to drop: the iteration comes to rest only while the cross
#' products of the covariates keep about six digits), and the rows of the
#' latent factors. It runs in two stages, the posterior mode and the variational
#' posterior started from it, described in \strong{Empirical-Bayes estimator} and
#' \strong{Variational posterior} below. \code{tol} and \code{max_iter} set the stopping rules and the
#' budgets of both stages. A fit that does not settle is handled
#' by the rank rule of \strong{Choosing the rank} below: its weakest column is
#' retired, or it is continued from its last iterate and, when it still does not
#' settle, that iterate is returned with a warning of class \code{"lame_als_unsettled"}
#' whose message gives the state it stopped in (iteration limit, or no step that
#' lowers the objective) and the remedy.
#'
#' A normal response is fitted by the empirical-Bayes estimator of
#' \strong{Normal data (the Gaussian empirical-Bayes estimator)} below.
#' For \code{"binary"} and \code{"poisson"}, the estimator uses an IRLS
#' working-response path, so coefficients are on the requested
#' link scale (binary probit/logit, Poisson log). For \code{R > 0} the multiplicative factor block
#' of the IRLS families solves a penalized (MAP) sub-problem: each factor row
#' carries the ridge implied by the AME prior \eqn{[u_i, v_i] \sim N(0,
#' \Sigma_{uv})}, with the per-column prior scale estimated by an EM step (the
#' analog of the MCMC \eqn{\Sigma_{uv}} draw). This is what makes the estimate
#' well-defined: the \emph{unpenalized} rank-\code{R} binary MLE does not exist
#' under quasi-separation, and fitting it directly inflates every
#' coefficient (a runaway that grows with \code{R}, with the latent variance
#' diverging). With the penalty the latent variance does not run away.
#'
#' \strong{Empirical-Bayes estimator.} A binary, Poisson or normal fit treats the sender and
#' receiver effects as the MCMC \code{\link{ame}} / \code{\link{lame}} do, as
#' draws from a Gaussian prior \eqn{(a_i, b_i) \sim N(0, \Sigma_{ab})}{(a_i, b_i) ~ N(0, Sigma_ab)}
#' (an undirected fit has one effect per actor and a scalar variance, a
#' bipartite fit independent sender and receiver variances), instead of as
#' free fixed effects, and estimates the model by empirical Bayes in two
#' stages. The first is the posterior mode with a Laplace correction, in three
#' parts. (1) The IRLS working problem carries the penalty
#' \eqn{\sum_i \alpha_i' \Sigma_{ab}^{-1} \alpha_i}{sum_i alpha_i' Sigma_ab^(-1) alpha_i}, where \eqn{\alpha_i}{alpha_i}
#' is the actor's effects less the part its node covariates explain (the
#' node-covariate coefficients are fixed effects of the prior mean, as in the
#' MCMC model); the factor block is the penalised ridge above, whose scales are
#' updated by EM from the posterior second moments of the factors, an undirected
#' fit's too, except that a bipartite fit holds the factor of one mode at unit scale,
#' the prior of its variational stage below, and updates only the scales of the
#' other (with both scales free the product can move along \eqn{U c}, \eqn{V / c} at
#' almost no cost and the mode drifts). The mode held at unit scale is the one
#' with fewer actors; with as many actors in each, the one whose observed cells
#' have the larger sorted means by actor (then the larger sorted second
#' moments). The fit therefore does not depend on which mode the data put in
#' the rows: the fit of \code{t(Y)}, with the dyadic covariates transposed and
#' \code{Xrow} and \code{Xcol} exchanged, is the transpose of the fit of
#' \code{Y}, standard errors, bootstrap and refits included (the fit records a
#' transposition in \code{fit$orientation}). At every
#' reweighting step the intercept, the coefficients and all the effects are
#' solved jointly and exactly from dyad-level sums, in one dense system with no
#' centring step. (2) \eqn{\Sigma_{ab}}{Sigma_ab} is updated by an EM step from the
#' effects and their Laplace covariance, under the inverse-Wishart prior that
#' \code{lame()} puts on it for binary data: its probit-moment scale, read from
#' every period, and, for an undirected or a bipartite network, its weight of
#' \eqn{4 v}{4 v} pseudo-actors (\eqn{v \ge 1}{v >= 1} is 0.25 over the mean
#' Bernoulli variance of the moment fit). A directed network keeps the scale and
#' takes the weight \eqn{1 + (4 v - 1) / (1 + (n / 80)^4)}{1 + (4 v - 1) / (1 + (n / 80)^4)},
#' \eqn{n} the actors on its shorter side: about the sampler's weight for a small
#' network and about one actor for a large one (the sampler's weight, with its
#' diagonal scale, pulls the covariance of the sender and receiver effects toward
#' zero once the network is large); without a prior the update drives the
#' variance to zero on sparse networks and with a latent term. (3) The coefficients solve the
#' Laplace-marginal estimating equations instead of the penalised-fit ones: the
#' score of every cell loses half the derivative of the log determinant of the
#' effects' information (the integral over the effects). The latent factors
#' get the same cell correction, so one objective, the penalised deviance plus
#' that log determinant, is descended. This stage is what
#' \code{fit$irls_diagnostics} certifies and what the marginal likelihood
#' \code{fit$eb$log_marginal} (see \strong{Choosing the rank}) is evaluated at.
#' The mode of a binary directed one-mode fit at a latent rank starts from the rank-0 mode,
#' with its factors at the leading singular pairs of that mode's working residual averaged over
#' the periods with the reweighting weights (the other starts of \code{multistart} keep their
#' random factors and start from the same rank-0 mode); a start from the rank scores with the
#' factor ridge at the prior scale shrinks a product of moderate strength to zero, which the
#' alternating update does not leave.
#'
#' \strong{Variational posterior (the values an empirical-Bayes fit reports).}
#' The mode is the starting point of the second stage, not its result. The mode
#' of a latent factor that the data barely identify lies at the edge of a broad
#' posterior and is too large (it fits noise), which inflates the coefficient of
#' a covariate that follows the product and, one rank above the generating one,
#' the slope. The reported values (\code{a}, \code{b}, \code{U}, \code{V},
#' \code{UVPM}, the coefficients and the variance components) are those of a
#' Gaussian variational posterior of the sender and receiver effects and of the
#' factors, independent across actors and between the sender and the receiver
#' side of the factors; the coefficients and the variance components remain
#' empirical-Bayes point estimates. Under this posterior the predictor of a cell
#' has a mean, the fitted predictor, and a variance, that of the effects plus
#' that of the product,
#' \eqn{\hat u_i' \Omega_j \hat u_i + \hat v_j' \Sigma_i \hat v_j + \mathrm{tr}(\Sigma_i \Omega_j)}{u_i' Om_j u_i + v_j' Sig_i v_j + tr(Sig_i Om_j)}
#' (\eqn{\Sigma_i}{Sig_i} and \eqn{\Omega_j}{Om_j} are the posterior covariances
#' of a sender's and a receiver's factor row), and the score and the information
#' of the likelihood are expected over that Gaussian (nine-point Gauss-Hermite
#' quadrature) instead of taken at its mean. Every equation of the fit uses the
#' expected score and information, and the system of a factor row adds the
#' second moment of the other side (mean product plus covariance). The means
#' and these covariances are the stationary point of one objective, the expected
#' log likelihood less the Kullback-Leibler divergence to the prior, at the scale
#' of the prior of the factors; the step of the iteration is halved when the
#' objective would fall; a normal fit whose steps contract slowly starts each
#' iteration from the combination of its last iterates whose residuals cancel
#' best (Anderson mixing) and returns to the plain steps where that does not
#' help. Neither changes the fixed point. A fit without a
#' latent rank is variational too (the effects only). \code{fit$eb$estimator}
#' says which estimator produced the values (\code{"variational"}, or
#' \code{"laplace"} for the mode alone), \code{fit$eb$variational} records the
#' iteration (convergence, stop reason, number of iterations, the largest step a
#' full update would still take, the lower bound and its parts, and the scale of
#' the prior of the factors) and \code{fit$eb$factor_posterior} the covariances.
#' A fit whose mode or whose iteration stops short of its fixed point follows the
#' rank rule below: a column is retired, or the last iterate of the rank is
#' returned with a warning of class \code{"lame_als_unsettled"} that says which
#' stage stopped and why (\code{fit$eb$unsettled}); it is never replaced by the mode.
#'
#' \strong{The scale of the prior of the factors.} The rows of the factors have
#' a Gaussian prior whose covariance the data inform weakly where there are few
#' events per loading. The fit estimates it by the variational update of the
#' inverse-Wishart prior \code{ame()} and \code{lame()} put on it (\code{kappa0}
#' degrees of freedom and scale matrix \code{kappa0 * Suv0}, the data-scaled default of
#' \code{\link{ame}}), the inverse of the
#' posterior mean precision,
#' \eqn{(\Psi + SE) / (\mathrm{df} + n)}{(Psi + SE) / (df + n)}, with
#' \eqn{SE} the second moments of the stacked sender and receiver rows. What
#' second moments to use decides the result. The mean-field covariance of a row
#' counts the uncertainty of the other side twice (the second moment of the
#' other side in its system is the mean product plus the covariance) and is below
#' the covariance of the exact posterior; the update evaluated there drives the
#' scale to the floor of its hyperprior wherever the data are weak, and the
#' product and the coefficients that follow it with it. Against an exact Gibbs
#' sampler of the same model run at the same scale (fixed hyperparameters, 8
#' networks of 32 to 100 actors), the second moments of the rows were 4 to 19
#' percent below the sampler's at the mean-field covariances (on average 9.5).
#' The default evaluates the update at the cavity covariances,
#' \eqn{\Sigma_i = (\Lambda + \sum_j \nu_{ij} \hat v_j \hat v_j')^{-1}}{Sig_i = (Lam + sum_j nu_ij v_j v_j')^-1},
#' where \eqn{\nu_{ij}} is the cavity weight of the cell, the curvature of the log
#' likelihood integrated over its Gaussian predictor (the information the cell
#' adds about the row once the rest of the predictor is integrated out), and
#' these were from 9 percent below to 5 percent above the sampler's (on average
#' 3 below); they are the covariances
#' \code{fit$eb$factor_posterior} reports (the covariances of the fixed point of
#' the updates, from which the lower bound and a refit start, are kept beside
#' them as \code{Sig_mf} and \code{Om_mf}). The covariance of the stacked rows of a
#' directed network is isotropic, one scale and one correlation between the
#' sender and receiver position of an actor (the sampler's prior is a full
#' \eqn{2R \times 2R} matrix: the scale carries one dimension of its
#' uncertainty, see below); a bipartite fit has the priors of its sampler, the
#' factor of the mode held at unit scale (above) at unit scale and, for the
#' columns of the other, the scales of
#' \eqn{P = U G V'} with standard normal \eqn{G}: the sender rows seen by the
#' likelihood have covariance \eqn{G'G}, a Wishart matrix with \eqn{R} degrees of
#' freedom, and the scales of the columns are its ordered eigenvalues, which
#' repel each other (the density of the eigenvalues carries the product of their
#' differences), so a column the data say nothing about falls to the small
#' eigenvalues of that matrix rather than staying at the scale of the prior (a
#' binary bipartite fit reads the sender scales at the covariance of a row given
#' drawn receivers, \eqn{(\Lambda + \sum_j \nu_{ij} (\hat v_j \hat v_j' + \Omega_j))^{-1}}{(Lam + sum_j nu_ij (v_j v_j' + Om_j))^-1}:
#' at the cavity covariances such a column kept the variance of its prior, which
#' the probit latent scale takes as noise, and the coefficients grew with it); and an undirected fit the
#' prior of its sampler on each column (\eqn{U L U'} with \eqn{L_r \sim N(0, 1)} and
#' column precision \eqn{\psi_r} (gamma, shape 1, rate 1/2), so that a column of
#' the factor seen by the likelihood has variance \eqn{|L_r| / \psi_r}). The scale
#' is recorded in \code{fit$eb$variational$scale} (the rule, the scale, the
#' correlation of a directed fit, and the standard deviation of its logarithm).
#' \code{options(lame.eb_scale = "plugin")} selects the update at the mean-field
#' covariances with a full \eqn{2R \times 2R} covariance and the closed-form
#' rescaling of the factors that it needs. The
#' option, and \code{options(lame.eb_scale_uncertainty)} below, also govern the
#' static factors of a normal, binary or Poisson dynamic fit
#' (\code{lame(method = "als")}), not the persistence of its moving positions.
#'
#' \strong{Dyadic correlation.} A directed binary probit fit with the
#' empirical-Bayes estimator and \code{dcor = TRUE} (the default for directed
#' networks) takes the two cells of a dyad as one observation: the latent errors
#' of \eqn{y_{ij}} and \eqn{y_{ji}} are bivariate normal with correlation
#' \eqn{\rho}, and the likelihood of the pair is the bivariate normal
#' probability \eqn{\Phi_2(s_1 \eta_{ij}, s_2 \eta_{ji}; s_1 s_2 \rho)},
#' \eqn{s = 2y - 1}. The variational posterior is taken in that model. The
#' expected log likelihood of a pair, its score and its information (a
#' \eqn{2 \times 2} matrix: the cells of a dyad are not independent given the
#' predictors) are computed under the Gaussian posterior of the two predictors,
#' which are correlated through the effects of the two actors, by a
#' Gauss-Hermite rule of five nodes a side. The equations of the coefficients and
#' of the actor effects carry the cross information of the pairs, the rows of the
#' factors see the exact score of the pair, the cavity weights that set the scale
#' of the factors are those of the pair probability integrated over the predictors
#' (a bivariate normal probability in closed form), and \eqn{\rho} is estimated
#' with the other hyperparameters: at every iteration it moves to the posterior
#' mean of the quadratic approximation of the expected log likelihood in
#' \eqn{\rho} under the fast route's prior, \eqn{2\,\mathrm{Beta}(2, 2) - 1}
#' (density proportional to \eqn{1 - \rho^2}). The
#' value is \code{fit$VC["rho"]}, its posterior standard
#' deviation and the method are in \code{fit$rho_estimation}, and the
#' record of the pair model (the correlation, its score and curvature, the
#' number of pairs, the quadrature) is \code{fit$eb$pair}. Against the
#' sampler (80 simulated networks of 60 and 100 actors, one and four periods, ranks
#' 0 and 2, with correlations of 0, 0.3, 0.6 and 0.8) the correlation is within 0.02
#' of the sampler's posterior mean on average and within one posterior standard
#' deviation (0.04 to 0.1) in 79 of the 80 networks, where the post hoc correlation of
#' the independent-cell fit is 0.02 to 0.08 too high; the slope of a covariate is
#' within 0.2 sampler standard deviations of the sampler's on average, and its
#' standard error 1.01 to 1.02 times the sampler's standard deviation, with or
#' without the pair model. The factors of an independent-cell fit absorb reciprocity,
#' which the pair model attributes to \eqn{\rho}. The cost is the pair quadrature, in
#' proportion to the number of dyads and periods: 1 to 2.5 times the independent-cell
#' fit for one period (60 to 150 actors, ranks 0 and 2) and 2 to 4.5 times for four.
#'
#' \strong{Counts (Poisson).} A Poisson fit is the same estimator for the model that \code{\link{ame}} and
#' \code{\link{lame}} sample: a count is
#' \eqn{y_{ij} \sim \mathrm{Poisson}(e^{z_{ij}})}{y_ij ~ Poisson(exp(z_ij))} with
#' \eqn{z_{ij} = \eta_{ij} + e_{ij}}{z_ij = eta_ij + e_ij} and
#' \eqn{e_{ij} \sim N(0, v_e)}{e_ij ~ N(0, ve)}, where \eqn{\eta} is the predictor of the
#' sections above (coefficients, sender and receiver effects, latent product). An actor
#' without a count on a side keeps a finite effect, shrunk towards the prior mean as in
#' the sampler. The effects have the Gaussian prior of the
#' binary fit, with the scale that \code{ame()} and
#' \code{lame()} give counts, the variance across actors of the centred log row and column
#' rates (a half-count pseudo-observation keeps an empty actor finite), and the weight of
#' one actor: those rates carry the latent product and the count noise, so the scale lies
#' above the effect variance, and the sampler's weight of \eqn{\mathrm{round}(4 + 3 n / 100)}
#' actors would pull the estimate towards it;
#' the factors have the priors of the binary fit. A directed network in which only \eqn{m \le 3}{m <= 3} actors are
#' observed as senders, or as receivers, takes the weight \eqn{5 - m}{5 - m}: at one actor the update of the covariance
#' has no fixed point there and the variance of that side would grow without bound. The variance of the noise \eqn{v_e} is a
#' hyperparameter, estimated as the covariance of the effects is, by type-II maximum
#' likelihood: it is the value that maximises the Laplace marginal likelihood of the model
#' (\code{fit$eb$log_marginal}, the mode of the effects and the factors solved at that
#' value) plus the log density of its prior: none by default, since the likelihood of a count
#' network barely informs \eqn{v_e} and a scale would pull it, or, when \code{prior$s20} is
#' given, the inverse-gamma of one degree of freedom on that scale that \code{ame()} and
#' \code{lame()} give it. It is
#' \code{fit$VC["ve"]} and \code{fit$eb$ve}, and the objective it was found on is
#' \code{fit$eb$ve_search$curve}. The objective also charges the cells for the part of the posterior
#' variance of the latent product that the Laplace approximation omits (the products of the
#' covariances of the factors, which are the whole of that variance where the data inform the product
#' weakly), held at its value at the maximum; without it the factors take up part of the noise and
#' \eqn{v_e}{ve} falls short by about that variance. The stationarity condition of the maximum is the EM step
#' of the full conditional of \eqn{v_e},
#' \eqn{\sum E[e^2] / (N - 2)}{sum E[e^2] / (N - 2)} by default and
#' \eqn{(s_{20} + \sum E[e^2]) / (N - 1)}{(s20 + sum E[e^2]) / (N - 1)} under \code{prior$s20} (the sum running over the
#' observed cells, the dyads once for an undirected network, of the second moment of the
#' noise given the count), with the second moment taken, to the order of the Laplace
#' approximation, under the posterior of the predictor of the cell given all the
#' parameters; the step at the mode alone, or under the mean-field posterior of the
#' predictor, which is shrunk where the data inform the latent product weakly, is too
#' large (a count network with fewer than three nonzero counts per loading: 1.3 to 4.6 posterior
#' standard deviations above the sampler's, where the maximum of the marginal likelihood
#' is within 1). A count network without noise beyond the Poisson has a small positive estimate: the log density
#' of the default prior, \eqn{\log v_e}{log ve}, holds the maximum off zero (on ten plain Poisson networks of 30 actors
#' the estimate was 0.006 to 0.045), and the search does not go below \eqn{10^{-6}}. The maximum is found by continuation
#' on \eqn{\log v_e}: the mode is solved at 0.05, where every column of the latent product
#' is alive, and then at larger values until the objective falls, then at the vertex of the
#' parabola through the three points about its maximum, each warm from the nearest solved
#' mode (typically 8 to 10 modes, 5 to 30 reweighting steps each); a mode solved cold at a
#' large \eqn{v_e} loses a weakly supported column and keeps it lost at every smaller
#' value, on a lower branch of the marginal likelihood. The variational stage holds
#' \eqn{v_e} at the maximum, and a column the mode lost is restarted from the score of the
#' cells before it iterates. The cell has
#' everything the binary cell has. Its noise is integrated out, so that the log likelihood,
#' the score and the information of a count at the predictor \eqn{\eta} are those of the
#' Poisson-lognormal distribution (the information is positive: the log likelihood is
#' concave in \eqn{\eta}); they are the cumulants of the posterior of the noise given the
#' count, computed by an adaptive Gauss-Hermite rule centred at its mode (14 to 64 nodes,
#' by the size of \eqn{v_e}), with the derivative of the information that the Laplace
#' correction needs. The variational stage takes the expectation of the cell over the
#' Gaussian posterior of the predictor with the rule of the binary fit (nine nodes where
#' the predictor is uncertain, fewer where its variance is below 0.3), and the cavity
#' weight of a cell is the information of the Poisson-lognormal cell whose noise variance
#' is \eqn{v_e} plus the variance of the predictor. The linear predictor
#' \code{EZ} is on the latent log scale of the model (there is no shift by half the noise
#' variance), the mean of a count is \eqn{e^{\eta + v_e / 2}}{exp(eta + ve / 2)}, which
#' is what \code{fit$fitted}, \code{fit$YPM}, \code{fitted()} and \code{predict()} hold (the
#' plug-in mean, as the samplers report it; the posterior predictive mean of a count is not
#' finite in this model, and \code{plug_in = FALSE} returns the value the integration over the
#' predictor gives, \eqn{e^{m + (v + v_e) / 2}}{exp(m + (v + ve) / 2)}).
#' A network whose observed counts are all equal is refused, as on every route (class
#' \code{"lame_constant_network"}). The coefficients carry the samplers' Zellner prior, as those of
#' a binary fit do, so a covariate that the counts do not bound (one of one sign that is non-zero
#' only where every count is zero) gets a finite coefficient and a standard error from the prior,
#' and the fit warns (class \code{"lame_als_separation"}) and records it in
#' \code{fit$eb$coef_separation}. Rank evidence
#' (\code{fit$eb$log_marginal}) is the Laplace value of the Poisson-lognormal model.
#'
#' \strong{Dyadic correlation of counts.} A directed count network with
#' \code{dcor = TRUE} (the default for directed networks, as in \code{\link{ame}} and
#' \code{\link{lame}}) takes the two counts of a dyad as one observation at the fitted
#' state: the noises \eqn{(e_{ij}, e_{ji})} are bivariate normal with variance \eqn{v_e} and
#' correlation \eqn{\rho}, and the pair has the bivariate Poisson-lognormal probability. The
#' effects, the factors and \eqn{v_e} are fitted with independent cells (they agree with the
#' sampler's, see below); the pair stage then gives (1) \eqn{\rho}, the posterior mean, under
#' the prior the samplers share, of the profile of the pair probability at the fitted predictors,
#' reported as \code{fit$VC["rho"]} with its standard deviation in \code{fit$rho_estimation}, and (2)
#' the information of the pairs: the pair probability integrated over the Gaussian posterior
#' of the two predictors is the pair probability with the noise covariance plus their
#' covariance, and its curvature in the two means (two diagonal weights and a cross weight,
#' negative for a positive correlation) enters the covariance of the coefficients, so that the
#' standard error of a covariate that is the same in the two cells of a dyad is not understated
#' (\code{fit$eb$pair} records the correlation, its precision, the number of pairs and the
#' cross weights). The pair stage costs 13 to 22 evaluations of the pair probability of every
#' dyad; \code{dcor = FALSE} leaves it out: the model has no dyadic correlation and
#' \code{fit$VC["rho"]} is 0, as in a sampler fit with \code{dcor = FALSE}, while the correlation
#' of the working residuals of the pairs is kept in \code{fit$rho_working} (which holds it in either
#' case). Undirected and bipartite networks have no pair of cells.
#'
#' \strong{Evidence for counts.} Against the sampler (29 simulated count networks of 30 to
#' 50 actors, one and four periods; directed, bipartite and undirected, ranks 0 to 3, mean counts
#' 0.3 to 31, noise variances 0.05 to 2, empty actors, node covariates and reciprocity 0 to 0.8;
#' \code{ame()} / \code{lame()}, 30,000 scans after the burn-in) the slopes are within
#' 0.35 posterior standard deviations of the posterior means (median 0.05) and the intercepts within 0.38, the standard errors are 0.99 to 1.09 times the
#' posterior standard deviations of the slopes (mean 1.04) and 0.97 to 1.02 times those of the
#' intercept of a cross-section, \code{va} and \code{vb} are within 0.3 posterior standard
#' deviations and \code{ve} within 0.5 (median 0.07), the actor
#' effects differ from the posterior means by a median 0.029 of their standard deviation,
#' and the correlation of a directed network is
#' within 0.027 of the sampler's (median 0.010 and at most 1.2 of its posterior standard
#' deviations). Without the pair stage the
#' standard error of a slope was 0.77 to 0.87 of the sampler's for dense counts with a covariate
#' that is the same in both cells of a dyad and a reciprocity of 0.6 to 0.8. On 1,500 simulated
#' networks (25 designs of 60: 30 to 60 actors, mean counts 0.1 to 20, noise variances 0.1 to 1.5,
#' ranks 0 to 3, directed, bipartite and undirected, one and four periods, reciprocal designs
#' with a symmetric covariate, and ranks above the generating one) the fit converged in every
#' network, the slope had a bias of
#' 0.6 percent on average (4.7 at most, with 30 actors, mean count 0.1 and noise variance 1.5)
#' and its 95 percent interval covered the
#' truth in 95.5 percent of the networks (88 to 100 by design). The central 50 and 90 percent predictive intervals of 17,150
#' held-out cells (10 percent of the cells of 70 networks of seven designs) covered 51 to 54 and 90
#' to 91 percent of the observed counts, with no departure of the randomised probability integral
#' transform from uniformity except at rank 3 with 3.0 nonzero counts per loading (Kolmogorov-Smirnov
#' p = 0.007). The lowest rank within one unit of the largest Laplace value was the generating rank
#' in 142 of 144 networks of 50 actors, and the rank of the largest value in 143 (each rank is
#' compared at the noise variance that maximises its own marginal likelihood).
#'
#' \strong{Counts with little information about the latent product.} With fewer than about
#' three nonzero counts per factor loading (\code{fit$eb$variational$information["per_loading"]}) the
#' variational posterior shrinks the product. Below 2.1 units of the information-weighted signal per loading
#' (\code{fit$eb$variational$information["signal_per_loading"]}) the data barely determine the product; the fit reports it with
#' its standard errors, and \code{print()} states the statistic and the threshold (see
#' \strong{Choosing the rank of a normal fit}). The noise variance does not
#' take up what the shrunk product leaves: on 22 networks of 40 and 50 actors at ranks 2 and 3
#' (1.1 to 6.6 nonzero counts per loading) \code{ve} is within 0.41 posterior standard deviations of
#' the sampler's (mean 0.18; the step of the variational iteration itself was above it by 1.3 to 4.6,
#' 2.6 on average, below three nonzero counts per loading), on 60 networks of 50 actors at rank 3 and 2.8 nonzero
#' counts per loading it averaged 0.412 for a truth of 0.40 (0.406 at 4.2), and at a rank above the
#' generating rank it is within 0.6 posterior standard deviations of the sampler's (32 networks; 4 percent below it on average). The variational
#' posterior shrinks a product the data determine a little more than the sampler does: its norm is 0.95 to 0.98
#' of the norm of the sampler's posterior mean product (\code{lame()}, whose prior of the factors is
#' the fit's) from 2.6 nonzero counts per loading and 0.80 to 0.90 up to 2.1 (against \code{ame()},
#' whose prior of the factors is tighter: 0.89 to 0.98 and 0.65 to 0.85); it is as close to the
#' generating product as the sampler's posterior mean is (root mean squared difference 0.99 times the
#' sampler's on average, 0.92 to 1.06 on the 22 networks), the mean of the predictor of a cell differs
#' from the sampler's by 0.15 of the sampler's posterior standard deviation (root mean square over the
#' cells, averaged over the networks; at most 0.23), and its variance is 0.92 of the sampler's (0.74
#' to 1.03). With about one nonzero count per loading or fewer the iteration still settles: on 54 networks of 40 actors at
#' ranks 1 to 3 with 0.3 to 3.6 nonzero counts per loading every fit converges, none collapses a column of its product, and one, at rank 3
#' with 0.6 nonzero counts per loading, retires a column (see \strong{A rank the data do not support}); \code{ve} averages
#' 0.39, 0.35 and 0.39 at ranks 1, 2 and 3 for a truth of 0.40. The product correlates with the truth at 0.83 on average at
#' rank 3 and 2.8 nonzero counts per loading.
#'
#' \strong{Normal data (the Gaussian empirical-Bayes estimator).} A normal fit is the same estimator for the model that \code{\link{ame}} and \code{\link{lame}} sample,
#' \eqn{y_{ij} = \mu + \beta' x_{ij} + a_i + b_j + u_i' v_j + e_{ij}}{y_ij = mu + beta' x_ij + a_i + b_j + u_i' v_j + e_ij} with
#' \eqn{e_{ij} \sim N(0, s^2)}{e_ij ~ N(0, s2)}, and it is the estimator of the binary and count fits with the one cell in
#' which everything is exact. The cell of a normal response has the working response \eqn{y} itself, the weight
#' \eqn{1 / s^2}{1 / s2} and the score \eqn{(y - \eta) / s^2}{(y - eta) / s2}; its information does not depend on the predictor, so
#' the Laplace correction of the coefficients vanishes and the Laplace approximation of the coefficients and the effects is
#' not an approximation: at \code{R = 0} the fit is the posterior mean (the best linear unbiased prediction) of the
#' linear Gaussian model at the fitted hyperparameters, and \code{vcov()} is its generalised least squares covariance
#' (checked against an independent computation to 1e-6 in the tests). The effects have the Gaussian prior
#' \eqn{(a_i, b_i) \sim N(0, \Sigma_{ab})}{(a_i, b_i) ~ N(0, Sigma_ab)} and an inverse-Wishart prior on \eqn{\Sigma_{ab}}{Sigma_ab}
#' with the scale that \code{ame()} and \code{lame()} give a normal response, the mean variance of the row and the column means
#' of the centred response. That scale carries the noise and the latent product and lies above the effect variance, so the
#' prior has the weight of one actor once the shorter side of the network has more actors than the sampler's weight
#' \eqn{\mathrm{round}(4 + 3 n / 100)}{round(4 + 3 n / 100)} (\eqn{n} the actors of the larger mode), and the sampler's weight otherwise (at least \eqn{5 - m}{5 - m} in a directed network
#' with only \eqn{m \le 3}{m <= 3} actors observed as senders, or as receivers, where the update has no fixed point at a smaller weight). The coefficients are flat, and the node
#' covariates are fixed effects of the prior mean of the effects. The variance of the noise \eqn{s^2}{s2} is a hyperparameter with the
#' sampler's inverse-gamma prior of one degree of freedom on the scale \code{prior$s20}, by default the variance of the
#' observed responses. \eqn{s^2}{s2} and \eqn{\Sigma_{ab}}{Sigma_ab} are the fixed points of the EM images that the samplers draw from
#' (the posterior mean of the inverse-gamma and inverse-Wishart full conditionals), formed from the posterior second
#' moments, so that they are net of the degrees of freedom the effects and the factors use:
#' \eqn{s^2 = (s_{20} + \sum E[e^2]) / (N - 1)}{s2 = (s20 + sum E[e^2]) / (N - 1)} with
#' \eqn{E[e^2] = (y - m)^2 + v}{E[e^2] = (y - m)^2 + v} (\eqn{m} and \eqn{v} the mean and variance of the predictor of the cell
#' under the posterior) at \code{R = 0}. With a latent rank the numerator also takes the noise that the factor columns
#' absorb beyond their regular share (the excess of their singular values over the edge of the noise spectrum), and the fit
#' is solved again with \eqn{s^2}{s2} held at the new value, for up to five rounds, until it moves by less than 1e-4
#' relative. The factors of a latent rank are the variational posterior of the binary fit, with its cavity rule for the scale of their
#' prior and the priors of the samplers (a directed network the shared prior of \code{ame()} and \code{lame()}, whose scale is
#' that of the effects). The fitted values are the posterior means of the predictor; the response is Gaussian, so they are
#' also the predictive means.
#'
#' \strong{Dyadic correlation of normal data.} A directed normal network with \code{dcor = TRUE} (the default) takes the two
#' cells of a dyad as one bivariate normal observation with covariance
#' \eqn{s^2 [[1, \rho], [\rho, 1]]}{s2 [[1, rho], [rho, 1]]}. Everything is in closed form: the information of a pair is the constant matrix
#' \eqn{[[1, -\rho], [-\rho, 1]] / (s^2 (1 - \rho^2))}{[[1, -rho], [-rho, 1]] / (s2 (1 - rho^2))}, whose cross weight enters the equations of
#' the coefficients and of the effects (the estimates are generalised least squares), the rows of the factors see the exact score of
#' the pair, the cavity weights of the factor scale are those of the pair density integrated over the predictors, and
#' \eqn{\rho}{rho} takes its posterior mean under the fast route's prior (density proportional to \eqn{1 - \rho^2}{1 - rho^2}), computed on a
#' fine grid from the sufficient statistics of the pairs and not by a quadratic approximation. The variance of the noise is estimated from
#' the whitened pairs. The value is \code{fit$VC["rho"]}, its posterior standard deviation and method are in
#' \code{fit$rho_estimation}, and the record of the pair model in \code{fit$eb$pair}. \code{dcor = FALSE} fits independent
#' cells with no dyadic correlation (\code{fit$VC["rho"]} is 0) and keeps the correlation of the residuals of the pairs in
#' \code{fit$rho_working}; undirected and bipartite networks have no pairs.
#'
#' \strong{Standard errors of normal fits.} \code{vcov()} is the Laplace covariance of the coefficients jointly with the
#' effects and the factors, built from the information of the Gaussian cell: the weight \eqn{1 / s^2}{1 / s2} and the cross weight of the
#' pairs, not the cavity weight that sets the scale of the factors. The information of a Gaussian cell is the same whatever
#' the predictor, so integrating the variance of the predictor into the weight counts it twice: with the cavity weights the standard errors of the
#' dyadic coefficients were 1.05 to 1.13 times the sampler's posterior standard deviations at ranks 1 to 3, with the
#' information of the cell 0.97 to 1.02. Node-covariate and intercept coefficients are covered too, and the part of
#' the uncertainty that comes from the scale of the prior of the factors is added as for the other families.
#' Beyond the designs above the intervals keep their level: on 1,000 simulated normal panels (200 a cell: 40 actors with 8 and
#' 12 periods at ranks 0 and 2, and 120 actors with 4 periods at rank 2; a dyadic covariate, a row and a column covariate, dyadic
#' correlation 0.3) the 95 percent Laplace intervals covered the dyadic coefficient in 0.943 of the panels (cells 0.915 to
#' 0.965), the row and column covariates in 0.959 and 0.956 (0.935 to 0.975) and the intercept in 0.950 (0.935 to 0.955); the Monte Carlo
#' standard error of a pooled figure is 0.007 and of a cell 0.015 to 0.020. The intervals of the variance of the noise and of
#' the dyadic correlation were checked the same way on 11,200 simulated networks (200 a cell: 30 and 60 actors, ranks 0 to 2, a
#' product from far below to far above the signal threshold, dyadic correlation 0, 0.5 and 0.9, and fits without dyadic
#' correlation): the 95 percent interval of \eqn{\rho}{rho} covered the truth in 0.94 to 0.995 of the networks of a cell, and that of
#' the variance of the noise in 0.945 to 0.995, but for one cell at 0.895 (30 actors at rank 2 with the product at the threshold).
#'
#' \strong{Choosing the rank of a normal fit.} \code{fit$eb$log_marginal} is the Laplace approximation to the log marginal
#' likelihood of the independent-cell model at the posterior mode, solved from the variational state with the variance of
#' the noise held at its fitted value and to a scaled score of 0.01 (the log marginal likelihood moves by at most
#' \eqn{m s^2 / 2} from the mode, 0.05 for the 1,000 effects and factor entries of 170 actors at rank 2); it is exact at
#' \code{R = 0}, and it is the value of \strong{Choosing the rank}. The mode is the one \code{fit$irls_diagnostics} certifies.
#' \code{fit$eb$variational$information} measures the signal of the fitted product in noise variances per loading (for a binary
#' or count fit, \code{signal_per_loading}: the product weighted by the information of each cell, which is the same quantity
#' with the fisher weight of the cell in place of \code{1 / ve}). Below 2.1, in every family,
#' the data do not determine a product of that rank: the sampler's posterior mean product is shrunk towards zero and the
#' variational mean is not, so its size is not the posterior's. A static fit reports such a product with the standard
#' errors of its cells and positions (\code{fit$UVPM_sd}, \code{fit$U_sd}; below the threshold the position sds of a
#' directed or bipartite fit are at least the variational sd of each row with the spread the row takes from the
#' uncertainty of the other side added, and an undirected fit, whose eigenvalue signs and eigenvector directions the data
#' then do not determine, reports the interval \code{fit$L_ci} of each eigenvalue whose share of the statistic (split over
#' the columns by squared eigenvalue) is below the threshold on both signs and its position sds of at least the
#' error of a direction uniform over the centred unit vectors and product cell sds that carry that direction and the
#' undetermined sign, whichever side of the threshold the fit as a whole is), which \code{print()} and \code{summary()} note. Their 95\% intervals covered
#' the centred product in 94 to 98\% of the cells of weak rank-2 products (column scale 0.35; normal, binary and count
#' networks of 25 to 60 actors, 100 to 200 networks each).
#' The dynamic estimator of a normal panel (\code{lame(method = "als")} with \code{dynamic_ab}, \code{dynamic_beta} or
#' \code{dynamic_uv}) records the same statistic in \code{fit$eb$information} and reports a product below the threshold
#' with its cell errors, noting it in \code{fit$eb$product_weak} (the same threshold for static factors and 1.3 per loading of
#' a period for moving positions).
#'
#' \strong{Scale of a normal response.} The iteration works in the units of the response: its tolerance is relative to the
#' standard deviation of the response and the floors of the variances are relative to its variance. The priors of the factors
#' are the samplers' and, like them, written in the unit of the response (\code{R/normal_scale.R}): the rows of a directed
#' network have the typical size of the additive effects (the square root of the mean variance of the row and column means of
#' the centred response) as the scale of their prior, the interaction matrix of a bipartite network and the weights of an
#' undirected one have the variance of the response as the variance of theirs. So the fit of \code{c * y} is the fit of
#' \code{y} in other units: on simulated networks of every kind at ranks 0 and 2 the coefficients, the variance components,
#' the effects and the product of \code{c * y} are \code{c} (or \code{c^2}) times those of \code{y} to 1e-13 for \code{c} of
#' 1e-3 and 1e3, an undirected panel without factors to 5e-5 (its stop rule), and the standard errors, which carry two refits
#' of the scale of the factors, to 1e-3. A response
#' without variation is refused (class \code{"lame_constant_network"}); one with a standard deviation outside 1e-6
#' to 1e8, beyond the conditioning of the compiled updates, is fitted in units of its standard deviation and returned in
#' its own units (\code{fit$meta$response_scale} records the divisor).
#'
#' \strong{Validation of normal fits.} Against the samplers' posterior means (55 simulated networks of 30 to 50 actors a side,
#' directed, undirected and bipartite, ranks 0 to 3, 38 against \code{\link{ame}} and 17 against \code{\link{lame}} fits, 12 of one
#' period and 5 of four periods, of 20,000 scans after 3,000 of burn-in), the 245 coefficients lie within 0.28 posterior standard
#' deviations (mean 0.04), the Laplace standard errors are 0.91 to 1.05 times the posterior standard deviations (mean 1.00;
#' the intercept of a fit with a latent product is reported as the samplers report it, see Details: on 44 further networks of
#' this design, 36 against \code{ame} and 8 against \code{lame} fits of four periods, it lies within 0.07 posterior standard
#' deviations of the sampler's with a standard error 0.99 to 1.05 times the posterior standard deviation, and on 12 networks
#' whose positions have means of 0.5 and -0.5 within 0.05 with a standard error 0.99 to 1.14 times it), the
#' variance of the noise is within 0.95 posterior standard deviations, the variances of the sender and receiver effects within 0.16 and
#' the dyadic correlation within 0.45. On 103 simulated networks of 40 actors a side (the 55 above with 48 more of weak and
#' moderate signal; 89 with a latent rank, 1 to 3, directed, undirected and bipartite; against \code{\link{ame}} and
#' \code{\link{lame}} fits of 20,000 scans) the norm of the double-centred product is 0.993 to 1.146 of the sampler's posterior
#' mean product where the fit has at least 2.1 noise variances of signal per loading (39 networks; correlation of the products
#' 0.984 to 1.000). Below (50 networks) the undirected fits are 1.37 to 6.9 times the sampler's (0.31 to 1.73 per loading),
#' the directed and bipartite ones 1.08 to 5.0 below 0.7 per loading and 1.01 to 1.25 from 0.7: the sampler's posterior mean is
#' shrunk towards zero and the mean field is not. Every network from 1.99 per loading has a norm within 0.9 to 1.15 of the
#' sampler's, and the largest that does not is at 1.73 (pooled with binary and count networks, the threshold is 2.1).
#' Evaluating the update of
#' the scale of the prior at the posterior mean of the inverse-Wishart (\code{options(lame.eb_scale_stat = "mean")}) or at the
#' mean-field second moments does not close the gap (median 2.25 and 1.74 times the sampler's below one per loading, against
#' 2.14). The coefficients of the fits below 2.1 lie within 0.30 posterior standard deviations of the sampler's, with standard
#' errors 0.93 to 1.05 times its posterior standard deviations. On 47 Poisson-lognormal networks of 40 actors a side with a
#' latent product (directed, undirected and bipartite, ranks 1 and 2, against \code{\link{ame}} fits of 20,000 scans) the
#' nonzero counts per loading do not measure the information about the product: a fit with 13 nonzero counts per loading had
#' 7.5 times the norm of the sampler's product. The information-weighted signal does: below 2.1 the count products are up to
#' 7.5 times the sampler's (median 1.87), and these fall below the threshold; from 2.1 the norm is 0.94 to 1.12 times the
#' sampler's (20 networks). In repeated sampling (21 designs of 100 to 200 networks,
#' 4,100 networks and 19,700 coefficient fits: every kind, ranks 0 to 3, 20 to 80 actors, one and four periods, 20 percent
#' missing cells, a rank above the generating one and a weak product) the 95 percent Laplace intervals cover 95.2 percent
#' (dyadic coefficients 95.1, node covariates 95.9, intercept 94.3; designs from 94.1 to 96.7). The rank with the largest
#' \code{fit$eb$log_marginal} is the generating rank in all of the networks (252 networks of 40 actors, generating ranks
#' 0 to 2) with at least 8 noise variances of signal per loading, in 95 percent from 4 to 8, 89 percent from 2 to 4, 50
#' percent from 1 to 2, and in none below 1, where it picks a smaller rank; it picked a larger rank than the generating one in
#' one network (a rank-0 network). Of 300 random designs (10 to 60 actors, one and three periods, up to 30 percent missing
#' cells, fitted ranks 0 to 3 against generating ranks 0 to 2), all 300 fit: the two that the iteration did not settle at rank 3
#' (undirected panels of 14 and 10 actors over generating ranks of 0 and 1, a limit cycle of the scales of the columns) retire two
#' columns (the rank-1 fit) and converge at rank 3 under the priors in the unit of the response.
#'
#' \strong{Speed.} The quadratures of the empirical-Bayes fit (the expected
#' working problem of a cell and of a pair of cells, the cavity weights, the
#' bivariate normal probability of the pair likelihood, the log-domain integral
#' for its small values) and the sums over the panel that its equations need run
#' in compiled code; the reference implementations are kept in R and agree with
#' the kernels to rounding (typically 1e-12, and 1e-9 at worst on realistic
#' predictors). The kernels split their cells and pairs over OpenMP threads where
#' the platform has them: by default as many as the cores left free
#' (\code{getOption("lame.cores")} if set and otherwise all cores but one, at
#' most 8 and at most \code{OMP_NUM_THREADS} when that is a positive whole
#' number; while the chains of \code{\link{ame}}
#' or \code{\link{lame}} run, the share of a chain, at most 4), and
#' \code{options(lame.als_threads = k)} sets \code{k}; the estimates do not
#' depend on it. Threads and workers together stay within 2 while \code{R CMD check}
#' runs and within \code{OMP_THREAD_LIMIT} when that is a positive whole number. The starts of \code{multistart} and the replicates of a
#' bootstrap run on forked workers on Unix, at most one per start or replicate,
#' as many as the cores left free up to 8 and up to \code{OMP_NUM_THREADS} (up to \code{k} with
#' \code{options(lame.cores = k)}), and one after another on Windows and inside a
#' forked process; the estimates do not depend on the number of workers. In
#' a forked worker
#' (\code{parallel::mclapply()}, the chains of \code{\link{ame}} and
#' \code{\link{lame}}, the workers above) the kernels run on one thread. The
#' dense solves of the effect step (a Cholesky inverse of the stacked
#' sender and receiver effects, 600 by 600 at 300 actors) are the cost of a large
#' panel and run in the BLAS of the R installation, whose speed sets that cost.
#'
#' \strong{Standard errors.} \code{vcov()} and \code{confint()} return the
#' Laplace approximation to the covariance of the coefficients: the inverse
#' penalised information of all the parameters (coefficients, effects and
#' factors) at the cavity weights (for a normal fit the information of the Gaussian cell,
#' \strong{Standard errors of normal fits}), with the second moments of the factors in the
#' curvature of the other side, plus the part of the uncertainty that comes from
#' the scale of the prior of the factors. The logarithm of the scale has, to the
#' second order, a normal posterior whose precision is the information of the
#' data about it (the derivative of the log marginal likelihood in the log scale,
#' \eqn{(\mathrm{tr}(\Sigma^{-1} SE) - n p) / 2} at the cavity second moments,
#' from two refits at the scale times \eqn{e^{\pm 0.15}}) plus that of the
#' hyperprior; the coefficients move with it by \eqn{J = d\theta / d \log s}, and
#' the covariance gains \eqn{J J' / c}. This is one dimension of the uncertainty of the
#' scale (the sampler's covariance of the rows is a full matrix, with 10 free
#' parameters at \eqn{R = 2}); \code{options(lame.eb_scale_uncertainty = FALSE)}
#' leaves it out.
#'
#' A binary fit's standard errors also carry the uncertainty of its variance
#' components \eqn{\phi} (the covariance of the actor effects and, when it is
#' estimated, the dyadic correlation): the coefficients are those at the estimated
#' \eqn{\phi}, so the covariance gains \eqn{J \Sigma_\phi J'} with
#' \eqn{J = d\theta / d\phi} from refits at each component moved by \eqn{\pm 0.15}
#' of its size with \eqn{\phi} held, and \eqn{\Sigma_\phi} the inverse of the
#' curvature of the bound in \eqn{\phi} (the correlation's own variance that of
#' its posterior); \code{options(lame.eb_scale_uncertainty = FALSE)} leaves this
#' out as well. When the refits of either term fail (one does not converge, or the
#' curvature is not positive), they are run once more at half the step with four
#' times the iteration budget; a term whose second refits fail too is left out, with
#' the warning of class \code{"lame_als_numerical_fallback"}. Which of these gave each
#' term is recorded in \code{fit$eb$variational$uncertainty_terms}. A count fit's
#' standard errors carry the uncertainty of its noise variance \code{ve} in the same way,
#' from refits at \code{ve} times \eqn{e^{\pm 0.1}} and the variance of \eqn{\log v_e} that the
#' curve of its search gives (\code{options(lame.eb_scale_uncertainty = FALSE)} leaves it out
#' too). \code{fit$eb$vcov_includes} names the terms a fit's standard errors carry, and
#' \code{print()} and \code{summary()} state them.
#'
#' \strong{A rank the data do not support.} A sparse count network at a rank above
#' what it supports (or a network with no signal at all) leaves the iteration at that rank
#' with no stationary point the data determine: a column the data barely inform keeps a
#' live scale, its rows are fitted at the scale of the prior and their second moments are the
#' prior's, so that the posterior mode drifts (the largest score of the stationarity
#' certificate rises with every accepted step) or the variational iteration stops improving
#' at a residual of a few thousandths, or enters a limit cycle in the scales of the columns.
#' Such a fit is not refused. The five-node rule of the
#' pair likelihood of a directed binary network integrates a dyad to less than the gain of a step
#' near the fixed point where the rows are weakly informed, which is a limit of the
#' quadrature as often as of the data: a stall of the pair rule is first refined, to seven
#' and then to nine nodes a side, from the state it reached (\code{fit$eb$pair$refined}). An
#' iteration that is still not settled retires its weakest column, the one with the smallest
#' norm of the product \eqn{\|u_k\| \|v_k\|} (the smallest \eqn{|l_k|} of an undirected fit),
#' when the fit of the next rank down, which starts from the other columns, has a variational
#' lower bound at least as high; this repeats while the iteration does not settle. A rank whose
#' lower bound is above that of the next rank down keeps its columns: when its coefficients,
#' standard errors, positions and fitted values can all be formed and are finite at its last
#' iterate, that iterate is the fit, with a warning of class \code{"lame_als_unsettled"} that
#' names the stage that stopped (the posterior mode or the variational refinement) and why (the
#' iteration limit, or no improving step) and, after an iteration limit, says that a larger
#' \code{max_iter} continues the fit. A binary fit whose latent factors fit observed cells
#' with probability 1 that the rest of its predictor does not is separated there (the count is
#' \code{fit$eb$unsettled$separated}): the warning says so and points to a lower rank or the
#' sampler. \code{fit$eb$unsettled} records it, \code{fit$converged} is \code{FALSE}, and the
#' Laplace evidence \code{fit$eb$log_marginal}, defined at a settled mode (for a normal fit, at
#' the settled noise variance of the variational stage), is \code{NA} when the posterior mode
#' did not settle or the family is normal. When some of them cannot be formed, or the call asks for
#' a bootstrap (\code{bootstrap > 0}, which needs a settled fit), the fit of the next
#' rank down, already computed, is returned (and the rule goes on from it), with a retirement
#' message that says the rank did not converge. The fit is the one of the rank it reached: \code{fit$R} is that
#' rank, \code{fit$R_requested} the rank asked for, \code{fit$eb$retirement} the record, and
#' the evidence, the standard errors and the factors are those of the effective rank;
#' the fit says so with a message of class \code{"lame_als_retirement"} when it is made, and
#' \code{print()} and \code{summary()} say what was retired. A fit that still does not settle
#' with no column left, or that ran out of a \code{max_iter} below the default of 200 (a bound
#' the caller chose: the iteration may only need more steps, so it is not reduced in rank), is
#' continued from its last iterate: an unsettled posterior mode with its reweighting map relaxed,
#' halving the relaxation until it settles (\code{fit$irls_diagnostics$relaxed}), and a
#' refinement stopped at its iteration limit with five times its budget
#' (\code{fit$eb$variational$extended}). One that still does not settle is returned at its last
#' iterate with the warning \code{"lame_als_unsettled"} and the record \code{fit$eb$unsettled}
#' (\code{lower = "none"}); it is refused (class \code{"lame_als_convergence"}) only when its
#' estimates and standard errors cannot be formed there. A count network of 40 actors at rank 3 settles by retiring a
#' column (rank 2).
#'
#' A rank that settles with columns that carry no product (every cell of \eqn{u_k v_k'} below
#' \eqn{10^{-4}} on the scale of the linear predictor, or \eqn{10^{-4}} standard deviations of the
#' response for a normal fit, whose product is in the units of the response) is not kept: the next
#' rank down is fitted, one rank at a time, until a rank holds all its columns. A fit that keeps
#' \eqn{k} columns is so the rank-\eqn{k} fit (with no column left, the fit of \code{R = 0}) in every
#' estimate, standard error and variance component, and \eqn{k} is the highest rank up to \code{R}
#' whose own fit holds all its columns: asking for a higher rank never returns fewer factors.
#' \code{fit$R} counts the columns kept, \code{fit$eb$retirement} records the
#' ranks passed with the reason \code{"no product"}, and a message of class
#' \code{"lame_als_retirement"} says so. A column of a two-mode fit that carries no product
#' for 20 accepted variational iterations is held at zero, so that its rank settles and the rule applies.
#'
#' A fit that keeps fewer multiplicative dimensions than were requested (\code{fit$R} below
#' \code{fit$R_requested}) says so with a message of class \code{"lame_als_retirement"}, which
#' \code{print()} and \code{summary()} repeat: how many dimensions were requested and kept, and why. For a
#' binary fit it adds that a multiplicative structure too weak for the fast route to resolve may
#' remain, which the standard errors do not account for, and that \code{method = "mcmc"} resolves
#' weaker structure: on binary panels of 50 actors and 4 periods the fast route kept a product of
#' the strength of the package's example data in none of 30 panels, and both dimensions of one of
#' twice that strength or more in 89 of 90 (the other kept one). Normal and count fits keep weak
#' products.
#'
#' \strong{Predictions.} The response of a normal fit is its linear predictor plus
#' Gaussian noise, so \code{fitted()} and \code{predict()} return the posterior mean of the
#' predictor (\code{fit$fitted}), which is the mean of the response; the rest of this paragraph is about
#' binary and count fits. \code{fitted()} and \code{predict()} of a binary
#' empirical-Bayes fit return predictive probabilities: the link integrated over
#' the posterior of the linear predictor rather than applied at its mean. The
#' predictor of a cell is uncertain, so the plug-in probability of a held-out
#' event can be orders of magnitude too small. A Poisson fit returns the plug-in
#' mean count \eqn{e^{\eta + v_e / 2}}{exp(eta + ve / 2)} by default, as the
#' samplers do: the posterior predictive mean of a count is not finite in this
#' model (the inverse-gamma tail of \eqn{v_e}{ve}, and the inverse-Wishart tail of
#' the scale of the factors for a cell the data do not inform), so the value of the
#' integrated mean \eqn{e^{m + (v + v_e) / 2}}{exp(m + (v + ve) / 2)} would be a
#' property of the quadrature and of the prior; it stays available as
#' \code{plug_in = FALSE}, and the predictive law of a held-out count (its
#' quantiles and event probabilities, which are finite) is what the held-out
#' scores use.
#' The predictor is \eqn{N(m, v)}: \eqn{m} is the fitted predictor, the
#' posterior mean; \eqn{v} is the variance \eqn{g' S g} of the cell's additive
#' predictor (the coefficients and the two effects, with \eqn{g} its gradient
#' and \eqn{S} the inverse of their penalised information at the expected
#' weights) plus the variance of the product. The probability is
#' \eqn{\Phi(m / \sqrt{1 + v})} for a probit link and
#' \eqn{\mathrm{plogis}(m / \sqrt{1 + \pi v / 8})} for a logit link.
#' \code{plug_in = TRUE} returns the link applied to the fitted predictor (what
#' \code{fit$fitted} holds and \code{simulate()} uses by default). Forming the covariance
#' costs one dense inverse, of the size of the one behind \code{vcov()}, per
#' call.
#'
#' \strong{Choosing the rank.} \code{fit$eb$log_marginal} is the Laplace
#' approximation to the log marginal likelihood of the data with the effects
#' and factors integrated, at the posterior mode that the variational stage
#' starts from (for a normal fit the mode at the fitted variance of the noise,
#' \strong{Choosing the rank of a normal fit}), with that mode's coefficients and scales: the deviance and the
#' penalties of the effects and the factors, with the log determinant of the
#' information of all of them, on the scale of the likelihood (an undirected
#' network counts each dyad once; the hyperpriors of the scales are left out).
#' The deviance falls with the rank; this does not, so the difference between
#' two ranks fitted to the same data is an approximate log Bayes factor. The
#' sign and label multiplicity of the factors is not counted, which favours the
#' lower rank. The variational lower bound, \code{fit$eb$variational$elbo}, is not the value
#' to use for this: a Gaussian posterior cannot hold the broad posterior of positions that the
#' data barely identify, and the bound's slack grows with the rank. The value is the evidence of
#' the independent-cell model at the posterior mode: a fit with a dyadic correlation
#' (\strong{Dyadic correlation}) reports the same \code{log_marginal} as the fit with
#' \code{dcor = FALSE}.
#'
#' Where the Laplace value cannot pick the rank, the held-out predictive log
#' score can: mask a share of the observed cells (15 percent), refit at each
#' rank, and score the masked cells with \code{fitted()} (the integrated
#' predictive; a variational fit's predictive is not shrunk to the plug-in
#' probability, and its surplus columns are not shrunk away, so the score falls
#' above the generating rank).
#'
#' The joint solve is dense, so the cost grows with the cube of the number of
#' actors.
#' An actor without a tie (or without a
#' non-tie) on a side keeps a finite, shrunken effect and stays in the fit.
#' A fit with a latent product reports
#' its intercept, effects and positions in the identified form the samplers
#' store: \code{U} and \code{V} are centred over the actors, and the row,
#' column and grand means the product loses go to \code{a}, \code{b} and the
#' intercept, which leaves the linear predictor unchanged. The standard error
#' of the intercept is that of this functional of the joint posterior, and
#' \code{fit$eb$population} keeps the population intercept (the level of a
#' dyad between two actors with zero effects and positions, at the means of
#' the node covariates) with its covariance. The effects \code{a} and
#' \code{b} of \code{ame_als()} are not re-centred otherwise, as in
#' \code{ame()}, and have mean zero a
#' priori. \code{lame_als()} reports them at mean zero over the observed actors,
#' as \code{lame()} does, and its intercept takes their means as well. \code{va}, \code{cab}
#' and \code{vb} are the fitted covariance of the effects, the EM estimate of
#' \eqn{\Sigma_{ab}}{Sigma_ab}, not descriptive summaries of the estimated effects.
#'
#' \strong{Accuracy.} On seven designs of binary networks the fast route fits (mean
#' densities 0.41 to 0.44; directed and undirected, 25 to 60 actors, one and four periods,
#' ranks 0 to 2, a weak product and correlated sender and receiver effects; 200 to 400
#' networks each) the 95 percent Laplace intervals covered the dyadic coefficient in 0.905
#' to 0.975 of the networks and the intercept in 0.940 to 0.975. The independent-cell fit
#' (\code{dcor = FALSE}) has no dyadic correlation; the pair model (\strong{Dyadic
#' correlation}) is the default for a directed network.
#'
#' The \code{"ordinal"} family is not supported by ALS and raises an
#' informative error; use \code{\link{ame}} or \code{\link{lame}} for that
#' likelihood.
#'
#' \strong{Row/column (node) covariates.} A node covariate broadcasts to a
#' per-actor constant, which is collinear with the additive sender/receiver
#' effect. As in \code{\link{ame}} and \code{\link{lame}}, its coefficient is
#' the prior mean of the effects (a sender effect \eqn{a_i} has prior mean
#' \eqn{\gamma' w_i}{gamma' w_i}, and likewise a receiver effect), and it is solved
#' jointly with the intercept, the dyadic coefficients and the effects. At
#' \code{R = 0} the reported effects \code{a} and \code{b} are the actors'
#' deviations from that mean, \eqn{a_i - \gamma' w_i}{a_i - gamma' w_i}. With a
#' latent rank they also carry what centring the positions over the actors moves
#' out of the product, as the sampler stores its draws:
#' \eqn{(u_i - \bar u)' \bar v}{(u_i - ubar)' vbar} for a sender and
#' \eqn{(v_j - \bar v)' \bar u}{(v_j - vbar)' ubar} for a receiver (with the
#' eigenvalues \code{L} between the two for a symmetric network), the intercept
#' taking \eqn{\bar u' \bar v}{ubar' vbar}. A \code{lame_als()} fit also centres
#' the effects at mean zero over the observed actors, the intercept taking the
#' means. No constraint ties the effects to the covariates. The coefficients are named after the covariate with the suffix
#' \code{_row} or \code{_col} (\code{_node} for a symmetric network).
#' Time-varying node covariates are summarised by their per-actor mean, taken
#' over the actor's observed cells (those it sends for \code{Xrow}, those it
#' receives for \code{Xcol}, both for a symmetric network), so that a period in
#' which the actor has no observed cell does not enter; a
#' node covariate that varies within actor over time is stated in a message of
#' class \code{"lame_als_node_mean"} (\code{lame(method = "als")} with the
#' covariate's block in \code{dynamic_beta} uses the period values). A period
#' with no observed cell (class \code{"lame_als_empty_period"}) or, for a binary
#' panel, with one observed value only (class \code{"lame_als_constant_period"})
#' is stated in a message too: it adds nothing to the fit, and the fit is that of
#' the other periods.
#'
#' \strong{Missing covariates.} As in \code{\link{ame}} and \code{\link{lame}},
#' a cell whose dyadic covariate, sender covariate or receiver covariate is
#' missing in its period is unobserved: it is set to \code{NA} in \code{Y}
#' before the fit, a message gives the number of cells, and the coefficients
#' are estimated from the complete cells. A missing value is not modelled as
#' 0, which biases the coefficient of a covariate that is not centred: the
#' fitted value of such a cell is computed at the covariate's average over
#' the observed cells of its period. A
#' missing value on the diagonal of a square unipartite covariate is not
#' counted, since the diagonal is unobserved anyway. In an undirected fit
#' (\code{symmetric = TRUE}) a dyad has one covariate value: a hole in one
#' triangle of a dyadic covariate is filled from the other triangle, and a
#' dyad missing in both is unobserved. The per-actor mean of a node covariate
#' runs over the actor's observed cells, which leaves out the periods in which
#' the covariate is missing. An actor missing a node
#' covariate in every period has no
#' observed cell on that side: the fit leaves its effect there to the prior,
#' and an actor with no observed cell on either side is left out of the fit
#' (see \code{Y}). A covariate that is
#' missing everywhere stops the fit, as it does
#' in \code{\link{ame}} and \code{\link{lame}}.
#'
#' \strong{Identifiability of the additive and multiplicative terms.} For
#' \code{R > 0} the additive term \eqn{a_i + b_j} and the multiplicative term
#' \eqn{u_i' v_j} are not separately identified by the objective alone: a
#' broadcast (row- or column-constant) component can sit in either, since a
#' pure sender effect \eqn{a 1'} is itself rank one. The estimator imposes the
#' standard AME gauge --- the multiplicative term is double-centered (zero row
#' and column means), so all broadcast structure is carried by \eqn{a, b} ---
#' which makes the reported \eqn{a, b, U, V} unique given the fitted values and
#' independent of the optimisation path. For a unipartite network the
#' double-centering means are taken over the full matrix, which includes the
#' structurally unobserved self-tie diagonal that the model fills in by its
#' low-rank completion; the additive/multiplicative split therefore carries an
#' \eqn{O(1/n)} dependence on that completion. On a disconnected observed-dyad
#' graph the additive effects additionally have a per-component level shift,
#' which is pinned to a precision-weighted minimum-norm gauge so that
#' \code{a}, \code{b} and the variance components remain reproducible. A dyadic
#' covariate that is itself (near) low-rank can still be partially aliased with
#' the multiplicative term, so keep \code{R} modest relative to the covariate
#' structure. This residual aliasing is intrinsic to the AME model --- the MCMC
#' estimator resolves it only through its priors.
#'
#' \strong{Choosing R.} Every fit has a rank criterion, \code{fit$eb$log_marginal}
#' (see \strong{Choosing the rank}): fit a few values, e.g.
#' \code{lapply(0:4, function(r) ame_als(Y, R = r, ...))}, and compare them. With
#' \code{R > 0} the objective is non-convex; use \code{multistart} to guard
#' against local optima.
#'
#' A network whose observed cells are all equal (for a binary network, all ties or all
#' non-ties) has no relational variation to model and is refused, as on every route (class
#' \code{lame_constant_network}). Covariates that separate
#' the ties from the non-ties are held finite by the coefficient prior, and the fit warns.
#'
#' \strong{Uncertainty.} Every fit reports Laplace standard errors for every coefficient
#' (\code{vcov()}, \code{confint()}, \code{fit$eb$se}), and standard errors for the
#' variance components (\code{fit$VC_se}, \code{fit$VC_ci}), the sender and receiver
#' effects (\code{fit$a_sd}, \code{fit$b_sd}) and the latent positions and product
#' cells (\code{fit$U_sd}, \code{fit$V_sd}, \code{fit$UVPM_sd}; \code{posterior_sd} in
#' \code{\link{latent_positions}}). A product the data barely determine is reported
#' shrunken, with its larger standard errors. A latent position whose eigenvalue is zero is
#' reported at the zero the fit estimates, with standard error \eqn{1/\sqrt{n}}, that of an
#' entry of a direction uniform over the centred unit vectors; its product cells and the
#' eigenvalue keep their errors. \code{bootstrap = N} adds bootstrap errors for the
#' coefficients (see \code{\link{ame_als_bootstrap}}).
#'
#' The intervals of the variance components were checked on simulated networks with a known truth
#' (200 a cell; for normal fits see \strong{Standard errors of normal fits}). Binary networks of 50 and
#' 100 actors at ranks 0 and 1: the 95 percent intervals held \code{va} in 0.94 to 0.98 of the networks,
#' \code{cab} and \code{vb} in 0.92 to 0.96 and \code{rho} in 0.90 to 0.96. At rank 2 with a strong
#' product a small binary network leaves less for the variances, which the fit then reads low: at 50
#' actors the intervals held \code{va}, \code{cab} and \code{vb} in 0.84 to 0.91 and \code{rho} in 0.94,
#' 0.90 and 0.70 at a dyadic correlation of 0, 0.5 and 0.8; at 100 actors in 0.92 to 0.94 and (\code{rho})
#' 0.89 and 0.80. For such a fit the bootstrap is the tighter route (\code{bootstrap = N}; coverage in
#' \code{\link{ame_als_bootstrap}}). Count networks of 40 actors at ranks 0 to 2: 0.92 to 0.98 for every
#' row when the counts are little dispersed (a latent variance of 0.3) and 0.90 to 0.98 when they are widely
#' dispersed (1 and 4), except \code{ve} at rank 2 under wide dispersion: the product is then only partly
#' recovered and the fit reads \code{ve} high, its interval holding it in 0.87 (latent variance 1) and 0.79
#' (4) of the networks, where the interval of the sampler (\code{\link{ame}}) held it in 0.96. Panels with moving effects (\code{lame(method = "als")} with \code{dynamic_ab}) of 30 actors and
#' six periods: \code{rho} of a normal panel in 0.905 to 0.93 and \code{ve} in 0.94 to 0.98, \code{rho} of
#' a binary panel of 40 actors in 0.94.
#'
#' @param Y a square (unipartite) or rectangular (bipartite) relational matrix.
#'   A cross-sectional \pkg{netify} object is also accepted and converted with
#'   \code{netify::to_lame()}; when \code{family} or \code{mode} is omitted,
#'   the value inferred by \pkg{netify} is used.
#'   An actor with no observed cell (unipartite: none as sender and
#'   none as receiver; bipartite: a row or a column with none), counting a cell
#'   left unobserved by a missing covariate as unobserved, is left out of the fit:
#'   a message names it and \code{fit$dropped_actors} lists it.
#'   An actor observed on one side only (unipartite: only as sender or only as
#'   receiver) stays in the fit, and a message names it. A cell whose
#'   covariate is missing is treated as unobserved, and a message counts those
#'   cells.
#' @param Xdyad an \code{n_row x n_col} matrix or \code{n_row x n_col x pd}
#'   array of dyadic covariates, or \code{NULL}. A 2-D matrix is wrapped as a
#'   single slice named after the argument expression, so
#'   \code{Xdyad = distance} yields the coefficient \code{distance_dyad}, the
#'   same name \code{\link{ame}} gives it.
#' @param Xrow an \code{n_row x pr} matrix of row/sender covariates, or \code{NULL}. In a symmetric model (\code{symmetric = TRUE}) each node covariate enters a dyad through both of its actors.
#' @param Xcol an \code{n_col x pc} matrix of column/receiver covariates, or \code{NULL}. In a symmetric model a node covariate may be given in \code{Xrow}, in \code{Xcol} or in both, and each distinct covariate enters once, as \code{<name>_node}.
#' @param R integer dimension of the multiplicative effects (default \code{0}).
#'   \strong{The covariate coefficients are conditional on this choice.} The
#'   multiplicative term \eqn{u_i'v_j} is a flexible high-variance regressor
#'   that can correlate with the dyadic covariates, so the estimated
#'   \code{beta} can shift -- and occasionally change sign -- as \code{R}
#'   increases. Comparing against an \code{R = 0} fit is a useful check on
#'   whether the covariate story is being driven by the latent rank.
#' @param family one of \code{"normal"}, \code{"binary"}, or
#'   \code{"poisson"}. The ordinal family is MCMC-only. Not given, a logical
#'   \code{Y} is fitted as \code{"binary"} and any other \code{Y} as \code{"normal"}.
#' @param mode \code{"unipartite"} (square) or \code{"bipartite"} (rectangular).
#' @param symmetric logical; fit a symmetric (undirected) model. Unipartite only.
#'   Every dyadic covariate slice must be symmetric: an asymmetric one is an
#'   error of class \code{lame_symmetric_xdyad} that names the slice (and, for a
#'   panel, its first period), as in \code{\link{ame}} and \code{\link{lame}}.
#' @param max_iter iteration budget (default 200): the maximum number of
#'   reweighting steps of the posterior mode (a normal fit, whose first mode only
#'   starts the variational stage, takes at most four there), and the base of the
#'   other budgets below. A
#'   fit that does not settle within it follows the rank rule of
#'   \strong{Choosing the rank} in \code{\link{ame_als}} (a retired column, or a warning of class
#'   \code{"lame_als_unsettled"}); with \code{max_iter} below 200 a stop at
#'   the limit is not retired but continued, then returned at its last iterate with that warning. A reweighting step runs at most five
#'   sweeps (it refreshes the weights, the Laplace correction and the variance
#'   updates after them). The variational stage runs at most
#'   \code{20 * max_iter} iterations with a latent rank (\code{2 * max_iter} at
#'   \code{R = 0} or with \code{options(lame.eb_scale = "plugin")}); a fit with
#'   a dyadic correlation that reaches that budget is continued once by the same
#'   number, a variational stage stopped at its limit is run again with five
#'   times its budget, and a normal fit with a latent rank is solved again at its
#'   updated noise variance up to five times, each with that budget. The refits
#'   behind the uncertainty of the factor scale have their own budget of 200
#'   iterations (800 on a retry). A fit whose iteration does
#'   not settle retires its weakest latent column and fits the next rank down
#'   when that fit's lower bound is at least as high
#'   (see \strong{A rank the data do not support}); a \code{max_iter} below 200
#'   disables that for an iteration that merely ran out of it.
#' @param tol convergence tolerance (default \code{1e-6}). The posterior mode
#'   is certified when the largest penalized likelihood score, scaled by the
#'   square root of its Fisher information plus penalty curvature, the largest
#'   change of a log variance, the changes of the effect covariance and the noise
#'   variance, and the score of an unused latent column are each at most
#'   \code{sqrt(tol)} (a normal fit uses at least \code{1e-4} there). The
#'   variational stage stops when a full step moves the intercept and dyadic
#'   coefficients, the additive effects and the observed product cells by less
#'   than \code{tol} (in standard deviations of a normal response) and the
#'   hyperparameters by less than \code{10 * tol} (\code{100 * tol} at
#'   \code{R = 0} or with \code{options(lame.eb_scale = "plugin")}); that stage
#'   uses at least \code{1e-8}.
#'   The sweeps inside a reweighting step stop on a relative change of the
#'   penalized residual sum of squares below \code{min(tol, 1e-8)}.
#' @param link link of a \code{binary} fit: \code{"probit"} (default; matches \code{\link{ame}}/\code{\link{lame}})
#'   or \code{"logit"}. \code{poisson} always uses the log link;
#'   ignored otherwise.
#' @param linear_solver solver for the least-squares regression block of a
#'   normal fit: \code{"eigen"}
#'   (default) eigendecomposes the normal equations; \code{"qr"} uses a QR
#'   factorisation of the observed design, which is more stable for
#'   ill-conditioned covariates; \code{"auto"} picks \code{"qr"} when the design
#'   is ill-conditioned but full rank. All give the same answer, to the
#'   convergence tolerance, for well-conditioned designs. Binary and count fits
#'   estimate their coefficients in the variational step, which has one solver.
#' @param multistart for \code{R > 0} (a non-convex objective), \code{"none"}
#'   (default) fits from a single deterministic start; \code{"cheap"} (4 starts)
#'   and \code{"full"} (8 starts) also try random low-rank starts and keep the
#'   converged start with the lowest value of the criterion, evaluated at that
#'   start's own scales: the Laplace marginal likelihood of the start, minus
#'   twice its logarithm (four times for a symmetric network), so the kept start
#'   has the highest marginal likelihood (\code{"Laplace marginal likelihood"}; see
#'   \strong{Choosing the rank}), which integrates the effects and the factors
#'   and does not move with the scale of a factor column the data do not use
#'   (with the default variational stage every start is refined, and starts of
#'   different modes end at the same variational fit, so they neither differ in
#'   \code{multistart_distance} nor warn). When a converged start has no
#'   marginal likelihood the starts are rated by the empirical-Bayes objective,
#'   the penalised deviance plus the penalty of the actor effects, the log
#'   determinant of their information and the hyperprior of their covariance
#'   (\code{"empirical-Bayes objective"}). The raw deviance is not compared: it
#'   always favours the least-shrunk optimum, the one with the largest scales.
#'   The criterion (\code{multistart_criterion}), its value for each start
#'   (\code{multistart_sse}; the objective includes the hyperprior, which
#'   \code{objective} leaves out), each start's observed-data deviance at its
#'   posterior mode (\code{multistart_deviance}; \code{deviance} is that of the
#'   reported fit), its distance from the kept start
#'   (\code{multistart_distance}) and its convergence are recorded. The
#'   distance is the squared difference of the two fitted linear predictors,
#'   weighted by the mean of the two IRLS weights and summed over the observed
#'   cells: an approximation of the change in the deviance between the two
#'   fits. When a converged start is more than one deviance unit away from the
#'   kept one, the best such start is refined as the kept start was and its
#'   reported coefficients are compared with the kept fit's: the fit warns of
#'   materially different local optima (class \code{"lame_als_multistart"}),
#'   saying how many standard errors apart they are, only when some coefficient
#'   differs by more than 0.1 of its standard error (or the alternative could not
#'   be refined). Starts at different modes usually refine to the same reported
#'   fit, and then the fit does not warn. Starts that end at the same fitted
#'   values can still differ in the penalised objective, which depends on the
#'   scales of the factors, and those settle more slowly than the fitted values
#'   (the Laplace marginal likelihood differs far less); that difference does
#'   not warn. Every multistart fit also keeps the
#'   coefficients each start reports (\code{multistart_coefficients}) and the
#'   distance of each start's multiplicative surface from the kept start's
#'   (\code{multistart_product_distance}), so that the spread of the estimates
#'   across the starts can be read from the fit. Reproducible given
#'   \code{seed}; the global RNG stream is left unchanged.
#' @param verbose logical; print progress (default \code{TRUE}).
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#' @param seed random seed (default \code{6886}) for the random starts of
#'   \code{multistart = "cheap"} / \code{"full"}; the caller's random number
#'   state is restored afterwards. The fit itself is
#'   deterministic, so with \code{multistart = "none"} the point estimate does
#'   not depend on it. \code{seed = NULL} draws one seed from the session's
#'   random numbers (so a \code{set.seed()} before the call governs it) and
#'   records it in the fit's call, so \code{update()} reruns the same starts.
#' @param dcor logical; whether a directed binary probit, Poisson or normal fit models the
#'   dyadic correlation of the latent errors of the two cells of a dyad, as
#'   \code{\link{ame}} and \code{\link{lame}} do with their \code{dcor = TRUE}.
#'   The default is \code{!symmetric}, the default of the samplers. For a binary
#'   fit the correlation is
#'   part of the model that is fitted: the two cells of a dyad are one bivariate
#'   probit observation, \code{fit$VC["rho"]} is the correlation of that model, and the
#'   factors, the standard errors and the predictions are those of the model
#'   (see \strong{Dyadic correlation} in Details). \code{dcor = FALSE} fits
#'   independent cells on every family and route, as the samplers'
#'   \code{dcor = FALSE} does: \code{fit$VC["rho"]} is 0, \code{summary()},
#'   \code{print()} and \code{confint()} show no \code{rho}, \code{simulate()}
#'   and \code{gof()} draw the two cells of a dyad independently, and the
#'   residual correlation of the pairs of cells is kept in
#'   \code{fit$rho_working}. A
#'   directed count fit takes the pairs at its fitted state (see
#'   \strong{Dyadic correlation of counts} in Details), and a directed normal
#'   fit takes the two cells of a dyad as one bivariate normal observation, in
#'   closed form (see \strong{Dyadic correlation of normal data} in Details; it
#'   costs 1.3 to 1.6 times the independent-cell fit). A fit
#'   that has no pair likelihood (undirected and bipartite networks) keeps its own estimate of
#'   \code{rho}; an explicit \code{dcor = TRUE} with the logit link is an error,
#'   because the latent correlation is that of normal errors.
#'   The fast route holds the correlation off the boundary with a prior of density proportional to \eqn{1 - \rho^2}{1 - rho^2}; the samplers' prior is flat. The pair
#'   likelihood of a binary or count fit costs 1 to 2.5 times the independent-cell fit for one period and
#'   2 to 4.5 times for four, in proportion to the number of dyads and periods;
#'   \code{dcor = FALSE} is the fast path for very large networks. A directed
#'   normal network whose reciprocal pairs are
#'   all exactly equal (an undirected network given as a directed one) has an
#'   improper posterior for the correlation under the fast route's prior, and
#'   is refused as \code{\link{ame}} refuses it (class
#'   \code{"lame_improper_normal_reciprocity"}): fit it with \code{symmetric = TRUE},
#'   or with \code{dcor = FALSE}.
#' @param prior \code{NULL} or a named list of priors. The estimators read one key, \code{s20}, the scale of the
#'   inverse-gamma prior of the variance of the noise of a Poisson or a normal fit (one degree of freedom on \code{s20};
#'   by default a normal response has the variance of the observed responses, the prior \code{\link{ame}} and
#'   \code{\link{lame}} draw it under, and a count has no scale on the variance (zero degrees of freedom,
#'   so no value pulls it). The other keys of the
#'   samplers' prior list have no counterpart in the estimators: any of them, and \code{s20} on a binary fit, is an
#'   error of class \code{"lame_prior_unused"}. The prior of the
#'   multiplicative effects of a directed network is the samplers' default (\code{\link{ame}}, \code{Suv0}
#'   and \code{kappa0}).
#'
#' @return An object of class \code{"ame_als"}: a list with the point
#'   estimates. When \code{R > 0} the fitted multiplicative surface is
#'   exposed as \code{UVPM} (\code{U L t(U)} for symmetric fits, which also
#'   carry it as \code{ULUPM}; \code{U t(V)} otherwise), matching the slot
#'   names on MCMC fits. \code{fit$YPM} and \code{fit$fitted} hold the plug-in
#'   fitted values, the response mean at the fitted predictor (for a binary fit
#'   the plug-in probability), as a list with one matrix per period (a list of
#'   one matrix for \code{ame_als()}); \code{fitted()} and \code{predict()}
#'   return by default the predictive probability of a binary fit (the
#'   expectation over the posterior of the predictor), as a single matrix for
#'   \code{ame_als()}, as \code{\link{fitted.ame_als}} describes.
#'   estimates \code{mu}, \code{beta}, \code{a}, \code{b}, \code{U}, \code{V}
#'   (the vector of eigenvalues \code{L} for symmetric models), the linear predictor \code{EZ},
#'   response-scale \code{fitted} values, working-scale \code{residuals},
#'   convergence information, and the variance-component vector \code{VC}.
#'   Every fit also carries the uncertainty of
#'   every reported estimate: \code{a_sd} and \code{b_sd}, the posterior sds
#'   of the reported actor effects; \code{U_sd} and \code{V_sd}, of the
#'   reported positions, with the directions that leave the product unchanged
#'   left out (and \code{L_sd} of the eigenvalues of a symmetric fit);
#'   \code{UVPM_sd} (and \code{ULUPM_sd}), of each cell of the reported
#'   product, all by the delta method under the joint Laplace covariance of the
#'   coefficients, effects and factors carried through the identified report;
#'   and \code{VC_se} with the 95\% intervals \code{VC_ci} of the variance
#'   components (the inverse Fisher information of the marginal likelihood of
#'   the effect covariance, the inverse-gamma posterior of a normal noise
#'   variance less the effective number of mean parameters, the
#'   marginal-likelihood profile of a count noise variance and the pair
#'   likelihood of rho; in a normal fit the noise variance and rho are
#'   estimated together, so the sd of each carries the factor
#'   \eqn{\sqrt{1 + \rho^2}}{sqrt(1 + rho^2)} over its sd with the other held
#'   fixed, and where the product is below the signal threshold both intervals
#'   reach as far as the reading with the product's spectral degrees of
#'   freedom; the interval of rho also reaches the reading with the covariance
#'   of the two product cells of a dyad, which the fit holds at zero;
#'   intervals on the log scale for variances (centred
#'   at the median for the effect variances, whose values are posterior
#'   means), the Fisher z scale for rho and score-type, inside its bound,
#'   for cab;
#'   \code{NA} where a component is fixed by the model or not identified).
#'   \code{R} is the rank of the fit; where the data did not support the rank
#'   asked for and columns were retired, \code{R_requested} (present only
#'   then) is the rank that was asked for (see \strong{A rank the data do not
#'   support}).
#'   For IRLS, \code{irls_iterations} counts accepted outer reweighting steps;
#'   \code{iterations} counts the reweighting steps of the final solve. \code{irls_diagnostics}
#'   records the score and variance checks, their threshold, the stopping
#'   reason, and each accepted step's improvement under a common factor
#'   penalty. A changing empirical factor
#'   variance means successive penalized objective values need not decrease;
#'   a step is also accepted when it lowers the residual of
#'   the estimating equations that the checks evaluate. A fit
#'   that does not pass the checks within \code{max_iter} follows the rank rule
#'   of \strong{Choosing the rank}.
#'   A part of the fit that could not be computed (an evidence, a covariance
#'   term) is named, with its first error, in \code{numerical_failures} and in a
#'   warning of class \code{"lame_als_numerical_fallback"}; a step that took an
#'   exact alternative or a valid default is counted in \code{exact_fallbacks}.
#'   Neither field is present when nothing happened.
#'   \code{eb} is a
#'   list: \code{sab}, the fitted covariance of the actor effects (a
#'   \eqn{2 \times 2} matrix; an undirected fit has one variance and repeats
#'   it on the diagonal), \code{Sab0} and \code{eta0}, the scale and degrees
#'   of freedom of its inverse-Wishart prior, \code{gamma}, the coefficients of
#'   the node covariates in the prior mean of the effects, \code{sab_change},
#'   the relative change of \code{sab} in the last update, \code{sig2_u} and
#'   \code{sig2_v}, the fitted scales of the factor columns (one value per
#'   column and side; the isotropic scale of a directed fit repeated, the unit
#'   receiver scale of a bipartite fit, one scale per column of an undirected
#'   fit),
#'   \code{mu_int}, \code{a_raw} and \code{b_raw}, the intercept and the
#'   effects as the posterior is built from them (the effects are not
#'   re-centred), \code{log_marginal}, the Laplace log marginal likelihood at
#'   the posterior mode (see \strong{Choosing the rank} in Details),
#'   \code{vcov} and \code{vcov_cond}, the Laplace covariance of the
#'   coefficients (intercept, dyadic and node-covariate) jointly with the
#'   effects and the latent factors and conditional on the factors, \code{se},
#'   the square roots of the diagonal of \code{vcov}, \code{se_method},
#'   \code{vcov_includes}, the estimated hyperparameters whose uncertainty
#'   \code{vcov} carries (\code{"factor scale"}, the scale of the factor prior;
#'   the variance components \code{"va"}, \code{"cab"}, \code{"vb"} and
#'   \code{"rho"} of a binary fit; \code{"ve"}, the noise variance of a count
#'   fit; empty when it carries none, the other hyperparameters being held at
#'   their estimates), and
#'   \code{vcov_error}, the reason when the covariance could not be computed
#'   (the fit is then an error of class \code{"lame_als_vcov"}),
#'   \code{population}, the population intercept and its covariance beside the
#'   reported intercept, for a fit with a latent product \code{report_fold},
#'   the fitted state of the intercept, effects and positions (\code{state})
#'   beside the reported values (\code{report}) and the means of the product
#'   that moved (\code{const}, \code{a_row}, \code{b_col}), \code{estimator},
#'   which estimator produced the reported values (\code{"variational"}, the
#'   default, or \code{"laplace"}, the posterior mode alone),
#'   \code{variational}, the record of the variational iteration
#'   (\code{converged}, \code{termination}, \code{iterations},
#'   \code{residual}, the largest step a full update would still take, and
#'   \code{gain}, the objective's gain at the last step; \code{step}, the
#'   step length; \code{tolerance}; \code{elbo}, the evidence lower bound at
#'   the plug-in scales, with \code{ell}, \code{kl_actors} and
#'   \code{kl_factors}; \code{information}, the training events, the loadings
#'   and the events per loading of a binary or count fit with a latent rank, with \code{signal}, the double-centred
#'   fitted product squared and weighted by the fisher weight of each observed cell, \code{signal_per_loading} and
#'   \code{threshold}, 2.1, below which the data barely determine the product (a normal fit: \code{signal}, the
#'   squared norm of the double-centred fitted product summed over the periods, \code{loadings}, \code{per_loading},
#'   the signal in noise variances per loading, and \code{threshold}); \code{scale}, the rule that set
#'   the scale of the prior of the factors (\code{"cavity"} or
#'   \code{"plugin"}), the scale \code{s} (the mean over the
#'   columns of a bipartite or undirected fit), the correlation \code{rho} of
#'   the sender and receiver position of an actor (directed) and \code{sd_log},
#'   the standard deviation of the log scale that \code{vcov()} carries;
#'   \code{start}, \code{mode_log_marginal}; \code{uncertainty_terms}, which
#'   refits gave each refit term of the standard errors, \code{scale} (the
#'   factor-prior scale) and \code{components} (the variance components of a
#'   binary fit): \code{"first try"}, \code{"retry"} (half the step, four times
#'   the iteration budget), \code{"dropped"} (left out, with the warning
#'   \code{"lame_als_numerical_fallback"}) or \code{"not run"} (latent factors
#'   that fit observed cells with probability 1)),
#'   \code{factor_posterior}, the covariances of the posterior of the factor
#'   rows (arrays \code{Sig} and \code{Om}, or \code{Sig} and the factor
#'   \code{F} with its signs \code{sg} for an undirected fit; the cavity
#'   covariances, with the covariances of the fixed point of the updates beside
#'   them as \code{Sig_mf} and \code{Om_mf}) and the prior of
#'   the fit, \code{suv}, the fitted \eqn{2R \times 2R} covariance of the factor
#'   rows of a directed network, \code{laplace}, the parts of
#'   \code{log_marginal}, and, for a directed binary probit fit with a dyadic
#'   correlation, \code{pair}: the correlation \code{rho}, its posterior
#'   standard deviation \code{sd}, the score and curvature of the expected log
#'   likelihood in it, the number of dyads with both cells observed
#'   \code{n_pairs}, the nodes a side of the quadrature \code{quad} (zero for a normal pair, which has none), the rules
#'   the quadrature was refined to after a stall \code{refined} (empty where it was not) and the
#'   expected cross weights of the pairs; \code{retirement}, present only when columns were retired: a list
#'   with the \code{requested_rank}, the \code{effective_rank} (the rank of the fit), whether the fit
#'   of the effective rank \code{settled}, and \code{steps}, one record per
#'   step down in rank (the \code{rank} it was taken at, its \code{column},
#'   its \code{strength} and \code{share} of the strongest column, and the
#'   \code{stage}, \code{termination} and \code{iterations} of the iteration that did not settle, and
#'   the \code{reason}: \code{"lower bound"}, the next rank down scored at least as high, or
#'   \code{"not formed"}, the rank scored higher but its estimates could not be formed, or
#'   \code{"bootstrap"}, the rank scored higher but the call asks for a bootstrap, which needs a settled fit,
#'   or \code{"no product"}, columns of a settled rank carry no product, so the next rank down (\code{to}) was fitted);
#'   \code{unsettled}, present only when the fit is the last iterate of a rank that did not
#'   settle: its \code{rank}, \code{iterations}, \code{stage}, \code{termination}, and the lower
#'   bounds of that rank (\code{elbo}) and of the next rank down (\code{elbo_lower}, \code{NA}
#'   when that rank has none), and \code{lower = "none"} when no lower rank was compared;
#'   for a normal fit, \code{ve}, the variance of the
#'   noise (also \code{VC["ve"]} and \code{fit$s2}) and \code{ve_prior}, the degrees of freedom and
#'   the scale of its prior; and, for a Poisson fit, \code{ve},
#'   the variance of the lognormal noise of the count (also \code{VC["ve"]},
#'   \code{fit$s2} and \code{fit$pois_latent_var}), and \code{ve_search}, the
#'   search that found it: \code{ve}, \code{objective} (the Laplace log marginal
#'   likelihood plus the log prior density of \code{ve} at the maximum),
#'   \code{curve} (a data frame of the values tried: \code{ve},
#'   \code{objective}, whether the mode there \code{solved} its equations and
#'   its \code{iterations}) and \code{evaluations}.
#'   A fit with \code{multistart = "cheap"} or
#'   \code{"full"} (and \code{R > 0}) also records, for each start,
#'   \code{multistart_converged}, \code{multistart_criterion} and
#'   \code{multistart_sse} (the value of that criterion), the kept start
#'   \code{multistart_selected}, \code{multistart_deviance}
#'   and \code{multistart_distance} (the distance of the fitted predictor from
#'   the kept start's, in deviance units),
#'   \code{multistart_coefficients}, a starts by coefficients matrix of what
#'   each start reports (intercept, dyadic and node-covariate coefficients, with
#'   the names and on the scale of \code{coef(fit)}) whose row for the kept
#'   start is \code{coef(fit)}, and \code{multistart_product_distance}, the Frobenius norm of the
#'   difference between the \code{UVPM} each start reports
#'   and the kept start's, over the norm of the kept start's: zero
#'   for the kept start. A kept \code{UVPM} of no size, when the factors of the
#'   starts shrink to nothing, is measured against
#'   \code{sqrt(.Machine$double.eps)}, so that starts that agree there are at
#'   distance zero. The surfaces themselves are not stored.
#'   When a converged start ended more than one deviance unit from the kept one,
#'   \code{multistart_alternative} holds the best such start (\code{start}), its
#'   distance and criterion excess (\code{distance}, \code{excess}), the
#'   coefficients it reports once refined (\code{coefficients}), their difference
#'   from \code{coef(fit)} in the kept fit's standard errors (\code{se_difference},
#'   \code{max_se_difference}), the \code{tolerance} (0.1) and whether the fit
#'   warned (\code{warned}).
#'   The variance-component vector has five descriptive entries:
#'   \describe{
#'     \item{\code{va}, \code{vb}}{variances of the sender and receiver
#'       additive effects: the fitted variances of the effects themselves
#'       (\code{fit$eb$sab}), the quantity \code{\link{ame}} /
#'       \code{\link{lame}} report. The empirical variances of the reported
#'       effects are kept as \code{vc_raw}.}
#'     \item{\code{cab}}{fitted covariance of the sender and receiver effects
#'       (\code{NA} for symmetric or bipartite models).}
#'     \item{\code{rho}}{dyadic reciprocity, distinct from the sender/receiver
#'       correlation \code{cor(a, b)}. For a directed binary probit fit with
#'       \code{dcor = TRUE} it is the correlation of
#'       the fitted model (\strong{Dyadic correlation}), and
#'       \code{rho_estimation} holds its posterior standard deviation and
#'       \code{method = "variational pair likelihood"}. For a directed binary
#'       logit fit (the logit link has no pair model), this is
#'       the Gaussian copula correlation estimated from the paired binary
#'       likelihood at the reported marginal probabilities. With a probit
#'       link it is the latent error correlation. The working-residual
#'       correlation is retained as \code{rho_working}; \code{rho_estimation}
#'       records the number of reciprocal pairs, likelihood, and boundary or
#'       unidentified state. Without informative reciprocal pairs \code{rho}
#'       is \code{NA} and conditional network simulation is refused. A directed
#'       count fit without its pair stage (no overdispersion) estimates the latent correlation from the weighted count covariance
#'       identity \eqn{\mathrm{cov}(Y_{ij}/\mu_{ij}-1,Y_{ji}/\mu_{ji}-1) = e^{\rho v_e}-1}
#'       (independent Poisson noise contributes to the marginal variances but
#'       not this covariance); with \code{dcor = TRUE} it estimates the
#'       correlation from the pairs, see \strong{Dyadic correlation of counts}.
#'       With zero latent variance, correlation is
#'       unidentified and independent count simulation remains valid. With
#'       \code{dcor = FALSE} the model has no dyadic correlation on any family:
#'       \code{rho} is 0, as in the samplers, and the residual correlation of the
#'       pairs is kept in \code{rho_working}.}
#'     \item{\code{ve}}{residual variance on the model's own scale, the
#'       quantity of the MCMC posterior-mean \code{s2}. For a normal fit it is
#'       the fitted variance of the noise (see \strong{Normal data}). For a
#'       \code{binary} fit the probit/logit model fixes the latent error
#'       variance at 1 by identification, so \code{ve} is reported as
#'       \code{1}; the working-scale GLM dispersion (about 1 under correct
#'       specification) is kept separately as \code{ve_working}. For a
#'       \code{poisson} fit \code{ve} is the variance of the lognormal
#'       latent layer of the model \code{\link{ame}} / \code{\link{lame}} fit
#'       (\eqn{y \sim \mathrm{Pois}(e^{z})}, \eqn{z \sim N(\eta, v_e)}),
#'       estimated by maximising the Laplace marginal likelihood (see
#'       \strong{Counts}).}
#'   }
#'
#'   These are estimates, not summaries of posterior draws. Their standard
#'   errors and 95\% intervals are \code{fit$VC_se} and \code{fit$VC_ci};
#'   \code{\link{vcov.ame_als}} gives the covariance of the regression
#'   coefficients and \code{\link{ame_als_bootstrap}} bootstrap uncertainty.
#'
#' @references
#' Minhas, S. and Hoff, P. D. (2025). Decomposing Network Dynamics: Social
#' Influence Regression. \emph{Political Analysis}. The iterative block
#' coordinate descent estimator adapted here originates with that work
#' (implemented in \code{sir::sir_alsfit()}).
#'
#' @seealso \code{\link{lame_als}} for longitudinal networks,
#'   \code{\link{ame_als_bootstrap}} for bootstrap uncertainty,
#'   \code{\link{ame}} for the full MCMC estimator.
#'
#' @examples
#' # a network with one multiplicative dimension
#' set.seed(1)
#' u <- rnorm(20); v <- rnorm(20)
#' Y <- outer(u, v) + matrix(rnorm(400), 20, 20); diag(Y) <- NA
#' fit <- ame_als(Y, R = 1, family = "normal", verbose = FALSE)
#' coef(fit)
#'
#' @param bootstrap integer: if > 0, additionally run \code{bootstrap} replicates
#'   of the parametric or block bootstrap (via \code{\link{ame_als_bootstrap}})
#'   after the fit and attach the result as \code{fit$bootstrap}. The
#'   downstream accessors (\code{\link{vcov.ame_als}},
#'   \code{\link{confint.ame_als}}, \code{summary}, \code{print}) then report the
#'   bootstrap standard errors and intervals of the coefficients; a quantity the
#'   bootstrap gives none for keeps its analytic error, and
#'   \code{fit$bootstrap$se_source} names it with the reason. At least 40
#'   replicates are needed (the ends of a 95\% interval from fewer than 39 are
#'   the smallest and largest replicate): a smaller positive number is an error of class
#'   \code{"lame_als_bootstrap_replicates"} raised before anything is fitted. A
#'   bootstrap that cannot run on the fitted model (too few valid replicates,
#'   for example) leaves the fit with its analytic standard errors and a message
#'   (class \code{"lame_als_bootstrap_not_run"}); \code{fit$meta$bootstrap_not_run}
#'   records the reason. Default \code{0} (no bootstrap): every fit already
#'   carries analytic standard errors.
#' @param bootstrap_type character: \code{"parametric"} (default) or
#'   \code{"block"} -- the bootstrap scheme to use when \code{bootstrap > 0}.
#'   The block scheme gives no replicate standard error for the parameters that
#'   resampling time slices cannot vary (the node-covariate coefficients and the
#'   variance components of the actor effects, among others), which keep their
#'   analytic errors; on a panel too short for ten blocks it is refused before
#'   anything is fitted. See \code{\link{ame_als_bootstrap}}.
#' @param bootstrap_block_length integer: block length for the block
#'   bootstrap; only used when \code{bootstrap_type = "block"}.
#' @param bootstrap_seed optional integer seed for the bootstrap; \code{NULL}
#'   (the default) uses \code{seed}, so the same call gives the same bootstrap.
#'   The seed used is kept in \code{fit$meta$bootstrap_seed}.
#'
#' @section Coverage relative to \code{\link{ame}} / \code{\link{lame}}:
#' The ALS estimator is a fast empirical-Bayes estimator. It covers most
#' static AME workflows, and the top-level \code{lame(..., method = "als")}
#' dispatcher covers several dynamic workflows, but posterior-specific features
#' still require the MCMC estimator:
#' \itemize{
#'   \item \strong{Families.} ALS supports \code{normal}, \code{binary}, and
#'     \code{poisson}. For \code{ordinal}, fall back to \code{\link{ame}} /
#'     \code{\link{lame}}.
#'   \item \strong{Dynamic effects.} \code{\link{lame_als}} itself fits a
#'     static model pooled across time slices. The top-level dispatcher
#'     \code{lame(..., method = "als")} routes supported dynamic requests to a
#'     dynamic estimator for normal, binary, and Poisson panels (an
#'     empirical-Bayes fit; see \code{\link{lame}}),
#'     including named panels where actors enter or exit: \code{dynamic_ab},
#'     selected intercept/dyadic/node
#'     \code{dynamic_beta}, AR(1) \code{dynamic_uv} for directed, symmetric,
#'     and bipartite panels, and Student-t \code{dynamic_uv} for directed and
#'     symmetric panels (bipartite t requests are refused).
#'     \code{dynamic_uv_kind = "snap"} has no ALS route and is refused.
#'     Node covariates enter with their values in each period, as in
#'     \code{\link{lame}}, and their coefficients are prior means of the
#'     effects, as in \code{\link{lame_als}}; a node coefficient selected by
#'     \code{dynamic_beta} moves over the periods. A dynamic normal fit whose latent product the
#'     data barely determine reports it with its cell errors (\code{fit$eb$product_weak}; see \strong{Choosing the rank of a
#'     normal fit} in \code{\link{ame_als}}). Changing actor
#'     composition requires row and column names on every slice so actors can
#'     be aligned; the fit treats an absent actor-period as a free AR state.
#'     Dynamic ordinal fits remain on the MCMC path. Static
#'     \code{ame_als()} / \code{lame_als()} fits still use a
#'     single latent rank \code{R}; the dynamic bipartite ALS dispatcher
#'     honours separate \code{R_row} and \code{R_col} values.
#'   \item \strong{Priors.} \code{ame_als()}, \code{lame_als()} and
#'     \code{lame(..., method = "als")} read one entry of \code{prior},
#'     \code{s20}, the scale of the prior of the noise variance of a normal or
#'     Poisson fit, and the dynamic empirical-Bayes fits read the hyperprior
#'     entries of \code{\link{lame}} in their EM. Any other entry of the
#'     samplers' \code{prior} list is an error of class \code{"lame_prior_unused"},
#'     on these routes and through \code{ame(..., method = "als")}, which passes
#'     \code{prior} on; \code{g}, the prior scale of the samplers' coefficients,
#'     is refused by \code{ame()} and \code{lame()} with \code{method = "als"}
#'     (class \code{"lame_als_model_argument"}). The
#'     empirical-Bayes fits apply the default additive-effect prior of
#'     \code{\link{ame}} / \code{\link{lame}} with its covariance estimated.
#'     The coefficients of a binary or count fit carry the Zellner prior of the samplers (unit information on the centred design, the intercept flat), so the fast fit and \code{ame()} / \code{lame()} at their default prior apply the same coefficient prior; a normal fit has none, since its likelihood bounds every coefficient of a full-rank design.
#'     A combination of coefficients is separated when the observed cells that bound the likelihood along it (ties whose predictor it lowers, non-ties whose predictor it raises; positive counts whose predictor it moves, zero counts whose predictor it raises) number fewer than one: there are none, so the likelihood has no finite maximum along it (one such cell gives it one). The check reads the data alone, not the prior or the fitted values: the fit warns (class \code{"lame_als_separation"}), names the covariates, and records it in \code{fit$eb$coef_separation}; its value and standard error come from the prior.
#'   \item \strong{Posterior quantities.} No \code{$BETA} / \code{$VC} posterior
#'     draws on the point fit. Use \code{bootstrap = N} for a sampling
#'     distribution analogue; the draws are bootstrap, not Bayesian.
#'   \item \strong{Multi-chain.} Not applicable: an ALS fit is one fit, and \code{chains} has no effect on \code{ame(..., method = "als")} or \code{lame(..., method = "als")}.
#'   \item \strong{Convergence diagnostics.} No Rhat / ESS / \code{\link{trace_plot}}.
#' }
#'
#' Features that work the same on ALS fits: \code{coef},
#' \code{vcov} (Laplace covariance of the empirical-Bayes fit, or the bootstrap
#' covariance when one is attached), \code{confint} (auto-routes
#' bootstrap intervals when present, Wald intervals otherwise), \code{predict},
#' \code{fitted}, \code{residuals}, \code{summary}, \code{print},
#' \code{nobs}, \code{\link{simulate.ame_als}},
#' \code{\link{gof_plot}}, \code{\link{ab_plot}},
#' \code{\link{uv_plot}}, \code{\link{latent_positions}}.
#'
#' @author Cassy Dorff, Shahryar Minhas, Tosin Salau
#' @export
ame_als <- function(
	Y,
	Xdyad = NULL,
	Xrow = NULL,
	Xcol = NULL,
	R = 0,
	family = "normal",
	mode = c("unipartite", "bipartite"),
	symmetric = FALSE,
	max_iter = 200,
	tol = 1e-6,
	link = c("probit", "logit"),
	linear_solver = c("eigen", "qr", "auto"),
	multistart = c("none", "cheap", "full"),
	bootstrap = 0L,
	bootstrap_type = c("parametric", "block"),
	bootstrap_block_length = 1L,
	bootstrap_seed = NULL,
	verbose = TRUE,
	seed = 6886,
	dcor = !symmetric,
	prior = NULL,
	...
) {
	# an argument ame_als() does not take is refused by name, before anything is read
	.lame_refuse_dots(as.list(match.call(expand.dots = FALSE)$...), "ame_als")
	# the arguments as given, for update() and lame_resume() (.lame_given_args)
	.lame_call_values <- .lame_given_args(environment())
	# a logical network is read as 0/1, as in ame() and lame(), and with `family` not given it is fitted
	# as binary, as on every route (decision R15)
	family_logical <- !missing(Y) && missing(family) && .lame_logical_binary(Y)
	if (family_logical) family <- "binary"
	if (!missing(Y)) Y <- .lame_logical_numeric(Y)
	# the data arguments are forced once, here: an argument that fails to evaluate stops with its own
	# error and is never forced a second time ("restarting interrupted promise evaluation")
	if (!missing(Y)) force(Y)
	force(Xdyad); force(Xrow); force(Xcol)
	# one check per argument the caller gave (R/check_args.R)
	.chk_fit_args()
	# the fit itself (R/fast_als_entry.R)
	.fast_als_entry(Y, Xdyad, Xrow, Xcol, R, family, mode, symmetric, max_iter, tol, link, linear_solver, multistart,
		bootstrap, bootstrap_type, bootstrap_block_length, bootstrap_seed, verbose, seed, dcor, prior,
		longitudinal = FALSE, env = environment(), cl = match.call(), family_logical = family_logical,
		call_values = .lame_call_values, xdyad_name = .ae_dyad_expr_name(substitute(Xdyad)),
		missing_args = c(family = missing(family), mode = missing(mode), symmetric = missing(symmetric), dcor = missing(dcor)))
}


#' Fast (MCMC-free) AME estimation for a longitudinal network
#'
#' @description
#' Fits an additive and multiplicative effects (AME) model to a longitudinal
#' (replicated) network without MCMC, producing a fast fit that reports a
#' standard error for every estimate. It is an empirical-Bayes / variational
#' estimator of the model that \code{\link{lame}} samples (see
#' \code{\link{ame_als}}); its \code{vcov()} and \code{confint()} are Laplace
#' approximations.
#' This is the longitudinal counterpart of \code{\link{ame_als}}; the
#' estimated effects (\code{mu}, \code{beta}, \code{a}, \code{b}, \code{U},
#' \code{V}) are \emph{static} (pooled across time), as in a non-dynamic
#' \code{\link{lame}} fit.
#'
#' The estimation algorithm adapts the iterative block coordinate descent
#' estimator of the Social Influence Regression model of Minhas & Hoff
#' (\code{sir::sir_alsfit()}) to the AME model; it is a port and adaptation,
#' not original \pkg{lame} methodology. See \code{\link{ame_als}} for the
#' algorithm details.
#'
#' @param Y a list of \code{t} relational matrices, or a 3d array
#'   \code{[n_row, n_col, t]}. A named list may have changing actor
#'   composition; every slice must carry row and column names so actors can be
#'   aligned to the union panel. Unnamed lists and arrays are treated
#'   positionally and must have one fixed layout. A longitudinal \pkg{netify}
#'   object is also accepted and converted with
#'   \code{netify::to_lame(lame = TRUE)}.
#'   An actor with no observed cell in any period (unipartite: none as sender and
#'   none as receiver; bipartite: a row or a column with none), counting a cell
#'   left unobserved by a missing covariate as unobserved, is left out of the fit:
#'   a message names it and \code{fit$dropped_actors} lists it.
#'   An actor observed on one side only in every period stays in the fit, and a
#'   message names it. A cell whose covariate is missing is treated as
#'   unobserved, and a message counts those cells. A period whose observed
#'   cells all take one value (a binary period with no tie, say) carries no
#'   information on the latent factors within it, and a message of class
#'   \code{"lame_als_constant_period"} names it.
#' @param Xdyad a list of \code{T} dyadic covariate matrices/arrays, or \code{NULL}.
#' @param Xrow a list of \code{T} row/sender covariate matrices, or \code{NULL}. In a symmetric model (\code{symmetric = TRUE}) each node covariate enters a dyad through both of its actors.
#' @param Xcol a list of \code{T} column/receiver covariate matrices, or \code{NULL}. In a symmetric model a node covariate may be given in \code{Xrow}, in \code{Xcol} or in both, and each distinct covariate enters once, as \code{<name>_node}.
#' @section Sparse and dense binary networks:
#' A binary panel whose observed density \eqn{d} (the share of
#' observed cells that are ties, the diagonal of a one-mode network left out, pooled over the periods)
#' has \eqn{\min(d, 1 - d) < 0.20} is fitted by the fast route with a warning (class
#' \code{"lame_fast_binary_density"}): there its slopes are pulled toward zero, its intercept is biased and its
#' intervals cover less often than stated, and the sampler (\code{\link{lame}}) is the better choice.
#'
#' @section Fewer dimensions than requested:
#' A fit that keeps fewer multiplicative dimensions than were requested (\code{fit$R} below
#' \code{fit$R_requested}) says so with a message of class \code{"lame_als_retirement"}, which
#' \code{print()} and \code{summary()} repeat: how many dimensions were requested and kept, and why. For a
#' binary fit it adds that a multiplicative structure too weak for the fast route to resolve may
#' remain, which the standard errors do not account for, and that \code{method = "mcmc"} resolves
#' weaker structure: on binary panels of 50 actors and 4 periods the fast route kept a product of
#' the strength of the package's example data in none of 30 panels, and both dimensions of one of
#' twice that strength or more in 89 of 90 (the other kept one). Normal and count fits keep weak
#' products.
#'
#' @inheritParams ame_als
#'
#' @return An object of class \code{"ame_als"}; see \code{\link{ame_als}}.
#'   \code{fit$YPM} and \code{fit$fitted} hold the plug-in fitted values (for a
#'   binary fit the plug-in probability, the response mean at the fitted
#'   predictor), as a list with one matrix per period; \code{fitted()} and
#'   \code{predict()} return by default the predictive probability of a binary
#'   fit (the expectation over the posterior of the predictor), as
#'   \code{\link{fitted.ame_als}} describes. The fit carries the fields of
#'   \code{ame_als()}, including the per-start fields (\code{multistart_coefficients},
#'   \code{multistart_product_distance} and the others) that a fit with
#'   \code{multistart} records. Named actors are returned sorted by name (alphabetically without regard to case, the same on every machine), as
#'   \code{\link{lame}} returns them; covariates named with the same actors
#'   are matched to them by name.
#'
#' @references
#' Minhas, S. and Hoff, P. D. (2025). Decomposing Network Dynamics: Social
#' Influence Regression. \emph{Political Analysis}. The iterative block
#' coordinate descent estimator adapted here originates with that work
#' (implemented in \code{sir::sir_alsfit()}).
#'
#' @seealso \code{\link{ame_als}}, \code{\link{ame_als_bootstrap}},
#'   \code{\link{lame}} for the full MCMC estimator.
#'
#' @examples
#' # four periods of a network with one multiplicative dimension
#' set.seed(1)
#' u <- rnorm(20); v <- rnorm(20)
#' Y <- replicate(4, { m <- outer(u, v) + matrix(rnorm(400), 20, 20); diag(m) <- NA; m },
#'                simplify = FALSE)
#' fit <- lame_als(Y, R = 1, family = "normal", verbose = FALSE)
#' coef(fit)
#'
#' @author Cassy Dorff, Shahryar Minhas, Tosin Salau
#' @export
lame_als <- function(
	Y,
	Xdyad = NULL,
	Xrow = NULL,
	Xcol = NULL,
	R = 0,
	family = "normal",
	mode = c("unipartite", "bipartite"),
	symmetric = FALSE,
	max_iter = 200,
	tol = 1e-6,
	link = c("probit", "logit"),
	linear_solver = c("eigen", "qr", "auto"),
	multistart = c("none", "cheap", "full"),
	bootstrap = 0L,
	bootstrap_type = c("parametric", "block"),
	bootstrap_block_length = 1L,
	bootstrap_seed = NULL,
	verbose = TRUE,
	seed = 6886,
	dcor = !symmetric,
	prior = NULL,
	...
) {
	# an argument lame_als() does not take is refused by name, before anything is read
	.lame_refuse_dots(as.list(match.call(expand.dots = FALSE)$...), "lame_als")
	# the arguments as given, for update() and lame_resume() (.lame_given_args)
	.lame_call_values <- .lame_given_args(environment())
	# a logical network is read as 0/1, as in ame() and lame(), and with `family` not given it is fitted
	# as binary, as on every route (decision R15)
	family_logical <- !missing(Y) && missing(family) && .lame_logical_binary(Y)
	if (family_logical) family <- "binary"
	if (!missing(Y)) Y <- .lame_logical_numeric(Y)
	# the data arguments are forced once, here: an argument that fails to evaluate stops with its own
	# error and is never forced a second time ("restarting interrupted promise evaluation")
	if (!missing(Y)) force(Y)
	force(Xdyad); force(Xrow); force(Xcol)
	# one check per argument the caller gave (R/check_args.R)
	.chk_fit_args()
	# the fit itself (R/fast_als_entry.R)
	.fast_als_entry(Y, Xdyad, Xrow, Xcol, R, family, mode, symmetric, max_iter, tol, link, linear_solver, multistart,
		bootstrap, bootstrap_type, bootstrap_block_length, bootstrap_seed, verbose, seed, dcor, prior,
		longitudinal = TRUE, env = environment(), cl = match.call(), family_logical = family_logical,
		call_values = .lame_call_values, xdyad_name = .ae_dyad_expr_name(substitute(Xdyad)),
		missing_args = c(family = missing(family), mode = missing(mode), symmetric = missing(symmetric), dcor = missing(dcor)))
}

# S3 methods for ame_als objects

#' Extract coefficients from a fast AME fit
#'
#' Returns the estimated regression coefficients (intercept first) of an
#' \code{ame_als} fit. Their standard errors come from
#' \code{\link{vcov.ame_als}} and \code{\link{confint.ame_als}}, or from
#' \code{\link{ame_als_bootstrap}} for bootstrap ones.
#'
#' @param object an \code{ame_als} object.
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#' @return A named numeric vector of coefficients.
#' @method coef ame_als
#' @export
coef.ame_als <- function(object, ...) {
	.lame_refuse_dots(list(...), "coef")
	object$coefficients
}

#' Extract fitted values from a fast AME fit
#'
#' Returns response-scale fitted values: a single matrix for a cross-sectional
#' (\code{ame_als}) fit, or a list of matrices for a longitudinal
#' (\code{lame_als}) fit.
#'
#' @details
#' For a binary fit the fitted values are
#' predictive probabilities: the expectation of the response over the posterior
#' of the linear predictor, \eqn{\Phi(m / \sqrt{1 + v})} for a probit link, with
#' \eqn{m} the posterior mean and \eqn{v} the posterior variance of the predictor
#' (see \code{\link{predict.ame_als}}). For a Poisson fit they are the plug-in
#' mean counts, \eqn{e^{\eta + v_e / 2}}{exp(eta + ve / 2)} at the fitted
#' predictor \eqn{\eta} (the posterior mean) and the variance \eqn{v_e}{ve} of
#' the noise of the count, as the samplers report them and as the dynamic
#' empirical-Bayes fit does: the posterior predictive mean of a count is not
#' finite in this model (the inverse-gamma tail of \eqn{v_e}{ve}, and the
#' inverse-Wishart tail of the scale of the factors for a cell the data do not
#' inform), so its value would be a property of the numerical integration and of
#' the prior; the plug-in mean is finite everywhere. \code{plug_in = FALSE}
#' returns the predictive mean of a count that the integration over the
#' predictor gives, \eqn{e^{m + (v + v_e) / 2}}{exp(m + (v + ve) / 2)}, and
#' \code{plug_in = TRUE} the plug-in values of a binary fit (the response mean
#' at the fitted predictor); the plug-in values are what \code{fit$fitted} and
#' \code{fit$YPM} hold and \code{simulate()} uses by default. \code{residuals()} follows
#' \code{fitted()}. The mean of a normal response is its
#' predictor, so a normal fit's fitted values are the posterior means of the
#' predictor, with or without \code{plug_in}.
#'
#' A dynamic fit (\code{lame(method = "als")} with \code{dynamic_ab},
#' \code{dynamic_beta} or \code{dynamic_uv}) follows the same rules. The
#' empirical-Bayes binary fit returns the predictive probability, with \eqn{v}
#' the variance of the cell's predictor: the additive effects given the
#' coefficients (for an actor with no observed cell, the prior variance: its
#' level variance plus the stationary variance of a moving path at the
#' values in \code{fit$eb$ab_dynamics}), the
#' product of the positions, and the coefficients' part at the design asked
#' for; \code{plug_in = TRUE} returns \eqn{\Phi(m)}, which \code{fit$fitted}
#' keeps. A fit stored without the variance record is an error of class
#' \code{"lame_predictive_missing"}. The empirical-Bayes count fit returns, by
#' default, the plug-in mean \eqn{e^{\eta + v_e / 2}}{exp(eta + ve / 2)}, and with
#' \code{plug_in = FALSE} the predictive mean \eqn{e^{m + (v + v_e) / 2}}{exp(m + (v + ve) / 2)},
#' as on the static route; the normal fit returns the predictor. The dynamic route
#' has no exposure and no forecasts (\code{predict(h > 0)} is an error).
#'
#' @param object an \code{ame_als} object.
#' @param plug_in logical; for an empirical-Bayes binary or count fit, return the plug-in
#'   fitted values (\code{TRUE}) or the predictive means that integrate the link
#'   over the uncertainty of the predictor (\code{FALSE}). The default is
#'   \code{TRUE} for a Poisson fit and \code{FALSE} for a binary fit.
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#' @return A matrix or list of matrices of fitted values.
#' @method fitted ame_als
#' @export
fitted.ame_als <- function(object, plug_in = NULL, ...) {
	.lame_refuse_dots(list(...), "fitted")
	# argument checks (R/check_args.R)
	.chk_flag(plug_in, null_ok = TRUE)
	.ae_period_cut(.ae_fitted_full(object, plug_in), object)
}

# fitted values on the fit's whole actor grid in every period (residuals() takes them against Y)
.ae_fitted_full <- function(object, plug_in = NULL) {
	plug_in <- .ae_resolve_plug_in(object, plug_in)
	if (!isTRUE(plug_in) && .ae_is_eb_fit(object)) {
		pr <- .ae_eb_predict_response(object, X = NULL, type = "response")
		if (!is.null(pr)) return(pr)
	}
	if (isTRUE(object$longitudinal)) object$fitted else object$fitted[[1]]
}

# each period of a panel whose actors enter and leave, on the actors present in it (by name), as the
# sampler reports it, one-mode or two-mode; other fits and outputs pass unchanged
.ae_period_cut <- function(x, object) {
	if (!isTRUE(object$changing_composition) || !is.list(x) || is.data.frame(x)) return(x)
	rp <- object$row_listed %||% object$row_presence %||% object$actor_presence
	cp <- object$col_listed %||% object$col_presence %||% object$actor_presence
	if (!is.matrix(rp) || !is.matrix(cp) || is.null(rownames(rp)) || is.null(rownames(cp))) return(x)
	out <- lapply(seq_along(x), function(t) {
		m <- x[[t]]
		if (!is.matrix(m) || t > ncol(rp) || is.null(rownames(m)) || is.null(colnames(m))) return(m)
		r <- rownames(rp)[rp[, t]]
		cc <- rownames(cp)[cp[, t]]
		if (!all(r %in% rownames(m)) || !all(cc %in% colnames(m))) return(m)
		m[r, cc, drop = FALSE]
	})
	names(out) <- names(x)
	out
}

# default plug_in for fitted(), residuals() and predict(): the plug-in mean for
# Poisson (its predictive mean is not finite), the predictive probability for binary
.ae_resolve_plug_in <- function(object, plug_in = NULL) {
	if (is.null(plug_in)) return(identical(object$family, "poisson"))
	if (!is.logical(plug_in) || length(plug_in) != 1L || is.na(plug_in)) {
		.lame_abort("{.arg plug_in} must be {.val TRUE}, {.val FALSE} or {.val NULL} (the default of the family).")
	}
	plug_in
}

# whether an EB fit carries what its posterior is built from
.ae_is_eb_fit <- function(object) {
	!inherits(object, "lame_dynamic_als") &&
		.ae_fit_eb(object) && !is.null(object$eb$mu_int) &&
		!is.null(object$obs_weights) && object$family %in% c("binary", "poisson")
}

# predictive probabilities (type = "response") or posterior mean predictor
# (type = "link") of an EB fit, as a matrix or list of matrices
.ae_eb_predict_response <- function(object, X = NULL, type = "response") {
	# a two-mode fit transposed to the user's orientation: the predictive distribution of its canonical
	# orientation, transposed back (R/ame_als_orientation.R)
	if (!is.null(object$orientation)) {
		return(.ae_orient_t(.ae_eb_predict_response(.ae_orient_canonical(object), .ae_orient_t(X), type)))
	}
	pr <- tryCatch(.ae_eb_predictive(object, X), error = .lame_halt_through(function(e) e))
	if (inherits(pr, "error")) {
		cli::cli_warn(c(
			"The predictive distribution of this empirical-Bayes fit could not be computed: {conditionMessage(pr)}",
			"i" = "Returning the plug-in values."
		))
		return(NULL)
	}
	out <- lapply(seq_len(object$n_time), function(t) {
		m <- pr$mean[, , t]
		val <- if (identical(type, "link")) m else
			.ae_eb_integrate(m, pr$var[, , t], .ae_default(object$link, "probit"), ve = .ae_default(object$eb$ve, 0))
		if (!isTRUE(object$mode == "bipartite") && nrow(val) == ncol(val)) diag(val) <- NA_real_
		dimnames(val) <- dimnames(object$EZ[[t]])
		val
	})
	names(out) <- names(object$EZ)
	if (isTRUE(object$longitudinal)) out else out[[1]]
}

# inverse link to the response scale; `latent_var` is the lognormal variance of
# a Poisson IRLS fit, so the count mean is exp(ez + latent_var / 2)
.ae_link_inverse <- function(ez, family, link, latent_var = 0) {
	if (!is.null(link)) {
		switch(
			paste(family, link),
			"poisson log" = exp(ez + latent_var / 2),
			"binary logit" = stats::plogis(ez),
			"binary probit" = stats::pnorm(ez),
			ez
		)
	} else switch(
		family,
		normal = ez,
		poisson = .poisson_inverse_log1p(ez),
		binary = stats::pnorm(ez),
		ez
	)
}

#' Residuals from a fast AME fit
#'
#' @description
#' Returns residuals from an \code{\link{ame_als}} or
#' \code{\link{lame_als}} fit.
#'
#' @details
#' \code{type = "response"} (default) returns observed \code{Y} minus the
#' response-scale fitted values, so \code{residuals()} reconciles with
#' \code{fitted()}: for a binary empirical-Bayes fit the predictive
#' probabilities, or with \code{plug_in = TRUE} the plug-in ones, and for a
#' Poisson fit the plug-in mean counts, or with \code{plug_in = FALSE} the
#' predictive means that integrate the predictor.
#' \code{type = "working"} returns the working residuals of a generalised
#' linear model, \eqn{(y - \mu) / (d\mu / d\eta)}, at the fitted linear
#' predictor \eqn{\eta} (\code{predict(type = "link")}) with \eqn{\mu} the
#' link applied to it (for a count, the plug-in mean of \code{plug_in = TRUE});
#' for the \code{normal} family they are the \code{"response"} residuals.
#' \code{plug_in} applies to \code{"response"} only. The periods of a
#' longitudinal fit carry the data's period names.
#'
#' @param object an \code{ame_als} object.
#' @param type \code{"response"} (default) or \code{"working"}.
#' @param plug_in logical; for an empirical-Bayes fit, take the response
#'   residuals from the plug-in fitted values (\code{TRUE}) or from the
#'   predictive means (\code{FALSE}); the default is the one of
#'   \code{\link{fitted.ame_als}}: \code{TRUE} for a Poisson fit, \code{FALSE}
#'   for a binary fit.
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#' @return A matrix (cross-sectional) or list of matrices (longitudinal).
#' @method residuals ame_als
#' @export
residuals.ame_als <- function(
	object,
	type = c("response", "working"),
	plug_in = NULL,
	...
) {
	.lame_refuse_dots(list(...), "residuals")
	# argument checks (R/check_args.R)
	type <- .chk_choice(type)
	.chk_flag(plug_in, null_ok = TRUE)
	type <- .chk_choice(type)
	EZ <- if (is.list(object$EZ)) object$EZ else list(object$EZ)
	res <- if (type == "working") {
		lapply(seq_len(object$n_time), function(t) .ae_working_residual(object, object$Y[, , t], EZ[[t]]))
	} else {
		fv <- .ae_fitted_full(object, plug_in = plug_in)
		if (!isTRUE(object$longitudinal)) fv <- list(fv)
		.fast_response_resid(object, fv)
	}
	names(res) <- names(EZ)
	if (isTRUE(object$longitudinal)) .ae_period_cut(res, object) else res[[1]]
}

# working residual of a glm, (y - mu) / (dmu / deta), at the fitted predictor eta with mu the plug-in
# mean the fit reports (.ae_link_inverse); a normal fit's is its response residual
.ae_working_residual <- function(object, y, eta) {
	family <- object$family
	link <- .ae_default(object$link, switch(family, binary = "probit", poisson = "log", "identity"))
	mu <- .ae_link_inverse(eta, family, link, latent_var = .ae_default(object$pois_latent_var, 0))
	d <- switch(
		paste(family, link),
		"binary probit" = stats::dnorm(eta),
		"binary logit" = mu * (1 - mu),
		"poisson log" = mu,
		1
	)
	r <- (y - mu) / d
	dimnames(r) <- dimnames(eta)
	r
}

# unnamed actors of a fast fit's data take the default names (R13, .lame_default_actor_names()) before
# any actor is left out; a covariate takes them where its side has none and the same length. Y is a
# matrix, a 3-d array [n, m, T] or a list of matrices; data with names on any period are left as given
.ae_default_names <- function(Y, Xdyad, Xrow, Xcol, mode) {
	Y <- .lame_one_side_names(Y, identical(mode, "bipartite"))
	ys <-if (is.list(Y) && !is.data.frame(Y)) Y else if (length(dim(Y)) == 3L) list(Y[, , 1L]) else list(Y)
	# named data, and unnamed periods of different sizes (whose actors cannot be matched by place), are
	# left as they are
	if (!length(ys) || any(vapply(ys, function(y) !is.null(rownames(y)) || !is.null(colnames(y)), logical(1))) ||
			any(vapply(ys, function(y) !identical(dim(y)[1:2], dim(ys[[1L]])[1:2]), logical(1)))) {
		return(list(Y = Y, Xdyad = Xdyad, Xrow = Xrow, Xcol = Xcol))
	}
	bip <- identical(mode, "bipartite")
	rn <- .lame_default_actor_names(nrow(ys[[1L]]), if (bip) "row" else "actor")
	cn <- if (bip) .lame_default_actor_names(ncol(ys[[1L]]), "col") else rn
	# the first two dimensions of an array, or the rows of a node matrix, where unnamed and of the length
	put <- function(x, r, c) {
		if (is.null(x)) return(x)
		if (is.list(x) && !is.data.frame(x)) return(lapply(x, put, r = r, c = c))
		d <- dim(x)
		if (is.null(d)) return(x)
		dn <- dimnames(x) %||% vector("list", length(d))
		if (!is.null(r) && d[1L] == length(r) && is.null(dn[[1L]])) dn[[1L]] <- r
		if (!is.null(c) && length(d) >= 2L && d[2L] == length(c) && is.null(dn[[2L]]) && !is.null(r)) dn[[2L]] <- c
		dimnames(x) <- dn
		x
	}
	list(
		Y = put(Y, rn, cn),
		Xdyad = put(Xdyad, rn, cn),
		Xrow = put(Xrow, rn, NULL),
		Xcol = put(Xcol, cn, NULL)
	)
}

# the actors of the data in the order given, per period, which unnamed newdata is placed on (R14)
# a fit with the data's actor grid recorded (R14), and the cells left out for a missing covariate
# the returned dynamic fast fit (lame_dynamic_als()): its data grid, the cells a missing covariate left
# out, and its coefficients in the samplers' order (.ae_report_order)
.ae_with_grid <- function(fit, grid, cov_na_cells = NULL) {
	fit <- .ae_report_order(fit)
	fit$input_grid <- grid
	if (!is.null(cov_na_cells)) fit$cov_na_cells <- cov_na_cells
	fit
}

.ae_input_grid <- function(Y) {
	ys <- .lame_period_slices(Y)
	list(rows = lapply(ys, rownames), cols = lapply(ys, function(y) colnames(y) %||% rownames(y)))
}

# unnamed newdata takes the actor names of the data's grid as it was given at fit time (R14): a side of
# the length of the data's actors their names, a side of the length of the actors the fit kept those,
# in the data's order; named newdata, and a fit without the record, are left as they are. `t` is the
# period of a slice (an array covering every period takes the first period's grid)
.ae_newdata_name_unnamed <- function(newdata, object) {
	grid <- object[["input_grid", exact = TRUE]]
	if (is.null(grid) || is.null(newdata)) return(newdata)
	dr <- object$dropped_actors
	drop_r <- if (is.list(dr)) dr$row else dr
	drop_c <- if (is.list(dr)) dr$col else dr
	pick <- function(n, all, drop) {
		if (is.null(all)) return(NULL)
		if (n == length(all)) return(all)
		kept <- setdiff(all, drop)
		if (n == length(kept)) kept else NULL
	}
	name_one <- function(x, t) {
		d <- dim(x)
		if (length(d) < 2L) return(x)
		t <- min(t, length(grid$rows))
		dn <- dimnames(x) %||% vector("list", length(d))
		# an unnamed side is placed by position, so it has the data's actors of the period (or those the fit kept)
		for (k in 1:2) {
			if (!is.null(dn[[k]])) next
			all_k <- if (k == 1L) grid$rows[[t]] else grid$cols[[t]]
			nm_k <- pick(d[k], all_k, if (k == 1L) drop_r else drop_c)
			if (is.null(nm_k) && !is.null(all_k)) {
				.lame_abort(c(
					"Unnamed {.arg newdata} must have one {if (k == 1L) 'row' else 'column'} per actor of the data ({length(all_k)}) or of the fit.",
					"x" = "Period {t} has {d[k]}.",
					"i" = "Give a value for every actor of the period ({.code NA} where it is not known), in the order of the data or named by actor."
				), class = c("lame_covariate_actors", "lame_bad_argument"))
			}
			if (!is.null(nm_k)) dn[[k]] <- nm_k
		}
		dimnames(x) <- dn
		x
	}
	if (is.list(newdata) && !is.data.frame(newdata)) {
		# a list named by the fit's periods takes each period's grid by name
		tn <- names(newdata)
		pos <- if (!is.null(tn) && !is.null(object$time_names) && all(tn %in% object$time_names)) match(tn, object$time_names) else seq_along(newdata)
		out <- Map(name_one, newdata, pos)
		names(out) <- tn
		return(out)
	}
	name_one(newdata, 1L)
}


# newdata of predict() for a fast fit, aligned to the fitted design object$X [n_row, n_col, p, T]: by
# actor names, covariate names and period names where it carries them; unnamed newdata on the actors of
# the data is placed on the data's actor grid as it was given (.ae_newdata_name_unnamed, R14)
.ae_align_newdata <- function(object, newdata) {
	X_old <- object[["X"]]
	p_dyad <- dim(X_old)[3]
	# a fit whose every dyadic covariate was left out (fit$dropped_covariates) still takes the newdata
	# of its data: the covariates left out are taken out of it below, as for a fit that kept some
	if (p_dyad == 0L && !length(object[["dropped_covariates", exact = TRUE]][["dyad_index"]])) {
		.lame_abort("This fit has no dyadic covariates; {.arg newdata} cannot be applied.")
	}
	Xn <- .lame_newdata_kept(.ae_newdata_name_unnamed(newdata, object), object$dropped_actors)
	row_target <- dimnames(X_old)[[1L]]
	col_target <- dimnames(X_old)[[2L]]
	cov_target <- dimnames(X_old)[[3L]]
	align_covariate_names <- function(xt, got, t) {
		if (is.null(got) || is.null(cov_target)) return(xt)
		xt <- xt[, , .lame_dyad_slice_index(got, cov_target, sprintf(" slice %d", t)), drop = FALSE]
		dimnames(xt)[[3L]] <- cov_target
		xt
	}
	align_newdata_slice <- function(xt, t) {
		xt <- .ae_dyad_to_3d(xt)
		dd <- dim(xt)
		dn <- dimnames(xt)
		# a slice named with the actors of its period (a panel whose actors enter and leave) is
		# placed in the fitted grid by name; the cells it does not give keep the fitted design
		if (dd[3L] == p_dyad && !is.null(row_target) && !is.null(col_target) &&
				length(dn) >= 2L && !is.null(dn[[1L]]) && !is.null(dn[[2L]]) &&
				(dd[1L] != dim(X_old)[1L] || dd[2L] != dim(X_old)[2L])) {
			out_r <- setdiff(dn[[1L]], row_target)
			out_c <- setdiff(dn[[2L]], col_target)
			if (length(out_r) || length(out_c) || anyDuplicated(dn[[1L]]) || anyDuplicated(dn[[2L]])) {
				.lame_abort(c(
					"{.arg newdata} slice {t} names actors the fit does not have: {.val {unique(c(out_r, out_c))}}.",
					"i" = "Name the rows and columns of each slice with actors of the fitted network ({.code rownames(fit$Y)})."
				))
			}
			xt <- align_covariate_names(xt, if (length(dn) >= 3L) dn[[3L]] else NULL, t)
			full <- X_old[, , , t, drop = FALSE]
			dim(full) <- dim(X_old)[1:3]
			dimnames(full) <- dimnames(X_old)[1:3]
			full[dn[[1L]], dn[[2L]], ] <- xt
			return(full)
		}
		if (dd[1L] != dim(X_old)[1L] || dd[2L] != dim(X_old)[2L] ||
				dd[3L] != p_dyad) {
			.lame_abort(c(
				"{.arg newdata} slice {t} must match the fitted dyadic design.",
				"i" = "Expected [{paste(dim(X_old)[1:3], collapse = ', ')}], got [{paste(dd, collapse = ', ')}]; a slice on fewer actors needs their names as row and column names."
			))
		}
		xr <-if (length(dn) >= 1L) dn[[1L]] else NULL
		xc <- if (length(dn) >= 2L) dn[[2L]] else NULL
		xk <- if (length(dn) >= 3L) dn[[3L]] else NULL
		if (!is.null(xr) && !is.null(row_target)) {
			.ae_match_cov_names(xr, row_target, "newdata", t, "row")
			xt <- xt[row_target, , , drop = FALSE]
		}
		if (!is.null(xc) && !is.null(col_target)) {
			.ae_match_cov_names(xc, col_target, "newdata", t, "column")
			xt <- xt[, col_target, , drop = FALSE]
		}
		xt <- align_covariate_names(xt, xk, t)
		dimnames(xt) <- dimnames(X_old)[1:3]
		xt
	}
	if (is.list(Xn) && !is.data.frame(Xn)) {
		if (length(Xn) != object$n_time) {
			.lame_abort("{.arg newdata} must have one dyadic covariate entry per time slice ({object$n_time}).",
				class = "lame_newdata_periods")
		}
		# a list named by the fit's periods is placed by period name, an unnamed one by position
		tn <- dimnames(X_old)[[4L]] %||% object$time_names
		if (!is.null(names(Xn)) && !is.null(tn)) {
			if (!setequal(names(Xn), tn) || anyDuplicated(names(Xn))) {
				.lame_abort(c(
					"{.arg newdata} is a list whose names are not the periods of the fit.",
					"i" = "Name its entries {.val {tn}}, or leave them unnamed to place them in the fit's period order."
				), class = "lame_newdata_periods")
			}
			Xn <- Xn[tn]
		}
		Xlist <- lapply(seq_len(object$n_time), function(t) align_newdata_slice(Xn[[t]], t))
		Xarr <- array(NA_real_, dim = dim(X_old), dimnames = dimnames(X_old))
		for (t in seq_len(object$n_time)) Xarr[, , , t] <- Xlist[[t]]
		Xn <- Xarr
	} else {
		# a matrix or a 3-d array is one period: the dimensions it lacks are added, its names kept
		lack <- 4L - length(dim(Xn))
		if (lack %in% 1:2) {
			Xn <- array(Xn, c(dim(Xn), rep(1L, lack)),
				if (!is.null(dimnames(Xn))) c(dimnames(Xn), rep(list(NULL), lack)))
		}
	}
	if (!identical(dim(Xn), dim(X_old))) {
		.lame_abort(c(
			"{.arg newdata} must match the fitted dyadic design dimensions.",
			"i" = "Expected [{paste(dim(X_old), collapse = ', ')}], got [{paste(dim(Xn), collapse = ', ')}]."
		), class = c(if (!identical(dim(Xn)[1:2], dim(X_old)[1:2])) "lame_covariate_actors" else "lame_newdata_form", "lame_bad_argument"))
	}
	dn <- dimnames(Xn)
	if (!is.null(dn[[1L]]) && !is.null(row_target)) {
		.ae_match_cov_names(dn[[1L]], row_target, "newdata", "all", "row")
		Xn <- Xn[row_target, , , , drop = FALSE]
	}
	if (!is.null(dn[[2L]]) && !is.null(col_target)) {
		.ae_match_cov_names(dn[[2L]], col_target, "newdata", "all", "column")
		Xn <- Xn[, col_target, , , drop = FALSE]
	}
	if (!is.null(dn[[3L]]) && !is.null(cov_target)) {
		Xn <- Xn[, , .lame_dyad_slice_index(dn[[3L]], cov_target), , drop = FALSE]
		dimnames(Xn)[[3L]] <- cov_target
	}
	# periods named as the fit's are put in its order
	pn <- dimnames(Xn)[[4L]]; pt <- dimnames(X_old)[[4L]]
	if (!is.null(pn) && !is.null(pt) && !identical(pn, pt) && setequal(pn, pt) && !anyDuplicated(pn)) {
		Xn <- Xn[, , , pt, drop = FALSE]
	}
	dimnames(Xn) <- dimnames(X_old)
	Xn
}

#' Predictions from a fast AME fit
#'
#' @description
#' Returns predictions from an \code{\link{ame_als}} or
#' \code{\link{lame_als}} fit: the fitted linear predictor on the link
#' scale (\code{type = "link"}) or the response scale (\code{type = "response"},
#' the default).
#'
#' @details
#' With \code{newdata = NULL} the training-data fitted values are returned.
#' Supplying \code{newdata} -- a dyadic covariate array with the \emph{same}
#' actors and dimensions as the fitted design -- substitutes the dyadic
#' covariate contribution while holding the intercept, additive effects and
#' multiplicative term fixed; it predicts counterfactual dyadic covariates for
#' the same network, not out-of-sample actors. A longitudinal \code{newdata}
#' may be a list with one slice per period; a slice on fewer actors than the
#' fitted grid (a panel whose actors enter and leave) is placed in the fitted
#' design by its row and column names, and the cells it does not give keep the
#' fitted design. A slice must hold every actor the data hold in its period:
#' one that lacks such an actor is refused (see \code{newdata}).
#'
#' For a binary fit the response-scale
#' predictions are predictive probabilities: the response integrated over the
#' posterior of the linear predictor, \eqn{\Phi(m / \sqrt{1 + v})} for a probit
#' link, rather than applied at its mean (see \strong{Predictions} in
#' \code{\link{ame_als}}). For a Poisson fit they are the plug-in mean counts
#' \eqn{e^{m + v_e / 2}}{exp(m + ve / 2)}, as the samplers report them: the
#' posterior predictive mean of a count is not finite in this model (the
#' inverse-gamma tail of \eqn{v_e}{ve}, the inverse-Wishart tail of the scale of
#' the factors for a cell the data do not inform), and the plug-in mean is
#' finite everywhere. \code{plug_in = FALSE} returns, for a count, the mean that
#' integrates the predictor, \eqn{e^{m + (v + v_e) / 2}}{exp(m + (v + ve) / 2)},
#' and \code{plug_in = TRUE}, for a binary fit, the link applied to the fitted
#' predictor, which is what \code{fit$fitted} holds and \code{simulate()} uses by default.
#' \code{type = "link"} returns the posterior mean \eqn{m} of the predictor.
#' A normal fit's response is its predictor plus Gaussian noise: its
#' predictions are the posterior mean of the predictor, with or without
#' \code{plug_in}.
#' Predictions for a design given in \code{newdata} add the coefficients'
#' contribution to the same posterior.
#'
#' @param object an \code{ame_als} object.
#' @param newdata optional dyadic covariate array matching \code{object$X}
#'   (\code{[n_row, n_col, p, T]}); a matrix or 3D array is coerced. Rows,
#'   columns, covariates and periods that carry names are placed by name (a
#'   dynamic fit too); unnamed newdata on all the actors of the data loses, by
#'   position, the actors the fit left out (\code{fit$dropped_actors}).
#'   A matrix, data frame or \code{Matrix} matrix (and on a panel fit, one covariate given
#'   once for every period) is read as the fit reads \code{Xdyad}; named actors the data did not
#'   hold are dropped and an actor of the data they lack is refused (class \code{lame_covariate_actors}).
#' @param type \code{"response"} (default) or \code{"link"}.
#' @param plug_in logical; for an empirical-Bayes fit, return the plug-in
#'   values (\code{TRUE}: the link at the fitted predictor, the posterior mean)
#'   or the predictive ones that integrate the link over the uncertainty of the
#'   predictor (\code{FALSE}). The default is \code{TRUE} for a Poisson fit and
#'   \code{FALSE} for a binary fit.
#' @param ... \code{h = 0} (a horizon above 0 is refused: a fast fit predicts on its
#'   fitted periods); the sampler's \code{interval}, \code{by_draw} and
#'   \code{newexposure} are ignored with a warning; any other argument is
#'   refused (class \code{lame_unused_argument}).
#' @return A matrix (cross-sectional) or list of matrices (longitudinal).
#' @method predict ame_als
#' @export
predict.ame_als <- function(
	object,
	newdata = NULL,
	type = c("response", "link"),
	plug_in = NULL,
	...
) {
	# newdata in the forms the fit takes, read by actor name where named (R/entry_data.R)
	newdata <- .ae_read_newdata(object, newdata)
	# argument checks (R/check_args.R)
	type <- .chk_choice(type)
	.chk_flag(plug_in, null_ok = TRUE)
	type <- .chk_choice(type)
	plug_in <- .ae_resolve_plug_in(object, plug_in)
	.ae_predict_dots(list(...))
	pred <- .ae_predict_full(object, .ae_newdata_design(object, newdata), type, plug_in)
	if (isTRUE(object$longitudinal)) .ae_period_cut(pred, object) else pred[[1]]
}

# newdata of predict() and simulate() of a fast fit, read as the fit's data are read (by actor name
# where named, R/entry_data.R; the actors the fit left out removed); `call` names the method in a refusal
.ae_read_newdata <- function(object, newdata, call = parent.frame()) {
	newdata <- if (inherits(object, "lame_als")) {
		.lame_newdata_panel(newdata, object, object$n_time %||% length(object$YPM %||% object$EZ), "dyad", strict = TRUE)
	} else .lame_newdata_one(newdata, object, 1L, "dyad", strict = TRUE)
	.chk_newdata(newdata, call = call)
	.lame_newdata_kept(newdata, object$dropped_actors)
}

# the dyadic design of newdata (as read by .ae_read_newdata()) on the fit's grid, NULL without newdata
# (.ae_align_newdata(); a dynamic fit's in its fitted state, .ae_product_restore())
.ae_newdata_design <- function(object, newdata) {
	if (is.null(newdata)) return(NULL)
	.ae_align_newdata(if (inherits(object, "lame_dynamic_als")) .ae_product_restore(object) else object, newdata)
}

# the arguments predict() of a fast fit reads from `...`: `h` (a forecast, refused), the sampler's
# `interval`, `by_draw` and `newexposure` (ignored with a warning); any other is refused
.ae_predict_dots <- function(dots) {
	dot_names <- names(dots)
	if ("h" %in% dot_names && !is.null(dots[["h"]])) {
		h <- dots[["h"]]
		if (!is.numeric(h) || length(h) != 1L || !is.finite(h) || h < 0 || h != floor(h)) {
			.lame_abort("{.arg h} must be a single non-negative integer.", call = NULL)
		}
		if (h > 0) {
			.lame_abort(c(
				"{.fn predict} of a fast fit does not support h-step forecasting.",
				"i" = "It predicts on the fitted periods; a fast fit has no dynamic state to propagate beyond them.",
				"i" = "Refit with {.code method = \"mcmc\"} ({.fn ame} with {.code dynamic_beta = TRUE}, or {.fn lame}) for forecasts."
			), call = NULL)
		}
	}
	mcmc_args <- intersect(c("interval", "by_draw", "newexposure"), dot_names)
	if (length(mcmc_args)) {
		cli::cli_warn(c(
			"Argument{?s} {.arg {mcmc_args}} only apply to MCMC fits and are ignored here.",
			"i" = "The standard errors of a fast fit are in {.fn vcov}, {.fn confint} and {.fn summary}; {.fn ame_als_bootstrap} or the {.arg bootstrap} argument of {.fn ame_als} gives bootstrap ones."
		))
	}
	.lame_refuse_dots(dots, "predict", c("h", "interval", "by_draw", "newexposure"))
}

# predictions of a fast fit on its whole actor grid in every period, a list over periods: the linear
# predictor (type "link") or the response (type "response"; the predictive mean of an empirical-Bayes
# fit unless plug_in) at the fitted design or at `Xn` (.ae_align_newdata()). predict() cuts the
# periods to their actors; simulate() draws at these values
.ae_predict_full <- function(object, Xn = NULL, type = "response", plug_in = NULL) {
	if (inherits(object, "lame_dynamic_als")) return(.lde_predict_full(object, Xn, type, plug_in))
	plug_in <- .ae_resolve_plug_in(object, plug_in)
	EZ <- object$EZ
	if (!is.null(Xn)) {
		X_old <- object[["X"]]
		p_dyad <- dim(X_old)[3]
		beta_dyad <- object$beta[seq_len(p_dyad)]
		EZ <- lapply(seq_len(object$n_time), function(t) {
			xb_old <- xb_new <- matrix(0, object$dims$n_row, object$dims$n_col)
			for (k in seq_len(p_dyad)) {
				xb_old <- xb_old + beta_dyad[k] * X_old[, , k, t]
				xb_new <- xb_new + beta_dyad[k] * Xn[, , k, t]
			}
			ez <- object$EZ[[t]] - xb_old + xb_new
			dimnames(ez) <- dimnames(object$EZ[[t]])
			ez
		})
		names(EZ) <- object$time_names %||% names(object$EZ)
	}
	if (!isTRUE(plug_in) && .ae_is_eb_fit(object)) {
		eb_pred <- .ae_eb_predict_response(object, X = Xn, type = type)
		if (!is.null(eb_pred)) {
			if (is.matrix(eb_pred)) eb_pred <- stats::setNames(list(eb_pred), names(object$EZ))
			return(eb_pred)
		}
	}
	if (type == "link") return(EZ)
	lat <- .ae_default(object$pois_latent_var, 0)
	lapply(EZ, function(ez) .ae_link_inverse(ez, object$family, object$link, latent_var = lat))
}

#' Plot the convergence of a fast AME fit
#'
#' @description
#' Plots the convergence history a fast fit stores -- for a fit of
#' \code{\link{ame_als}} or \code{\link{lame_als}}, the penalized working
#' residual sum of squares over the sweeps of the last reweighting step of its
#' posterior mode. A fit stopped by \code{max_iter} after one sweep shows its
#' single value; a fit that stores no history, such as a refit, draws its
#' \code{gof_plot()} by default. For substantive plots see \code{\link{uv_plot}}, \code{\link{ab_plot}}
#' and \code{\link{gof_plot}}.
#'
#' @param x an \code{ame_als} object.
#' @param which the panels to draw, by name or number: 1 or
#'   \code{"convergence"} (the default, the history above; \code{"gof"} for a
#'   fit that stores none), 2 or \code{"gof"}
#'   (\code{gof_plot()}), 3 or \code{"effects"} (\code{ab_plot()}), 4 or
#'   \code{"positions"} (\code{uv_plot()}). A panel the fit does not have (no
#'   stored history, no additive effects, rank 0) is refused with class
#'   \code{lame_plot_panel}.
#' @param ... not used; any argument is refused (class
#'   \code{lame_plot_argument}).
#' @return \code{x}, invisibly, for the convergence panel alone; otherwise the
#'   ggplot2 object drawn, or a list of them, invisibly.
#' @method plot ame_als
#' @export
plot.ame_als <- function(x, which = "convergence", ...) {
	dh <- x$dev_history
	# a fit that stores no history (a refit) draws its goodness of fit by default
	if (missing(which) && !length(dh)) which <- "gof"
	panels <- .plot_which(which, c("convergence", "gof", "effects", "positions"))
	.lame_refuse_dots(list(...), "plot", "which", class = "lame_plot_argument")
	has <- c(convergence = length(dh) > 0L, gof = TRUE, effects = .fit_has_additive(x), positions = .fit_has_positions(x))
	if (!all(has[panels])) {
		.lame_abort(c(
			"This fit has no {.val {panels[!has[panels]]}} panel{?s}.",
			"i" = "Its panels are {.val {names(has)[has]}}."
		), class = "lame_plot_panel", call = NULL)
	}
	out <- list()
	if ("convergence" %in% panels) {
		graphics::plot.default(
			seq_along(dh),
			dh,
			type = "b",
			pch = 19,
			xlab = "Iteration",
			ylab = "Deviance or residual sum of squares",
			main = "Convergence of the fast estimator"
		)
		if (length(panels) == 1L) return(invisible(x))
	}
	if ("gof" %in% panels) out$gof <- .plot_object_show(gof_plot(x))
	if ("effects" %in% panels) out <- c(out, .plot_effect_pages(x))
	if ("positions" %in% panels) out$positions <- .plot_object_show(uv_plot(x))
	invisible(if (length(out) == 1L) out[[1L]] else out)
}

#' Log-likelihood is not defined for a fast AME fit
#'
#' The fast estimator is an empirical-Bayes fit, not a maximum of the
#' likelihood over all of its parameters, so it has no maximised log-likelihood
#' and \code{AIC} / \code{BIC} are undefined. Calling \code{logLik()} raises an
#' informative error rather than returning a misleading number.
#'
#' Every fit carries a Laplace approximation, at its posterior
#' mode, to its log marginal likelihood, \code{fit$eb$log_marginal} (see
#' \strong{Choosing the rank} in \code{\link{ame_als}}), which compares fits of
#' different latent ranks.
#'
#' @param object an \code{ame_als} object.
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#' @return Never returns; raises an error.
#' @method logLik ame_als
#' @export
logLik.ame_als <- function(object, ...) {
	.lame_refuse_dots(list(...), "logLik")
	bullets <- c(
		"A log-likelihood is not defined for the fast {.fn ame_als} estimator.",
		"i" = "Its actor effects and factors are integrated by a Laplace or variational approximation, so {.fn AIC} / {.fn BIC} do not apply."
	)
	if (!is.null(object$eb$log_marginal) && is.finite(object$eb$log_marginal)) {
		bullets <- c(
			bullets,
			"i" = "To compare fits of different latent ranks use the Laplace log marginal likelihood (at the posterior mode) in {.code fit$eb$log_marginal}."
		)
	}
	.lame_abort(c(
		bullets,
		"i" = "For likelihood-based model comparison use the MCMC estimator {.fn ame} / {.fn lame}."
	))
}

#' Print an ame_als object
#'
#' @param x an \code{ame_als} object.
#' @param compact logical; the print has one form, which both values give.
#' @param digits number of digits to display.
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#' @return \code{x}, invisibly.
#' @method print ame_als
#' @export
print.ame_als <- function(x, compact = TRUE, digits = 4, ...) {
	.lame_refuse_dots(list(...), "print")
	# argument checks (R/check_args.R)
	.chk_flag(compact)
	.chk_digits(digits)
	.lame_cli_stdout({
		cli::cli_text("{.strong AME fit via iterative block coordinate descent} (fast, MCMC-free)")
		cli::cli_text("Family: {.field {x$family}} | Mode: {.field {x$mode}}{ifelse(x$symmetric, ' (symmetric)', '')} | R = {x$R}")
		cli::cli_text("Network: {x$dims$n_row} x {x$dims$n_col}, {x$n_time} time slice{?s}")
		cli::cli_text("Converged: {.val {x$converged}} in {x$iterations} iteration{?s}")
		.ae_print_retirement(x$eb$retirement, x$family)
		.ae_print_unsettled(x$eb$unsettled)
		.ae_print_estimator(x, x$family, x$eb$estimator)
		# a fit without factor columns has no product to describe
		.ae_print_information(if (!identical(x$R, 0L)) x$eb$variational$information)
		if (!is.null(drop_line <- .lame_dropped_line(x$dropped_actors))) cli::cli_alert_info("{drop_line}")
		# note that lame_als() is static even on a panel
		.ae_print_static_note(x)
		cli::cli_text("")
		cli::cli_text("{.strong Coefficients:}")
		cli::cli_verbatim(utils::capture.output(print(round(x$coefficients, digits))))
		cli::cli_text("")
		cli::cli_text("{.strong Variance components:}")
		vc_tab <- .ae_vc_table(x)
		vc_print <- .ae_vc_print(x, if (is.null(vc_tab)) x$VC else vc_tab, .ae_rho_not_estimated_text(x))
		.ae_print_vc_block(x, vc_print, digits, gap = TRUE)
		if (!is.null(x$eb$se)) {
			cli::cli_text("")
			se_txt <- paste(c("penalised Fisher information, empirical-Bayes actor-effect prior", .ae_se_clause(x$eb$vcov_includes)), collapse = ", ")
			cli::cli_text("{.strong Laplace standard errors} ({se_txt}):")
			cli::cli_verbatim(utils::capture.output(print(round(x$eb$se, digits))))
		}
		.ae_print_effect_sd(x)
		if (isTRUE(x$meta$uncertainty_available)) {
			nm <- x$meta$bootstrap_type %||% "parametric"
			Rb <- x$meta$bootstrap_R %||% NA_integer_
			cli::cli_text(cli::col_grey(
				"Bootstrap intervals available ({nm}, R = {Rb}); use {.fn confint} for CIs."
			))
		}
	})
	invisible(x)
}
# the note of a panel fit that lame_als() is static (print and summary of an ame_als fit)
.ae_print_static_note <- function(x) {
	if (!is.null(x$n_time) && x$n_time > 1L) {
		cli::cli_alert_info(c(
			"Static fit: {.code U}, {.code V}, {.code a} and {.code b} are shared across the {x$n_time} periods. ",
			"{.fn lame} with {.code method = \"als\"} and {.code dynamic_uv = TRUE}, ",
			"{.code dynamic_ab = TRUE} or {.code dynamic_beta = ...} lets them vary over time."
		))
	}
}

# the variance-component table of a print or summary (.ae_vc_print() `vc_print`) with its notes, legend
# (after an empty line when `gap`) and, for an empirical-Bayes fit, the line on the estimator and intercept
.ae_print_vc_block <- function(x, vc_print, digits, gap) {
	cli::cli_verbatim(utils::capture.output(print(round(vc_print$table, digits))))
	for (note in vc_print$notes) cli::cli_text("{note}")
	if (gap) cli::cli_text("")
	cli::cli_text(cli::col_grey(vc_print$legend))
	if (.ae_fit_eb(x)) {
		cli::cli_text(
			cli::col_grey(paste(c(vc_print$eb_line, .lame_intercept_sentence(x)), collapse = " "))
		)
	}
}

# print note on a withheld or weakly determined product
.ae_print_information <- function(info, withheld = NULL) {
	# signal of the product per loading: in noise variances for a normal fit (.ae_gauss_information),
	# weighted by the information of each cell for a binary or count fit (.ae_glm_information)
	if (is.null(info) || !"signal" %in% names(info)) return(invisible(NULL))
	glm <- "signal_per_loading" %in% names(info)
	stat <- if (glm) info[["signal_per_loading"]] else info[["per_loading"]]
	if (!is.finite(stat) || stat >= info[["threshold"]]) return(invisible(NULL))
	unit <- if (glm) "units of signal per loading, weighted by the information of each cell" else "noise variances of signal per loading"
	cli::cli_text("Information about the latent factors: the fitted product has {signif(stat, 2)} {unit} ({info[['loadings']]} loadings); the data barely determine it at this rank, and a smaller rank may be preferred (compare {.code fit$eb$log_marginal} across ranks). Its standard errors ({.code fit$UVPM_sd}) carry that uncertainty.")
	invisible(NULL)
}

# estimate, standard error and interval of each variance component, or NULL without them
.ae_vc_table <- function(object) {
	se <- object$VC_se
	if (is.null(se) || is.null(object$VC_ci)) return(NULL)
	k <- names(object$VC)
	tab <- cbind(
		Estimate = object$VC,
		Std.Error = se[k],
		`CI 2.5%` = object$VC_ci[k, 1L],
		`CI 97.5%` = object$VC_ci[k, 2L]
	)
	rownames(tab) <- k
	# a fit with a bootstrap shows the bootstrap's errors and intervals, the ones confint(which = "vc") gives;
	# a row the bootstrap withholds keeps the fit's own. attribute boot_rows names the rows taken from it
	bs <- object$bootstrap
	if (!is.null(bs) && isTRUE(object$meta$uncertainty_available)) {
		ci <- tryCatch(stats::confint(object, which = "vc"), error = .lame_halt_through(function(e) NULL))
		if (is.matrix(ci)) {
			r <- intersect(k, rownames(ci)[is.finite(ci[, 1L]) & is.finite(ci[, 2L])])
			tab[r, 3:4] <- ci[r, 1:2]
			sb <- bs$vc_se[r]
			ok <- !is.na(names(sb)) & is.finite(sb)
			tab[r[ok], "Std.Error"] <- sb[ok]
			attr(tab, "boot_rows") <- r
		}
	}
	tab
}

# rows of the variance table that a fast fit prints, with the legend of those rows and a note for
# each component left out that the fit still reports: a bipartite model has no cab or rho, a fit with dcor = FALSE no rho, a symmetric
# one only va and ve, the probit scale fixes ve at 1, and a quantity without an estimate or without a
# standard error has no row (`x` the fit or its vc_fixed record, `rho_note` the reason rho is not
# reported)
.ae_vc_print <- function(x, tab, rho_note = NULL) {
	vec <- is.null(dim(tab))
	rn <- if (vec) names(tab) else rownames(tab)
	bip <- identical(x$mode, "bipartite")
	sym <- isTRUE(x$symmetric)
	drop <- .lame_vc_absent(x)
	est <- if (vec) unname(tab) else unname(tab[, 1L])
	no_est <- is.na(est) & !rn %in% drop
	no_se <- if (vec || !"Std.Error" %in% colnames(tab)) rep(FALSE, length(rn)) else {
		is.na(tab[, "Std.Error"]) & !is.na(est) & !rn %in% drop
	}
	notes <- c(
		if (sym) "cab, vb and rho are not parameters of a symmetric model.",
		if ("rho" %in% rn[no_est]) rho_note %||% "rho is not reported: it is not estimated.",
		if ("rho" %in% rn[no_se]) sprintf(
			"rho = %.3g is the post hoc moment estimate of reciprocity; the model has no dyadic correlation, so it has no standard error.",
			est[rn == "rho"]
		),
		if (length(other <- setdiff(rn[no_est | no_se], "rho"))) {
			paste0(paste(other, collapse = ", "), " not reported: no estimate with a standard error.")
		}
	)
	keep <- !rn %in% drop & !no_est & !no_se
	shown <- rn[keep]
	legend <- c(
		if (all(c("va", "vb") %in% shown)) {
			if (bip) "va/vb: variances of the row/column effects" else "va/vb: variances of the sender/receiver effects"
		} else if ("va" %in% shown) "va: variance of the actor effects",
		if ("cab" %in% shown) "cab: their covariance",
		if ("rho" %in% shown) "rho: dyadic residual reciprocity",
		if ("ve" %in% shown) "ve: residual variance"
	)
	list(
		table = if (vec) tab[keep] else tab[keep, , drop = FALSE],
		legend = paste0(paste(legend, collapse = " | "), "."),
		notes = notes,
		eb_line = if (bip) {
			"va and vb are the fitted variances of the actor effects (the model's random-effect variances)."
		} else if (sym) {
			"va is the fitted variance of the actor effects (the model's random-effect variance)."
		} else {
			"va, cab and vb are the fitted covariance of the actor effects (the model's random-effect variances)."
		}
	)
}

# where the posterior sds of the effects, positions and product are kept
.ae_print_effect_sd <- function(x) {
	if (is.null(x$a_sd)) return(invisible(NULL))
	# a withheld product has no positions to report
	pos <- any(is.finite(x$U_sd))
	where <- c("{.code fit$a_sd}", "{.code fit$b_sd}", if (pos) c("{.code fit$U_sd}", "{.code fit$V_sd}", "{.code fit$UVPM_sd}"))
	cli::cli_text(cli::col_grey(paste0(
		"Posterior sds of the reported actor effects",
		if (pos) ", positions and product cells" else "",
		" (delta method under the joint Laplace covariance): ",
		paste(where, collapse = ", "),
		if (pos) "; {.fn latent_positions} reports them as {.code posterior_sd}." else "."
	)))
	invisible(NULL)
}

# one line on the estimator of a fast fit (`x` the fit or its summary)
.ae_print_estimator <- function(x, family, estimator = NULL) {
	if (!.ae_fit_eb(x)) return(invisible(NULL))
	how <- if (identical(estimator, "variational")) {
		"variational posterior of the effects and factors, coefficients and scales by empirical Bayes"
	} else "Laplace-marginal coefficients"
	cells <- if (identical(family, "poisson")) "Poisson-lognormal counts with the variance of the noise by marginal likelihood, " else
	if (identical(family, "normal")) "exact Gaussian cell with the variance of the noise by EM, " else ""
	cli::cli_text("Estimator: empirical Bayes ({cells}Gaussian prior on the actor effects, covariance by EM, {how})")
	invisible(NULL)
}

# the estimated hyperparameters whose uncertainty the coefficient standard errors of a fast fit carry
# (`includes`, fit$eb$vcov_includes) in words, or NULL when there are none
.ae_se_including <- function(includes) {
	if (!length(includes)) return(NULL)
	comps <- intersect(c("va", "cab", "vb", "rho", "ve"), includes)
	n <- length(comps)
	what <- c(
		if ("factor scale" %in% includes) "factor scale",
		if (n) paste0(
			"variance component", if (n > 1L) "s", " ",
			if (n > 1L) paste(paste(comps[-n], collapse = ", "), "and", comps[n]) else comps
		)
	)
	paste("including the uncertainty of the estimated", paste(what, collapse = " and of the "))
}

# what the coefficient standard errors of a fast fit carry: the uncertainty of the hyperparameters in
# `includes` and, unless the effect covariance is among them (every variance component of the model
# then enters), conditional on the variance components held at their estimates. NULL for a fit that
# does not record `includes`
.ae_se_clause <- function(includes) {
	if (is.null(includes)) return(NULL)
	held <- if (!"va" %in% includes) {
		paste0("conditional on the ", if (any(c("cab", "vb", "rho", "ve") %in% includes)) "other ", "variance components")
	}
	paste(c(.ae_se_including(includes), held), collapse = ", ")
}

#' Summarize an ame_als object
#'
#' @param object an \code{ame_als} object.
#' @param digits digits of the printed summary, kept in the summary for its print method (whose own \code{digits} overrides it).
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#' @return A list of class \code{"summary.ame_als"}, printed as a table.
#' @method summary ame_als
#' @export
summary.ame_als <- function(object, digits = NULL, ...) {
	.lame_refuse_dots(list(...), "summary")
	# coefficient table, with bootstrap se and interval columns when attached
	bs <- object$bootstrap
	# the normal quantile confint() uses, so the two give the same interval ends
	zq <- stats::qnorm(0.975)
	have_bs <- isTRUE(object$meta$uncertainty_available) &&
		!is.null(bs) && !is.null(bs$param_names) &&
		!is.null(bs$point_est)
	if (!have_bs && !is.null(object$eb$se)) {
		se <- object$eb$se[names(object$coefficients)]
		tab <- cbind(
			Estimate = object$coefficients,
			Std.Error = se,
			`CI 2.5%` = object$coefficients - zq * se,
			`CI 97.5%` = object$coefficients + zq * se
		)
		rownames(tab) <- names(object$coefficients)
	} else if (have_bs) {
		# its 95% intervals need the replicates that level needs
		.ae_boot_check_level(bs$n_valid, 0.95, arg = NULL)
		# align bootstrap columns with the coefficients by name
		coef_nms <- names(object$coefficients)
		match_idx <- match(coef_nms, bs$param_names)
		tab <- cbind(
			Estimate = object$coefficients,
			Std.Error = bs$se[match_idx],
			`CI 2.5%` = bs$ci_lo[match_idx],
			`CI 97.5%` = bs$ci_hi[match_idx]
		)
		rownames(tab) <- coef_nms
		# a coefficient the bootstrap gives no error for keeps its analytic one
		se_an <- unname(object$eb$se[coef_nms])
		miss <- !is.finite(tab[, "Std.Error"]) & is.finite(se_an)
		if (any(miss)) {
			tab[miss, "Std.Error"] <- se_an[miss]
			tab[miss, "CI 2.5%"] <- object$coefficients[miss] - zq * se_an[miss]
			tab[miss, "CI 97.5%"] <- object$coefficients[miss] + zq * se_an[miss]
		}
	} else {
		tab <- cbind(Estimate = object$coefficients)
	}
	out <- list(
		call = object$call,
		family = object$family,
		mode = object$mode,
		symmetric = object$symmetric,
		R = object$R,
		latent_strength = .lame_dim_strength(object),
		n_time = object$n_time,
		dims = object$dims,
		coefficients = tab,
		VC = object$VC,
		VC_table = .ae_vc_table(object),
		vc_fixed = object[c("family", "symmetric", "mode", "VC", "VC_se", "rho_estimation", "dcor")],
		effect_sd = object[c("a_sd", "U_sd", "UVPM_sd")],
		rho_note = .ae_rho_not_estimated_text(object),
		converged = object$converged,
		iterations = object$iterations,
		deviance = object$deviance,
		objective = object$objective,
		bias_correct = object$bias_correct,
		estimator = object$eb$estimator,
		information = if (!identical(object$R, 0L)) object$eb$variational$information,
		report_fold = if (!is.null(object$eb$report_fold)) TRUE,
		retirement = object$eb$retirement,
		unsettled = object$eb$unsettled,
		approximation_note = object$meta$approximation_note,
		uncertainty_available = isTRUE(object$meta$uncertainty_available),
		uncertainty_source = object$meta$uncertainty_source,
		bootstrap_R = object$meta$bootstrap_R,
		bootstrap_type = object$meta$bootstrap_type,
		vcov_includes = object$eb$vcov_includes,
		bootstrap_withheld = if (have_bs) bs$withheld,
		bootstrap_se_source = if (have_bs) bs$se_source
	)
	.lame_summary_digits(.fast_summary_close(out, object, "summary.ame_als"), digits)
}

#' Print a fast AME summary
#'
#' @param x a \code{summary.ame_als} object.
#' @param digits number of digits to display.
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#' @return \code{x}, invisibly.
#' @method print summary.ame_als
#' @export
print.summary.ame_als <- function(x, digits = attr(x, "digits") %||% 4, ...) {
	.lame_refuse_dots(list(...), "print")
	# argument checks (R/check_args.R)
	.chk_digits(digits)
	.lame_cli_stdout({
		cli::cli_h2("AME exploration summary")
		cli::cli_text("Algorithm: iterative block coordinate descent (Minhas & Hoff SIR estimator)")
		cli::cli_text("Family: {.field {x$family}} | Mode: {.field {x$mode}}{ifelse(x$symmetric, ' (symmetric)', '')} | R = {x$R}")
		if (!is.null(x$model_line)) cli::cli_text("Model: {x$model_line}")
		# dims$p counts the intercept with the covariates
		cli::cli_text("Network: {x$dims$n_row} x {x$dims$n_col}, {x$n_time} time slice{?s}, {x$dims$p - 1L} covariate{?s}")
		cli::cli_text("Converged: {.val {x$converged}} ({x$iterations} iteration{?s}); deviance = {round(x$deviance, digits)}{if (!is.null(x$objective) && is.finite(x$objective) && abs(x$objective - x$deviance) > 1e-8 * max(1, abs(x$deviance))) paste0(' (optimiser objective ', round(x$objective, digits), ')') else ''}")
		.lame_print_latent_lines(x)
		.ae_print_retirement(x$retirement, x$family)
		.ae_print_unsettled(x$unsettled)
		.ae_print_estimator(x, x$family, x$estimator)
		.ae_print_information(x$information)
		if (!is.null(x$dropped_line)) cli::cli_alert_info("{x$dropped_line}", wrap = TRUE)
		.ae_print_static_note(x)
		cli::cli_rule()
		cli::cli_text("{.strong Regression coefficients}")
		cli::cli_verbatim(utils::capture.output(print(round(x$coefficients, digits))))
		cli::cli_text("")
		cli::cli_text("{.strong Variance components}")
		vc_print <- .ae_vc_print(x$vc_fixed, if (is.null(x$VC_table)) x$VC else x$VC_table, x$rho_note)
		.ae_print_vc_block(x, vc_print, digits, gap = FALSE)
		cli::cli_rule()
		cli::cli_text(cli::col_grey(x$approximation_note))
		if (isTRUE(x$uncertainty_available)) {
			nm <- x$uncertainty_source %||% "bootstrap"
			Rb <- x$bootstrap_R %||% NA_integer_
			tp <- x$bootstrap_type %||% "parametric"
			cli::cli_text(cli::col_grey(
				"Coefficient standard errors and intervals: {nm} ({tp}, R = {Rb}). Use {.fn confint} for intervals."
			))
			.ae_print_withheld(list(withheld = x$bootstrap_withheld, se_source = x$bootstrap_se_source, type = x$bootstrap_type))
		} else if ("Std.Error" %in% colnames(x$coefficients)) {
			se_txt <- paste(c("Standard errors: Laplace approximation (penalised Fisher information)", .ae_se_clause(x$vcov_includes)), collapse = ", ")
			cli::cli_text(cli::col_grey(paste0(se_txt, "; intervals are Wald +/- 1.96 se.")))
		}
		boot_rows <- attr(x$VC_table, "boot_rows")
		if (length(boot_rows) > 0L) {
			cli::cli_text(cli::col_grey(
				"Variance components: bootstrap standard errors and intervals for {boot_rows}, the ones {.code confint(fit, which = \"vc\")} gives."
			))
		}
		if (!is.null(x$VC_table) && length(setdiff(rownames(x$VC_table)[is.finite(x$VC_table[, 3L])], boot_rows)) > 0L) {
			# a bipartite model has no cab or rho
			cli::cli_text(cli::col_grey(if (identical(x$mode, "bipartite")) {
				"Variance components: the inverse Fisher information of the marginal likelihood with the effects integrated out for va and vb, the inverse-gamma posterior less the effective number of mean parameters (normal) or the marginal-likelihood profile (counts) for ve; intervals on the log scale for variances (va and vb centred at the lognormal median of their posterior mean)."
			} else {
				"Variance components: the inverse Fisher information of the marginal likelihood with the effects integrated out for va, cab and vb, the inverse-gamma posterior less the effective number of mean parameters (normal) or the marginal-likelihood profile (counts) for ve, the pair likelihood for rho; intervals on the log scale for variances (va and vb centred at the lognormal median of their posterior mean), the Fisher z scale for rho and score-type, inside its bound, for cab."
			}))
		}
		.ae_print_effect_sd(x$effect_sd)
	})
	invisible(x)
}
