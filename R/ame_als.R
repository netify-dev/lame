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
	eg <- tryCatch(eigen(A, symmetric = TRUE), error = function(e) NULL)
	if (is.null(eg)) {
		out <- tryCatch(
			as.numeric(MASS::ginv(A) %*% bvec),
			error = function(e) cli::cli_abort(
				c('A linear system of the ALS fit could not be solved.', 'x' = '{conditionMessage(e)}'),
				class = 'lame_als_numerical',
				call = NULL
			)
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
	eg <- tryCatch(eigen(A, symmetric = TRUE), error = function(e) NULL)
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

# fewest resampling blocks for a block bootstrap; with fewer, the parametric
# scheme is used with a warning
.ae_min_boot_blocks <- 10L

# fn(j) for j in seq_len(n) on `workers` prescheduled forked workers, each piece with the warnings,
# messages, notes (.ae_notes) and error it raised, for .ae_fork_take() in the order of j
.ae_fork_map <- function(n, fn, workers) {
	one <- function(j) {
		.ae_notes$failures <- list()
		.ae_notes$fallbacks <- numeric(0)
		conds <- list()
		value <- withCallingHandlers(
			tryCatch(fn(j), error = function(e) structure(list(.lame_condition_text(e)), class = "ae_fork_error")),
			warning = function(w) {
				conds[[length(conds) + 1L]] <<- .lame_condition_text(w)
				invokeRestart("muffleWarning")
			},
			message = function(m) {
				conds[[length(conds) + 1L]] <<- .lame_condition_text(m)
				invokeRestart("muffleMessage")
			}
		)
		list(value = value, conds = conds, failures = .ae_notes$failures, fallbacks = .ae_notes$fallbacks)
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
	if (is.matrix(x)) {
		dn <- dimnames(x)
		out <- array(x, dim = c(nrow(x), ncol(x), 1L))
		dimnames(out) <- list(
			if (!is.null(dn)) dn[[1L]] else NULL,
			if (!is.null(dn)) dn[[2L]] else NULL,
			NULL
		)
		return(out)
	}
	cli::cli_abort("Each {.arg Xdyad} element must be a matrix or a 3D array.")
}

.ae_check_names <- function(nm, arg, slice, margin) {
	if (is.null(nm)) {
		cli::cli_abort(c(
			"Changing actor composition requires named network slices.",
			"i" = "{.arg {arg}} slice {slice} is missing {margin} names."
		))
	}
	if (anyNA(nm) || any(!nzchar(nm)) || anyDuplicated(nm)) {
		cli::cli_abort(c(
			"{.arg {arg}} slice {slice} has invalid {margin} names.",
			"i" = "Actor names must be unique, non-missing, and non-empty."
		))
	}
	nm
}

.ae_union_names <- function(nms, sort_names = FALSE) {
	out <- unique(unlist(nms, use.names = FALSE))
	if (sort_names) sort(out) else out
}

# the panel fitters return actors in the samplers' order, sorted by name. lame_als() and lame(method = "als")
# sort the data they are given once, on entry; a fit made from data a fit already holds leaves the order alone
.ae_actor_order <- new.env(parent = emptyenv())

.ae_actor_order_kept <- function(expr) {
	saved <- .ae_actor_order$kept
	.ae_actor_order$kept <- TRUE
	on.exit(.ae_actor_order$kept <- saved)
	expr
}

# a panel whose slices share one actor order, sorted by name; a covariate named with the same actors moves by
# name, any other by position. panels whose actors change are sorted when their slices are aligned
.ae_sort_panel_actors <- function(Y, Xdyad, Xrow, Xcol, bip) {
	out <- list(Y = Y, Xdyad = Xdyad, Xrow = Xrow, Xcol = Xcol)
	if (isTRUE(.ae_actor_order$kept)) return(out)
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
	row_sorted <- sort(rn)
	col_sorted <- if (bip) sort(cn) else row_sorted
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
		switch(
			length(d) - 1L,
			x[ri, ci, drop = FALSE],
			x[ri, ci, , drop = FALSE],
			x[ri, ci, , , drop = FALSE]
		)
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
	if (is.null(nm)) paste0(prefix, seq_len(p)) else nm
}

.ae_xdyad_list_for_balance <- function(Xdyad, Tt) {
	if (is.null(Xdyad)) return(NULL)
	if (is.array(Xdyad) && length(dim(Xdyad)) == 4L) {
		cli::cli_abort(c(
			"Changing actor composition with dyadic covariates requires {.arg Xdyad} as a per-period list.",
			"i" = "A 4D array has one fixed actor layout, so it cannot be aligned to changing actor sets."
		))
	}
	if (is.array(Xdyad) && length(dim(Xdyad)) == 3L && !is.list(Xdyad)) {
		cli::cli_abort(c(
			"{.arg Xdyad} for changing-composition longitudinal ALS is ambiguous as a 3D array.",
			"i" = "Supply a list of {Tt} matrices/arrays, one per time slice."
		))
	}
	if (!is.list(Xdyad)) Xdyad <- list(Xdyad)
	if (length(Xdyad) != Tt) {
		cli::cli_abort("{.arg Xdyad} must have one entry per time slice ({Tt}).")
	}
	lapply(Xdyad, .ae_dyad_to_3d)
}

.ae_node_list_for_balance <- function(Xn, Tt, arg) {
	if (is.null(Xn)) return(NULL)
	if (!is.list(Xn)) Xn <- list(Xn)
	if (length(Xn) != Tt) {
		cli::cli_abort("{.arg {arg}} must have one entry per time slice ({Tt}).")
	}
	lapply(Xn, as.matrix)
}

.ae_match_cov_names <- function(got, expected, arg, slice, margin) {
	if (is.null(got)) return(expected)
	if (!setequal(got, expected)) {
		cli::cli_abort(c(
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
	row_sets_same <- all_named && all(vapply(seq_len(Tt), function(t) {
		setequal(rnames[[t]], rnames[[1L]])
	}, logical(1)))
	col_sets_same <- all_named && all(vapply(seq_len(Tt), function(t) {
		setequal(cnames[[t]], cnames[[1L]])
	}, logical(1)))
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
		cli::cli_abort(c(
			"Changing actor composition requires row and column names on every network slice.",
			"i" = "Slice dimensions or actor names differ across time, so actors must be matched by name."
		))
	}
	for (t in seq_len(Tt)) {
		rnames[[t]] <- .ae_check_names(rnames[[t]], "Y", t, "row")
		cnames[[t]] <- .ae_check_names(cnames[[t]], "Y", t, "column")
		if (!bip && !setequal(rnames[[t]], cnames[[t]])) {
			cli::cli_abort(c(
				"Unipartite changing-composition panels require the same row and column actor set within each slice.",
				"i" = "Slice {t} has row and column names that do not match."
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
		Xd <- .ae_xdyad_list_for_balance(Xdyad, Tt)
		pd1 <- dim(Xd[[1L]])[3L]
		dn1 <- dimnames(Xd[[1L]])
		xn <- if (length(dn1) >= 3L && !is.null(dn1[[3L]])) {
			dn1[[3L]]
		} else paste0("dyad", seq_len(pd1))
		Xdyad_bal <- vector("list", Tt)
		names(Xdyad_bal) <- names(Ylist)
		for (t in seq_len(Tt)) {
			xt <- Xd[[t]]
			dd <- dim(xt)
			if (dd[1L] != nrow(Ylist[[t]]) || dd[2L] != ncol(Ylist[[t]])) {
				cli::cli_abort(c(
					"{.arg Xdyad} dimensions must match {.arg Y} before actor-set balancing.",
					"i" = "Y slice {t} is {nrow(Ylist[[t]])}x{ncol(Ylist[[t]])}; Xdyad slice {t} is {dd[1L]}x{dd[2L]}."
				))
			}
			if (dd[3L] != pd1) {
				cli::cli_abort(c(
					"All {.arg Xdyad} slices must hold the same number of covariates.",
					"i" = "Slice 1 has {pd1}; slice {t} has {dd[3L]}."
				))
			}
			dn <- dimnames(xt)
			xdn <- if (length(dn) >= 3L) dn[[3L]] else NULL
			if (!is.null(xdn) && !identical(xdn, xn)) {
				cli::cli_abort(c(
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
		Xn <- .ae_node_list_for_balance(Xn, Tt, arg)
		p1 <- ncol(Xn[[1L]])
		xn <- .ae_covariate_names(Xn[[1L]], p1, prefix)
		out_list <- vector("list", Tt)
		names(out_list) <- names(Ylist)
		for (t in seq_len(Tt)) {
			xt <- as.matrix(Xn[[t]])
			if (nrow(xt) != length(actor_names_t[[t]]) || ncol(xt) != p1) {
				cli::cli_abort(c(
					"{.arg {arg}} dimensions must match the corresponding {.arg Y} actor margin before balancing.",
					"i" = "Slice {t} should be {length(actor_names_t[[t]])} x {p1}; got {nrow(xt)} x {ncol(xt)}."
				))
			}
			got_cols <- colnames(xt)
			if (!is.null(got_cols) && !identical(got_cols, xn)) {
				cli::cli_abort(c(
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
			cli::cli_abort(c(
				"{.arg {nm}} covariate {.val {j}} is entirely NA in every period.",
				"i" = "An all-NA covariate cannot be identified; drop it or supply values."
			))
		}
		what <- if (length(bad) == 1L) "covariate" else "covariates"
		verb <- if (length(bad) == 1L) "is" else "are"
		cli::cli_abort(c(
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
	node_time_policy = c("mean", "dynamic", "quiet"),
	row_presence = NULL,
	col_presence = NULL,
	row_source = NULL
) {
	node_time_policy <- match.arg(node_time_policy)
	# dyadic covariates to the design array
	dcols <- list(); dnms <- character(0)
	if (!is.null(Xdyad)) {
		pd <- dim(Xdyad[[1]])[3]
		dn0 <- dimnames(Xdyad[[1]])
		dnm <- if (length(dn0) >= 3L) dn0[[3]] else NULL
		raw_dnm <- .ae_default(dnm, paste0("dyad", seq_len(pd)))
		for (t in seq_len(Tt)) {
			dnt <- dimnames(Xdyad[[t]])
			dnmt <- if (length(dnt) >= 3L) dnt[[3]] else NULL
			if (!is.null(dnmt) && !identical(dnmt, raw_dnm)) {
				cli::cli_abort(c(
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
			base_nm <- .ae_default(dnm[k], paste0("dyad", k))
			dnms <- c(dnms, .lame_apply_suffix(base_nm, "dyad"))
		}
	}
	pd <- length(dcols)
	X <- array(0, dim = c(nr, nc, pd, Tt))
	for (k in seq_len(pd)) X[, , k, ] <- dcols[[k]]
	# missing covariate cells are unobserved (.ae_cov_na_cells), so this 0 is never used
	X[is.na(X)] <- 0
	if (pd > 0) dimnames(X) <- list(NULL, NULL, dnms, NULL)

	# node covariates to per-actor means over observed periods, plus period arrays;
	# an actor missing in every period gets 0
	# `source` names the argument each column came from (a symmetric fit merges Xrow and Xcol)
	node_means <- function(Xn, n, suffix, lbl, presence = NULL, source = NULL) {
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
			W_arr[, k, ] <- vals
			if (any(miss)) {
				W[!is.finite(W[, k]), k] <- 0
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
				if (is.finite(within) && within > 1e-8) {
					varies <- TRUE
					if (!is.null(source)) lbl <- source[k]
				}
			}
		}
		if (varies && !identical(node_time_policy, "quiet")) {
			msg <- if (identical(node_time_policy, "dynamic")) {
				c(
					"A {lbl} covariate varies within actor across time slices.",
					"i" = "Dynamic ALS uses period-specific node values for node coefficients selected by {.arg dynamic_beta}.",
					"i" = "Static node coefficients still use the per-actor mean."
				)
			} else {
				c(
					"A {lbl} covariate varies within actor across time slices.",
					"i" = "ALS summarises each node covariate by its per-actor mean, so within-actor covariate changes are not used.",
					"i" = "Use {.fn lame} with {.arg method = \"als\"} and a node block in {.arg dynamic_beta} for period-specific node values on the dynamic ALS path."
				)
			}
			cli::cli_warn(msg)
		}
		W[!is.finite(W)] <- 0
		W_arr[!is.finite(W_arr)] <- 0
		# add row/col suffixes without doubling existing ones
		base_nm <- .ae_default(nm0, paste0(lbl, seq_len(p)))
		colnames(W) <- .lame_apply_suffix(base_nm, sub("^_", "", suffix))
		dimnames(W_arr) <- list(NULL, colnames(W), NULL)
		list(mean = W, arr = W_arr)
	}
	row_node <- node_means(Xrow, nr, "_row", "row", row_presence, row_source)
	col_node <- node_means(Xcol, nc, "_col", "col", col_presence)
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
	node_time_policy = c("mean", "dynamic", "quiet"),
	symmetric = FALSE,
	sym_node_merge = TRUE
) {
	node_time_policy <- match.arg(node_time_policy)

	# Y to a list of matrices
	if (longitudinal) {
		if (is.array(Y) && length(dim(Y)) == 3L) {
			Ylist <- lapply(seq_len(dim(Y)[3]), function(t) Y[, , t])
			names(Ylist) <- dimnames(Y)[[3]]
		} else if (is.list(Y)) {
			Ylist <- Y
		} else {
			cli::cli_abort(c(
				"{.arg Y} for {.fn lame_als} must be a list of matrices or a 3D array.",
				"i" = "Received an object of class {.cls {class(Y)[1]}}."
			))
		}
	} else {
		if (!is.matrix(Y)) {
			cli::cli_abort(c(
				"{.arg Y} for {.fn ame_als} must be a matrix.",
				"i" = "For longitudinal data use {.fn lame_als}."
			))
		}
		Ylist <- list(Y)
	}
	Tt <- length(Ylist)
	if (Tt < 1L) cli::cli_abort("{.arg Y} contains no network slices.")

	bip <- identical(mode, "bipartite")
	# a panel whose actors change is aligned to their names in the samplers' order, sorted
	panel <- .ae_balance_longitudinal_inputs(Ylist, Xdyad, Xrow, Xcol, bip, sort_names = longitudinal)
	Ylist <- panel$Y
	Xdyad <- panel$Xdyad
	Xrow <- panel$Xrow
	Xcol <- panel$Xcol

	nr <- nrow(Ylist[[1]]); nc <- ncol(Ylist[[1]])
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
			cli::cli_abort(c(
				"All network slices must share the same dimensions.",
				"i" = "Slice 1 is {nr}x{nc} but slice {t} is {nrow(Ylist[[t]])}x{ncol(Ylist[[t]])}."
			))
		}
		if (longitudinal && t > 1L) {
			rnt <- rownames(Ylist[[t]]); cnt <- colnames(Ylist[[t]])
			if ((!is.null(rn1) && !is.null(rnt) && !identical(rnt, rn1)) ||
					(!is.null(cn1) && !is.null(cnt) && !identical(cnt, cn1))) {
				cli::cli_abort(c(
					"Network slices were not aligned to a common actor order.",
					"i" = "This is an internal input-preparation error; please report it."
				))
			}
		}
	}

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

	# Y to the canonical array with the unipartite diagonal blanked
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
			cli::cli_warn(c(
				"Time slice{?s} {.val {empty}} {?has/have} no observed entries.",
				"i" = "Empty slices contribute nothing to the fit; check for an all-missing network."
			))
		}
	}

	# covariates to per-period lists
	norm_dyad <- function(Xd) {
		if (is.null(Xd)) return(NULL)
		if (!longitudinal) {
			Xd <- list(Xd)
		} else if (is.array(Xd) && length(dim(Xd)) == 4L) {
			Xd <- lapply(seq_len(dim(Xd)[4]), function(t) Xd[, , , t])
		} else if (is.array(Xd) && length(dim(Xd)) == 3L && !is.list(Xd)) {
			# a 3-d array is ambiguous for a panel (covariates or time?)
			cli::cli_abort(c(
				"{.arg Xdyad} for {.fn lame_als} is a 3D array, which is ambiguous.",
				"i" = "Supply a list of {Tt} matrices/arrays (one per time slice),",
				"i" = "or a 4D array {.code [n_row, n_col, p, T]}."
			))
		} else if (!is.list(Xd)) {
			Xd <- list(Xd)
		}
		if (length(Xd) != Tt) {
			cli::cli_abort("{.arg Xdyad} must have one entry per time slice ({Tt}).")
		}
		lapply(Xd, .ae_dyad_to_3d)
	}
	norm_node <- function(Xn, arg) {
		if (is.null(Xn)) return(NULL)
		if (!longitudinal || !is.list(Xn)) Xn <- list(Xn)
		if (length(Xn) != Tt) {
			cli::cli_abort("{.arg {arg}} must have one entry per time slice ({Tt}).")
		}
		lapply(Xn, function(x) {
			m <- as.matrix(x)
			if (!is.null(m) && !is.numeric(m) && !is.logical(m)) cli::cli_abort("{.arg {arg}} must be numeric.")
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
			cli::cli_abort(c(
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
	if (!is.null(Xrow)) {
		Xrow <- lapply(seq_len(Tt), function(t) {
			align_node_slice(
				Xrow[[t]],
				row_names,
				"Xrow",
				t,
				"row",
				y_has_row_names
			)
		})
	}
	if (!is.null(Xcol)) {
		Xcol <- lapply(seq_len(Tt), function(t) {
			align_node_slice(
				Xcol[[t]],
				col_names,
				"Xcol",
				t,
				"column",
				y_has_col_names
			)
		})
	}

	if (!is.null(Xdyad)) {
		pd1 <- dim(Xdyad[[1]])[3]
		for (t in seq_len(Tt)) {
			dd <- dim(Xdyad[[t]])
			if (dd[1] != nr || dd[2] != nc) {
				cli::cli_abort(c(
					"{.arg Xdyad} dimensions must match {.arg Y}.",
					"i" = "Y is {nr}x{nc}; Xdyad slice {t} is {dd[1]}x{dd[2]}."
				))
			}
			if (dd[3] != pd1) {
				cli::cli_abort(c(
					"All {.arg Xdyad} slices must hold the same number of covariates.",
					"i" = "Slice 1 has {pd1}; slice {t} has {dd[3]}."
				))
			}
		}
	}
	if (!is.null(Xrow)) {
		pr1 <- ncol(Xrow[[1]])
		for (t in seq_len(Tt)) {
			if (nrow(Xrow[[t]]) != nr || ncol(Xrow[[t]]) != pr1) {
				cli::cli_abort(c(
					"All {.arg Xrow} slices must be {nr} x {pr1} (rows = row/sender nodes).",
					"i" = "Slice {t} is {nrow(Xrow[[t]])} x {ncol(Xrow[[t]])}."
				))
			}
		}
	}
	if (!is.null(Xcol)) {
		pc1 <- ncol(Xcol[[1]])
		for (t in seq_len(Tt)) {
			if (nrow(Xcol[[t]]) != nc || ncol(Xcol[[t]]) != pc1) {
				cli::cli_abort(c(
					"All {.arg Xcol} slices must be {nc} x {pc1} (rows = column/receiver nodes).",
					"i" = "Slice {t} is {nrow(Xcol[[t]])} x {ncol(Xcol[[t]])}."
				))
			}
		}
	}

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
	cov_na <- list(n = 0L, row = integer(0), col = integer(0))
	if (any(vapply(c(Xdyad, Xrow, Xcol), anyNA, logical(1L)))) {
		miss <- .ae_cov_na_cells(
			Xdyad,
			Xrow,
			Xcol,
			nr,
			nc,
			Tt,
			symmetric = isTRUE(symmetric) && !bip
		)
		lost <- miss & !is.na(Yarr)
		if (any(lost)) {
			obs0 <- !is.na(Yarr)
			Yarr[lost] <- NA_real_
			obs1 <- !is.na(Yarr)
			cov_na$n <- sum(lost)
			cov_na$row <- unname(which(rowSums(obs0) > 0 & rowSums(obs1) == 0))
			cov_na$col <- unname(which(
				rowSums(colSums(obs0)) > 0 &
					rowSums(colSums(obs1)) == 0
			))
		}
	}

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
		row_source = row_source
	)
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
		node_nms <- paste0(sym_cov$stems, "_node")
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
		row_presence = panel$row_presence,
		col_presence = panel$col_presence,
		actor_presence = panel$actor_presence
	)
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
	psolve <- function(K, rhs) {
		eg <- eigen((K + t(K)) / 2, symmetric = TRUE)
		thr <- max(abs(eg$values)) * sqrt(.Machine$double.eps)
		keep <- abs(eg$values) > thr
		Qk <- eg$vectors[, keep, drop = FALSE]
		as.vector(Qk %*% (crossprod(Qk, rhs) / eg$values[keep]))
	}
	if (symmetric) {
		K <- diag(x = cnt_row, nrow = length(cnt_row)) + wsum
		a <- psolve(K, base_rs)
		a[cnt_row == 0] <- 0
		return(list(a = a, b = a))
	}
	np <- length(cnt_row); nq <- length(cnt_col)
	K <- matrix(0, np + nq, np + nq)
	K[seq_len(np), seq_len(np)] <- diag(x = cnt_row, nrow = np)
	K[np + seq_len(nq), np + seq_len(nq)] <- diag(x = cnt_col, nrow = nq)
	K[seq_len(np), np + seq_len(nq)] <- wsum
	K[np + seq_len(nq), seq_len(np)] <- t(wsum)
	sol <- psolve(K, c(base_rs, base_cs))
	a <- sol[seq_len(np)]; b <- sol[np + seq_len(nq)]
	a[cnt_row == 0] <- 0; b[cnt_col == 0] <- 0
	list(a = a, b = b)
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
		ch <- tryCatch(chol(K), error = function(e) NULL)
		if (is.null(ch)) return(NULL)
		rc <- tryCatch(rcond(ch, triangular = TRUE), error = function(e) 0)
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
	if (length(max_iter) != 1L || !is.finite(max_iter) || max_iter < 1) {
		cli::cli_abort("{.arg max_iter} must be a single positive integer.")
	}
	if (length(tol) != 1L || !is.finite(tol) || tol <= 0) {
		cli::cli_abort("{.arg tol} must be a single positive number.")
	}

	d <- dim(Z)
	nr <- d[1]; nc <- d[2]; Tt <- d[3]
	p <- dim(X)[3]

	mask <- is.finite(Z)
	if (!any(mask)) {
		cli::cli_abort(c(
			"No observed cells: the working response is entirely missing.",
			"i" = "Check that {.arg Y} has observed (non-NA, off-diagonal) entries."
		))
	}
	Zf <- Z; Zf[!mask] <- 0

	# observation weights: unit by default, family working weights under IRLS
	Warr <- array(0, dim = d)
	if (is.null(weights)) {
		Warr[mask] <- 1
	} else {
		ww <- weights
		ww[!mask | !is.finite(ww)] <- 0
		ww[ww < 0] <- 0
		Warr <- ww
	}
	# weighted observed-cell total per dyad
	wsum <- rowSums(Warr, dims = 2L)
	cnt_row <- rowSums(wsum)
	cnt_col <- colSums(wsum)

	# initialization, warm started when supplied
	mu <- .ae_default(init$mu, 0)
	beta <- .ae_default(init$beta, rep(0, p))
	if (length(beta) != p) beta <- rep(0, p)
	a <- .ae_default(init$a, rep(0, nr))
	b <- .ae_default(init$b, rep(0, nc))
	if (length(a) != nr) a <- rep(0, nr)
	if (length(b) != nc) b <- rep(0, nc)
	U <- init$U; V <- init[["V"]]; L <- init$L
	Omat <- matrix(0, nr, nc)
	if (R > 0 && !is.null(U)) {
		if (symmetric && !is.null(L)) {
			Omat <- U %*% (L * t(U))
		} else if (!is.null(V)) {
			Omat <- tcrossprod(U, V)
		}
	}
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
	if (lin$rank_deficient) {
		cn <- c(
			"intercept",
			if (length(dimnames(X)) >= 3L && length(dimnames(X)[[3L]]) == p) dimnames(X)[[3L]] else if (p > 0L) paste0("x", seq_len(p))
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
		aliased <- cn[qx$pivot[-seq_len(qx$rank)]]
		cli::cli_abort(
			c(
				"The regression design (intercept + dyadic covariates) is exactly rank-deficient.",
				"x" = "Aliased column{?s}: {.val {aliased}}.",
				"i" = "Drop a constant covariate (the intercept already covers it) or one covariate of each linearly dependent set; near-collinearity is not refused."
			),
			class = "lame_design_rank"
		)
	}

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
				cli::cli_abort(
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
			cli::cli_abort("The Gaussian convergence certificate requires an unweighted, unpenalized fit.")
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
	ch <- tryCatch(chol(Kg), error = function(e) NULL)
	if (!is.null(ch)) {
		pivot <- diag(ch)^2
		if (all(is.finite(pivot)) && min(pivot) > 1e-10 * max(pivot)) {
			return(chol2inv(ch))
		}
	}
	# minimum-norm pseudo-inverse, the gauge of the reported a, b
	eg <- tryCatch(eigen(Kg, symmetric = TRUE), error = function(e) cli::cli_abort(
		c('The additive-effect information of the ALS fit could not be decomposed.', 'x' = '{conditionMessage(e)}'),
		class = 'lame_als_numerical',
		call = NULL
	))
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
	L2 <- tryCatch(chol((S2 + t(S2)) / 2), error = function(e) NULL)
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
		error = function(e) NULL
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
			eg <- eigen((Omat + t(Omat)) / 2, symmetric = TRUE)
			idx <- order(abs(eg$values), decreasing = TRUE)[seq_len(R)]
			U <- eg$vectors[, idx, drop = FALSE]
			L <- eg$values[idx]
			V <- U
		} else {
			sv <- svd(Omat)
			dd <- sqrt(pmax(sv$d[seq_len(R)], 0))
			U <- sweep(sv$u[, seq_len(R), drop = FALSE], 2, dd, "*")
			V <- sweep(sv$v[, seq_len(R), drop = FALSE], 2, dd, "*")
			L <- NULL
		}
		# keep the product equal to its factors after truncation
		O_R <- if (symmetric) U %*% (L * t(U)) else tcrossprod(U, V)
		if (max(abs(Omat - O_R)) > 1e-8 * max(1, max(abs(Omat)))) Omat <- O_R
	}
	if (!is.null(U)) dimnames(U) <- list(prep$row_names, paste0("dim", seq_len(R)))
	if (!is.null(V)) dimnames(V) <- list(prep$col_names, paste0("dim", seq_len(R)))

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

	# linear predictor on the link scale from the raw additive effects
	EZ <- vector("list", Tt)
	ab_raw <- outer(a_raw, b_raw, "+")
	resid_list <- vector("list", Tt)
	ve_num <- 0; ve_den <- 0
	vew_num <- 0 # weighted (IRLS dispersion) numerator
	for (t in seq_len(Tt)) {
		xb <- matrix(0, nr, nc)
		if (prep$p_dyad > 0) for (k in seq_len(prep$p_dyad)) {
			xb <- xb + beta_dyad[k] * prep$X[, , k, t]
		}
		ez <- mu + xb + ab_raw + Omat
		EZ[[t]] <- ez
		r <- Z[, , t] - ez
		resid_list[[t]] <- r
		mt <- mask[, , t]
		ve_num <- ve_num + sum(r[mt]^2)
		ve_den <- ve_den + sum(mt)
		if (!is.null(Wobs)) {
			wt <- Wobs[, , t]
			ok <- mt & is.finite(wt)
			vew_num <- vew_num + sum(wt[ok] * r[ok]^2)
		}
	}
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
	ve_noise <- if (!is.null(Wobs) && ve_den > 0) {
		vew_num / max(ve_den - df_mean, 1)
	} else {
		ve
	}
	# binary IRLS: the link fixes the latent error variance at 1; the working-scale
	# dispersion is kept as the diagnostic ve_working
	ve_working <- NULL
	if (identical(family, "binary") && !is.null(link)) {
		ve_working <- if (!is.null(Wobs) && ve_den > 0) {
			vew_num / ve_den
		} else if (ve_den > 0) {
			ve_num / ve_den
		} else {
			NA_real_
		}
		ve <- 1
	}
	# a normal EB fit estimates the noise variance as a hyperparameter (ame_als_gauss.R)
	if (eb && identical(family, "normal") && is.finite(fit$ve)) {
		ve_working <- ve
		ve <- fit$ve
		ve_noise <- ve
	}
	# Poisson IRLS fits the marginal log-mean, the latent predictor plus ve / 2: ve
	# comes from the count overdispersion and the level is moved to the latent scale
	# by subtracting ve / 2, so response-scale predictions are unchanged
	pois_latent_var <- 0
	if (identical(family, "poisson") && identical(link, "log")) {
		ve_working <- if (ve_den > 0) ve_num / max(ve_den - df_mean, 1) else NA_real_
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
	names(a) <- prep$row_names
	names(b) <- prep$col_names

	# variance components, with VC columns as in ame() and lame(); va and vb are
	# variances of the covariate-orthogonal effects over non-isolated actors
	va_raw <- if (sum(active_row) > 1) stats::var(a[active_row == 1]) else NA_real_
	vb_raw <- if (symmetric) {
		NA_real_
	} else if (sum(active_col) > 1) {
		stats::var(b[active_col == 1])
	} else {
		NA_real_
	}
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
	cab <- if (symmetric || prep$bip) {
		NA_real_
	} else {
		both <- active_row == 1 & active_col == 1
		if (sum(both) > 2) stats::cov(a[both], b[both]) else NA_real_
	}
	if (eb) {
		# EB: the actor-effect covariance is the variance component itself
		va <- fit$sab[1L, 1L]
		vb <- if (symmetric) NA_real_ else fit$sab[2L, 2L]
		cab <- if (symmetric || prep$bip) NA_real_ else fit$sab[1L, 2L]
	}
	rho <- 0
	if (!prep$bip && !symmetric) {
		# pool (i,j) and (j,i) residual pairs across periods
		e_ij <- numeric(0); e_ji <- numeric(0)
		for (t in seq_len(Tt)) {
			rt <- resid_list[[t]]
			ut <- upper.tri(rt)
			e_ij <- c(e_ij, rt[ut])
			e_ji <- c(e_ji, t(rt)[ut])
		}
		ok <- is.finite(e_ij) & is.finite(e_ji)
		if (sum(ok) > 2) {
			rho <- suppressWarnings(stats::cor(e_ij[ok], e_ji[ok]))
			if (!is.finite(rho)) rho <- 0
		}
	}
	VC <- c(va = va, cab = cab, vb = vb, rho = rho, ve = ve)

	# response-scale fitted values with the unipartite diagonal blanked; IRLS fits
	# use their link, the transform path its own inverse maps
	fitted_list <- vector("list", Tt)
	for (t in seq_len(Tt)) {
		fitted_list[[t]] <- if (!is.null(link)) {
			switch(
				paste(family, link),
				# EZ is on the latent scale, so the count mean adds ve / 2
				"poisson log" = exp(EZ[[t]] + pois_latent_var / 2),
				"binary logit" = stats::plogis(EZ[[t]]),
				"binary probit" = stats::pnorm(EZ[[t]]),
				EZ[[t]]
			)
		} else switch(
			family,
			normal = EZ[[t]],
			poisson = .poisson_inverse_log1p(EZ[[t]]),
			binary = stats::pnorm(EZ[[t]])
		)
		if (!prep$bip) { # self-ties are undefined
			diag(EZ[[t]]) <- NA_real_
			diag(fitted_list[[t]]) <- NA_real_
		}
		dimnames(fitted_list[[t]]) <- list(prep$row_names, prep$col_names)
		dimnames(EZ[[t]]) <- list(prep$row_names, prep$col_names)
	}
	names(EZ) <- prep$time_names
	names(fitted_list) <- prep$time_names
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

	approx_note <- if (family == "normal" && eb) {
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

	out <- list(
		call = call,
		family = family,
		mode = mode,
		symmetric = symmetric,
		R = R,
		longitudinal = longitudinal,
		mu = mu,
		beta = beta,
		a = a,
		b = b,
		U = U,
		V = V,
		L = L,
		G = if (prep$bip && R > 0) diag(R) else NULL,
		# point estimate of the double-centered multiplicative surface (U L U' when
		# symmetric, U V' otherwise), named as in the MCMC fits
		UVPM = if (R > 0 && !is.null(fit$Omat)) {
			m <- Omat
			if (!is.null(prep$row_names) && nrow(m) == length(prep$row_names))
				rownames(m) <- prep$row_names
			if (!is.null(prep$col_names) && ncol(m) == length(prep$col_names))
				colnames(m) <- prep$col_names
			m
		} else NULL,
		ULUPM = if (R > 0 && isTRUE(symmetric) && !is.null(fit$Omat)) {
			m <- Omat
			if (!is.null(prep$row_names) && nrow(m) == length(prep$row_names))
				dimnames(m) <- list(prep$row_names, prep$row_names)
			m
		} else NULL,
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
		fitted = fitted_list,
		YPM = fitted_list,
		residuals = resid_list,
		iterations = fit$iterations,
		converged = fit$converged,
		deviance = dev_reported,
		objective = fit$sse,
		dev_history = fit$dev_history,
		n_time = Tt,
		dims = list(n_row = nr, n_col = nc, p = length(beta)),
		row_names = prep$row_names,
		col_names = prep$col_names,
		x_names = names(beta),
		time_names = prep$time_names,
		Y = prep$Yarr,
		X = prep$X,
		W_row = prep$W_row,
		W_col = prep$W_col,
		changing_composition = isTRUE(prep$changing_composition),
		row_presence = prep$row_presence,
		col_presence = prep$col_presence,
		actor_presence = prep$actor_presence,
		dynamic_uv = FALSE,
		dynamic_ab = FALSE,
		dynamic_beta = FALSE,
		dynamic = list(
			uv = FALSE,
			uv_kind = NULL,
			ab = FALSE,
			beta = FALSE,
			beta_kind = NULL,
			snap_model_estimated = FALSE,
			t_model_estimated = FALSE,
			mode = mode
		),
		meta = list(
			sampler = "bcd",
			algorithm = "iterative block coordinate descent (Hoff & Minhas SIR estimator)",
			uncertainty_available = FALSE,
			approximation_note = approx_note
		)
	)
	if (eb) {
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
	}
	# longitudinal fits are "lame_als" and both inherit from "ame_als"
	class(out) <- if (isTRUE(longitudinal)) c("lame_als", "ame_als") else "ame_als"
	if (isTRUE(estimate_rho)) out <- .ae_update_response_rho(out, link)
	# the identified report of an empirical-bayes fit, last so every step above reads the fitted state
	if (!eb) return(out)
	.ae_eb_attach_se(.ae_report_fold(out), fit$eb_vcov$report_se, longitudinal)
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
		error = function(e) e
	)
	if (inherits(bt, "error")) {
		.ae_note_boot_not_run(conditionMessage(bt))
		fit$meta$bootstrap_not_run <- conditionMessage(bt)
		return(fit)
	}
	fit$bootstrap <- bt
	# record the attached bootstrap for confint, summary and print
	if (is.null(fit$meta)) fit$meta <- list()
	fit$meta$uncertainty_available <- TRUE
	fit$meta$uncertainty_source <- "bootstrap"
	fit$meta$bootstrap_R <- R_boot
	# the scheme that ran, which differs from the request on a panel too short for blocks
	fit$meta$bootstrap_type <- bt$type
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
		cli::cli_abort("{.arg dcor} must be {.val TRUE} or {.val FALSE}.")
	}
	dcor
}

# validate the prior list of the static estimators; only s20, the inverse-gamma
# prior scale of the noise variance, is used, and other keys are reported
.ae_check_prior <- function(prior, family) {
	if (is.null(prior)) return(NULL)
	if (!is.list(prior) || (length(prior) > 0L && is.null(names(prior)))) {
		cli::cli_abort("{.arg prior} must be NULL or a named list.")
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
	node_time_policy = c("mean", "dynamic", "quiet"),
	report_cov_na = TRUE,
	dcor = FALSE,
	dcor_given = FALSE,
	prior = NULL,
	bootstrap = FALSE
) {
	node_time_policy <- match.arg(node_time_policy)
	estimator <- match.arg(estimator)

	# amen-era family aliases, as in ame() and lame()
	amen_aliases <- c(
		nrm = "normal", bin = "binary", ord = "ordinal",
		pois = "poisson"
	)
	if (length(family) == 1L && is.character(family) &&
			family %in% names(amen_aliases)) {
		new_family <- unname(amen_aliases[family])
		cli::cli_inform(c(
			"i" = "{.arg family} = {.val {family}} (amen-style) accepted as alias for {.val {new_family}}.",
			"i" = "Update your script to {.code family = \"{new_family}\"} when convenient."
		))
		family <- new_family
	}
	# exact family matching with the error message of ame() and lame()
	valid_families <- c("normal", "binary", "ordinal", "poisson")
	if (length(family) != 1L || !is.character(family) ||
			!family %in% valid_families) {
		cli::cli_abort(c(
			"{.arg family} = {.val {family}} is not a recognised family.",
			"i" = "Choose one of: {.val {valid_families}}."
		))
	}
	if (!family %in% .ae_supported_families) {
		supported <- .ae_supported_families
		cli::cli_abort(c(
			"family = {.val {family}} is not supported by the ALS estimator.",
			"i" = "Supported families: {.val {supported}}.",
			"i" = "{.val {family}} is a rank likelihood with no well-defined Gaussian working response; use {.fn ame} or {.fn lame} (MCMC) instead."
		))
	}
	mode <- match.arg(mode, c("unipartite", "bipartite"))
	# BCD is deterministic; `seed` only drives the random starts of `multistart`

	# Y must be numeric with no Inf or NaN
	y_vals <- if (is.list(Y)) unlist(Y, use.names = FALSE) else Y
	if (!is.numeric(y_vals) && !is.logical(y_vals)) {
		cli::cli_abort("{.arg Y} must be numeric.")
	}
	if (any(is.infinite(y_vals) | is.nan(y_vals))) {
		cli::cli_abort(c(
			"{.arg Y} contains infinite or NaN values.",
			"i" = "Only finite values and {.val NA} (missing) are allowed."
		))
	}
	# Poisson responses must be non-negative integer counts
	if (identical(family, "poisson")) .lame_check_poisson_counts(Y)
	# refuse Inf or NaN in covariates
	for (cov_nm in c("Xdyad", "Xrow", "Xcol")) {
		cov_val <- get(cov_nm)
		if (!is.null(cov_val)) {
			vals <- if (is.list(cov_val)) {
				unlist(lapply(cov_val, function(z) as.numeric(z)), use.names = FALSE)
			} else as.numeric(cov_val)
			if (any(is.infinite(vals) | is.nan(vals))) {
				cli::cli_abort(c(
					"{.arg {cov_nm}} contains infinite or NaN values.",
					"i" = "Only finite values and {.val NA} (missing) are allowed."
				))
			}
		}
	}
	.lame_als_check_covariate_scale(Xdyad, Xrow, Xcol)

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
		cli::cli_abort(c(
			"Network is rectangular ({prep$nr}x{prep$nc}) but mode = {.val unipartite}.",
			"i" = "Use mode = {.val bipartite} for rectangular networks."
		))
	}
	if (symmetric && prep$bip) {
		cli::cli_warn("{.arg symmetric} is ignored for bipartite networks.")
		symmetric <- FALSE
	}
	if (symmetric && prep$nr != prep$nc) {
		cli::cli_abort("Symmetric models require a square network.")
	}
	# a symmetric fit needs a symmetric Y
	if (symmetric && prep$nr == prep$nc) {
		for (t in seq_len(prep$Tt)) {
			Yt <- prep$Yarr[, , t]
			off <- Yt - t(Yt)
			if (any(is.finite(off)) && max(abs(off), na.rm = TRUE) > 1e-8) {
				cli::cli_abort(c(
					"{.arg symmetric} = TRUE, but {.arg Y} is not symmetric.",
					"i" = "Symmetrize the input or set {.arg symmetric} = FALSE."
				))
			}
		}
	}

	if (length(R) != 1L || anyNA(R) || R < 0 ||
			!isTRUE(all.equal(R, round(R)))) {
		cli::cli_abort("{.arg R} must be a single non-negative integer.")
	}
	R <- as.integer(R)
	rmax <- min(prep$nr, prep$nc)
	if (R >= rmax) {
		cli::cli_abort(c(
			"{.arg R} = {R} must be smaller than min(n_row, n_col) = {rmax}."
		))
	}

	# symmetrize dyadic covariates so beta' x_ij is symmetric
	if (symmetric && prep$p_dyad > 0) {
		for (k in seq_len(prep$p_dyad)) for (t in seq_len(prep$Tt)) {
			prep$X[, , k, t] <- .ae_symmetrize(prep$X[, , k, t])
		}
	}

	# EB actor-effect prior (ame_als_eb.R) for binary, Poisson and normal fits; a normal
	# fit uses the Gaussian cell of ame_als_gauss.R
	use_eb <- identical(estimator, "eb")

	# warn on a disconnected observed-dyad graph, where each component has its own additive level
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

	obs_y <- prep$Yarr[is.finite(prep$Yarr)]
	# unit of the size below which a factor column carries no product (.ae_zero_columns): the sd of a normal
	# response, the unit of its product, as the variational stage measures it (.ae_mf_context); 1 where the link fixes the scale
	zero_unit <- if (identical(family, "normal")) max(stats::sd(obs_y), .Machine$double.eps) else 1
	# a binary network whose observed cells are all ties or all non-ties has no finite intercept, which
	# is unpenalized; any other separation is held finite by the coefficient and actor-effect priors
	if (use_eb && identical(family, "binary") && length(obs_y) && length(unique(obs_y > 0)) == 1L) {
		cli::cli_abort(
			c(
				"Binary ALS has no finite estimate: every observed cell is {if (obs_y[1L] > 0) 'a tie' else 'a non-tie'}.",
				"i" = "The intercept of such a network has no maximum (the likelihood rises as it runs to {if (obs_y[1L] > 0) 'plus' else 'minus'} infinity). Use {.fn ame} / {.fn lame} (MCMC), whose priors keep it finite."
			),
			class = "lame_als_separation"
		)
	}
	# an all-zero count network has no finite log-rate, since the intercept is unpenalized; any other
	# separation is held finite by the coefficient and actor-effect priors
	if (use_eb && identical(family, "poisson") && length(obs_y) && !any(obs_y > 0)) {
		cli::cli_abort(
			c(
				"Poisson ALS has no finite estimate: every observed count is zero.",
				"i" = "The log-rate of an all-zero network has no maximum (the likelihood rises as the intercept falls). Use {.fn ame} / {.fn lame} (MCMC), whose priors keep it finite."
			),
			class = "lame_als_separation"
		)
	}

	# a constant normal response has an unbounded noise-variance likelihood
	if (use_eb && identical(family, "normal") && length(obs_y) && !(diff(range(obs_y)) > 0)) {
		cli::cli_abort(
			c(
				"Normal ALS has no estimate: every observed response is {.val {obs_y[1L]}}.",
				"i" = "A constant response has no variation for the noise, the actor effects or the latent factors to explain. Check {.arg Y} (a constant network, or a slice of one)."
			),
			class = "lame_als_data"
		)
	}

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

	# warn on a binary period with a single observed value
	if (family == "binary") {
		for (t in seq_len(prep$Tt)) {
			yt <- prep$Yarr[, , t]
			if (length(unique(yt[is.finite(yt)])) == 1L) {
				cli::cli_warn(c(
					"Time slice {t} has a single distinct observed {family} value.",
					"i" = "A degenerate slice carries no within-slice rank information; its working-response scores are constant."
				))
			}
		}
	}

	db <- NULL

	Z <- .ae_working_response(prep$Yarr, family)
	if (symmetric) for (t in seq_len(prep$Tt)) {
		Z[, , t] <- .ae_symmetrize(Z[, , t])
	}

	p_total <- prep$p_dyad +
		(if (is.null(prep$W_row)) 0L else ncol(prep$W_row)) +
		(if (is.null(prep$W_col)) 0L else ncol(prep$W_col))
	if (verbose) {
		cli::cli_h3("AME exploration (iterative block coordinate descent)")
		cli::cli_text("Network: {prep$nr} x {prep$nc} {ifelse(prep$bip, 'bipartite', 'unipartite')}, {prep$Tt} time slice{?s}, R = {R}")
		cli::cli_text("Family: {.field {family}}{ifelse(symmetric, ' (symmetric)', '')} | Covariates: {p_total}")
	}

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
	# dyadic correlation of a directed binary probit fit: the variational stage
	# treats the two cells of a dyad as one observation (ame_als_pair.R)
	pair_cfg <- NULL
	if (isTRUE(dcor) && family == "binary" && !symmetric && identical(mode, "unipartite")) {
		if (identical(eff_link, "logit")) {
			if (dcor_given) {
				cli::cli_abort(c(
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
	# the fit object of the iteration `ir` at rank R
	build <- function(ir, fit, R) {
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
		out$link <- if (use_irls) eff_link else NULL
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
		out <- .ae_mark_not_estimated(out, db)
		out
	}
	# requested rank; unsupported columns may be retired (R/ame_als_retire.R)
	R_requested <- R
	retirement <- NULL
	if (use_irls) {
		# the EB prior keeps every actor, with finite effects for actors without ties
		ab_prior <- .ae_eb_prior(prep, symmetric, family, s20 = prior$s20)
		# count network: noise variance maximizes the Laplace marginal likelihood
		# (.ae_pln_ve_search), found by continuation
		pln_ve <- identical(family, "poisson")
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
				if (spectral) init <- .ae_spectral_start(mode0(), Rr, init)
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
				pre <- tryCatch(build(z, z$fit, .ae_fit_rank(z$fit)), error = function(e) NULL)
				put(kept)
				if (!is.null(pre)) sep <- .ae_separated_cells(pre, eff_link)
			}
			before <- notes()
			z <- .ae_mf_finish(z, separated = sep)
			after <- notes()
			out <- tryCatch(build(z, z$fit, .ae_fit_rank(z$fit)), error = function(e) NULL)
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
		# the best converged start at a materially different mode, when there is one (.ae_multistart_compare)
		alternative <- NULL
		if (multistart != "none" && R > 0) {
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
					tryCatch(.ae_notes_isolated(irls_once_from(starts[[j_alt]], modes[[j_alt]])), error = function(e) NULL)
				coef_alt <- if (!is.null(z_alt)) tryCatch(.ae_notes_isolated(suppressWarnings(assemble_start(z_alt)$coefficients)), error = function(e) NULL)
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
		} else {
			ir <- irls_finish(settle(irls_once(NULL)))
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
			cli::cli_alert_success("Converged in {n_it} iteration{?s} (objective = {round(fit$sse, 4)}).")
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
			cli::cli_abort(
				c(
					"The posterior mode did not reach its likelihood and variance convergence criteria within {.arg max_iter} = {max_iter} reweighting steps ({rank_note}).",
					"x" = "It stopped at {.val {if (is.null(stz$termination)) \"the iteration limit\" else stz$termination}} after {ir$irls_iters} steps; the Laplace marginal likelihood at the mode, which the rank evidence reads, is not defined.",
					"i" = "Increase {.arg max_iter}, fit a smaller rank, or use {.fn ame} / {.fn lame} (MCMC) at this rank."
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

	# a fit whose settled columns carry no product is assembled at the rank it was fitted at, and those
	# columns leave the report only (.ae_drop_empty_columns)
	empty <- if (!is.null(retirement)) retirement$empty_columns
	out <- build(ir, fit, if (length(empty)) .ae_fit_rank(fit) else R)
	if (length(empty)) out <- .ae_drop_empty_columns(out, empty)
	# requested rank, when fewer columns were supported
	if (!is.null(retirement)) out$R_requested <- R_requested
	if (!is.null(unsettled)) out <- .ae_mark_unsettled(out, unsettled, family)
	# an empirical-Bayes fit reports standard errors for every estimate, so a covariance that
	# cannot be formed, even on the equilibrated information, is an error
	if (use_eb && (is.null(out$eb$vcov) || !is.null(out$eb$vcov_singular))) {
		why <- .ae_default(out$eb$vcov_singular, .ae_default(out$eb$vcov_error, "the information matrix could not be inverted"))
		cli::cli_abort(
			c(
				"The Laplace covariance of this empirical-Bayes fit could not be formed, so it has no standard errors.",
				"x" = "{why}.",
				"i" = "A coefficient the data do not inform (a covariate constant over the observed cells, or collinear with the others) is the usual cause: drop it, or use {.fn ame} / {.fn lame} (MCMC)."
			),
			class = "lame_als_vcov"
		)
	}
	if (use_irls && !is.null(alternative)) out$multistart_alternative <- .ae_multistart_compare(out, alternative)
	.ae_inform_not_estimated(out$not_estimated)
	.ae_inform_retirement(out$eb$retirement, family)
	if (!is.null(unsettled)) {
		# a binary fit whose latent factors alone fit some observed cells with certainty is separated there
		if (identical(family, "binary")) {
			unsettled$separated <- .ae_separated_cells(out, eff_link)
			out$eb$unsettled <- unsettled
		}
		.ae_warn_unsettled(unsettled, !is.finite(out$eb$log_marginal))
	}
	out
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
#' Hoff & Minhas (the algorithm implemented in \code{sir::sir_alsfit()} and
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
#' the effects (an exactly rank-deficient design is refused with an error of class
#' \code{"lame_design_rank"} that names the aliased columns), and the rows of the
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
#' fit's too, except that a bipartite fit holds its receiver factor at unit scale,
#' the prior of its variational stage below, and updates only the sender scales
#' (with both scales free the product can move along \eqn{U c}, \eqn{V / c} at
#' almost no cost and the mode drifts). At every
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
#' receiver factor at unit scale and, for the sender columns, the scales of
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
#' the factors have the priors of the binary fit. The variance of the noise \eqn{v_e} is a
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
#' A network without a count above zero has no finite log rate and is refused (class
#' \code{"lame_als_separation"}). The coefficients carry the samplers' Zellner prior, as those of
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
#' dyad; \code{dcor = FALSE} leaves it out and keeps the post hoc moment estimate of the
#' correlation of the latent errors (\code{fit$rho_working} holds it in either case). Undirected
#' and bipartite networks have no pair of cells.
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
#' \eqn{\mathrm{round}(4 + 3 n / 100)}{round(4 + 3 n / 100)} (\eqn{n} the row actors), and the sampler's weight otherwise. The coefficients are flat, and the node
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
#' the whitened pairs. The value is \code{fit$rho} (\code{fit$VC["rho"]}), its posterior standard deviation and method are in
#' \code{fit$rho_estimation}, and the record of the pair model in \code{fit$eb$pair}. \code{dcor = FALSE} fits independent
#' cells and reports the correlation of the residuals of the pairs as before; undirected and bipartite networks have no
#' pairs.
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
#' standard error of a pooled figure is 0.007 and of a cell 0.015 to 0.020.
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
#' \code{dynamic_uv}) records the same statistic in \code{fit$eb$information} and withholds the product: \code{fit$U},
#' \code{fit$V}, \code{fit$UVPM} and the positions are \code{NA} and \code{fit$eb$product_withheld} records why, with the same
#' threshold for static factors and 1.3 per loading of a period for moving positions (the products of every period:
#' \code{fit$UVPM}, \code{fit$Omat}, \code{fit$Oarr} and the positions with their standard deviations); it has no rank
#' evidence, so its record has none.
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
#' without variation is refused with the remedy (class \code{"lame_als_data"}); one with a standard deviation outside 1e-6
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
#' most 8; while the chains of \code{\link{ame}}
#' or \code{\link{lame}} run, the share of a chain, at most 4), and
#' \code{options(lame.als_threads = k)} sets \code{k}; the estimates do not
#' depend on it. Threads and workers together stay within 2 while \code{R CMD check}
#' runs and within \code{OMP_THREAD_LIMIT} when that is a positive whole number. The starts of \code{multistart} and the replicates of a
#' bootstrap run on forked workers on Unix, at most one per start or replicate,
#' as many as the cores left free up to 8 (up to \code{k} with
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
#' the fit says so with a warning of class \code{"lame_als_retirement"} when it is made, and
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
#' response for a normal fit, whose product is in the units of the response) is not refitted: its estimates, standard
#' errors and variance components are those of the rank asked for, which carry the uncertainty of
#' a product at the scale of its prior, as a variance component estimated at zero does. Only the
#' report changes: the empty columns leave \code{fit$U}, \code{fit$V} and their standard errors
#' (with no column left, \code{fit$UVPM} too), \code{fit$R} counts the columns kept,
#' \code{fit$eb$retirement} records them with the reason \code{"no product"}, and the warning of
#' class \code{"lame_als_retirement"} says so. A column of a two-mode fit that carries no product
#' for 20 accepted variational iterations is held at zero with its scale fixed, so that its rank
#' settles.
#'
#' A fit that keeps fewer multiplicative dimensions than were requested (\code{fit$R} below
#' \code{fit$R_requested}) says so with a warning of class \code{"lame_als_retirement"}, which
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
#' non-tie) on a side keeps a finite, shrunken effect and stays in the fit, so
#' there is no \code{fit$not_estimated}. A fit with a latent product reports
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
#' Time-varying node covariates are summarised by their per-actor mean; if a
#' node covariate varies within actor over time the discarded within-actor
#' variation triggers a warning.
#'
#' \strong{Missing covariates.} As in \code{\link{ame}} and \code{\link{lame}},
#' a cell whose dyadic covariate, sender covariate or receiver covariate is
#' missing in its period is unobserved: it is set to \code{NA} in \code{Y}
#' before the fit, a message gives the number of cells, and the coefficients
#' are estimated from the complete cells. A missing value is not modelled as
#' 0, which biases the coefficient of a covariate that is not centred. A
#' missing value on the diagonal of a square unipartite covariate is not
#' counted, since the diagonal is unobserved anyway. In an undirected fit
#' (\code{symmetric = TRUE}) a dyad has one covariate value: a hole in one
#' triangle of a dyadic covariate is filled from the other triangle, and a
#' dyad missing in both is unobserved. The per-actor mean of a node covariate
#' runs over the periods in which it is observed. An actor missing a node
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
#' A binary network whose observed cells are all ties or all non-ties has no finite
#' intercept, which is unpenalized, and is refused (class \code{lame_als_separation}); use
#' \code{ame()} or \code{lame()} with proper priors for such data. Covariates that separate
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
#' @param Y a square (unipartite) or rectangular (bipartite) relational matrix.
#'   A cross-sectional \pkg{netify} object is also accepted and converted with
#'   \code{netify::to_lame()}; when \code{family} or \code{mode} is omitted,
#'   the value inferred by \pkg{netify} is used.
#'   An actor with no observed cell (unipartite: none as sender and
#'   none as receiver; bipartite: a row or a column with none), counting a cell
#'   left unobserved by a missing covariate as unobserved, is left out of the fit:
#'   a message names it and \code{fit$dropped_actors} lists it.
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
#'   \code{"poisson"}. The ordinal family is MCMC-only.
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
#'   \code{R = 0} or with \code{options(lame.eb_scale = "plugin")}), or, along a
#'   flat direction, moves them by less than \code{100 * tol} while raising the
#'   objective by under 1e-8 of its size; that stage uses at least \code{1e-8}.
#'   The sweeps inside a reweighting step stop on a relative change of the
#'   penalized residual sum of squares below \code{min(tol, 1e-8)}.
#' @param link link of a \code{binary} fit: \code{"probit"} (default; matches \code{\link{ame}}/\code{\link{lame}})
#'   or \code{"logit"}. \code{poisson} always uses the log link;
#'   ignored otherwise.
#' @param linear_solver solver for the regression block: \code{"eigen"}
#'   (default) eigendecomposes the normal equations; \code{"qr"} uses a QR
#'   factorisation of the observed design, which is more stable for
#'   ill-conditioned covariates; \code{"auto"} picks \code{"qr"} when the design
#'   is ill-conditioned but full rank. All give the same answer for
#'   well-conditioned designs.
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
#' @param seed random seed (default \code{6886}) for the random starts of
#'   \code{multistart = "cheap"} / \code{"full"}; the caller's random number
#'   state is restored afterwards. The fit itself is
#'   deterministic, so with \code{multistart = "none"} the point estimate does
#'   not depend on it.
#' @param dcor logical; whether a directed binary probit, Poisson or normal fit models the
#'   dyadic correlation of the latent errors of the two cells of a dyad, as
#'   \code{\link{ame}} and \code{\link{lame}} do with their \code{dcor = TRUE}.
#'   The default is \code{!symmetric}, the default of the samplers. For a binary
#'   fit the correlation is
#'   part of the model that is fitted: the two cells of a dyad are one bivariate
#'   probit observation, \code{fit$VC["rho"]} is the correlation of that model, and the
#'   factors, the standard errors and the predictions are those of the model
#'   (see \strong{Dyadic correlation} in Details). \code{dcor = FALSE} fits
#'   independent cells and reports the correlation of the pairs of cells at the
#'   fitted predictor. A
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
#'   exposed as \code{UVPM} (\code{U L U'} for symmetric fits, which also
#'   carry it as \code{ULUPM}; \code{U V'} otherwise), matching the slot
#'   names on MCMC fits. \code{fit$YPM} and \code{fit$fitted} hold the plug-in
#'   fitted values, the response mean at the fitted predictor (for a binary fit
#'   the plug-in probability), as a list with one matrix per period (a list of
#'   one matrix for \code{ame_als()}); \code{fitted()} and \code{predict()}
#'   return by default the predictive probability of a binary fit (the
#'   expectation over the posterior of the predictor), as a single matrix for
#'   \code{ame_als()}, as \code{\link{fitted.ame_als}} describes.
#'   estimates \code{mu}, \code{beta}, \code{a}, \code{b}, \code{U}, \code{V}
#'   (\code{L} for symmetric models), the linear predictor \code{EZ},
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
#'   likelihood of rho; intervals on the log scale for variances (centred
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
#'   with the \code{requested_rank}, the \code{effective_rank} (the columns reported), the
#'   \code{fitted_rank} and its \code{empty_columns} (columns without product dropped from the report,
#'   whose fitted state is kept in \code{dropped}), whether the fit
#'   of the effective rank \code{settled}, and \code{steps}, one record per
#'   retired column (the \code{rank} it was retired at, its \code{column},
#'   its \code{strength} and \code{share} of the strongest column, and the
#'   \code{stage}, \code{termination} and \code{iterations} of the iteration that did not settle, and
#'   the \code{reason}: \code{"lower bound"}, the next rank down scored at least as high, or
#'   \code{"not formed"}, the rank scored higher but its estimates could not be formed, or
#'   \code{"bootstrap"}, the rank scored higher but the call asks for a bootstrap, which needs a settled fit,
#'   or \code{"no product"}, the columns of a settled rank carry no product and are dropped from the report
#'   with no refit, \code{refit = FALSE});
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
#'       fit with \code{dcor = FALSE}, this is
#'       the Gaussian copula correlation estimated from the paired binary
#'       likelihood at the reported marginal probabilities. With a probit
#'       link it is the latent error correlation. The working-residual
#'       correlation is retained as \code{rho_working}; \code{rho_estimation}
#'       records the number of reciprocal pairs, likelihood, and boundary or
#'       unidentified state. Without informative reciprocal pairs \code{rho}
#'       is \code{NA} and conditional network simulation is refused. A directed
#'       count fit with \code{dcor = FALSE} estimates the latent correlation from the weighted count covariance
#'       identity \eqn{\mathrm{cov}(Y_{ij}/\mu_{ij}-1,Y_{ji}/\mu_{ji}-1) = e^{\rho v_e}-1}
#'       (independent Poisson noise contributes to the marginal variances but
#'       not this covariance); with \code{dcor = TRUE} it estimates the
#'       correlation from the pairs, see \strong{Dyadic correlation of counts}.
#'       With zero latent variance, correlation is
#'       unidentified and independent count simulation remains valid. A normal
#'       fit with \code{dcor = FALSE} uses the reciprocal residual correlation.}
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
#' Y <- matrix(rnorm(400), 20, 20); diag(Y) <- NA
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
#'   \code{fit$bootstrap$se_source} names it with the reason. At least 30
#'   replicates are needed: a smaller positive number is an error of class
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
#'   analytic errors; on a panel too short for ten blocks it runs the parametric
#'   scheme, with a message. See \code{\link{ame_als_bootstrap}}.
#' @param bootstrap_block_length integer: block length for the block
#'   bootstrap; only used when \code{bootstrap_type = "block"}.
#' @param bootstrap_seed optional integer seed for the bootstrap (the point
#'   fit uses \code{seed}).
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
#'     data do not determine withholds it (\code{fit$eb$product_withheld}; see \strong{Choosing the rank of a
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
#'     \code{prior} on; \code{g = ...} is MCMC-only, and that dispatcher warns
#'     that it ignores it. The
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
#' \code{\link{gof_plot.ame_als}}, \code{\link{ab_plot.ame_als}},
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
	prior = NULL
) {
	family_missing <- missing(family)
	mode_missing <- missing(mode)
	symmetric_missing <- missing(symmetric)
	dcor_given <- !missing(dcor)
	xdyad_name <- .ae_dyad_expr_name(substitute(Xdyad))
	netify_input <- .lame_prepare_netify_input(
		Y = Y,
		Xdyad = Xdyad,
		Xrow = Xrow,
		Xcol = Xcol,
		mode = mode,
		family = family,
		mode_missing = mode_missing,
		family_missing = family_missing,
		symmetric = symmetric,
		symmetric_missing = symmetric_missing,
		longitudinal = FALSE,
		caller = "ame_als",
		fit_method = "als"
	)
	if (isTRUE(netify_input$converted)) {
		Y <- netify_input$Y
		Xdyad <- netify_input$Xdyad
		Xrow <- netify_input$Xrow
		Xcol <- netify_input$Xcol
		mode <- netify_input$mode
		family <- netify_input$family
		symmetric <- netify_input$symmetric
	}

	mode <- match.arg(mode)
	# an actor with no observed cell, once covariate missingness is carried into Y, leaves the fit
	dropped <- .lame_fast_drop(Y, Xdyad, Xrow, Xcol, mode, symmetric, longitudinal = FALSE, R)
	Y <- dropped$Y
	Xdyad <- dropped$Xdyad
	Xrow <- dropped$Xrow
	Xcol <- dropped$Xcol
	dropped_actors <- dropped$dropped
	rm(dropped)
	# a sparse or dense binary network warns (.lame_fast_binary_warn); a separated coefficient as the fit returns
	.lame_fast_binary_warn(Y, family, mode, "ame")
	on.exit(.ae_coef_separation_warn(returnValue()), add = TRUE)
	link <- match.arg(link)
	linear_solver <- match.arg(linear_solver)
	multistart <- match.arg(multistart)
	bootstrap_type <- match.arg(bootstrap_type)
	if (!is.numeric(bootstrap) || length(bootstrap) != 1L || bootstrap < 0L ||
			!isTRUE(all.equal(bootstrap, round(bootstrap)))) {
		cli::cli_abort("{.arg bootstrap} must be a non-negative integer (0 = no bootstrap).")
	}
	bootstrap <- as.integer(bootstrap)
	.ae_check_bootstrap_n(bootstrap)
	# name a single 2-d dyadic covariate after the argument, as ame() does
	if (!is.null(Xdyad) && is.matrix(Xdyad) && !is.null(xdyad_name) &&
			!isTRUE(netify_input$converted)) {
		Xdyad <- .ae_name_dyad_slice(Xdyad, xdyad_name)
		if (verbose) {
			cli::cli_inform(c(
				"i" = "{.arg Xdyad} was a 2-D matrix; wrapping as {.code array(., dim = c(n, n, 1))} with slice name {.val {xdyad_name}}."
			))
		}
	}
	dcor <- .ae_check_dcor(dcor)
	prior <- .ae_check_prior(prior, family)
	notes_top <- .ae_notes_open()
	if (notes_top) on.exit(.ae_notes_close(), add = TRUE)
	fit <- .ae_run(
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
		longitudinal = FALSE,
		call = match.call(),
		link = link,
		linear_solver = linear_solver,
		multistart = multistart,
		dcor = dcor,
		dcor_given = dcor_given,
		prior = prior,
		bootstrap = bootstrap > 0L
	)
	if (bootstrap > 0L) {
		fit <- .ae_attach_bootstrap(
			fit,
			bootstrap,
			bootstrap_type,
			bootstrap_block_length,
			bootstrap_seed,
			verbose
		)
	}
	.lame_with_dropped(.ae_notes_attach(fit, notes_top), dropped_actors)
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
#' estimator of the Social Influence Regression model of Hoff & Minhas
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
#' \code{fit$R_requested}) says so with a warning of class \code{"lame_als_retirement"}, which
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
#'   \code{multistart} records. Named actors are returned sorted by name, as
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
#'   \code{\link{lame}} for the full MCMC estimator,
#'   \code{\link{als_dynamic_beta}} for a regression-only smoother
#'   that estimates \emph{only} a time-varying \eqn{\beta_t} (no
#'   \eqn{a, b, U, V}; not a special case of this function).
#'
#' @examples
#' Y <- replicate(4, { m <- matrix(rnorm(400), 20, 20); diag(m) <- NA; m },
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
	prior = NULL
) {
	family_missing <- missing(family)
	mode_missing <- missing(mode)
	symmetric_missing <- missing(symmetric)
	dcor_given <- !missing(dcor)
	netify_input <- .lame_prepare_netify_input(
		Y = Y,
		Xdyad = Xdyad,
		Xrow = Xrow,
		Xcol = Xcol,
		mode = mode,
		family = family,
		mode_missing = mode_missing,
		family_missing = family_missing,
		symmetric = symmetric,
		symmetric_missing = symmetric_missing,
		longitudinal = TRUE,
		caller = "lame_als",
		fit_method = "als"
	)
	if (isTRUE(netify_input$converted)) {
		Y <- netify_input$Y
		Xdyad <- netify_input$Xdyad
		Xrow <- netify_input$Xrow
		Xcol <- netify_input$Xcol
		mode <- netify_input$mode
		family <- netify_input$family
		symmetric <- netify_input$symmetric
	}

	mode <- match.arg(mode)
	# an actor with no observed cell in any period, once covariate missingness is carried into Y,
	# leaves the fit
	dropped <- .lame_fast_drop(Y, Xdyad, Xrow, Xcol, mode, symmetric, longitudinal = TRUE, R)
	Y <- dropped$Y
	Xdyad <- dropped$Xdyad
	Xrow <- dropped$Xrow
	Xcol <- dropped$Xcol
	dropped_actors <- dropped$dropped
	rm(dropped)
	# a sparse or dense binary network warns (.lame_fast_binary_warn); a separated coefficient as the fit returns
	.lame_fast_binary_warn(Y, family, mode, "lame")
	on.exit(.ae_coef_separation_warn(returnValue()), add = TRUE)
	sorted <- .ae_sort_panel_actors(Y, Xdyad, Xrow, Xcol, identical(mode, "bipartite"))
	Y <- sorted$Y
	Xdyad <- sorted$Xdyad
	Xrow <- sorted$Xrow
	Xcol <- sorted$Xcol
	link <- match.arg(link)
	linear_solver <- match.arg(linear_solver)
	multistart <- match.arg(multistart)
	bootstrap_type <- match.arg(bootstrap_type)
	if (!is.numeric(bootstrap) || length(bootstrap) != 1L || bootstrap < 0L ||
			!isTRUE(all.equal(bootstrap, round(bootstrap)))) {
		cli::cli_abort("{.arg bootstrap} must be a non-negative integer (0 = no bootstrap).")
	}
	bootstrap <- as.integer(bootstrap)
	.ae_check_bootstrap_n(bootstrap)
	dcor <- .ae_check_dcor(dcor)
	prior <- .ae_check_prior(prior, family)
	notes_top <- .ae_notes_open()
	if (notes_top) on.exit(.ae_notes_close(), add = TRUE)
	fit <- .ae_run(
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
		longitudinal = TRUE,
		call = match.call(),
		link = link,
		linear_solver = linear_solver,
		multistart = multistart,
		dcor = dcor,
		dcor_given = dcor_given,
		prior = prior,
		bootstrap = bootstrap > 0L
	)
	if (bootstrap > 0L) {
		fit <- .ae_attach_bootstrap(
			fit,
			bootstrap,
			bootstrap_type,
			bootstrap_block_length,
			bootstrap_seed,
			verbose
		)
	}
	.lame_with_dropped(.ae_notes_attach(fit, notes_top), dropped_actors)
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
#' @param ... ignored.
#' @return A named numeric vector of coefficients.
#' @method coef ame_als
#' @export
coef.ame_als <- function(object, ...) {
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
#' \code{"lame_predictive_missing"}. The empirical-Bayes count fit returns the
#' plug-in mean \eqn{e^{\eta + v_e / 2}}{exp(eta + ve / 2)} and the normal fit the
#' predictor. The dynamic route
#' has no exposure and no forecasts (\code{predict(h > 0)} is an error).
#'
#' @param object an \code{ame_als} object.
#' @param plug_in logical; for an empirical-Bayes binary or count fit, return the plug-in
#'   fitted values (\code{TRUE}) or the predictive means that integrate the link
#'   over the uncertainty of the predictor (\code{FALSE}). The default is
#'   \code{TRUE} for a Poisson fit and \code{FALSE} for a binary fit.
#' @param ... ignored.
#' @return A matrix or list of matrices of fitted values.
#' @method fitted ame_als
#' @export
fitted.ame_als <- function(object, plug_in = NULL, ...) {
	plug_in <- .ae_resolve_plug_in(object, plug_in)
	if (!isTRUE(plug_in) && .ae_is_eb_fit(object)) {
		pr <- .ae_eb_predict_response(object, X = NULL, type = "response")
		if (!is.null(pr)) return(pr)
	}
	if (isTRUE(object$longitudinal)) object$fitted else object$fitted[[1]]
}

# default plug_in for fitted(), residuals() and predict(): the plug-in mean for
# Poisson (its predictive mean is not finite), the predictive probability for binary
.ae_resolve_plug_in <- function(object, plug_in = NULL) {
	if (is.null(plug_in)) return(identical(object$family, "poisson"))
	if (!is.logical(plug_in) || length(plug_in) != 1L || is.na(plug_in)) {
		cli::cli_abort("{.arg plug_in} must be {.val TRUE}, {.val FALSE} or {.val NULL} (the default of the family).")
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
	pr <- tryCatch(.ae_eb_predictive(object, X), error = function(e) e)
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
#' \code{type = "working"} returns the Gaussian working-scale
#' residuals the estimator actually minimised (identical to \code{"response"}
#' for the \code{normal} family).
#'
#' @param object an \code{ame_als} object.
#' @param type \code{"response"} (default) or \code{"working"}.
#' @param plug_in logical; for an empirical-Bayes fit, take the response
#'   residuals from the plug-in fitted values (\code{TRUE}) or from the
#'   predictive means (\code{FALSE}); the default is the one of
#'   \code{\link{fitted.ame_als}}: \code{TRUE} for a Poisson fit, \code{FALSE}
#'   for a binary fit.
#' @param ... ignored.
#' @return A matrix (cross-sectional) or list of matrices (longitudinal).
#' @method residuals ame_als
#' @export
residuals.ame_als <- function(
	object,
	type = c("response", "working"),
	plug_in = NULL,
	...
) {
	type <- match.arg(type)
	res <- if (type == "working") {
		object$residuals
	} else {
		fv <- fitted.ame_als(object, plug_in = plug_in)
		if (!isTRUE(object$longitudinal)) fv <- list(fv)
		lapply(seq_len(object$n_time), function(t) {
			r <- object$Y[, , t] - fv[[t]]
			dimnames(r) <- dimnames(fv[[t]])
			r
		})
	}
	if (isTRUE(object$longitudinal)) res else res[[1]]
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
#' the same network, not out-of-sample actors.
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
#'   (\code{[n_row, n_col, p, T]}); a matrix or 3D array is coerced.
#' @param type \code{"response"} (default) or \code{"link"}.
#' @param plug_in logical; for an empirical-Bayes fit, return the plug-in
#'   values (\code{TRUE}: the link at the fitted predictor, the posterior mean)
#'   or the predictive ones that integrate the link over the uncertainty of the
#'   predictor (\code{FALSE}). The default is \code{TRUE} for a Poisson fit and
#'   \code{FALSE} for a binary fit.
#' @param ... ignored.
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
	type <- match.arg(type)
	plug_in <- .ae_resolve_plug_in(object, plug_in)
	newdata <- .lame_newdata_kept(newdata, object$dropped_actors)
	# refuse MCMC-only predict arguments such as `h`, which an ALS fit cannot use
	dots <- list(...)
	dot_names <- names(dots)
	if ("h" %in% dot_names && isTRUE(any(unlist(dots[dot_names == "h"]) > 0))) {
		cli::cli_abort(c(
			"{.fn predict.ame_als} does not support h-step forecasting.",
			"i" = "A static ALS fit has no dynamic state to propagate.",
			"i" = "Refit with {.code method = \"mcmc\", dynamic_beta = TRUE} (cross-sectional) or {.fn lame} (longitudinal) for forecasts."
		))
	}
	if (any(c("interval", "by_draw", "newexposure") %in% dot_names)) {
		cli::cli_warn(c(
			"Argument{?s} {.arg {intersect(c('interval','by_draw','newexposure'), dot_names)}} only apply to MCMC fits and are ignored here.",
			"i" = "The standard errors of an ALS fit are in {.fn vcov}, {.fn confint} and {.fn summary}; {.fn ame_als_bootstrap} or the {.arg bootstrap} argument of {.fn ame_als} gives bootstrap ones."
		))
	}
	EZ <- object$EZ
	if (!is.null(newdata)) {
		X_old <- object[["X"]]
		p_dyad <- dim(X_old)[3]
		if (p_dyad == 0L) {
			cli::cli_abort("This fit has no dyadic covariates; {.arg newdata} cannot be applied.")
		}
		Xn <- newdata
		row_target <- dimnames(X_old)[[1L]]
		col_target <- dimnames(X_old)[[2L]]
		cov_target <- dimnames(X_old)[[3L]]
		align_covariate_names <- function(xt, got, t) {
			if (is.null(got) || is.null(cov_target)) return(xt)
			if (setequal(got, cov_target)) {
				return(xt[, , cov_target, drop = FALSE])
			}
			got_suffixed <- .lame_apply_suffix(got, "dyad")
			if (setequal(got_suffixed, cov_target)) {
				xt <- xt[, , match(cov_target, got_suffixed), drop = FALSE]
				dimnames(xt)[[3L]] <- cov_target
				return(xt)
			}
			cli::cli_abort(c(
				"{.arg newdata} slice {t} has dyadic-covariate names that do not match the fit.",
				"i" = "Use the same covariate names as the fitted {.arg Xdyad}."
			))
		}
		align_newdata_slice <- function(xt, t) {
			xt <- .ae_dyad_to_3d(xt)
			dd <- dim(xt)
			if (dd[1L] != dim(X_old)[1L] || dd[2L] != dim(X_old)[2L] ||
					dd[3L] != p_dyad) {
				cli::cli_abort(c(
					"{.arg newdata} slice {t} must match the fitted dyadic design.",
					"i" = "Expected [{paste(dim(X_old)[1:3], collapse = ', ')}], got [{paste(dd, collapse = ', ')}]."
				))
			}
			dn <- dimnames(xt)
			xr <- if (length(dn) >= 1L) dn[[1L]] else NULL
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
				cli::cli_abort("{.arg newdata} must have one dyadic covariate entry per time slice ({object$n_time}).")
			}
			Xlist <- lapply(seq_len(object$n_time), function(t) align_newdata_slice(Xn[[t]], t))
			Xarr <- array(NA_real_, dim = dim(X_old), dimnames = dimnames(X_old))
			for (t in seq_len(object$n_time)) Xarr[, , , t] <- Xlist[[t]]
			Xn <- Xarr
		} else {
			if (is.matrix(Xn)) Xn <- array(Xn, c(dim(Xn), 1L, 1L))
			if (length(dim(Xn)) == 3L) Xn <- array(Xn, c(dim(Xn), 1L))
		}
		if (!identical(dim(Xn), dim(X_old))) {
			cli::cli_abort(c(
				"{.arg newdata} must match the fitted dyadic design dimensions.",
				"i" = "Expected [{paste(dim(X_old), collapse = ', ')}], got [{paste(dim(Xn), collapse = ', ')}]."
			))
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
			got <- dn[[3L]]
			if (setequal(got, cov_target)) {
				Xn <- Xn[, , cov_target, , drop = FALSE]
			} else {
				got_suffixed <- .lame_apply_suffix(got, "dyad")
				if (!setequal(got_suffixed, cov_target)) {
					cli::cli_abort(c(
						"{.arg newdata} dyadic-covariate names do not match the fit.",
						"i" = "Use the same covariate names as the fitted {.arg Xdyad}."
					))
				}
				Xn <- Xn[, , match(cov_target, got_suffixed), , drop = FALSE]
				dimnames(Xn)[[3L]] <- cov_target
			}
		}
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
	pred <- if (type == "link") EZ else {
		lat <- .ae_default(object$pois_latent_var, 0)
		lapply(
			EZ,
			function(ez) .ae_link_inverse(
				ez,
				object$family,
				object$link,
				latent_var = lat
			)
		)
	}
	if (!isTRUE(plug_in) && .ae_is_eb_fit(object)) {
		eb_pred <- .ae_eb_predict_response(object, X = if (!is.null(newdata)) Xn, type = type)
		if (!is.null(eb_pred)) return(eb_pred)
	}
	if (isTRUE(object$longitudinal)) pred else pred[[1]]
}

#' Plot the convergence of a fast AME fit
#'
#' @description
#' Plots the convergence history a fast fit stores -- for a fit of
#' \code{\link{ame_als}} or \code{\link{lame_als}}, the penalized working
#' residual sum of squares over the sweeps of the last reweighting step of its
#' posterior mode. A fit that stores fewer than two values, such as a refit,
#' stops with an error that names the substantive plots. For substantive plots see \code{\link{uv_plot}}, \code{\link{ab_plot}}
#' and \code{\link{gof_plot}}.
#'
#' @param x an \code{ame_als} object.
#' @param ... further arguments passed to the underlying plot.
#' @return \code{x}, invisibly.
#' @method plot ame_als
#' @export
plot.ame_als <- function(x, ...) {
	dh <- x$dev_history
	if (is.null(dh) || length(dh) < 2L) {
		cli::cli_abort(c(
			"No convergence history is stored for this fit.",
			"i" = "Use {.fn uv_plot}, {.fn ab_plot} or {.fn gof_plot} to visualise the fit."
		))
	}
	graphics::plot.default(
		seq_along(dh),
		dh,
		type = "b",
		pch = 19,
		xlab = "Iteration",
		ylab = "Deviance or residual sum of squares",
		main = "Convergence of the fast estimator",
		...
	)
	invisible(x)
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
#' @param ... ignored.
#' @return Never returns; raises an error.
#' @method logLik ame_als
#' @export
logLik.ame_als <- function(object, ...) {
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
	cli::cli_abort(c(
		bullets,
		"i" = "For likelihood-based model comparison use the MCMC estimator {.fn ame} / {.fn lame}."
	))
}

#' Print an ame_als object
#'
#' @param x an \code{ame_als} object.
#' @param digits number of digits to display.
#' @param ... ignored.
#' @return \code{x}, invisibly.
#' @method print ame_als
#' @export
print.ame_als <- function(x, digits = 4, ...) {
	.lame_cli_stdout({
		cli::cli_text("{.strong AME fit via iterative block coordinate descent} (fast, MCMC-free)")
		cli::cli_text("Family: {.field {x$family}} | Mode: {.field {x$mode}}{ifelse(x$symmetric, ' (symmetric)', '')} | R = {x$R}")
		cli::cli_text("Network: {x$dims$n_row} x {x$dims$n_col}, {x$n_time} time slice{?s}")
		cli::cli_text("Converged: {.val {x$converged}} in {x$iterations} iteration{?s}")
		.ae_print_retirement(x$eb$retirement, x$family)
		.ae_print_unsettled(x$eb$unsettled)
		.ae_print_estimator(x, x$family, x$eb$estimator)
		# a fit reporting no factor column (every column without product) has no product to describe
		.ae_print_information(if (!identical(x$R, 0L)) x$eb$variational$information, x$eb$product_withheld)
		if (!is.null(drop_line <- .lame_dropped_line(x$dropped_actors))) cli::cli_alert_info("{drop_line}")
		# note that lame_als() is static even on a panel
		if (!is.null(x$n_time) && x$n_time > 1L) {
			cli::cli_alert_info(c(
				"Static fit: {.code U}, {.code V}, {.code a} and {.code b} are shared across the {x$n_time} periods. ",
				"{.fn lame} with {.code method = \"als\"} and {.code dynamic_uv = TRUE}, ",
				"{.code dynamic_ab = TRUE} or {.code dynamic_beta = ...} lets them vary over time."
			))
		}
		cli::cli_text("")
		cli::cli_text("{.strong Coefficients:}")
		cli::cli_verbatim(utils::capture.output(print(round(x$coefficients, digits))))
		cli::cli_text("")
		cli::cli_text("{.strong Variance components:}")
		vc_tab <- .ae_vc_table(x)
		vc_print <- .ae_vc_print(x, if (is.null(vc_tab)) x$VC else vc_tab, .ae_rho_not_estimated_text(x))
		cli::cli_verbatim(utils::capture.output(print(round(vc_print$table, digits))))
		for (note in vc_print$notes) cli::cli_text("{note}")
		cli::cli_text("")
		cli::cli_text(cli::col_grey(vc_print$legend))
		if (.ae_fit_eb(x)) {
			cli::cli_text(
				cli::col_grey(paste(vc_print$eb_line, if (inherits(x, "lame_als")) "The effects a and b have mean zero over the observed actors, and the intercept is their level, as in lame()." else if (!is.null(x$eb$report_fold)) "The intercept, a and b carry the grand, row and column means of the latent product, as ame() reports them; fit$eb$population keeps the population intercept." else "The effects a and b are not re-centred; the intercept is the population intercept, as in ame()."))
			)
		}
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

# print note on a withheld or weakly determined product
.ae_print_information <- function(info, withheld = NULL) {
	# a product the data do not determine is withheld (.ae_withhold_product)
	if (!is.null(withheld)) {
		cli::cli_text(.ae_product_withheld_text(withheld))
		return(invisible(NULL))
	}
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
	tab
}

# rows of the variance table that a fast fit prints, with the legend of those rows and a note for
# each component left out that the fit still reports: a bipartite model has no cab or rho, a symmetric
# one only va and ve, the probit scale fixes ve at 1, and a quantity without an estimate or without a
# standard error has no row (`x` the fit or its vc_fixed record, `rho_note` the reason rho is not
# reported)
.ae_vc_print <- function(x, tab, rho_note = NULL) {
	vec <- is.null(dim(tab))
	rn <- if (vec) names(tab) else rownames(tab)
	bip <- identical(x$mode, "bipartite")
	sym <- isTRUE(x$symmetric)
	drop <- c(if (bip) c("cab", "rho"), if (sym) c("cab", "vb", "rho"), if (identical(x$family, "binary")) "ve")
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
#' @param ... ignored.
#' @return A list of class \code{"summary.ame_als"}, printed as a table.
#' @method summary ame_als
#' @export
summary.ame_als <- function(object, ...) {
	# coefficient table, with bootstrap se and interval columns when attached
	bs <- object$bootstrap
	have_bs <- isTRUE(object$meta$uncertainty_available) &&
		!is.null(bs) && !is.null(bs$param_names) &&
		!is.null(bs$point_est)
	if (!have_bs && !is.null(object$eb$se)) {
		se <- object$eb$se[names(object$coefficients)]
		tab <- cbind(
			Estimate = object$coefficients,
			Std.Error = se,
			`CI 2.5%` = object$coefficients - 1.96 * se,
			`CI 97.5%` = object$coefficients + 1.96 * se
		)
		rownames(tab) <- names(object$coefficients)
	} else if (have_bs) {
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
			tab[miss, "CI 2.5%"] <- object$coefficients[miss] - 1.96 * se_an[miss]
			tab[miss, "CI 97.5%"] <- object$coefficients[miss] + 1.96 * se_an[miss]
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
		vc_fixed = object[c("family", "symmetric", "mode", "VC", "VC_se", "rho_estimation")],
		effect_sd = object[c("a_sd", "U_sd", "UVPM_sd")],
		rho_note = .ae_rho_not_estimated_text(object),
		converged = object$converged,
		iterations = object$iterations,
		deviance = object$deviance,
		objective = object$objective,
		bias_correct = object$bias_correct,
		estimator = object$eb$estimator,
		information = if (!identical(object$R, 0L)) object$eb$variational$information,
		product_withheld = object$eb$product_withheld,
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
		bootstrap_se_source = if (have_bs) bs$se_source,
		dropped_line = .lame_dropped_line(object$dropped_actors)
	)
	class(out) <- "summary.ame_als"
	out
}

#' Print a fast AME summary
#'
#' @param x a \code{summary.ame_als} object.
#' @param digits number of digits to display.
#' @param ... ignored.
#' @return \code{x}, invisibly.
#' @method print summary.ame_als
#' @export
print.summary.ame_als <- function(x, digits = 4, ...) {
	.lame_cli_stdout({
		cli::cli_h2("AME exploration summary")
		cli::cli_text("Algorithm: iterative block coordinate descent (Hoff & Minhas SIR estimator)")
		cli::cli_text("Family: {.field {x$family}} | Mode: {.field {x$mode}}{ifelse(x$symmetric, ' (symmetric)', '')} | R = {x$R}")
		cli::cli_text("Network: {x$dims$n_row} x {x$dims$n_col}, {x$n_time} time slice{?s}, {x$dims$p} covariate{?s}")
		cli::cli_text("Converged: {.val {x$converged}} ({x$iterations} iteration{?s}); deviance = {round(x$deviance, digits)}{if (!is.null(x$objective) && is.finite(x$objective) && abs(x$objective - x$deviance) > 1e-8 * max(1, abs(x$deviance))) paste0(' (optimiser objective ', round(x$objective, digits), ')') else ''}")
		.lame_print_latent_lines(x)
		.ae_print_retirement(x$retirement, x$family)
		.ae_print_unsettled(x$unsettled)
		.ae_print_estimator(x, x$family, x$estimator)
		.ae_print_information(x$information, x$product_withheld)
		if (!is.null(x$dropped_line)) cli::cli_alert_info("{x$dropped_line}", wrap = TRUE)
		if (!is.null(x$n_time) && x$n_time > 1L) {
			cli::cli_alert_info(c(
				"Static fit: {.code U}, {.code V}, {.code a} and {.code b} are shared across the {x$n_time} periods. ",
				"{.fn lame} with {.code method = \"als\"} and {.code dynamic_uv = TRUE}, ",
				"{.code dynamic_ab = TRUE} or {.code dynamic_beta = ...} lets them vary over time."
			))
		}
		cli::cli_rule()
		cli::cli_text("{.strong Regression coefficients}")
		cli::cli_verbatim(utils::capture.output(print(round(x$coefficients, digits))))
		cli::cli_text("")
		cli::cli_text("{.strong Variance components}")
		vc_print <- .ae_vc_print(x$vc_fixed, if (is.null(x$VC_table)) x$VC else x$VC_table, x$rho_note)
		cli::cli_verbatim(utils::capture.output(print(round(vc_print$table, digits))))
		for (note in vc_print$notes) cli::cli_text("{note}")
		cli::cli_text(cli::col_grey(vc_print$legend))
		if (.ae_fit_eb(x)) {
			cli::cli_text(
				cli::col_grey(paste(vc_print$eb_line, if (inherits(x, "lame_als")) "The effects a and b have mean zero over the observed actors, and the intercept is their level, as in lame()." else if (!is.null(x$report_fold)) "The intercept, a and b carry the grand, row and column means of the latent product, as ame() reports them; fit$eb$population keeps the population intercept." else "The effects a and b are not re-centred; the intercept is the population intercept, as in ame()."))
			)
		}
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
		if (!is.null(x$VC_table)) {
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
