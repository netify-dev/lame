# dynamic fast route for longitudinal AME models: the dispatcher to the
# empirical-Bayes fits and the penalised fit of the sampler's warm start
#
# covers normal, binary and Poisson panels with optional changing composition,
# dynamic additive effects, selected dynamic regression coefficients, static
# low-rank UV when R > 0, smooth dynamic UV, a bipartite G, and
# node-covariate coefficients identified by the ALS orthogonality
# decomposition. dynamic node coefficients use period-specific node values;
# static ones use the actor-level summaries of static ALS. snap-shift UV has no
# ALS route (see .lame_snap_als_refuse in lame_snap_als.R).

.lda_max_abs <- function(x) {
	if (is.null(x) || length(x) == 0L) return(0)
	out <- max(abs(x), na.rm = TRUE)
	if (is.finite(out)) out else 0
}

.lda_presence_row_means <- function(mat, presence = NULL) {
	if (is.null(presence) || !all(dim(presence) == dim(mat))) {
		return(rowMeans(mat))
	}
	out <- numeric(nrow(mat))
	for (i in seq_len(nrow(mat))) {
		ok <- presence[i, ] & is.finite(mat[i, ])
		out[i] <- if (any(ok)) mean(mat[i, ok]) else 0
	}
	out
}

.lda_presence_col_vars <- function(mat, presence = NULL) {
	if (is.null(presence) || !all(dim(presence) == dim(mat))) {
		return(apply(mat, 2, stats::var))
	}
	vapply(seq_len(ncol(mat)), function(t) {
		ok <- presence[, t] & is.finite(mat[, t])
		if (sum(ok) > 1L) stats::var(mat[ok, t]) else NA_real_
	}, numeric(1))
}

.lda_transition_from_presence <- function(presence) {
	if (is.null(presence) || ncol(presence) < 2L) return(NULL)
	out <- matrix(
		1,
		nrow(presence),
		ncol(presence),
		dimnames = dimnames(presence)
	)
	p <- presence
	p[is.na(p)] <- FALSE
	out[, -1L] <- as.numeric(
		p[, -1L, drop = FALSE] &
			p[, -ncol(p), drop = FALSE]
	)
	out
}

.lda_combine_transition_weights <- function(weights, presence_weights) {
	if (is.null(presence_weights)) return(weights)
	if (is.null(weights)) return(presence_weights)
	if (!all(dim(weights) == dim(presence_weights))) return(weights)
	weights * presence_weights
}

.lda_clip_rho <- function(x, default = 0.95) {
	if (is.null(x) || length(x) == 0L || !is.finite(x[1L])) return(default)
	pmin(pmax(as.numeric(x[1L]), 0), 0.999)
}

.lda_path_penalty <- function(Tt, lambda, kind = "rw1", rho = 1) {
	K <- matrix(0, Tt, Tt)
	if (lambda <= 0 || Tt < 2L) return(K)
	if (identical(kind, "rw2")) {
		if (Tt < 3L) {
			.lame_abort("{.arg dynamic_beta_kind = \"rw2\"} requires at least 3 time periods.")
		}
		D <- matrix(0, Tt - 2L, Tt)
		for (t in seq_len(Tt - 2L)) {
			D[t, t] <- 1
			D[t, t + 1L] <- -2
			D[t, t + 2L] <- 1
		}
		return(lambda * crossprod(D))
	}
	D <- matrix(0, Tt - 1L, Tt)
	for (t in seq_len(Tt - 1L)) {
		D[t, t] <- if (identical(kind, "ar1")) -rho else -1
		D[t, t + 1L] <- 1
	}
	lambda * crossprod(D)
}

# penalty of a coefficient path: an ar1 path is stationary around its own long-run mean mu, a free
# parameter profiled out, so the penalty is b' (K - K 1 1' K / 1' K 1) b with K the stationary AR(1)
# precision; rw1, rw2 and a persistence of one keep .lda_path_penalty
.lda_beta_path_penalty <- function(Tt, lambda, kind = "rw1", rho = 1, gaps = NULL) {
	# a random walk over unequal time gaps: increments of variance d in units of a unit gap's
	if (!is.null(gaps) && (identical(kind, "rw1") || (identical(kind, "ar1") && rho >= 1))) {
		return(.lda_path_penalty_weighted(Tt, lambda, NULL, 1, gaps))
	}
	if (!identical(kind, "ar1") || rho >= 1 || lambda <= 0 || Tt < 2L) return(.lda_path_penalty(Tt, lambda, kind, rho))
	K <- .lda_path_penalty(Tt, lambda, kind, rho)
	K[1L, 1L] <- K[1L, 1L] + lambda * (1 - rho^2)
	k1 <- rowSums(K)
	K - tcrossprod(k1) / sum(k1)
}

# long-run mean of an ar1 path that minimises its penalty (zero for the other kinds)
.lda_beta_path_mean <- function(path, kind = "rw1", rho = 1) {
	Tt <- length(path)
	if (!identical(kind, "ar1") || rho >= 1 || Tt < 2L) return(0)
	K <- .lda_path_penalty(Tt, 1, kind, rho)
	K[1L, 1L] <- K[1L, 1L] + 1 - rho^2
	k1 <- rowSums(K)
	sum(k1 * path) / sum(k1)
}

.lda_path_penalty_weighted <- function(Tt, lambda, weights = NULL, rho = 1, gaps = NULL) {
	K <- matrix(0, Tt, Tt)
	if (lambda <= 0 || Tt < 2L) return(K)
	w <- if (is.null(weights)) rep(1, Tt) else as.numeric(weights)
	if (length(w) != Tt) w <- rep(1, Tt)
	w[!is.finite(w) | w < 0] <- 0
	# unequal time gaps: each transition's own coefficient and weight
	f <- rep_len(rho, Tt - 1L)
	if (!is.null(gaps)) {
		z <- .lda_gap_transition(rho, gaps)
		f <- z$f
		w[-1L] <- w[-1L] * z$w
	}
	D <- matrix(0, Tt - 1L, Tt)
	for (t in seq_len(Tt - 1L)) {
		D[t, t] <- -f[t]
		D[t, t + 1L] <- 1
	}
	lambda * crossprod(sqrt(w[-1L]) * D)
}

# AR(1) path penalty over a time gap d: coefficient rho^d and weight (1 - rho^2) / (1 - rho^(2 d)),
# the inverse transition variance in unit-gap units (1 / d for a random walk), as in the sampler
.lda_gap_transition <- function(rho, gaps) {
	f <- rho^gaps
	w <- if (abs(rho - 1) < 1e-12) 1 / gaps else (1 - rho^2) / (1 - rho^(2 * gaps))
	list(f = f, w = w)
}

# the gaps of a time_index of `Tt` periods, or NULL when it is absent or every gap is 1
.lda_time_gaps <- function(time_index, Tt) {
	if (is.null(time_index)) return(NULL)
	if (!is.numeric(time_index) || length(time_index) != Tt || any(!is.finite(time_index))) {
		.lame_abort("{.arg time_index} must be a finite numeric vector with one value per period.", class = "lame_bad_argument")
	}
	gaps <- diff(as.numeric(time_index))
	if (any(gaps <= 0)) .lame_abort("{.arg time_index} must be strictly increasing.")
	if (all(abs(gaps - 1) <= 1e-10)) return(NULL)
	gaps
}

# a route whose paths `paths` move one step per period, given the gaps of time_index (.lda_time_gaps()):
# unequal gaps ask for transitions over them, a model this route does not fit (R97, refused); equal gaps
# are periods `gap` units apart, fitted as they are, the persistence being per period (a message)
.lda_time_steps <- function(time_gaps, paths = "Its paths") {
	if (is.null(time_gaps)) return(invisible(NULL))
	if (diff(range(time_gaps)) > 1e-10 * max(time_gaps)) {
		.lame_abort(c(
			"The fast route of {.fn lame} moves its paths one step per period; {.arg time_index} has unequal gaps ({.val {unique(signif(time_gaps, 6))}}).",
			"i" = "Put an all-{.code NA} network at each missing step: the paths then run through it and the periods are evenly spaced.",
			"i" = "Or use {.code method = \"mcmc\"}, which takes the transitions over the gaps that {.arg time_index} describes ({.code ?lame})."
		), class = "lame_als_model_argument")
	}
	cli::cli_inform(c(
		"i" = "{.arg time_index} spaces the periods {signif(time_gaps[1L], 6)} unit{?s} apart: {paths} move one step per period, so their persistence is per period, not per unit of {.arg time_index}."
	), class = "lame_als_time_steps")
	invisible(NULL)
}

# gap-weighted innovations of paths whose last dimension is the periods: x_t - f_t x_{t-1}
# times the square root of the transition's weight
.lda_gap_innov <- function(M, rho, gaps = NULL) {
	d <- dim(M)
	nt <- d[length(d)]
	X <- matrix(M, ncol = nt)
	if (is.null(gaps)) return(X[, -1L, drop = FALSE] - rho * X[, -nt, drop = FALSE])
	z <- .lda_gap_transition(rho, gaps)
	(X[, -1L, drop = FALSE] - X[, -nt, drop = FALSE] * rep(z$f, each = nrow(X))) * rep(sqrt(z$w), each = nrow(X))
}

# effective df of a bipartite fit's position paths: trace(H^-1 K) of the joint
# smoother of the (u, v) block, K the data information of the paths and H the
# Hessian of the penalized objective. the joint trace keeps the residual
# curvature of the bilinear term (w_ij r_ij g in d2 f / du_i dv_j) that
# conditional traces miss. H is block tridiagonal in time, so the diagonal
# blocks of its inverse come from one forward and one backward sweep
.lda_bip_joint_trace <- function(
	U,
	V,
	G,
	resid,
	obs_mask,
	wgt,
	lambda_uv,
	rho_uv,
	transition_u = NULL,
	transition_v = NULL,
	row_unit = 1,
	gaps = NULL
) {
	nr <- dim(U)[1L]
	nc <- dim(V)[1L]
	RA <- dim(U)[2L]
	RB <- dim(V)[2L]
	Tt <- dim(U)[3L]
	m <- nr * RA + nc * RB
	ju <- seq_len(nr * RA)
	jv <- nr * RA + seq_len(nc * RB)
	pen_u <- lapply(seq_len(nr), function(i) {
		.lda_path_penalty_weighted(
			Tt,
			lambda_uv,
			if (is.null(transition_u)) rep(1, Tt) else transition_u[i, ],
			rho_uv,
			gaps
		)
	})
	pen_v <- lapply(seq_len(nc), function(j) {
		.lda_path_penalty_weighted(
			Tt,
			lambda_uv,
			if (is.null(transition_v)) rep(1, Tt) else transition_v[j, ],
			rho_uv,
			gaps
		)
	})
	pdiag <- function(t, s) {
		c(
			rep(vapply(pen_u, function(P) P[t, s], numeric(1)), each = RA),
			rep(vapply(pen_v, function(P) P[t, s], numeric(1)), each = RB)
		)
	}
	ng <- RA * RB
	KG <- matrix(0, ng, ng)
	KXG <- BXG <- vector("list", Tt)
	K <- vector("list", Tt)
	A <- vector("list", Tt)
	for (t in seq_len(Tt)) {
		Ut <- matrix(U[, , t], nr, RA)
		Vt <- matrix(V[, , t], nc, RB)
		GV <- Vt %*% t(G)
		GU <- Ut %*% G
		w <- wgt[, , t]
		w[!obs_mask[, , t] | !is.finite(w) | w < 0] <- 0
		r <- resid[[t]]
		r[!is.finite(r)] <- 0
		Kt <- matrix(0, m, m)
		Ct <- matrix(0, m, m)
		for (i in seq_len(nr)) {
			rows <- (i - 1L) * RA + seq_len(RA)
			Kt[rows, rows] <- crossprod(GV * sqrt(w[i, ]))
			Kt[rows, jv] <- kronecker(t(GV * w[i, ]), matrix(GU[i, ], 1L, RB))
			Ct[rows, jv] <- kronecker(matrix(w[i, ] * r[i, ], 1L, nc), G)
		}
		for (j in seq_len(nc)) {
			cols <- nr * RA + (j - 1L) * RB + seq_len(RB)
			Kt[cols, cols] <- crossprod(GU * sqrt(w[, j]))
		}
		Kt[jv, ju] <- t(Kt[ju, jv])
		Ct[jv, ju] <- t(Ct[ju, jv])
		kxg <- cxg <- matrix(0, m, ng)
		for (i in seq_len(nr)) {
			rows <- (i - 1L) * RA + seq_len(RA)
			xg <- kronecker(Vt, matrix(Ut[i, ], 1L, RA))
			kxg[rows, ] <- crossprod(GV * sqrt(w[i, ]), xg * sqrt(w[i, ]))
			KG <- KG + crossprod(xg * sqrt(w[i, ]))
			mixed <- colSums(Vt * (w[i, ] * r[i, ]))
			for (b in seq_len(RB)) cxg[rows, (b - 1L) * RA + seq_len(RA)] <- diag(mixed[b], RA)
		}
		for (j in seq_len(nc)) {
			rows <- nr * RA + (j - 1L) * RB + seq_len(RB)
			xg <- kronecker(matrix(Vt[j, ], 1L, RB), Ut)
			kxg[rows, ] <- crossprod(GU * sqrt(w[, j]), xg * sqrt(w[, j]))
			mixed <- colSums(Ut * (w[, j] * r[, j]))
			for (b in seq_len(RB)) cxg[rows[b], (b - 1L) * RA + seq_len(RA)] <- mixed
		}
		KXG[[t]] <- kxg
		BXG[[t]] <- kxg - cxg
		K[[t]] <- Kt
		A[[t]] <- Kt - Ct + diag(pdiag(t, t) + (.lda_level_prec + 1e-6) * row_unit, m)
	}
	inv <- function(M) tryCatch(solve(M), error = .lame_halt_through(function(e) .lda_safe_pinv(M)))
	Sinv <- vector("list", Tt)
	B <- vector("list", Tt)
	for (t in seq_len(Tt)) {
		S <- A[[t]]
		if (t > 1L) {
			B[[t - 1L]] <- pdiag(t - 1L, t)
			S <- S - B[[t - 1L]] * t(B[[t - 1L]] * Sinv[[t - 1L]])
		}
		Sinv[[t]] <- inv(S)
	}
	D <- Sinv[[Tt]]
	total <- sum(D * K[[Tt]])
	if (Tt > 1L) for (t in (Tt - 1L):1L) {
		SB <- Sinv[[t]] * rep(B[[t]], each = m)
		D <- Sinv[[t]] + SB %*% D %*% t(SB)
		total <- total + sum(D * K[[t]])
	}
	# eliminate the temporal paths, then solve the small static interaction block
	z <- x <- vector("list", Tt)
	for (t in seq_len(Tt)) {
		rhs <- BXG[[t]]
		if (t > 1L) rhs <- rhs - B[[t - 1L]] * z[[t - 1L]]
		z[[t]] <- Sinv[[t]] %*% rhs
	}
	x[[Tt]] <- z[[Tt]]
	if (Tt > 1L) for (t in (Tt - 1L):1L) {
		x[[t]] <- z[[t]] - Sinv[[t]] %*% (B[[t]] * x[[t + 1L]])
	}
	schur <- KG + diag(1, ng)
	information <- KG
	for (t in seq_len(Tt)) {
		schur <- schur - crossprod(BXG[[t]], x[[t]])
		information <- information + crossprod(x[[t]], K[[t]] %*% x[[t]]) -
			crossprod(KXG[[t]], x[[t]]) - crossprod(x[[t]], KXG[[t]])
	}
	total + sum(inv(schur) * information)
}

.lda_path_hessian <- function(
	obs_prec,
	lambda,
	kind = "rw1",
	rho = 1,
	transition_weights = NULL,
	level_prec = 0,
	ridge = 1e-8,
	gaps = NULL
) {
	Tt <- length(obs_prec)
	# unequal time gaps (gaps not NULL): each transition's coefficient and weight (.lda_gap_transition)
	P <- if ((!is.null(transition_weights) || !is.null(gaps)) && !identical(kind, "rw2")) {
		.lda_path_penalty_weighted(
			Tt,
			lambda,
			transition_weights,
			rho = if (identical(kind, "ar1")) rho else 1,
			gaps = gaps
		)
	} else {
		.lda_path_penalty(Tt, lambda, kind, rho)
	}
	diag(obs_prec, nrow = Tt) + P + diag(ridge + level_prec, Tt)
}

# eigen pseudo-inverse on the tolerance .ae_safe_solve() uses, so a path
# sub-problem with an unobserved period is handled the same alone or inside the
# constrained block
.lda_safe_pinv <- function(A) {
	if (!nrow(A)) return(matrix(0, 0L, 0L))
	A <- (A + t(A)) / 2
	eg <- tryCatch(
		eigen(A, symmetric = TRUE),
		error = .lame_halt_through(function(e) .lame_abort(
			c('A path system of the dynamic ALS fit could not be decomposed.', 'x' = '{conditionMessage(e)}'),
			class = 'lame_als_numerical',
			call = NULL
		))
	)
	lam <- eg$values
	thr <- max(lam, 0) * sqrt(.Machine$double.eps)
	keep <- is.finite(lam) & lam > thr
	if (!any(keep)) return(matrix(0, nrow(A), ncol(A)))
	Qk <- eg$vectors[, keep, drop = FALSE]
	Qk %*% (t(Qk) / lam[keep])
}

# exact minimiser of separable penalized path sub-problems subject to every
# period's mean being zero: the level of a_t (or b_t) is not identified against
# the intercept, and shared Lagrange multipliers keep this an exact block
# minimiser (projecting the mean out afterwards would not be a descent step)
.lda_solve_paths_centred <- function(
	obs_prec,
	rhs,
	lambda,
	kind = "ar1",
	rho = 1,
	transition_weights = NULL,
	level_prec = 0,
	ridge = 1e-8,
	gaps = NULL
) {
	n <- nrow(rhs)
	Tt <- ncol(rhs)
	out <- matrix(0, n, Tt)
	if (n == 0L) return(out)
	# an actor never observed and without a level prior has a free path level: it
	# is held at zero and left out of the gauge, as in the static additive block
	active <- if (level_prec > 0) rep(TRUE, n) else rowSums(obs_prec) > 0
	if (!any(active)) return(out)
	Kinv <- vector("list", n)
	S <- matrix(0, Tt, Tt)
	m <- numeric(Tt)
	for (i in which(active)) {
		tw <- if (is.null(transition_weights)) NULL else transition_weights[i, ]
		Ki <- .lda_safe_pinv(.lda_path_hessian(
			obs_prec[i, ],
			lambda,
			kind,
			rho,
			tw,
			level_prec,
			ridge,
			gaps
		))
		Kinv[[i]] <- Ki
		S <- S + Ki
		m <- m + as.numeric(Ki %*% rhs[i, ])
	}
	mult <- -.ae_safe_solve(S, m)
	for (i in which(active)) {
		out[i, ] <- as.numeric(Kinv[[i]] %*% (rhs[i, ] + mult))
	}
	out
}

.lda_unit_weights <- function(Z) {
	W <- array(0, dim = dim(Z))
	W[is.finite(Z)] <- 1
	W
}

.lda_eta_array <- function(E) {
	array(unlist(E, use.names = FALSE), dim = c(nrow(E[[1L]]), ncol(E[[1L]]), length(E)))
}

.lda_irls_work <- function(Yarr, eta_arr, family, link) {
	work_fun <- switch(
		paste(family, link),
		"poisson log" = function(eta) .ae_irls_poisson(Yarr, eta),
		"binary probit" = function(eta) .ae_irls_binary_probit(Yarr, eta),
		"binary logit" = function(eta) .ae_irls_binary_logit(Yarr, eta),
		.lame_abort("IRLS is not available for family {.val {family}} with link {.val {link}}.")
	)
	wk <- work_fun(eta_arr)
	Z <- wk$z
	W <- wk$w
	Z[!is.finite(Yarr)] <- NA_real_
	W[!is.finite(Yarr)] <- NA_real_
	W[!is.finite(W) | W < 0] <- 0
	list(Z = Z, W = W)
}

.lda_o_array <- function(O, Tt) {
	if (is.null(O)) return(NULL)
	d <- dim(O)
	if (length(d) == 3L) return(O)
	array(rep(O, Tt), dim = c(nrow(O), ncol(O), Tt))
}

.lda_o_slice <- function(Oarr, t) {
	if (length(dim(Oarr)) == 3L) Oarr[, , t] else Oarr
}

.lda_symmetric_factor_slice <- function(
	O,
	R,
	row_names = NULL,
	dim_names = NULL
) {
	O <- (O + t(O)) / 2
	n <- nrow(O)
	if (R <= 0L) {
		U <- V <- matrix(0, n, 0L)
		return(list(U = U, V = V, O = matrix(0, n, n)))
	}
	eg <- eigen(O, symmetric = TRUE)
	rr <- min(R, length(eg$values))
	idx <- order(abs(eg$values), decreasing = TRUE)[seq_len(rr)]
	vals <- eg$values[idx]
	scale <- sqrt(pmax(abs(vals), 0))
	U <- sweep(eg$vectors[, idx, drop = FALSE], 2, scale, "*")
	V <- sweep(U, 2, sign(vals), "*")
	if (rr < R) {
		U <- cbind(U, matrix(0, n, R - rr))
		V <- cbind(V, matrix(0, n, R - rr))
	}
	U <- U[, seq_len(R), drop = FALSE]
	V <- V[, seq_len(R), drop = FALSE]
	if (is.null(dim_names)) dim_names <- paste0("dim", seq_len(R))
	dimnames(U) <- dimnames(V) <- list(row_names, dim_names)
	O_rank <- tcrossprod(U, V)
	dimnames(O_rank) <- list(row_names, row_names)
	list(U = U, V = V, O = O_rank)
}

.lda_symmetric_o_to_uv_cube <- function(
	Oarr,
	R,
	row_names = NULL,
	dim_names = NULL,
	time_names = NULL
) {
	if (length(dim(Oarr)) != 3L) Oarr <- .lda_o_array(Oarr, 1L)
	d <- dim(Oarr)
	if (is.null(row_names)) row_names <- dimnames(Oarr)[[1L]]
	if (is.null(time_names)) time_names <- dimnames(Oarr)[[3L]]
	if (is.null(dim_names)) dim_names <- paste0("dim", seq_len(R))
	U <- array(
		0,
		dim = c(d[1L], R, d[3L]),
		dimnames = list(row_names, dim_names, time_names)
	)
	V <- array(
		0,
		dim = c(d[1L], R, d[3L]),
		dimnames = list(row_names, dim_names, time_names)
	)
	O_rank <- array(
		0,
		dim = d,
		dimnames = list(row_names, row_names, time_names)
	)
	for (t in seq_len(d[3L])) {
		f <- .lda_symmetric_factor_slice(
			Oarr[, , t],
			R,
			row_names,
			dim_names
		)
		U[, , t] <- f$U
		V[, , t] <- f[["V"]]
		O_rank[, , t] <- f$O
	}
	list(U = U, V = V, Oarr = O_rank)
}

.lda_rect_identity <- function(nr, nc) {
	out <- matrix(0, nr, nc)
	if (nr > 0L && nc > 0L) {
		for (k in seq_len(min(nr, nc))) out[k, k] <- 1
	}
	out
}

.lda_coerce_factor <- function(M, n, R, scale = 0.1, seed = NULL) {
	if (R <= 0L) return(matrix(0, n, 0L))
	if (!is.null(seed)) set.seed(seed)
	out <- matrix(0, n, R)
	if (!is.null(M) && length(dim(M)) == 2L && nrow(M) == n) {
		k <- min(ncol(M), R)
		if (k > 0L) out[, seq_len(k)] <- M[, seq_len(k), drop = FALSE]
		if (R > k) out[, (k + 1L):R] <- stats::rnorm(n * (R - k), 0, scale)
	} else {
		out[, ] <- stats::rnorm(n * R, 0, scale)
	}
	out
}

.lda_uv_to_o_array <- function(U, V) {
	if (is.null(U) || is.null(V)) return(NULL)
	du <- dim(U)
	dv <- dim(V)
	if (length(du) == 2L) {
		return(array(tcrossprod(U, V), dim = c(du[1L], dv[1L], 1L)))
	}
	Tt <- du[3L]
	out <- array(0, dim = c(du[1L], dv[1L], Tt))
	for (t in seq_len(Tt)) {
		Ut <- matrix(U[, , t], nrow = du[1L], ncol = du[2L])
		Vt <- matrix(V[, , t], nrow = dv[1L], ncol = dv[2L])
		out[, , t] <- tcrossprod(Ut, Vt)
	}
	dimnames(out) <- list(dimnames(U)[[1L]], dimnames(V)[[1L]], dimnames(U)[[3L]])
	out
}

.lda_uvg_to_o_array <- function(U, V, G, Tt = NULL, time_names = NULL) {
	if (is.null(U) || is.null(V) || is.null(G)) return(NULL)
	du <- dim(U)
	dv <- dim(V)
	dg <- dim(G)
	Tt <- max(
		if (length(du) == 3L) du[3L] else 1L,
		if (length(dv) == 3L) dv[3L] else 1L,
		if (length(dg) == 3L) dg[3L] else 1L,
		.ae_default(Tt, 1L)
	)
	out <- array(0, dim = c(du[1L], dv[1L], Tt))
	for (t in seq_len(Tt)) {
		Ut <- if (length(du) == 3L) {
			matrix(U[, , t], nrow = du[1L], ncol = du[2L])
		} else U
		Vt <- if (length(dv) == 3L) {
			matrix(V[, , t], nrow = dv[1L], ncol = dv[2L])
		} else V
		Gt <- if (length(dg) == 3L) {
			matrix(G[, , t], nrow = dg[1L], ncol = dg[2L])
		} else G
		out[, , t] <- Ut %*% Gt %*% t(Vt)
	}
	time_names <- .ae_default(time_names, if (length(du) == 3L) {
		dimnames(U)[[3L]]
	} else if (length(dv) == 3L) {
		dimnames(V)[[3L]]
	} else if (length(dg) == 3L) {
		dimnames(G)[[3L]]
	} else NULL)
	dimnames(out) <- list(dimnames(U)[[1L]], dimnames(V)[[1L]], time_names)
	out
}

.lda_procrustes_q <- function(A, ref) {
	if (ncol(A) == 1L) {
		sgn <- sign(sum(A * ref, na.rm = TRUE))
		if (!is.finite(sgn) || sgn == 0) sgn <- 1
		return(matrix(sgn, 1L, 1L))
	}
	M <- crossprod(A, ref)
	if (!all(is.finite(M))) return(diag(ncol(A)))
	sv <- tryCatch(svd(M), error = .lame_halt_through(function(e) NULL))
	if (is.null(sv)) return(diag(ncol(A)))
	sv$u %*% t(sv$v)
}

# a common rotation of u_t and v_t leaves u_t v_t' and the fit unchanged and
# only moves the transition penalty, so aligning each period to the previous
# one is a descent step when the rotation uses the penalty's own metric; the
# per-actor transition weights therefore enter the cross-product
.lda_align_uv_cube <- function(U, V, weights_u = NULL, weights_v = NULL) {
	if (is.null(U) || is.null(V) || length(dim(U)) != 3L || dim(U)[3L] < 2L) {
		return(list(U = U, V = V))
	}
	Tt <- dim(U)[3L]
	use_w <- function(w, n) {
		if (is.null(w) || !is.matrix(w) || nrow(w) != n || ncol(w) != Tt) NULL else w
	}
	wu <- use_w(weights_u, dim(U)[1L])
	wv <- use_w(weights_v, dim(V)[1L])
	for (t in 2:Tt) {
		Ut <- matrix(U[, , t], nrow = dim(U)[1L], ncol = dim(U)[2L])
		Vt <- matrix(V[, , t], nrow = dim(V)[1L], ncol = dim(V)[2L])
		Ur <- matrix(U[, , t - 1L], nrow = dim(U)[1L], ncol = dim(U)[2L])
		Vr <- matrix(V[, , t - 1L], nrow = dim(V)[1L], ncol = dim(V)[2L])
		A <- rbind(Ut, Vt)
		ref <- rbind(Ur, Vr)
		w <- if (is.null(wu) && is.null(wv)) NULL else {
			c(
				if (is.null(wu)) rep(1, nrow(Ut)) else pmax(0, wu[, t]),
				if (is.null(wv)) rep(1, nrow(Vt)) else pmax(0, wv[, t])
			)
		}
		Q <- .lda_procrustes_q(if (is.null(w)) A else A * w, ref)
		U[, , t] <- Ut %*% Q
		V[, , t] <- Vt %*% Q
	}
	list(U = U, V = V)
}

.lda_coef_index <- function(mask, Tt) {
	p <- length(mask)
	static_idx <- which(!mask)
	dynamic_idx <- which(mask)
	n_static <- length(static_idx)
	n_dynamic <- length(dynamic_idx) * Tt
	static_map <- rep(NA_integer_, p)
	if (n_static > 0L) static_map[static_idx] <- seq_len(n_static)
	dynamic_map <- matrix(NA_integer_, p, Tt)
	pos <- n_static
	for (k in dynamic_idx) {
		dynamic_map[k, ] <- pos + seq_len(Tt)
		pos <- pos + Tt
	}
	list(
		n = n_static + n_dynamic,
		static_idx = static_idx,
		dynamic_idx = dynamic_idx,
		static_map = static_map,
		dynamic_map = dynamic_map
	)
}

.lda_coef_layout <- function(prep, include_nodes = TRUE) {
	nms <- c("intercept", prep$x_names_dyad)
	block <- c("intercept", rep("dyad", prep$p_dyad))
	if (isTRUE(include_nodes)) {
		if (!is.null(prep$W_row) && ncol(prep$W_row) > 0L) {
			nms <- c(nms, colnames(prep$W_row))
			block <- c(block, rep("row", ncol(prep$W_row)))
		}
		if (!is.null(prep$W_col) && ncol(prep$W_col) > 0L) {
			nms <- c(nms, colnames(prep$W_col))
			block <- c(block, rep("col", ncol(prep$W_col)))
		}
	}
	list(names = nms, block = block)
}

# the covariate-unit multiplier of the smoothness weight of coefficient k
.lda_beta_ms <- function(beta_dyn, k) if (is.null(beta_dyn$ms)) 1 else beta_dyn$ms[[k]]
# persistence of the path penalty of coefficient k, per coefficient when the blocks differ in kind
.lda_beta_rho <- function(beta_dyn, k, rho) if (is.null(beta_dyn$rho_k)) rho else beta_dyn$rho_k[[k]]

.lda_beta_dyn_from_mask <- function(mask, coef_names, coef_block) {
	mask <- as.logical(mask)
	groups <- ifelse(mask, coef_block, "")
	names(mask) <- coef_names
	names(groups) <- coef_names
	group_names <- .lame_sort_names(unique(groups[groups != ""]))
	list(
		any = any(mask),
		mask = mask,
		static_idx = which(!mask),
		dynamic_idx = which(mask),
		groups = groups,
		group_names = group_names,
		n_groups = length(group_names)
	)
}

.lda_dynamic_node_names <- function(beta_dyn) {
	if (is.null(beta_dyn) || !isTRUE(beta_dyn$any)) return(character(0))
	mask <- beta_dyn$mask
	groups <- beta_dyn$groups
	if (is.null(names(mask)) || is.null(names(groups))) return(character(0))
	names(mask)[mask & groups %in% c("row", "col")]
}

.lda_node_matrix <- function(prep, margin, t = NULL, dynamic = FALSE) {
	W <- if (identical(margin, "row")) prep$W_row else prep$W_col
	W_arr <- if (identical(margin, "row")) prep$W_row_arr else prep$W_col_arr
	if (isTRUE(dynamic) && !is.null(W_arr) && !is.null(t)) {
		out <- W_arr[, , t, drop = FALSE]
		out <- matrix(out, nrow = dim(W_arr)[1L], ncol = dim(W_arr)[2L])
		dimnames(out) <- list(NULL, dimnames(W_arr)[[2L]])
		return(out)
	}
	W
}

.lda_bind_node_matrices <- function(W_row, W_col) {
	if (is.null(W_row)) return(W_col)
	if (is.null(W_col)) return(W_row)
	cbind(W_row, W_col)
}

.lda_node_varies_names <- function(prep, margin) {
	W_arr <- if (identical(margin, "row")) prep$W_row_arr else prep$W_col_arr
	if (is.null(W_arr) || dim(W_arr)[3L] < 2L) return(character(0))
	nms <- dimnames(W_arr)[[2L]]
	varies <- logical(dim(W_arr)[2L])
	for (k in seq_along(varies)) {
		vals <- W_arr[, k, , drop = FALSE]
		vals <- matrix(vals, nrow = dim(W_arr)[1L], ncol = dim(W_arr)[3L])
		within <- mean(apply(vals, 1, stats::sd, na.rm = TRUE), na.rm = TRUE)
		varies[k] <- is.finite(within) && within > 1e-8
	}
	nms[varies]
}

.lda_design_obs <- function(prep, t, obs, coef_names, symmetric = FALSE) {
	p <- length(coef_names)
	Xt <- matrix(1, nrow = sum(obs), ncol = p)
	colnames(Xt) <- coef_names
	if (sum(obs) == 0L) return(Xt)
	ij <- which(obs, arr.ind = TRUE)
	ii <- ij[, 1L]
	jj <- ij[, 2L]
	W_node <- NULL
	if (isTRUE(symmetric)) {
		W_node <- .lda_bind_node_matrices(
			.lda_node_matrix(prep, "row", t, dynamic = TRUE),
			.lda_node_matrix(prep, "col", t, dynamic = TRUE)
		)
	}
	for (k in seq_along(coef_names)) {
		nm <- coef_names[k]
		if (identical(nm, "intercept")) next
		if (prep$p_dyad > 0L && nm %in% prep$x_names_dyad) {
			Xt[, k] <- prep$X[, , match(nm, prep$x_names_dyad), t][obs]
		} else if (!is.null(W_node) && isTRUE(symmetric) &&
				nm %in% colnames(W_node)) {
			Xt[, k] <- W_node[ii, nm] + W_node[jj, nm]
		} else {
			W_row_t <- .lda_node_matrix(prep, "row", t, dynamic = TRUE)
			W_col_t <- .lda_node_matrix(prep, "col", t, dynamic = TRUE)
			if (!is.null(W_row_t) && nm %in% colnames(W_row_t)) {
				Xt[, k] <- W_row_t[ii, nm]
			} else if (!is.null(W_col_t) && nm %in% colnames(W_col_t)) {
				Xt[, k] <- W_col_t[jj, nm]
			} else {
				Xt[, k] <- 0
			}
		}
	}
	Xt
}

.lda_update_beta_path <- function(
	Z,
	W,
	prep,
	coef_path_old,
	a_mat,
	b_mat,
	Oarr,
	beta_dyn,
	lambda_beta,
	kind,
	rho_beta,
	symmetric = FALSE
) {
	Tt <- prep$Tt
	p <- nrow(coef_path_old)
	coef_names <- rownames(coef_path_old)
	mask <- beta_dyn$mask
	idx <- .lda_coef_index(mask, Tt)
	H <- matrix(0, idx$n, idx$n)
	g <- numeric(idx$n)

	for (t in seq_len(Tt)) {
		obs <- is.finite(Z[, , t])
		if (!any(obs)) next
		target <- Z[, , t] - outer(a_mat[, t], b_mat[, t], "+") -
			.lda_o_slice(Oarr, t)
		y <- target[obs]
		wt <- W[, , t][obs]
		keep <- is.finite(wt) & wt > 0
		if (!any(keep)) next
		y <- y[keep]
		wt <- wt[keep]
		Xt <- .lda_design_obs(
			prep,
			t,
			obs,
			coef_names,
			symmetric = symmetric
		)
		Xt <- Xt[keep, , drop = FALSE]
		Xt_w <- Xt * sqrt(wt)
		XtX <- crossprod(Xt_w)
		Xty <- crossprod(Xt, wt * y)
		param_idx <- integer(p)
		for (k in seq_len(p)) {
			param_idx[k] <- if (mask[k]) idx$dynamic_map[k, t] else idx$static_map[k]
		}
		for (k in seq_len(p)) {
			g[param_idx[k]] <- g[param_idx[k]] + Xty[k]
			for (l in seq_len(p)) {
				H[param_idx[k], param_idx[l]] <-
					H[param_idx[k], param_idx[l]] + XtX[k, l]
			}
		}
	}

	if (length(idx$dynamic_idx) > 0L && lambda_beta > 0) {
		for (k in idx$dynamic_idx) {
			idk <- idx$dynamic_map[k, ]
			H[idk, idk] <- H[idk, idk] +
				.lda_beta_path_penalty(
					Tt,
					lambda_beta * .lda_beta_ms(beta_dyn, k),
					kind,
					.lda_beta_rho(beta_dyn, k, rho_beta),
					prep$beta_gaps
				)
		}
	}
	H <- H + diag(1e-8, idx$n)
	theta <- .ae_safe_solve(H, g)

	out <- matrix(0, p, Tt, dimnames = dimnames(coef_path_old))
	for (k in seq_len(p)) {
		if (mask[k]) {
			out[k, ] <- theta[idx$dynamic_map[k, ]]
		} else {
			out[k, ] <- theta[idx$static_map[k]]
		}
	}
	out
}

# refuse by name a coefficient that is a linear combination of the others over
# the observed cells, pooled over periods (see .lame_check_design_rank() in
# R/design_rank.R)
.lda_check_design_rank <- function(prep, coef_names, symmetric = FALSE, static = NULL) {
	nr <- prep$nr
	nc <- prep$nc
	p <- length(coef_names)
	if (p == 0L) return(invisible(NULL))
	every <- matrix(TRUE, nr, nc)
	xlist <- lapply(seq_len(prep$Tt), function(t) {
		array(
			.lda_design_obs(prep, t, every, coef_names, symmetric = symmetric),
			c(nr, nc, p),
			dimnames = list(NULL, NULL, coef_names)
		)
	})
	# the columns with a constant coefficient are tested as the fit works on them (.lde_coef_design)
	unit <- NULL
	if (length(static) == p && any(static)) {
		unit <- .lame_design_centre(
			xlist, .lame_design_seen(prep$Yarr, one_mode = !isTRUE(prep$bip) && nr == nc), cols = static, scaled = static
		)
		xlist <- unit$x
	}
	.lame_check_design_rank(xlist, prep$Yarr, tol = .lame_fast_design_tol, unit = unit)
}

# mean square of every regression column over the observed cells (one for the
# intercept): the unit of a covariate, so that rescaling a covariate rescales
# only its coefficient path under the smoothness penalty
.lda_design_ms <- function(prep, coef_names, symmetric = FALSE) {
	tot <- numeric(length(coef_names))
	n <- 0
	for (t in seq_len(prep$Tt)) {
		ok <- is.finite(prep$Yarr[, , t])
		if (!any(ok)) next
		x <- .lda_design_obs(prep, t, ok, coef_names, symmetric = symmetric)
		tot <- tot + colSums(x^2)
		n <- n + nrow(x)
	}
	ms <- if (n > 0) tot / n else rep(1, length(coef_names))
	ms[!is.finite(ms) | ms <= 0] <- 1
	stats::setNames(ms, coef_names)
}

# the directed node covariates' part of a period-t linear predictor, added to xt: sender covariates
# along the rows and receiver covariates along the columns. `src` holds the node matrices (the
# prepared data or a fit), `coefs` the period's coefficients by name; a covariate's moving values
# are used when it is in `dyn_names` or when `all_dynamic`
.lda_add_node_directed <- function(xt, src, t, cn, coefs, nr, nc, dyn_names = NULL, all_dynamic = FALSE) {
	if (!is.null(src$W_row)) {
		for (nm in intersect(colnames(src$W_row), cn)) {
			W_row_t <- .lda_node_matrix(
				src,
				"row",
				t,
				dynamic = all_dynamic || nm %in% dyn_names
			)
			g <- as.numeric(coefs[[nm]] * W_row_t[, nm])
			xt <- xt + matrix(g, nr, nc)
		}
	}
	if (!is.null(src$W_col)) {
		for (nm in intersect(colnames(src$W_col), cn)) {
			W_col_t <- .lda_node_matrix(
				src,
				"col",
				t,
				dynamic = all_dynamic || nm %in% dyn_names
			)
			g <- as.numeric(coefs[[nm]] * W_col_t[, nm])
			xt <- xt + matrix(g, nr, nc, byrow = TRUE)
		}
	}
	xt
}

.lda_xbeta_array <- function(
	prep,
	coef_path,
	symmetric = FALSE,
	beta_dyn = NULL
) {
	nr <- prep$nr
	nc <- prep$nc
	Tt <- prep$Tt
	p <- nrow(coef_path)
	cn <- rownames(coef_path)
	dyn_node_names <- .lda_dynamic_node_names(beta_dyn)
	out <- array(0, dim = c(nr, nc, Tt))
	for (t in seq_len(Tt)) {
		xt <- matrix(coef_path[1L, t], nr, nc)
		if (prep$p_dyad > 0L && p > 1L) {
			kmax <- min(prep$p_dyad, p - 1L)
			for (k in seq_len(kmax)) {
				xt <- xt + coef_path[k + 1L, t] * prep$X[, , k, t]
			}
		}
		if (!is.null(cn) && isTRUE(symmetric)) {
			W_node_static <- .lda_bind_node_matrices(prep$W_row, prep$W_col)
			W_node_dyn <- .lda_bind_node_matrices(
				.lda_node_matrix(prep, "row", t, dynamic = TRUE),
				.lda_node_matrix(prep, "col", t, dynamic = TRUE)
			)
			W_node <- W_node_static
			if (!is.null(W_node)) {
				for (nm in intersect(colnames(W_node), cn)) {
					W_use <- if (nm %in% dyn_node_names &&
							!is.null(W_node_dyn) &&
							nm %in% colnames(W_node_dyn)) {
						W_node_dyn
					} else W_node_static
					g <- as.numeric(coef_path[nm, t] * W_use[, nm])
					xt <- xt + outer(g, g, "+")
				}
			}
		} else if (!is.null(cn)) {
			xt <- .lda_add_node_directed(xt, prep, t, cn, coef_path[, t], nr, nc, dyn_names = dyn_node_names)
		}
		out[, , t] <- xt
	}
	out
}

# the observed cells of row i (by_row) or column i of period t with a finite positive weight: their
# indices along that row or column and their weights; NULL when there is none
.lda_cells <- function(mask, W, i, t, by_row) {
	ok <- if (by_row) mask[i, , t] else mask[, i, t]
	if (!any(ok)) return(NULL)
	wt <- if (by_row) W[i, ok, t] else W[ok, i, t]
	keep <- is.finite(wt) & wt > 0
	if (!any(keep)) return(NULL)
	list(idx = which(ok)[keep], wt = wt[keep])
}

# weighted sums of the additive residuals of each sender's row (by_row) or receiver's column, per
# period, with the partner side's paths `other` held: rhs the weighted residual sum and den the
# weight sum (zero where no cell is observed)
.lda_ab_side_sums <- function(Z, W, Xb, Oarr, mask, other, by_row) {
	n <- dim(Z)[if (by_row) 1L else 2L]
	Tt <- dim(Z)[3L]
	den <- matrix(0, n, Tt)
	rhs <- matrix(0, n, Tt)
	for (i in seq_len(n)) {
		for (t in seq_len(Tt)) {
			cl <- .lda_cells(mask, W, i, t, by_row)
			if (is.null(cl)) next
			Ot <- .lda_o_slice(Oarr, t)
			idx <- cl$idx
			wt <- cl$wt
			base <- if (by_row) {
				Z[i, idx, t] - Xb[i, idx, t] - Ot[i, idx] - other[idx, t]
			} else {
				Z[idx, i, t] - Xb[idx, i, t] - Ot[idx, i] - other[idx, t]
			}
			rhs[i, t] <- sum(wt * base)
			den[i, t] <- sum(wt)
		}
	}
	list(den = den, rhs = rhs)
}

.lda_update_dynamic_ab <- function(
	Z,
	W,
	Xb,
	Oarr,
	a_mat,
	b_mat,
	lambda_ab,
	rho_ab,
	kind = "ar1",
	transition_a = NULL,
	transition_b = NULL,
	level_prec = 0,
	gaps = NULL
) {
	mask <- is.finite(Z)

	# sender paths are separable given the receiver paths, so the whole block is
	# solved at once under the per-period sum-to-zero gauge
	sa <- .lda_ab_side_sums(Z, W, Xb, Oarr, mask, b_mat, by_row = TRUE)
	a_mat <- .lda_solve_paths_centred(
		sa$den,
		sa$rhs,
		lambda_ab,
		kind,
		rho_ab,
		transition_weights = transition_a,
		level_prec = level_prec,
		gaps = gaps
	)
	sb <- .lda_ab_side_sums(Z, W, Xb, Oarr, mask, a_mat, by_row = FALSE)
	b_mat <- .lda_solve_paths_centred(
		sb$den,
		sb$rhs,
		lambda_ab,
		kind,
		rho_ab,
		transition_weights = transition_b,
		level_prec = level_prec,
		gaps = gaps
	)
	list(a = a_mat, b = b_mat)
}

.lda_update_dynamic_ab_symmetric <- function(
	Z,
	W,
	Xb,
	Oarr,
	a_mat,
	lambda_ab,
	rho_ab,
	kind = "ar1",
	transition_a = NULL,
	level_prec = 0,
	gaps = NULL
) {
	mask <- is.finite(Z)

	# actor i enters both the row-i and column-i residuals, so the block is not
	# separable: every sub-problem is built from one snapshot of the incoming paths
	# and solved together under the sum-to-zero gauge. with M the block-diagonal
	# curvature and H the full one, 2M - H is the weighted graph Laplacian plus a
	# positive penalty diagonal, so this step always lowers the objective
	a_old <- a_mat
	sr <- .lda_ab_side_sums(Z, W, Xb, Oarr, mask, a_old, by_row = TRUE)
	sc <- .lda_ab_side_sums(Z, W, Xb, Oarr, mask, a_old, by_row = FALSE)
	# each cell's row part, then its column part, added to zero
	den <- 0 + sr$den + sc$den
	rhs <- 0 + sr$rhs + sc$rhs
	a_mat <- .lda_solve_paths_centred(
		den,
		rhs,
		lambda_ab,
		kind,
		rho_ab,
		transition_weights = transition_a,
		level_prec = level_prec,
		gaps = gaps
	)
	list(a = a_mat, b = a_mat)
}

.lda_update_static_ab <- function(Z, W, Xb, Oarr, symmetric = FALSE) {
	nr <- dim(Z)[1L]
	nc <- dim(Z)[2L]
	Tt <- dim(Z)[3L]
	mask <- is.finite(Z)
	base <- array(0, dim = dim(Z))
	for (t in seq_len(Tt)) {
		Ot <- .lda_o_slice(Oarr, t)
		base[, , t] <- ifelse(
			mask[, , t],
			W[, , t] * (Z[, , t] - Xb[, , t] - Ot),
			0
		)
	}
	wsum <- rowSums(ifelse(mask, W, 0), dims = 2L)
	base_rs <- rowSums(base)
	base_cs <- rowSums(aperm(base, c(2L, 1L, 3L)))
	cnt_row <- rowSums(wsum)
	cnt_col <- colSums(wsum)
	ab <- .ae_additive_solve(
		base_rs,
		base_cs,
		wsum,
		cnt_row,
		cnt_col,
		symmetric = symmetric
	)
	# sum-to-zero identification; the removed grand level is returned so the
	# caller can fold it into the intercept, which leaves the fit and objective
	# unchanged
	level <- mean(ab$a) + mean(ab$b)
	ab$a <- ab$a - mean(ab$a)
	ab$b <- ab$b - mean(ab$b)
	list(a = matrix(ab$a, nr, Tt), b = matrix(ab$b, nc, Tt), level = level)
}

.lda_update_static_lowrank <- function(
	Z,
	W,
	Xb,
	a_mat,
	b_mat,
	Omat,
	R,
	symmetric,
	lowrank_method,
	ridge = 0,
	rel = FALSE
) {
	if (R <= 0L) {
		return(list(
			Omat = matrix(0, dim(Z)[1L], dim(Z)[2L]),
			U = NULL,
			V = NULL,
			L = NULL
		))
	}
	nr <- dim(Z)[1L]
	nc <- dim(Z)[2L]
	Tt <- dim(Z)[3L]
	mask <- is.finite(Z)
	wsum <- rowSums(ifelse(mask, W, 0), dims = 2L)
	res_sum <- matrix(0, nr, nc)
	for (t in seq_len(Tt)) {
		Wt <- W[, , t]
		Wt[!mask[, , t] | !is.finite(Wt)] <- 0
		res_t <- Z[, , t] - Xb[, , t] - outer(a_mat[, t], b_mat[, t], "+")
		res_t[!mask[, , t]] <- 0
		res_sum <- res_sum + Wt * res_t
	}
	obs_dyad <- wsum > 0
	Rbar <- matrix(0, nr, nc)
	Rbar[obs_dyad] <- res_sum[obs_dyad] / wsum[obs_dyad]
	# count and binary families carry the ridge of the level prior on the factors (see dynamic_als_lowrank_ridge.R)
	if (ridge > 0) {
		return(.lda_lowrank_update_ridge(
			Omat,
			Rbar,
			wsum,
			obs_dyad,
			R,
			symmetric,
			lowrank_method,
			ridge
		))
	}
	# the unweighted least-squares fit of a normal response measures its tolerances in the response unit
	.ae_lowrank_update(
		Omat,
		Rbar,
		wsum,
		obs_dyad,
		R,
		symmetric,
		lowrank_method,
		rel = rel
	)
}

# marginal level prior precision for the multiplicative terms. the difference
# penalty only constrains u_t - rho u_{t-1}, so without a level prior a binary
# or Poisson IRLS fit can push the factor paths to arbitrarily large levels
# (quasi-separation). this is the ALS counterpart of the sampler's N(0, s2 I)
# factor prior on the working scale, held fixed so block minimization stays a
# descent method
.lda_level_prec <- 1

.lda_update_uv_path_block <- function(
	target,
	mask,
	W,
	other_cube,
	margin,
	lambda_uv,
	rho_uv,
	transition_weights = NULL,
	ridge = 1e-6,
	level_prec = 0,
	gaps = NULL
) {
	d <- dim(other_cube)
	R <- d[2L]
	Tt <- d[3L]
	by_row <- identical(margin, "row")
	n_path <- if (by_row) dim(target)[1L] else dim(target)[2L]
	out <- array(0, dim = c(n_path, R, Tt))

	for (idx_path in seq_len(n_path)) {
		tw <- if (is.null(transition_weights)) rep(1, Tt) else
			transition_weights[idx_path, ]
		P <- kronecker(
			.lda_path_penalty_weighted(Tt, lambda_uv, tw, rho_uv, gaps),
			diag(R)
		)
		H <- P
		g <- numeric(R * Tt)
		for (t in seq_len(Tt)) {
			block <- ((t - 1L) * R + 1L):(t * R)
			cl <- .lda_cells(mask, W, idx_path, t, by_row)
			if (is.null(cl)) next
			Xt <- matrix(other_cube[cl$idx, , t], ncol = R)
			yt <- if (by_row) target[idx_path, cl$idx, t] else target[cl$idx, idx_path, t]
			wt <- cl$wt
			H[block, block] <- H[block, block] + crossprod(Xt * sqrt(wt))
			g[block] <- g[block] + as.numeric(crossprod(Xt, wt * yt))
		}
		# level prior on every time block plus the numerical floor
		H <- H + diag(level_prec + ridge, R * Tt)
		sol <- .ae_safe_solve(H, g)
		sol[!is.finite(sol)] <- 0
		for (t in seq_len(Tt)) {
			block <- ((t - 1L) * R + 1L):(t * R)
			out[idx_path, , t] <- sol[block]
		}
	}
	out
}

# the residual of the outcome after the regression and additive terms, per period: the target of a
# multiplicative block update
.lda_uv_target <- function(Z, Xb, a_mat, b_mat, Tt = dim(Z)[3L]) {
	target <- array(0, dim = dim(Z))
	for (t in seq_len(Tt)) {
		target[, , t] <- Z[, , t] - Xb[, , t] -
			outer(a_mat[, t], b_mat[, t], "+")
	}
	target
}

# a factor cube times the matrix M in every period, with column names `col_names`
.lda_cube_times <- function(F_cube, M, col_names, Tt) {
	d <- dim(F_cube)
	out <- array(
		0,
		dim = c(d[1L], ncol(M), Tt),
		dimnames = list(
			dimnames(F_cube)[[1L]],
			col_names,
			dimnames(F_cube)[[3L]]
		)
	)
	for (t in seq_len(Tt)) {
		Ft <- matrix(F_cube[, , t], nrow = d[1L], ncol = d[2L])
		out[, , t] <- Ft %*% M
	}
	out
}

# both sides of a directed or bipartite dynamic multiplicative block (cells observed where `mask`),
# sender paths first, each given the other side's latest paths; a bipartite block's design is the other side's paths times its
# core G (G = NULL: the paths themselves)
.lda_update_uv_sides <- function(
	target,
	mask,
	U_cube,
	V_cube,
	G,
	W,
	lambda_uv,
	rho_uv,
	transition_u,
	transition_v,
	level_prec,
	ridge,
	gaps
) {
	Tt <- dim(target)[3L]
	udn <- dimnames(U_cube)
	vdn <- dimnames(V_cube)
	V_eff <- if (is.null(G)) V_cube else .lda_cube_times(V_cube, t(G), dimnames(U_cube)[[2L]], Tt)
	U_cube <- .lda_update_uv_path_block(
		target,
		mask,
		W,
		V_eff,
		margin = "row",
		lambda_uv = lambda_uv,
		rho_uv = rho_uv,
		transition_weights = transition_u,
		level_prec = level_prec,
		ridge = ridge,
		gaps = gaps
	)
	dimnames(U_cube) <- udn
	U_eff <- if (is.null(G)) U_cube else .lda_cube_times(U_cube, G, dimnames(V_cube)[[2L]], Tt)
	V_cube <- .lda_update_uv_path_block(
		target,
		mask,
		W,
		U_eff,
		margin = "col",
		lambda_uv = lambda_uv,
		rho_uv = rho_uv,
		transition_weights = transition_v,
		level_prec = level_prec,
		ridge = ridge,
		gaps = gaps
	)
	dimnames(V_cube) <- vdn
	list(U = U_cube, V = V_cube)
}

# sign pattern s of a symmetric factor pair, read off the incoming cubes:
# v = u s, so sum_it u_itr v_itr carries the sign of s_r
.lda_symmetric_signs <- function(U_cube, V_cube) {
	R <- dim(U_cube)[2L]
	if (R == 0L) return(numeric(0))
	vapply(seq_len(R), function(r) {
		cs <- sum(U_cube[, r, ] * V_cube[, r, ], na.rm = TRUE)
		if (!is.finite(cs) || cs >= 0) 1 else -1
	}, numeric(1))
}

# symmetric dynamic multiplicative block: o_t = u_t s u_t' with s = diag(+/-1),
# so actor i enters both its row and column residuals. actors are swept in
# sequence, each solve the exact minimiser in that actor's whole path given the
# others, which keeps the sweep monotone
.lda_update_dynamic_uv_symmetric <- function(
	Z,
	W,
	Xb,
	a_mat,
	b_mat,
	U_cube,
	V_cube,
	lambda_uv,
	rho_uv,
	transition_u = NULL,
	transition_v = NULL,
	ridge = 1e-6,
	level_prec = 0,
	gaps = NULL
) {
	udn <- dimnames(U_cube)
	vdn <- dimnames(V_cube)
	d <- dim(U_cube)
	n <- d[1L]
	R <- d[2L]
	Tt <- d[3L]
	sgn <- .lda_symmetric_signs(U_cube, V_cube)
	U <- U_cube
	if (R > 0L && n > 1L) {
		target <- .lda_uv_target(Z, Xb, a_mat, b_mat, Tt)
		obs <- is.finite(Z) & is.finite(W) & W > 0
		Wz <- W
		Wz[!obs] <- 0
		Tz <- target
		Tz[!obs] <- 0
		for (i in seq_len(n)) {
			others <- seq_len(n)[-i]
			tw_u <- if (is.null(transition_u)) rep(1, Tt) else transition_u[i, ]
			tw_v <- if (is.null(transition_v)) rep(1, Tt) else transition_v[i, ]
			# both factors carry the same path, so both smoothness penalties and both
			# level priors act on it
			P <- kronecker(
				.lda_path_penalty_weighted(Tt, lambda_uv, tw_u, rho_uv, gaps) +
					.lda_path_penalty_weighted(Tt, lambda_uv, tw_v, rho_uv, gaps),
				diag(R)
			)
			H <- P + diag(2 * level_prec + ridge, R * Tt)
			g <- numeric(R * Tt)
			for (t in seq_len(Tt)) {
				block <- ((t - 1L) * R + 1L):(t * R)
				Xt <- matrix(U[others, , t], ncol = R)
				Xt <- sweep(Xt, 2, sgn, "*")
				w_row <- Wz[i, others, t]
				w_col <- Wz[others, i, t]
				y_row <- Tz[i, others, t]
				y_col <- Tz[others, i, t]
				w_tot <- w_row + w_col
				if (!any(w_tot > 0)) next
				H[block, block] <- H[block, block] +
					crossprod(Xt * sqrt(w_tot))
				g[block] <- g[block] +
					as.numeric(crossprod(Xt, w_row * y_row + w_col * y_col))
			}
			sol <- .ae_safe_solve(H, g)
			sol[!is.finite(sol)] <- 0
			for (t in seq_len(Tt)) {
				U[i, , t] <- sol[((t - 1L) * R + 1L):(t * R)]
			}
		}
	}
	V <- U
	if (R > 0L) for (r in seq_len(R)) V[, r, ] <- U[, r, ] * sgn[r]
	dimnames(U) <- udn
	dimnames(V) <- vdn
	list(U = U, V = V, Oarr = .lda_uv_to_o_array(U, V))
}

.lda_update_dynamic_uv_directed <- function(
	Z,
	W,
	Xb,
	a_mat,
	b_mat,
	U_cube,
	V_cube,
	lambda_uv,
	rho_uv,
	transition_u = NULL,
	transition_v = NULL,
	level_prec = 0,
	ridge = 1e-6,
	gaps = NULL
) {
	target <- .lda_uv_target(Z, Xb, a_mat, b_mat)
	uv <- .lda_update_uv_sides(
		target,
		is.finite(Z),
		U_cube,
		V_cube,
		NULL,
		W,
		lambda_uv,
		rho_uv,
		transition_u,
		transition_v,
		level_prec,
		ridge,
		gaps
	)
	uv <- .lda_align_uv_cube(
		uv$U,
		uv[["V"]],
		weights_u = transition_u,
		weights_v = transition_v
	)
	U_cube <- uv$U
	V_cube <- uv[["V"]]
	Oarr <- .lda_uv_to_o_array(U_cube, V_cube)
	list(U = U_cube, V = V_cube, Oarr = Oarr)
}

.lda_update_dynamic_uv_bip_g <- function(
	Z,
	W,
	Xb,
	a_mat,
	b_mat,
	U_cube,
	V_cube,
	G,
	lambda_uv,
	rho_uv,
	transition_u = NULL,
	transition_v = NULL,
	level_prec = 0,
	ridge = 1e-6,
	gaps = NULL
) {
	target <- .lda_uv_target(Z, Xb, a_mat, b_mat)
	uv <- .lda_update_uv_sides(
		target,
		is.finite(Z),
		U_cube,
		V_cube,
		G,
		W,
		lambda_uv,
		rho_uv,
		transition_u,
		transition_v,
		level_prec,
		ridge,
		gaps
	)
	list(
		U = uv$U,
		V = uv[["V"]],
		G = G,
		Oarr = .lda_uvg_to_o_array(uv$U, uv[["V"]], G)
	)
}

# one side of a static bipartite multiplicative block: each actor's factor row (by_row: a sender's
# row of U, else a receiver's row of V) solved given the other side's factors `other` and the core
# G (one matrix, or one per period)
.lda_bip_g_side <- function(target, mask, W, own, other, G, by_row, ridge, level_prec) {
	dg <- dim(G)
	Rs <- ncol(own)
	RA <- if (by_row) Rs else ncol(other)
	RB <- if (by_row) ncol(other) else Rs
	Tt <- dim(target)[3L]
	for (i in seq_len(nrow(own))) {
		H <- diag(level_prec + ridge, Rs)
		g <- numeric(Rs)
		for (t in seq_len(Tt)) {
			cl <- .lda_cells(mask, W, i, t, by_row)
			if (is.null(cl)) next
			jj <- cl$idx
			wt <- cl$wt
			Gt <- if (length(dg) == 3L) matrix(G[, , t], RA, RB) else G
			Xt <- matrix(0, length(jj), Rs)
			if (by_row) {
				for (m in seq_along(jj)) Xt[m, ] <- as.numeric(other[jj[m], ] %*% t(Gt))
			} else {
				for (m in seq_along(jj)) Xt[m, ] <- as.numeric(other[jj[m], ] %*% Gt)
			}
			Xtw <- Xt * sqrt(wt)
			H <- H + crossprod(Xtw)
			y <- if (by_row) target[i, jj, t] else target[jj, i, t]
			g <- g + as.numeric(crossprod(Xt, wt * y))
		}
		own[i, ] <- .ae_safe_solve(H, g)
	}
	own
}

.lda_update_static_uv_bip_g <- function(
	target,
	mask,
	W,
	U,
	V,
	G,
	ridge = 1e-6,
	level_prec = 0
) {
	udn <- dimnames(U)
	vdn <- dimnames(V)
	U <- .lda_bip_g_side(target, mask, W, U, V, G, by_row = TRUE, ridge = ridge, level_prec = level_prec)
	dimnames(U) <- udn
	V <- .lda_bip_g_side(target, mask, W, V, U, G, by_row = FALSE, ridge = ridge, level_prec = level_prec)
	dimnames(V) <- vdn
	list(
		U = U,
		V = V,
		Oarr = .lda_uvg_to_o_array(U, V, G, Tt = dim(target)[3L])
	)
}

.lda_update_static_g_bip <- function(
	target,
	mask,
	W,
	U,
	V,
	G,
	ridge = 1e-6,
	level_prec = 0
) {
	du <- dim(U)
	dv <- dim(V)
	RA <- if (length(du) == 3L) du[2L] else ncol(U)
	RB <- if (length(dv) == 3L) dv[2L] else ncol(V)
	Tt <- dim(target)[3L]
	p <- RA * RB
	H <- diag(level_prec + ridge, p)
	g <- numeric(p)
	for (t in seq_len(Tt)) {
		Ut <- if (length(du) == 3L) matrix(U[, , t], nrow = du[1L], ncol = RA) else U
		Vt <- if (length(dv) == 3L) matrix(V[, , t], nrow = dv[1L], ncol = RB) else V
		for (i in seq_len(nrow(target))) {
			cl <- .lda_cells(mask, W, i, t, by_row = TRUE)
			if (is.null(cl)) next
			jj <- cl$idx
			wt <- cl$wt
			yt <- target[i, jj, t]
			for (m in seq_along(jj)) {
				x <- as.vector(outer(Ut[i, ], Vt[jj[m], ]))
				H <- H + wt[m] * tcrossprod(x)
				g <- g + wt[m] * x * yt[m]
			}
		}
	}
	out <- matrix(.ae_safe_solve(H, g), RA, RB)
	out[!is.finite(out)] <- 0
	dimnames(out) <- dimnames(G)
	out
}

# the transition weights of one side's t position paths: its actors' presence times the weights of
# its moves
.lda_t_side_transitions <- function(X, presence, rho_uv, lambda_uv) {
	.lda_combine_transition_weights(
		.lda_t_transition_weights(X, rho_uv, lambda_uv),
		.lda_transition_from_presence(presence)
	)
}

# the scales of a bipartite multiplicative term U G V' balanced: U, V and G rescaled (the product
# unchanged) so the three penalties (level prior, and path smoothness of moving positions) are
# equal at their geometric mean; NULL when a penalty is not finite and positive
.lda_balance_bip <- function(U, V, G_static, transition_u, transition_v, prep, dynamic_uv, lambda_uv, rho_uv, level_prec_uv, level_prec_g) {
	penalty_side <- function(cube, transition) {
		value <- level_prec_uv * sum(cube^2)
		if (isTRUE(dynamic_uv) && prep$Tt > 1L) {
			for (i in seq_len(dim(cube)[1L])) {
				P <- .lda_path_penalty_weighted(
					prep$Tt,
					lambda_uv,
					if (is.null(transition)) NULL else transition[i, ],
					rho_uv,
					prep$uv_gaps
				)
				for (r in seq_len(dim(cube)[2L])) value <- value +
					drop(crossprod(cube[i, r, ], P %*% cube[i, r, ]))
			}
		}
		value
	}
	pu <- penalty_side(U, transition_u)
	pv <- penalty_side(V, transition_v)
	pg <- level_prec_g * sum(G_static^2)
	if (!(all(is.finite(c(pu, pv, pg))) && min(pu, pv, pg) > 0)) return(NULL)
	common <- exp(mean(log(c(pu, pv, pg))))
	su <- sqrt(common / pu); sv <- sqrt(common / pv)
	list(U = U * su, V = V * sv, G_static = G_static / (su * sv))
}

# degrees of freedom of the heavy-tailed transition kind
.lda_t_nu <- 4

# arguments the dynamic fast route does not act on are refused before anything is fitted: a bootstrap
# and its settings (its intervals are those of its empirical-Bayes estimator) and multistart (its
# start-sensitivity check is als_stability). `args` are the names given
.lda_refuse_unused <- function(args, call = parent.frame()) {
	boot <- intersect(args, c("bootstrap", "bootstrap_type", "bootstrap_block_length", "bootstrap_seed"))
	if (length(boot)) {
		.lame_abort(c(
			"{.fn lame} with {.code method = \"als\"} and moving terms does not run a bootstrap: {.arg {boot}} {?is/are} not used.",
			"i" = "Drop {.arg {boot}}: this fit's intervals are the Laplace (for a normal panel, exact Gaussian) errors of its empirical-Bayes estimator, which {.fn confint}, {.fn summary} and {.fn vcov} report. For posterior intervals fit with {.code method = \"mcmc\"}."
		), class = c("lame_dynamic_eb_unsupported", "lame_als_unused_argument", "lame_bad_argument"), call = call)
	}
	if ("multistart" %in% args) {
		.lame_abort(c(
			"{.fn lame} with {.code method = \"als\"} and moving terms does not run {.arg multistart}.",
			"i" = "Drop {.arg multistart}; {.arg als_stability} checks the fit's sensitivity to its start on this route."
		), class = c("lame_als_unused_argument", "lame_bad_argument"), call = call)
	}
	invisible(NULL)
}

# the t kind is not fitted on bipartite panels: the interaction matrix carries
# the scale of the positions, so the innovations the weights read stay small and
# the fit is in effect an ar1 fit with a stiffer penalty. lame() and
# lame_dynamic_als() refuse it with this message
.lda_refuse_bipartite_t <- function(caller = c("lame", "lame_dynamic_als")) {
	caller <- .chk_choice(caller)
	head <- if (identical(caller, "lame")) {
		"{.code dynamic_uv_kind = \"t\"} with {.code method = \"als\"} is not available for bipartite networks."
	} else {
		"The fast route of {.fn lame} does not fit {.code dynamic_uv_kind = \"t\"} on bipartite networks."
	}
	.lame_abort(
		c(
			head,
			"i" = "On simulated bipartite t panels its transition weights never marked a transition as heavy (all stayed between 1.2 and 1.5), so it fitted the latent product no differently from the {.val ar1} kind (correlation with the generating product 0.68 against 0.68).",
			"i" = "Use {.code lame(..., dynamic_uv = TRUE, dynamic_uv_kind = \"ar1\")} with {.code method = \"als\"} or {.code method = \"mcmc\"}."
		),
		class = c("lame_dynamic_uv_kind_unsupported", "lame_als_model_argument"),
		call = parent.frame()
	)
}

# squared innovation length per actor and period of a factor path cube
.lda_path_innov_ss <- function(cube, rho) {
	d <- dim(cube)
	if (is.null(d) || length(d) != 3L || d[3L] < 2L) return(NULL)
	innov <- cube[, , -1L, drop = FALSE] -
		rho * cube[, , -d[3L], drop = FALSE]
	rowSums(aperm(innov^2, c(1L, 3L, 2L)), dims = 2L)
}

# the "t" transition kind replaces the Gaussian AR(1) penalty lambda * ss by the
# multivariate-t(nu) penalty
#   ((nu + R) / 2) * log(1 + 2 * lambda * ss / nu),
# which is concave in ss, so its tangent at the current iterate, the weighted
# quadratic
#   lambda * w * ss  with  w = (nu + R) / (nu + 2 * lambda * ss),
# majorises it. holding the weights at the incoming iterate makes the sweep an
# MM step on one fixed objective; the scale is a fixed hyperparameter
.lda_t_transition_weights <- function(cube, rho, lambda, nu = .lda_t_nu) {
	d <- dim(cube)
	dn <- dimnames(cube)
	out <- matrix(
		1,
		d[1L],
		d[3L],
		dimnames = if (!is.null(dn)) list(dn[[1L]], dn[[3L]]) else NULL
	)
	ss <- .lda_path_innov_ss(cube, rho)
	if (is.null(ss)) return(out)
	if (!is.finite(lambda) || lambda <= 0) return(out)
	out[, -1L] <- (nu + d[2L]) / (nu + 2 * lambda * ss)
	out[!is.finite(out) | out <= 0] <- 1
	out
}

# marginal t(nu) transition penalty of one factor path cube, the quantity the
# weighted quadratic majorises
.lda_t_path_penalty <- function(
	cube,
	rho,
	lambda,
	weights = NULL,
	nu = .lda_t_nu
) {
	ss <- .lda_path_innov_ss(cube, rho)
	if (is.null(ss) || !is.finite(lambda) || lambda <= 0) return(0)
	R <- dim(cube)[2L]
	term <- ((nu + R) / 2) * log1p(2 * lambda * ss / nu)
	if (!is.null(weights) && all(dim(weights) == c(nrow(ss), ncol(ss) + 1L))) {
		term <- term * pmax(0, weights[, -1L, drop = FALSE])
	}
	sum(term)
}

# a warm start replaces the internal static seed pass; it must carry the
# static-fit pieces at this problem's dimensions, otherwise the cold start is used
.lda_usable_start <- function(
	start,
	prep,
	R_eff,
	symmetric,
	R_row = R_eff,
	R_col = R_eff
) {
	if (is.null(start)) return(NULL)
	if (!is.list(start)) return(NULL)
	ok_vec <- function(x, n) is.numeric(x) && length(x) == n && all(is.finite(x))
	if (!ok_vec(start$a, prep$nr)) return(NULL)
	if (!ok_vec(start$b, prep$nc)) return(NULL)
	if (!is.numeric(start$coefficients) || is.null(names(start$coefficients))) {
		return(NULL)
	}
	if (R_eff > 0L) {
		ok_mat <- function(x, n, rank) is.matrix(x) && nrow(x) == n &&
			ncol(x) == rank && all(is.finite(x))
		if (!ok_mat(start$U, prep$nr, R_row)) return(NULL)
		if (!(symmetric && is.null(start[["V"]])) &&
				!ok_mat(start[["V"]], prep$nc, R_col)) {
			return(NULL)
		}
	}
	start
}

.lda_fit_surface_delta <- function(base, other) {
	if (is.null(base$EZ) || is.null(other$EZ)) return(NA_real_)
	max(vapply(seq_len(base$n_time), function(t) {
		max(abs(base$EZ[[t]] - other$EZ[[t]]), na.rm = TRUE)
	}, numeric(1)), na.rm = TRUE)
}

.lda_dynamic_stability <- function(
	fit,
	starts = c("quick", "validation"),
	seed = 6886,
	call_args = list()
) {
	starts <- .chk_choice(starts)
	n_start <- if (identical(starts, "quick")) 2L else 4L
	refits <- vector("list", n_start)
	for (s in seq_len(n_start)) {
		args <- call_args
		args$seed <- seed + 1000L + s
		args$verbose <- FALSE
		args$bootstrap <- 0L
		args$stability <- "none"
		args$start_jitter <- 0.05
		args$call <- NULL
		refits[[s]] <- tryCatch(
			# a restart keeps the estimator of the fit it restarts
			.ae_notes_isolated(do.call("lame_dynamic_als", args)),
			error = .lame_halt_through(function(e) {
				.ae_note_fallback("stability_restart")
				e
			})
		)
	}
	ok <- vapply(refits, function(x) inherits(x, "lame_dynamic_als"), logical(1))
	valid <- refits[ok]
	surface_delta <- if (length(valid) > 0L) {
		vapply(valid, function(x) .lda_fit_surface_delta(fit, x), numeric(1))
	} else numeric(0)
	coef_delta <- if (length(valid) > 0L) {
		vapply(
			valid,
			function(x) max(abs(x$coef_path - fit$coef_path), na.rm = TRUE),
			numeric(1)
		)
	} else numeric(0)
	list(
		preset = starts,
		n_start = n_start,
		n_success = sum(ok),
		converged = vapply(valid, function(x) isTRUE(x$converged), logical(1)),
		max_surface_delta = if (length(surface_delta)) max(surface_delta, na.rm = TRUE) else NA_real_,
		max_coef_delta = if (length(coef_delta)) max(coef_delta, na.rm = TRUE) else NA_real_,
		refits = valid,
		failures = refits[!ok]
	)
}

.lda_eta <- function(
	prep,
	coef_path,
	a_mat,
	b_mat,
	Oarr,
	symmetric = FALSE,
	beta_dyn = NULL
) {
	Xb <- .lda_xbeta_array(
		prep,
		coef_path,
		symmetric = symmetric,
		beta_dyn = beta_dyn
	)
	E <- vector("list", prep$Tt)
	for (t in seq_len(prep$Tt)) {
		E[[t]] <- Xb[, , t] + outer(a_mat[, t], b_mat[, t], "+") +
			.lda_o_slice(Oarr, t)
	}
	E
}

.lda_objective <- function(
	Z,
	W,
	prep,
	coef_path,
	a_mat,
	b_mat,
	Oarr,
	beta_dyn,
	lambda_beta,
	beta_kind,
	rho_beta,
	dynamic_ab,
	lambda_ab,
	rho_ab,
	transition_a = NULL,
	transition_b = NULL,
	symmetric = FALSE,
	dynamic_uv = FALSE,
	U = NULL,
	V = NULL,
	lambda_uv = 0,
	rho_uv = 1,
	transition_u = NULL,
	transition_v = NULL,
	dynamic_uv_kind = "ar1",
	G_static = NULL,
	level_prec_uv = 0,
	level_prec_g = 0,
	level_prec_ab = 0,
	L = NULL
) {
	E <- .lda_eta(
		prep,
		coef_path,
		a_mat,
		b_mat,
		Oarr,
		symmetric = symmetric,
		beta_dyn = beta_dyn
	)
	sse <- 0
	for (t in seq_len(prep$Tt)) {
		ok <- is.finite(Z[, , t])
		r <- Z[, , t] - E[[t]]
		sse <- sse + sum(W[, , t][ok] * r[ok]^2)
	}
	pen_ab <- 0
	if (isTRUE(dynamic_ab) && lambda_ab > 0 && prep$Tt > 1L) {
		pen_ab <- .fast_path_pen(pen_ab, a_mat, transition_a, rho_ab, lambda_ab, prep$Tt, prep$ab_gaps)
		if (!isTRUE(symmetric)) {
			pen_ab <- .fast_path_pen(pen_ab, b_mat, transition_b, rho_ab, lambda_ab, prep$Tt, prep$ab_gaps)
		}
	}
	pen_beta <- 0
	if (isTRUE(beta_dyn$any) && lambda_beta > 0) {
		for (k in which(beta_dyn$mask)) {
			P <- .lda_beta_path_penalty(
				prep$Tt,
				lambda_beta * .lda_beta_ms(beta_dyn, k),
				beta_kind,
				.lda_beta_rho(beta_dyn, k, rho_beta),
				prep$beta_gaps
			)
			pen_beta <- pen_beta + as.numeric(t(coef_path[k, ]) %*% P %*% coef_path[k, ])
		}
	}
	pen_uv <- 0
	if (isTRUE(dynamic_uv) && identical(dynamic_uv_kind, "t") &&
			lambda_uv > 0 && prep$Tt > 1L &&
			!is.null(U) && !is.null(V) && length(dim(U)) == 3L) {
		# the heavy-tailed kind carries its own marginal penalty; of the majoriser's
		# weights in transition_u / transition_v only the presence part belongs here
		pres_u <- .lda_transition_from_presence(prep$row_presence)
		pres_v <- .lda_transition_from_presence(prep$col_presence)
		pen_uv <- .lda_t_path_penalty(U, rho_uv, lambda_uv, pres_u) +
			.lda_t_path_penalty(V, rho_uv, lambda_uv, pres_v)
	} else if (isTRUE(dynamic_uv) && lambda_uv > 0 && prep$Tt > 1L &&
			!is.null(U) && !is.null(V) && length(dim(U)) == 3L) {
		# with unequal time gaps each transition's innovation is in units of a unit gap's
		pen_uv <- .fast_path_pen(pen_uv, U, transition_u, rho_uv, lambda_uv, prep$Tt, prep$uv_gaps)
		pen_uv <- .fast_path_pen(pen_uv, V, transition_v, rho_uv, lambda_uv, prep$Tt, prep$uv_gaps)
	}
	# fixed-precision marginal level prior on the multiplicative terms, matching
	# the diag(level_prec) of the factor block solves
	pen_level <- 0
	if (level_prec_ab > 0) {
		pen_level <- pen_level + level_prec_ab * (sum(a_mat^2, na.rm = TRUE) +
				if (is.null(b_mat) || isTRUE(symmetric)) 0 else sum(b_mat^2, na.rm = TRUE))
	}
	if (level_prec_uv > 0 && !is.null(U) && !is.null(V)) {
		if (isTRUE(symmetric) && !is.null(L) && length(dim(U)) == 2L) {
			# static eigenmodel U diag(L) U' has the factor U |L|^(1/2) twice (U orthonormal): 2 sum |L|
			pen_level <- pen_level + level_prec_uv * 2 * sum(abs(L))
		} else {
			pen_level <- pen_level + level_prec_uv * (sum(U^2) + sum(V^2))
		}
	}
	if (level_prec_g > 0 && !is.null(G_static)) {
		pen_level <- pen_level + level_prec_g * sum(G_static^2)
	}
	sse + pen_ab + pen_beta + pen_uv + pen_level
}

# deviance of a non-normal fit on the data scale plus the penalty terms the
# block updates minimize; the outer IRLS gate accepts a reweighted iterate only
# when this falls, which keeps sparse panels from running away under
# near-separation
.lda_penalized_deviance <- function(prep, family, link, eta_list, pen) {
	eta <- .lda_eta_array(eta_list)
	y <- prep$Yarr
	dev <- .ae_irls_deviance(y, eta, family, link)
	dev + pen
}

.lda_default_lambdas <- function(prep, lambda_ab, lambda_beta, lambda_uv) {
	mask <- is.finite(prep$Yarr)
	row_deg <- numeric(0)
	for (t in seq_len(prep$Tt)) {
		row_deg <- c(row_deg, rowSums(mask[, , t]), colSums(mask[, , t]))
	}
	deg_pos <- row_deg[row_deg > 0]
	deg_med <- if (length(deg_pos) > 0L) stats::median(deg_pos, na.rm = TRUE) else 1
	if (is.null(lambda_ab)) {
		lambda_ab <- max(1, deg_med / 4)
	}
	if (is.null(lambda_beta)) {
		nobs_t <- vapply(seq_len(prep$Tt), function(t) sum(mask[, , t]), numeric(1))
		nobs_pos <- nobs_t[nobs_t > 0]
		nobs_med <- if (length(nobs_pos) > 0L) stats::median(nobs_pos, na.rm = TRUE) else 1
		lambda_beta <- max(1, sqrt(nobs_med))
	}
	if (is.null(lambda_uv)) {
		lambda_uv <- max(1, deg_med / 4)
	}
	list(ab = lambda_ab, beta = lambda_beta, uv = lambda_uv)
}

.lda_decompose_margin_node_paths <- function(
	coef_path,
	e_mat,
	W,
	active,
	time_names,
	intercept_multiplier = 1,
	W_arr = NULL,
	presence = NULL
) {
	if (is.null(W) || ncol(W) == 0L) {
		return(list(
			coef_path = coef_path,
			e_mat = e_mat,
			beta_names = character(0)
		))
	}
	Tt <- ncol(e_mat)
	n_actor <- nrow(e_mat)
	node_names <- colnames(W)
	dynamic_names <- intersect(node_names, rownames(coef_path))
	static_names <- setdiff(node_names, dynamic_names)
	beta_names <- character(0)

	if (length(dynamic_names) > 0L) {
		for (t in seq_len(Tt)) {
			W_t <- if (!is.null(W_arr)) {
				tmp <- W_arr[, , t, drop = FALSE]
				tmp <- matrix(
					tmp,
					nrow = dim(W_arr)[1L],
					ncol = dim(W_arr)[2L]
				)
				dimnames(tmp) <- list(NULL, dimnames(W_arr)[[2L]])
				tmp
			} else W
			W_dyn <- W_t[, dynamic_names, drop = FALSE]
			active_t <- if (is.matrix(active) && ncol(active) >= t) {
				as.numeric(active[, t])
			} else active
			dec <- .ae_decompose(e_mat[, t], W_dyn, active_t)
			e_mat[, t] <- dec$resid
			coef_path[1L, t] <- coef_path[1L, t] +
				intercept_multiplier * dec$intercept
			coef_path[names(dec$beta), t] <-
				coef_path[names(dec$beta), t] + dec$beta
		}
		beta_names <- c(beta_names, dynamic_names)
	}

	if (length(static_names) > 0L) {
		W_static <- W[, static_names, drop = FALSE]
		active_static <- if (is.matrix(active)) {
			as.numeric(rowSums(active) > 0)
		} else active
		dec <- .ae_decompose(
			.lda_presence_row_means(e_mat, presence),
			W_static,
			active_static
		)
		if (length(dec$beta) > 0L) {
			node_level <- as.numeric(dec$intercept + W_static %*% dec$beta)
			e_mat <- e_mat - matrix(node_level, n_actor, Tt)
			coef_path[1L, ] <- coef_path[1L, ] +
				intercept_multiplier * dec$intercept
			node_path <- matrix(
				rep(dec$beta, Tt),
				nrow = length(dec$beta),
				dimnames = list(names(dec$beta), time_names)
			)
			coef_path <- rbind(coef_path, node_path)
			beta_names <- c(beta_names, names(dec$beta))
		}
	}

	list(
		coef_path = coef_path,
		e_mat = e_mat,
		beta_names = unique(beta_names)
	)
}

.lda_decompose_node_paths <- function(prep, symmetric, coef_path, a_mat, b_mat) {
	has_node <- !is.null(prep$W_row) || !is.null(prep$W_col)
	if (!isTRUE(has_node)) {
		return(list(
			coef_path = coef_path,
			a_mat = a_mat,
			b_mat = b_mat,
			beta_names = character(0)
		))
	}
	# the penalised fit runs only as the warm start of a directed sampler (lame()), so each margin is
	# decomposed on its own
	Tt <- prep$Tt
	obs_row_time <- matrix(FALSE, prep$nr, Tt)
	obs_col_time <- matrix(FALSE, prep$nc, Tt)
	for (t in seq_len(Tt)) {
		yt <- prep$Yarr[, , t]
		obs_row_time[, t] <- rowSums(!is.na(yt)) > 0
		obs_col_time[, t] <- colSums(!is.na(yt)) > 0
	}
	dimnames(obs_row_time) <- list(prep$row_names, prep$time_names)
	dimnames(obs_col_time) <- list(prep$col_names, prep$time_names)
	active_row_time <- obs_row_time
	active_col_time <- obs_col_time

	dec_r <- .lda_decompose_margin_node_paths(
		coef_path,
		a_mat,
		prep$W_row,
		active_row_time,
		prep$time_names,
		W_arr = prep$W_row_arr,
		presence = prep$row_presence
	)
	coef_path <- dec_r$coef_path
	a_mat <- dec_r$e_mat
	dec_c <- .lda_decompose_margin_node_paths(
		coef_path,
		b_mat,
		prep$W_col,
		active_col_time,
		prep$time_names,
		W_arr = prep$W_col_arr,
		presence = prep$col_presence
	)
	coef_path <- dec_c$coef_path
	b_mat <- dec_c$e_mat
	list(
		coef_path = coef_path,
		a_mat = a_mat,
		b_mat = b_mat,
		beta_names = unique(c(dec_r$beta_names, dec_c$beta_names))
	)
}

# innovation scale implied by fitted AR(1) paths: the sd of x_t - rho x_{t-1}
# pooled over every series. the penalty shrinks the paths, so this is a starting
# value for the MCMC rather than an estimate. only objects whose last dimension
# is `periods` are differenced
.lda_innov_sd <- function(paths, rho, periods, gaps = NULL) {
	if (!is.list(paths)) paths <- list(paths)
	innov <- numeric(0)
	for (path in paths) {
		if (is.null(path)) next
		d <- dim(path)
		if (is.null(d) || periods < 2L || d[length(d)] != periods) next
		M <- if (length(d) == 3L) matrix(path, ncol = d[3L]) else path
		innov <- c(innov, as.numeric(if (is.null(gaps)) {
			M[, -1L, drop = FALSE] -
				rho * M[, -ncol(M), drop = FALSE]
		} else .lda_gap_innov(M, rho, gaps)))
	}
	innov <- innov[is.finite(innov)]
	if (length(innov) < 2L) return(NULL)
	out <- stats::sd(innov)
	if (!is.finite(out) || out <= 0) return(NULL)
	out
}

.lda_as_fit <- function(
	prep,
	family,
	mode,
	symmetric,
	R,
	R_row,
	R_col,
	call,
	coef_path,
	beta_dyn,
	dynamic_beta_kind,
	a_mat,
	b_mat,
	Omat,
	Oarr,
	U,
	V,
	L,
	G_static,
	objective_trace,
	converged,
	iterations,
	lambda_ab,
	lambda_beta,
	lambda_uv,
	rho_ab,
	rho_beta,
	rho_uv,
	dynamic_ab,
	dynamic_uv,
	dynamic_uv_kind,
	lowrank_method,
	link = NULL,
	Zwork = NULL,
	obs_weights = NULL,
	irls_trace = NULL,
	stability = NULL,
	transition_u = NULL,
	transition_v = NULL,
	convergence_trace = NULL,
	tol = NULL,
	reweight_steps = NULL
) {
	# the level precision and the position ridge of a normal response carry the unit of its rows, as in the fit
	uv_unit_f <- if (!identical(family, "normal")) 1 else if (prep$bip) .lame_unit_var(prep$Yarr, family) else .lame_unit_sd(prep$Yarr, family)
	nr <- prep$nr
	nc <- prep$nc
	Tt <- prep$Tt
	if (is.null(Oarr)) Oarr <- .lda_o_array(Omat, Tt)
	os <- .lda_objective_summary(objective_trace, reweight_steps, family, irls_trace)
	objective_increases <- os$objective_increases
	max_objective_increase <- os$max_objective_increase
	objective_label <- os$objective_label
	pdev_trace <- os$pdev_trace
	reported_objective <- os$reported_objective
	reported_label <- os$reported_label
	descent_history <- os$descent_history
	rm(os)
	Omat_store <- if (isTRUE(dynamic_uv)) {
		rowMeans(Oarr, dims = 2L)
	} else Omat
	dec <- .lda_decompose_node_paths(prep, symmetric, coef_path, a_mat, b_mat)
	coef_path <- dec$coef_path
	a_mat <- dec$a_mat
	b_mat <- dec$b_mat
	EZ <- .lda_eta(
		prep,
		coef_path,
		a_mat,
		b_mat,
		Oarr,
		symmetric = symmetric,
		beta_dyn = beta_dyn
	)
	cells <- .lda_fit_cells(prep, EZ, family, link, Zwork, obs_weights)
	EZ <- cells$EZ
	fitted_list <- cells$fitted_list
	resid_list <- cells$resid_list
	ve_num <- cells$ve_num
	ve_den <- cells$ve_den
	vew_num <- cells$vew_num
	rm(cells)
	ve <- if (ve_den > 0) ve_num / ve_den else NA_real_
	pois_latent_var <- 0
	obs_mask <- is.finite(prep$Yarr)
	# dispersion of the weighted working problem of the additive block: the
	# weighted mean square (quasi-likelihood dispersion), since the IRLS weights
	# carry the heteroskedasticity. df_static counts the static mean-model blocks;
	# path df are added below
	active <- .lda_active_actors(obs_mask)
	df_static <- .ae_df_mean(
		prep$p_dyad,
		sum(active$row),
		sum(active$col),
		max(R, R_row, R_col, 0L),
		symmetric
	)
	if (symmetric) df_static <- 2L * df_static
	# effective df of the penalized paths: each path's df is the trace of its
	# smoother, trace((K + P)^-1 K), K the per-period observation information and
	# P the transition penalty plus the level prior. the per-period identification
	# directions are subtracted on the same effective-period scale: one per margin
	# for the additive effects, and 2r + r^2 (centring and rotation of u_t v_t')
	# for the positions. without a penalty this is the per-period parameter count
	wgt <- .lda_cell_weights(obs_weights, obs_mask)
	df_paths <- 0
	if (isTRUE(dynamic_ab) && Tt > 1L && !isTRUE(beta_dyn$any)) {
		df_paths <- .lda_ab_paths_df(prep, family, symmetric, wgt, obs_mask, lambda_ab, rho_ab)
	}
	# regression paths share information with the additive paths: count their
	# joint constrained smoother in place of the static count
	if (isTRUE(beta_dyn$any)) {
		mean_df <- .lda_joint_mean_df(
			prep,
			names(beta_dyn$mask),
			beta_dyn,
			wgt,
			dynamic_ab,
			lambda_ab,
			rho_ab,
			lambda_beta,
			dynamic_beta_kind,
			rho_beta,
			level_prec_ab = if (!identical(family, "normal") && dynamic_ab) .lda_level_prec else 0,
			symmetric = symmetric
		)
		base_mean_df <- .ae_df_mean(
			prep$p_dyad,
			sum(active$row),
			sum(active$col),
			0L,
			symmetric
		)
		if (symmetric) base_mean_df <- 2 * base_mean_df
		df_paths <- mean_df - base_mean_df
	}
	if (isTRUE(dynamic_uv) && dynamic_uv_kind %in% c("ar1", "t")) {
		df_paths <- .lda_uv_paths_df(
			df_paths,
			prep,
			symmetric,
			U,
			V,
			G_static,
			resid_list,
			obs_mask,
			wgt,
			lambda_uv,
			rho_uv,
			transition_u,
			transition_v,
			identical(dynamic_uv_kind, "t"),
			max(R, R_row, R_col, 0L),
			uv_unit_f
		)
	}
	df_mean <- df_static + df_paths
	ve_noise <- .fast_ve_noise(ve_num, vew_num, ve_den, df_static, !is.null(obs_weights), ve)
	# binary IRLS fits report the latent-scale error variance fixed by the probit
	# identification, as the static ALS route and the MCMC do; the working
	# dispersion is kept as ve_working (R/fast_assemble.R)
	ve_working <- if (!is.null(link)) .fast_ve_working(resid_list, obs_weights, family)
	if (identical(family, "binary") && !is.null(link)) {
		ve <- 1
	} else if (identical(family, "poisson") && identical(link, "log")) {
		# the IRLS fit solves the marginal log mean of the lognormal Poisson model
		# (y ~ Pois(exp(z)), z ~ N(eta, ve)); ve comes from the count overdispersion,
		# and the level moves to the latent scale by subtracting ve / 2
		ve_lat <- .ae_pois_latent_var(prep$Yarr, EZ, obs_mask, df_mean)
		icpt_row <- match("intercept", rownames(coef_path))
		if (is.finite(ve_lat) && !is.na(icpt_row)) {
			ve <- ve_lat
			pois_latent_var <- ve_lat
			coef_path[icpt_row, ] <- coef_path[icpt_row, ] - ve_lat / 2
			for (t in seq_len(Tt)) {
				EZ[[t]] <- EZ[[t]] - ve_lat / 2
				fitted_list[[t]] <- .ae_link_inverse(
					EZ[[t]],
					family,
					link,
					latent_var = ve_lat
				)
				dimnames(fitted_list[[t]]) <- list(prep$row_names, prep$col_names)
			}
		} else if (is.finite(ve_lat)) {
			ve <- ve_lat
		}
	} else {
		# normal family: residual mean square on the df left after the mean model,
		# counting penalized paths by their effective df
		ve <- if (ve_den > 0) ve_num / max(ve_den - df_mean, 1) else ve
	}

	vcs <- .lda_fit_vc(prep, symmetric, a_mat, b_mat, active, obs_mask, obs_weights, ve_noise, dynamic_ab, rho_ab, resid_list, ve)
	a_mat <- vcs$a_mat
	b_mat <- vcs$b_mat
	a_bar <- vcs$a_bar
	b_bar <- vcs$b_bar
	va_raw <- vcs$va_raw
	vb_raw <- vcs$vb_raw
	va_period <- vcs$va_period
	vb_period <- vcs$vb_period
	vc_noise <- vcs$vc_noise
	rho_path <- vcs$rho_path
	VC <- vcs$VC
	rm(vcs)
	# deviance of the reported fit, as the static route defines it (.ae_fit_deviance); the penalised
	# objective the solver lowered is `objective`
	dev_reported <- .ae_fit_deviance(
		prep$Yarr,
		fitted_list,
		resid_list,
		family,
		link,
		eta = EZ,
		latent_var = pois_latent_var
	)

	coef_names <- rownames(coef_path)
	coef_overall <- rowMeans(coef_path)
	names(coef_overall) <- coef_names
	beta_mask <- beta_dyn$mask
	if (length(beta_mask) < length(coef_names)) {
		beta_mask <- c(beta_mask, rep(FALSE, length(coef_names) - length(beta_mask)))
	}
	beta_mask <- beta_mask[seq_along(coef_names)]
	names(beta_mask) <- coef_names
	beta_groups <- beta_dyn$groups
	if (length(beta_groups) < length(coef_names)) {
		beta_groups <- c(
			beta_groups,
			rep("", length(coef_names) - length(beta_groups))
		)
	}
	beta_groups <- beta_groups[seq_along(coef_names)]
	names(beta_groups) <- coef_names
	BETA <- if (isTRUE(beta_dyn$any)) {
		array(
			coef_path,
			dim = c(1L, nrow(coef_path), ncol(coef_path)),
			dimnames = list("point", coef_names, prep$time_names)
		)
	} else {
		matrix(
			coef_path[, 1L],
			nrow = 1L,
			dimnames = list("point", coef_names)
		)
	}

	# the factors with the samplers' names, and on a symmetric fit the diagonal with U L U' the product of
	# each period (the signs of the columns where V carries them, R/fast_assemble.R)
	if (isTRUE(symmetric) && is.null(L) && is.array(U) && is.array(V) && dim(U)[2L] > 0L) {
		L <- .lda_symmetric_signs(array(U, c(dim(U)[1:2], max(1L, dim(U)[3L], na.rm = TRUE))),
			array(V, c(dim(V)[1:2], max(1L, dim(V)[3L], na.rm = TRUE))))
	}
	U <- .lda_uv_named(U, prep$row_names, prep)
	V <- .lda_uv_named(V, prep$col_names, prep)
	if (!is.null(G_static)) dimnames(G_static) <- NULL
	if (is.null(Omat_store) || !length(Omat_store)) Omat_store <- .fast_zero_product(prep$row_names, prep$col_names)
	if (is.null(dimnames(Omat_store))) dimnames(Omat_store) <- list(prep$row_names, prep$col_names)
	beta_block <- .fast_beta_blocks(coef_path, beta_dyn, beta_mask, beta_groups, rho_beta, dynamic_beta_kind, Tt,
		prep$beta_gaps)
	out <- c(
	# model, effects, multiplicative term, fitted values and residuals under the samplers' names (R/fast_assemble.R)
	.fast_fit_shared_fields(call, family, mode, symmetric, R, R_row, R_col, TRUE, prep, a_bar, b_bar,
		if (isTRUE(dynamic_uv)) Oarr else Omat_store, fitted_list, resid_list),
		.lda_path_fields(coef_overall, coef_path, beta_mask, beta_groups, BETA, a_bar, b_bar, a_mat, b_mat), list(
		U = U,
		V = V,
		L = L,
		G = if (prep$bip && R_row > 0L && R_col > 0L) G_static else NULL,
		Omat = Omat_store,
		Oarr = Oarr,
		coefficients = coef_overall,
		VC = VC,
		s2 = ve,
		ve_working = ve_working,
		# additive variances before the level and noise correction, and the mean
		# per-period variance of the fitted paths
		vc_raw = c(va = va_raw, vb = vb_raw),
		vc_period = c(va = va_period, vb = vb_period),
		vc_noise = c(va = vc_noise$va, vb = vc_noise$vb),
		df_mean = df_mean,
		pois_latent_var = if (pois_latent_var > 0) pois_latent_var else NULL,
		EZ = EZ,
		iterations = iterations,
		converged = converged,
		deviance = dev_reported,
		objective = reported_objective,
		objective_label = reported_label,
		# one entry per accepted working problem for the IRLS families, one per block
		# sweep for the normal family; monotone either way
		dev_history = descent_history,
		objective_history = objective_trace,
		penalized_deviance = pdev_trace,
		n_time = Tt,
		dims = list(n_row = nr, n_col = nc, p = length(coef_overall))
	),
	# the data fields of every fast fit (R/fast_assemble.R)
	.fast_fit_data_fields(prep, coef_names[-1L]), list(
		dynamic_uv = isTRUE(dynamic_uv),
		dynamic_uv_kind = if (isTRUE(dynamic_uv)) dynamic_uv_kind else NULL,
		dynamic_ab = isTRUE(dynamic_ab),
		dynamic_beta = isTRUE(beta_dyn$any),
		# the estimator and simulate.ame_als use the pooled VC["rho"]; rho_path is a
		# labelled diagnostic
		dynamic_rho = FALSE,
		rho_path = rho_path,
		residual_rho_path = rho_path,
		rho_path_role = if (is.null(rho_path)) NULL else "residual_diagnostic",
		rho_uv = if (isTRUE(dynamic_uv)) rho_uv else NULL,
		sigma_uv = if (isTRUE(dynamic_uv)) .lda_innov_sd(list(U, V), rho_uv, Tt, prep$uv_gaps) else NULL,
		rho_ab = if (isTRUE(dynamic_ab)) rho_ab else NULL,
		sigma_ab = if (isTRUE(dynamic_ab)) {
			.lda_innov_sd(if (isTRUE(symmetric)) list(a_mat) else list(a_mat, b_mat), rho_ab, Tt, prep$ab_gaps)
		} else NULL,
		# persistence and innovation sd of the moving coefficients, one per coefficient block, as the
		# empirical-Bayes route reports them
		rho_beta = beta_block$rho,
		sigma_beta = beta_block$sigma,
		# long-run means of the ar1 coefficient paths
		mu_beta = if (isTRUE(beta_dyn$any) && any(beta_mask) && identical(dynamic_beta_kind, "ar1") &&
				nrow(coef_path) == length(beta_mask)) {
			rho_all <- if (is.null(beta_dyn$rho_k)) rep(rho_beta, length(beta_mask)) else
				c(beta_dyn$rho_k, rep(rho_beta, length(beta_mask)))[seq_along(beta_mask)]
			k_ar1 <- which(beta_mask & rho_all < 1)
			if (length(k_ar1)) stats::setNames(
				vapply(k_ar1, function(k) .lda_beta_path_mean(coef_path[k, ], "ar1", rho_all[k]), 0),
				rownames(coef_path)[k_ar1]
			)
		} else NULL,
		lambda_u = if (isTRUE(dynamic_uv) && identical(dynamic_uv_kind, "t")) transition_u else NULL,
		lambda_v = if (isTRUE(dynamic_uv) && identical(dynamic_uv_kind, "t")) transition_v else NULL,
		lambda_uv_als = if (isTRUE(dynamic_uv)) lambda_uv else NULL,
		lambda_ab_als = if (isTRUE(dynamic_ab)) lambda_ab else NULL,
		lambda_beta_als = if (isTRUE(beta_dyn$any)) lambda_beta else NULL,
		lowrank_method = lowrank_method,
		non_normal_method = if (identical(family, "normal")) "none" else "irls",
		# the link of the response model ("identity" for a normal fit)
		link = if (identical(family, "normal")) "identity" else link,
		obs_weights = obs_weights,
		irls_trace = irls_trace,
		stability = stability,
		dynamic = list(
			uv = isTRUE(dynamic_uv),
			uv_kind = if (isTRUE(dynamic_uv)) dynamic_uv_kind else NULL,
			ab = isTRUE(dynamic_ab),
			# the law of moving effects: a penalised AR(1) path; NULL when the effects do not move
			ab_kind = if (isTRUE(dynamic_ab)) "ar1_penalty" else NULL,
			beta = isTRUE(beta_dyn$any),
			beta_kind = dynamic_beta_kind,
			snap_model_estimated = FALSE,
			t_model_estimated = isTRUE(dynamic_uv) && identical(dynamic_uv_kind, "t"),
			mode = mode
		),
		diagnostics = list(
			converged = converged,
			objective = objective_trace,
			convergence_trace = convergence_trace,
			objective_label = objective_label,
			# for the IRLS families the trace is comparable only within one working
			# problem, so reweight boundaries are excluded from the increase count
			objective_scope = if (identical(family, "normal")) {
				"whole fit"
			} else {
				"within one IRLS working problem"
			},
			reweight_steps = reweight_steps,
			penalized_deviance = pdev_trace,
			reported_objective = reported_objective,
			reported_objective_label = reported_label,
			objective_increases = objective_increases,
			max_objective_increase = max_objective_increase,
			last_objective_delta = if (length(objective_trace) > 1L) {
				utils::tail(diff(objective_trace), 1L)
			} else NA_real_,
			last_relative_objective_delta = if (length(objective_trace) > 1L) {
				abs(utils::tail(diff(objective_trace), 1L)) /
					max(1, abs(objective_trace[length(objective_trace) - 1L]))
			} else NA_real_,
			max_objective_delta = if (length(objective_trace) > 1L)
				max(abs(diff(objective_trace))) else NA_real_,
			last_max_fitted_delta = if (!is.null(convergence_trace) &&
					nrow(convergence_trace) > 0L) {
				utils::tail(convergence_trace$max_fitted_delta, 1L)
			} else NA_real_,
			last_max_parameter_delta = if (!is.null(convergence_trace) &&
					nrow(convergence_trace) > 0L) {
				utils::tail(convergence_trace$max_parameter_delta, 1L)
			} else NA_real_,
			convergence_tolerance = tol,
			fitted_value_tolerance = if (!is.null(tol)) sqrt(tol) else NA_real_,
			fitted_value_delta_scope = "observed_cells",
			message = if (converged) "Converged" else "Stopped at max_iter before the convergence criteria were reached."
		),
		meta = list(
			sampler = "dynamic_als",
			algorithm = "dynamic penalized least-squares block coordinate descent",
			uncertainty_available = FALSE,
			approximation_note = paste0(
				if (identical(family, "normal")) "Gaussian" else "IRLS",
				" dynamic ALS/MAP point estimate with RW/AR smoothing penalties. ",
				"It provides fitted paths and diagnostics, not posterior draws."
			)
		)
	))
	class(out) <- c("lame_dynamic_als", "lame_als", "ame_als")
	out$intercept_level <- "observed"
	.ae_update_response_rho(out, link)
}

lame_dynamic_als <- function(
	Y,
	Xdyad = NULL,
	Xrow = NULL,
	Xcol = NULL,
	R = 0,
	R_row = NULL,
	R_col = NULL,
	family = "normal",
	mode = c("unipartite", "bipartite"),
	symmetric = FALSE,
	dynamic_ab = FALSE,
	dynamic_uv = FALSE,
	dynamic_uv_kind = c("ar1", "snap", "t"),
	dynamic_beta = FALSE,
	dynamic_beta_kind = c("ar1", "rw1", "rw2", "matern32"),
	prior = list(),
	lambda_ab = NULL,
	lambda_beta = NULL,
	lambda_uv = NULL,
	max_iter = 200,
	tol = 5e-5,
	link = c("probit", "logit"),
	stability = c("none", "quick", "validation"),
	lowrank_method = c("hybrid", "mm", "als"),
	verbose = TRUE,
	seed = 6886,
	bootstrap = 0L,
	bootstrap_type = c("parametric", "block"),
	bootstrap_block_length = 1L,
	call = NULL,
	start = NULL,
	start_jitter = 0,
	bias_correct = NULL,
	rvar = NULL,
	cvar = NULL,
	nvar = NULL,
	dcor = NULL,
	dynamic_beta_pool = NULL,
	beta_kind_intercept = NULL,
	sym_node_legacy = FALSE,
	time_index = NULL,
	...
) {
	# the arguments as given, for update() and lame_resume() (.lame_given_args)
	.lame_call_values <- .lame_given_args(environment())
	# a logical network is read as 0/1, as in ame() and lame()
	if (!missing(Y)) Y <- .lame_logical_numeric(Y)
	# the fingerprint of the data as given, by which update() checks that the saved call still names them
	# (R/update.ame.R)
	# the data arguments are forced once, here: an argument that fails to evaluate stops with its own
	# error and is never forced a second time ("restarting interrupted promise evaluation")
	if (!missing(Y)) force(Y)
	force(Xdyad); force(Xrow); force(Xcol)
	data_print <- .lame_input_fingerprint(Y, Xdyad, Xrow, Xcol)
	notes_top <- .ae_notes_open()
	if (notes_top) on.exit(.ae_notes_close(), add = TRUE)
	lowrank_user <- !missing(lowrank_method)
	mode <- .chk_choice(mode)
	# unnamed actors take the default names before any is left out (R13), and the data's actor grid is
	# kept for unnamed newdata (R14)
	# an actor with no observed cell in any period, once covariate missingness is carried into Y,
	# leaves the fit, its restarts and its refits (R/fast_als_entry.R)
	dropped <- .fast_name_and_drop(Y, Xdyad, Xrow, Xcol, mode, symmetric, longitudinal = TRUE, R)
	Y <- dropped$Y
	Xdyad <- dropped$Xdyad
	Xrow <- dropped$Xrow
	Xcol <- dropped$Xcol
	input_grid <- dropped$input_grid
	dropped_actors <- dropped$dropped
	constant_covariates <- dropped$constant
	rm(dropped)
	# a two-mode network is fitted in its canonical orientation and the fit is returned in the orientation
	# given (R/ame_als_orientation.R): the same call on the transposed data, with the row and column
	# settings exchanged
	if (.ae_orient_decide(Y, mode)) {
		orient <- .ae_orient_data(Y, Xdyad, Xrow, Xcol)
		# the arguments the call gave, at their current values: the defaults stay unset (missing() is read)
		given <- intersect(names(as.list(match.call()))[-1L], setdiff(names(formals(sys.function())), "..."))
		args <- mget(given, environment())
		args$Y <- orient$Y
		args$Xdyad <- orient$Xdyad
		args$Xrow <- orient$Xrow
		args$Xcol <- orient$Xcol
		args[c("R_row", "R_col")] <- list(R_col, R_row)
		args[c("rvar", "cvar")] <- list(cvar, rvar)
		args$mode <- mode
		if ("dynamic_beta" %in% given) args$dynamic_beta <- .ae_orient_dynamic_beta(dynamic_beta, Xdyad, orient$info)
		args$call <- if (is.null(call)) match.call() else call
		shown_old <- .ae_orient_show(orient$info)
		on.exit(.ae_orient_unshow(shown_old), add = TRUE)
		fit <- .ae_orient_held(do.call(lame_dynamic_als, c(args, list(...)), quote = TRUE))
		.ae_orient_unshow(shown_old)
		fit <- .ae_orient_flip(fit, orient$info)
		fit$data_print <- data_print
		return(.ae_with_grid(.lame_with_dropped(.ae_notes_attach(fit, notes_top), dropped_actors, constant_covariates), input_grid))
	}
	dynamic_uv_kind <- .chk_choice(dynamic_uv_kind)
	dynamic_beta_kind <- .chk_choice(dynamic_beta_kind)
	link <- .chk_choice(link)
	stability <- .chk_choice(stability)
	lowrank_method <- .chk_choice(lowrank_method)
	bootstrap_type <- .chk_choice(bootstrap_type)
	# the sampler's switches and `...` (.lda_check_switches())
	dynamic_beta_pool <- .lda_check_switches(rvar, cvar, nvar, dcor, dynamic_beta_pool, list(...))
	# restore the global RNG stream on exit (R/methods_simulate.R); the seed is set where the start jitter draws
	.local_seed(NULL)
	mc <- .lda_check_model(
		family,
		Y,
		Xdyad,
		Xrow,
		Xcol,
		link,
		mode,
		dynamic_uv,
		dynamic_uv_kind,
		dynamic_beta_kind,
		bootstrap,
		bias_correct,
		start_jitter
	)
	family <- mc$family
	link <- mc$link
	bootstrap <- mc$bootstrap

	if (is.null(call)) call <- match.call()
	call_args <- list(
		Y = Y,
		Xdyad = Xdyad,
		Xrow = Xrow,
		Xcol = Xcol,
		R = R,
		R_row = R_row,
		R_col = R_col,
		family = family,
		mode = mode,
		symmetric = symmetric,
		dynamic_ab = dynamic_ab,
		dynamic_uv = dynamic_uv,
		dynamic_uv_kind = dynamic_uv_kind,
		dynamic_beta = dynamic_beta,
		dynamic_beta_kind = dynamic_beta_kind,
		prior = prior,
		lambda_ab = lambda_ab,
		lambda_beta = lambda_beta,
		lambda_uv = lambda_uv,
		max_iter = max_iter,
		tol = tol,
		link = link,
		stability = "none",
		bias_correct = bias_correct,
		rvar = rvar,
		cvar = cvar,
		nvar = nvar,
		dcor = dcor,
		dynamic_beta_pool = dynamic_beta_pool,
		lowrank_method = lowrank_method,
		bootstrap_type = bootstrap_type,
		bootstrap_block_length = bootstrap_block_length,
		call = call
	)
	# kind of the intercept that the dynamic_ab rule adds to ar1 blocks
	if (!is.null(beta_kind_intercept)) call_args$beta_kind_intercept <- beta_kind_intercept
	if (!is.null(time_index)) call_args$time_index <- time_index
	pd <- .lda_prepare_data(
		Y,
		Xdyad,
		Xrow,
		Xcol,
		mode,
		family,
		symmetric,
		sym_node_legacy,
		time_index,
		dynamic_uv,
		dynamic_uv_kind,
		dynamic_ab
	)
	Y <- pd$Y
	prep <- pd$prep
	symmetric <- pd$symmetric
	time_gaps <- pd$time_gaps
	rm(pd)
	rk <- .lda_check_ranks(prep, R, R_row, R_col, dynamic_uv)
	R <- rk$R
	R_row_eff <- rk$R_row_eff
	R_col_eff <- rk$R_col_eff
	R_eff <- rk$R_eff
	if (symmetric && prep$p_dyad > 0L) prep <- .fast_symmetrize_x(prep)
	if (symmetric && lowrank_method != "mm" && R > 0L) {
		# the symmetric eigenmodel takes the majorise-minimise solver silently; only
		# an explicit choice of an unavailable solver warns
		if (isTRUE(lowrank_user)) {
			cli::cli_warn(c(
				"{.arg lowrank_method} = {.val {lowrank_method}} is not available for symmetric models.",
				"i" = "The symmetric eigenmodel uses the majorise-minimise solver."
			))
		}
		lowrank_method <- "mm"
	}
	# stability restarts and bootstrap refits replay call_args, so record the
	# solver this fit used
	call_args$lowrank_method <- lowrank_method

	bs <- .lda_beta_setup(prep, dynamic_beta, family, symmetric)
	full_layout <- bs$full_layout
	dynamic_beta_parse <- bs$dynamic_beta_parse
	coef_names <- bs$coef_names
	beta_dyn <- bs$beta_dyn
	rm(bs)
	# binary, Poisson and normal dynamic fits are empirical-Bayes fits (lame_dynamic_als_eb.R),
	# treating the paths as random to remove the incidental-parameter bias; bias_correct = "none"
	# (the sampler's warm start, lame()) fits the penalised model below, and unsupported
	# specifications are refused by name
	pln_eb <- identical(family, "poisson")
	nrm_eb <- identical(family, "normal")
	if ((identical(family, "binary") || pln_eb || nrm_eb) &&
			is.null(bias_correct) &&
			(isTRUE(dynamic_ab) || isTRUE(beta_dyn$any) || isTRUE(dynamic_uv))) {
		# EB iteration budget of lame(method = "als"), 1000 passes, unless set
		eb_budget <- if (missing(max_iter)) 1000L else max_iter
		fit_eb <- .lda_fit_eb(
			prep,
			family,
			mode,
			symmetric,
			link,
			prior,
			eb_budget,
			tol,
			verbose,
			seed,
			call,
			call_args,
			start,
			start_jitter,
			stability,
			time_gaps,
			R_eff,
			R_row_eff,
			R_col_eff,
			lowrank_user,
			lowrank_method,
			dcor,
			rvar,
			cvar,
			nvar,
			beta_dyn,
			full_layout,
			dynamic_beta_parse,
			dynamic_beta_kind,
			beta_kind_intercept,
			dynamic_beta_pool,
			dynamic_ab,
			dynamic_uv,
			dynamic_uv_kind,
			notes_top
		)
		return(.ae_with_grid(.lame_with_dropped(fit_eb, dropped_actors, constant_covariates), input_grid, prep$cov_na$cells))
	}
	.lda_pen_checks(
		prep,
		symmetric,
		rvar,
		cvar,
		nvar,
		dcor,
		beta_dyn,
		dynamic_beta_pool,
		dynamic_beta_kind,
		beta_kind_intercept,
		dynamic_uv,
		dynamic_uv_kind,
		time_gaps
	)
	if (!isTRUE(dynamic_ab) && !isTRUE(beta_dyn$any) &&
			!isTRUE(dynamic_uv)) {
		# no moving part selected (dynamic_beta = character(0)): the static fit; the user-facing call gives the density warning
		# the static fit of the dyadic correlation asked for (the default of the static route when not given)
		dcor_static <- if (is.null(dcor)) !isTRUE(symmetric) else dcor
		fit <- withCallingHandlers(
			lame_als(
				Y,
				Xdyad = Xdyad,
				Xrow = Xrow,
				Xcol = Xcol,
				R = R_eff,
				family = family,
				mode = mode,
				symmetric = symmetric,
				verbose = verbose,
				seed = seed,
				dcor = dcor_static
			),
			lame_fast_binary_density = function(w) invokeRestart("muffleWarning")
		)
		return(.ae_with_grid(.lame_with_dropped(.ae_notes_attach(fit, notes_top), dropped_actors, constant_covariates), input_grid))
	}
	# a static fit informs from its own preparation, a dynamic one here
	.lame_inform_cov_na(prep$cov_na$n)

	ps <- .lda_pen_settings(
		prep,
		family,
		prior,
		lambda_ab,
		lambda_beta,
		lambda_uv,
		beta_dyn,
		beta_kind_intercept,
		dynamic_beta_kind
	)
	if (verbose) .lda_print_header(prep, R, R_row_eff, R_col_eff, family, link, dynamic_uv, dynamic_ab, ps$beta_dyn)
	# the starting state (R/dynamic_als_start.R), the iteration and the fit object, and the fit's last steps
	s0 <- .lda_start_state(
		start,
		prep,
		Y,
		Xdyad,
		Xrow,
		Xcol,
		R,
		R_eff,
		R_row_eff,
		R_col_eff,
		family,
		mode,
		symmetric,
		dynamic_uv,
		max_iter,
		tol,
		seed,
		call,
		lowrank_method,
		coef_names,
		ps$unit_sd,
		start_jitter
	)
	pf <- .lda_fit_penalised(
		prep,
		family,
		mode,
		link,
		symmetric,
		R,
		R_eff,
		R_row_eff,
		R_col_eff,
		call,
		dynamic_beta_kind,
		dynamic_ab,
		dynamic_uv,
		dynamic_uv_kind,
		lowrank_method,
		max_iter,
		tol,
		verbose,
		ps,
		s0
	)
	.lda_finish_fit(
		pf,
		prep,
		s0$seed_pass,
		max_iter,
		bias_correct,
		call_args,
		seed,
		stability,
		data_print,
		.lame_call_values,
		dcor,
		notes_top,
		dropped_actors,
		constant_covariates,
		input_grid
	)
}

# the iteration of a penalised dynamic fit from its starting state (block coordinate descent, with
# IRLS as an outer loop for the non-normal families, the descent guard and the joint refinements)
# and the fit object of the state it ends on (.lda_as_fit()); also returns what the last steps of the
# fit read (.lda_finish_fit()). ps holds the penalties (.lda_pen_settings()), s0 the starting state
# (.lda_start_state())
.lda_fit_penalised <- function(
	prep,
	family,
	mode,
	link,
	symmetric,
	R,
	R_eff,
	R_row_eff,
	R_col_eff,
	call,
	dynamic_beta_kind,
	dynamic_ab,
	dynamic_uv,
	dynamic_uv_kind,
	lowrank_method,
	max_iter,
	tol,
	verbose,
	ps,
	s0
) {
	# the penalties (.lda_pen_settings()) and the starting state (.lda_start_state())
	unit_sd <- ps$unit_sd
	uv_unit <- ps$uv_unit
	lambda_ab <- ps$lambda_ab
	lambda_beta <- ps$lambda_beta
	lambda_uv <- ps$lambda_uv
	rho_ab <- ps$rho_ab
	rho_beta <- ps$rho_beta
	rho_uv <- ps$rho_uv
	beta_dyn <- ps$beta_dyn
	warm_start_used <- s0$warm_start_used
	coef_path <- s0$coef_path
	a_mat <- s0$a_mat
	b_mat <- s0$b_mat
	Omat <- s0$Omat
	Oarr <- s0$Oarr
	U <- s0$U
	V <- s0[["V"]]
	L <- s0$L
	G_static <- s0$G_static
	rm(ps, s0)
	Z <- if (identical(family, "normal")) prep$Yarr else .ae_working_response(prep$Yarr, family)
	W <- .lda_unit_weights(prep$Yarr)
	if (isTRUE(symmetric)) {
		zw <- .fast_symmetrize_zw(Z, W, prep$Tt)
		Z <- zw$Z
		W <- zw$W
	}
	use_irls <- !identical(family, "normal")
	irls_trace <- numeric(0)
	transition_u <- NULL
	transition_v <- NULL
	transition_a <- .lda_transition_from_presence(prep$row_presence)
	transition_b <- .lda_transition_from_presence(prep$col_presence)
	fit_mask <- is.finite(Z) & is.finite(W) & W > 0
	objective_trace <- numeric(0)
	convergence_trace <- data.frame(
		iter = integer(0),
		objective = numeric(0),
		relative_objective_delta = numeric(0),
		max_fitted_delta = numeric(0),
		max_parameter_delta = numeric(0)
	)
	converged <- FALSE
	old_eta <- NULL
	# fixed marginal level prior on the multiplicative terms (see .lda_level_prec):
	# active for dynamic factor paths, static bipartite factor blocks and the
	# static unipartite low-rank block of the count and binary families
	# (dynamic_als_lowrank_ridge.R); the normal unipartite static block has a
	# minimiser without it
	uv_level_active <- R_eff > 0L && (isTRUE(dynamic_uv) || prep$bip || isTRUE(use_irls))
	g_level_active <- prep$bip && R_eff > 0L
	level_prec_uv <- if (uv_level_active) .lda_level_prec * uv_unit else 0
	level_prec_g <- if (g_level_active) .lda_level_prec else 0
	# under a saturating likelihood an actor-period with no ties has only the
	# smoothness penalty holding its effect finite, so non-normal families add the
	# level prior to the a/b paths too
	level_prec_ab <- if (isTRUE(use_irls) && isTRUE(dynamic_ab)) .lda_level_prec else 0
	# non-normal families run IRLS as an outer loop: the working problem is rebuilt
	# once the block sweeps converge, and a reweighted iterate is kept only if it
	# lowers the penalized deviance. directed count paths damp an overshoot, and an
	# unresolved overshoot restores the best state
	irls_maxit <- as.integer(max_iter)
	# a short inner run per working problem acts as damped IRLS, so the working
	# response is not over-fitted before the next reweight
	irls_inner_cap <- min(40L, as.integer(max_iter))
	# a normal fit's sweep limit is raised once by .ae_budget_factor
	# (ame_als_refusals.R) before the fit is refused; the IRLS limit is on
	# reweighting steps (up to 40 sweeps each) and is not raised
	max_iter_run <- if (isTRUE(use_irls)) as.integer(max_iter) else as.integer(
		min(.Machine$integer.max, .ae_budget_factor * max_iter)
	)
	sweep_budget <- if (isTRUE(use_irls)) irls_inner_cap * irls_maxit else max_iter_run
	stop_reason <- "iteration limit"
	inner_cap_now <- irls_inner_cap
	outer_k <- 1L
	iter_inner <- 0L
	reweight_steps <- integer(0)
	best_state <- NULL
	best_pdev <- Inf
	irls_reweight <- function() {
		eta_start <- .lda_eta(
			prep,
			coef_path,
			a_mat,
			b_mat,
			Oarr,
			symmetric = symmetric,
			beta_dyn = beta_dyn
		)
		work <- .lda_irls_work(
			prep$Yarr,
			.lda_eta_array(eta_start),
			family = family,
			link = link
		)
		Zn <- work$Z
		Wn <- work$W
		if (isTRUE(symmetric)) .fast_symmetrize_zw(Zn, Wn, prep$Tt) else list(Z = Zn, W = Wn)
	}
	snapshot_state <- function() list(
		coef_path = coef_path,
		a_mat = a_mat,
		b_mat = b_mat,
		U = U,
		V = V,
		L = L,
		G_static = G_static,
		Oarr = Oarr,
		Omat = Omat,
		Z = Z,
		W = W
	)
	stationarity_settings <- function() {
		list(
			family = family,
			link = link,
			symmetric = symmetric,
			beta_dyn = beta_dyn,
			lambda_beta = lambda_beta,
			dynamic_beta_kind = dynamic_beta_kind,
			rho_beta = rho_beta,
			dynamic_ab = dynamic_ab,
			lambda_ab = lambda_ab,
			rho_ab = rho_ab,
			level_prec_ab = level_prec_ab,
			dynamic_uv_kind = dynamic_uv_kind,
			lambda_uv = lambda_uv,
			rho_uv = rho_uv,
			level_prec_uv = level_prec_uv,
			level_prec_g = level_prec_g,
			dynamic_uv = dynamic_uv,
			unit = unit_sd
		)
	}
	stationarity_at <- function() {
		.lda_stationarity(prep, snapshot_state(), stationarity_settings(), tol)
	}
	# penalized objective of the current state and working problem, which every
	# block update minimizes in its own parameters
	# the factor transitions at the current positions: from the actors' presence, and for a t path times
	# its weights
	factor_transitions <- function() {
		if (isTRUE(dynamic_uv) && identical(dynamic_uv_kind, "t")) {
			return(list(
				u = .lda_t_side_transitions(U, prep$row_presence, rho_uv, lambda_uv),
				v = .lda_t_side_transitions(V, prep$col_presence, rho_uv, lambda_uv)
			))
		}
		list(u = .lda_transition_from_presence(prep$row_presence), v = .lda_transition_from_presence(prep$col_presence))
	}
	# the static block G of a two-mode fit updated at the current positions, with the O array it gives
	g_step <- function() {
		G <- .lda_update_static_g_bip(
			target_mult,
			is.finite(Z),
			W,
			U,
			V,
			G_static,
			level_prec = level_prec_g
		)
		list(G = G, Oarr = .lda_uvg_to_o_array(
			U,
			V,
			G,
			Tt = prep$Tt,
			time_names = prep$time_names
		))
	}
	objective_now <- function() objective_at(Z, W)
	# the same objective on the cells Z with weights W, with the given factor transitions
	objective_at <- function(Z, W, tu = transition_u, tv = transition_v) {
		.lda_objective(
			Z,
			W,
			prep,
			coef_path,
			a_mat,
			b_mat,
			Oarr,
			beta_dyn,
			lambda_beta,
			dynamic_beta_kind,
			rho_beta,
			dynamic_ab,
			lambda_ab,
			rho_ab,
			transition_a = transition_a,
			transition_b = transition_b,
			symmetric = symmetric,
			dynamic_uv = dynamic_uv,
			U = U,
			V = V,
			lambda_uv = lambda_uv,
			rho_uv = rho_uv,
			transition_u = tu,
			transition_v = tv,
			dynamic_uv_kind = dynamic_uv_kind,
			G_static = G_static,
			level_prec_uv = level_prec_uv,
			level_prec_g = level_prec_g,
			level_prec_ab = level_prec_ab,
			L = L
		)
	}
	restore_state <- function(st) {
		coef_path <<- st$coef_path
		a_mat <<- st$a_mat
		b_mat <<- st$b_mat
		U <<- st$U
		V <<- st[["V"]]
		L <<- st$L
		G_static <<- st$G_static
		Oarr <<- st$Oarr
		Omat <<- st$Omat
		Z <<- st$Z
		W <<- st$W
		invisible(NULL)
	}
	# a block's parameters a fraction f of the way from `from` to `to`, with the
	# derived arrays rebuilt; FALSE when the block is not a vector space (a mix of
	# two rank-R matrices has higher rank)
	blend_block <- function(block, from, to, f) {
		mix <- function(x0, x1) if (is.null(x0) || is.null(x1)) x1 else x0 + f * (x1 - x0)
		if (identical(block, "beta")) {
			coef_path <<- mix(from$coef_path, to$coef_path)
			return(TRUE)
		}
		if (identical(block, "ab")) {
			coef_path <<- mix(from$coef_path, to$coef_path)
			a_mat <<- mix(from$a_mat, to$a_mat)
			b_mat <<- mix(from$b_mat, to$b_mat)
			return(TRUE)
		}
		if (R_eff <= 0L) return(TRUE)
		if (!isTRUE(dynamic_uv) && !prep$bip) return(FALSE)
		U <<- mix(from$U, to$U)
		V <<- mix(from[["V"]], to[["V"]])
		G_static <<- mix(from$G_static, to$G_static)
		Oarr <<- if (prep$bip) {
			.lda_uvg_to_o_array(U, V, G_static, Tt = prep$Tt, time_names = prep$time_names)
		} else {
			.lda_uv_to_o_array(U, V)
		}
		Omat <<- rowMeans(Oarr, dims = 2L)
		L <<- NULL
		TRUE
	}
	# descent guard: each block minimizes the objective exactly, so a sweep that
	# raises it (a ridge fallback, non-finite solve or a rotation that broke the
	# penalty) is undone and redone with every block checked, stepping a block back
	# along its displacement until it stops raising the objective. once needed,
	# the guard stays on for the rest of the fit. its tolerance is relative to
	# |objective| + obj_unit (the response variance for a normal fit, one otherwise)
	obj_unit <- if (identical(family, "normal")) {
		local({
			vy <- stats::var(as.numeric(prep$Yarr[is.finite(prep$Yarr)]))
			if (is.finite(vy) && vy > 0) vy else 1
		})
	} else 1
	guard_on <- FALSE
	guard_log <- list(
		redone = 0L,
		halved = 0L,
		rolled_back = 0L,
		blocks = character(0),
		stalled = FALSE,
		iteration = NA_integer_
	)
	sweep_rollbacks <- 0L
	guarded <- function(block, expr) {
		if (!guard_on) return(eval.parent(substitute(expr)))
		start <- snapshot_state()
		before <- objective_now()
		eval.parent(substitute(expr))
		after <- objective_now()
		slack <- 1e-10 * (abs(before) + obj_unit)
		if (is.finite(after) && after <= before + slack) return(invisible(NULL))
		end <- snapshot_state()
		accepted <- FALSE
		for (k in seq_len(12L)) {
			if (!blend_block(block, start, end, 2^(-k))) break
			trial <- objective_now()
			if (is.finite(trial) && trial <= before + slack) {
				accepted <- TRUE
				break
			}
		}
		if (accepted) {
			guard_log$halved <<- guard_log$halved + 1L
		} else {
			restore_state(start)
			guard_log$rolled_back <<- guard_log$rolled_back + 1L
			sweep_rollbacks <<- sweep_rollbacks + 1L
		}
		guard_log$blocks <<- union(guard_log$blocks, block)
		invisible(NULL)
	}
	# the seeded additive paths enter on the per-period sum-to-zero gauge, so every
	# later iterate is feasible and the constrained solves are descent steps
	if (isTRUE(dynamic_ab) && prep$Tt > 0L) {
		for (t in seq_len(prep$Tt)) {
			a_mat[, t] <- a_mat[, t] - mean(a_mat[, t])
			b_mat[, t] <- b_mat[, t] - mean(b_mat[, t])
		}
		if (isTRUE(symmetric)) b_mat <- a_mat
	}
	# penalized deviance of the starting state, on the reweight gate's scale;
	# seeding the gate with it means a restart can never return a worse state
	penalized_deviance_at <- function() {
		etal <- .lda_eta(
			prep,
			coef_path,
			a_mat,
			b_mat,
			Oarr,
			symmetric = symmetric,
			beta_dyn = beta_dyn
		)
		earr <- .lda_eta_array(etal)
		trans_now <- factor_transitions()
		tu <- trans_now$u
		tv <- trans_now$v
		pen0 <- objective_at(earr, array(1, dim(earr)), tu, tv)
		.lda_penalized_deviance(prep, family, link, etal, pen0)
	}
	# warm restarts keep the supplied state as a candidate; directed count paths
	# also keep their cold seed and damp overshooting IRLS proposals
	count_damping <- identical(family, "poisson") && !prep$bip && !symmetric &&
		isTRUE(dynamic_uv) &&
		identical(dynamic_uv_kind, "ar1")
	line_search_trace <- list()
	if (isTRUE(use_irls) && (isTRUE(warm_start_used) || count_damping)) {
		rw0 <- irls_reweight()
		Z <- rw0$Z
		W <- rw0$W
		start_pdev <- penalized_deviance_at()
		if (is.finite(start_pdev)) {
			best_pdev <- start_pdev
			best_state <- snapshot_state()
			# the start is a candidate the fit can return, so it belongs in the
			# penalized-deviance trace
			irls_trace <- start_pdev
		}
	}
	for (iter in seq_len(sweep_budget)) {
		iter_inner <- iter_inner + 1L
		if (isTRUE(use_irls) && iter == 1L) {
			rw <- irls_reweight()
			Z <- rw$Z
			W <- rw$W
		}
		trans_now <- factor_transitions()
		transition_u <- trans_now$u
		transition_v <- trans_now$v
		coef_old <- coef_path
		a_old <- a_mat
		b_old <- b_mat
		O_old <- Oarr
		G_old <- G_static
		sweep_start <- snapshot_state()
		sweep_rollbacks <- 0L
		# the objective the sweep must not raise: the last sweep's within a working
		# problem, the start's on its first sweep. the fit's first sweep has none, as
		# its start need not be on the gauge of the block solves
		sweep_ref <- if (guard_on || iter == 1L) NA_real_ else if (iter_inner > 1L && length(objective_trace) > 0L) {
			objective_trace[length(objective_trace)]
		} else objective_now()

		guarded("beta", {
			coef_path <- .lda_update_beta_path(
				Z,
				W,
				prep,
				coef_path,
				a_mat,
				b_mat,
				Oarr,
				beta_dyn = beta_dyn,
				lambda_beta = lambda_beta,
				kind = dynamic_beta_kind,
				rho_beta = rho_beta,
				symmetric = symmetric
			)
		})
		Xb <- .lda_xbeta_array(
			prep,
			coef_path,
			symmetric = symmetric,
			beta_dyn = beta_dyn
		)
		guarded("ab", {
			if (isTRUE(dynamic_ab)) {
				ab <- if (isTRUE(symmetric)) {
					.lda_update_dynamic_ab_symmetric(
						Z,
						W,
						Xb,
						Oarr,
						a_mat,
						lambda_ab = lambda_ab,
						rho_ab = rho_ab,
						kind = "ar1",
						transition_a = transition_a,
						level_prec = level_prec_ab,
						gaps = prep$ab_gaps
					)
				} else {
					.lda_update_dynamic_ab(
						Z,
						W,
						Xb,
						Oarr,
						a_mat,
						b_mat,
						lambda_ab = lambda_ab,
						rho_ab = rho_ab,
						kind = "ar1",
						transition_a = transition_a,
						transition_b = transition_b,
						level_prec = level_prec_ab,
						gaps = prep$ab_gaps
					)
				}
				a_mat <- ab$a
				b_mat <- ab$b
			} else {
				ab <- if (isTRUE(beta_dyn$mask["intercept"]) ||
						!"intercept" %in% rownames(coef_path)) {
					.lda_update_static_ab_centered(Z, W, Xb, Oarr, symmetric)
				} else {
					.lda_update_static_ab(Z, W, Xb, Oarr, symmetric)
				}
				a_mat <- ab$a
				b_mat <- ab$b
				# the additive block centres itself; carrying the removed level into the
				# intercept keeps the fitted values and the objective unchanged
				if (is.finite(ab$level) && ab$level != 0 &&
						"intercept" %in% rownames(coef_path)) {
					coef_path["intercept", ] <- coef_path["intercept", ] + ab$level
					Xb <- Xb + ab$level
				}
			}
		})
		if (guard_on) Xb <- .lda_xbeta_array(
			prep,
			coef_path,
			symmetric = symmetric,
			beta_dyn = beta_dyn
		)
		target_mult <- array(0, dim = dim(Z))
		for (t in seq_len(prep$Tt)) {
			target_mult[, , t] <- Z[, , t] - Xb[, , t] -
				outer(a_mat[, t], b_mat[, t], "+")
		}
		guarded("mult", {
			if (isTRUE(dynamic_uv)) {
				if (prep$bip) {
					uv <- .lda_update_dynamic_uv_bip_g(
						Z,
						W,
						Xb,
						a_mat,
						b_mat,
						U,
						V,
						G_static,
						lambda_uv = lambda_uv,
						rho_uv = rho_uv,
						transition_u = transition_u,
						transition_v = transition_v,
						level_prec = level_prec_uv,
						ridge = 1e-6 * uv_unit,
						gaps = prep$uv_gaps
					)
					U <- uv$U
					V <- uv[["V"]]
					gstep_now <- g_step()
					G_static <- gstep_now$G
					Oarr <- gstep_now$Oarr
				} else {
					# a one-mode path: the symmetric or the directed update, with the same arguments
					update_uv <- if (isTRUE(symmetric)) .lda_update_dynamic_uv_symmetric else .lda_update_dynamic_uv_directed
					uv <- update_uv(
						Z,
						W,
						Xb,
						a_mat,
						b_mat,
						U,
						V,
						lambda_uv = lambda_uv,
						rho_uv = rho_uv,
						transition_u = transition_u,
						transition_v = transition_v,
						level_prec = level_prec_uv,
						ridge = 1e-6 * uv_unit,
						gaps = prep$uv_gaps
					)
					U <- uv$U
					V <- uv[["V"]]
					Oarr <- uv$Oarr
				}
				Omat <- rowMeans(Oarr, dims = 2L)
				L <- NULL
			} else if (R_eff > 0L) {
				if (prep$bip) {
					lr <- .lda_update_static_uv_bip_g(
						target_mult,
						is.finite(Z),
						W,
						U,
						V,
						G_static,
						level_prec = level_prec_uv,
						ridge = 1e-6 * uv_unit
					)
					U <- lr$U
					V <- lr[["V"]]
					gstep_now <- g_step()
					G_static <- gstep_now$G
					Oarr <- gstep_now$Oarr
					Omat <- rowMeans(Oarr, dims = 2L)
					L <- NULL
				} else {
					lr <- .lda_update_static_lowrank(
						Z,
						W,
						Xb,
						a_mat,
						b_mat,
						Omat,
						R,
						symmetric = symmetric,
						lowrank_method = lowrank_method,
						ridge = level_prec_uv,
						rel = identical(family, "normal")
					)
					Omat <- lr$Omat
					U <- lr$U
					V <- lr[["V"]]
					L <- lr$L
					Oarr <- .lda_o_array(Omat, prep$Tt)
				}
			}

			if (prep$bip && R_eff > 0L) {
				bal <- .lda_balance_bip(U, V, G_static, transition_u, transition_v, prep, dynamic_uv, lambda_uv, rho_uv, level_prec_uv, level_prec_g)
				if (!is.null(bal)) {
					U <- bal$U; V <- bal[["V"]]; G_static <- bal$G_static
					Oarr <- .lda_uvg_to_o_array(
						U,
						V,
						G_static,
						Tt = prep$Tt,
						time_names = prep$time_names
					)
					Omat <- rowMeans(Oarr, dims = 2L)
				}
			}
		})

		obj <- objective_now()
		if (!guard_on && (!is.finite(obj) ||
				(is.finite(sweep_ref) && obj > sweep_ref + 1e-10 * (abs(sweep_ref) + obj_unit)))) {
			# a block raised the objective: undo the sweep and redo it with every block checked
			restore_state(sweep_start)
			guard_on <- TRUE
			guard_log$redone <- guard_log$redone + 1L
			if (is.na(guard_log$iteration)) guard_log$iteration <- as.integer(iter)
			iter_inner <- iter_inner - 1L
			next
		}
		objective_trace <- c(objective_trace, obj)
		eta_now <- .lda_eta(
			prep,
			coef_path,
			a_mat,
			b_mat,
			Oarr,
			symmetric = symmetric,
			beta_dyn = beta_dyn
		)
		max_eta_delta <- if (is.null(old_eta)) Inf else {
			max(vapply(seq_len(prep$Tt), function(t) {
				ok <- fit_mask[, , t]
				if (!any(ok)) return(0)
				max(abs(eta_now[[t]][ok] - old_eta[[t]][ok]), na.rm = TRUE)
			}, numeric(1)))
		}
		old_eta <- eta_now
		rel_obj <- NA_real_
		param_delta <- NA_real_
		if (length(objective_trace) > 1L) {
			prev_obj <- objective_trace[length(objective_trace) - 1L]
			rel_obj <- abs(prev_obj - obj) / max(obj_unit, abs(prev_obj))
			param_delta <- max(
				.lda_max_abs(coef_path - coef_old),
				.lda_max_abs(a_mat - a_old),
				.lda_max_abs(b_mat - b_old),
				.lda_max_abs(Oarr - O_old),
				if (!is.null(G_static) && !is.null(G_old))
					.lda_max_abs(G_static - G_old) else 0
			)
		}
		convergence_trace <- rbind(
			convergence_trace,
			data.frame(
				iter = iter,
				objective = obj,
				relative_objective_delta = rel_obj,
				max_fitted_delta = max_eta_delta,
				max_parameter_delta = param_delta
			)
		)
		# the relative objective change is only meaningful within one working problem
		if (iter_inner <= 1L) rel_obj <- NA_real_
		inner_conv <- iter_inner > 1L && is.finite(rel_obj) && rel_obj < tol &&
			is.finite(max_eta_delta) && max_eta_delta < sqrt(tol) * sqrt(obj_unit)
		# a guarded sweep in which no block could lower the objective has stalled
		stalled <- guard_on && sweep_rollbacks > 0L && is.finite(rel_obj) && rel_obj < tol
		if (!isTRUE(use_irls)) {
			if (inner_conv && isTRUE(stationarity_at()$pass)) {
				converged <- TRUE
				break
			}
			if (stalled) {
				converged <- isTRUE(stationarity_at()$pass)
				guard_log$stalled <- !converged
				break
			}
			next
		}
		if (inner_conv || iter_inner >= inner_cap_now || stalled) {
			eta_now_list <- .lda_eta(
				prep,
				coef_path,
				a_mat,
				b_mat,
				Oarr,
				symmetric = symmetric,
				beta_dyn = beta_dyn
			)
			eta_arr <- .lda_eta_array(eta_now_list)
			pen <- objective_at(eta_arr, array(1, dim(eta_arr)))
			pdev <- .lda_penalized_deviance(prep, family, link, eta_now_list, pen)
			if (count_damping && !is.null(best_state) &&
					(!is.finite(pdev) || pdev > best_pdev)) {
				proposal <- snapshot_state()
				proposal_value <- pdev
				accepted_fraction <- 0
				for (half in seq_len(30L)) {
					fraction <- 2^(-half)
					coef_path <- best_state$coef_path + fraction *
						(proposal$coef_path - best_state$coef_path)
					a_mat <- best_state$a_mat + fraction * (proposal$a_mat - best_state$a_mat)
					b_mat <- best_state$b_mat + fraction * (proposal$b_mat - best_state$b_mat)
					U <- best_state$U + fraction * (proposal$U - best_state$U)
					V <- best_state$V + fraction * (proposal$V - best_state$V)
					Oarr <- .lda_uv_to_o_array(U, V)
					Omat <- rowMeans(Oarr, dims = 2L)
					trial_value <- penalized_deviance_at()
					if (is.finite(trial_value) && trial_value <= best_pdev) {
						pdev <- trial_value
						accepted_fraction <- fraction
						break
					}
				}
				if (accepted_fraction == 0) pdev <- Inf
				line_search_trace[[length(line_search_trace) + 1L]] <- list(
					objective_before = best_pdev,
					proposal = proposal_value,
					objective_after = pdev,
					fraction = accepted_fraction,
					trials = half
				)
			}
			irls_trace <- c(irls_trace, pdev)
			if (!is.finite(pdev) || pdev > best_pdev) {
				# overshoot: restore the best accepted state and stop
				st <- best_state
				if (!is.null(st)) {
					coef_path <- st$coef_path; a_mat <- st$a_mat; b_mat <- st$b_mat
					U <- st$U; V <- st[["V"]]; L <- st$L
					G_static <- st$G_static
					Oarr <- st$Oarr; Omat <- st$Omat; Z <- st$Z; W <- st$W
				}
				# an overshoot does not certify the restored state, so check its score; a
				# non-stationary state is continued with a shorter run (half the sweeps) down
				# to a single sweep
				converged <- isTRUE(stationarity_at()$pass)
				if (!converged && inner_cap_now > 1L && outer_k < irls_maxit && !is.null(best_state)) {
					inner_cap_now <- max(1L, inner_cap_now %/% 2L)
					outer_k <- outer_k + 1L
					rw <- irls_reweight()
					Z <- rw$Z
					W <- rw$W
					reweight_steps <- c(reweight_steps, length(objective_trace))
					iter_inner <- 0L
					old_eta <- NULL
					next
				}
				stop_reason <- "overshoot"
				break
			}
			best_state <- snapshot_state()
			best_pdev <- pdev
			if (isTRUE(stationarity_at()$pass)) {
				converged <- TRUE
				break
			}
			# a damped step is lengthened again after each step that lowered the deviance
			if (inner_cap_now < irls_inner_cap) inner_cap_now <- min(irls_inner_cap, 2L * inner_cap_now)
			if (outer_k >= irls_maxit) {
				converged <- FALSE
				break
			}
			outer_k <- outer_k + 1L
			rw <- irls_reweight()
			Z <- rw$Z
			W <- rw$W
			reweight_steps <- c(reweight_steps, length(objective_trace))
			iter_inner <- 0L
			old_eta <- NULL
		}
	}

	refinement <- NULL
	if (!converged && !use_irls && prep$bip && isTRUE(dynamic_uv) &&
			identical(dynamic_uv_kind, "ar1") && length(U) > 0L && length(V) > 0L) {
		refined <- .lda_refine_bip_normal(
			prep,
			snapshot_state(),
			stationarity_settings(),
			tol,
			as.integer(max_iter)
		)
		refinement <- refined$diagnostics
		if (isTRUE(refined$accepted)) {
			old_state <- snapshot_state()
			# the refined state (every other field of the snapshot unchanged)
			restore_state(refined$state)
			converged <- TRUE
			objective_trace <- c(objective_trace, refinement$objective_after)
			old_eta <- .lda_eta_array(.lda_eta(
				prep,
				old_state$coef_path,
				old_state$a_mat,
				old_state$b_mat,
				old_state$Oarr,
				symmetric = symmetric,
				beta_dyn = beta_dyn
			))
			new_eta <- .lda_eta_array(.lda_eta(
				prep,
				coef_path,
				a_mat,
				b_mat,
				Oarr,
				symmetric = symmetric,
				beta_dyn = beta_dyn
			))
			convergence_trace <- rbind(
				convergence_trace,
				data.frame(
					iter = iter + 1L,
					objective = refinement$objective_after,
					relative_objective_delta = abs(
						refinement$objective_after -
							refinement$objective_before
					) / max(1, abs(refinement$objective_before)),
					max_fitted_delta = max(abs(new_eta[fit_mask] - old_eta[fit_mask])),
					max_parameter_delta = max(
						.lda_max_abs(coef_path - old_state$coef_path),
						.lda_max_abs(a_mat - old_state$a_mat),
						.lda_max_abs(b_mat - old_state$b_mat),
						.lda_max_abs(Oarr - old_state$Oarr),
						.lda_max_abs(G_static - old_state$G_static)
					)
				)
			)
		}
	}

	if (!converged && use_irls && identical(family, "poisson") &&
			!prep$bip && !symmetric && isTRUE(dynamic_uv) &&
			identical(dynamic_uv_kind, "ar1") && length(U) > 0L && length(V) > 0L) {
		refined <- .lda_refine_directed_count(
			prep,
			snapshot_state(),
			stationarity_settings(),
			tol,
			as.integer(max_iter)
		)
		refinement <- refined$diagnostics
		if (isTRUE(refined$accepted)) {
			restore_state(refined$state)
			converged <- TRUE
			irls_trace <- c(irls_trace, refinement$objective_after)
		}
	}
	# a stall that a certified joint refinement resolved is a converged fit
	if (converged) guard_log$stalled <- FALSE

	if (verbose) {
		if (converged) {
			cli::cli_alert_success("Dynamic ALS converged in {iter} iteration{?s}.")
		} else if (isTRUE(guard_log$stalled)) {
			cli::cli_alert_danger("Dynamic ALS stopped in {iter} iteration{?s}: a block update could not lower the objective.")
		} else {
			cli::cli_alert_danger("Dynamic ALS stopped ({stop_reason}) without reaching its convergence criterion.")
		}
	}
	# a fit that did not converge is refused below, with the fit in the condition
	if (isTRUE(dynamic_uv) && identical(dynamic_uv_kind, "t") &&
			!is.null(U) && length(dim(U)) == 3L) {
		transition_u <- .lda_t_side_transitions(U, prep$row_presence, rho_uv, lambda_uv)
		transition_v <- if (!is.null(V) && length(dim(V)) == 3L) {
			.lda_t_side_transitions(V, prep$col_presence, rho_uv, lambda_uv)
		} else NULL
	}

	stationarity <- stationarity_at()
	if (isTRUE(use_irls)) { rw <- irls_reweight(); Z <- rw$Z; W <- rw$W }

	fit_out <- .lda_as_fit(
		prep,
		family,
		mode,
		symmetric,
		R_eff,
		R_row_eff,
		R_col_eff,
		call,
		coef_path,
		beta_dyn,
		dynamic_beta_kind,
		a_mat,
		b_mat,
		Omat,
		Oarr,
		U,
		V,
		L,
		G_static,
		objective_trace,
		converged,
		iter,
		lambda_ab,
		lambda_beta,
		lambda_uv,
		rho_ab,
		rho_beta,
		rho_uv,
		dynamic_ab,
		dynamic_uv,
		dynamic_uv_kind,
		lowrank_method,
		link = if (identical(family, "normal")) NULL else link,
		Zwork = Z,
		obs_weights = W,
		irls_trace = irls_trace,
		transition_u = transition_u,
		transition_v = transition_v,
		convergence_trace = convergence_trace,
		tol = tol,
		reweight_steps = reweight_steps
	)
	list(
		fit_out = fit_out,
		stationarity = stationarity,
		refinement = refinement,
		line_search_trace = line_search_trace,
		guard_on = guard_on,
		guard_log = guard_log,
		converged = converged,
		stop_reason = stop_reason,
		max_iter_run = max_iter_run
	)
}

#' @export
coef.lame_dynamic_als <- function(object, ...) {
	.lame_refuse_dots(list(...), "coef")
	if (!isTRUE(object$dynamic_beta)) return(object$coefficients)
	# the paths are held in the order of the design; they are returned in the order of the coefficients
	# (the samplers', .ae_report_order)
	cp <- object$coef_path
	ord <- names(object$coefficients)
	if (is.matrix(cp) && setequal(rownames(cp), ord) && nrow(cp) == length(ord)) cp <- cp[ord, , drop = FALSE]
	cp
}

# empirical-Bayes binary or count fit, whose response integrates the link over the predictor's
# variance unless plug_in (default: TRUE for a count, FALSE for a binary fit, as on the static route)
.lde_uses_predictive <- function(object, plug_in) {
	!isTRUE(.ae_resolve_plug_in(object, plug_in)) && object$family %in% c("binary", "poisson") && .ae_fit_eb(object)
}

# predictive response of the cells with predictor `EZ` (a list over periods) at design `Xn`: the
# probability Phi(m / sqrt(1 + v)) of a binary fit, the mean exp(m + (v + ve) / 2) of a count fit,
# v the predictor variance of the cell (.lde_predictive_var)
.lde_predictive_mean <- function(object, EZ, Xn = object[["X"]]) {
	# a two-mode fit transposed to the user's orientation: the predictive response of its canonical
	# orientation, transposed back (R/ame_als_orientation.R)
	if (!is.null(object$orientation)) {
		return(.ae_orient_t(.lde_predictive_mean(.ae_orient_canonical(object), .ae_orient_t(EZ), .ae_orient_t(Xn))))
	}
	v <- .lde_predictive_var(object, Xn)
	poisson <- identical(object$family, "poisson")
	link <- if (poisson) "log" else .ae_default(object$link, "probit")
	ve <- if (poisson) .ae_default(object$pois_latent_var, 0) else 0
	out <- lapply(seq_along(EZ), function(t) {
		val <- .ae_eb_integrate(EZ[[t]], v[[t]], link, ve)
		dimnames(val) <- dimnames(EZ[[t]])
		val
	})
	names(out) <- names(EZ)
	out
}

#' @export
predict.lame_dynamic_als <- function(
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
	# a future horizon passed through ... must not return training-period fitted values: this method
	# changes covariates on the fitted grid only and does not propagate dynamic paths beyond it
	.ae_predict_dots(list(...))
	# aligned by actor, covariate and period names as for a static fast fit (R/ame_als.R)
	.ae_period_cut(.ae_predict_full(object, .ae_newdata_design(object, newdata), type, plug_in), object)
}

# predictions of a dynamic fast fit on its whole actor grid (.ae_predict_full()): the predictor at the
# fitted design or at `Xn`; the response estimand is that of fitted() (R/dynamic_als_predictive.R):
# the predictive probability of an EB binary fit at the requested design, the plug-in value with
# plug_in = TRUE and for the other families
.lde_predict_full <- function(object, Xn = NULL, type = "response", plug_in = NULL) {
	# the fitted state behind the report (.ae_product_restore), which this reads
	object <- .ae_product_restore(object)
	EZ <- object$EZ
	if (!is.null(Xn)) {
		EZ <- vector("list", object$n_time)
		coef_names <- rownames(object$coef_path)
		for (t in seq_len(object$n_time)) {
			xb_new <- .lda_xbeta_cells(
				object,
				Xn,
				t,
				stats::setNames(object$coef_path[, t], coef_names)
			)
			Ot <- if (!is.null(object$Oarr)) object$Oarr[, , t] else object$Omat
			ez <- xb_new +
				outer(object$a_dynamic[, t], object$b_dynamic[, t], "+") +
				Ot
			if (!identical(object$mode, "bipartite") &&
					object$dims$n_row == object$dims$n_col) {
				diag(ez) <- NA_real_
			}
			dimnames(ez) <- list(object$row_names, object$col_names)
			EZ[[t]] <- ez
		}
		names(EZ) <- object$time_names
	}
	if (type == "link") return(EZ)
	if (.lde_uses_predictive(object, plug_in)) {
		return(.lde_predictive_mean(object, EZ, if (is.null(Xn)) object[["X"]] else Xn))
	}
	lapply(
		EZ,
		function(ez) .ae_link_inverse(
			ez,
			object$family,
			object$link,
			latent_var = .ae_default(object$pois_latent_var, 0)
		)
	)
}

# fitted values of a dynamic fast fit on its whole actor grid (fitted() and residuals() of
# R/dynamic_als_predictive.R cut them to each period's actors)
.lde_fitted_full <- function(object, plug_in = NULL) {
	if (.lde_uses_predictive(object, plug_in)) return(.lde_predictive_mean(object, object$EZ))
	object$fitted
}

#' @method print lame_dynamic_als
#' @export
print.lame_dynamic_als <- function(x, compact = TRUE, digits = 4, ...) {
	.lame_refuse_dots(list(...), "print")
	# argument checks (R/check_args.R)
	.chk_flag(compact)
	.chk_digits(digits)
	.lame_cli_stdout({
		if (.ae_fit_eb(x)) {
			cli::cli_text("{.strong Dynamic AME fit via empirical-Bayes ALS} (fast, MCMC-free)")
		} else {
			cli::cli_text("{.strong Dynamic AME fit via penalized ALS/MAP} (fast, MCMC-free)")
		}
		cli::cli_text("Family: {.field {x$family}} | Mode: {.field {x$mode}} | R = {x$R}")
		cli::cli_text("Network: {x$dims$n_row} x {x$dims$n_col}, {x$n_time} time slices")
		cli::cli_text("Dynamic UV: {.val {isTRUE(x$dynamic_uv)}} | Dynamic additive effects: {.val {isTRUE(x$dynamic_ab)}} | Dynamic beta: {.val {isTRUE(x$dynamic_beta)}}")
		cli::cli_text("Converged: {.val {x$converged}} in {x$iterations} iteration{?s}")
		if (!is.null(drop_line <- .lame_dropped_line(x$dropped_actors))) cli::cli_alert_info("{drop_line}")
		objective_label <- x$objective_label %||% "objective"
		if (!is.null(x$objective) && is.finite(x$objective)) {
			cli::cli_text("Reported {objective_label}: {round(x$objective, digits)} (lower is better)")
		}
		cli::cli_text("")
		cli::cli_text("{.strong Coefficients:}")
		if (isTRUE(x$dynamic_beta)) {
			cli::cli_verbatim(utils::capture.output(print(round(stats::coef(x), digits))))
		} else {
			cli::cli_verbatim(utils::capture.output(print(round(x$coefficients, digits))))
		}
		if (!is.null(s <- .lame_intercept_sentence(x))) cli::cli_text(cli::col_grey(s))
		cli::cli_text("")
		rho_note <- .ae_rho_not_estimated_text(x)
		if (!is.null(rho_note)) cli::cli_text("{rho_note}")
		.ae_print_estimator(x, x$family)
		.lde_print_eb(x, digits)
	})
	invisible(x)
}

#' @method summary lame_dynamic_als
#' @export
summary.lame_dynamic_als <- function(object, digits = NULL, ...) {
	.lame_refuse_dots(list(...), "summary")
	out <- list(
		call = object$call,
		family = object$family,
		mode = object$mode,
		R = object$R,
		n_time = object$n_time,
		dims = object$dims,
		coefficients = .lde_coef_table(object$coefficients, object$eb$se),
		coef_path = if (isTRUE(object$dynamic_beta)) .lde_path_table(stats::coef(object), object$eb$se_path),
		# a fit with dcor = FALSE has no dyadic correlation to report
		VC = object$VC[setdiff(names(object$VC), if (isFALSE(object$dcor)) "rho")],
		vc_table = .lde_vc_table(object),
		hyper_table = .lde_hyper_table(object),
		rho_note = .ae_rho_not_estimated_text(object),
		bias_correct = object$bias_correct,
		eb = object$eb,
		dynamic_uv = object$dynamic_uv,
		dynamic_ab = object$dynamic_ab,
		dynamic_beta = object$dynamic_beta,
		converged = object$converged,
		iterations = object$iterations,
		objective = .ae_default(object$objective, object$deviance),
		objective_label = object$objective_label,
		diagnostics = object$diagnostics
	)
	.lame_summary_digits(.fast_summary_close(out, object, "summary.lame_dynamic_als"), digits)
}

#' @method print summary.lame_dynamic_als
#' @export
print.summary.lame_dynamic_als <- function(x, digits = attr(x, "digits") %||% 4, ...) {
	.lame_refuse_dots(list(...), "print")
	# argument checks (R/check_args.R)
	.chk_digits(digits)
	.lame_cli_stdout({
		cli::cli_h2("Dynamic ALS summary")
		cli::cli_text("Family: {.field {x$family}} | Mode: {.field {x$mode}} | R = {x$R}")
		if (!is.null(x$model_line)) cli::cli_text("Model: {x$model_line}")
		cli::cli_text("Network: {x$dims$n_row} x {x$dims$n_col}, {x$n_time} time slices")
		cli::cli_text("Dynamic UV: {.val {isTRUE(x$dynamic_uv)}} | Dynamic additive effects: {.val {isTRUE(x$dynamic_ab)}} | Dynamic beta: {.val {isTRUE(x$dynamic_beta)}}")
		objective_label <- x$objective_label %||%
			(x$diagnostics$reported_objective_label %||% "objective")
		cli::cli_text("Converged: {.val {x$converged}} ({x$iterations} iteration{?s}); {objective_label} = {round(x$objective, digits)}")
		if (!is.null(x$dropped_line)) cli::cli_alert_info("{x$dropped_line}", wrap = TRUE)
		monitor_label <- x$diagnostics$objective_label %||% "objective"
		if (!identical(monitor_label, objective_label)) {
			cli::cli_text(
				cli::col_grey("Block sweeps are monitored on the {monitor_label} ({x$diagnostics$objective_scope %||% 'whole fit'}); {.code fit$dev_history} holds the {objective_label}.")
			)
		}
		if (isTRUE((x$diagnostics$objective_increases %||% 0L) > 0L)) {
			cli::cli_text(
				cli::col_yellow("{monitor_label} increased in {x$diagnostics$objective_increases} step{?s}; max increase = {round(x$diagnostics$max_objective_increase, digits)}.")
			)
		}
		dg <- x$diagnostics$descent_guard
		if (isTRUE(dg$active)) {
			cli::cli_text(
				cli::col_grey("Descent guard from iteration {dg$first_iteration}: {dg$sweeps_redone} sweep{?s} redone, {dg$blocks_halved} block update{?s} stepped back, {dg$blocks_rolled_back} kept at its start.")
			)
		}
		cli::cli_rule()
		cli::cli_text("{.strong Coefficients}")
		cli::cli_verbatim(utils::capture.output(print(round(x$coefficients, digits))))
		if (!is.null(s <- .lame_intercept_sentence(x))) cli::cli_text(cli::col_grey(s))
		if (!is.null(x$coef_path)) {
			cli::cli_text("")
			cli::cli_text("{.strong Coefficient paths}")
			cli::cli_verbatim(utils::capture.output(print(round(x$coef_path, digits))))
		}
		cli::cli_text("")
		cli::cli_text("{.strong Variance summaries}")
		if (is.null(x$vc_table)) {
			cli::cli_verbatim(utils::capture.output(print(round(x$VC[is.finite(x$VC)], digits))))
		} else {
			cli::cli_verbatim(utils::capture.output(print(round(x$vc_table, digits))))
		}
		if (!is.null(x$hyper_table)) {
			cli::cli_text("")
			cli::cli_text("{.strong Innovation scales of the coefficient paths}")
			cli::cli_verbatim(utils::capture.output(print(round(x$hyper_table, digits))))
		}
		if (!is.null(x$rho_note)) cli::cli_text("{x$rho_note}")
		.ae_print_estimator(x, x$family)
		.lde_print_eb(x, digits, se_block = FALSE)
		if (!is.null(x$eb$se)) {
			# the hyperparameters the standard errors carry the uncertainty of, given the others
			inc <- x$eb$vcov_includes
			given <- if (is.null(inc)) "" else paste0(
				if (length(inc)) paste0(", ", .ae_se_including(inc), ",") else "",
				" given the ", if (length(inc)) "other ", "empirical-Bayes hyperparameters"
			)
			hyper <- !is.null(x$hyper_table)
			cli::cli_text(
				cli::col_grey(paste0(
					"Standard errors and 95% intervals from the Laplace posterior", given, "; those of the variance components",
					if (hyper) " and of the innovation scales of the coefficient paths",
					" by Louis' identity ({.code fit$eb$vc_se}", if (hyper) ", {.code fit$eb$hyper_se}",
					"); effects in {.code fit$a_sd}, {.code fit$b_sd} and their paths, product cells in {.code fit$UVPM_sd}."
				))
			)
		}
	})
	invisible(x)
}

# the working response Z and weights W of a symmetric fit, each period symmetrised
#' @keywords internal
#' @noRd
.fast_symmetrize_zw <- function(Z, W, Tt) {
	for (t in seq_len(Tt)) {
		Z[, , t] <- .ae_symmetrize(Z[, , t])
		W[, , t] <- .ae_symmetrize(W[, , t])
	}
	list(Z = Z, W = W)
}

# a static factor matrix M (n x R) repeated over the Tt periods of a dynamic path
#' @keywords internal
#' @noRd
.fast_period_cube <- function(M, n, R, Tt, row_names, dim_names, time_names) {
	array(
		rep(M, Tt),
		dim = c(n, R, Tt),
		dimnames = list(row_names, dim_names, time_names)
	)
}

# factor paths U, V aligned over the periods, with their O array; a symmetric fit takes its paths back
# from the O array. `dim_names` (the factor names) default to those of the aligned U
#' @keywords internal
#' @noRd
.fast_align_uv_cube <- function(U, V, R, symmetric, prep, dim_names = NULL) {
	uv <- .lda_align_uv_cube(U, V)
	U <- uv$U
	V <- uv[["V"]]
	Oarr <- .lda_uv_to_o_array(U, V)
	if (isTRUE(symmetric)) {
		sf <- .lda_symmetric_o_to_uv_cube(
			Oarr,
			R,
			row_names = prep$row_names,
			dim_names = if (is.null(dim_names)) dimnames(U)[[2L]] else dim_names,
			time_names = prep$time_names
		)
		U <- sf$U
		V <- sf[["V"]]
		Oarr <- sf$Oarr
	}
	list(U = U, V = V, Oarr = Oarr)
}

# the AR(1) smoothness penalty of the paths of the rows of M (a matrix of effect paths, actors x periods,
# or a cube of factor paths, actors x factors x periods), added to `pen` row by row: lambda times the
# squared innovations, weighted by the row's transitions `trans` (NULL: all 1); with `gaps` the
# innovations are in units of a unit gap's (.lda_gap_innov)
#' @keywords internal
#' @noRd
.fast_path_pen <- function(pen, M, trans, rho, lambda, Tt, gaps) {
	cube <- length(dim(M)) == 3L
	for (i in seq_len(dim(M)[1L])) {
		w <- if (is.null(trans)) rep(1, Tt - 1L) else
			pmax(0, trans[i, -1L])
		pen <- pen + lambda * if (!cube) {
			d <- if (is.null(gaps)) M[i, -1L] - rho * M[i, -Tt] else
				as.numeric(.lda_gap_innov(M[i, , drop = FALSE], rho, gaps))
			sum(w * d^2)
		} else if (is.null(gaps)) {
			d <- M[i, , -1L, drop = FALSE] -
				rho * M[i, , -Tt, drop = FALSE]
			sum(w * colSums(d^2, dims = 2L))
		} else {
			sum(w * colSums(.lda_gap_innov(M[i, , , drop = FALSE], rho, gaps)^2))
		}
	}
	pen
}
