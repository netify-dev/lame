# joint moves of the static positions and their latent row (or column) in directed ordinal fits:
# an actor with few events has a wide position that alternating Gibbs draws cross slowly. moving u_i to x shifts
# row i of Z by D_j = (x - u_i)' v_j and keeps every residual, so x is drawn by an elliptical slice step from its
# prior (Suv drawn per visit, R/binary_actor_collapsed_move.R) restricted to rows the data allow; receivers mirror
# this with D_i = u_i' (y - v_j)




# prior the positions are drawn under (as in .lame_ltm_uv_visit); NULL when unavailable
.lame_spm_prior <- function(U, V, shrink, uv_prior, Suv) {
	n <- nrow(U)
	R <- ncol(U)
	if (!isTRUE(shrink) && is.null(uv_prior) && is.null(Suv)) return(NULL)
	pri <- tryCatch({
		S <- if (is.null(Suv)) .lame_actor_move_suv(U, V, n, R, shrink, uv_prior) else Suv
		P <- solve(S)
		iu <- seq_len(R)
		iv <- R + seq_len(R)
		cov_u <- solve(P[iu, iu, drop = FALSE])
		cov_v <- solve(P[iv, iv, drop = FALSE])
		cov_u <- (cov_u + t(cov_u)) / 2
		cov_v <- (cov_v + t(cov_v)) / 2
		list(
			root_u = t(chol(cov_u)),
			root_v = t(chol(cov_v)),
			reg_u = -cov_u %*% P[iu, iv, drop = FALSE],
			reg_v = -cov_v %*% P[iv, iu, drop = FALSE]
		)
	}, error = function(e) NULL)
	if (is.null(pri) || any(!is.finite(unlist(pri)))) {
		# the positions are left to the host update, given an auxiliary covariance this visit does not move
		.lame_fallback_note('sparse_position')
		return(NULL)
	}
	pri
}


# the extremes of the moving cells of an ordinal line, per category and period (K x N matrices of the maximum and
# minimum and of their positions within the period's matrix); `ZM`, `WM` the values and codes of the line (cells x N)
.lame_spm_ord_line <- function(cx, ZM, WM, i, row) {
	storage.mode(WM) <- "integer"
	spm_ord_line_cpp(ZM, WM, cx$K, as.integer(i), row, cx$nr)
}

# whether line `ZM` with codes `WM` fits the data given the other cells' extremes (`omax`, `omin`): per period
# the rank-likelihood ordering, or every cell inside its cutpoint interval (`af` = c(-Inf, alpha, Inf))
.lame_spm_ord_ok <- function(cx, ZM, WM, omax, omin, af = NULL, i = 0L, row = TRUE) {
	spm_ord_ok_cpp(
		ZM,
		WM,
		if (is.null(omax)) matrix(0, 1L, 1L) else omax,
		if (is.null(omin)) matrix(0, 1L, 1L) else omin,
		if (is.null(af)) numeric(0) else af
	)
}

# one visit of every sender and receiver position of a directed ordinal panel (static positions);
# `cx` from .lame_ltm_context, `alpha` explicit cutpoints (NULL: rank likelihood), `uv_prior` list(df, scale) of the factor
# covariance prior (NULL: unit prior of R/uv_prior.R), `Suv` a fixed covariance
.lame_spm_ord_visit <- function(cx, Z, U, V, shrink = TRUE, uv_prior = NULL, Suv = NULL, alpha = NULL) {
	n <- nrow(U)
	R <- ncol(U)
	N <- cx$N
	stats <- c(spm_calls = 0, spm_evals = 0, spm_stuck = 0)
	Z0 <- Z
	state <- function() list(Z = Z, U = U, V = V, shift = Z - Z0, stats = stats)
	if (R == 0L || n < 3L) return(state())
	pri <- .lame_spm_prior(U, V, shrink, uv_prior, Suv)
	if (is.null(pri)) return(state())
	af <- if (is.null(alpha)) NULL else c(-Inf, alpha, Inf)
	for (row in c(TRUE, FALSE)) {
		cache <- if (is.null(af)) .lame_ltm_ord_cache(cx, Z) else NULL
		for (i in sample.int(n)) {
			if (row) {
				ZM <- matrix(Z[i, , ], n, N)
				WM <- matrix(cx$W[i, , ], n, N)
				cur <- U[i, ]
				opp <- V
				mu <- drop(pri$reg_u %*% V[i, ])
				root <- pri$root_u
			} else {
				ZM <- matrix(Z[, i, ], n, N)
				WM <- matrix(cx$W[, i, ], n, N)
				cur <- V[i, ]
				opp <- U
				mu <- drop(pri$reg_v %*% U[i, ])
				root <- pri$root_v
			}
			if (is.null(af)) {
				bd <- .lame_ltm_ord_bounds_cached(cx, Z, cache, i, row)
				omax <- bd$upd$omax
				omin <- bd$upd$omin
				omax[is.na(omax)] <- -Inf
				omin[is.na(omin)] <- Inf
			} else omax <- omin <- NULL
			ll <- function(x) {
				d <- drop(opp %*% (x - cur))
				if (.lame_spm_ord_ok(cx, ZM + d, WM, omax, omin, af, i, row)) 0 else -Inf
			}
			ans <- .lame_ess_step(cur, mu, root, ll, 0)
			stats["spm_calls"] <- stats["spm_calls"] + 1
			stats["spm_evals"] <- stats["spm_evals"] + ans$evals
			stats["spm_stuck"] <- stats["spm_stuck"] + ans$stuck
			dx <- ans$x - cur
			if (!any(dx != 0)) next
			d <- drop(opp %*% dx)
			ZM1 <- ZM + d
			if (row) Z[i, , ] <- ZM1 else Z[, i, ] <- ZM1
			if (is.null(af)) {
				ln <- .lame_spm_ord_line(cx, ZM1, WM, i, row)
				upd <- bd$upd
				upd[c("mmax", "mmin", "lm", "lmn")] <- ln[c("mmax", "mmin", "lm", "lmn")]
				cache <- .lame_ltm_ord_update(cache, upd, 0)
			}
			if (row) U[i, ] <- ans$x else V[i, ] <- ans$x
		}
	}
	state()
}

# the panel a fit hands to the visit; `ok` is FALSE when the move does not serve it (an ordinal panel the
# translation context refuses), and the host's updates then run alone
.lame_spm_context <- function(Y, family, Y_int = NULL) {
	d <- dim(Y)
	Y <- array(Y, c(d[1L], d[2L], if (length(d) >= 3L) d[3L] else 1L))
	ctx <- list(family = family, Y = Y, ok = d[1L] == d[2L] && d[1L] >= 3L)
	if (!ctx$ok) return(ctx)
	ctx$cx <- .lame_ltm_context(Y, "ordinal", "dir", Y_int = Y_int)
	ctx$ok <- isTRUE(ctx$cx$ok)
	ctx
}




# one visit of the panel `ctx`; `Z` the latent array (n x n x N)
.lame_spm_visit <- function(ctx, Z, U, V, shrink = TRUE, uv_prior = NULL, Suv = NULL, alpha = NULL) {
	Z <- array(Z, dim(ctx$Y))
	.lame_spm_ord_visit(ctx$cx, Z, U, V, shrink, uv_prior, Suv, alpha)
}
