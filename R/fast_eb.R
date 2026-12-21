# steps that the empirical-Bayes parts of the fast routes share, one copy each

# the context of the penalised system at the weights `w` (non-finite weights read as 0): the dyad-level
# sums of the weights and the design (the weights stand in for the response), the weight sums and, for a
# fit with a dyadic correlation, the cross weights of its pairs (`cross`)
#' @keywords internal
#' @noRd
.fast_eb_context <- function(prep, ab, w, cross) {
	nr <- prep$nr; p <- prep$p_dyad; Tt <- prep$Tt
	Warr <- w; Warr[!is.finite(Warr)] <- 0
	wc <- .ae_eb_weighted_context(prep, ab, Warr)
	st <- wc$st; wsum <- wc$wsum; ctx <- wc$ctx
	if (!is.null(cross)) {
		ctx <- .ae_pair_add_cross(ctx, .ae_pair_cross(list(nr = nr, Tt = Tt, p = p, X = prep[["X"]]), cross))
	}
	list(ctx = ctx, st = st, wsum = wsum, Warr = Warr)
}

# the variance of the actors' mean responses (row and column means of the centred response Y, missing
# means as 0) averaged over the two sides: the scale of the additive-effects and factor priors before any
# fallback
#' @keywords internal
#' @noRd
.fast_margin_var <- function(Y) {
	Ec <- Y - mean(Y, na.rm = TRUE)
	a_tmp <- apply(Ec, 1L, mean, na.rm = TRUE); a_tmp[is.na(a_tmp)] <- 0
	b_tmp <- apply(Ec, 2L, mean, na.rm = TRUE); b_tmp[is.na(b_tmp)] <- 0
	.lame_margin_var(a_tmp, b_tmp, mean(Ec^2, na.rm = TRUE))
}

# mean m and variance v of |L_r| + the summed variances of the centred positions (a gamma moment match
# for the interval of an eigenvalue): sv the per-actor variances of column r of the position covariance
# Sig, fc the factor column; `extra` adds the eigenvalue's own variance
#' @keywords internal
#' @noRd
.fast_eigen_moments <- function(Sig, r, out, n, centred, extra) {
	sv <- pmax(as.vector(Sig[r, r, ]), 0) * (if (centred) 1 - 1 / n else 1)
	fc <- out$U[, r] * sqrt(abs(out$L[r]))
	m <- abs(out$L[r]) + sum(sv)
	v <- 2 * sum(sv^2) + 4 * sum(fc^2 * sv) + extra
	list(m = m, v = v)
}

# the dyads `idx` of one chunk (column-major over nr rows): their row I and column J, the positions P
# of their predictor's terms and the gradient g of the predictor in those terms at factors Fu, Fv
#' @keywords internal
#' @noRd
.fast_chunk_cells <- function(idx, nr, sl, R, Fu, Fv) {
	I <- (idx - 1L) %% nr + 1L; J <- (idx - 1L) %/% nr + 1L
	P <- sl$pos(I, J)
	g <- if (R > 0L) sl$grad(I, J, Fu, Fv) else matrix(1, length(I), 2L)
	list(I = I, J = J, P = P, g = g)
}

# the product term of a warm start: U diag(L) U' for a symmetric eigenmodel, U V' otherwise, zero without
# factors
#' @keywords internal
#' @noRd
.fast_init_product <- function(U, V, L, R, symmetric, nr, nc) {
	Omat <- matrix(0, nr, nc)
	if (R > 0 && !is.null(U)) {
		if (symmetric && !is.null(L)) {
			Omat <- U %*% (L * t(U))
		} else if (!is.null(V)) {
			Omat <- tcrossprod(U, V)
		}
	}
	Omat
}

# the cross information A (na x nb) of one period summed against each column of the period's design Xt
# (one value per coefficient), the cell and its partner sharing it under the dyadic correlation
#' @keywords internal
#' @noRd
.fast_cross_design <- function(A, Xt, ctx) {
	vapply(seq_len(ncol(Xt)), function(l) sum(A * t(matrix(Xt[, l], ctx$na, ctx$nb))), 0)
}

# the balanced rank-R factors of M from its singular value decomposition, U = u d^(1/2) and V = v d^(1/2),
# each singular value less `thr` (a soft threshold, floored at zero) when one is given
#' @keywords internal
#' @noRd
.fast_svd_factors <- function(M, R, thr = NULL) {
	sv <- svd(M)
	dd <- sqrt(pmax(if (is.null(thr)) sv$d[seq_len(R)] else sv$d[seq_len(R)] - thr, 0))
	list(
		U = sweep(sv$u[, seq_len(R), drop = FALSE], 2, dd, "*"),
		V = sweep(sv$v[, seq_len(R), drop = FALSE], 2, dd, "*")
	)
}

# prior degrees of freedom of the additive-effects covariance of a normal or count fit, as every route sets
# it by default: round(4 + 3 n / 100), n the actors of the larger mode (the binary and ordinal fits take
# round(4 vdfmlt) instead)
#' @keywords internal
#' @noRd
.lame_ab_prior_df <- function(n_row, n_col) {
	round(4 + 3 * max(n_row, n_col) / 100)
}

# EM image of the 2 x 2 additive-effects covariance: the inverse-Wishart prior (eta0, Sab0, with `shift`
# added to the degrees of freedom) updated by the second moments S2 of `n_act` actors, symmetrised, the
# variances floored at `floor` and the correlation held inside (-0.99, 0.99) so it stays positive definite
#' @keywords internal
#' @noRd
.fast_sab_image <- function(S2, n_act, eta0, Sab0, shift, floor) {
	new <- (eta0 * Sab0 + S2) / (n_act + eta0 + shift)
	new <- (new + t(new)) / 2
	d <- sqrt(pmax(diag(new), floor))
	r <- max(min(new[1L, 2L] / (d[1L] * d[2L]), 0.99), -0.99)
	new[1L, 2L] <- new[2L, 1L] <- r * d[1L] * d[2L]
	diag(new) <- d^2
	new
}
