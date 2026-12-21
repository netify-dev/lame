# steps of the panel sampler lame() that it ran more than once, one copy each

#' A panel cell whose row (side "row") or column (side "col") actor has a missing nodal covariate in
#' that period becomes an unobserved tie
#' @param Xnode an actors x covariates x periods array
#' @return Y
#' @keywords internal
#' @noRd
.core_node_na_to_y <- function(Y, Xnode, side) {
	for (tt in seq_len(dim(Xnode)[3L])) {
		na_node <- apply(is.na(Xnode[, , tt, drop = FALSE]), 1L, any)
		if (any(na_node)) {
			if (identical(side, "row")) Y[na_node, , tt] <- NA else Y[, na_node, tt] <- NA
		}
	}
	Y
}

#' Row (side "row") or column (side "col") covariates appended to each period's design as dyadic slices
#'
#' The user's column names are kept, with the side's suffix only when needed (.lame_apply_suffix);
#' unnamed covariates are xrow1, ... or xcol1, ...
#' @return Xlist
#' @keywords internal
#' @noRd
.core_nodal_slices <- function(Xlist, Xnode, side, N, nA, nB) {
	n_x <- if (length(dim(Xnode)) >= 2) dim(Xnode)[2] else 1L
	x_names <- if (length(dim(Xnode)) >= 2) dimnames(Xnode)[[2]] else NULL
	if (is.null(x_names) || length(x_names) == 0L)
		x_names <- paste0("x", side, seq_len(n_x))
	x_names <- .lame_apply_suffix(x_names, side)
	for (t in 1:N) {
		old_p <- dim(Xlist[[t]])[3]
		old_nm <- dimnames(Xlist[[t]])[[3]]
		new_Xt <- array(
			0,
			dim = c(nA, nB, old_p + n_x),
			dimnames = list(NULL, NULL, c(old_nm, x_names))
		)
		if (old_p > 0L) new_Xt[, , seq_len(old_p)] <- Xlist[[t]]
		for (k in 1:n_x) {
			x_vals <- if (length(dim(Xnode)) == 3) Xnode[, k, t] else Xnode[, t]
			new_Xt[, , old_p + k] <- if (identical(side, "row")) matrix(x_vals, nA, nB) else t(matrix(x_vals, nB, nA))
		}
		Xlist[[t]] <- new_Xt
	}
	Xlist
}

#' The first period of a panel with an observed cell (an empty first period carries no moments), or
#' the one network of a cross-section
#' @keywords internal
#' @noRd
.core_first_observed_period <- function(Y) {
	if (length(dim(Y)) == 3L) Y[, , c(which(apply(Y, 3L, function(y) any(!is.na(y)))), 1L)[1L]] else Y
}

#' The coefficients a symmetric fit reports: the intercept, one coefficient per node covariate (the
#' mean of its row slice rb and column slice cb) and the dyadic coefficients
#' @keywords internal
#' @noRd
.core_sym_node_beta <- function(b, rb, cb, intercept) {
	bn <- (b[rb] + b[cb]) / 2
	# build the exclude index explicitly, since beta[-integer(0)] would be empty when there are no nodal covariates
	excl <- c(if (intercept) 1L else integer(0), rb, cb)
	bint <- if (intercept) b[1L] else numeric(0)
	bdyad <- if (length(excl) > 0L) b[-excl] else b
	c(bint, bn, bdyad)
}

#' x with the dimnames of ref when the two have the same shape
#' @keywords internal
#' @noRd
.core_named_like <- function(x, ref) {
	if (identical(dim(x), dim(ref))) dimnames(x) <- dimnames(ref)
	x
}

#' Saved snap-state draws (draws x actors x periods) named after the snap probabilities
#' @keywords internal
#' @noRd
.core_snap_draw_names <- function(draws, prob) {
	dimnames(draws) <- list(
		draw = paste0("draw", seq_len(dim(draws)[1L])),
		actor = rownames(prob),
		time = colnames(prob)
	)
	draws
}

#' Prior scale of the additive effects of a normal response: the variance of the centred row and
#' column means
#'
#' `means` "rowmeans" (ame) or "apply" (lame, whose panel is an array); a side without a variance
#' (one actor) is dropped, and a scale that is not positive falls back to the response variance
#' @keywords internal
#' @noRd
.core_normal_effect_scale <- function(Y, means) {
	Ec <- Y - mean(Y, na.rm = TRUE)
	if (identical(means, "apply")) {
		a_tmp <- apply(Ec, 1, mean, na.rm = TRUE)
		b_tmp <- apply(Ec, 2, mean, na.rm = TRUE)
	} else {
		a_tmp <- rowMeans(Ec, na.rm = TRUE)
		b_tmp <- colMeans(Ec, na.rm = TRUE)
	}
	a_tmp[is.na(a_tmp)] <- 0
	b_tmp[is.na(b_tmp)] <- 0
	vscale_ab <- .lame_margin_var(a_tmp, b_tmp, mean(Ec^2, na.rm = TRUE))
	if (!is.finite(vscale_ab) || vscale_ab <= 0) {
		vscale_ab <- max(stats::var(c(Y), na.rm = TRUE), 1e-12)
	}
	vscale_ab
}
