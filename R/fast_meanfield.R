# the multiplicative term of a mean-field fit state S (rank R) as the reported fit carries it
# (.ae_report_fold): the grand mean of the product, which the reported intercept carries, and the
# centred product, which the reported product cells are

#' @keywords internal
#' @noRd
.fast_mf_grand_mean <- function(S, R, symmetric) {
	if (R < 1L) 0 else if (isTRUE(symmetric)) sum(S$sg * colMeans(S$F)^2) else
		sum(colMeans(S$U) * colMeans(S[["V"]]))
}

#' @keywords internal
#' @noRd
.fast_mf_centred_product <- function(S, R, symmetric) {
	if (R < 1L) NULL else if (isTRUE(symmetric)) {
		Fc <- sweep(S$F, 2L, colMeans(S$F))
		Fc %*% (S$sg * t(Fc))
	} else tcrossprod(sweep(S$U, 2L, colMeans(S$U)), sweep(S[["V"]], 2L, colMeans(S[["V"]])))
}

# the rows' second moments at the information of the sampler's draw of a row given drawn receivers,
# sum_j C_ij (vhat_j vhat_j' + Om_j), under the prior blocks `pb` (.ae_mf_scale_target)
#' @keywords internal
#' @noRd
.fast_mf_drawn_rows <- function(C, S, R, pb) {
	.ae_mf_row_solve(
		C %*% (.ae_mf_outer_rows(S[["V"]]) + .ae_mf_array_to_rows(S$Om)),
		pb$uu,
		matrix(0, nrow(S$U), R)
	)$Sig
}

# the largest move of a full step to the target `tg` from the state S (coefficients, effects and, with
# factors, the product on the observed dyads), in units of the response's sd. the coefficients are measured by
# what their step moves: the root mean square, over the observed cells, of the change of the predictor. a step
# of one coefficient of a covariate in units of its sd is its own size; two covariates that are nearly one take
# steps of opposite sign that move nothing, however large the rounding of their solve makes them, and the
# largest single coefficient, which the residual read before, never came to rest there
#' @keywords internal
#' @noRd
.fast_mf_residual <- function(tg, S, ev, cx, R) {
	d <- tg$theta - c(S$mu, S$beta)
	G <- cx$theta_gram
	res_theta <- if (is.matrix(G) && nrow(G) == length(d)) sqrt(max(sum(d * (G %*% d)), 0)) else max(abs(d))
	res_main <- max(res_theta, abs(tg$a - S$a), abs(tg$b - S$b))
	if (R > 0L) res_main <- max(res_main, abs(tg$Pm - ev$Pm)[cx$obs_dyad])
	res_main / cx$ysd
}
# the mean cross product over the observed cells `obs` of the constant and the columns of `xmat` (cells in rows)
#' @keywords internal
#' @noRd
.fast_mf_theta_gram <- function(xmat, obs) {
	o <- as.vector(obs)
	M <- cbind(rep(1, sum(o)), if (!is.null(xmat)) xmat[o, , drop = FALSE])
	M[!is.finite(M)] <- 0
	crossprod(M) / max(nrow(M), 1L)
}
