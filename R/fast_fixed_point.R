# steps that the two fixed-point drivers of the dynamic empirical-Bayes fit (.lde_fit_core and
# .lde_fit_core_dyn) share, one copy each

# the verdict on the last extrapolation, `gate_eff` plain passes after it: when it lowered the merit
# (`paid`), the gate and the acceptance factor return to `gate` and `kappa`; otherwise later
# extrapolations are rarer (the gate doubles, at most 64) and must improve the merit outright (kappa 1),
# and three failures in a row close the gate
#' @keywords internal
#' @noRd
.fast_jump_verdict <- function(paid, n_fail, gate_eff, gate, kappa) {
	if (paid) {
		n_fail <- 0L
		gate_eff <- gate
		kappa_eff <- kappa
	} else {
		n_fail <- n_fail + 1L
		gate_eff <- if (n_fail >= 3L) Inf else min(2 * gate_eff, 64L)
		kappa_eff <- 1
	}
	list(n_fail = n_fail, gate_eff = gate_eff, kappa_eff = kappa_eff)
}

# relaxation of the fixed-point map: two moves that go back and forth (cosine below -1/2) halve the step
# omega (at least 1/64), two that go the same way (above 1/2) lengthen it by half (at most 1)
#' @keywords internal
#' @noRd
.fast_relax_omega <- function(omega, move, move_old) {
	nn <- sqrt(sum(move^2)) * sqrt(sum(move_old^2))
	if (is.finite(nn) && nn > 0) {
		cs <- sum(move * move_old) / nn
		if (cs < -0.5) omega <- max(omega / 2, 1 / 64)
		else if (cs > 0.5) omega <- min(1, omega * 1.5)
	}
	omega
}

# the start of a fit with factors or moving positions: the same panel fitted without them and without the
# dyadic correlation, to a loose tolerance and unsettled, announced as `stage` (`note` for the progress line)
#' @keywords internal
#' @noRd
.fast_lde_plain_start <- function(ctx, st0, max_iter, tol, stage, note) {
	ctx0 <- ctx
	ctx0$R <- 0L; ctx0$fmode <- "none"
	ctx0$dcor <- FALSE; ctx0$pc <- NULL
	.lde_run_stage(stage, note)
	.lde_fit_core(ctx0, st0, max_iter = max_iter, tol = max(tol, 1e-3), settle = FALSE)
}
