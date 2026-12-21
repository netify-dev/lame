# variational (mean-field) posterior of the latent factors of the EB fit, started from the posterior mode
# (R/ame_als_lowrank.R) with the column means of its factors in the additive effects (.ae_mf_centre).
# q is Gaussian and independent across actors and sides, q(u_i) = N(uhat_i, Sig_i),
# q(v_j) = N(vhat_j, Om_j); the additive effects are Gaussian given the coefficients, and the coefficients and
# scales are point estimates. a cell's predictor is Gaussian with the exact moments under q,
#   m_c = x_c' theta + a_i + b_j + uhat_i' vhat_j,  V_c = var(a_i + b_j) + vprod_ij,
#   vprod_ij = uhat_i' Om_j uhat_i + vhat_j' Sig_i vhat_j + tr(Sig_i Om_j),
# and its expected score s_c and information w_c (by quadrature) give a Gaussian working model with response
# z_c = m_c + s_c / w_c, whose fixed point is a stationary point of the lower bound. factor rows:
# Sig_i = (Lam_uu + sum_j C_ij (vhat_j vhat_j' + Om_j))^-1, uhat_i = Sig_i (sum_j C_ij Rbar_ij vhat_j - Lam_uv vhat_i),
# receivers likewise; an undirected fit has one factor F with signs S, P = F S F'. the plug-in scale rule
# updates Suv = (Psi + SE) / (df + n) from mean-field moments with a gauge step (.ae_mf_gauge); the cavity rule
# uses cavity covariances (.ae_mf_cavity_cov) and a Newton step (.ae_mf_scale_step). ranks are compared by
# the Laplace evidence (R/ame_als_eb.R), not `fit$eb$variational$elbo`; R/ame_als_pair.R handles dyadic correlation


# finest pair rule (nodes a side) the iteration refines to when a stall shows the rule's resolution
# limiting; fits start at five
.ae_pair_quad_max <- 9L

.ae_mf_gh_cache <- new.env(parent = emptyenv())

# Gauss-Hermite rule for the standard normal: nodes z and weights summing to one
.ae_mf_gh <- function(K = 9L) {
	key <- as.character(K)
	hit <- .ae_mf_gh_cache[[key]]
	if (!is.null(hit)) return(hit)
	i <- seq_len(K - 1L)
	J <- matrix(0, K, K)
	J[cbind(i, i + 1L)] <- J[cbind(i + 1L, i)] <- sqrt(i / 2)
	e <- eigen(J, symmetric = TRUE)
	out <- list(z = sqrt(2) * e$values, w = e$vectors[1L, ]^2)
	.ae_mf_gh_cache[[key]] <- out
	out
}

# OpenMP threads of the kernels, which leave the results unchanged: options(lame.als_threads) within
# .ame_core_cores_cap(), else the free cores, at most 8 outside the chains (.ame_core_threads_free)
.ae_threads <- function() {
	opt <- getOption("lame.als_threads")
	if (is.null(opt)) {
		busy <- max(1L, as.integer(.ame_core_env$chains_running)) > 1L
		return(.ame_core_threads_free(if (busy) .ame_core_threads_max else .ame_core_fast_max))
	}
	if (!is.numeric(opt) || length(opt) != 1L || !is.finite(opt) || opt < 1) {
		.lame_abort("{.code options(lame.als_threads)} must be a positive whole number.")
	}
	as.integer(min(opt, .ame_core_cores_cap()))
}

# expected working problem of the observed cells of `y` with predictor N(m, v): response z = m + E psi / w,
# weight w = -E psi' and expected log likelihood ell, zero elsewhere; the increment is capped at 30 as in IRLS.
# compiled kernel (ae_cells_cpp)
.ae_mf_cells <- function(y, m, v, link, K = 9L, ve = NULL, kin = NULL) {
	# a count cell is Poisson-lognormal (R/ame_als_pln.R), with noise variance `ve` and an inner rule of `kin` nodes
	if (identical(link, "log")) return(.ae_pln_cells(y, m, v, ve, K, if (is.null(kin)) .ae_pln_kin(ve) else kin))
	# a normal cell is Gaussian, in closed form (R/ame_als_gauss.R)
	if (identical(link, "identity")) return(.ae_gauss_cells(y, m, v, ve))
	out <- ae_cells_cpp(y, m, v, identical(link, "probit"), as.integer(K), .ae_threads())
	d <- dim(y)
	dim(out$z) <- d; dim(out$w) <- d; dim(out$ell) <- d
	out
}

# cavity information weight of a cell for the factor-row covariances, nu = -d^2 log Z / dm^2 with
# Z(m, v) = E p(y | eta), eta ~ N(m, v); the expected weight E w(eta) would count the other side's variance twice
.ae_mf_info_w <- function(y, m, v, link, K = 9L, ve = NULL) {
	if (identical(link, "log")) return(.ae_pln_info_w(y, m, v, ve))
	if (identical(link, "identity")) return(.ae_gauss_info_w(y, m, v, ve))
	out <- ae_info_w_cpp(y, m, v, identical(link, "probit"), as.integer(K), .ae_threads())
	dim(out) <- dim(y)
	out
}

# the summed information weights of the cells of an evaluation (one value per dyad)
.ae_mf_info_sum <- function(cx, ev) {
	if (!is.null(ev$pair)) return(rowSums(.ae_mf_info_pair(cx, ev)$w, dims = 2L))
	rowSums(.ae_mf_info_w(cx$y, ev$eta, array(ev$V, dim(cx$y)), cx$link, ve = ev$ve), dims = 2L)
}

# the cavity weights of the cells of an evaluation of a fit with a dyadic correlation: the
# diagonal weights and the cross weights of the pairs (.ae_pair_info_w)
.ae_mf_info_pair <- function(cx, ev) {
	if (cx$gauss) return(.ae_gauss_pair_info_w(cx, ev$eta, array(ev$V, dim(cx$y)), ev$pair$cv, ev$pair$rho, ev$ve))
	.ae_pair_info_w(cx, ev$eta, array(ev$V, dim(cx$y)), ev$pair$cv, ev$pair$rho)
}


.ae_mf_array_to_rows <- function(A) {
	R <- dim(A)[1L]
	t(matrix(A, R * R, dim(A)[3L]))
}

# the row products of an n x R matrix, one row per actor, columns (k, l) with k fastest
.ae_mf_outer_rows <- function(M) {
	R <- ncol(M)
	M[, rep(seq_len(R), times = R), drop = FALSE] * M[, rep(seq_len(R), each = R), drop = FALSE]
}

# solve n small systems (G_i + L) x_i = rhs_i (G_i the rows of `Gflat`, L a common prior precision),
# returning solutions and inverses; ranks one and two are closed forms, larger ranks use ae_row_solve_cpp and
# fall back to .ae_safe_inverse for rows that are not positive definite
.ae_mf_row_solve <- function(Gflat, L, rhs) {
	n <- nrow(rhs); R <- ncol(rhs)
	if (R == 1L) {
		s <- 1 / (Gflat[, 1L] + L[1L, 1L])
		return(list(x = matrix(s * rhs[, 1L], n, 1L), Sig = array(s, c(1L, 1L, n))))
	}
	if (R == 2L) {
		g11 <- Gflat[, 1L] + L[1L, 1L]
		g22 <- Gflat[, 4L] + L[2L, 2L]
		g12 <- 0.5 * (Gflat[, 2L] + Gflat[, 3L]) + 0.5 * (L[1L, 2L] + L[2L, 1L])
		det <- g11 * g22 - g12 * g12
		s11 <- g22 / det; s22 <- g11 / det; s12 <- -g12 / det
		Sig <- array(0, c(2L, 2L, n))
		Sig[1L, 1L, ] <- s11; Sig[2L, 2L, ] <- s22
		Sig[1L, 2L, ] <- s12; Sig[2L, 1L, ] <- s12
		return(list(
			x = cbind(
				s11 * rhs[, 1L] + s12 * rhs[, 2L],
				s12 * rhs[, 1L] + s22 * rhs[, 2L]
			),
			Sig = Sig
		))
	}
	out <- ae_row_solve_cpp(Gflat, L, rhs, .ae_threads())
	for (i in out$bad) {
		g <- matrix(Gflat[i, ], R, R) + L
		g <- (g + t(g)) / 2
		Si <- .ae_safe_inverse(g)
		out$Sig[, , i] <- Si
		out$x[i, ] <- Si %*% rhs[i, ]
	}
	list(x = out$x, Sig = out$Sig)
}

# log determinants of the n small positive definite matrices of an (R, R, n) array
.ae_mf_logdet_rows <- function(A) {
	R <- dim(A)[1L]; n <- dim(A)[3L]
	if (R == 1L) return(log(A[1L, 1L, ]))
	if (R == 2L) return(log(A[1L, 1L, ] * A[2L, 2L, ] - A[1L, 2L, ] * A[2L, 1L, ]))
	vapply(seq_len(n), function(i) {
		as.numeric(determinant(matrix(A[, , i], R, R), logarithm = TRUE)$modulus)
	}, numeric(1))
}


# var(u_i' v_j) for every pair under independent Gaussian q, from the R x R row covariances Sig (senders)
# and Om (receivers)
.ae_mf_prod_var <- function(U, V, Sig, Om) {
	UU <- .ae_mf_outer_rows(U); VV <- .ae_mf_outer_rows(V)
	SG <- .ae_mf_array_to_rows(Sig); OM <- .ae_mf_array_to_rows(Om)
	tcrossprod(UU, OM) + tcrossprod(SG, VV) + tcrossprod(SG, OM)
}

# the same for an undirected network: P_ij = f_i' S f_j with the signs `sg`,
#   var = fhat_i' S Sig_j S fhat_i + fhat_j' S Sig_i S fhat_j + tr(Sig_i S Sig_j S)
.ae_mf_prod_var_sym <- function(Fm, sg, Sig) {
	R <- ncol(Fm)
	ss <- tcrossprod(sg)[cbind(rep(seq_len(R), times = R), rep(seq_len(R), each = R))]
	FF <- .ae_mf_outer_rows(Fm)
	SR <- .ae_mf_array_to_rows(Sig)
	SG <- sweep(SR, 2L, ss, "*")
	tcrossprod(FF, SG) + tcrossprod(SG, FF) + tcrossprod(SR, SG)
}


# the precision blocks (uu, vv, uv) of a prior
.ae_mf_prior_blocks <- function(prior, R) {
	if (identical(prior$kind, "joint")) {
		Lam <- prior$Lam
		iu <- seq_len(R); iv <- R + seq_len(R)
		return(list(
			uu = Lam[iu, iu, drop = FALSE],
			vv = Lam[iv, iv, drop = FALSE],
			uv = Lam[iu, iv, drop = FALSE]
		))
	}
	if (prior$kind %in% c("scalar", "columns")) {
		return(list(
			uu = diag(1 / rep_len(prior$tau, R), R),
			vv = diag(1 / rep_len(prior$tau, R), R),
			uv = matrix(0, R, R)
		))
	}
	list(uu = diag(1 / prior$su, R), vv = diag(1 / prior$sv, R), uv = matrix(0, R, R))
}

# the second moments of q the scales are updated from: the stacked second
# moment SE of (u_i, v_i) for the joint prior, the per-column sums otherwise
.ae_mf_second_moments <- function(S, R) {
	if (!is.null(S$F)) {
		return(list(
			total = sum(S$F^2) + sum(apply(S$Sig, 3L, function(s) sum(diag(s)))),
			n = nrow(S$F) * R,
			col = colSums(S$F^2) + vapply(seq_len(R), function(k) sum(S$Sig[k, k, ]), 0),
			rows = nrow(S$F)
		))
	}
	su <- colSums(S$U^2) + vapply(seq_len(R), function(k) sum(S$Sig[k, k, ]), 0)
	sv <- colSums(S$V^2) + vapply(seq_len(R), function(k) sum(S$Om[k, k, ]), 0)
	out <- list(su = su, sv = sv, nu = nrow(S$U), nv = nrow(S$V))
	if (identical(S$prior$kind, "joint")) {
		SE <- crossprod(cbind(S$U, S$V))
		iu <- seq_len(R); iv <- R + seq_len(R)
		SE[iu, iu] <- SE[iu, iu] + apply(S$Sig, c(1L, 2L), sum)
		SE[iv, iv] <- SE[iv, iv] + apply(S$Om, c(1L, 2L), sum)
		out$SE <- (SE + t(SE)) / 2
	}
	out
}

# the variational update of the scale(s) of the prior from the second moments
.ae_mf_prior_update <- function(S, R) {
	prior <- S$prior
	sm <- .ae_mf_second_moments(S, R)
	if (identical(prior$kind, "scalar")) {
		prior$tau <- max((prior$suv0 + sm$total) / (sm$n + prior$kappa0), 1e-10)
	} else if (identical(prior$kind, "joint")) {
		prior$Suv <- (prior$psi + sm$SE) / (sm$nu + prior$kappa0)
		prior$Suv <- (prior$Suv + t(prior$Suv)) / 2
		prior$Lam <- .ae_safe_inverse(prior$Suv)
	} else {
		prior$su <- pmax((prior$suv0 + sm$su) / (sm$nu + prior$kappa0), 1e-10)
		prior$sv <- pmax((prior$suv0 + sm$sv) / (sm$nv + prior$kappa0), 1e-10)
	}
	prior
}


# the conditional covariances of the factor rows at fixed means (the start)
.ae_mf_cov0 <- function(U, V, C, Luu, Lvv) {
	R <- ncol(U)
	Gu <- C %*% .ae_mf_outer_rows(V)
	Gv <- crossprod(C, .ae_mf_outer_rows(U))
	list(
		Sig = .ae_mf_row_solve(Gu, Luu, matrix(0, nrow(U), R))$Sig,
		Om = .ae_mf_row_solve(Gv, Lvv, matrix(0, nrow(V), R))$Sig
	)
}

# sweeps for a directed or bipartite network at the weights C and the targets
# Rbar, with the scales fixed: all senders given the receivers' means and
# covariances, then all receivers given the senders'. the means and covariances
# enter the other block's system through the second moment vhat vhat' + Om
.ae_mf_sweeps <- function(Rbar, C, U, V, Sig, Om, prior, inner = 6L, tol = 1e-9) {
	R <- ncol(U)
	pb <- .ae_mf_prior_blocks(prior, R)
	joint <- identical(prior$kind, "joint")
	RC <- Rbar * C
	RC[C <= 0] <- 0
	for (it in seq_len(inner)) {
		U0 <- U; V0 <- V
		EVV <- .ae_mf_outer_rows(V) + .ae_mf_array_to_rows(Om)
		rhs <- RC %*% V
		if (joint) rhs <- rhs - V %*% t(pb$uv)
		su <- .ae_mf_row_solve(C %*% EVV, pb$uu, rhs)
		U <- su$x; Sig <- su$Sig
		EUU <- .ae_mf_outer_rows(U) + .ae_mf_array_to_rows(Sig)
		rhs <- crossprod(RC, U)
		if (joint) rhs <- rhs - U %*% pb$uv
		sv <- .ae_mf_row_solve(crossprod(C, EUU), pb$vv, rhs)
		V <- sv$x; Om <- sv$Sig
		if (max(abs(U - U0), abs(V - V0)) < tol) break
	}
	list(U = U, V = V, Sig = Sig, Om = Om, sweeps = it)
}

# the same for an undirected network: P_ij = f_i' S f_j, the rows updated in
# turn (each row is the exact conditional maximiser given the others), one
# scalar scale. the weights C are those of the unordered dyads
.ae_mf_sweeps_sym <- function(Rbar, C, Fm, sg, Sig, prior, inner = 6L, tol = 1e-9) {
	n <- nrow(Fm); R <- ncol(Fm)
	Cn <- C; diag(Cn) <- 0
	RC <- Rbar * Cn
	RC[Cn <= 0] <- 0
	ridge <- diag(1 / prior$tau, R)
	ss <- tcrossprod(sg)[cbind(rep(seq_len(R), times = R), rep(seq_len(R), each = R))]
	for (it in seq_len(inner)) {
		F0 <- Fm
		Fs <- sweep(Fm, 2L, sg, "*")
		EFF <- .ae_mf_outer_rows(Fs) + sweep(.ae_mf_array_to_rows(Sig), 2L, ss, "*")
		Gf <- Cn %*% EFF
		rhs <- RC %*% Fs
		for (i in seq_len(n)) {
			Si <- .ae_safe_inverse(matrix(Gf[i, ], R, R) + ridge)
			fi <- as.vector(Si %*% rhs[i, ])
			Fm[i, ] <- fi
			Sig[, , i] <- Si
			fs_new <- sg * fi
			eff_new <- fs_new[rep(seq_len(R), times = R)] * fs_new[rep(seq_len(R), each = R)] +
				ss * as.vector(Si)
			Gf <- Gf + tcrossprod(Cn[, i], eff_new - EFF[i, ])
			rhs <- rhs + tcrossprod(RC[, i], fs_new - Fs[i, ])
			EFF[i, ] <- eff_new
			Fs[i, ] <- fs_new
		}
		if (max(abs(Fm - F0)) < tol) break
	}
	list(F = Fm, Sig = Sig, sweeps = it)
}


.ae_mf_logdet <- function(A) {
	ch <- tryCatch(chol(A), error = .lame_halt_through(function(e) NULL))
	if (!is.null(ch)) return(2 * sum(log(diag(ch))))
	as.numeric(determinant((A + t(A)) / 2, logarithm = TRUE)$modulus)
}

# the variance of the additive part of the predictor of every cell from the
# covariance `Sc` of the stacked actor effects (.ae_acov())
.ae_mf_vact <- function(Sc, ab) {
	nr <- ab$nr
	dg <- Sc$dg
	if (identical(ab$kind, "symmetric")) return(outer(dg, dg, "+") + 2 * Sc$full)
	outer(dg[seq_len(nr)], dg[nr + seq_len(ab$nc)], "+") + 2 * Sc$cross
}

# factor part of the objective with the scales integrated out: the entropy of q (up to a constant) plus
# the expected log prior of the rows under the inverse-Wishart (inverse-gamma) hyperprior, -(df + n) / 2 log |Psi + SE|
.ae_mf_factor_term <- function(S, R) {
	sm <- .ae_mf_second_moments(S, R)
	pr <- S$prior
	if (!is.null(S$F)) {
		return(
			-0.5 * (pr$kappa0 + sm$n) * log(pr$suv0 + sm$total) +
				0.5 * sum(.ae_mf_logdet_rows(S$Sig))
		)
	}
	ent <- 0.5 * (sum(.ae_mf_logdet_rows(S$Sig)) + sum(.ae_mf_logdet_rows(S$Om)))
	if (identical(pr$kind, "joint")) {
		return(-0.5 * (pr$kappa0 + sm$nu) * .ae_mf_logdet(pr$psi + sm$SE) + ent)
	}
	-0.5 * (pr$kappa0 + sm$nu) * sum(log(pr$suv0 + sm$su)) -
		0.5 * (pr$kappa0 + sm$nv) * sum(log(pr$suv0 + sm$sv)) + ent
}

# KL divergences of q from the priors at the plug-in scales, for the actor effects (covariance `Sc`,
# means `m_s`, prior mean `mu0`, precision `Lam`) and the factor rows
.ae_mf_kl_actors <- function(Sc, m_s, mu0, Lam) {
	d <- m_s - mu0
	0.5 * (.ae_acov_trace(Lam, Sc) + sum(d * .ae_prec_mult(Lam, d)) - length(d) -
			.ae_prec_logdet(Lam) - .ae_acov_logdet(Sc))
}
.ae_mf_kl_factors <- function(S, R) {
	pr <- S$prior
	sm <- .ae_mf_second_moments(S, R)
	if (!is.null(S$F)) {
		n <- nrow(S$F)
		if (identical(pr$kind, "columns")) {
			return(
				0.5 * (sum(sm$col / pr$tau) - n * R + n * sum(log(pr$tau)) -
						sum(.ae_mf_logdet_rows(S$Sig)))
			)
		}
		return(
			0.5 * (sm$total / pr$tau - n * R + n * R * log(pr$tau) -
					sum(.ae_mf_logdet_rows(S$Sig)))
		)
	}
	nu <- sm$nu; nv <- sm$nv
	ld <- sum(.ae_mf_logdet_rows(S$Sig)) + sum(.ae_mf_logdet_rows(S$Om))
	if (identical(pr$kind, "joint")) {
		Lam <- pr$Lam
		W <- cbind(S$U, S$V)
		quad <- sum((W %*% Lam) * W) +
			sum(Lam[seq_len(R), seq_len(R)] * apply(S$Sig, c(1L, 2L), sum)) +
			sum(Lam[R + seq_len(R), R + seq_len(R)] * apply(S$Om, c(1L, 2L), sum))
		return(0.5 * (quad - 2 * R * nu + nu * .ae_mf_logdet(pr$Suv) - ld))
	}
	0.5 * (sum(sm$su / pr$su) + sum(sm$sv / pr$sv) - R * (nu + nv) +
			nu * sum(log(pr$su)) + nv * sum(log(pr$sv)) - ld)
}


# an undirected or directed effect block K whose n x n blocks are each A[k, l] I + B[k, l] 11'
# (equal weights on every cell off the diagonal, none missing there): K^-1 = P (x) I + Q (x) 11'
# with P = A^-1 and Q = -(A + n B)^-1 B A^-1, and the eigenvalues of K are those of A (n - 1
# times) and of A + n B. the blocks are read from the upper triangle, as chol() reads K. NULL for
# any other block
.ae_mf_kron <- function(K) {
	if (!(K$kind %in% c("directed", "symmetric"))) return(NULL)
	n <- K$nr
	m <- if (identical(K$kind, "directed")) 2L else 1L
	if (n < 3L) return(NULL)
	Kd <- .ae_ak_dense(K)
	A <- Bm <- matrix(0, m, m)
	for (k in seq_len(m)) for (l in k:m) {
		blk <- Kd[(k - 1L) * n + seq_len(n), (l - 1L) * n + seq_len(n)]
		off <- blk[2L, 1L]
		dg <- blk[1L, 1L]
		if (!all(diag(blk) == dg)) return(NULL)
		diag(blk) <- off
		if (!all(blk == off)) return(NULL)
		A[k, l] <- A[l, k] <- dg - off
		Bm[k, l] <- Bm[l, k] <- off
	}
	AnB <- A + n * Bm
	ev <- c(eigen(A, symmetric = TRUE, only.values = TRUE)$values, eigen(AnB, symmetric = TRUE, only.values = TRUE)$values)
	if (!all(is.finite(ev)) || !all(ev > 0)) return(NULL)
	P <- solve(A)
	Q <- -solve(AnB, Bm %*% P)
	list(n = n, m = m, P = (P + t(P)) / 2, Q = (Q + t(Q)) / 2, ev = ev)
}

# the matrix P (x) I + Q (x) 11' of .ae_mf_kron()
.ae_mf_kron_full <- function(kr) {
	kronecker(kr$Q, matrix(1, kr$n, kr$n)) + kronecker(kr$P, diag(kr$n))
}

# log determinant of P (x) I + Q (x) 11' (eigenvalues those of P, n - 1 times, and of P + n Q),
# NA unless both are positive definite
.ae_mf_kron_logdet <- function(kr) {
	ld <- function(M) {
		ch <- tryCatch(chol(M), error = .lame_halt_through(function(e) NULL))
		if (is.null(ch)) NA_real_ else 2 * sum(log(diag(ch)))
	}
	(kr$n - 1L) * ld(kr$P) + ld(kr$P + kr$n * kr$Q)
}

# the effect covariance `Sc` with the closed form of its precision `K` when K has one
# (.ae_mf_kron())
.ae_mf_acov_kron <- function(Sc, K) {
	kr <- .ae_mf_kron(K)
	if (!is.null(kr)) Sc$kron <- kr
	Sc
}

# the effect covariances `A` and `B` mixed a fraction `rho` of the way (.ae_acov_mix()) with the log
# determinant; two covariances in closed form mix their factors P and Q, which keeps the form
.ae_mf_acov_mix <- function(A, B, rho) {
	ka <- A$kron
	kb <- B$kron
	if (!is.null(ka) && !is.null(kb) && ka$n == kb$n && ka$m == kb$m) {
		mix <- function(x, y) x + rho * (y - x)
		kr <- list(n = ka$n, m = ka$m, P = mix(ka$P, kb$P), Q = mix(ka$Q, kb$Q))
		ld <- .ae_mf_kron_logdet(kr)
		if (is.finite(ld)) {
			out <- .ae_acov_dense(.ae_mf_kron_full(kr), A)
			out$kron <- kr
			out$ld <- ld
			return(out)
		}
	}
	.ae_acov_keep_logdet(.ae_acov_mix(A, B, rho))
}

# the inverse of the penalised information of (mu, beta | effects | gamma) in the form of
# .ae_eb_system_inverse() with `schur`, for an effect block in closed form (.ae_mf_kron()): the
# algebra of .ae_eb_inverse_pair() with K^-1 from that form. NULL where the block has no closed
# form or where the pivots of the matrix could fail the dense routine's test (they lie within the
# range of its eigenvalues), so that routine takes the system as it does today
.ae_mf_system_kron <- function(ctx, Lam) {
	K <- .ae_ak_build(ctx, Lam)
	kr <- .ae_mf_kron(K)
	if (is.null(kr)) return(NULL)
	pa <- ctx$pa
	pg <- ctx$pg
	Dinv <- .ae_mf_kron_full(kr)
	cb <- .ae_eb_coef_blocks(ctx, Lam)
	B <- cb$B; Hrr <- cb$Hrr
	BD <- B %*% Dinv
	Sg <- Hrr - tcrossprod(BD, B)
	chS <- tryCatch(chol((Sg + t(Sg)) / 2), error = .lame_halt_through(function(e) NULL))
	if (is.null(chS)) return(NULL)
	pv <- c(range(kr$ev), diag(chS)^2)
	if (!(min(pv) > 1e-12 * max(pv))) return(NULL)
	Srr <- chol2inv(chS)
	s <- ctx$i_s
	r <- c(ctx$i_th, ctx$i_g)
	# the covariance of alpha: K^-1 + Gm Srr Gm', Gm the effects' loadings on (mu, beta, gamma)
	Gm <- t(BD)
	if (pg > 0L) Gm[, pa + seq_len(pg)] <- Gm[, pa + seq_len(pg)] + ctx$M
	GS <- Gm %*% Srr
	n <- kr$n
	ia <- seq_len(n)
	ib <- n + ia
	Sc <- .ae_acov_dense(Dinv, ctx)
	Sc$kron <- kr
	list(
		solve = function(rhs) {
			xr <- as.vector(Srr %*% (rhs[r] - BD %*% rhs[s]))
			x <- numeric(length(rhs))
			x[r] <- xr
			x[s] <- as.vector(Dinv %*% rhs[s]) - as.vector(crossprod(BD, xr))
			x
		},
		css = list(
			dg = diag(Dinv) + rowSums(GS * Gm),
			pair = if (identical(ctx$kind, "directed")) Dinv[cbind(ia, ib)] + rowSums(GS[ia, , drop = FALSE] * Gm[ib, , drop = FALSE])
		),
		Sc = Sc
	)
}


# penalised solve of (mu, beta, actor effects, gamma) at the expected weights and working response, with
# the conditional covariance `Sc` of the effects; no Laplace correction, since q's variance is in the weights
.ae_mf_actor_step <- function(ctx, ab, Omat, st, sab, cross = NULL) {
	nr <- ctx$nr; nc <- ctx$nc; pg <- ctx$pg
	nu <- ab$nu
	sym <- identical(ab$kind, "symmetric")
	Lam <- .ae_eb_precision(sab, ab)
	r <- .ae_eb_rhs(ctx, Omat, st)
	g0 <- r$g0; rs <- r$rs; cs <- r$cs
	if (!is.null(Omat)) {
		# the information of a pair couples a cell to the product of the other cell of its dyad
		if (!is.null(cross)) {
			g0 <- g0 - ae_bcd_gtc_cpp(numeric(nr), numeric(nc), t(Omat), cross$gmc)
			wo2 <- cross$Csum * t(Omat)
			rs <- rs - rowSums(wo2); cs <- cs - colSums(wo2)
		}
	}
	rhs <- c(nu * g0, if (sym) nu * (rs + cs) else c(rs, cs), numeric(pg))
	s <- ctx$i_s
	# an effect block in closed form is not factorised (.ae_mf_system_kron())
	inv <- .ae_mf_system_kron(ctx, Lam)
	if (is.null(inv)) inv <- .ae_eb_system_inverse(ctx, Lam)
	x <- inv$solve(rhs)
	gam <- x[ctx$i_g]
	alpha <- x[s] - if (pg > 0L) as.vector(ctx$M %*% gam) else 0
	list(
		theta = x[ctx$i_th],
		a = x[s][seq_len(nr)],
		b = if (sym) x[s][seq_len(nr)] else x[s][nr + seq_len(nc)],
		gamma = gam,
		alpha = alpha,
		Sc = inv$Sc,
		sab_new = .ae_eb_update_sab(ab, alpha, inv$css)
	)
}


# the constants of the model the iteration shares: the data, the design, the
# prior state of the effects, the rank and the quadrature. `hyper` overrides
# the factor prior (development only): kind ("joint", "diag"), suv0 and kappa0
.ae_mf_context <- function(prep, ab, R, link, quad = 9L, hyper = NULL, pair = NULL) {
	nr <- prep$nr; nc <- prep$nc; Tt <- prep$Tt; p <- prep$p_dyad
	y <- prep$Yarr; X <- prep[["X"]]
	suv0 <- .ae_uv_prior_scale(y, if (identical(link, "identity")) "normal" else "binary")
	kappa0 <- 2 * R + 2
	# the stacked rows of a directed network take the inverse-Wishart prior of ame() and lame() (R/uv_prior.R);
	# the per-column scales of the other kinds keep the constants of the mode
	uvp <- if (R > 0L && identical(ab$kind, "directed")) {
		.lame_uv_prior(
			y,
			if (identical(link, "identity")) "normal" else if (identical(link, "log")) "poisson" else "binary",
			R
		)
	}
	suv_joint <- if (!is.null(uvp)) uvp$scale else if (identical(link, "identity")) .lame_uv_prior_scale(y, "normal") else suv0
	kappa0_joint <- if (!is.null(uvp)) uvp$df else .lame_uv_prior_df(R)
	psi_joint <- if (!is.null(uvp)) uvp$psi else kappa0_joint * suv_joint
	if (!is.null(hyper$suv0)) suv0 <- suv_joint <- hyper$suv0
	if (!is.null(hyper$kappa0)) kappa0 <- kappa0_joint <- hyper$kappa0
	if (!is.null(hyper$suv0) || !is.null(hyper$kappa0)) psi_joint <- kappa0_joint * suv_joint
	cx <- list(
		nr = nr,
		nc = nc,
		Tt = Tt,
		p = p,
		y = y,
		X = X,
		obs = is.finite(y),
		obs_dyad = rowSums(is.finite(y), dims = 2L) > 0,
		xmat = if (p > 0L) matrix(aperm(X, c(1L, 2L, 4L, 3L)), nr * nc * Tt, p),
		# mean cross product, over the observed cells, of the columns the coefficients multiply (the constant
		# first): the size of a step of the coefficients is the root mean square move of the predictor (.fast_mf_residual)
		theta_gram = .fast_mf_theta_gram(if (p > 0L) matrix(aperm(X, c(1L, 2L, 4L, 3L)), nr * nc * Tt, p), is.finite(y)),
		ab = ab,
		nu = ab$nu,
		sym = identical(ab$kind, "symmetric"),
		M = .ae_eb_mean_design(ab),
		R = R,
		link = link,
		quad = quad,
		pln = identical(link, "log"),
		gauss = identical(link, "identity"),
		has_ve = link %in% c("log", "identity"),
		n_obs = sum(is.finite(y)),
		# response scale the iteration residual is measured in
		ysd = if (identical(link, "identity")) max(stats::sd(y[is.finite(y)]), .Machine$double.eps) else 1,
		suv_joint = suv_joint,
		suv0 = suv0,
		kappa0 = kappa0,
		kappa0_joint = kappa0_joint,
		psi_joint = psi_joint,
		joint = identical(ab$kind, "directed") && !identical(hyper$kind, "diag")
	)
	# dyadic correlation of a directed probit fit: pairs of cells (R/ame_als_pair.R)
	if (!is.null(pair) && identical(ab$kind, "directed") && identical(link, "probit")) {
		cx$pair <- .ae_pair_context(y)
		cx$pair_quad <- if (is.null(pair$quad)) 5L else pair$quad
		cx$pair_rho0 <- pair$rho
		cx$pair_update <- !isFALSE(pair$update)
	}
	# pairs of a directed normal network are bivariate normal in closed form (R/ame_als_gauss_pair.R)
	if (!is.null(pair) && identical(ab$kind, "directed") && identical(link, "identity")) {
		cx$pair <- .ae_pair_context(y)
		cx$pair_quad <- 0L
		cx$pair_rho0 <- pair$rho
		cx$pair_update <- !isFALSE(pair$update)
	}
	cx
}

# restart a factor column the mode set to zero (a zero column stays zero under the product updates) from a
# ridge-penalised rank-one ALS fit to the cell scores at the mode; the variational iteration keeps it only
# where it raises the lower bound
.ae_mf_reseed <- function(cx, S, fit) {
	R <- cx$R
	nrm <- if (cx$sym) sqrt(colSums(S$F^2)) else sqrt(colSums(S$U^2)) * sqrt(colSums(S[["V"]]^2))
	dead <- which(!(nrm > 1e-6 * max(nrm)))
	if (!length(dead) || !is.finite(max(nrm)) || max(nrm) <= 0) return(S)
	pr <- .ae_mf_predictor(cx, S)
	tm <- .ae_pln_terms(cx$y, pr$eta, S$ve)
	sc <- tm$s; sc[!is.finite(sc)] <- 0
	wc <- tm$w; wc[!is.finite(wc)] <- 0
	Sc <- rowSums(sc, dims = 2L); Wc <- rowSums(wc, dims = 2L)
	s0 <- if (cx$sym) mean(S$prior$tau) else (sum(fit$U^2) + sum(fit[["V"]]^2)) / (2 * nrow(fit$U) * R)
	lam <- 1 / max(s0, 1e-3)
	if (cx$sym) {
		Sc <- (Sc + t(Sc)) / 2; Wc <- (Wc + t(Wc)) / 2; diag(Sc) <- 0; diag(Wc) <- 0
		for (k in dead) {
			eg <- eigen(Sc, symmetric = TRUE)
			top <- which.max(abs(eg$values))
			sg <- if (eg$values[top] < 0) -1 else 1
			f <- eg$vectors[, top] * sqrt(max(s0, 1e-3) * nrow(Sc))
			for (it in 1:10) f <- sg * as.vector(Sc %*% f) / (lam + as.vector(Wc %*% f^2))
			S$F[, k] <- f; S$sg[k] <- sg
		}
		S$Sig <- .ae_mf_sym_sig(S, Wc, R)
		return(S)
	}
	for (k in dead) {
		sv <- svd(Sc, 1, 1)
		v <- sv$v[, 1L] * sqrt(max(s0, 1e-3) * length(sv$v[, 1L]))
		u <- numeric(nrow(Sc))
		for (it in 1:10) {
			u <- as.vector(Sc %*% v) / (lam + as.vector(Wc %*% v^2))
			v <- as.vector(crossprod(Sc, u)) / (lam + as.vector(crossprod(Wc, u^2)))
		}
		S$U[, k] <- u; S[["V"]][, k] <- v
	}
	pb <- .ae_mf_prior_blocks(S$prior, R)
	cv <- .ae_mf_cov0(S$U, S[["V"]], Wc, pb$uu, pb$vv)
	S$Sig <- cv$Sig; S$Om <- cv$Om
	S
}

# the column means of the factors are additive effects: with ubar, vbar the means of the rows of U and V,
#   u_i' v_j = (u_i - ubar)' (v_j - vbar) + (u_i - ubar)' vbar + ubar' (v_j - vbar) + ubar' vbar,
# and the start moves them into the row effects, the column effects and the intercept, which leaves every
# predictor as it is. the mode can hold the row effects in a factor with nearly constant receiver loadings
# and the row-effect variance at its floor; q factorises the effects from the factors, so the variational
# iteration cannot move them back from there and stops at a far lower bound, with the coefficients of the
# row covariates about 5 percent low. the effect covariance takes its EM image at the moved effects
.ae_mf_centre <- function(cx, S, C0) {
	ab <- cx$ab
	ubar <- colMeans(S$U); vbar <- colMeans(S$V)
	S$U <- sweep(S$U, 2L, ubar); S$V <- sweep(S$V, 2L, vbar)
	S$a <- S$a + as.vector(S$U %*% vbar)
	S$b <- S$b + as.vector(S$V %*% ubar)
	S$mu <- S$mu + sum(ubar * vbar)
	alpha <- c(S$a, S$b)
	if (!is.null(cx$M)) alpha <- alpha - as.vector(cx$M %*% S$gamma)
	S$sab <- .ae_eb_update_sab(ab, alpha, list(dg = S$Sc$dg, pair = if (identical(ab$kind, "directed")) diag(S$Sc$cross)))
	K0 <- .ae_ak_build(.ae_ak_ctx(C0, ab), .ae_eb_precision(S$sab, ab))
	S$Sc <- .ae_mf_acov_kron(.ae_ak_inverse(K0), K0)
	S$vact <- .ae_mf_vact(S$Sc, ab)
	S
}
# the coefficients, actor effects and effect covariance of a variational state, at the point estimate `fit`
.ae_mf_point_state <- function(fit) {
	list(
		mu = fit$mu,
		beta = as.numeric(fit$beta),
		a = as.numeric(fit$a),
		b = as.numeric(fit$b),
		gamma = as.numeric(fit$gamma),
		sab = fit$sab
	)
}
# the row covariances of the factors of a symmetric state `S` under the cell information `Cw` (the signed
# factors F sg against the column prior scales tau)
.ae_mf_sym_sig <- function(S, Cw, R) {
	Fs <- sweep(S$F, 2L, S$sg, "*")
	.ae_mf_row_solve(Cw %*% .ae_mf_outer_rows(Fs), diag(1 / S$prior$tau, R), matrix(0, nrow(Fs), R))$Sig
}

# start at the mode, with the covariances it implies at its Fisher weights
.ae_mf_init <- function(cx, fit, W0) {
	ab <- cx$ab; R <- cx$R
	W0[!is.finite(W0)] <- 0
	C0 <- rowSums(W0, dims = 2L)
	S <- .ae_mf_point_state(fit)
	# noise variance of a count or normal cell, a hyperparameter of the state
	if (cx$has_ve) S$ve <- fit$ve
	K0 <- .ae_ak_build(.ae_ak_ctx(C0, ab), .ae_eb_precision(S$sab, ab))
	S$Sc <- .ae_mf_acov_kron(.ae_ak_inverse(K0), K0)
	S$vact <- .ae_mf_vact(S$Sc, ab)
	if (R == 0L) return(S)
	if (cx$sym) {
		S$sg <- ifelse(fit$L < 0, -1, 1)
		S$F <- sweep(fit$U, 2L, sqrt(abs(fit$L)), "*")
		S$prior <- list(
			kind = "scalar",
			tau = fit$sig2_u[1L],
			suv0 = cx$suv0,
			kappa0 = cx$kappa0
		)
		Cn <- C0; diag(Cn) <- 0
		S$Sig <- .ae_mf_sym_sig(S, Cn, R)
		return(if (cx$pln) .ae_mf_reseed(cx, S, fit) else S)
	}
	S$U <- fit$U; S$V <- fit[["V"]]
	S <- .ae_mf_centre(cx, S, C0)
	S$prior <- if (cx$joint) {
		sc <- c(fit$sig2_u, fit$sig2_v)
		list(
			kind = "joint",
			Suv = diag(sc, 2L * R),
			Lam = diag(1 / sc, 2L * R),
			psi = cx$psi_joint * diag(2L * R),
			suv0 = cx$suv0,
			kappa0 = cx$kappa0_joint
		)
	} else {
		list(
			kind = "diag",
			su = fit$sig2_u,
			sv = fit$sig2_v,
			suv0 = cx$suv0,
			kappa0 = cx$kappa0
		)
	}
	pb <- .ae_mf_prior_blocks(S$prior, R)
	cv <- .ae_mf_cov0(S$U, S$V, C0, pb$uu, pb$vv)
	S$Sig <- cv$Sig; S$Om <- cv$Om
	if (cx$pln) .ae_mf_reseed(cx, S, fit) else S
}

# mean of the multiplicative term (NULL at rank 0) and the variance of every pair's product
.ae_mf_product <- function(cx, S) {
	if (cx$R == 0L) return(NULL)
	if (cx$sym) tcrossprod(sweep(S$F, 2L, S$sg, "*"), S$F) else tcrossprod(S$U, S$V)
}
.ae_mf_vprod <- function(cx, S) {
	if (cx$R == 0L) return(0)
	if (cx$sym) .ae_mf_prod_var_sym(S$F, S$sg, S$Sig) else .ae_mf_prod_var(S$U, S$V, S$Sig, S$Om)
}

# the mean and the variance of the predictor of every cell at a state, and the mean of the product
.ae_mf_predictor <- function(cx, S) {
	Pm <- .ae_mf_product(cx, S)
	lin <- S$mu + outer(S$a, S$b, "+")
	if (cx$R > 0L) lin <- lin + Pm
	eta <- array(lin, c(cx$nr, cx$nc, cx$Tt))
	if (!is.null(cx$xmat)) eta <- eta + as.vector(cx$xmat %*% S$beta)
	Vt <- S$vact
	if (cx$R > 0L) Vt <- Vt + .ae_mf_vprod(cx, S)
	list(Pm = Pm, eta = eta, Vt = Vt)
}

# quadrature at a state: the expected working problem of every cell, or of every dyad's pair of cells
# under a dyadic correlation (R/ame_als_pair.R)
.ae_mf_evaluate <- function(cx, S, pr = NULL) {
	# the predictor depends only on the means and covariances, so a normal pair fit reuses it at another correlation
	if (is.null(pr)) pr <- .ae_mf_predictor(cx, S)
	V3 <- array(pr$Vt, c(cx$nr, cx$nc, cx$Tt))
	if (is.null(cx$pair)) {
		wk <- .ae_mf_cells(cx$y, pr$eta, V3, cx$link, cx$quad, ve = S$ve, kin = cx$kin)
		return(list(wk = wk, Pm = pr$Pm, ell = sum(wk$ell), eta = pr$eta, V = pr$Vt, ve = S$ve))
	}
	pe <- if (cx$gauss) .ae_gauss_pair_cells(cx, S, pr$eta, V3, S$rho) else .ae_pair_cells(cx, S, pr$eta, V3, S$rho)
	list(
		wk = pe$wk,
		Pm = pr$Pm,
		ell = sum(pe$wk$ell),
		eta = pr$eta,
		V = pr$Vt,
		pair = pe$pair,
		ve = S$ve,
		pr = if (cx$gauss) pr
	)
}

# objective the iteration climbs: the expected log likelihood, minus the KL of the effects at the reference
# covariance `sab_ref`, plus the factor part with the scales integrated out
# fixed = TRUE: the factor part at fixed scales (.ae_mf_factor_term_fixed; .ae_mf_merit_fixed)
.ae_mf_merit <- function(cx, S, ev, sab_ref, fixed = FALSE) {
	Lam_s <- .ae_eb_precision(sab_ref, cx$ab)
	d <- c(S$a, if (!cx$sym) S$b)
	if (!is.null(cx$M)) d <- d - as.vector(cx$M %*% S$gamma)
	kl_s <- 0.5 * (.ae_acov_trace(Lam_s, S$Sc) + sum(d * .ae_prec_mult(Lam_s, d)) -
			.ae_acov_logdet(S$Sc))
	cx$nu * ev$ell - kl_s + (if (fixed) .ae_mf_factor_term_fixed(S, cx$R) else if (cx$R > 0L) .ae_mf_factor_term(S, cx$R) else 0) +
		(if (cx$has_ve) .ae_pln_ve_logprior(S$ve, cx$ab$ve_prior) else 0) - 0.5 * .ae_eb_coef_penalty(S, cx$ab)
}

# evidence lower bound at the plug-in scales (hyperpriors left out): expected log likelihood less the KL
# of the effects and factors from their priors, plus the log density of the coefficient prior
.ae_mf_elbo <- function(cx, S, ev) {
	Lam_s <- .ae_eb_precision(S$sab, cx$ab)
	mu0 <- if (!is.null(cx$M)) as.vector(cx$M %*% S$gamma) else 0
	kl_a <- .ae_mf_kl_actors(S$Sc, c(S$a, if (!cx$sym) S$b), mu0, Lam_s)
	kl_f <- if (cx$R > 0L) .ae_mf_kl_factors(S, cx$R) else 0
	ell <- cx$nu * ev$ell
	# the log density of the coefficient prior of a binary fit at the coefficients (up to its constant)
	lp <- -0.5 * .ae_eb_coef_penalty(S, cx$ab)
	list(elbo = ell - kl_a - kl_f + lp, ell = ell, kl_actors = kl_a, kl_factors = kl_f, coef_prior = lp)
}


# the conditional optimum of every block at the weights and response of the
# state's quadrature: the actor block (coefficients, effects, covariance of the
# effects, its own covariance update), then the factor sweeps at fixed scales
.ae_mf_target <- function(cx, S, ev, inner) {
	ab <- cx$ab; R <- cx$R
	Warr <- ev$wk$w
	wsum <- rowSums(Warr, dims = 2L)
	# under a dyadic correlation the additive block solves the pair normal equations (vector G and the cross
	# weights); the factor rows use the cell response, whose score is the exact pair score
	pair <- ev$pair
	Zst <- ev$wk$z
	if (!is.null(pair)) {
		Zst <- pair$G / Warr
		Zst[!(Warr > 0)] <- 0
	}
	st <- ae_bcd_stats_cpp(Warr, Zst, cx$X, cx$nr, cx$nc, cx$Tt, cx$p, .ae_threads())
	ctx <- .ae_eb_context(ab, st, wsum, cx$p)
	cross <- NULL
	if (!is.null(pair)) {
		cross <- .ae_pair_cross(cx, pair$cw)
		ctx <- .ae_pair_add_cross(ctx, cross)
	}
	stp <- .ae_mf_actor_step(ctx, ab, ev$Pm, st, S$sab, cross)
	tg <- list(
		theta = stp$theta,
		gamma = stp$gamma,
		a = stp$a,
		b = stp$b,
		Sc = stp$Sc,
		sab = stp$sab_new
	)
	# EM image of the noise variance of a count or normal cell, from the expected second moment of the noise
	if (cx$has_ve) tg$ve <- if (isTRUE(cx$ve_fixed)) S$ve else
		.ae_pln_ve_image(sum(ev$wk$ee), cx$n_obs, cx$nu, cx$ab$ve_prior, .ae_ve_floor(cx$ab))
	if (R > 0L) {
		phi <- matrix(st$gm %*% stp$theta, cx$nr, cx$nc)
		sz_f <- if (is.null(pair)) st$sz else rowSums(Warr * ev$wk$z, dims = 2L)
		Rbar <- ae_bcd_rbar_cpp(stp$a, stp$b, phi, 0, sz_f, wsum)
		if (cx$sym) {
			sw <- .ae_mf_sweeps_sym(Rbar, wsum, S$F, S$sg, S$Sig, S$prior, inner)
			tg$F <- sw$F; tg$Sig <- sw$Sig
			tg$Pm <- tcrossprod(sweep(tg$F, 2L, S$sg, "*"), tg$F)
		} else {
			sw <- .ae_mf_sweeps(Rbar, wsum, S$U, S$V, S$Sig, S$Om, S$prior, inner)
			tg$U <- sw$U; tg$V <- sw$V; tg$Sig <- sw$Sig; tg$Om <- sw$Om
			tg$Pm <- tcrossprod(tg$U, tg$V)
		}
	}
	tg
}

# the state a fraction `rho` of the way from S to the target
.ae_mf_blend <- function(cx, S, tg, rho) {
	mix <- function(x, y) x + rho * (y - x)
	B <- S
	B$mu <- mix(S$mu, tg$theta[1L]); B$beta <- mix(S$beta, tg$theta[-1L])
	B$a <- mix(S$a, tg$a); B$b <- mix(S$b, tg$b); B$gamma <- mix(S$gamma, tg$gamma)
	B$Sc <- .ae_mf_acov_mix(S$Sc, tg$Sc, rho)
	if (cx$has_ve) B$ve <- mix(S$ve, tg$ve)
	B$vact <- .ae_mf_vact(B$Sc, cx$ab)
	if (cx$R > 0L) {
		if (cx$sym) {
			B$F <- mix(S$F, tg$F)
		} else {
			B$U <- mix(S$U, tg$U); B$V <- mix(S$V, tg$V)
			B$Om <- mix(S$Om, tg$Om)
		}
		B$Sig <- mix(S$Sig, tg$Sig)
	}
	B
}
# the step of the effect covariance toward its target `tg$sab` by the fraction `rho` (held when cx$sab_fixed),
# and the largest relative change of its variances
.ae_mf_sab_step <- function(cx, sab, tg, rho) {
	sab_old <- sab
	if (!isTRUE(cx$sab_fixed)) sab <- sab + rho * (tg$sab - sab)
	list(sab = sab, change = max(abs(log(diag(sab) / diag(sab_old)))))
}

# EM update of the factor prior scales and the effect covariance at the state reached; returns the state
# and the largest relative change of a scale
.ae_mf_hyper <- function(cx, S, tg, rho) {
	ss <- .ae_mf_sab_step(cx, S$sab, tg, rho)
	S$sab <- ss$sab
	change <- ss$change
	if (cx$R > 0L) {
		old <- S$prior
		S$prior <- .ae_mf_prior_update(S, cx$R)
		scales <- function(pr) switch(
			pr$kind,
			joint = diag(pr$Suv),
			scalar = pr$tau,
			diag = c(pr$su, pr$sv)
		)
		change <- max(change, max(abs(log(scales(S$prior) / scales(old)))))
	}
	list(S = S, change = change)
}


# gauge of the factors: U -> U A, V -> V A^-T leaves the likelihood unchanged but not the prior and entropy
# terms. with the scales integrated out the objective along A is, for per-column scales,
#   f(A) = -(df + n_u) / 2 sum_k log(psi + [A' E_u A]_kk)
#          -(df + n_v) / 2 sum_k log(psi + [A^-1 E_v A^-T]_kk) + (n_u - n_v) log |det A|,
# and -(df + n) / 2 log |Psi + D SE D'| for the joint prior (D = diag(A', A^-1)). EM approaches its maximum
# very slowly, so it is taken directly; this does not change the fixed point
.ae_mf_gauge <- function(cx, S) {
	R <- cx$R
	if (R == 0L || cx$sym) return(S)
	pr <- S$prior
	Eu <- crossprod(S$U) + apply(S$Sig, c(1L, 2L), sum)
	Ev <- crossprod(S$V) + apply(S$Om, c(1L, 2L), sum)
	nu <- nrow(S$U); nv <- nrow(S$V)
	joint <- identical(pr$kind, "joint")
	if (joint) {
		SE <- crossprod(cbind(S$U, S$V))
		iu <- seq_len(R); iv <- R + seq_len(R)
		SE[iu, iu] <- Eu; SE[iv, iv] <- Ev
		SE <- (SE + t(SE)) / 2
	}
	fn <- function(A) {
		B <- tryCatch(solve(A), error = .lame_halt_through(function(e) NULL))
		if (is.null(B)) return(-Inf)
		if (joint) {
			D <- matrix(0, 2L * R, 2L * R)
			D[iu, iu] <- t(A); D[iv, iv] <- B
			return(-0.5 * (pr$kappa0 + nu) * .ae_mf_logdet(pr$psi + D %*% SE %*% t(D)))
		}
		du <- pr$suv0 + colSums(A * (Eu %*% A))
		dv <- pr$suv0 + rowSums((B %*% Ev) * B)
		-0.5 * (pr$kappa0 + nu) * sum(log(du)) - 0.5 * (pr$kappa0 + nv) * sum(log(dv)) +
			(nu - nv) * log(abs(det(A)))
	}
	gr <- function(A) {
		B <- solve(A)
		if (joint) {
			D <- matrix(0, 2L * R, 2L * R)
			D[iu, iu] <- t(A); D[iv, iv] <- B
			K <- SE %*% t(D) %*% .ae_safe_inverse(pr$psi + D %*% SE %*% t(D))
			return(-(pr$kappa0 + nu) * (K[iu, iu] - t(B %*% K[iv, iv] %*% B)))
		}
		du <- pr$suv0 + colSums(A * (Eu %*% A))
		dv <- pr$suv0 + rowSums((B %*% Ev) * B)
		-(pr$kappa0 + nu) * sweep(Eu %*% A, 2L, du, "/") +
			(pr$kappa0 + nv) * t(B) %*% sweep(B %*% Ev, 1L, dv, "/") %*% t(B) +
			(nu - nv) * t(B)
	}
	I <- diag(R)
	f0 <- fn(I)
	opt <- tryCatch(
		stats::optim(
			as.vector(I),
			function(x) -fn(matrix(x, R, R)),
			function(x) -as.vector(gr(matrix(x, R, R))),
			method = "BFGS",
			control = list(maxit = 200L, reltol = 1e-14)
		),
		error = .lame_halt_through(function(e) NULL)
	)
	if (is.null(opt) || !all(is.finite(opt$par))) return(S)
	A <- matrix(opt$par, R, R)
	if (!(-opt$value > f0 + 1e-12) || abs(det(A)) < 1e-8 || abs(det(A)) > 1e8) return(S)
	B <- solve(A)
	S$U <- S$U %*% A; S$V <- S$V %*% t(B)
	for (i in seq_len(nu)) S$Sig[, , i] <- t(A) %*% S$Sig[, , i] %*% A
	for (j in seq_len(nv)) S$Om[, , j] <- B %*% S$Om[, , j] %*% t(B)
	S
}


# covariance of a factor row from the information its own cells carry through the other side's means,
# (Lam + sum_j C_ij vhat_j vhat_j')^-1 with cavity weights C (.ae_mf_info_w); the mean-field covariance counts
# the predictor variance twice and understates the rows' second moments
.ae_mf_cavity_cov <- function(cx, S, C) {
	R <- cx$R
	pb <- .ae_mf_prior_blocks(S$prior, R)
	if (cx$sym) {
		Cn <- C; diag(Cn) <- 0
		Fs <- sweep(S$F, 2L, S$sg, "*")
		return(list(
			Sig = .ae_mf_row_solve(
				Cn %*% .ae_mf_outer_rows(Fs),
				pb$uu,
				matrix(0, nrow(Fs), R)
			)$Sig
		))
	}
	list(
		Sig = .ae_mf_row_solve(
			C %*% .ae_mf_outer_rows(S$V),
			pb$uu,
			matrix(0, nrow(S$U), R)
		)$Sig,
		Om = .ae_mf_row_solve(
			crossprod(C, .ae_mf_outer_rows(S$U)),
			pb$vv,
			matrix(0, nrow(S$V), R)
		)$Sig
	)
}

# the isotropic prior of the stacked rows of a directed network: one scale s for every coordinate and the
# correlation rho of a sender and a receiver coordinate of one actor
.ae_mf_prior_iso <- function(prior, R, s, rho) {
	Suv <- s * rbind(cbind(diag(R), rho * diag(R)), cbind(rho * diag(R), diag(R)))
	prior$Suv <- Suv
	prior$Lam <- .ae_safe_inverse(Suv)
	prior
}

# undirected sampler prior: interaction U L U' with L_r ~ N(0, 1) and column precisions psi_r ~ Gamma(1, rate 1/2).
# the likelihood sees f_r = sqrt(|L_r|) u_r with rows N(0, tau_r), tau_r = |L_r| / psi_r, whose prior is
# p(tau) = tau^-2 I(1 / (2 tau)), I(c) = (2 pi)^-1/2 - c exp(c^2 / 2) Phi(-c) (heavy tailed); I(c) uses its
# asymptotic series where the difference cancels
.ae_mf_sym_I <- function(cc) {
	out <- numeric(length(cc))
	big <- cc > 12
	if (any(big)) {
		c2 <- cc[big]^-2
		out[big] <- (2 * pi)^-0.5 * c2 * (1 - 3 * c2 + 15 * c2^2 - 105 * c2^3)
	}
	if (any(!big)) out[!big] <- (2 * pi)^-0.5 - cc[!big] * exp(cc[!big]^2 / 2 + stats::pnorm(-cc[!big], log.p = TRUE))
	pmax(out, 0)
}
.ae_mf_sym_logprior <- function(tau) -2 * log(tau) + log(.ae_mf_sym_I(1 / (2 * tau)))
# the log grid of a plug-in scale: 1e-6 to 1e6 in units of `unit`
.ae_mf_scale_grid <- function(unit) seq(log(1e-6 * unit), log(1e6 * unit), length.out = 2001L)

# the plug-in summary of a scale on the grid `tau` with log weights `lp`: 1 / E[1 / tau], or E[tau] when
# `stat` is "mean"
.ae_mf_grid_stat <- function(lp, tau, stat) {
	w <- exp(lp - max(lp))
	if (identical(stat, "mean")) sum(w * tau) / sum(w) else sum(w) / sum(w / tau)
}

# plug-in scale of an undirected column from the sum of squares m of its n rows: the sampler's conditional
# of tau_r on a log grid (1e-6 to 1e6 in units of `unit`), summarised by 1 / E[1 / tau]
.ae_mf_sym_tau_plug <- function(m, n, stat = .ae_mf_scale_stat(), unit = 1) {
	lt <- .ae_mf_scale_grid(unit)
	tau <- exp(lt)
	# the weights are N(0, unit^2) for a normal fit, so the prior is the density above of tau / unit (R/normal_scale.R)
	lp0 <- .ae_mf_sym_logprior(tau / unit)
	vapply(m, function(mm) {
		lp <- lp0 - 0.5 * n * log(tau) - mm / (2 * tau) + lt
		.ae_mf_grid_stat(lp, tau, stat)
	}, 0)
}

# bipartite sampler prior: P = U G V' with standard normal U, V and G, so the sender side has covariance
# G'G ~ Wishart(R, I) and the sender scales are its eigenvalues, with joint density
#   prod_k lambda_k^-1/2 exp(-lambda_k / 2) prod_{k < l} |lambda_k - lambda_l|.
# given the sum of squares m_k of column k and the other scales `s`,
#   p(lambda | m_k) ~ lambda^(-(n + 1) / 2) exp(-lambda / 2 - m_k / (2 lambda)) prod_{l != k} |lambda - s_l|,
# summarised by E[1 / lambda]^-1 on a log grid
.ae_mf_bip_scale_plug <- function(m, n, s, stat = .ae_mf_scale_stat(), unit = 1) {
	# `unit` is the prior variance of an entry of G: the response variance for a normal fit, else 1
	lt <- .ae_mf_scale_grid(unit)
	tau <- exp(lt)
	R <- length(m)
	vapply(seq_len(R), function(k) {
		lp <- 0.5 * (1 - n) * lt - tau / (2 * unit) - m[k] / (2 * tau)
		for (l in setdiff(seq_len(R), k)) lp <- lp + log(abs(tau - s[l]))
		.ae_mf_grid_stat(lp, tau, stat)
	}, 0)
}

# posterior statistic of a scale that sets the row prior: "plugin" (default) the inverse of the mean
# precision, as in the mean-field update; "mean" the posterior mean covariance, dividing by df + n - 2 R - 1.
# options(lame.eb_scale_stat = "mean") selects it
.ae_mf_scale_stat <- function() {
	stat <- getOption("lame.eb_scale_stat")
	if (is.null(stat)) return("plugin")
	if (!is.character(stat) || length(stat) != 1L || !stat %in% c("mean", "plugin")) {
		.lame_abort("{.code options(lame.eb_scale_stat)} must be {.val mean} or {.val plugin}.")
	}
	stat
}
# the state S2 the scale of .ae_mf_scale_target() reads: `S` at the cavity covariances `rest`, and for a
# binary fit its rows at the information of the sampler's draw given the other side drawn (cavity
# information `C`). returns list(S2, pb), pb the prior blocks of that draw (NULL when not formed)
.ae_mf_cavity_rows <- function(cx, S, rest, pr, C, R) {
	S2 <- S
	S2$Sig <- rest$Sig; S2$Om <- rest$Om
	pb <- NULL
	if (!isTRUE(cx$gauss) && !isTRUE(cx$pln)) {
		pb <- .ae_mf_prior_blocks(pr, R)
		S2$Sig <- .fast_mf_drawn_rows(C, S, R, pb)
	}
	list(S2 = S2, pb = pb)
}

# covariance of the stacked rows from their cavity second moments SE: the variational posterior
# IW(Psi + SE, df + n) has mean (Psi + SE) / (df + n - 2 R - 1) and mean-field update (Psi + SE) / (df + n)
# (.ae_mf_scale_stat), reduced to an isotropic scale and one sender-receiver correlation
.ae_mf_scale_target <- function(cx, S, C) {
	R <- cx$R
	pr <- S$prior
	rest <- .ae_mf_cavity_cov(cx, S, C)
	if (cx$sym) {
		S2 <- S
		S2$Sig <- rest$Sig
		sm <- .ae_mf_second_moments(S2, R)
		return(
			list(tau = .ae_mf_sym_tau_plug(sm$col, sm$rows, unit = if (isTRUE(cx$gauss)) cx$ysd else 1), col = sm$col)
		)
	}
	if (identical(pr$kind, "diag")) {
		cr <- .ae_mf_cavity_rows(cx, S, rest, pr, C, R)
		S2 <- cr$S2
		# a binary fit reads the sender scale from the rows' second moments at the information of the
		# sampler's draw of a row given drawn receivers, sum_j C_ij (vhat_j vhat_j' + Om_j). the receivers'
		# means alone leave the rows of a column the data barely determine at their prior, so the scale stays
		# where its hyperprior puts it, and the latent scale, fixed at one, takes that product variance v as
		# noise: the coefficients grow by about sqrt(1 + v) (15 percent on a 30 x 24 network with a weak
		# product). a normal or count fit keeps the cavity moments, its noise variance takes up what the
		# product does not
		sm <- .ae_mf_second_moments(S2, R)
		return(
			list(
				su = .ae_mf_bip_scale_plug(sm$su, sm$nu, pr$su, unit = if (isTRUE(cx$gauss)) cx$ysd^2 else 1),
				col = sm$su
			)
		)
	}
	# a directed binary fit reads its rows' second moments as a bipartite one does (above): each side at
	# the information of the sampler's draw given the other side drawn. the cavity moments of a weak
	# product kept its variance at the prior, and the dyadic coefficient ran 4 percent high at 60 actors
	cr <- .ae_mf_cavity_rows(cx, S, rest, pr, C, R)
	S2 <- cr$S2
	if (!isTRUE(cx$gauss) && !isTRUE(cx$pln)) {
		pb <- cr$pb
		S2$Om <- .ae_mf_row_solve(
			crossprod(C, .ae_mf_outer_rows(S$U) + .ae_mf_array_to_rows(S$Sig)),
			pb$vv,
			matrix(0, nrow(S[["V"]]), R)
		)$Sig
	}
	sm <- .ae_mf_second_moments(S2, R)
	# keep at least one pseudo-observation beyond the rows in the posterior-mean divisor, so a supplied
	# kappa0 <= 2 R + 1 cannot make the update expand
	stat <- if (!is.null(cx$scale_stat)) cx$scale_stat else .ae_mf_scale_stat()
	den <- if (identical(stat, "mean")) sm$nu + max(pr$kappa0 - (2 * R + 1), 1) else sm$nu + pr$kappa0
	M <- (pr$psi + sm$SE) / max(den, 1)
	iu <- seq_len(R); iv <- R + seq_len(R)
	s <- mean(diag(M))
	rho <- mean(diag(M[iu, iv, drop = FALSE])) / s
	list(s = s, rho = max(min(rho, 0.9), -0.9), M = M)
}

# the conditional objective at the prior the state carries: the same as .ae_mf_merit without integrating
# the scale out, so two states are compared at one prior
.ae_mf_factor_term_fixed <- function(S, R) {
	pr <- S$prior
	sm <- .ae_mf_second_moments(S, R)
	if (!is.null(S$F)) {
		return(
			-0.5 * (sum(sm$col / pr$tau) + sm$rows * sum(log(pr$tau))) +
				0.5 * sum(.ae_mf_logdet_rows(S$Sig))
		)
	}
	ent <- 0.5 * (sum(.ae_mf_logdet_rows(S$Sig)) + sum(.ae_mf_logdet_rows(S$Om)))
	if (!identical(pr$kind, "joint")) {
		return(
			-0.5 * (sum(sm$su / pr$su) + sm$nu * sum(log(pr$su)) + sum(sm$sv / pr$sv) + sm$nv * sum(log(pr$sv))) + ent
		)
	}
	-0.5 * (sum(pr$Lam * sm$SE) + sm$nu * .ae_mf_logdet(pr$Suv)) + ent
}
.ae_mf_merit_fixed <- function(cx, S, ev, sab_ref) .ae_mf_merit(cx, S, ev, sab_ref, fixed = TRUE)

# one bounded step of a log scale x towards its plug-in value (residual res = log(target) - x): a Newton
# step with the slope from the previous iterate when that is a contraction's, else the relaxed step. the
# plug-in map converges slowly where the data are weak; the fixed point is unchanged. without `acc`
# (a mixed iteration, .ae_mf_fit) the step is the relaxed one
.ae_mf_scale_step <- function(x, res, acc, key, omega, smax) {
	prev <- if (is.null(acc)) NULL else acc[[key]]
	step <- omega * res
	if (!is.null(prev) && abs(x - prev$x) > 1e-10) {
		slope <- (res - prev$res) / (x - prev$x)
		if (is.finite(slope) && slope < -1e-3 && slope > -2) step <- -res / slope
	}
	if (!is.null(acc)) acc[[key]] <- list(x = x, res = res)
	max(min(step, 10 * smax), -10 * smax)
}

# cavity-rule hyperparameter update: an EM step for the effect covariance, and bounded relaxed steps in
# the log for the scale and sender-receiver correlation towards their plug-in values (.ae_mf_scale_target)
.ae_mf_hyper_cavity <- function(cx, S, tg, rho, C, update = TRUE, acc = new.env(), omega = 0.5, smax = 0.05) {
	# the damped log steps of the R scales `cur` towards their targets (.ae_mf_scale_step)
	scale_steps <- function(cur, target, key) {
		vapply(
			seq_len(cx$R),
			function(k) .ae_mf_scale_step(
				log(cur[k]),
				log(target[k]) - log(cur[k]),
				acc,
				paste0(key, k),
				omega,
				smax
			),
			0
		)
	}
	ss <- .ae_mf_sab_step(cx, S$sab, tg, rho)
	S$sab <- ss$sab
	change <- ss$change
	if (update && !cx$sym && identical(S$prior$kind, "diag")) {
		tgt <- .ae_mf_scale_target(cx, S, C)
		ld <- scale_steps(S$prior$su, tgt$su, "su")
		# a column held at zero (.ae_mf_fit) keeps its scale
		if (length(cx$held)) ld[cx$held] <- 0
		S$prior$su <- S$prior$su * exp(ld)
		change <- max(change, abs(ld))
	} else if (update && cx$sym) {
		tgt <- .ae_mf_scale_target(cx, S, C)
		ld <- scale_steps(S$prior$tau, tgt$tau, "tau")
		S$prior$tau <- S$prior$tau * exp(ld)
		change <- max(change, abs(ld))
	} else if (update) {
		tgt <- .ae_mf_scale_target(cx, S, C)
		s_old <- S$prior$Suv[1L, 1L]
		rho_old <- S$prior$Suv[1L, cx$R + 1L] / s_old
		ds <- .ae_mf_scale_step(log(s_old), log(tgt$s) - log(s_old), acc, "s", omega, smax)
		s_new <- s_old * exp(ds)
		r_new <- rho_old + max(min(omega * (tgt$rho - rho_old), smax), -smax)
		S$prior <- .ae_mf_prior_iso(S$prior, cx$R, s_new, r_new)
		change <- max(change, abs(ds), abs(r_new - rho_old))
	}
	list(S = S, change = change)
}

# all the scales of a prior multiplied by `f` (the covariance of the stacked rows, the scale of the
# undirected columns, the sender scales of a bipartite factor: its receiver scale is fixed)
.ae_mf_prior_shift <- function(prior, f) {
	if (identical(prior$kind, "joint")) {
		prior$Suv <- prior$Suv * f
		prior$Lam <- .ae_safe_inverse(prior$Suv)
	} else if (identical(prior$kind, "columns")) {
		prior$tau <- prior$tau * f
	} else if (identical(prior$kind, "diag")) {
		prior$su <- prior$su * f
	}
	prior
}

# the derivative of the log marginal likelihood in the log of the common scale: half the
# difference between the second moments of the rows (restored covariances) and the number of
# coordinates the prior accounts for, d log p(W | f S) / d log f = (tr(S^-1 SE) - n p) / 2 at f = 1
.ae_mf_scale_score <- function(cx, S, C) {
	R <- cx$R
	rest <- .ae_mf_cavity_cov(cx, S, C)
	S2 <- S
	S2$Sig <- rest$Sig; if (!cx$sym) S2$Om <- rest$Om
	sm <- .ae_mf_second_moments(S2, R)
	pr <- S$prior
	if (identical(pr$kind, "joint")) return(0.5 * (sum(pr$Lam * sm$SE) - sm$nu * 2L * R))
	if (identical(pr$kind, "columns")) return(0.5 * (sum(sm$col / pr$tau) - sm$rows * R))
	0.5 * (sum(sm$su / pr$su) - sm$nu * R)
}

# prior curvature in the log of a common scale multiplier: p / (2 s) along the isotropic ray of the
# directed inverse-Wishart, sum(s) / 2 for the bipartite Wishart eigenvalues, by differences for the undirected prior.
# the scales of a normal fit are in the units of its response (sd ysd: s and tau in ysd, the bipartite
# eigenvalues in ysd^2, as the plug-in scales read them, .ae_mf_scale_target), so each is measured in those units
.ae_mf_scale_prior_curvature <- function(cx, S) {
	pr <- S$prior
	R <- cx$R
	unit <- if (isTRUE(cx$gauss)) cx$ysd else 1
	if (identical(pr$kind, "joint")) return(2L * R * unit / (2 * mean(diag(pr$Suv))))
	if (identical(pr$kind, "diag")) return(sum(pr$su) / (2 * unit^2))
	h <- 0.05
	lp <- function(x) sum(.ae_mf_sym_logprior(pr$tau * exp(x) / unit) + log(pr$tau * exp(x)))
	-(lp(h) - 2 * lp(0) + lp(-h)) / h^2
}


# the part of the state a mixed iteration of .ae_mf_fit combines, as one unconstrained vector: means
# in response units, logs of scales and variances, atanh of correlations; no covariances
.ae_mf_state_vec <- function(cx, S, scale_on) {
	u <- cx$ysd
	sab <- S$sab
	r_ab <- sab[1L, 2L] / sqrt(sab[1L, 1L] * sab[2L, 2L])
	x <- c(c(S$mu, S$beta, S$a, S$b, S$gamma) / u, log(diag(sab)), atanh(r_ab))
	if (cx$R > 0L) {
		x <- c(x, if (cx$sym) S$F / sqrt(u) else c(S$U, S[["V"]]) / sqrt(u))
		if (scale_on) {
			pr <- S$prior
			x <- c(x, switch(
				pr$kind,
				joint = c(log(pr$Suv[1L, 1L]), atanh(pr$Suv[1L, cx$R + 1L] / pr$Suv[1L, 1L])),
				diag = log(pr$su),
				log(pr$tau)
			))
		}
	}
	if (cx$has_ve && !cx$ve_fixed) x <- c(x, log(S$ve))
	if (!is.null(cx$pair) && isTRUE(cx$pair_update)) x <- c(x, atanh(S$rho))
	x
}

# the state S with the part .ae_mf_state_vec reads set from `x`
.ae_mf_state_set <- function(cx, S, x, scale_on) {
	u <- cx$ysd
	k <- 0L
	take <- function(n) {
		out <- x[k + seq_len(n)]
		k <<- k + n
		out
	}
	S$mu <- take(1L) * u
	S$beta <- take(length(S$beta)) * u
	S$a <- take(length(S$a)) * u
	S$b <- take(length(S$b)) * u
	S$gamma <- take(length(S$gamma)) * u
	v <- exp(take(2L))
	r_ab <- tanh(take(1L))
	S$sab[1L, 1L] <- v[1L]
	S$sab[2L, 2L] <- v[2L]
	S$sab[1L, 2L] <- S$sab[2L, 1L] <- r_ab * sqrt(v[1L] * v[2L])
	if (cx$R > 0L) {
		if (cx$sym) {
			S$F[] <- take(length(S$F)) * sqrt(u)
		} else {
			S$U[] <- take(length(S$U)) * sqrt(u)
			S[["V"]][] <- take(length(S[["V"]])) * sqrt(u)
		}
		if (scale_on) {
			pr <- S$prior
			if (identical(pr$kind, "joint")) {
				h <- take(2L)
				S$prior <- .ae_mf_prior_iso(pr, cx$R, exp(h[1L]), tanh(h[2L]))
			} else if (identical(pr$kind, "diag")) {
				S$prior$su <- exp(take(cx$R))
			} else {
				S$prior$tau <- exp(take(length(pr$tau)))
			}
		}
	}
	if (cx$has_ve && !cx$ve_fixed) S$ve <- exp(take(1L))
	if (!is.null(cx$pair) && isTRUE(cx$pair_update)) S$rho <- tanh(take(1L))
	S
}

# mixing of a normal fit (.ae_mf_fit): iterates combined, residual growth refusing a mixed state,
# refusals in a row, iterations within which the residual must fall tenfold, else plain steps
.ae_mf_mix_depth <- 3L
.ae_mf_mix_grow <- 2
.ae_mf_mix_refusals <- 3L
.ae_mf_mix_window <- 30L

# the scoring step of a dyadic correlation (.ae_pair_rho_next) can cycle without a fixed point, between the
# quarter steps of a region of non-positive curvature and the capped step back from the region beyond it:
# once this many reversals of its direction, with no new low of the residual (by more than a thousandth),
# turn at a value where an earlier reversal turned, the step is relaxed at once rather than at the end of the
# budget (a converging correlation turns at values that keep closing in, never at one it turned at before);
# the relaxed step halves at each reversal down to the floor, below which it does not move the fit by the
# tolerance
.ae_mf_rho_cycle <- 2L
.ae_mf_rho_omega_min <- 2^-30

# plain iterations in a row without a new low of the residual (by more than a hundredth) after which a
# refinement stops as stalled: its full steps then circle a cycle of the hyperparameters with no fixed point,
# which more iterations repeat (a converging refinement of the state tables went at most 149 such iterations);
# a fit with a dyadic correlation relaxes the correlation's steps first and stops only if it stalls again
.ae_mf_stall <- 500L
# plain iterations in a row without a new low of the residual after which the share of a step is halved,
# once (more than the 149 a converging refinement went): full steps that overshoot circle the fixed point
# with a swing that grows by a hundredth a step (the intercept against the effect of an actor with one
# observed cell: the residual falls to 3e-6 and climbs back to 7e-4, over and over); half a step ends the
# swing and leaves the fixed point where it is
.ae_mf_stall_halve <- 200L

# the variational iterations one call may take over all its refinements (ranks, starts, retirements,
# extensions), in units of the iteration limit of its first refinement: a fit that has used them returns its
# last state unconverged, with the usual note, rather than refining again
.ae_mf_call_budget <- 10L

#' @keywords internal
#' @noRd
.ae_mf_budget_left <- function(max_iter) {
	if (!isTRUE(.ae_notes$open)) return(Inf)
	if (is.null(.ae_notes$mf_left)) .ae_notes$mf_left <- .ae_mf_call_budget * max_iter
	max(.ae_notes$mf_left, 0)
}

#' @keywords internal
#' @noRd
.ae_mf_budget_use <- function(n) {
	if (isTRUE(.ae_notes$open) && !is.null(.ae_notes$mf_left)) .ae_notes$mf_left <- .ae_notes$mf_left - n
	invisible(NULL)
}

# the stopping tolerance of a mixed iteration as a fraction of the caller's `tol`
.ae_mf_mix_stop <- 0.3

# plain iterations a normal fit takes first (its rate is measured over the last of them, less
# the first two, falling at each), and the residual contraction per iteration above which it mixes
.ae_mf_mix_probe <- 10L
.ae_mf_mix_rate <- 0.9

# refine a converged EB mode (`fit` from .ae_irls_run, `W0` its Fisher weights) to the variational
# posterior of its factors; every parameter moves. each iteration steps a fraction of the way to the
# conditional optimum of every block (.ae_mf_target), halving it until the objective does not fall; the fixed
# point does not depend on the fraction. a normal fit whose steps contract slowly mixes its iterates
# (Anderson mixing over .ae_mf_state_vec, one evaluation an iteration), back to the plain steps
# when that does not cut the residual; the fixed point is the same. `pair` configures the dyadic
# correlation of a directed probit fit:
# `rho` its start, `quad` nodes a side (5), `update` whether it is estimated, `coarse` whether to start with
# three nodes. the prior of rho is the package prior (R/rho_prior.R)
.ae_mf_fit <- function(
	prep,
	fit,
	ab,
	R,
	link,
	W0,
	max_iter = 400L,
	tol = 1e-6,
	inner = 3L,
	quad = 9L,
	hyper = NULL,
	step_max = 1,
	start = NULL,
	scale = "plugin",
	pair = NULL,
	ve_fixed = FALSE,
	scale_stat = NULL,
	sab_fixed = FALSE
) {
	cx <- .ae_mf_context(prep, ab, R, link, quad, hyper, pair)
	# posterior statistic of the scale (.ae_mf_scale_stat) when the caller sets one
	cx$scale_stat <- scale_stat
	# hold a count network's noise variance at its start (the Laplace maximiser, .ae_pln_ve_search) rather
	# than taking its EM step
	cx$ve_fixed <- isTRUE(ve_fixed)
	# hold the effect covariance at the start's (the refits of .ae_mf_vc_term)
	cx$sab_fixed <- isTRUE(sab_fixed)
	S <- if (is.null(start)) .ae_mf_init(cx, fit, W0) else start
	# the inner rule of a count cell is fixed for the iteration, from the variance of the noise with a margin
	if (cx$pln) cx$kin <- .ae_pln_kin(1.5 * S$ve)
	# the dyadic correlation starts at the estimate at the marginal predictors of the start
	if (!is.null(cx$pair) && is.null(S$rho)) S$rho <- if (cx$gauss) .ae_gauss_rho_start(cx, S) else .ae_pair_rho_start(cx, S)
	# scale rule: "plugin" the EM update from the mean-field second moments, "cavity" the same from the cavity
	# moments (isotropic with one sender-receiver correlation for a directed prior), "fixed" keeps the state's prior
	cavity <- R > 0L && scale %in% c("cavity", "fixed") &&
		((!cx$sym && S$prior$kind %in% c("joint", "diag")) || (cx$sym && S$prior$kind %in% c("scalar", "columns")))
	if (cavity && identical(scale, "cavity") && is.null(start)) S <- .ae_mf_cavity_start(cx, S, fit, R)
	if (R > 0L && !cx$sym && !cavity) {
		S <- .ae_mf_gauge(cx, S)
		S$prior <- .ae_mf_prior_update(S, R)
	}
	merit_of <- if (cavity) .ae_mf_merit_fixed else .ae_mf_merit
	# size the accept test measures changes of the objective against: its magnitude, except for a
	# normal fit, whose objective shifts by a multiple of log(unit) with the units of y; there the observed cells,
	# about the magnitude per cell at unit scale
	merit_size <- function(m) if (cx$gauss) cx$n_obs else abs(m)
	acc <- new.env(parent = emptyenv())
	ve_hist <- numeric(0)
	# the pair quadrature dominates the cost, so the iteration converges with the three-node rule first and
	# then with the fit's rule, which has the same fixed point
	quad_final <- cx$pair_quad
	coarse <- !is.null(cx$pair) && is.null(start) && quad_final > 3L && !isFALSE(pair$coarse)
	if (coarse) cx$pair_quad <- 3L
	ev <- .ae_mf_evaluate(cx, S)
	ev_rho <- S$rho
	merit <- merit_of(cx, S, ev, S$sab)
	rho <- step_max
	rho_min <- 2^-7
	converged <- FALSE
	termination <- "iteration limit"
	trace <- numeric(0)
	# the pair rules the iteration was refined to after a stall (.ae_pair_quad_max)
	refined <- integer(0)
	res <- Inf
	gain <- Inf
	# a fit with a dyadic correlation that reaches the budget is extended once by the budget again, with the
	# correlation's steps relaxed: its scoring step (.ae_pair_rho_next) is not a step on the objective, and near
	# the bound its quarter steps and capped jumps can cycle with the state; each reversal of the step's sign
	# then halves the share of the step taken, which leaves the fixed point as it is. a fit that converges
	# within the budget never enters this phase
	# the call's budget bounds the limit and its one extension (.ae_mf_call_budget)
	left <- .ae_mf_budget_left(max_iter)
	limit <- min(max_iter, left)
	rho_relax <- FALSE
	# whether the budget was extended once for the relaxed steps (also when a cycle relaxed them earlier)
	relax_ext <- FALSE
	rho_omega <- 1
	rho_dir <- 0
	# the last 50 values the correlation's step turned at, and its turns at an earlier one since the residual
	# last reached a new low (.ae_mf_rho_cycle)
	cyc_dir <- 0
	cyc_turns <- numeric(0)
	cyc_rev <- 0L
	res_low <- Inf
	# plain iterations since the residual last fell below a hundredth under its low (.ae_mf_stall)
	stall_low <- Inf
	stall_run <- 0L
	step_halved <- FALSE
	it <- 0L
	# accepted iterations in a row that each factor column of a two-mode fit has carried no product
	# (.ae_zero_columns); a column at .ae_mf_zero_patience is held at zero (cx$held)
	zero_run <- integer(R)
	cx$held <- integer(0)
	# mixing of a normal fit: history (g iterates, f residuals), the plain iterate a mixed state comes
	# from, refusals in a row, and the residuals of the mixed and the last plain iterations
	mixing <- FALSE
	mix_open <- cx$gauss && !coarse
	plain_res <- numeric(0)
	tol_mix <- tol * .ae_mf_mix_stop
	scale_on <- cavity && identical(scale, "cavity")
	mix_none <- list(g = list(), f = list(), back = NULL, norm = Inf)
	mix <- mix_none
	refused_run <- 0L
	res_hist <- numeric(0)
	repeat {
		it <- it + 1L
		if (it > limit) {
			if (mixing) {
				# a fit stops at a plain iterate
				mixing <- FALSE
				if (!is.null(mix$back)) {
					S <- mix$back
					ev <- .ae_mf_evaluate(cx, S)
					ev_rho <- S$rho
					merit <- merit_of(cx, S, ev, S$sab)
				}
			}
			if (!relax_ext && !is.null(cx$pair) && isTRUE(cx$pair_update) && limit < left) {
				rho_relax <- TRUE
				relax_ext <- TRUE
				limit <- min(limit + max_iter, left)
			} else {
				it <- limit
				break
			}
		}
		if (mixing) {
			tg <- .ae_mf_target(cx, S, ev, inner)
			res_main <- .fast_mf_residual(tg, S, ev, cx, R)
			res <- res_main
			dve <- if (cx$has_ve && !cx$ve_fixed) abs(log(tg$ve / S$ve)) else 0
			# the plain iterate, not evaluated: a full step, hyperparameters updated at the evaluation of S
			pit <- .ae_mf_plain_iterate(cx, S, tg, ev, dve, step_max, cavity, scale, R)
			P <- pit$P; hy <- pit$hy; fac_change <- pit$fac_change
			conv_now <- res_main < tol_mix && fac_change < tol_mix &&
				hy$change < (if (cavity) 10 else 100) * tol_mix
			zero_now <- FALSE
			if (R > 0L && !cx$sym && identical(P$prior$kind, "diag")) {
				z <- .ae_zero_columns(list(U = P$U, V = P[["V"]]), FALSE, cx$ysd)
				zero_run <- ifelse(z, zero_run + 1L, 0L)
				zero_now <- any(zero_run >= .ae_mf_zero_patience)
			}
			merit_old <- merit
			formed <- FALSE
			if (conv_now || zero_now) {
				# converged, or a column without product, which the plain steps hold at zero
				S <- P
				mix$back <- NULL
			} else {
				mx <- .ae_mf_mix_step(cx, S, P, mix, mix_none, refused_run, scale_on, merit_of)
				S <- mx$S; mix <- mx$mix; refused_run <- mx$refused_run; formed <- mx$formed
				if (formed) {
					ev <- mx$ev
					ev_rho <- S$rho
					merit <- mx$merit
				}
			}
			if (!formed) {
				ev <- .ae_mf_evaluate(cx, S)
				ev_rho <- S$rho
				# a fit that stops takes the correlation's scoring step at its last state, as the plain steps do
				if (conv_now && !is.null(cx$pair) && cx$pair_update) {
					S$rho <- max(min(ev$pair$rho_next, 0.98), -0.98)
					ev <- .ae_mf_evaluate(cx, S, pr = ev$pr)
					ev_rho <- S$rho
				}
				merit <- merit_of(cx, S, ev, S$sab)
			}
			gain <- merit - merit_old
			trace <- c(trace, merit)
			if (conv_now) {
				converged <- TRUE
				termination <- "converged"
				break
			}
			# plain steps from here when the mixing does not cut the residual tenfold over the window
			res_hist <- c(res_hist, res_main)
			nh <- length(res_hist)
			stalled <- nh > .ae_mf_mix_window &&
				min(res_hist[(nh - .ae_mf_mix_window + 1L):nh]) > res_hist[nh - .ae_mf_mix_window] / 10
			if (zero_now || stalled || refused_run >= .ae_mf_mix_refusals) {
				mixing <- FALSE
			}
			next
		}
		# when the correlation moved slightly, correct the merit by the quadratic model of its score and curvature
		if (!is.null(cx$pair) && !identical(ev_rho, S$rho)) {
			dl <- S$rho - ev_rho
			merit <- merit + cx$nu * (ev$pair$rs * dl + 0.5 * ev$pair$rc * dl^2)
		}
		tg <- .ae_mf_target(cx, S, ev, inner)
		res_main <- .fast_mf_residual(tg, S, ev, cx, R)
		# the noise variance of a count cell moves with the other parameters; this is the log change of a full EM step
		dve <- if (cx$has_ve && !cx$ve_fixed) abs(log(tg$ve / S$ve)) else 0
		res <- res_main
		if (res_main < (1 - 1e-3) * res_low) {
			res_low <- res_main
			cyc_rev <- 0L
		}
		if (res_main < 0.99 * stall_low) {
			stall_low <- res_main
			stall_run <- 0L
		} else {
			stall_run <- stall_run + 1L
		}
		accepted <- FALSE
		rho_try <- min(step_max, 2 * rho)
		while (rho_try >= rho_min) {
			cand <- .ae_mf_blend(cx, S, tg, rho_try)
			evc <- .ae_mf_evaluate(cx, cand)
			mc <- merit_of(cx, cand, evc, S$sab)
			if (is.finite(mc) && mc >= merit - 1e-9 * (1 + merit_size(merit))) {
				accepted <- TRUE
				break
			}
			rho_try <- rho_try / 2
		}
		if (!accepted) {
			if (coarse) {
				# the coarse rule cannot improve its own objective further: continue with the fit's rule
				coarse <- FALSE
				cx$pair_quad <- quad_final
				ev <- .ae_mf_evaluate(cx, S)
				ev_rho <- S$rho
				merit <- merit_of(cx, S, ev, S$sab)
				next
			}
			# a pair rule resolves the objective only to the accuracy of its nodes, which can stall a weakly informed
			# fit near the fixed point; refine to seven, then nine nodes before stopping (a normal pair has no quadrature)
			if (!is.null(cx$pair) && cx$pair_quad > 0L && cx$pair_quad < .ae_pair_quad_max) {
				cx$pair_quad <- if (cx$pair_quad < 7L) 7L else .ae_pair_quad_max
				quad_final <- cx$pair_quad
				refined <- c(refined, cx$pair_quad)
				ev <- .ae_mf_evaluate(cx, S)
				ev_rho <- S$rho
				merit <- merit_of(cx, S, ev, S$sab)
				rho <- step_max
				next
			}
			termination <- "no improving step"
			break
		}
		rho <- rho_try
		gain <- mc - merit
		if (cavity) {
			hy <- .ae_mf_hyper_cavity(
				cx,
				cand,
				tg,
				rho,
				.ae_mf_info_sum(cx, evc),
				update = identical(scale, "cavity"),
				acc = acc
			)
		} else {
			cand <- .ae_mf_gauge(cx, cand)
			hy <- .ae_mf_hyper(cx, cand, tg, rho)
		}
		S <- hy$S; ev <- evc
		# a two-mode column without product stays without it under the mean-field updates (its mean takes the
		# other side's), while its scale falls by the capped step at every iteration and the refinement never
		# settles: after .ae_mf_zero_patience such iterations the column is held at zero with its scale fixed
		if (R > 0L && !cx$sym && identical(S$prior$kind, "diag")) {
			z <- .ae_zero_columns(list(U = S$U, V = S[["V"]]), FALSE, cx$ysd)
			zero_run <- ifelse(z, zero_run + 1L, 0L)
			hold <- setdiff(which(zero_run >= .ae_mf_zero_patience), cx$held)
			if (length(hold)) {
				cx$held <- sort(c(cx$held, hold))
				S$U[, hold] <- 0; S[["V"]][, hold] <- 0
				ev <- .ae_mf_evaluate(cx, S)
			}
		}
		hy$change <- max(hy$change, dve)
		ev_rho <- S$rho
		# the noise variance of a count network converges slowly under EM, so jump along the geometric tail of
		# the accepted iterates (.ae_pln_aitken)
		if (cx$has_ve && !cx$ve_fixed) {
			ve_hist <- c(ve_hist, log(S$ve))
			jump <- .ae_pln_aitken(ve_hist)
			if (is.finite(jump)) {
				S$ve <- exp(log(S$ve) + jump)
				ev <- .ae_mf_evaluate(cx, S)
				ve_hist <- numeric(0)
			}
		}
		# scoring step for the dyadic correlation at the accepted state; re-evaluate there unless the step is tiny
		if (!is.null(cx$pair) && cx$pair_update) {
			rho_new <- if (cx$gauss) max(min(evc$pair$rho_next, 0.98), -0.98) else .ae_pair_rho_next(evc$pair, S$rho)
			if (!rho_relax && rho_new != S$rho) {
				dir_new <- sign(rho_new - S$rho)
				if (cyc_dir != 0 && dir_new != cyc_dir) {
					if (any(abs(cyc_turns - S$rho) <= 1e-12)) cyc_rev <- cyc_rev + 1L
					cyc_turns <- utils::tail(c(cyc_turns, S$rho), 50L)
				}
				cyc_dir <- dir_new
				# a cycling step is relaxed from here; the budget is still extended once at its end
				if (cyc_rev >= .ae_mf_rho_cycle) rho_relax <- TRUE
			}
			if (rho_relax && rho_new != S$rho) {
				dir_new <- sign(rho_new - S$rho)
				if (rho_dir != 0 && dir_new != rho_dir) rho_omega <- max(rho_omega / 2, .ae_mf_rho_omega_min)
				rho_dir <- dir_new
				rho_new <- S$rho + rho_omega * (rho_new - S$rho)
			}
			drho <- abs(rho_new - S$rho)
			if (drho > 0) {
				S$rho <- rho_new
				# a normal pair is cheap, so it is always re-evaluated, keeping the noise variance and correlation in step
				if (cx$gauss || abs(S$rho - ev_rho) > 5e-4) {
					ev <- .ae_mf_evaluate(cx, S, pr = if (cx$gauss) evc$pr)
					ev_rho <- S$rho
				}
			}
			hy$change <- max(hy$change, drho)
		}
		# objective at the current prior, which the next iteration's candidates are compared with
		merit <- merit_of(cx, S, ev, S$sab)
		trace <- c(trace, merit)
		# converged: a full step moves nothing by more than tol. (a step under 100 tol with an objective gain
		# under 1e-8 of its size used to count as well; gains are of second order in the step, so that test
		# passed at every step of that size and fits stopped a hundred tolerances from their fixed point)
		# the cavity scale is held to a tenth of the other hyperparameters' change tolerance
		conv_now <- res_main < tol && hy$change < (if (cavity) 10 else 100) * tol
		if (coarse && (conv_now || (res_main < 3e-3 && hy$change < 3e-3))) {
			# the coarse rule is as close to its fixed point as to the fit's: continue with the fit's rule
			coarse <- FALSE
			cx$pair_quad <- quad_final
			ev <- .ae_mf_evaluate(cx, S)
			ev_rho <- S$rho
			merit <- merit_of(cx, S, ev, S$sab)
			next
		}
		if (conv_now) {
			converged <- TRUE
			termination <- "converged"
			break
		}
		if (!step_halved && stall_run >= .ae_mf_stall_halve) {
			step_halved <- TRUE
			step_max <- step_max / 2
			stall_run <- 0L
		}
		if (stall_run >= .ae_mf_stall) {
			# a fit with a dyadic correlation first relaxes the correlation's steps, the usual remedy at the budget
			if (!rho_relax && !is.null(cx$pair) && isTRUE(cx$pair_update)) {
				rho_relax <- TRUE
				stall_run <- 0L
			} else {
				termination <- "stalled"
				break
			}
		}
		# a normal fit whose plain steps contract slowly and steadily over the window mixes from here
		if (mix_open) {
			plain_res <- c(plain_res, res_main)
			np <- length(plain_res)
			if (np >= .ae_mf_mix_probe) {
				lag <- .ae_mf_mix_probe - 2L
				rate <- (plain_res[np] / plain_res[np - lag])^(1 / lag)
				mixing <- is.finite(rate) && rate > .ae_mf_mix_rate && all(diff(plain_res[(np - lag):np]) <= 0)
				if (mixing) mix_open <- FALSE else plain_res <- plain_res[-1L]
			}
		}
	}
	.ae_mf_budget_use(it)
	# the evaluation the fit reports is at the rule and the correlation of the state
	if (!is.null(cx$pair) && (coarse || !identical(ev_rho, S$rho))) {
		cx$pair_quad <- quad_final
		ev <- .ae_mf_evaluate(cx, S)
	}
	out <- list(
		S = S,
		ev = ev,
		cx = cx,
		converged = converged,
		termination = termination,
		iterations = it,
		residual = res,
		gain = gain,
		tol = tol,
		merit = merit,
		trace = trace,
		step = rho,
		elbo = .ae_mf_elbo(cx, S, ev),
		V = ev$V
	)
	.ae_mf_fit_record(out, cx, S, ev, R, scale, cavity, refined)
}

# the plain iterate of a mixing step (.ae_mf_fit()), not evaluated: a full step from `S` toward the target
# `tg`, the hyperparameters updated at the evaluation `ev` of S (`dve` the log change of the noise variance)
# and the correlation at its scoring step. returns list(P, hy, fac_change): the iterate, the hyperparameter
# update with its largest change, and the change of the factors in units of sqrt(ysd)
.ae_mf_plain_iterate <- function(cx, S, tg, ev, dve, step_max, cavity, scale, R) {
	P <- .ae_mf_blend(cx, S, tg, step_max)
	if (cavity) {
		hy <- .ae_mf_hyper_cavity(
			cx,
			P,
			tg,
			step_max,
			.ae_mf_info_sum(cx, ev),
			update = identical(scale, "cavity"),
			acc = NULL
		)
	} else {
		hy <- .ae_mf_hyper(cx, .ae_mf_gauge(cx, P), tg, step_max)
	}
	P <- hy$S
	hy$change <- max(hy$change, dve)
	if (!is.null(cx$pair) && cx$pair_update) {
		rho_new <- max(min(ev$pair$rho_next, 0.98), -0.98)
		hy$change <- max(hy$change, abs(rho_new - P$rho))
		P$rho <- rho_new
	}
	# the factors move too, along the balance of the two sides that the product does not show
	fac_change <- if (R == 0L) {
		0
	} else if (cx$sym) {
		max(abs(P$F - S$F))
	} else {
		max(abs(P$U - S$U), abs(P[["V"]] - S[["V"]]))
	}
	fac_change <- fac_change / sqrt(cx$ysd)
	list(P = P, hy = hy, fac_change = fac_change)
}

# the factor prior a cavity scale rule starts from (.ae_mf_fit()): per-column scales of a symmetric fit, the
# sender scales of a directed fit at their second moments with the factors rescaled to the receiver's unit
# scale, or an isotropic joint prior at the mode's mean square. returns the state `S`
.ae_mf_cavity_start <- function(cx, S, fit, R) {
	if (cx$sym) {
		S$prior <- list(kind = "columns", tau = pmax(colSums(S$F^2) / nrow(S$F), 1e-3 * cx$ysd))
	} else if (identical(S$prior$kind, "diag")) {
		# the receiver factor has the fixed unit scale: the mode's factors are rescaled to it
		# (U -> U D, V -> V D^-1 leaves the product alone) and the sender scales start at the second moments
		dv <- sqrt(pmax(colSums(S[["V"]]^2) / nrow(S[["V"]]), 1e-8))
		S$U <- sweep(S$U, 2L, dv, "*"); S[["V"]] <- sweep(S[["V"]], 2L, dv, "/")
		for (k in seq_len(R)) { S$Sig[k, , ] <- S$Sig[k, , ] * dv[k]; S$Sig[, k, ] <- S$Sig[, k, ] * dv[k]
			S$Om[k, , ] <- S$Om[k, , ] / dv[k]; S$Om[, k, ] <- S$Om[, k, ] / dv[k] }
		S$prior <- list(
			kind = "diag",
			su = pmax(colSums(S$U^2) / nrow(S$U), 1e-3 * cx$ysd^2),
			sv = rep(1, R),
			suv0 = S$prior$suv0,
			kappa0 = S$prior$kappa0
		)
	} else {
		s0 <- (sum(fit$U^2) + sum(fit[["V"]]^2)) / (2 * nrow(fit$U) * R)
		S$prior <- .ae_mf_prior_iso(S$prior, R, max(s0, 1e-3 * cx$suv_joint), 0)
	}
	S
}

# one Anderson mixing step of a normal fit (.ae_mf_fit()) from the state `S` and its plain iterate `P`: the
# history `mix` takes the iterate and its residual, and the combination whose residuals cancel best is the
# new state when it can be formed and evaluated (`formed`); a step from a mixed state that grew the residual
# returns to the plain iterate it was formed from. returns list(S, mix, refused_run, formed, ev, merit), ev
# and merit those of a formed state
.ae_mf_mix_step <- function(cx, S, P, mix, mix_none, refused_run, scale_on, merit_of) {
	formed <- FALSE
	ev <- merit <- NULL
	g_out <- .ae_mf_state_vec(cx, P, scale_on)
	f_out <- g_out - .ae_mf_state_vec(cx, S, scale_on)
	f_norm <- sqrt(sum(f_out^2))
	if (!is.null(mix$back) && !(is.finite(f_norm) && f_norm < .ae_mf_mix_grow * mix$norm)) {
		# the step from a mixed state grew the residual: back to the plain iterate it was formed from
		S <- mix$back
		mix <- mix_none
		refused_run <- refused_run + 1L
	} else {
		mix$norm <- f_norm
		mix$g <- c(mix$g, list(g_out))
		mix$f <- c(mix$f, list(f_out))
		if (length(mix$g) > .ae_mf_mix_depth + 1L) {
			mix$g <- mix$g[-1L]
			mix$f <- mix$f[-1L]
		}
		tried <- NULL
		if (length(mix$g) >= 2L) {
			# the combination whose residuals cancel best: least squares on the residual differences
			m <- length(mix$g) - 1L
			dF <- vapply(seq_len(m), function(i) mix$f[[i + 1L]] - mix$f[[i]], f_out)
			dG <- vapply(seq_len(m), function(i) mix$g[[i + 1L]] - mix$g[[i]], g_out)
			# a mixed state that cannot be formed or evaluated is refused
			tried <- tryCatch(
				{
					gam <- qr.coef(qr(dF), f_out)
					gam[!is.finite(gam)] <- 0
					Sm <- .ae_mf_state_set(cx, P, g_out - as.vector(dG %*% gam), scale_on)
					evm <- .ae_mf_evaluate(cx, Sm)
					list(S = Sm, ev = evm, merit = merit_of(cx, Sm, evm, Sm$sab))
				},
				error = .lame_halt_through(function(e) list())
			)
		}
		if (!is.null(tried$S) && is.finite(tried$merit)) {
			mix$back <- P
			S <- tried$S
			ev <- tried$ev
			merit <- tried$merit
			formed <- TRUE
			refused_run <- 0L
		} else {
			if (!is.null(tried)) {
				refused_run <- refused_run + 1L
			}
			S <- P
			mix$back <- NULL
		}
	}
	list(S = S, mix = mix, refused_run = refused_run, formed = formed, ev = ev, merit = merit)
}

# the records of a refinement `out` (.ae_mf_fit()): the dyadic correlation with its score, curvature, standard
# deviation and quadrature rule, and under a cavity scale rule the scale, its target and the cavity
# information. returns `out`
.ae_mf_fit_record <- function(out, cx, S, ev, R, scale, cavity, refined) {
	if (!is.null(cx$pair)) {
		out$pair <- list(
			rho = S$rho,
			score = ev$pair$rs,
			curvature = -ev$pair$rc,
			sd = if (cx$gauss) ev$pair$rho_sd else .ae_pair_rho_sd(ev$pair, S$rho),
			n_pairs = cx$pair$n_pairs,
			quad = cx$pair_quad,
			refined = refined
		)
	}
	if (cavity) {
		C <- .ae_mf_info_sum(cx, ev)
		out$scale <- if (identical(S$prior$kind, "diag")) {
			list(
				rule = scale,
				s = mean(S$prior$su),
				rho = 0,
				su = S$prior$su,
				target = .ae_mf_scale_target(cx, S, C),
				C = C
			)
		} else if (cx$sym) {
			list(
				rule = scale,
				s = mean(S$prior$tau),
				rho = 0,
				tau = S$prior$tau,
				target = .ae_mf_scale_target(cx, S, C),
				C = C
			)
		} else {
			list(
				rule = scale,
				s = mean(diag(S$prior$Suv)),
				rho = mean(diag(S$prior$Suv[seq_len(R), R + seq_len(R), drop = FALSE])) / mean(diag(S$prior$Suv)),
				stat = if (!is.null(cx$scale_stat)) cx$scale_stat else .ae_mf_scale_stat(),
				target = .ae_mf_scale_target(cx, S, C),
				C = C
			)
		}
	}
	out
}

# accepted variational iterations a two-mode factor column carries no product before it is held at zero (.ae_mf_fit)
.ae_mf_zero_patience <- 20L
