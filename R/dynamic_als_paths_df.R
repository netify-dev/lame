# effective degrees of freedom of the penalised paths of a dynamic ALS fit: each path's df is the
# trace of its smoother, trace((K + P)^-1 K), K the per-period observation information and P the
# transition penalty plus the level prior. the per-period identification directions are subtracted
# on the same effective-period scale: one per margin for the additive effects, and 2r + r^2
# (centring and rotation of u_t v_t') for the positions. without a penalty this is the per-period
# parameter count

# the cell weights the paths' information is formed from: the observation weights, or one per
# observed cell
.lda_cell_weights <- function(obs_weights, obs_mask) {
	if (is.null(obs_weights)) array(as.numeric(obs_mask), dim(obs_mask)) else obs_weights
}

# the actors with an observed cell in some period: row (sender) and column (receiver) flags
.lda_active_actors <- function(obs_mask) {
	counts <- apply(obs_mask, c(1, 2), sum)
	list(row = rowSums(counts) > 0, col = colSums(counts) > 0)
}

# the df of the moving additive effects, net of the static additive effects they replace; wgt the
# cell weights (.lda_cell_weights())
.lda_ab_paths_df <- function(prep, family, symmetric, wgt, obs_mask, lambda_ab, rho_ab) {
	nr <- prep$nr
	nc <- prep$nc
	Tt <- prep$Tt
	level_prec_path <- if (!identical(family, "normal")) .lda_level_prec else 0
	transition_a_df <- .lda_transition_from_presence(prep$row_presence)
	transition_b_df <- if (symmetric) NULL else .lda_transition_from_presence(prep$col_presence)
	path_df <- function(den_mat, transition) {
		n <- nrow(den_mat)
		if (n == 0L) return(0)
		total <- 0
		for (i in seq_len(n)) {
			tw <- if (is.null(transition)) NULL else transition[i, ]
			Hi <- .lda_path_hessian(
				den_mat[i, ],
				lambda_ab,
				"ar1",
				rho_ab,
				tw,
				level_prec_path,
				gaps = prep$ab_gaps
			)
			Si <- tryCatch(solve(Hi), error = .lame_halt_through(function(e) .lda_safe_pinv(Hi)))
			total <- total + sum(diag(Si) * den_mat[i, ])
		}
		total
	}
	den_a <- matrix(0, nr, Tt)
	den_b <- matrix(0, nc, Tt)
	for (t in seq_len(Tt)) {
		wt <- wgt[, , t]
		wt[!obs_mask[, , t]] <- 0
		wt[!is.finite(wt) | wt < 0] <- 0
		if (symmetric) {
			den_a[, t] <- rowSums(wt) + colSums(wt)
		} else {
			den_a[, t] <- rowSums(wt)
			den_b[, t] <- colSums(wt)
		}
	}
	tr_a <- path_df(den_a, transition_a_df)
	n_act_a <- max(sum(rowSums(den_a) > 0), 1)
	df_paths <- tr_a - tr_a / n_act_a
	if (!symmetric) {
		tr_b <- path_df(den_b, transition_b_df)
		n_act_b <- max(sum(rowSums(den_b) > 0), 1)
		df_paths <- df_paths + tr_b - tr_b / n_act_b
	}
	# the paths replace the static additive effects in df_static
	df_paths <- df_paths - if (symmetric) {
		max(sum(rowSums(den_a) > 0) - 1L, 0L)
	} else {
		max(sum(rowSums(den_a) > 0) - 1L, 0L) + max(sum(rowSums(den_b) > 0) - 1L, 0L)
	}
	# a symmetric fit pools the row-i and column-i cells into one path, so tr_a is
	# on the unique-pair scale while ve_den and df_static count each pair twice
	if (symmetric) df_paths <- 2 * df_paths
	df_paths
}

# the df of the moving positions added to df_paths, net of the static rank-R_static term they
# replace: directed and bipartite paths (ar1 and t kinds) are each actor's penalized solve of
# .lda_update_uv_path_block() given the other margin; for the t kind the curvature at the fit adds
# 2 phi''(ss) (D'e)(D'e)' per transition to the weighted quadratic, with
# phi''(ss) = -2 lambda^2 w^2 / (nu + r). a symmetric fit has one path per actor, solved by
# .lda_update_dynamic_uv_symmetric() with a Hessian twice the unique-pair one, so its trace is on
# the unique-pair scale. the shared per-period directions are the centring (r) and the
# transformations that keep u_t s u_t' (r (r - 1) / 2), r (r + 1) / 2 in all; ve_den and df_static
# count each pair twice, so the net df enters twice
.lda_uv_paths_df <- function(
	df_paths,
	prep,
	symmetric,
	U,
	V,
	G_static,
	resid_list,
	obs_mask,
	wgt_uv,
	lambda_uv,
	rho_uv,
	transition_u,
	transition_v,
	t_kind,
	R_static,
	uv_unit_f
) {
	nr <- prep$nr
	nc <- prep$nc
	Tt <- prep$Tt
	R_uv <- if (is.array(U) && length(dim(U)) == 3L) dim(U)[2L] else 0L
	R_uv_col <- if (is.array(V) && length(dim(V)) == 3L) dim(V)[2L] else 0L
	G_uv <- if (prep$bip) G_static else NULL
	bip_uv_ok <- !prep$bip || (is.matrix(G_uv) && nrow(G_uv) == R_uv &&
			ncol(G_uv) == R_uv_col && all(is.finite(G_uv)))
	if (!symmetric && bip_uv_ok && R_uv > 0L && R_uv_col > 0L && Tt > 1L) {
		uv_trace <- function(other_cube, margin, transition, own_cube) {
			n_path <- if (identical(margin, "row")) nr else nc
			Rm <- dim(other_cube)[2L]
			total <- 0
			n_act <- 0L
			for (i in seq_len(n_path)) {
				tw <- if (is.null(transition)) rep(1, Tt) else transition[i, ]
				Kd <- matrix(0, Rm * Tt, Rm * Tt)
				for (t in seq_len(Tt)) {
					blk <- ((t - 1L) * Rm + 1L):(t * Rm)
					if (identical(margin, "row")) {
						ok <- obs_mask[i, , t]; wt <- wgt_uv[i, , t]
					} else {
						ok <- obs_mask[, i, t]; wt <- wgt_uv[, i, t]
					}
					keep <- ok & is.finite(wt) & wt > 0
					if (!any(keep)) next
					Xt <- matrix(other_cube[keep, , t], ncol = Rm)
					Kd[blk, blk] <- crossprod(Xt * sqrt(wt[keep]))
				}
				if (!any(Kd != 0)) next
				n_act <- n_act + 1L
				P <- kronecker(
					.lda_path_penalty_weighted(Tt, lambda_uv, tw, rho_uv, prep$uv_gaps),
					diag(Rm)
				)
				if (t_kind) P <- .fast_t_path_curvature(P, matrix(own_cube[i, , ], Rm, Tt), cbind(tw), rho_uv, lambda_uv)
				total <- total + .fast_df_trace(Kd, P, (.lda_level_prec + 1e-6) * uv_unit_f)
			}
			list(tr = total, n = n_act)
		}
		# row paths are solved against v_t g' and column paths against u_t g on a
		# bipartite fit, against v_t and u_t otherwise
		V_other <- V; U_other <- U
		if (prep$bip) {
			V_other <- array(0, dim = c(dim(V)[1L], R_uv, Tt))
			U_other <- array(0, dim = c(dim(U)[1L], R_uv_col, Tt))
			for (t in seq_len(Tt)) {
				V_other[, , t] <- matrix(V[, , t], ncol = R_uv_col) %*% t(G_uv)
				U_other[, , t] <- matrix(U[, , t], ncol = R_uv) %*% G_uv
			}
		}
		tu <- uv_trace(V_other, "row", transition_u, U)
		tv <- uv_trace(U_other, "col", transition_v, V)
		if (tu$n > 0L && tv$n > 0L) {
			t_eff <- (tu$tr + tv$tr) / (tu$n * R_uv + tv$n * R_uv_col)
			# per effective period: the centring of each margin and the directions the two
			# conditional traces share (rotation of u_t v_t', or the r_row x r_col span of
			# u_t k v_t' on a bipartite fit)
			df_uv <- if (prep$bip) {
				# the joint trace already leaves out the directions u_t a, v_t b with
				# a g b' = g, so only the centring of each margin is removed
				.lda_bip_joint_trace(
					U,
					V,
					G_uv,
					resid_list,
					obs_mask,
					wgt_uv,
					lambda_uv,
					rho_uv,
					transition_u,
					transition_v,
					row_unit = uv_unit_f,
					gaps = prep$uv_gaps
				) -
					(R_uv + R_uv_col) * t_eff
			} else {
				tu$tr + tv$tr - (R_uv + R_uv_col + R_uv * R_uv_col) * t_eff
			}
			# the paths replace the static rank-r count in df_static
			df_paths <- df_paths + df_uv - R_static * (tu$n + tv$n - R_static)
		}
	}
	if (symmetric && !prep$bip && R_uv > 0L && Tt > 1L &&
			is.array(V) && length(dim(V)) == 3L) {
		sgn <- .lda_symmetric_signs(U, V)
		tr_sym <- 0
		n_act <- 0L
		for (i in seq_len(nr)) {
			others <- seq_len(nr)[-i]
			tw_u <- if (is.null(transition_u)) rep(1, Tt) else transition_u[i, ]
			tw_v <- if (is.null(transition_v)) rep(1, Tt) else transition_v[i, ]
			Kd <- matrix(0, R_uv * Tt, R_uv * Tt)
			for (t in seq_len(Tt)) {
				blk <- ((t - 1L) * R_uv + 1L):(t * R_uv)
				w_row <- wgt_uv[i, others, t]
				w_col <- wgt_uv[others, i, t]
				w_row[!obs_mask[i, others, t] | !is.finite(w_row) | w_row < 0] <- 0
				w_col[!obs_mask[others, i, t] | !is.finite(w_col) | w_col < 0] <- 0
				w_tot <- w_row + w_col
				if (!any(w_tot > 0)) next
				Xt <- sweep(matrix(U[others, , t], ncol = R_uv), 2, sgn, "*")
				Kd[blk, blk] <- crossprod(Xt * sqrt(w_tot))
			}
			if (!any(Kd != 0)) next
			n_act <- n_act + 1L
			P <- kronecker(
				.lda_path_penalty_weighted(Tt, lambda_uv, tw_u, rho_uv, prep$uv_gaps) +
					.lda_path_penalty_weighted(Tt, lambda_uv, tw_v, rho_uv, prep$uv_gaps),
				diag(R_uv)
			)
			if (t_kind) P <- .fast_t_path_curvature(P, matrix(U[i, , ], R_uv, Tt), cbind(tw_u, tw_v), rho_uv, lambda_uv)
			tr_sym <- tr_sym + .fast_df_trace(Kd, P, (2 * .lda_level_prec + 1e-6) * uv_unit_f)
		}
		if (n_act > 0L) {
			t_eff <- tr_sym / (n_act * R_uv)
			df_uv <- tr_sym - (R_uv * (R_uv + 1L) / 2) * t_eff
			df_mult_static <- R_static * n_act - R_static * (R_static + 1L) %/% 2L
			df_paths <- df_paths + 2 * (df_uv - df_mult_static)
		}
	}
	df_paths
}
