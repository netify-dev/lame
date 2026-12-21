# the problem both refinements of a stalled dynamic fit solve (.lda_refine_bip_normal, a Gaussian two-mode
# fit, and .lda_refine_directed_count, a directed count fit): the state packed into one vector, its
# unpacking, and a cached evaluation of the objective with the analytic gradient of the block solver.
# `count` = FALSE: Gaussian two-mode (the static G block is packed; objective on the observed cells);
# `count` = TRUE: directed counts (no G; Poisson deviance plus the penalty).
# returns the function's environment: `initial`, `evaluate(theta)` and the cache of the last evaluation
# (cache_value, cache_gradient, cache_state, cache_cert)
#' @keywords internal
#' @noRd
.fast_refine_problem <- function(prep, state, settings, tol, count) {
	s <- settings
	v <- state
	nr <- prep$nr
	nc <- prep$nc
	nt <- prep$Tt
	p <- nrow(v$coef_path)
	# dynamic coefficients enter with their whole path, static ones with one value
	path_k <- if (isTRUE(s$beta_dyn$any)) s$beta_dyn$mask else rep(FALSE, p)
	coef_theta <- unlist(lapply(seq_len(p), function(k) {
		if (path_k[k]) v$coef_path[k, ] else v$coef_path[k, 1L]
	}), use.names = FALSE)
	initial <- c(
		coef_theta,
		if (s$dynamic_ab) c(v$a_mat) else v$a_mat[, 1L],
		if (s$dynamic_ab) c(v$b_mat) else v$b_mat[, 1L],
		c(v$U),
		c(v$V),
		if (!count) c(v$G_static)
	)
	unpack <- function(theta) {
		out <- v
		index <- 0L
		take <- function(n) {
			old <- index
			index <<- index + n
			theta[old + seq_len(n)]
		}
		for (k in seq_len(p)) out$coef_path[k, ] <- if (path_k[k]) take(nt) else rep(take(1L), nt)
		a <- if (s$dynamic_ab) matrix(take(nr * nt), nr, nt) else
			matrix(rep(take(nr), nt), nr, nt)
		b <- if (s$dynamic_ab) matrix(take(nc * nt), nc, nt) else
			matrix(rep(take(nc), nt), nc, nt)
		out$a_mat <- sweep(a, 2L, colMeans(a), "-")
		out$b_mat <- sweep(b, 2L, colMeans(b), "-")
		out$U[] <- take(length(v$U))
		out[["V"]][] <- take(length(v$V))
		if (count) {
			out$Oarr <- .lda_uv_to_o_array(out$U, out[["V"]])
		} else {
			out$G_static[] <- take(length(v$G_static))
			out$Oarr <- .lda_uvg_to_o_array(
				out$U,
				out[["V"]],
				out$G_static,
				Tt = nt,
				time_names = prep$time_names
			)
		}
		out$Omat <- rowMeans(out$Oarr, dims = 2L)
		out
	}
	weights <- if (count) array(1, dim(prep$Yarr)) else array(as.numeric(is.finite(prep$Yarr)), dim(prep$Yarr))
	transition_u <- .lda_transition_from_presence(prep$row_presence)
	transition_v <- .lda_transition_from_presence(prep$col_presence)
	# the objective of the block solver at the unpacked state z, on the cells Z with weights W
	penalised <- function(Z, z) {
		.lda_objective(
			Z,
			weights,
			prep,
			z$coef_path,
			z$a_mat,
			z$b_mat,
			z$Oarr,
			s$beta_dyn,
			s$lambda_beta,
			s$dynamic_beta_kind,
			s$rho_beta,
			s$dynamic_ab,
			s$lambda_ab,
			s$rho_ab,
			transition_a = transition_u,
			transition_b = transition_v,
			symmetric = FALSE,
			dynamic_uv = s$dynamic_uv,
			U = z$U,
			V = z$V,
			lambda_uv = s$lambda_uv,
			rho_uv = s$rho_uv,
			transition_u = transition_u,
			transition_v = transition_v,
			dynamic_uv_kind = s$dynamic_uv_kind,
			G_static = if (!count) z$G_static,
			level_prec_ab = s$level_prec_ab,
			level_prec_uv = s$level_prec_uv,
			level_prec_g = if (count) 0 else s$level_prec_g
		)
	}
	cache_theta <- cache_value <- cache_gradient <- cache_state <- cache_cert <- NULL
	evaluate <- function(theta) {
		if (identical(theta, cache_theta)) return(invisible(NULL))
		z <- unpack(theta)
		value <- if (count) {
			eta <- .lda_eta_array(.lda_eta(
				prep,
				z$coef_path,
				z$a_mat,
				z$b_mat,
				z$Oarr,
				symmetric = FALSE,
				beta_dyn = s$beta_dyn
			))
			penalty <- penalised(eta, z)
			.ae_irls_deviance(prep$Yarr, eta, "poisson", "log") + penalty
		} else {
			penalised(prep$Yarr, z)
		}
		certificate <- .lda_stationarity(prep, z, s, tol)
		cache_theta <<- theta
		cache_value <<- value
		cache_gradient <<- unlist(certificate$gradient, use.names = FALSE)
		cache_state <<- z
		cache_cert <<- certificate
		invisible(NULL)
	}
	environment()
}
