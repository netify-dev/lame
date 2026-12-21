# the starting state of a penalised dynamic fit, from a static fit: a warm start handed in by a refit,
# or a fresh internal pass over this data

# the static fit the paths start from: a usable warm start, or a static pass over this data whose
# iteration-limit condition is not shown (it is recorded in seed_pass, and the dynamic fit must
# pass its own score check); warm_start_used marks a warm start the fit may prefer over what its
# reweights find
.lda_seed_fit <- function(
	start,
	prep,
	Y,
	Xdyad,
	Xrow,
	Xcol,
	R_eff,
	R_row_eff,
	R_col_eff,
	family,
	mode,
	symmetric,
	max_iter,
	tol,
	seed,
	call,
	lowrank_method
) {
	# seed the paths from a static fit: a warm start handed in by a refit, or a
	# fresh internal pass over this data
	fit0 <- .lda_usable_start(
		start,
		prep,
		R_eff,
		symmetric,
		R_row_eff,
		R_col_eff
	)
	# only a warm start handed in by a refit is a state the fit may prefer over
	# what its reweights find
	warm_start_used <- !is.null(fit0)
	if (!is.null(start) && is.null(fit0)) {
		cli::cli_warn(c(
			"{.arg start} does not match this model's actor set or latent rank.",
			"i" = "Seeding the paths from a fresh static pass instead."
		))
	}
	# the static seed pass is only an initializer: its iteration-limit condition
	# is not shown (it is recorded in fit$diagnostics$static_seed), and the dynamic
	# fit must pass its own score check
	seed_pass <- NULL
	if (is.null(fit0)) {
		seed_stopped <- FALSE
		fit0 <- withCallingHandlers(
			.ae_run(
				Y,
				Xdyad,
				Xrow,
				Xcol,
				R_eff,
				family,
				mode,
				symmetric,
				max_iter = min(100L, max_iter),
				tol = tol,
				verbose = FALSE,
				seed = seed,
				longitudinal = TRUE,
				call = call,
				lowrank_method = lowrank_method,
				estimator = "transform",
				link = "probit",
				linear_solver = "eigen",
				multistart = "none",
				node_time_policy = "quiet",
				report_cov_na = FALSE
			),
			lame_als_convergence = function(w) {
				if (inherits(w, "warning")) {
					seed_stopped <<- TRUE
					invokeRestart("muffleWarning")
				}
			}
		)
		seed_pass <- list(converged = !seed_stopped, iterations = fit0$iterations)
	}
	list(fit0 = fit0, warm_start_used = warm_start_used, seed_pass = seed_pass)
}

# the coefficient and additive paths at the static fit's values, or at its fitted trajectories when
# it carries them
.lda_seed_paths <- function(fit0, prep, coef_names) {
	coef0 <- fit0$coefficients[coef_names]
	coef0[is.na(coef0)] <- 0
	coef0[!is.finite(coef0)] <- 0
	coef_path <- matrix(
		rep(coef0, prep$Tt),
		nrow = length(coef_names),
		dimnames = list(coef_names, prep$time_names)
	)
	a_mat <- matrix(fit0$a, prep$nr, prep$Tt)
	b_mat <- matrix(fit0$b, prep$nc, prep$Tt)
	# a start that carries fitted trajectories seeds the paths with them rather
	# than with their time mean
	fits_path <- function(x, nr) is.matrix(x) && nrow(x) == nr &&
		ncol(x) == prep$Tt && all(is.finite(x))
	if (fits_path(fit0$a_path, prep$nr)) a_mat[] <- fit0$a_path
	if (fits_path(fit0$b_path, prep$nc)) b_mat[] <- fit0$b_path
	if (is.matrix(fit0$coef_path) && ncol(fit0$coef_path) == prep$Tt &&
			all(coef_names %in% rownames(fit0$coef_path)) &&
			all(is.finite(fit0$coef_path[coef_names, ]))) {
		coef_path[] <- fit0$coef_path[coef_names, , drop = FALSE]
	}
	list(coef_path = coef_path, a_mat = a_mat, b_mat = b_mat)
}

# the multiplicative term at the static fit's factors: U, V (cubes for moving positions, at the
# fit's own paths when it carries them), L of an undirected static fit, the core G of a bipartite
# one, the term per period (Oarr) and its time mean (Omat)
.lda_seed_latent <- function(fit0, prep, R, R_eff, R_row_eff, R_col_eff, family, symmetric, dynamic_uv, seed, unit_sd) {
	Omat <- matrix(0, prep$nr, prep$nc)
	U <- NULL
	V <- NULL
	L <- NULL
	G_static <- NULL

	if (R_eff > 0L && !is.null(fit0$U) &&
			(isTRUE(symmetric) || prep$bip || !is.null(fit0[["V"]]))) {
		if (prep$bip) {
			row_dim_names <- if (R_row_eff > 0L) {
				paste0("row_dim", seq_len(R_row_eff))
			} else character(0)
			col_dim_names <- if (R_col_eff > 0L) {
				paste0("col_dim", seq_len(R_col_eff))
			} else character(0)
			U <- .lda_coerce_factor(
				fit0$U,
				prep$nr,
				R_row_eff,
				seed = seed + 11L
			)
			V <- .lda_coerce_factor(
				fit0[["V"]],
				prep$nc,
				R_col_eff,
				seed = seed + 17L
			)
			dimnames(U) <- list(prep$row_names, row_dim_names)
			dimnames(V) <- list(prep$col_names, col_dim_names)
			G_static <- .lda_rect_identity(R_row_eff, R_col_eff)
			if (is.matrix(fit0$G) &&
					identical(dim(fit0$G), c(R_row_eff, R_col_eff)) &&
					all(is.finite(fit0$G))) G_static[] <- fit0$G
			if (identical(family, "normal")) {
				# the static seed splits the response unit evenly over the rows of both sides;
				# here the rows are unit free and the interaction matrix carries the unit
				U <- U / sqrt(unit_sd)
				V <- V / sqrt(unit_sd)
				G_static <- G_static * unit_sd
			}

			dimnames(G_static) <- list(row_dim_names, col_dim_names)
			if (isTRUE(dynamic_uv)) {
				U <- .fast_period_cube(U, prep$nr, R_row_eff, prep$Tt, prep$row_names, row_dim_names, prep$time_names)
				V <- .fast_period_cube(V, prep$nc, R_col_eff, prep$Tt, prep$col_names, col_dim_names, prep$time_names)
			}
			Oarr <- .lda_uvg_to_o_array(
				U,
				V,
				G_static,
				Tt = prep$Tt,
				time_names = prep$time_names
			)
			Omat <- rowMeans(Oarr, dims = 2L)
		} else {
			uv_names <- paste0("dim", seq_len(R))
			if (isTRUE(dynamic_uv) && isTRUE(symmetric) && !is.null(fit0$L)) {
				O0 <- fit0$U %*% (fit0$L * t(fit0$U))
				sf <- .lda_symmetric_factor_slice(O0, R, prep$row_names, uv_names)
				U <- sf$U
				V <- sf[["V"]]
				L <- NULL
				Omat <- sf$O
			} else {
				U <- fit0$U
				V <- if (isTRUE(symmetric) && !is.null(fit0$U)) {
					if (!is.null(fit0$L)) {
						sweep(fit0$U, 2, sign(fit0$L), "*")
					} else fit0$U
				} else fit0[["V"]]
				L <- fit0$L
				Omat <- if (isTRUE(symmetric) && !is.null(fit0$L)) {
					fit0$U %*% (fit0$L * t(fit0$U))
				} else {
					tcrossprod(U, V)
				}
			}
			if (isTRUE(dynamic_uv)) {
				U <- .fast_period_cube(U, prep$nr, R, prep$Tt, prep$row_names, uv_names, prep$time_names)
				V <- .fast_period_cube(V, prep$nc, R, prep$Tt, prep$col_names, uv_names, prep$time_names)
				uv <- .fast_align_uv_cube(U, V, R, symmetric, prep, uv_names)
				U <- uv$U
				V <- uv[["V"]]
				Oarr <- uv$Oarr
				Omat <- rowMeans(Oarr, dims = 2L)
				L <- NULL
			} else {
				if (!is.null(U)) dimnames(U) <- list(prep$row_names, uv_names)
				if (!is.null(V)) dimnames(V) <- list(prep$col_names, uv_names)
				Oarr <- .lda_o_array(Omat, prep$Tt)
			}
		}
	} else {
		Oarr <- .lda_o_array(Omat, prep$Tt)
	}
	if (R_eff > 0L && isTRUE(dynamic_uv) && !is.null(U) && !is.null(V) &&
			length(dim(U)) == 3L) {
		up <- fit0$U_path
		vp <- fit0[["V_path"]]
		if (length(dim(up)) == 3L && length(dim(vp)) == 3L &&
				all(dim(up) == dim(U)) && all(dim(vp) == dim(V)) &&
				all(is.finite(up)) && all(is.finite(vp))) {
			U[] <- up
			V[] <- vp
			Oarr <- if (prep$bip) {
				.lda_uvg_to_o_array(
					U,
					V,
					G_static,
					Tt = prep$Tt,
					time_names = prep$time_names
				)
			} else {
				.lda_uv_to_o_array(U, V)
			}
			Omat <- rowMeans(Oarr, dims = 2L)
		}
	}
	list(Omat = Omat, Oarr = Oarr, U = U, V = V, L = L, G_static = G_static)
}

# a start moved by noise of sd start_jitter (a fifth of it on the coefficients), drawn from `seed`;
# st holds coef_path, a_mat, b_mat, U, V, G_static, Oarr and Omat
.lda_jitter_start <- function(st, prep, R, R_eff, symmetric, seed, start_jitter) {
	coef_path <- st$coef_path
	a_mat <- st$a_mat
	b_mat <- st$b_mat
	U <- st$U
	V <- st[["V"]]
	G_static <- st$G_static
	Oarr <- st$Oarr
	Omat <- st$Omat
	set.seed(seed)
	coef_path <- coef_path +
		matrix(
			stats::rnorm(length(coef_path), 0, start_jitter / 5),
			nrow = nrow(coef_path),
			dimnames = dimnames(coef_path)
		)
	a_mat <- a_mat + matrix(
		stats::rnorm(length(a_mat), 0, start_jitter),
		nrow = nrow(a_mat),
		dimnames = dimnames(a_mat)
	)
	b_mat <- b_mat + matrix(
		stats::rnorm(length(b_mat), 0, start_jitter),
		nrow = nrow(b_mat),
		dimnames = dimnames(b_mat)
	)
	if (R_eff > 0L && !is.null(U) && !is.null(V)) {
		U <- U + array(
			stats::rnorm(length(U), 0, start_jitter),
			dim = dim(U),
			dimnames = dimnames(U)
		)
		V <- V + array(
			stats::rnorm(length(V), 0, start_jitter),
			dim = dim(V),
			dimnames = dimnames(V)
		)
		if (prep$bip && !is.null(G_static)) {
			Oarr <- .lda_uvg_to_o_array(
				U,
				V,
				G_static,
				Tt = prep$Tt,
				time_names = prep$time_names
			)
			Omat <- rowMeans(Oarr, dims = 2L)
		} else if (length(dim(U)) == 3L) {
			uv <- .fast_align_uv_cube(U, V, R, symmetric, prep)
			U <- uv$U
			V <- uv[["V"]]
			Oarr <- uv$Oarr
			Omat <- rowMeans(Oarr, dims = 2L)
		} else {
			Omat <- tcrossprod(U, V)
			Oarr <- .lda_o_array(Omat, prep$Tt)
		}
	}
	list(coef_path = coef_path, a_mat = a_mat, b_mat = b_mat, U = U, V = V, Oarr = Oarr, Omat = Omat)
}

# the starting state of a penalised dynamic fit: the static fit's paths and factors
# (.lda_seed_fit(), .lda_seed_paths(), .lda_seed_latent()), moved by the start jitter when it is set;
# also whether a warm start was used and the record of the static seed pass
.lda_start_state <- function(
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
	unit_sd,
	start_jitter
) {
	sf <- .lda_seed_fit(
		start,
		prep,
		Y,
		Xdyad,
		Xrow,
		Xcol,
		R_eff,
		R_row_eff,
		R_col_eff,
		family,
		mode,
		symmetric,
		max_iter,
		tol,
		seed,
		call,
		lowrank_method
	)
	st <- c(
		.lda_seed_paths(sf$fit0, prep, coef_names),
		.lda_seed_latent(sf$fit0, prep, R, R_eff, R_row_eff, R_col_eff, family, symmetric, dynamic_uv, seed, unit_sd)
	)
	if (start_jitter > 0) {
		jt <- .lda_jitter_start(st, prep, R, R_eff, symmetric, seed, start_jitter)
		st[names(jt)] <- jt
	}
	st$warm_start_used <- sf$warm_start_used
	st$seed_pass <- sf$seed_pass
	st
}
