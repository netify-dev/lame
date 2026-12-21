# compact terminal states retain the dependence needed for posterior forecasts
.lame_forecast_trim <- function(state, n_draws) {
	out <- lapply(state, function(x) {
		d <- dim(x)
		idx <- lapply(d, seq_len)
		idx[[length(d)]] <- seq_len(n_draws)
		do.call(`[`, c(list(x), idx, list(drop = FALSE)))
	})
	out$draw_index <- seq_len(n_draws)
	out
}

.lame_forecast_state <- function(object) {
	S <- dim(object$BETA)[1L]
	state <- object[["forecast_state"]]
	if (is.null(state)) {
		# fits without forecast_state take the terminal states from full posterior storage
		last <- function(x, dynamic) {
			if (is.null(x)) return(NULL)
			d <- dim(x)
			if (!dynamic) return(x)
			idx <- lapply(d, seq_len)
			idx[[length(d) - 1L]] <- d[length(d) - 1L]
			y <- do.call(`[`, c(list(x), idx, list(drop = FALSE)))
			dim(y) <- d[-(length(d) - 1L)]
			y
		}
		state <- list(
			a = last(object$a_draws %||% object$a_samples, !is.null(object$a_draws)),
			b = last(object$b_draws %||% object$b_samples, !is.null(object$b_draws)),
			a_level = object$a_level_samples,
			b_level = object$b_level_samples,
			U = last(object$U_draws %||% object$U_samples, !is.null(object$U_draws)),
			V = last(object$V_draws %||% object$V_samples, !is.null(object$V_draws)),
			G = object$G_samples,
			theta = if (length(dim(object$THETA_ACTOR)) == 3L) {
				th <- object$THETA_ACTOR
				t(matrix(th[, , dim(th)[3L]], dim(th)[1L], dim(th)[2L]))
			},
			draw_index = object$ab_draw_index %||% seq_len(S)
		)
		# longitudinal latent storage is aligned with beta, while effects may be thinned
		for (nm in c("U", "V", "G")) if (!is.null(state[[nm]])) {
			if (dim(state[[nm]])[3L] != S) {
				.lame_abort(
					"Saved latent draws are not aligned with the coefficient draws.",
					class = "lame_forecast_draws"
				)
			}
			state[[nm]] <- state[[nm]][, , state$draw_index, drop = FALSE]
		}
		if (!is.null(state$theta)) {
			if (ncol(state$theta) != S) state$theta <- NULL
			else state$theta <- state$theta[, state$draw_index, drop = FALSE]
		}
	}
	needed <- c("a", "b")
	if (isTRUE(object$dynamic_ab)) needed <- c(needed, "a_level", "b_level")
	if (any(c(object[["R"]], object$R_row, object$R_col) > 0)) {
		needed <- c(needed, "U", "V")
		if (identical(object$mode, "bipartite")) needed <- c(needed, "G")
	}
	if (!is.null(object$dynamic_beta_per_actor)) needed <- c(needed, "theta")
	idx <- state$draw_index
	valid_index <- is.numeric(idx) && length(idx) > 0L && all(is.finite(idx)) &&
		all(idx == as.integer(idx) & idx >= 1L & idx <= S) && !anyDuplicated(idx)
	valid <- valid_index && all(vapply(needed, function(nm) {
		x <- state[[nm]]
		!is.null(x) && is.numeric(x) && length(dim(x)) >= 2L &&
			utils::tail(dim(x), 1L) == length(idx) && all(is.finite(x))
	}, logical(1)))
	if (!valid) {
		.lame_abort(
			c(
				"This fit lacks aligned joint posterior states for forecasting.",
				"i" = "Refit with the current version of {.fn lame}; terminal states are retained automatically."
			),
			class = "lame_forecast_draws"
		)
	}
	state
}

# one prior transition per actor over a gap d (rho, sigma: coefficient and innovation sd over it);
# snap: a reset with probability 1 - (1 - pi)^d lands on N(0, kappa^2), kappa set or stationary
.lame_forecast_uv_step <- function(
	state,
	rho,
	sigma,
	kind = "ar1",
	pi = NULL,
	kappa = NULL,
	nu = 4,
	d = 1
) {
	n <- nrow(state)
	mu <- rho * state
	sd <- rep(sigma, n)
	if (identical(kind, "snap")) {
		if (is.null(pi) || !is.finite(pi) || pi < 0 || pi > 1) {
			.lame_abort(
				"Snap forecasts require a saved reset probability.",
				class = "lame_forecast_draws"
			)
		}
		p_reset <- if (d == 1) pi else -expm1(d * log1p(-pi))
		reset <- stats::rbinom(n, 1L, p_reset) == 1L
		mu[reset, ] <- 0
		sd[reset] <- .lame_snap_kappa(kappa, rho, sigma)
	} else if (identical(kind, "t")) {
		sd <- sigma / sqrt(stats::rgamma(n, shape = nu / 2, rate = nu / 2))
	} else if (!identical(kind, "ar1")) {
		.lame_abort("Unsupported position transition in this forecast.")
	}
	mu + matrix(stats::rnorm(length(state)), n, ncol(state)) * sd
}

# pool terminal states across chains; NULL when any chain lacks them
.lame_pool_forecast_states <- function(chains, offsets) {
	if (!any(vapply(chains, function(f) !is.null(f$forecast_state), logical(1)))) return(NULL)
	states <- lapply(chains, function(f) tryCatch(.lame_forecast_state(f), error = .lame_halt_through(function(e) NULL)))
	if (any(vapply(states, is.null, logical(1)))) return(NULL)
	fields <- setdiff(unique(unlist(lapply(states, names))), "draw_index")
	out <- list()
	for (nm in fields) {
		xs <- lapply(states, `[[`, nm)
		if (all(vapply(xs, is.null, logical(1)))) next
		if (any(vapply(xs, is.null, logical(1)))) return(NULL)
		out[[nm]] <- abind::abind(xs, along = length(dim(xs[[1L]])))
	}
	out$draw_index <- unlist(Map(function(s, o) s$draw_index + o, states, offsets), use.names = FALSE)
	out
}

# put a complete stored design (a `newdesign` period, or a design built from `newdata`) on the
# forecast grid and coefficient layout: actors by name, slices by coefficient name, or unnamed in the
# order of the coefficients; every refusal carries the class of the newdata readers
.lame_forecast_design <- function(X, beta_names, rows, cols, n, m, arg = "newdesign") {
	if (is.null(X)) return(NULL)
	if (!(is.numeric(X) || is.logical(X)) || !length(dim(X)) %in% 2:3) {
		given <- .chk_describe(X)
		.lame_abort(
			c(
				"{.arg {arg}} must hold one numeric actor x actor x coefficient array per future period.",
				"x" = "A period is {given}."
			),
			class = "lame_newdata_form"
		)
	}
	if (length(dim(X)) == 2L) X <- array(X, c(dim(X), 1L))
	dn <- dimnames(X)
	omit <- function(want, have, side) {
		.lame_abort(
			c(
				"The future covariates omit fitted {side} actor{?s} {.val {setdiff(want, have)}}.",
				"i" = "Give every period the fit's actors, named as in the fit; an actor that has left is a row and a column of {.code NA}."
			),
			class = "lame_newdata_actors"
		)
	}
	if (!is.null(rows) && !is.null(dn[[1L]])) {
		if (!all(rows %in% dn[[1L]])) omit(rows, dn[[1L]], "row")
		X <- X[match(rows, dn[[1L]]), , , drop = FALSE]
	}
	if (!is.null(cols) && !is.null(dn[[2L]])) {
		if (!all(cols %in% dn[[2L]])) omit(cols, dn[[2L]], "column")
		X <- X[, match(cols, dn[[2L]]), , drop = FALSE]
	}
	if (!identical(as.integer(dim(X)[1:2]), as.integer(c(n, m)))) {
		.lame_abort(
			c(
				"The future covariates must cover the fitted actor grid of {n} x {m}.",
				"x" = "A period is {dim(X)[1L]} x {dim(X)[2L]}."
			),
			class = "lame_newdata_actors"
		)
	}
	if (is.null(beta_names)) return(X)
	xn <- dimnames(X)[[3L]]
	refuse <- function(head) {
		.lame_abort(
			c(
				head,
				"i" = "Give one slice per coefficient of the fit ({.val {beta_names}}), named as the coefficients or unnamed in their order."
			),
			class = "lame_newdata_covariates",
			.envir = parent.frame()
		)
	}
	if (is.null(xn)) {
		k <- dim(X)[3L]
		if (k != length(beta_names)) refuse("{.arg newdesign} has {k} unnamed slice{?s} but the fit has {length(beta_names)} coefficient{?s}.")
		return(X)
	}
	out <- array(0, c(n, m, length(beta_names)), dimnames = list(rows, cols, beta_names))
	slice_coef <- .lame_node_match(xn, beta_names)
	for (j in seq_along(beta_names)) {
		hit <- which(slice_coef == j)
		if (!length(hit)) refuse("{.arg newdesign} has no slice for coefficient {.val {beta_names[j]}}.")
		out[, , j] <- Reduce(`+`, lapply(hit, function(k) X[, , k]))
	}
	out
}

# forecast law of rw2 and matern32 coefficient paths: Gaussian conditional of h future periods given
# the fitted ones (mean A beta, covariance sigma^2 lam C); returns A and the Cholesky L of C
.lame_beta_smooth_forecast_map <- function(object, h, gaps = NULL) {
	B <- object$BETA
	nt <- dim(B)[3L]
	names_beta <- dimnames(B)[[2L]]
	mask <- object$beta_dynamic_mask
	groups <- object$beta_dynamic_groups
	kinds <- .lame_beta_block_kinds(object)
	coef_kind <- rep("", length(names_beta))
	coef_kind[mask] <- unname(kinds[groups[mask]])
	present <- intersect(c("rw2", "matern32"), coef_kind)
	if (!length(present)) return(NULL)
	ti <- object$time_index
	tpos <- if (is.null(ti)) seq_len(nt) else as.numeric(ti)
	gap <- if (nt > 1L) tpos[nt] - tpos[nt - 1L] else 1
	gaps <- rep_len(gaps %||% gap, h)
	# equal future gaps keep the product form of the positions
	all_pos <- c(tpos, tpos[nt] + if (all(gaps == gaps[1L])) gaps[1L] * seq_len(h) else cumsum(gaps))
	past <- seq_len(nt)
	fut <- nt + seq_len(h)
	# the length scale of the fit: the prior's, or the default of the fitted periods
	ls <- object$prior$matern32_length_scale %||% max(2, nt / 4)
	out <- list()
	for (kind in present) {
		K <- .lame_beta_change_precision(kind, nt + h, ls, all_pos)
		C <- solve(K[fut, fut, drop = FALSE])
		C <- (C + t(C)) / 2
		A <- -C %*% K[fut, past, drop = FALSE]
		out[[kind]] <- list(A = A, L = t(chol(C)), coefs = which(coef_kind == kind))
	}
	out
}

# one forecast draw of the rw2 and matern32 coefficients: `path` the fitted p x T path of the draw,
# `sd` the per-coefficient scale sigma sqrt(lam), `beta_path` the h x p forecast to fill in
.lame_beta_smooth_forecast_draw <- function(beta_path, path, sd, map) {
	h <- nrow(beta_path)
	for (m in map) {
		for (k in m$coefs) {
			beta_path[, k] <- drop(m$A %*% path[k, ]) + sd[k] * drop(m$L %*% stats::rnorm(h))
		}
	}
	beta_path
}
