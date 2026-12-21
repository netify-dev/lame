# identify the MCMC iterations shared by every retained predictor component
.joint_predictive_state <- function(fit, burn_in = 0L, thin = 1L) {
	S <- dim(fit$BETA)[1L]
	fail <- function() .lame_abort(
		c(
			"Joint posterior prediction requires aligned saved additive and latent draws.",
			"i" = "Refit with posterior_options(save_ab = TRUE, save_UV = TRUE, thin_ab = 1, thin_UV = 1)."
		),
		class = "lame_predictive_draws"
	)
	# actor-specific slopes enter each replicate through their own saved draws
	theta <- NULL
	if (!is.null(fit$dynamic_beta_per_actor)) {
		theta <- fit$THETA_ACTOR
		if (!is.numeric(theta) || length(dim(theta)) != 3L || dim(theta)[1L] != S ||
				dim(theta)[3L] != length(fit$EZ) || is.null(fit$per_actor_design_idx) ||
				any(!is.finite(theta)))
			.lame_abort(
				c(
					"Replicating the network from the joint posterior needs the draws of the actor-specific slopes, and this fit kept only their summary.",
					"i" = "Refit with {.code keep_per_actor = \"draws\"}, or use {.code simulate(type = \"approximate\")}, which uses the summary."
				),
				class = "lame_predictive_model"
			)
	}
	if (length(S) != 1L || S < 1L || length(burn_in) != 1L || !is.finite(burn_in) ||
			burn_in < 0L || burn_in >= S || burn_in != as.integer(burn_in) ||
			length(thin) != 1L || !is.finite(thin) || thin < 1L || thin != as.integer(thin))
		.lame_abort("burn_in must leave at least one draw and thin must be a positive integer.")
	bip <- identical(fit$mode, "bipartite")
	sym <- isTRUE(fit$symmetric) && !bip
	state <- list(
		a = fit$a_draws %||% fit$a_samples,
		b = fit$b_draws %||% fit$b_samples,
		U = fit$U_draws %||% fit$U_samples,
		V = fit$V_draws %||% fit$V_samples,
		G = fit$G_samples
	)
	if (sym) state$b <- state$a
	index <- function(x, supplied = NULL) {
		if (is.null(x)) return(NULL)
		if (!is.numeric(x) || is.null(dim(x)) || any(!is.finite(x))) fail()
		n <- utils::tail(dim(x), 1L)
		idx <- supplied %||% if (n == S) seq_len(S) else NULL
		if (is.null(idx) || length(idx) != n || anyNA(idx) || any(!is.finite(idx)) ||
				any(idx != as.integer(idx) | idx < 1L | idx > S) || anyDuplicated(idx)) fail()
		as.integer(idx)
	}
	state$theta <- theta
	state$ab_index <- index(state$a %||% state$b, fit$ab_draw_index)
	state$uv_index <- index(state$U, fit$uv_draw_index)
	need <- c(
		if (!identical(fit$rvar, FALSE)) "a",
		if (!identical(fit$cvar, FALSE) || (sym && !identical(fit$rvar, FALSE))) "b"
	)
	# explicit rank metadata takes precedence over placeholder coordinate arrays
	ranks <- c(fit[["R"]], fit[["R_row"]], fit[["R_col"]])
	rank <- if (length(ranks)) any(ranks > 0) else
		any(if (!is.null(fit[["U"]])) dim(fit[["U"]])[2L] > 0 else FALSE)
	if (rank) need <- c(need, "U", "V", if (bip) "G")
	# effects the model holds at zero (rvar/cvar FALSE) or positions of a rank-0 fit add nothing, and
	# their saved draws, on their own thinning, need not meet the draws used
	state$ab_used <- any(c("a", "b") %in% need)
	state$uv_used <- rank
	if (any(vapply(state[need], is.null, logical(1)))) fail()
	for (nm in intersect(need, c("a", "b"))) if (!identical(
		index(state[[nm]], fit$ab_draw_index),
		state$ab_index
	)) fail()
	for (nm in intersect(need, c("U", "V", "G"))) if (!identical(
		index(state[[nm]], fit$uv_draw_index),
		state$uv_index
	)) fail()
	idx <- seq.int(as.integer(burn_in) + 1L, S, by = as.integer(thin))
	if (length(intersect(need, c("a", "b")))) idx <- intersect(idx, state$ab_index)
	if (rank) idx <- intersect(idx, state$uv_index)
	if (!length(idx) || !is.matrix(fit$VC) || nrow(fit$VC) != S) fail()
	state$index <- idx
	state
}

# aligned joint draws for simulate(type = "posterior"); a fit without them is refused with
# an error naming the approximate route, and other failures are raised as they are
.simulate_joint_state <- function(fit, burn_in = 0L, thin = 1L) {
	tryCatch(
		.joint_predictive_state(fit, burn_in, thin),
		lame_predictive_draws = function(e) {
			.lame_abort(
				c(
					"{.code simulate(type = \"posterior\")} replicates the network from aligned saved draws of the coefficients, additive effects and positions, and this fit does not carry them.",
					"i" = "Refit with {.code posterior_options(save_ab = TRUE, save_UV = TRUE, thin_ab = 1, thin_UV = 1)}.",
					"i" = "{.code type = \"approximate\"} simulates from the posterior means and standard deviations of the effects instead; it does not propagate their joint posterior uncertainty."
				),
				class = c("lame_simulate_draws", "lame_predictive_draws")
			)
		}
	)
}

# contract one complete, matched posterior state on the stored actor grid
.joint_predictor <- function(fit, state, s, t = 1L, design = NULL) {
	B <- fit$BETA
	beta <- if (length(dim(B)) == 3L) B[s, , t] else B[s, ]
	names(beta) <- dimnames(B)[[2L]]
	gd <- .joint_grid_design(fit, state, t, design, names(beta), length(beta))
	X <- gd$X; grid <- gd$grid; n <- gd$n; m <- gd$m
	eta <- matrix(0, n, m, dimnames = list(grid$rows, grid$cols))
	for (j in seq_along(beta)) eta <- eta + beta[j] * X[, , j]
	if (!is.null(state$theta)) {
		# the draw's actor-specific slopes on their design slice, matched to the grid by name
		margin <- .joint_theta_margin(fit)
		th <- state$theta[s, , t]
		hit <- .joint_theta_match(state, grid, margin)
		if (!is.null(hit)) th <- th[hit]
		eta <- eta + sweep(matrix(X[, , fit$per_actor_design_idx], n, m), margin, th, "*")
	}
	ab <- match(s, state$ab_index); uv <- match(s, state$uv_index)
	at <- function(x, k, dynamic_dim) {
		if (is.null(x)) return(NULL)
		d <- dim(x); ix <- lapply(d, seq_len); ix[[length(d)]] <- k
		if (length(d) == dynamic_dim) ix[[length(d) - 1L]] <- t
		z <- do.call(`[`, c(list(x), ix, list(drop = FALSE)))
		if (dynamic_dim == 3L) as.numeric(z) else matrix(z, d[1L], d[2L])
	}
	if (!isFALSE(state$ab_used)) { a <- at(state$a, ab, 3L); b <- at(state$b, ab, 3L) } else a <- b <- NULL
	if (!is.null(a)) eta <- eta + a
	if (!is.null(b)) eta <- sweep(eta, 2L, b, "+")
	if (!is.null(state$U) && !isFALSE(state$uv_used)) {
		u <- at(state$U, uv, 4L); v <- at(state$V, uv, 4L)
		if (identical(fit$mode, "bipartite")) {
			g <- matrix(state$G[, , uv], dim(state$G)[1L], dim(state$G)[2L])
			# less the average this draw's reported intercept carries (fit$UV_MEAN)
			eta <- eta + (u %*% g %*% t(v) - .lame_uv_mean_at(fit, s, t))
		} else eta <- eta + (u %*% t(v) - .lame_uv_mean_at(fit, s, t))
	}
	eta
}

# the predictor of .joint_predictor() at many draws at once: one column per draw
.joint_predictor_draws <- function(fit, state, draws, t = 1L, design = NULL) {
	B <- fit$BETA
	S <- length(draws)
	beta <- if (length(dim(B)) == 3L) B[draws, , t, drop = FALSE] else B[draws, , drop = FALSE]
	beta <- matrix(beta, S, dim(B)[2L], dimnames = list(NULL, dimnames(B)[[2L]]))
	gd <- .joint_grid_design(fit, state, t, design, colnames(beta), ncol(beta))
	X <- gd$X; grid <- gd$grid; n <- gd$n; m <- gd$m
	nm <- n * m
	row_of <- rep(seq_len(n), m); col_of <- rep(seq_len(m), each = n)
	eta <- if (ncol(beta)) matrix(X, nm, ncol(beta)) %*% t(beta) else matrix(0, nm, S)
	if (!is.null(state$theta)) {
		margin <- .joint_theta_margin(fit)
		th <- matrix(state$theta[draws, , t], S)
		hit <- .joint_theta_match(state, grid, margin)
		if (!is.null(hit)) th <- th[, hit, drop = FALSE]
		eta <- eta + as.vector(X[, , fit$per_actor_design_idx]) * t(th)[if (margin == 1L) row_of else col_of, , drop = FALSE]
	}
	# draws of a margin (n x S), of the period t when the effects move
	margin_at <- function(x, k) {
		if (is.null(x)) return(NULL)
		if (length(dim(x)) == 3L) matrix(x[, t, k], dim(x)[1L]) else matrix(x[, k], dim(x)[1L])
	}
	ab <- match(draws, state$ab_index); uv <- match(draws, state$uv_index)
	if (!isFALSE(state$ab_used)) { a <- margin_at(state$a, ab); b <- margin_at(state$b, ab) } else a <- b <- NULL
	if (!is.null(a)) eta <- eta + a[row_of, , drop = FALSE]
	if (!is.null(b)) eta <- eta + b[col_of, , drop = FALSE]
	if (!is.null(state$U) && !isFALSE(state$uv_used)) {
		pos_at <- function(x, k) if (length(dim(x)) == 4L) x[, , t, k] else x[, , k]
		bip <- identical(fit$mode, "bipartite")
		for (i in seq_len(S)) {
			u <- matrix(pos_at(state$U, uv[i]), dim(state$U)[1L])
			v <- matrix(pos_at(state$V, uv[i]), dim(state$V)[1L])
			if (bip) u <- u %*% matrix(state$G[, , uv[i]], dim(state$G)[1L], dim(state$G)[2L])
			eta[, i] <- eta[, i] + as.vector(tcrossprod(u, v)) - .lame_uv_mean_at(fit, draws[i], t)
		}
	}
	# an (n m) x S matrix, cells in column-major order, with the grid's dimensions as an attribute
	structure(eta, grid_dim = c(n, m))
}

# the covariate design of period t on the stored actor grid (n x m, the effect and position draws'
# dimensions where stored), for the p coefficients named beta_names
.joint_grid_design <- function(fit, state, t, design, beta_names, p) {
	X <- design %||% if (inherits(fit, "lame")) fit$Xlist[[t]] else fit[["X"]]
	grid <- .fit_actor_order(fit)
	base <- if (is.list(fit$YPM)) fit$YPM[[t]] else fit$YPM
	n <- if (!is.null(state$a)) dim(state$a)[1L] else if (!is.null(state$U)) dim(state$U)[1L] else length(grid$rows) %||% nrow(base)
	m <- if (!is.null(state$b)) dim(state$b)[1L] else if (!is.null(state$V)) dim(state$V)[1L] else length(grid$cols) %||% ncol(base)
	if (!n) n <- nrow(base)
	if (!m) m <- ncol(base)
	X <- .lame_forecast_design(X, beta_names, grid$rows, grid$cols, n, m)
	if (is.null(X) && p) .lame_abort("Joint prediction requires the original covariate design.", call = parent.frame())
	list(X = X, grid = grid, n = n, m = m)
}

# the margin (1 rows, 2 columns) of a fit's actor-specific slopes
.joint_theta_margin <- function(fit) {
	if (identical(fit$dynamic_beta_per_actor, "row")) 1L else 2L
}

# the positions of the grid's actors among the slope draws' actors (NULL when either is unnamed)
.joint_theta_match <- function(state, grid, margin) {
	actors <- if (margin == 1L) grid$rows else grid$cols
	th_names <- dimnames(state$theta)[[2L]]
	if (!is.null(actors) && !is.null(th_names)) match(actors, th_names)
}

# the period-t reciprocity of the given draws of a dynamic_rho fit
.predictive_rho_period <- function(fit, draws, t) {
	if (!is.matrix(fit$RHO) || nrow(fit$RHO) != dim(fit$BETA)[1L] || ncol(fit$RHO) < t)
		.lame_abort("Period-specific predictive reciprocity requires aligned saved RHO draws.", class = "lame_predictive_draws",
			call = parent.frame())
	unname(fit$RHO[draws, t])
}

# the category levels of an ordinal fit and their counts in period t; a period with no observed
# cell takes the category shares of all periods
.predictive_ordinal_counts <- function(fit, t) {
	obs_all <- fit$Y_obs %||% fit$Y
	obs <- if (is.list(obs_all)) obs_all[[t]] else if (length(dim(obs_all)) == 3L) obs_all[, , t] else obs_all
	if (!any(!is.na(obs))) obs <- unlist(obs_all, use.names = FALSE)
	levels <- fit$ordinal_levels %||% sort(unique(as.vector(obs[!is.na(obs)])))
	if (!length(levels)) .lame_abort("Ordinal simulation requires the observed category levels.", call = parent.frame())
	list(levels = levels, count = tabulate(match(as.vector(obs), levels), nbins = length(levels)))
}

# the cells that set the cuts of a data-induced ordinal replicate: the observed cells (z holds the
# n x m latent field as one vector), a symmetric pair counted once (its upper cell)
.predictive_ordinal_keep <- function(z, sym, n, m) {
	keep <- !is.na(z)
	if (sym) keep <- keep & as.vector(upper.tri(matrix(0, n, m)))
	keep
}

# the data-induced ordinal cuts of each draw: type-7 quantiles at `probs` of the kept cells of its
# latent field (Z has one column per draw), as the sampler cuts its replicates; only the order
# statistics at the cuts are placed. Returns a length(probs) x ncol(Z) matrix.
.predictive_ordinal_cuts <- function(Z, probs, keep) {
	S <- ncol(Z); N <- sum(keep)
	if (!length(probs)) return(matrix(numeric(0), 0L, S))
	if (!N) return(matrix(NA_real_, length(probs), S))
	h <- (N - 1) * probs + 1; lo <- floor(h); hi <- pmin(lo + 1L, N)
	at <- sort(unique(c(lo, hi)))
	q <- matrix(apply(Z[keep, , drop = FALSE], 2L, function(z) sort.int(z, partial = at)[at]), length(at), S)
	q_lo <- q[match(lo, at), , drop = FALSE]; q_hi <- q[match(hi, at), , drop = FALSE]
	q_lo + (h - lo) * (q_hi - q_lo)
}

# the response-scale mean over draws of a binary or data-induced ordinal fit: the tie probability,
# or the category of one replicate at each draw (the draws do the averaging), cut as
# .predictive_observation() cuts; eta is an (n m) x S matrix, one column per draw in `draws`
.predictive_mean_draws <- function(eta, fit, draws, t = 1L, n, m) {
	bip <- identical(fit$mode, "bipartite")
	sym <- isTRUE(fit$symmetric) && !bip
	S <- ncol(eta); nm <- n * m
	# the transposed cell of each cell (one-mode)
	tr <- if (!bip) as.vector(t(matrix(seq_len(nm), n, m)))
	if (sym) eta <- (eta + eta[tr, , drop = FALSE]) / 2
	if (identical(fit$family, "binary")) return(matrix(rowMeans(stats::pnorm(eta)), n, m))
	vc <- fit$VC[draws, , drop = FALSE]
	rho <- if (bip || sym || !"rho" %in% colnames(vc)) rep(0, S) else unname(vc[, "rho"])
	if (!bip && !sym && isTRUE(fit$dynamic_rho)) {
		rho <- .predictive_rho_period(fit, draws, t)
		# a period with no data has no reciprocity: no replicate
		if (anyNA(rho)) return(matrix(NA_real_, n, m))
	}
	if (any(!is.finite(rho)) || any(abs(rho) > 1))
		.lame_abort("Predictive simulation requires finite valid observation variance and correlation draws.")
	g <- matrix(stats::rnorm(nm * S), nm, S)
	if (bip) {
		Z <- eta + g
	} else {
		# the symmetric and antisymmetric parts of the noise weighted as simZ() weighs them: unit
		# variance and within-dyad correlation rho
		w_sym <- rep(sqrt((1 + rho) / 2), each = nm) / sqrt(2)
		w_asym <- rep(sqrt((1 - rho) / 2), each = nm) / sqrt(2)
		Z <- eta + (w_sym + w_asym) * g + (w_sym - w_asym) * g[tr, , drop = FALSE]
		Z[seq(1L, nm, by = n + 1L), ] <- NA_real_
		# the lower triangle mirrors the upper one
		if (sym) {
			lo <- which(lower.tri(matrix(0, n, m)))
			Z[lo, ] <- Z[tr[lo], , drop = FALSE]
		}
	}
	rm(g)
	shares <- .predictive_ordinal_counts(fit, t)
	levels <- shares$levels; count <- shares$count
	probs <- cumsum(count / sum(count))[-length(levels)]
	cuts <- .predictive_ordinal_cuts(Z, probs, .predictive_ordinal_keep(Z[, 1L], sym, n, m))
	# the mean category: the lowest level plus each step up times the share of draws above its cut
	Zt <- t(Z)
	out <- rep(levels[1L], nm)
	for (k in seq_along(probs)) out <- out + (levels[k + 1L] - levels[k]) * colMeans(Zt > cuts[k, ])
	matrix(out, n, m)
}

# outcome and returned latent field share the same observation-noise draw
.predictive_observation <- function(eta, fit, s, t = 1L) {
	family <- fit$family; bip <- identical(fit$mode, "bipartite")
	sym <- isTRUE(fit$symmetric) && !bip
	if (sym) eta <- (eta + t(eta)) / 2
	vc <- fit$VC[s, ]
	ve <- if (family %in% c("normal", "poisson")) unname(vc["ve"]) else 1
	rho <- if (bip || sym || !"rho" %in% names(vc)) 0 else unname(vc["rho"])
	if (!bip && !sym && isTRUE(fit$dynamic_rho)) {
		rho <- .predictive_rho_period(fit, s, t)
		if (is.matrix(fit$VE) && nrow(fit$VE) == dim(fit$BETA)[1L] && ncol(fit$VE) >= t) ve <- unname(fit$VE[s, t])
	}
	# a dynamic_rho period with no data has no reciprocity or error variance: no replicate
	if (!bip && !sym && isTRUE(fit$dynamic_rho) && is.na(rho)) {
		Y <- matrix(NA_real_, nrow(eta), ncol(eta), dimnames = dimnames(eta))
		return(list(Y = Y, Z = Y))
	}
	if (length(ve) != 1L || !is.finite(ve) || ve < 0 || !is.finite(rho) || abs(rho) > 1)
		.lame_abort("Predictive simulation requires finite valid observation variance and correlation draws.")
	alpha <- if (identical(family, "ordinal") && identical(fit$ordinal_cutpoints, "explicit"))
		.ordinal_saved_cutpoints(fit, s) else NULL
	Z <- if (bip) eta + matrix(stats::rnorm(length(eta), sd = sqrt(ve)), nrow(eta), ncol(eta)) else simZ(eta, rho, ve)
	if (!bip) diag(Z) <- NA_real_
	if (sym) Z[lower.tri(Z)] <- t(Z)[lower.tri(Z)]
	Y <- switch(
		family,
		normal = Z,
		binary = 1 * (Z > 0),
		poisson = {
			exposure <- (fit$period_exposure %||% rep(1, t))[t]
			if (!is.finite(exposure) || exposure < 0) .lame_abort("Prediction requires finite nonnegative period exposure.")
			lambda <- if (exposure == 0) matrix(0, nrow(Z), ncol(Z)) else exp(Z + log(exposure))
			if (any(!is.finite(lambda[!is.na(Z)]))) .lame_abort("The simulated Poisson rate overflowed; no clipped count draw was substituted.")
			out <- matrix(NA_real_, nrow(Z), ncol(Z)); ok <- is.finite(lambda)
			out[ok] <- stats::rpois(sum(ok), lambda[ok]); out
		},
		ordinal = {
			if (identical(fit$ordinal_cutpoints, "explicit")) {
				.ordinal_categories(Z, alpha, fit$ordinal_levels)
			} else {
				shares <- .predictive_ordinal_counts(fit, t)
				levels <- shares$levels; count <- shares$count
				z <- matrix(as.vector(Z))
				cuts <- .predictive_ordinal_cuts(z, cumsum(count / sum(count))[-length(levels)],
					.predictive_ordinal_keep(z[, 1L], sym, nrow(Z), ncol(Z)))
				matrix(levels[findInterval(as.vector(Z), cuts[, 1L], left.open = TRUE) + 1L], nrow(Z), ncol(Z))
			}
		},
		.lame_abort("Unsupported predictive observation family.")
	)
	if (!bip) diag(Y) <- NA_real_
	if (sym) Y[lower.tri(Y)] <- t(Y)[lower.tri(Y)]
	dimnames(Y) <- dimnames(Z) <- dimnames(eta)
	list(Y = Y, Z = Z)
}

.simulate_joint <- function(fit, state, nsim, n_time = 1L, return_latent = FALSE, designs = NULL) {
	if (length(nsim) != 1L || !is.finite(nsim) || nsim < 1 || nsim != as.integer(nsim))
		.lame_abort("nsim must be a positive integer.")
	idx <- state$index[sample.int(length(state$index), nsim, replace = TRUE)]
	out <- list(
		Y = vector("list", nsim),
		family = fit$family,
		mode = fit$mode,
		method = "joint posterior",
		draw_index = idx
	)
	if (return_latent) out$Z <- vector("list", nsim)
	long <- inherits(fit, "lame")
	for (i in seq_len(nsim)) {
		ys <- zs <- vector("list", n_time)
		for (t in seq_len(n_time)) {
			eta <- .joint_predictor(fit, state, idx[i], t, designs[[t]])
			obs <- .predictive_observation(eta, fit, idx[i], t)
			ys[[t]] <- .sim_period_grid(obs$Y, fit, t, identical(fit$mode, "bipartite"))
			if (return_latent) zs[[t]] <- .sim_period_grid(obs$Z, fit, t, identical(fit$mode, "bipartite"))
		}
		if (long) names(ys) <- names(zs) <- .sim_period_names(fit, n_time)
		out$Y[[i]] <- if (long) ys else ys[[1L]]
		if (return_latent) out$Z[[i]] <- if (long) zs else zs[[1L]]
	}
	if (long) out$n_time <- n_time
	class(out) <- if (long) "lame.sim" else "ame.sim"
	out
}

# for a fit that carries no fingerprint of its data (one made before 1.4.5): the actors of period t
# with an observed cell in the outcome the fit holds, on the asked axis (a one-mode actor counts on
# either axis), which is how such a fit shows who was in the period. NULL where the fit holds no
# outcome array to read them from
.fit_period_actors <- function(fit, t, axis) {
	Y <- fit[["Y", exact = TRUE]]
	d <- dim(Y)
	if (!is.array(Y) || length(d) != 3L || t > d[3L] || is.null(rownames(Y)) || is.null(colnames(Y))) return(NULL)
	ob <- matrix(!is.na(Y[, , t]), d[1L], d[2L])
	r <- rowSums(ob) > 0; cl <- colSums(ob) > 0
	if (!identical(fit[["mode"]], "bipartite") && d[1L] == d[2L]) r <- cl <- r | cl
	if (axis == "row") rownames(Y)[r] else colnames(Y)[cl]
}

# the design of new covariates on the fit's actor grid, in the coefficient layout: entries are
# placed by actor name (left-out actors removed, every actor of the period required, as predict()
# reads them), and a coefficient or cell the new data do not give keeps the fitted design. `t` picks
# the element of a per-period list; `period` is the fitted period whose actors and design are read
.joint_new_design <- function(fit, newdata, t = NULL, period = t) {
	if (is.null(newdata)) return(NULL)
	ord <- .fit_actor_order(fit)
	base <- if (is.list(fit$YPM)) fit$YPM[[1L]] else fit$YPM
	n <- length(ord$rows); m <- length(ord$cols)
	if (!n) n <- nrow(base)
	if (!m) m <- ncol(base)
	bn <- dimnames(fit$BETA)[[2L]]
	dropped <- fit[["dropped_actors", exact = TRUE]]
	# the fitted design of the period (the last fitted one past the fitted periods)
	fd <- if (inherits(fit, "lame")) {
		xl <- fit[["Xlist", exact = TRUE]]
		if (is.list(xl) && length(xl)) xl[[min(period %||% 1L, length(xl))]] else xl
	} else fit[["X", exact = TRUE]]
	X_fit <- if (is.null(fd)) NULL else .lame_forecast_design(fd, bn, ord$rows, ord$cols, n, m)
	# the actors of the period (a panel's period holds its own actors), the ones the fit left out removed
	period_actors <- function(axis) {
		g <- .lame_input_grid(fit, period %||% 1L)
		dr <- if (is.list(dropped)) dropped[[if (axis == "row") "row" else "col"]] else dropped
		a <- if (is.null(g)) .fit_period_actors(fit, period %||% 1L, axis) else setdiff(if (axis == "row") g$rows else g$cols, dr)
		a %||% if (axis == "row") ord$rows else ord$cols
	}
	# positions of named entries on one axis of the grid; unnamed entries must cover it in order.
	# `what` names the covariate (row, column or dyadic), `axis` the axis of the grid (row or column)
	place <- function(nm, actors, k, what, axis = what) {
		if (!is.null(nm) && !is.null(actors)) {
			if (!all(nm %in% actors)) .lame_abort(c(
				"New {what} covariates name actors the fit does not hold: {.val {setdiff(nm, actors)}}.",
				"i" = "Give covariates for the fitted actors, named as in the data; actors left out of the fit are removed by name."
			), class = "lame_newdata_actors")
			# as predict() reads them, new covariates cover every actor the fit has in the period (NA where
			# a value is not known); a panel's period holds the actors of that period
			lacking <- setdiff(intersect(period_actors(axis), actors), nm)
			if (length(lacking)) .lame_abort(c(
				"New {what} covariates lack {length(lacking)} {if (what == 'dyadic') paste0(axis, ' ') else ''}actor{?s} of the fit: {.val {lacking}}.",
				"i" = "Give a value for every fitted actor ({.code NA} where it is not known); a cell left {.code NA} has no replicate."
			), class = c("lame_covariate_actors", "lame_bad_argument"))
			return(match(nm, actors))
		}
		if (k != length(actors) && !(is.null(actors) && k == (if (axis == "column") m else n))) .lame_abort(c(
			"New {what} covariates without actor names must cover the {if (axis == 'column') m else n} fitted {if (what == 'dyadic') paste0(axis, ' ') else ''}actors in order; they have {k}.",
			"i" = "Give the new covariates on the {if (axis == 'column') m else n} fitted actors, in the order of the data or named as in the data."
		), class = c("lame_covariate_actors", "lame_newdata_actors", "lame_bad_argument"))
		seq_len(k)
	}
	sym <- isTRUE(fit$symmetric) && !identical(fit$mode, "bipartite")
	node_seen <- character()
	layers <- list(); labels <- character()
	# each layer carries the cells the user gave (attribute `given`): a given cell whose value is
	# missing stays missing, a cell not given takes the fitted design
	if ("intercept" %in% bn) { layers <- list(structure(matrix(1, n, m), given = matrix(TRUE, n, m))); labels <- "intercept" }
	for (role in c("row", "col", "dyad")) {
		x <- newdata[[paste0("X", role)]]
		# a per-period list is placed by period name, else by position (decision R14)
		if (!is.null(t) && is.list(x) && !is.data.frame(x)) x <- .lame_newdata_periods(x, fit, paste0("newdata$X", role))[[t]]
		if (is.null(x)) next
		# on the data's actors as given; the actors the fit left out are removed by name
		x <- .lame_newdata_on_grid(x, fit, period %||% 1L, role)
		if (role == "dyad") {
			if (is.matrix(x)) x <- array(x, c(dim(x), 1L), dimnames = c(dimnames(x), list(NULL)))
			if (length(dim(x)) != 3L) .lame_abort("New dyadic covariates must be an actor x actor x covariate array.")
			x <- .reorder_newdata_actors(x, ord$rows, ord$cols)
			ir <- place(dimnames(x)[[1L]], ord$rows, dim(x)[1L], "dyadic", "row")
			ic <- place(dimnames(x)[[2L]], ord$cols, dim(x)[2L], "dyadic", "column")
			# one slice per dyadic coefficient, by name or by position, as predict() reads them (R106)
			want <- grep("_dyad$|\\.dyad$", bn, value = TRUE)
			x <- x[, , .lame_newdata_cov_index(dimnames(x)[[3L]], dim(x)[3L], want), drop = FALSE]
			lab <- want
			layers <- c(layers, lapply(seq_len(dim(x)[3L]), function(j) {
				l <- matrix(NA_real_, n, m); l[ir, ic] <- x[, , j]
				g <- matrix(FALSE, n, m); g[ir, ic] <- TRUE
				structure(l, given = g)
			}))
		} else {
			x <- as.matrix(x); actors <- if (role == "row") ord$rows else ord$cols
			ix <- place(rownames(x), actors, nrow(x), if (role == "row") "row" else "column")
			# a covariate the fit left out (a constant one of a data-induced ordinal fit) is left out
			dropped_cov <- fit[["dropped_covariates", exact = TRUE]]$names
			if (length(dropped_cov) && !is.null(colnames(x))) x <- x[, !.lame_apply_suffix(colnames(x), role) %in% dropped_cov, drop = FALSE]
			if (sym) {
				# a symmetric fit takes each distinct node covariate once, as beta * (x_i + x_j); its
				# node covariates may come from Xrow, Xcol or both, by name, or by position when the
				# fit's carry the default names (R106, R107)
				want <- grep("_node$", bn, value = TRUE)
				node <- if (is.null(colnames(x))) NULL else .lame_node_name(.lame_apply_suffix(colnames(x), role))
				node <- if (!is.null(node) && !anyDuplicated(node) && all(node %in% want)) node else
					want[.lame_newdata_cov_index(node, ncol(x), want, role = "node")]
				keep <- !node %in% node_seen
				node_seen <- c(node_seen, node[keep])
				x <- x[, keep, drop = FALSE]; lab <- node[keep]
				layers <- c(layers, lapply(seq_len(ncol(x)), function(j) {
					lr <- lc <- matrix(NA_real_, n, m)
					lr[ix, ] <- x[, j]; lc[, ix] <- matrix(x[, j], n, length(ix), byrow = TRUE)
					gr <- gc <- matrix(FALSE, n, m); gr[ix, ] <- TRUE; gc[, ix] <- TRUE
					structure(lr + lc, given = gr & gc)
				}))
			} else {
				# every covariate of the role, by name or by position, as predict() reads them (R106)
				want <- grep(paste0("_", role, "$"), bn, value = TRUE)
				x <- x[, .lame_newdata_cov_index(colnames(x), ncol(x), want, role = role), drop = FALSE]
				lab <- want
				layers <- c(layers, lapply(seq_len(ncol(x)), function(j) {
					l <- matrix(NA_real_, n, m)
					g <- matrix(FALSE, n, m)
					if (role == "row") { l[ix, ] <- x[, j]; g[ix, ] <- TRUE } else { l[, ix] <- matrix(x[, j], n, length(ix), byrow = TRUE); g[, ix] <- TRUE }
					structure(l, given = g)
				}))
			}
		}
		labels <- c(labels, lab)
	}
	# a symmetric fit given node covariates: all of them, from Xrow and Xcol together
	if (sym && length(node_seen)) {
		want <- grep("_node$", bn, value = TRUE)
		if (!setequal(node_seen, want)) .lame_newdata_cov_index(node_seen, length(node_seen), want, role = "node")
	}
	slice_coef <- .lame_node_match(labels, bn)
	X <- array(0, c(n, m, length(bn)), dimnames = list(ord$rows, ord$cols, bn))
	for (j in seq_along(bn)) {
		hit <- which(slice_coef == j)
		if (!length(hit)) {
			if (is.null(X_fit)) .lame_abort("The new covariates lack coefficient {.val {bn[j]}} and the fit stores no design to take it from.")
			X[, , j] <- X_fit[, , j]
			next
		}
		given <- Reduce(`&`, lapply(layers[hit], attr, "given"))
		v <- Reduce(`+`, lapply(layers[hit], function(l) { attr(l, "given") <- NULL; l }))
		if (!is.null(X_fit)) v[!given] <- X_fit[, , j][!given]
		X[, , j] <- v
	}
	.lame_tempered_prediction_design(fit, X)
}
