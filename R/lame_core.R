# lame() on the compiled core (src/ame_core.cpp): which calls run there, and the core's inputs
# read from the state and priors lame() has set up

# symmetric fits with a moving node coefficient: one path per covariate on x_i + x_j, laid out
# in both its row and column slots; NULL when no node coefficient moves
.lame_core_sym_merge <- function(e) {
	if (!isTRUE(e$symmetric) || isTRUE(e$bip) || !.lame_core_gen(e)) return(NULL)
	rb <- as.integer(e$rb)
	cb <- as.integer(e$cb)
	dk <- as.integer(e$beta_dyn$dynamic_idx)
	mv <- rb %in% dk & cb %in% dk
	if (!length(rb) || !any(mv)) return(NULL)
	p <- length(e$beta_dyn$mask)
	keep <- setdiff(seq_len(p), cb[mv])
	M <- matrix(0, p, length(keep))
	M[cbind(keep, seq_along(keep))] <- 1
	M[cbind(cb[mv], match(rb[mv], keep))] <- 1
	dk_core <- dk[!(dk %in% cb[mv])]
	src <- dk
	src[match(cb[mv], dk)] <- rb[mv]
	list(
		rb = rb[mv],
		cb = cb[mv],
		rb_static = rb[!mv],
		cb_static = cb[!mv],
		keep = keep,
		p = p,
		M = M,
		dkeep = which(!(dk %in% cb[mv])),
		dk_core = match(dk_core, keep),
		dyn = match(src, dk_core)
	)
}

# per-period cross products of the design, on the merged design
.lame_core_sym_merge_xx <- function(xx, mg) {
	if (is.list(xx)) return(lapply(xx, function(m) crossprod(mg$M, m %*% mg$M)))
	out <- array(0, c(ncol(mg$M), ncol(mg$M), dim(xx)[3L]))
	for (t in seq_len(dim(xx)[3L])) out[, , t] <- crossprod(mg$M, xx[, , t] %*% mg$M)
	out
}

# the core's draws laid back out in lame()'s design layout, for a state or the run's output
.lame_core_sym_expand_state <- function(st, mg) {
	if (is.null(st)) return(st)
	if (!is.null(st$beta)) {
		b <- numeric(mg$p)
		b[mg$keep] <- as.numeric(st$beta)
		b[mg$cb] <- b[mg$rb]
		st$beta <- b
	}
	if (!is.null(st$bd)) st$bd <- as.matrix(st$bd)[mg$dyn, , drop = FALSE]
	if (!is.null(st$mu)) st$mu <- as.numeric(st$mu)[mg$dyn]
	st
}
.lame_core_sym_expand <- function(out, mg) {
	if (is.null(out)) return(out)
	out$final <- .lame_core_sym_expand_state(out$final, mg)
	pn <- out$panel
	if (!is.null(pn)) {
		if (!is.null(pn$beta) && length(pn$beta)) {
			b <- matrix(0, nrow(pn$beta), mg$p)
			b[, mg$keep] <- pn$beta
			b[, mg$cb] <- b[, mg$rb]
			pn$beta <- b
		}
		if (!is.null(pn$bd) && length(pn$bd)) {
			nd <- length(mg$dk_core)
			tt <- ncol(pn$bd) %/% nd
			col <- as.integer(outer(mg$dyn, (seq_len(tt) - 1L) * nd, "+"))
			pn$bd <- pn$bd[, col, drop = FALSE]
		}
		if (!is.null(pn$mu) && length(pn$mu)) pn$mu <- pn$mu[, mg$dyn, drop = FALSE]
		out$panel <- pn
	}
	out
}

# gaps of the transitions into periods 2..n of a term that moves when `moving`: the gaps of
# time_index, then its last gap; all ones without time_index or when the term does not move
.lame_period_gaps <- function(fit, n, moving) {
	if (n < 2L) return(numeric(0))
	ti <- fit$time_index
	if (length(ti) < 2L || !isTRUE(moving)) return(rep(1, n - 1L))
	g <- diff(as.numeric(ti))
	g[pmin(seq_len(n - 1L), length(g))]
}

# gaps of the effect transitions into periods 2..n (deviations step by rho_ab^d)
.lame_ab_period_gaps <- function(fit, n) .lame_period_gaps(fit, n, fit$dynamic_ab)

# gaps of the position transitions into periods 2..n
.lame_uv_period_gaps <- function(fit, n) .lame_period_gaps(fit, n, fit$dynamic_uv)

# ar(1) of positions over a gap d: f = rho^d, q = (1 - rho^(2 d)) / (1 - rho^2)
.lame_uv_gap_step <- function(rho, d) {
	if (d == 1) return(list(f = rho, q = 1))
	.lame_beta_gap_transition(rho, d)
}

# copy of a function's frame whose closures see the copy, for the periodic save
.lame_frame_copy <- function(e) {
	e2 <- new.env(parent = parent.env(e))
	for (nm in ls(e, all.names = TRUE)) {
		ok <- tryCatch({
			v <- get(nm, envir = e, inherits = FALSE)
			TRUE
		}, error = .lame_halt_through(function(err) FALSE))
		if (!ok) next
		if (is.function(v) && identical(environment(v), e)) environment(v) <- e2
		assign(nm, v, envir = e2)
	}
	e2
}

# codes (binary 0 / 1, other 1, missing -1) and values (ordinal category, count) of a panel
.lame_core_response <- function(Y, family) {
	N <- dim(Y)[3L]
	yc <- yv <- array(-1L, dim(Y))
	yn <- array(-1, dim(Y))
	for (t in seq_len(N)) {
		r <- .ame_core_response(Y[, , t], family)
		yc[, , t] <- r$yc
		yv[, , t] <- r$yv
		yn[, , t] <- r$yn
	}
	list(yc = as.integer(yc), yv = as.integer(yv), yn = as.numeric(yn))
}

# whether the core draws the moving coefficients by its own path step: every dynamic_beta fit
# except one whose intercept alone moves by the dynamic_ab rule as an rw1 path
.lame_core_gen <- function(e) {
	rule_rw1 <- isTRUE(e$dynamic_ab) && isTRUE(e$dynamic_intercept_from_ab) && !isTRUE(e$dyn_beta_req) &&
		identical(unname(e$beta_kind_by_group["intercept"]), "rw1")
	isTRUE(e$beta_dyn$any) && !rule_rw1
}

# data, priors, starting state and storage settings of the chain, from lame()'s environment `e`
.lame_core_inputs <- function(e) {
	step_out <- .lame_core_data(e)
	bip <- step_out$bip; family <- step_out$family; Y <- step_out$Y; N <- step_out$N; nr <- step_out$nr
	nc <- step_out$nc; p <- step_out$p; X <- step_out$X; mg <- step_out$mg; dyn_ab <- step_out$dyn_ab
	sym <- step_out$sym; R1 <- step_out$R1; R2 <- step_out$R2; dyn_uv <- step_out$dyn_uv
	resp <- step_out$resp; ord_ex <- step_out$ord_ex; dat <- step_out$dat; gen <- step_out$gen
	pa <- step_out$pa
	rm(step_out)
	step_out <- .lame_core_prior(
		e, bip, p, mg, N, X, R1, nr, family, dyn_uv, sym, gen, dat, pa, dyn_ab
	)
	prior <- step_out$prior; pr <- step_out$pr; dat <- step_out$dat
	rm(step_out)
	step_out <- .lame_core_init(
		e, sym, family, resp, nr, N, nc, dat, R1, R2, bip, gen, mg, prior, pa, dyn_ab, dyn_uv, pr,
		ord_ex
	)
	init <- step_out$init
	rm(step_out)
	step_out <- .lame_core_store(family, Y, N, e, ord_ex, sym, mg)
	store <- step_out$store
	rm(step_out)
	list(dat = dat, prior = pr, init = init, store = store, merge = mg)
}

# the core's data: the response codes, the design as the likelihood sees it, the model's shape and
# the time gaps and exposures of the periods
.lame_core_data <- function(e) {
	bip <- isTRUE(e$bip)
	family <- e$family
	Y <- e$Y
	N <- dim(Y)[3L]
	nr <- dim(Y)[1L]
	nc <- dim(Y)[2L]
	Xl <- e$Xlist
	p <- if (length(Xl)) dim(Xl[[1L]])[3L] else 0L
	X <- array(0, c(nr, nc, p, N))
	for (t in seq_len(N)) if (p > 0L) X[, , , t] <- Xl[[t]]
	# symmetric fits with moving node coefficients: one slice x_i + x_j per covariate, in its row slot
	mg <- .lame_core_sym_merge(e)
	if (!is.null(mg)) {
		X[, , mg$rb, ] <- X[, , mg$rb, , drop = FALSE] + X[, , mg$cb, , drop = FALSE]
		X <- X[, , mg$keep, , drop = FALSE]
		p <- length(mg$keep)
	}
	dyn_ab <- isTRUE(e$dynamic_ab)
	# slices held at one: the intercept and any constant slice; only the intercept with moving effects
	one <- if (dyn_ab) {
		as.integer(seq_len(p) == 1L & isTRUE(e$intercept))
	} else vapply(seq_len(p), function(k) as.integer(all(X[, , k, ] == 1, na.rm = FALSE) %in% TRUE), integer(1L))
	sym <- isTRUE(e$symmetric) && !bip
	R1 <- as.integer(if (bip) e$RA else e$R_eff)
	R2 <- as.integer(if (bip) e$RB else e$R_eff)
	if (bip && (R1 == 0L || R2 == 0L)) R1 <- R2 <- 0L
	dyn_uv <- isTRUE(e$dynamic_uv) && R1 > 0L
	resp <- .lame_core_response(Y, family)
	# explicit cutpoints: the categories coded over the whole panel
	ord_ex <- identical(family, "ordinal") && isTRUE(e$use_explicit_cutpoints)
	if (ord_ex) resp$yv <- as.integer(ifelse(is.na(e$Y_int), -1L, e$Y_int - 1L))
	# symmetric fits: the design as the likelihood sees it, each slice at the mean of its two triangles
	x <- if (sym && p > 0L) {
		Xs <- X
		for (t in seq_len(N)) Xs[, , , t] <- .ame_core_sym_design(array(X[, , , t], c(nr, nc, p)))
		as.numeric(Xs)
	} else as.numeric(X)
	x[is.na(x)] <- 0
	dat <- list(
		two = as.integer(bip),
		fam = match(family, c("normal", "binary", "ordinal", "poisson")) - 1L,
		nr = nr,
		nc = nc,
		T = N,
		p = as.integer(p),
		R1 = R1,
		R2 = R2,
		yc = resp$yc,
		yv = resp$yv,
		yn = resp$yn,
		X = x,
		one = one,
		dyn_ab = dyn_ab,
		dyn_uv = dyn_uv,
		rvar = isTRUE(e$rvar),
		cvar = isTRUE(e$cvar),
		dcor = !bip && !sym && isTRUE(e$dcor),
		sym = sym,
		# a correlation per period
		dyn_rho = isTRUE(e$dynamic_rho),
		ord_ex = ord_ex,
		# kind of the moving positions' transitions: 0 ar1, 1 t, 2 snap
		uvkind = if (dyn_uv) match(e$dynamic_uv_kind %||% "ar1", c("ar1", "t", "snap")) - 1L else 0L
	)
	# moving coefficients on the core's own path step, actor-specific slopes
	gen <- .lame_core_gen(e)
	pa <- !is.null(e$dynamic_beta_per_actor)
	# time gaps between periods: positions, effects and coefficient paths step over a gap d
	# (ar(1) coefficient rho^d; snap resets with probability 1 - (1 - pi_snap)^d)
	if (!is.null(e$time_index) && N > 1L && (dyn_uv || gen || dyn_ab)) dat$gaps <- diff(as.numeric(e$time_index))
	# poisson exposure: y ~ poisson(exposure_t exp(z)), the log exposure of each period
	if (identical(family, "poisson") && isTRUE(e$poisson_exposure_active)) dat$loff <- log(as.numeric(e$period_exposure))
	list(
		bip = bip, family = family, Y = Y, N = N, nr = nr, nc = nc, p = p, X = X, mg = mg,
		dyn_ab = dyn_ab, sym = sym, R1 = R1, R2 = R2, dyn_uv = dyn_uv, resp = resp, ord_ex = ord_ex,
		dat = dat, gen = gen, pa = pa
	)
}

# the core's prior settings, read from the resolved prior list
.lame_core_prior <- function(
	e, bip, p, mg, N, X, R1, nr, family, dyn_uv, sym, gen, dat, pa, dyn_ab
) {
	prior <- e$prior
	g <- as.numeric(e$g)
	if (bip) {
		iV0 <- if (p > 0L) diag(1 / rep_len(g, p), p) else matrix(0, 0L, 0L)
	} else if (p > 0L) {
		xx <- e$xxLong
		if (!is.null(mg) && !is.null(xx)) xx <- .lame_core_sym_merge_xx(xx, mg)
		if (is.null(xx) || !identical(dim(xx)[1:2], c(p, p))) {
			xx <- array(0, c(p, p, N))
			for (t in seq_len(N)) {
				mt <- matrix(X[, , , t], ncol = p)
				gone <- if (is.null(e$Y)) integer(0) else .lame_cells_without_outcome(.lame_period_cells(e$Y, t))
				xx[, , t] <- .lame_prior_cross(mt, if (length(gone) < nrow(mt)) gone else integer(0), crossprod(mt))
			}
		}
		# the panel prior over the periods that hold an observed cell (.lame_replicated_prior)
		iV0 <- .lame_replicated_prior(xx, g[1L], p, N, empty = if (!is.null(e$Y)) .lame_rho_empty_periods(e$Y))
	} else iV0 <- matrix(0, 0L, 0L)
	# the level of the response enters no prior (R/residual_variance_prior.R)
	level_free <- .lame_level_free(family, e$intercept)
	iV0_joint <- iV0
	if (level_free) iV0 <- .lame_prior_flat_first(iV0)
	unit_var <- as.numeric(e$unit_var)
	pr <- list(
		iV0 = iV0,
		beta_s2 = bip,
		center = isTRUE(e$intercept),
		Sab0 = prior$Sab0,
		eta0 = as.numeric(prior$etaab %||% prior$eta0),
		s20 = as.numeric(e$s2_prior_scale %||% 1),
		nu0 = 1,
		rho_power = .lame_rho_prior_power(),
		rho_steps = 4L,
		Suv0 = if (!bip && R1 > 0L) e$uv_prior_static$Suv0 else matrix(0, 0L, 0L),
		kappa0 = if (!bip && R1 > 0L) as.numeric(e$uv_prior_static$kappa0) else 2,
		wG = as.numeric(e$weight_prior_var %||% unit_var),
		G_cap = if (bip) as.numeric(prior$G_max %||% e$g_rail_default) else Inf,
		rasab = FALSE,
		SS = as.integer(round(sqrt(nr))),
		sab_tiny = 1e-8 * unit_var
	)
	pr <- .ame_core_family_moves(pr, family, prior)
	# binary scale orbit every bso_every sweeps when on
	if (identical(family, "binary")) pr$scale_every <- if (isTRUE(e$bso_on)) as.integer(e$bso_every) else 0L
	# one-mode static positions: the scale split of U and V and the gauge U A, V A^-T every sweep
	# (prior$uv_split_move = FALSE switches it off)
	pr$uv_gauge_static <- isTRUE(e$uv_split_on) && !dyn_uv && !bip && R1 > 0L
	if (sym) {
		# positions U L U' with weights L_r ~ N(0, weight_prior_var), no Wishart prior; static
		# coordinates shrunk after half the burn-in, each column's scale split against its weight
		pr$Suv0 <- pr$kappa0 <- NULL
		pr$uv_gauge_static <- FALSE
		pr$l_var <- as.numeric(e$weight_prior_var %||% unit_var)
		pr$shrink_after <- as.integer(floor(0.5 * e$burn))
		pr$uv_split_sym <- isTRUE(e$uv_split_sym_on) && !dyn_uv && R1 > 0L
	}
	if (gen) {
		# moving slices: block, kind (0 ar1, 1 rw1, 2 rw2 / matern32) and innovation scale of each
		bd <- e$beta_dyn
		sidx <- bd$static_idx
		kinds <- unname(e$beta_kind_by_group)
		tpos <- if (!is.null(e$time_index)) as.numeric(e$time_index) else seq_len(N)
		dat$dk <- as.integer(bd$dynamic_idx - 1L)
		dat$dgrp <- as.integer(e$group_id - 1L)
		dat$gkind <- as.integer(ifelse(kinds == "ar1", 0L, ifelse(kinds == "rw1", 1L, 2L)))
		dat$lam <- as.numeric(diag(as.matrix(e$Lambda_full)))
		dat$Kfix <- lapply(seq_along(bd$dynamic_idx), function(m) {
			k <- kinds[e$group_id[m]]
			if (k %in% c("rw2", "matern32")) unname(
				.lame_beta_change_precision(k, N, prior$matern32_length_scale, tpos)
			)
			else matrix(0, 0L, 0L)
		})
		# priors of the static coefficients, ar1 means, rw2 / matern32 levels and rw1 first states,
		# and the block hyperparameters with their pooling
		pr$iVs <- if (!length(sidx)) {
			matrix(0, 0L, 0L)
		} else if (bip) diag(1 / .lame_static_g_scale(g, sidx), length(sidx)) else unname(as.matrix(e$static_P0))
		pr$v0 <- as.numeric(if (bip) e$beta_mu_g else e$beta_mu_v0 %||% e$beta_mu_g)
		pr$v0_s2 <- bip
		pr$m0r <- as.numeric(e$beta0_mean)
		pr$b0r <- as.numeric(diag(as.matrix(e$beta0_cov)))
		pr$pool_sigma <- e$dynamic_beta_pool %in% c("sigma", "both") && bd$n_groups >= 2L
		pr$pool_rho <- e$dynamic_beta_pool %in% c("rho", "both") && identical(e$dynamic_beta_kind, "ar1") && e$n_ar1_groups >= 2L
		pr$rb_mean <- as.numeric(prior$rho_beta_mean)
		pr$rb_sd <- as.numeric(prior$rho_beta_sd)
		pr$rb_lo <- as.numeric(prior$rho_beta_lower)
		pr$rb_up <- as.numeric(prior$rho_beta_upper)
		pr$sg_shape <- as.numeric(prior$sigma_beta_shape)
		pr$sg_scale <- as.numeric(prior$sigma_beta_scale)
		if (!is.null(mg)) {
			# merged node covariates: the same priors on the merged design x_i + x_j
			xm <- .lame_core_sym_merge_xx(e$XtX_per_t, mg)
			Pm <- crossprod(mg$M, e$panel_P %*% mg$M)
			sk <- match(sidx, mg$keep)
			dat$dk <- as.integer(mg$dk_core - 1L)
			dat$dgrp <- dat$dgrp[mg$dkeep]
			dat$lam <- as.numeric(
				diag(build_beta_state_scales(list(dynamic_idx = mg$dk_core), xm, e$n_dyads_per_t)[[1L]])
			)
			dat$Kfix <- dat$Kfix[mg$dkeep]
			pr$iVs <- if (length(sk)) unname(.lame_static_panel_precision(Pm, sk)) else matrix(0, 0L, 0L)
			pr$v0 <- if (is.null(e$beta_mu_v0)) pr$v0[mg$dkeep] else as.numeric(.lame_static_panel_var(Pm, mg$dk_core))
			pr$m0r <- pr$m0r[mg$dkeep]
			pr$b0r <- pr$b0r[mg$dkeep]
			if (is.null(prior$beta0_var)) {
				nd_tot <- max(sum(unlist(e$n_dyads_per_t)), 1)
				for (j in match(match(mg$rb, mg$keep), mg$dk_core)) {
					ms <- sum(vapply(xm, function(m) m[mg$dk_core[j], mg$dk_core[j]], numeric(1))) / nd_tot
					pr$b0r[j] <- as.numeric(e$beta0_var) / (if (is.finite(ms) && ms > 0) ms else 1)
				}
			}
		}
		if (level_free) {
			# the intercept among the moving coefficients: the long-run mean of its ar1 path and the level of
			# its rw2 or matern32 path are flat, the first state of its rw1 path is centred at the level of
			# the response unless the caller gave its mean; a static intercept is flat
			j0 <- match(0L, dat$dk)
			if (is.na(j0)) {
				if (length(pr$iVs)) pr$iVs <- .lame_prior_flat_first(pr$iVs)
			} else if (dat$gkind[dat$dgrp[j0] + 1L] == 1L) {
				if (is.null(prior$beta0_mean)) pr$m0r[j0] <- .lame_response_level(e$Y, family, dat$loff)
			} else pr$v0[j0] <- Inf
		}
	}
	if (pa) {
		# actor-specific slopes of one dyadic covariate, a path per row (or column) actor
		dat$pa <- as.integer(e$per_actor_design_idx - 1L)
		dat$pa_row <- identical(e$dynamic_beta_per_actor, "row")
		pr$sa_shape <- as.numeric(prior$sigma_actor_shape)
		pr$sa_scale <- as.numeric(prior$sigma_actor_scale)
		pr$ra_s1 <- as.numeric(prior$rho_actor_shape1)
		pr$ra_s2 <- as.numeric(prior$rho_actor_shape2)
	}
	if (dyn_ab) {
		# prior precision of the static coefficients: with a moving intercept, the marginal of the panel
		# prior on the other slices (its Schur complement)
		P0 <- iV0_joint
		pr$iV0x <- if (gen) {
			pr$iVs
		} else if (!isTRUE(e$intercept)) {
			P0
		} else if (p > 1L) {
			P0[-1L, -1L, drop = FALSE] - P0[-1L, 1L, drop = FALSE] %*% solve(
				P0[1L, 1L, drop = FALSE],
				P0[1L, -1L, drop = FALSE]
			)
		} else matrix(0, 0L, 0L)
		if (isTRUE(e$intercept) && !gen) {
			# the first state of the intercept path is centred at the level of the response
			pr$b0_mean <- if (level_free && is.null(prior$beta0_mean)) {
				.lame_response_level(e$Y, family, dat$loff)
			} else as.numeric(e$beta0_mean %||% 0)[1L]
			pr$b0_var <- as.numeric(e$beta0_var)
			pr$sb_shape <- as.numeric(prior$sigma_beta_shape)
			pr$sb_scale <- as.numeric(prior$sigma_beta_scale)
		}
		pr$rab_mean <- as.numeric(prior$rho_ab_mean)
		pr$rab_sd <- as.numeric(prior$rho_ab_sd)
		pr$sab_shape <- as.numeric(prior$sigma_ab_shape)
		pr$sab_scale <- as.numeric(prior$sigma_ab_scale)
		pr$ab_cap <- as.numeric(prior$ab_var_cap %||% Inf)
	}
	# a normal response holds the caps on the stationary variances in units of s2 (.lame_cap_unit)
	pr$cap_s2 <- identical(family, "normal")
	if (dyn_uv) {
		pr$ruv_mean <- as.numeric(prior$rho_uv_mean)
		pr$ruv_sd <- as.numeric(prior$rho_uv_sd)
		# the inverse gamma on the stationary variance, or on the innovation variance (R/uv_var_prior.R)
		pr$uv_innov <- !.lame_uv_var_stationary(prior)
		pr$w_shape <- as.numeric(.lame_uv_ig_shape(prior))
		pr$w_scale <- as.numeric(.lame_uv_var_scale(prior))
		pr$w_cap <- as.numeric(prior$uv_var_cap %||% Inf)
		pr$box <- as.numeric(prior$uv_max_abs %||% Inf)
		pr$sig_cap <- as.numeric(prior$sigma_uv_max %||% Inf)
		# gauge moves of the paths (rho_uv's mirror, tail rotations, reflections);
		# prior$uv_split_move = FALSE switches them off
		pr$gauge_moves <- !identical(prior[["uv_split_move"]], FALSE)
		if (bip) pr$G_cap <- as.numeric(prior$G_max %||% e$g_rail_default)
		# kind t: degrees of freedom of the local scales; kind snap: the reset scale (0 ties it to the
		# stationary variance) and the beta prior of the reset probability
		pr$t_nu <- as.numeric(prior$t_nu %||% 4)
		pr$kap2 <- if (is.null(prior$snap_kappa)) 0 else as.numeric(prior$snap_kappa)^2
		pr$pi_a <- as.numeric(prior$snap_pi_a %||% 1)
		pr$pi_b <- as.numeric(prior$snap_pi_b %||% 9)
	}
	list(
		prior = prior, pr = pr, dat = dat
	)
}

# the core's starting state: lame()'s own
.lame_core_init <- function(
	e, sym, family, resp, nr, N, nc, dat, R1, R2, bip, gen, mg, prior, pa, dyn_ab, dyn_uv, pr, ord_ex
) {
	# starting state: lame()'s own
	Z <- e$Z
	if (sym) {
		Z <- array(.ame_core_start_z_sym(Z, family, resp$yc, resp$yv, nr), dim(Z))
	} else if (identical(family, "ordinal")) {
		for (t in seq_len(N)) {
			idx <- (t - 1L) * nr * nc + seq_len(nr * nc)
			Z[, , t] <- .ame_core_start_z(Z[, , t], family, resp$yv[idx])
		}
	}
	z <- as.numeric(Z)
	z[!is.finite(z)] <- 0
	mat0 <- function(m, r, k) if (k > 0L && !is.null(m)) unname(matrix(as.numeric(m), r, k)) else matrix(0, r, 0L)
	beta <- as.numeric(e$beta)
	init <- list(
		Z = z,
		beta = beta,
		a = as.numeric(e$a),
		b = as.numeric(e$b),
		Sab = unname(as.matrix(e$Sab)),
		s2 = if (dat$dyn_rho) as.numeric(.lame_expand_s2(e$s2, N)) else as.numeric(e$s2),
		rho = if (dat$dyn_rho) as.numeric(.lame_expand_rho(e$rho, N)) else if (dat$dcor) as.numeric(.lame_rho_scalar(e$rho)) else 0,
		U = mat0(if (length(dim(e$U)) == 3L) e$U[, , 1L] else e$U, nr, R1),
		V = mat0(if (length(dim(e$V)) == 3L) e$V[, , 1L] else e$V, nc, R2),
		G = if (bip && R1 > 0L) unname(as.matrix(e$G)) else matrix(0, 0L, 0L)
	)
	if (gen) {
		# paths (coefficients x periods), ar1 means and block hyperparameters; the core holds the moving
		# slots of beta at 0
		init$bd <- unname(t(e$beta_dyn_path))
		init$mu <- as.numeric(e$beta_mu)
		if (!is.null(mg)) {
			# a merged node covariate starts at the mean of its row and column paths
			dk <- e$beta_dyn$dynamic_idx
			jr <- match(mg$rb, dk)
			jc <- match(mg$cb, dk)
			init$bd[jr, ] <- (init$bd[jr, , drop = FALSE] + init$bd[jc, , drop = FALSE]) / 2
			init$mu[jr] <- (init$mu[jr] + init$mu[jc]) / 2
			init$bd <- init$bd[mg$dkeep, , drop = FALSE]
			init$mu <- init$mu[mg$dkeep]
			init$beta <- init$beta[mg$keep]
		}
		init$rho_g <- as.numeric(e$rho_beta_by_group)
		init$sig_g <- as.numeric(e$sigma_beta_by_group)
		init$pool_b <- as.numeric(prior$sigma_beta_scale)
		init$pool_m <- as.numeric(e$pool_rho_mu %||% 0)
		init$pool_tau <- as.numeric(e$pool_rho_tau %||% 1)
	}
	if (pa) {
		init$th <- unname(as.matrix(e$theta_actor))
		init$rho_a <- as.numeric(e$rho_actor)
		init$sig_a2 <- as.numeric(e$sigma_actor_sq)
	}
	if (dyn_ab) {
		# with an intercept: its path, then the static coefficients (beta[1] held at 0)
		if (isTRUE(e$intercept) && !gen) {
			init$b0 <- as.numeric(e$beta_dyn_path[, 1L])
			init$beta <- c(0, as.numeric(e$beta_static))
			init$sig_b <- as.numeric(e$sigma_beta_by_group[1L])
		}
		init$a <- as.numeric(e$a_lev)
		init$b <- as.numeric(e$b_lev)
		init$da <- unname(matrix(e$a_mat - e$a_lev, nr, N))
		init$db <- unname(matrix(e$b_mat - e$b_lev, nc, N))
		# a margin switched off is zero
		if (!isTRUE(e$rvar)) init$a[] <- init$da[] <- 0
		if (!isTRUE(e$cvar)) init$b[] <- init$db[] <- 0
		init$rho_ab <- as.numeric(e$rho_ab)
		init$sig_ab <- as.numeric(e$sigma_ab)
	}
	if (dyn_uv) {
		init$Ud <- array(as.numeric(e$U_cube), c(nr, R1, N))
		init$Vd <- array(as.numeric(e$V_cube), c(nc, R2, N))
		ruv <- as.numeric(e$rho_uv)
		init$rho_uv <- ruv
		init$w_uv <- as.numeric(e$sigma_uv)^2 / max(1 - ruv^2, 1e-6)
		if (is.finite(pr$w_cap)) init$w_uv <- min(init$w_uv, 0.75 * pr$w_cap)
	}
	if (sym) {
		# one effect (path) per actor; positions V = U diag(L), unit-variance paths when they move
		init$b <- init$a
		if (dyn_ab) init$db <- init$da
		init$L <- if (dyn_uv) as.numeric(e$L_dyn) else .ame_core_sym_weights(init$U, init$V)
		if (dyn_uv) init$w_uv <- 1
	}
	if (dyn_uv) {
		# the kind's state lame() holds (local scales, resets, reset probability); the core fills the rest
		kst <- function(x, r) if (is.matrix(x) && identical(dim(x), c(as.integer(r), N))) unname(x)
		init$lam_u <- kst(e$lambda_u, nr)
		init$lam_v <- kst(e$lambda_v, nc)
		init$del_u <- kst(e$delta_uv, nr)
		init$del_v <- kst(e$delta_uv_v, nc)
		init$pi_snap <- as.numeric(e$pi_snap %||% (pr$pi_a / (pr$pi_a + pr$pi_b)))
		init <- init[!vapply(init, is.null, logical(1L))]
	}
	if (ord_ex) {
		init$alpha <- as.numeric(e$alpha)
		init$tau_prop <- as.numeric(e$tau_prop)
	}
	list(
		init = init
	)
}

# what the core stores per draw: the categories of an ordinal response, the replicate count, and the
# tied symmetric coefficients
.lame_core_store <- function(family, Y, N, e, ord_ex, sym, mg) {
	ord_lv <- ord_cu <- list()
	if (identical(family, "ordinal")) {
		ord_all <- .ame_core_ordinal(Y)
		for (t in seq_len(N)) {
			# a period with no observed cell takes the categories and shares of all periods, as simulate() does
			o <- if (any(!is.na(Y[, , t]))) .ame_core_ordinal(Y[, , t]) else ord_all
			ord_lv[[t]] <- o$levels
			ord_cu[[t]] <- o$cum
		}
	}
	store <- list(
		panel = TRUE,
		intercept = isTRUE(e$intercept),
		center_rep = FALSE,
		gof = isTRUE(e$gof),
		sum_a = FALSE,
		sum_b = FALSE,
		chain_a = FALSE,
		chain_b = FALSE,
		chain = FALSE,
		save_a = FALSE,
		save_b = FALSE,
		save_uv = FALSE,
		thin_ab = 1L,
		thin_uv = 1L,
		n_rep = if (identical(family, "ordinal")) .predictive_replicates else 1L,
		ord_levels = ord_lv,
		ord_cum = ord_cu,
		ord_ex_levels = if (ord_ex) as.numeric(e$ord_lvls) else 0,
		# saved augmented-data scores: the core takes them from the latent array of each stored draw
		ll_aug = (isTRUE(e$save_log_lik) || identical(e$save_log_lik, "chunked")) && identical(e$log_lik_method, "augmented")
	)
	# symmetric fits: row and column coefficients of each node covariate stored at their mean
	if (sym) {
		store <- c(
			store,
			if (is.null(mg)) .ame_core_sym_tie(length(e$rb), e$intercept) else list(
				# merged node covariates have one path; the static ones keep their two slots, tied
				tie_r = as.integer(match(mg$rb_static, mg$keep) - 1L),
				tie_c = as.integer(match(mg$cb_static, mg$keep) - 1L)
			)
		)
	}
	list(
		store = store
	)
}

# lame()'s chain on the core; `progress` runs between blocks of sweeps and stops the chain on FALSE
.lame_core_sample <- function(
	e,
	progress = .ame_core_progress(e, e$burn, e$nscan, isTRUE(e$verbose)),
	progress_state = FALSE,
	ctl_extra = NULL
) {
	inp <- .lame_core_inputs(e)
	mg <- inp$merge
	if (!is.null(mg)) {
		# merged node covariates: states passed to progress and to the periodic save in lame()'s layout
		if (isTRUE(progress_state) && !is.null(progress)) {
			prog <- progress
			progress <- function(s, state) prog(s, .lame_core_sym_expand_state(state, mg))
		}
		if (!is.null(ctl_extra$save)) {
			sv <- ctl_extra$save
			ctl_extra$save <- function(part) sv(.lame_core_sym_expand(part, mg))
		}
	}
	burn <- e$burn
	nscan <- e$nscan
	store_at <- .ame_store_sweeps(e$odens, burn, nscan)
	out <- .ame_core_call(
		inp$dat,
		inp$prior,
		inp$init,
		burn,
		nscan,
		store_at,
		inp$store,
		progress,
		progress_state,
		ctl_extra
	)
	out$dims <- inp$dat[c("nr", "nc", "T", "p", "R1", "R2", "dyn_ab", "dyn_uv", "two")]
	if (!is.null(mg)) {
		out <- .lame_core_sym_expand(out, mg)
		out$dims$p <- mg$p
	}
	out
}

# size the empty per-draw stores of `e` to the `n` draws the core stored, before the replay
# (n / thin_ab for effect draws, n + 1 for the goodness-of-fit array; sized stores are kept)
.lame_core_grow_stores <- function(e, n) {
	n <- as.integer(n)
	grow <- function(x, along, m) {
		if (is.null(x)) return(x)
		d <- dim(x)
		if (is.null(d)) {
			if (length(x) != 0L || m == 0L) return(x)
			return(rep(x[NA_integer_], m))
		}
		if (d[along] != 0L || m == 0L) return(x)
		dn <- dimnames(x)
		d[along] <- m
		y <- array(x[NA_integer_], d)
		if (!is.null(dn)) {
			dn[along] <- list(NULL)
			dimnames(y) <- dn
		}
		y
	}
	for (nm in c(
		"BETA", "VC", "LOG_LIK", "UV_MEAN",
		"RHO_AB", "SIGMA_AB", "RHO_UV", "SIGMA_UV", "PI_SNAP", "SNAP_DRAWS", "SNAP_DRAWS_V"
	)) {
		if (exists(nm, envir = e, inherits = FALSE)) assign(nm, grow(get(nm, envir = e), 1L, n), envir = e)
	}
	fc <- e$FC_STATE
	for (nm in names(fc)) fc[[nm]] <- grow(fc[[nm]], length(dim(fc[[nm]])), n)
	e$FC_STATE <- fc
	# draw arrays that keep the draw in their last margin
	grow_last <- function(nms, k) {
		for (nm in nms) {
			x <- e[[nm]]
			if (!is.null(x)) assign(nm, grow(x, length(dim(x)), k), envir = e)
		}
	}
	grow_last(c("U_DRAWS", "V_DRAWS", "U_SAMPLES", "V_SAMPLES", "G_SAMPLES"), n)
	if (isTRUE(e$posterior_opts$save_ab)) {
		m <- floor(n / e$thin_ab)
		grow_last(c("A_SAMPLES", "B_SAMPLES", "A_LEVEL_SAMPLES", "B_LEVEL_SAMPLES"), m)
		if (length(e$ab_draw_index) == 0L) {
			e$ab_draw_index <- seq_len(m) * e$thin_ab
		}
	}
	G <- e$GOF
	if (!is.null(G) && length(dim(G)) == 3L && dim(G)[3L] == 1L && n > 0L) {
		y <- array(G[NA_integer_], c(dim(G)[1:2], n + 1L))
		y[, , 1L] <- G[, , 1L]
		dn <- dimnames(G)
		dn[[3L]] <- c("obs", seq_len(n))
		dimnames(y) <- dn
		e$GOF <- y
	}
	invisible(NULL)
}
