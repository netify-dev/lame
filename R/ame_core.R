# compiled core of ame() (src/ame_core.cpp): which calls it runs, and the call itself; the core runs
# the whole chain and stores what the fit needs at the stored draws

# column blocks of the latent step, each with its own generator stream, so a seed's draws do not
# depend on the number of threads
.ame_core_blocks <- 16L

# sweeps from `from` to `to` at multiples of `every` from `origin`, without a vector over all sweeps
.ame_sweeps_every <- function(every, from, to, origin = 0) {
	first <- origin + ceiling((from - origin) / every) * every
	if (first > to) return(integer(0))
	as.integer(seq(first, to, by = every))
}

# the sweeps a chain stores, one rule for every core: every odens-th sweep counted from the end of
# burn-in, so a run of nscan sweeps after burn-in stores floor(nscan / odens) draws
.ame_store_sweeps <- function(odens, burn, nscan) {
	.ame_sweeps_every(odens, burn + 1, burn + nscan, burn)
}

# seconds between returns to r (progress, user interrupt)
.ame_core_block_seconds <- 0.25

# threads inside a sweep: from 10000 cells (a count cell weighs 4), the cores left over by parallel
# chains, at most 4; the draws are the same at any thread count
.ame_core_env <- new.env(parent = emptyenv())
.ame_core_env$chains_running <- 1L
.ame_core_thread_cells <- 10000L
.ame_core_threads_max <- 4L
.ame_core_threads <- function(n_cells, weight = 1) {
	if (n_cells * weight < .ame_core_thread_cells) return(1L)
	.ame_core_threads_free()
}

# logical cores of the machine, read once a session
.ame_core_cores <- function() {
	if (is.null(.ame_core_env$cores)) .ame_core_env$cores <- parallel::detectCores(logical = TRUE)
	.ame_core_env$cores
}

# cores left to this chain: options(lame.cores) or all but one, shared by the running chains,
# at most `cap`; one in a forked process that is not a chain or worker of the package
.ame_core_threads_free <- function(cap = .ame_core_threads_max) {
	busy <- max(1L, as.integer(.ame_core_env$chains_running))
	if (busy == 1L && ae_forked_child_cpp()) return(1L)
	as.integer(max(1L, min(cap, floor(.ame_core_cores_free() / busy))))
}

# kernel threads and forked workers of a fast fit outside the chains: the free cores, at most 8
.ame_core_fast_max <- 8L

# cores the package may use: options(lame.cores), else all but one and at most OMP_NUM_THREADS when
# that is a positive whole number; within .ame_core_cores_cap() either way
.ame_core_cores_free <- function() {
	cores <- getOption("lame.cores", NULL)
	if (!is.numeric(cores) || length(cores) != 1L || !is.finite(cores)) {
		cores <- max(1L, .ame_core_cores() - 1L, na.rm = TRUE)
		omp_n <- suppressWarnings(as.numeric(Sys.getenv("OMP_NUM_THREADS")))
		if (is.finite(omp_n) && omp_n >= 1 && omp_n == floor(omp_n)) cores <- min(cores, omp_n)
	}
	cores <- min(cores, .ame_core_cores_cap())
	max(1L, floor(cores))
}

# the most cores of any count (threads, chains, workers): 2 while R CMD check runs, and at most
# OMP_THREAD_LIMIT when that is a positive whole number
.ame_core_cores_cap <- function() {
	cap <- Inf
	limit <- Sys.getenv("_R_CHECK_LIMIT_CORES_")
	if (nzchar(limit) && !identical(toupper(limit), "FALSE") || nzchar(Sys.getenv("_R_CHECK_PACKAGE_NAME_"))) {
		cap <- 2L
	}
	omp <- suppressWarnings(as.numeric(Sys.getenv("OMP_THREAD_LIMIT")))
	if (is.finite(omp) && omp >= 1 && omp == floor(omp)) cap <- min(cap, omp)
	cap
}

# forked workers for `n` pieces of one fast fit: at most `n`, options(lame.cores) if set, else the
# free cores up to 8; one on windows, in a forked process and while chains run
.ame_core_workers <- function(n) {
	if (identical(.lame_chains_os(), "windows") || ae_forked_child_cpp()) return(1L)
	if (max(1L, as.integer(.ame_core_env$chains_running)) > 1L) return(1L)
	k <- getOption("lame.cores", NULL)
	cap <- if (is.numeric(k) && length(k) == 1L && is.finite(k)) Inf else .ame_core_fast_max
	as.integer(max(1L, min(n, cap, .ame_core_cores_free())))
}

# ame()'s periodic save: at each save_interval share of the run, the fit so far is saved to out_file
# (`GOF` holds the observed statistics in its first row)
.ame_core_save <- function(
	out_file,
	burn,
	nscan,
	odens,
	save_interval,
	BETA,
	VC,
	GOF,
	X,
	Y,
	symmetric,
	model.name,
	two_mode = FALSE,
	sym_keep = NULL
) {
	if (is.null(out_file)) return(NULL)
	pts <- .ame_sweeps_every(odens, burn, nscan + burn)
	pts <- pts[round(stats::quantile(seq_along(pts), probs = seq(save_interval, 1, save_interval)))]
	warned <- FALSE
	list(save_at = as.integer(pts), save = function(part) {
		k <- part$n_stored
		named <- function(M, like, keep = NULL) {
			if (!is.null(keep)) M <- matrix(M, k)[, keep, drop = FALSE]
			M <- matrix(M, k, ncol(like))
			colnames(M) <- colnames(like)
			M
		}
		G <- NULL
		if (!is.null(GOF) && length(part$GOF)) {
			G <- GOF[seq_len(k + 1L), , drop = FALSE]
			G[1L + seq_len(k), seq_len(ncol(part$GOF))] <- part$GOF
			if (!is.null(part$GOF_custom)) G[1L + seq_len(k), ncol(part$GOF) + seq_len(ncol(part$GOF_custom))] <- part$GOF_custom
		}
		fin <- part$final
		# in the form of the fit's own start_vals
		start_vals <- list(
			Z = fin$Z,
			beta = as.numeric(fin$beta),
			a = as.numeric(fin$a),
			b = as.numeric(fin$b),
			U = fin$U,
			V = fin$V
		)
		if (two_mode) start_vals$G <- fin$G else start_vals$rho <- fin$rho
		start_vals$s2 <- fin$s2
		start_vals$Sab <- fin$Sab
		fit <- list(
			APM = as.numeric(part$APS) / max(k, 1L),
			BPM = as.numeric(part$BPS) / max(k, 1L),
			BETA = named(part$BETA, BETA, sym_keep),
			VC = named(part$VC, VC, if (isTRUE(symmetric)) c(1L, 5L)),
			GOF = G,
			X = X,
			Y = Y,
			start_vals = start_vals,
			symmetric = symmetric,
			model.name = model.name
		)
		warned <<- .lame_save_fit(fit, out_file, warned)
		invisible(NULL)
	})
}

# the user's goodness-of-fit statistics of a replicate at each stored draw (NA where the function
# fails, failures counted in `tracker`)
.ame_core_custom_gof <- function(custom_gof, n, tracker, Y) {
	if (is.null(custom_gof) || !isTRUE(n > 0)) return(NULL)
	list(n = as.integer(n), fn = function(Ys) {
		Ys[is.nan(Ys)] <- NA
		dimnames(Ys) <- dimnames(Y)
		out <- rep(NA_real_, n)
		if (is.function(custom_gof)) {
			tryCatch(out[] <- .custom_gof_value(custom_gof, Ys, n), error = .lame_halt_through(function(e) .record_custom_gof_err(tracker, e)))
		} else {
			for (i in seq_along(custom_gof)) if (is.function(custom_gof[[i]])) {
				tryCatch(out[i] <- .custom_gof_value(custom_gof[[i]], Ys, 1L), error = .lame_halt_through(function(e) .record_custom_gof_err(tracker, e)))
			}
		}
		out
	})
}

# progress between blocks: the caller's burn-in bar, then its sampling bar. A run without burn-in (burn = 0,
# every continuation by lame_resume()) has no burn-in bar to close: its sampling bar is opened at the first block
.ame_core_progress <- function(env, burn, nscan, verbose) {
	if (!isTRUE(verbose)) return(NULL)
	in_burn <- burn > 0
	sampling <- FALSE
	function(s) {
		if (in_burn && s > burn) {
			cli::cli_progress_done(.envir = env)
			in_burn <<- FALSE
		}
		if (!in_burn && !sampling) {
			cli::cli_progress_bar("Sampling", total = nscan, clear = TRUE, .envir = env)
			sampling <<- TRUE
		}
		cli::cli_progress_update(set = if (in_burn) s else s - burn, .envir = env)
		TRUE
	}
}

# design array nr x nc x p as the core reads it (missing values zero, slices of ones flagged)
.ame_core_design <- function(X) {
	p <- if (is.null(X)) 0L else dim(X)[3L]
	if (p == 0L) return(list(X = numeric(0), one = integer(0), p = 0L))
	x <- as.numeric(X)
	x[is.na(x)] <- 0
	one <- vapply(seq_len(p), function(k) as.integer(all(X[, , k] == 1, na.rm = FALSE) %in% TRUE), integer(1L))
	list(X = x, one = one, p = p)
}

# codes (binary 0 / 1, other 1, missing -1), ordinal categories from 0 and counts (as doubles,
# exact beyond the integer range)
.ame_core_response <- function(Y, family) {
	miss <- is.na(Y)
	yc <- if (identical(family, "binary")) ifelse(miss, -1L, as.integer(Y > 0)) else ifelse(miss, -1L, 1L)
	yv <- rep(-1L, length(Y))
	yn <- rep(-1, length(Y))
	if (identical(family, "ordinal")) {
		lv <- sort(unique(Y[!miss]))
		yv <- ifelse(miss, -1L, match(Y, lv) - 1L)
	}
	if (identical(family, "poisson")) yn <- ifelse(miss, -1, round(as.numeric(Y)))
	list(yc = as.integer(yc), yv = as.integer(yv), yn = as.numeric(yn))
}

# categories and cumulative shares of the observed ordinal values (simY_ord)
.ame_core_ordinal <- function(Y) {
	y <- as.vector(Y)
	y <- y[!is.na(y)]
	lv <- sort(unique(y))
	cnt <- tabulate(match(y, lv), nbins = length(lv))
	list(levels = as.numeric(lv), cum = cumsum(cnt / sum(cnt)))
}

# latent start of the chain: missing values zero; ordinal values sorted by category, so that every
# truncation interval is non-empty
.ame_core_start_z <- function(Z, family, yv) {
	z <- as.numeric(Z)
	z[!is.finite(z)] <- 0
	if (identical(family, "ordinal")) {
		obs <- which(yv >= 0L)
		z[obs[order(yv[obs], z[obs])]] <- sort(z[obs])
	}
	z
}

# symmetric fits: one latent value per pair i < j, mirrored, diagonal zero; ordinal values sorted
# by the pairs' categories
.ame_core_start_z_sym <- function(Z, family, yc, yv, n) {
	z <- array(as.numeric(Z), c(n, n, length(Z) / (n * n)))
	z[!is.finite(z)] <- 0
	yc <- array(yc, dim(z))
	yv <- array(yv, dim(z))
	up <- which(upper.tri(diag(n)))
	# the mirror of each upper cell
	tr <- (up - 1L) %/% n + 1L + ((up - 1L) %% n) * n
	for (t in seq_len(dim(z)[3L])) {
		zt <- z[, , t]
		ct <- yc[, , t]
		vt <- yv[, , t]
		low <- ct[up] < 0L & ct[tr] >= 0L
		zp <- ifelse(low, zt[tr], zt[up])
		if (identical(family, "ordinal")) {
			k <- ifelse(low, vt[tr], vt[up])
			obs <- which(k >= 0L)
			zp[obs[order(k[obs], zp[obs])]] <- sort(zp[obs])
		}
		zt[up] <- zp
		zt[tr] <- zp
		diag(zt) <- 0
		z[, , t] <- zt
	}
	as.numeric(z)
}

# symmetric fits: the design as the likelihood sees it, each slice at the mean of its two triangles
.ame_core_sym_design <- function(X) {
	if (is.null(X) || dim(X)[3L] == 0L) return(X)
	for (k in seq_len(dim(X)[3L])) X[, , k] <- (X[, , k] + t(X[, , k])) / 2
	X
}

# symmetric fits: 0-based positions of the row and column coefficients of each node covariate,
# stored at their mean
.ame_core_sym_tie <- function(pr, intercept) {
	if (pr < 1L) return(list(tie_r = integer(0), tie_c = integer(0)))
	rb <- as.integer(isTRUE(intercept)) + seq_len(pr)
	list(tie_r = as.integer(rb - 1L), tie_c = as.integer(rb + pr - 1L))
}

# symmetric fits: stored coefficients kept on the fit (intercept, node covariates, dyadic), 1-based
.ame_core_sym_keep <- function(p, pr, intercept) {
	drop <- if (pr > 0L) as.integer(isTRUE(intercept)) + pr + seq_len(pr) else integer(0)
	setdiff(seq_len(p), drop)
}

# symmetric fits: the weights L of V = U L, from each column's largest coordinate
.ame_core_sym_weights <- function(U, V) {
	R <- NCOL(U)
	if (R == 0L) return(numeric(0))
	vapply(seq_len(R), function(r) {
		k <- which.max(abs(U[, r]))
		if (U[k, r] == 0) 1 else V[k, r] / U[k, r]
	}, numeric(1L))
}

# switches of the family moves: the binary scale orbit (every prior$binary_scale_every sweeps,
# 5 by default) and the ordinal scale, affine and location moves
.ame_core_family_moves <- function(pr, family, prior) {
	if (identical(family, "binary")) {
		pr$scale_every <- if (identical(prior[["binary_scale_move"]], FALSE)) 0L
		else max(1L, as.integer(prior[["binary_scale_every"]] %||% 5L))
	}
	if (identical(family, "ordinal")) pr$ord_every <- if (identical(prior[["ordinal_scale_move"]], FALSE)) 0L else 1L
	pr
}

# run the chain, storing draws at the sweeps `store_at`; `progress` gets the current state when
# `progress_state`, and `ctl_extra` holds further settings such as the periodic save
.ame_core_call <- function(
	dat,
	prior,
	init,
	burn,
	nscan,
	store_at,
	store,
	progress,
	progress_state = FALSE,
	ctl_extra = NULL
) {
	ctl <- c(
		list(
			burn = as.integer(burn),
			nscan = as.integer(nscan),
			threads = .ame_core_threads(dat$nr * dat$nc * (dat$T %||% 1L), if (identical(dat$fam, 3L)) 4 else 1),
			blocks = .ame_core_blocks,
			block_seconds = .ame_core_block_seconds,
			progress = progress,
			progress_state = isTRUE(progress_state) && !is.null(progress),
			store_at = as.integer(store_at)
		),
		store,
		ctl_extra
	)
	out <- .ame_core_run(dat, prior, init, ctl)
	if (isTRUE(out$interrupted)) .lame_abort("Sampling interrupted by the user.", class = "lame_interrupted")
	if (out$health[["nonfinite_state"]] > 0) {
		.lame_abort(
			c(
				"The sampler state became non-finite in {out$health[['nonfinite_state']]} of {out$sweeps} sweeps.",
				"i" = "No fit is returned."
			),
			class = "lame_sampler_failure",
			health = out$health
		)
	}
	out
}

# ame_unipartite(), directed: the chain from the state and priors the r side set up
.ame_core_unipartite <- function(
	Y,
	X,
	XX,
	mX,
	g,
	prior,
	family,
	rvar,
	cvar,
	dcor,
	R,
	intercept,
	Z,
	beta,
	a,
	b,
	rho,
	s2,
	Sab,
	U,
	V,
	unit_var,
	s2_prior_scale,
	burn,
	nscan,
	odens,
	gof,
	posterior_opts,
	env,
	verbose,
	custom = NULL,
	ctl_extra = NULL,
	symmetric = FALSE,
	pr_node = 0L,
	explicit = NULL
) {
	n <- nrow(Y)
	sym <- isTRUE(symmetric)
	if (sym) dcor <- FALSE
	des <- .ame_core_design(if (sym) .ame_core_sym_design(X) else X)
	p <- des$p
	resp <- .ame_core_response(Y, family)
	dat <- c(
		.ame_core_data(0L, family, n, n, p, as.integer(R), as.integer(R), resp, des, rvar, cvar, isTRUE(dcor)),
		list(
			sym = sym,
			# explicit cutpoints (`explicit`: list(alpha, tau_prop, levels)), coded globally
			ord_ex = !is.null(explicit)
		)
	)
	iV0 <- if (p > 0L) .beta_prior_precision(XX, mX, g) else matrix(0, 0L, 0L)
	# the level of the response enters no prior (R/residual_variance_prior.R)
	if (.lame_level_free(family, intercept)) iV0 <- .lame_prior_flat_first(iV0)
	pr <- list(
		iV0 = iV0,
		beta_s2 = FALSE,
		center = FALSE,
		Sab0 = prior$Sab0 %||% diag(2),
		eta0 = prior$eta0 %||% 4,
		s20 = s2_prior_scale %||% 1,
		nu0 = 1,
		rho_power = .lame_rho_prior_power(),
		rho_steps = 4L,
		Suv0 = if (R > 0) prior$Suv0 else matrix(0, 0L, 0L),
		kappa0 = if (R > 0) prior$kappa0 else 2,
		wG = unit_var,
		G_cap = Inf,
		rasab = identical(family, "binary") && isTRUE(rvar) && isTRUE(cvar),
		SS = as.integer(round(sqrt(n))),
		sab_tiny = 1e-8 * unit_var,
		# gauge move on the positions, as in lame(): split, column scales and shears
		uv_gauge_static = R > 0 && !sym && !identical(prior[["uv_split_move"]], FALSE)
	)
	if (sym) {
		# positions U L U' with weights L_r ~ N(0, unit_var), no Wishart prior; coordinates shrunk after
		# half the burn-in, each column's scale split against its weight
		pr$Suv0 <- pr$kappa0 <- NULL
		pr$rasab <- FALSE
		pr$l_var <- unit_var
		pr$shrink_after <- as.integer(floor(0.5 * burn))
		pr$uv_split_sym <- R > 0 && !identical(prior[["uv_split_move"]], FALSE)
	}
	pr <- .ame_core_family_moves(pr, family, prior)
	Zi <- if (sym) .ame_core_start_z_sym(Z, family, resp$yc, resp$yv, n) else .ame_core_start_z(Z, family, resp$yv)
	init <- .ame_core_init(
		Zi,
		beta,
		a,
		b,
		Sab,
		s2,
		rvar,
		cvar,
		rho = if (isTRUE(dcor)) as.numeric(rho) else 0,
		U = if (R > 0) unname(as.matrix(U)) else matrix(0, n, 0L),
		V = if (R > 0) unname(as.matrix(V)) else matrix(0, n, 0L),
		G = matrix(0, 0L, 0L)
	)
	if (sym) {
		# one effect per actor
		init$a <- init$b <- if (isTRUE(rvar)) (as.numeric(a) + as.numeric(b)) / 2 else rep(0, n)
		init$L <- .ame_core_sym_weights(init$U, init$V)
	}
	if (!is.null(explicit)) {
		init$alpha <- as.numeric(explicit$alpha)
		init$tau_prop <- as.numeric(explicit$tau_prop)
	}
	store_at <- .ame_store_sweeps(odens, burn, nscan)
	store <- c(
		.ame_core_store(
			Y,
			family,
			isTRUE(intercept) && p > 0L,
			R > 0,
			rvar,
			cvar,
			identical(family, "ordinal") && is.null(explicit),
			gof,
			posterior_opts
		),
		list(ord_ex_levels = if (is.null(explicit)) 0 else as.numeric(explicit$levels))
	)
	if (sym) store <- c(store, .ame_core_sym_tie(pr_node, intercept))
	.ame_core_chain_run(dat, pr, init, burn, nscan, store_at, store, custom, env, verbose, ctl_extra)
}

# ame_bipartite(): the chain from the state and priors the r side set up
.ame_core_bipartite <- function(
	Y,
	X,
	p,
	g,
	s20_beta,
	Sab0,
	etaab,
	s2_prior_scale,
	prior,
	family,
	rvar,
	cvar,
	R_row,
	R_col,
	intercept,
	Z,
	beta,
	a,
	b,
	s2,
	Sab,
	U,
	V,
	G,
	burn,
	nscan,
	odens,
	gof,
	posterior_opts,
	env,
	verbose,
	custom = NULL,
	ctl_extra = NULL
) {
	nA <- nrow(Y); nB <- ncol(Y)
	uv <- R_row > 0 && R_col > 0
	des <- .ame_core_design(if (p > 0) X else NULL)
	resp <- .ame_core_response(Y, family)
	dat <- .ame_core_data(
		1L,
		family,
		nA,
		nB,
		as.integer(p),
		if (uv) as.integer(R_row) else 0L,
		if (uv) as.integer(R_col) else 0L,
		resp,
		des,
		rvar,
		cvar,
		FALSE
	)
	iV0 <- if (p > 0) diag(1 / (rep_len(g, p) * s20_beta), p) else matrix(0, 0L, 0L)
	# the level of the response enters no prior (R/residual_variance_prior.R)
	if (.lame_level_free(family, intercept)) iV0 <- .lame_prior_flat_first(iV0)
	pr <- list(
		iV0 = iV0,
		beta_s2 = FALSE,
		center = FALSE,
		Sab0 = Sab0,
		eta0 = etaab,
		s20 = s2_prior_scale %||% 1,
		nu0 = 1,
		rho_power = 0,
		rho_steps = 0L,
		Suv0 = matrix(0, 0L, 0L),
		kappa0 = 2,
		wG = .lame_weight_prior_var(Y, family),
		G_cap = Inf,
		rasab = FALSE,
		SS = 1L
	)
	pr <- .ame_core_family_moves(pr, family, prior)
	Zi <- .ame_core_start_z(Z, family, resp$yv)
	init <- .ame_core_init(
		Zi,
		beta,
		a,
		b,
		Sab,
		s2,
		rvar,
		cvar,
		rho = 0,
		U = if (uv) unname(as.matrix(U)) else matrix(0, nA, 0L),
		V = if (uv) unname(as.matrix(V)) else matrix(0, nB, 0L),
		G = if (uv) unname(as.matrix(G)) else matrix(0, 0L, 0L)
	)
	store_at <- .ame_store_sweeps(odens, burn, nscan)
	store <- .ame_core_store(
		Y,
		family,
		isTRUE(intercept) && p > 0,
		uv,
		rvar,
		cvar,
		identical(family, "ordinal"),
		gof,
		posterior_opts
	)
	.ame_core_chain_run(dat, pr, init, burn, nscan, store_at, store, custom, env, verbose, ctl_extra)
}

# the data block of a cross-sectional chain (two = 0 one-mode, 1 two-mode)
.ame_core_data <- function(two, family, nr, nc, p, R1, R2, resp, des, rvar, cvar, dcor) {
	list(
		two = two,
		fam = match(family, c("normal", "binary", "ordinal", "poisson")) - 1L,
		nr = nr,
		nc = nc,
		T = 1L,
		p = p,
		R1 = R1,
		R2 = R2,
		yc = resp$yc,
		yv = resp$yv,
		yn = resp$yn,
		X = des$X,
		one = des$one,
		dyn_ab = FALSE,
		dyn_uv = FALSE,
		rvar = isTRUE(rvar),
		cvar = isTRUE(cvar),
		dcor = dcor
	)
}

# the starting state of a cross-sectional chain; effects of a margin that is off start at zero
.ame_core_init <- function(Zi, beta, a, b, Sab, s2, rvar, cvar, rho, U, V, G) {
	list(
		Z = as.numeric(Zi),
		beta = as.numeric(beta),
		a = as.numeric(a) * isTRUE(rvar),
		b = as.numeric(b) * isTRUE(cvar),
		Sab = Sab,
		s2 = as.numeric(s2),
		rho = rho,
		U = U,
		V = V,
		G = G
	)
}

# what a cross-sectional chain stores: `has_intercept` a reported intercept, `uv` a multiplicative term,
# `ord_data` data-induced ordinal cutpoints; the row and column effect sums and chain summaries run
# for the margins that are on
.ame_core_store <- function(Y, family, has_intercept, uv, rvar, cvar, ord_data, gof, posterior_opts) {
	ord <- if (identical(family, "ordinal")) .ame_core_ordinal(Y) else list(levels = 0, cum = 0)
	list(
		intercept = has_intercept,
		center_rep = isTRUE(rvar) && isTRUE(cvar) && uv,
		uv_mean = .lame_uv_mean_class(has_intercept, uv, FALSE, rvar, cvar, ord_data),
		gof = isTRUE(gof),
		sum_a = isTRUE(rvar),
		sum_b = isTRUE(cvar),
		chain_a = isTRUE(rvar),
		chain_b = isTRUE(cvar),
		chain = TRUE,
		save_a = !is.null(posterior_opts) && isTRUE(posterior_opts$save_ab) && isTRUE(rvar),
		save_b = !is.null(posterior_opts) && isTRUE(posterior_opts$save_ab) && isTRUE(cvar),
		save_uv = !is.null(posterior_opts) && isTRUE(posterior_opts$save_UV) && uv,
		thin_ab = as.integer(posterior_opts$thin_ab %||% 1L),
		thin_uv = as.integer(posterior_opts$thin_UV %||% 1L),
		n_rep = if (identical(family, "ordinal")) .predictive_replicates else 1L,
		ord_levels = ord$levels,
		ord_cum = ord$cum
	)
}

# runs a cross-sectional chain with the custom statistics, if any, appended to its store
.ame_core_chain_run <- function(dat, pr, init, burn, nscan, store_at, store, custom, env, verbose, ctl_extra) {
	if (!is.null(custom)) store <- c(store, list(custom_gof = custom$fn, n_custom_gof = custom$n))
	.ame_core_call(
		dat,
		pr,
		init,
		burn,
		nscan,
		store_at,
		store,
		.ame_core_progress(env, burn, nscan, verbose),
		ctl_extra = ctl_extra
	)
}

# chain-policy record from the core's summaries (.lame_chain_acc_update / .lame_chain_acc_finish)
.ame_core_chain_acc <- function(ch, n_draws, rvar = TRUE, cvar = TRUE, uv = FALSE, g_norm = FALSE) {
	if (n_draws < 1L || is.null(ch)) return(NULL)
	nm <- c(
		if (rvar) c("a_rms", "a_max"),
		if (cvar) c("b_rms", "b_max"),
		if (uv) c("uv_rms", "uv_split"),
		if (uv && g_norm) "g_norm"
	)
	acc <- new.env(parent = emptyenv())
	acc$draws <- matrix(NA_real_, n_draws, length(nm), dimnames = list(NULL, nm))
	k <- min(nrow(ch), n_draws)
	if (k > 0L) acc$draws[seq_len(k), ] <- ch[seq_len(k), , drop = FALSE]
	acc$n <- k
	acc
}
