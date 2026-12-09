#' AME model fitting for unipartite (square) networks
#'
#' Internal function that handles AME model fitting for unipartite networks.
#' This function contains the core logic extracted from the main ame() function
#' specifically for square adjacency matrices.
#'
#' @inheritParams ame
#' @return An ame object with posterior samples and estimates
#' @keywords internal
#' @noRd
ame_unipartite <- function(
	Y,
	Xdyad = NULL,
	Xrow = NULL,
	Xcol = NULL,
	rvar = TRUE,
	cvar = TRUE,
	dcor = !symmetric,
	nvar = TRUE,
	R = 0,
	family = "normal",
	intercept = !(family %in% c("ordinal", "ord")),
	symmetric = FALSE,
	prior = list(),
	g = NA,
	seed = 6886,
	nscan = 10000,
	burn = 500,
	odens = 25,
	verbose = TRUE,
	gof = TRUE,
	custom_gof = NULL,
	start_vals = NULL,
	periodic_save = FALSE,
	out_file = NULL,
	save_interval = 0.25,
	model.name = NULL,
	posterior_opts = NULL,
	use_sparse_matrices = FALSE,
	ordinal_cutpoints = c("data_induced", "explicit")
) {

	# parameter setup
	# seed locally and restore the global RNG stream on exit
	.had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
	.old_seed <- if (.had_seed) get(".Random.seed", envir = globalenv()) else NULL
	on.exit({
		if (.had_seed) {
			assign(".Random.seed", .old_seed, envir = globalenv())
		} else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
			rm(".Random.seed", envir = globalenv())
		}
	}, add = TRUE)
	set.seed(seed)
	diag(Y) <- NA
	if (is.element(family, c("binary"))) { Y <- 1 * (Y > 0) }

	n <- nrow(Y)
	if (is.null(rownames(Y))) {
		rownames(Y) <- paste0("node", 1:n)
	}
	if (is.null(colnames(Y))) {
		colnames(Y) <- paste0("node", 1:n)
	}

	if (symmetric) { Xcol <- Xrow ; rvar <- cvar <- nvar }

	# `g` is the scalar Zellner g-prior scale that rbeta_ab_fc() expects
	if (length(g) > 1L) {
		cli::cli_abort(c(
			"{.arg g} must be a single scalar (length {length(g)} supplied).",
			"i" = "Per-coefficient g-priors are not currently supported in the unipartite path."
		))
	}
	if (length(g) == 1L && is.na(g)) {
		if (family == "normal") {
			g <- sum(!is.na(Y)) * var(c(Y), na.rm = TRUE)
		} else {
			g <- sum(!is.na(Y))
		}
	}

	if (!is.list(prior)) {
		if (!is.null(prior)) {
			cli::cli_warn(c(
				"{.arg prior} must be a named list; got {.cls {class(prior)[1]}}.",
				"i" = "Ignoring it and fitting with the default priors."
			))
		}
		prior <- list()
	}
	if (!(family %in% c("binary", "ordinal"))) {
		# scale the additive and multiplicative effects priors to the data, as the binary path does
		if (is.null(prior$Sab0)) {
			if (family == "poisson") {
				# moments on the log-rate scale (the scale of a, b and uv' under the log link)
				vscale_ab <- .ame_pois_effect_scale(Y)
			} else {
				Ec <- Y - mean(Y, na.rm = TRUE)
				a_tmp <- rowMeans(Ec, na.rm = TRUE); a_tmp[is.na(a_tmp)] <- 0
				b_tmp <- colMeans(Ec, na.rm = TRUE); b_tmp[is.na(b_tmp)] <- 0
				vscale_ab <- mean(c(stats::var(a_tmp), stats::var(b_tmp)), na.rm = TRUE)
				if (!is.finite(vscale_ab) || vscale_ab <= 0) {
					vscale_ab <- max(stats::var(c(Y), na.rm = TRUE), 1e-12)
				}
			}
		}
		if (is.null(prior$Sab0)) {
			prior$Sab0 <- diag(2) * vscale_ab
		}
		if (is.null(prior$eta0)) {
			prior$eta0 <- round(4 + 3 * n / 100)
		}
	}

	# design matrix
	pr <- length(Xrow) / n
	pc <- length(Xcol) / n
	pd <- length(Xdyad) / n^2

	# a dyad with a missing covariate is an unobserved tie (data-augmented), as in lame() and
	# the bipartite sampler; a symmetric dyad missing in one triangle is filled from the other
	if ((pr + pc + pd) > 0) {
		if (isTRUE(symmetric) && pd > 0) Xdyad <- .lame_fill_symmetric_dyadic(Xdyad)
		n_na_before <- sum(is.na(Y))
		Y <- .ame_propagate_cov_na(Y, Xrow, Xcol, Xdyad, symmetric = symmetric)
		.lame_inform_cov_na(sum(is.na(Y)) - n_na_before)
	}
	# multiplicative-effects prior shared with lame() (R/uv_prior.R), from the observed cells;
	# a symmetric fit has its own position prior
	if (R > 0 && !isTRUE(symmetric)) {
		# a user's kappa0 / Suv0 replace the default (checked there)
		uv_default <- .lame_uv_prior_user(.lame_uv_prior(Y, family, R), prior, R)
		prior$Suv0 <- uv_default$Suv0
		prior$kappa0 <- uv_default$kappa0
	}

	s2_prior_scale <- .lame_residual_prior_scale(Y, family, prior$s20)
	# unit of the response (R/normal_scale.R): 1 where the link fixes the scale, the response variance
	# for the normal family; the starting values and the eigen-weight prior variance are in this unit
	unit_var <- .lame_unit_var(Y, family)
	unit_sd <- sqrt(unit_var)
	X <- design_array(Xrow, Xcol, Xdyad, intercept, n, warn = FALSE)
	# a constant supplied covariate takes the place of the intercept (design_array);
	# coefficient labels and the identified intercept follow the design as built
	intercept <- isTRUE(intercept) && identical(dimnames(X)[[3L]][1L], "intercept")
	.lame_check_covariate_scale(X)
	.lame_check_design_rank(X, Y)
	.ame_check_normal_g(g, family, dim(X)[3L])
	normal_rho_certificate <- .ame_check_normal_reciprocity(Y, X, rvar, cvar, dcor, symmetric, R, family)


	if (family == "ordinal" && identical(ordinal_cutpoints, "data_induced") &&
			isTRUE(any(apply(X, 3, function(x) {var(c(x))}) == 0))) {
		cli::cli_warn("An intercept is not estimable using this procedure")
	}

	# Z initialization
	if (family == "normal") { Z <- Y }
	if (family == "ordinal") { Z <- matrix(zscores(Y), nrow(Y), ncol(Y)) }
	if (family == "binary") {
		Z <- matrix(zscores(Y), nrow(Y), ncol(Y))
		if (sum(Y == 0, na.rm = TRUE) > 0 && sum(Y == 1, na.rm = TRUE) > 0) {
			z01 <- .5 * (max(Z[Y == 0], na.rm = TRUE) + min(Z[Y == 1], na.rm = TRUE))
			Z <- Z - z01
		}
	}
	if (family == "poisson") {
		# start the latent log-rates near the observed rates, with zero cells at the mean rate (see .ame_pois_init_z)
		Z <- .ame_pois_init_z(Y)
	}

	# MCMC initialization
	mu <- mean(Z, na.rm = TRUE)
	a <- if (rvar) rowMeans(Z, na.rm = TRUE) else rep(0, nrow(Z))
	b <- if (cvar) colMeans(Z, na.rm = TRUE) else rep(0, ncol(Z))
	a[is.na(a)] <- 0 ; b[is.na(b)] <- 0
	ZA <- mu + outer(a, b, "+")
	Z[is.na(Z)] <- ZA[is.na(Z)]

	# count in-loop sampler failures, reported as fit$tryErrorChecks
	tryErrorChecks <- list(beta = 0L, Sab = 0L, s2 = 0L, rho = 0L, UV = 0L)
	if (!is.null(start_vals)) {
		# the state is plain numeric: an ALS start carries actor labels (see .start_vals_plain)
		start_vals <- .start_vals_plain(start_vals)
		# exact `[[` lookups: `$b` would partial-match `beta` and `$rho` would match `rho_uv` / `rho_ab`
		if (!is.null(start_vals[["beta"]])) beta <- start_vals[["beta"]] else beta <- rep(0, dim(X)[3])
		if (!is.null(start_vals[["s2"]])) s2 <- start_vals[["s2"]] else s2 <- unit_var
		if (!is.null(start_vals[["a"]])) a <- start_vals[["a"]]
		if (!is.null(start_vals[["b"]])) b <- start_vals[["b"]]
		if (!is.null(start_vals[["rho"]])) rho <- start_vals[["rho"]] else rho <- 0
		# a missing Sab is seeded from the current a / b spread, as in a cold start
		if (!is.null(start_vals[["Sab"]])) {
			Sab <- start_vals[["Sab"]]
		} else {
			Sab <- matrix(c(max(0.1 * unit_var, var(a)), 0, 0, max(0.1 * unit_var, var(b))), 2, 2)
		}
		if (!is.null(start_vals[["U"]])) U <- start_vals[["U"]] else U <- matrix(0, nrow(Y), R)
		if (!is.null(start_vals[["V"]])) V <- start_vals[["V"]] else V <- matrix(0, nrow(Y), R)
		if (!is.null(start_vals[["Z"]])) Z <- start_vals[["Z"]]
	} else {
		beta <- rep(0, dim(X)[3])
		if (dim(X)[3] > 0 && !all(is.na(Z))) {
			if (is.null(attributes(X)$XX)) {
				X <- precomputeX(X)
			}
			tryCatch({
				beta <- solve(attributes(X)$XX + diag(dim(X)[3])) %*%
					crossprod(attributes(X)$mX, c(Z))
				beta <- as.vector(beta)
			}, error = function(e) {
				beta <- rep(0, dim(X)[3])
			})
		}

		s2 <- unit_var

		if (dim(X)[3] > 0) {
			E_tmp <- Z - Xbeta(X, beta)
			a <- rowMeans(E_tmp, na.rm = TRUE) * rvar
			b <- colMeans(E_tmp, na.rm = TRUE) * cvar
			a[is.na(a)] <- 0
			b[is.na(b)] <- 0

		}

		E_init <- Z - Xbeta(X, beta) - mu - outer(a, b, "+")
		if (dcor && !all(is.na(E_init))) {
			rho <- cor(
				c(E_init[upper.tri(E_init)]),
				c(t(E_init)[upper.tri(E_init)]),
				use = "complete.obs"
			)
			if (is.na(rho)) rho <- 0
			# keep the start strictly inside (-1, 1): an exactly symmetric Y gives rho = 1 and a singular dyadic covariance
			rho <- min(max(rho, -0.9), 0.9)
		} else {
			rho <- 0
		}
		U <- V <- matrix(0, nrow(Y), R)
		if (R > 0) {
			E_init <- Z - mu - outer(a, b, "+")
			if (!all(is.na(E_init)) && any(E_init != 0, na.rm = TRUE)) {
				E_init[is.na(E_init)] <- 0
				tryCatch({
					svd_E <- svd(E_init)
					# a normal response takes the singular-vector sign that makes the largest coordinate of u positive,
					# so the start is the same for y and c y
					if (identical(family, "normal") && length(svd_E$d) >= R) {
						for (j in seq_len(R)) {
							if (svd_E$u[which.max(abs(svd_E$u[, j])), j] < 0) {
								svd_E$u[, j] <- -svd_E$u[, j]
								svd_E$v[, j] <- -svd_E$v[, j]
							}
						}
					}
					if (length(svd_E$d) >= R) {
						scaling_factor <- 0.5
						# a symmetric fit has unit-free coordinates and weights in the unit of the response (V = U L),
						# so the start splits the singular values that way
						split_u <- if (symmetric) 1 / sqrt(unit_sd) else 1
						split_v <- if (symmetric) sqrt(unit_sd) else 1
						U <- svd_E$u[, 1:R, drop = FALSE] %*% diag(
							sqrt(svd_E$d[1:R] * scaling_factor) * split_u,
							nrow = R
						)
						V <- svd_E$v[, 1:R, drop = FALSE] %*% diag(
							sqrt(svd_E$d[1:R] * scaling_factor) * split_v,
							nrow = R
						)
					}
				}, error = function(e) {
					U <- matrix(0, nrow(Y), R)
					V <- matrix(0, nrow(Y), R)
				})
			}
		}
	}
	# data-scaled effects prior of binary and ordinal fits (probit moments of Y), equal in every block;
	# ordinal has no intercept, so a fit without covariates takes it too
	if ((identical(family, "binary") && dim(X)[3] > 0) || identical(family, "ordinal")) {
		sc <- if (identical(family, "binary")) .lame_binary_probit_scale(Y) else .lame_probit_ab_scale(Y)
		if (is.null(prior$Sab0)) prior$Sab0 <- diag(2) * sc$vscale
		if (is.null(prior$eta0)) prior$eta0 <- round(4 * sc$vdfmlt)
	}

	if (!exists("Sab") || is.null(Sab)) {
		if (rvar && cvar) {
			Sab <- tryCatch({
				S <- cov(cbind(a, b)) * tcrossprod(c(rvar, cvar))
				if (any(is.na(S)) || det(S) <= 0) {
					diag(c(max(0.1 * unit_var, var(a, na.rm = TRUE)), max(0.1 * unit_var, var(b, na.rm = TRUE))))
				} else {
					S
				}
			}, error = function(e) {
				diag(c(0.1, 0.1) * unit_var)
			})
		} else if (rvar && !cvar) {
			Sab <- matrix(c(max(0.1 * unit_var, var(a)), 0, 0, 0.1 * unit_var), 2, 2)
		} else if (!rvar && cvar) {
			Sab <- matrix(c(0.1 * unit_var, 0, 0, max(0.1 * unit_var, var(b))), 2, 2)
		} else {
			Sab <- diag(c(0.1, 0.1) * unit_var)
		}
	}

	# storage allocation
	# normalise a partially specified posterior_opts so its flags are never NULL
	if (!is.null(posterior_opts)) {
		posterior_opts$save_UV <- isTRUE(posterior_opts$save_UV)
		posterior_opts$save_ab <- isTRUE(posterior_opts$save_ab)
		if (is.null(posterior_opts$thin_UV)) posterior_opts$thin_UV <- 1
		if (is.null(posterior_opts$thin_ab)) posterior_opts$thin_ab <- 1
	}
	n_samples <- floor((nscan + burn * (burn > 0)) / odens) - floor(burn / odens)
	BETA <- matrix(NA_real_, nrow = n_samples, ncol = dim(X)[3] - pr * symmetric)
	VC <- matrix(NA_real_, nrow = n_samples, ncol = 5 - 3 * symmetric)
	sample_idx <- 0
	U_samples <- NULL ; V_samples <- NULL
	a_samples <- NULL ; b_samples <- NULL

	if (!is.null(posterior_opts)) {
		if (posterior_opts$save_UV && R > 0) {
			n_UV_samples <- ceiling(n_samples / posterior_opts$thin_UV)
			U_samples <- array(NA_real_, dim = c(n, R, n_UV_samples))
			# symmetric fits store V = U L per draw too, so U L U' can be rebuilt draw by draw
			V_samples <- array(NA_real_, dim = c(n, R, n_UV_samples))
		}
		if (posterior_opts$save_ab && (rvar || cvar)) {
			n_ab_samples <- ceiling(n_samples / posterior_opts$thin_ab)
			if (rvar) a_samples <- matrix(NA_real_, n, n_ab_samples)
			# a symmetric fit has one effect per actor, so b_samples repeats a_samples, as in lame()
			if (cvar) b_samples <- matrix(NA_real_, n, n_ab_samples)
		}
	}

	UV_sample_idx <- 0
	ab_sample_idx <- 0

	UVPS <- U %*% t(V) * 0
	APS <- BPS <- rep(0, nrow(Y))
	# running sums of squares give the per-actor posterior sd of the effects
	APS2 <- BPS2 <- rep(0, nrow(Y))
	YPS <- matrix(0, nrow(Y), ncol(Y)) ; dimnames(YPS) <- dimnames(Y)

	if (gof) {
		n_base_stats <- 5
		custom_gof_names <- NULL
		n_custom_stats <- 0
		# custom_gof failures are counted and reported as one warning at the end of the run
		.cg_tracker <- .new_custom_gof_err_tracker()
		if (!is.null(custom_gof)) {
			if (is.function(custom_gof)) {
				tryCatch({
					test_output <- custom_gof(Y)
					n_custom_stats <- length(test_output)
					custom_gof_names <- names(test_output)
					if (is.null(custom_gof_names)) {
						custom_gof_names <- paste0("custom", seq_len(n_custom_stats))
					}
				}, error = function(e) {
					cli::cli_warn(c(
						"!" = "{.arg custom_gof} failed on the initial test call; the function will be skipped for this fit.",
						"i" = "Error: {conditionMessage(e)}",
						"i" = "Check that {.arg custom_gof} accepts a single matrix {.arg Y} and returns a numeric scalar / vector."
					))
					custom_gof <<- NULL
				})
			} else if (is.list(custom_gof)) {
				n_custom_stats <- length(custom_gof)
				custom_gof_names <- names(custom_gof)
				if (is.null(custom_gof_names)) {
					custom_gof_names <- paste0("custom", seq_len(n_custom_stats))
				}
			}
		}

		n_total_stats <- n_base_stats + n_custom_stats
		GOF <- matrix(NA_real_, nrow = n_samples + 1, ncol = n_total_stats)

		base_gof <- gof_stats(Y, mode = "unipartite")
		GOF[1, 1:n_base_stats] <- base_gof

		if (!is.null(custom_gof)) {
			if (is.function(custom_gof)) {
				tryCatch({
					custom_vals <- custom_gof(Y)
					GOF[1, (n_base_stats + 1):(n_base_stats + length(custom_vals))] <- custom_vals
				}, error = function(e) .record_custom_gof_err(.cg_tracker, e))
			} else if (is.list(custom_gof)) {
				for (i in seq_along(custom_gof)) {
					if (is.function(custom_gof[[i]])) {
						tryCatch({
							GOF[1, n_base_stats + i] <- custom_gof[[i]](Y)
						}, error = function(e) .record_custom_gof_err(.cg_tracker, e))
					}
				}
			}
		}

		gof_idx <- 1
		rownames(GOF) <- c("obs", rep("", n_samples))
		base_names <- c("sd.rowmean", "sd.colmean", "dyad.dep", "cycle.dep", "trans.dep")
		all_names <- c(base_names, custom_gof_names)
		colnames(GOF) <- all_names
	} else {
		GOF <- matrix(gof_stats(Y, mode = "unipartite"), 1, 5)
		rownames(GOF) <- "obs"
		colnames(GOF) <- c("sd.rowmean", "sd.colmean", "dyad.dep", "cycle.dep", "trans.dep")
		custom_gof <- NULL
	}

	# pre-MCMC setup
	names(APS) <- names(BPS) <- rownames(U) <- rownames(V) <- rownames(Y)

	if (!symmetric) {
		colnames(VC) <- c("va", "cab", "vb", "rho", "ve")
		colnames(BETA) <- dimnames(X)[[3]]
	}

	if (symmetric) {
		colnames(VC) <- c("va", "ve")
		rb <- intercept + seq(1, pr, length = pr) ; cb <- intercept + pr + seq(1, pr, length = pr)
		bnames <- dimnames(X)[[3]]
		# build the exclude index explicitly: `-c(0, integer(0))` would silently empty the vector
		excl_idx <- c(if (intercept) 1L else integer(0), rb, cb)
		bni <- if (intercept) bnames[1L] else character(0)
		bnn <- if (length(rb) > 0L) .lame_node_name(bnames[rb]) else character(0)
		bnd <- if (length(excl_idx) > 0L) bnames[-excl_idx] else bnames
		colnames(BETA) <- c(bni, bnn, bnd)
	}

	Xr <- apply(X, c(1, 3), sum)
	Xc <- apply(X, c(2, 3), sum)
	mX <- apply(X, 3, c)
	mXt <- apply(aperm(X, c(2, 1, 3)), 3, c)
	# apply() drops the cell extent of a coefficient-free design; keep it as an n^2 x 0 matrix
	if (dim(X)[3L] == 0L) {
		mX <- mXt <- matrix(numeric(0), nrow = n * n, ncol = 0L)
	}
	XX <- t(mX) %*% mX
	XXt <- t(mX) %*% mXt

	X_precomp <- X
	attributes(X_precomp) <- c(
		attributes(X),
		list(Xr = Xr, Xc = Xc, mX = mX, mXt = mXt, XX = XX, XXt = XXt)
	)


	# explicit-cutpoint state (ordinal_cutpoints = "explicit"): the explicit-alpha Z sampler
	# plus a Cowles (1996) MH update of alpha after each Z sweep
	ordinal_cutpoints <- match.arg(ordinal_cutpoints)
	use_explicit_cutpoints <- (family == "ordinal" &&
			identical(ordinal_cutpoints, "explicit"))
	.lame_explicit_ordinal_support(family, ordinal_cutpoints, FALSE, symmetric, dcor)
	if (use_explicit_cutpoints) {
		ord_lvls <- sort(unique(c(Y[is.finite(Y)])))
		K_ord <- length(ord_lvls)
		if (K_ord < 2L) {
			cli::cli_abort(c(
				"{.arg ordinal_cutpoints} = {.val explicit} requires at least 2 distinct observed categories.",
				"i" = "Found {K_ord}; check {.arg Y} or use a different family."
			))
		}
		Y_int <- matrix(
			match(Y, ord_lvls),
			nrow(Y),
			ncol(Y),
			dimnames = dimnames(Y)
		)
		alpha <- .init_alpha_from_data(Y)
		tau_prop <- 0.5
		# a continued chain keeps the cutpoints and proposal scale it stopped with
		if (is.list(start_vals) && is.numeric(start_vals[["alpha"]]) && length(start_vals[["alpha"]]) == length(alpha)) alpha <- start_vals[["alpha"]]
		if (is.list(start_vals) && is.numeric(start_vals[["tau_prop"]]) && length(start_vals[["tau_prop"]]) == 1L) tau_prop <- start_vals[["tau_prop"]]
		ALPHA <- if (K_ord >= 3L) {
			matrix(
				NA_real_,
				nrow = nscan / odens,
				ncol = K_ord - 2L,
				dimnames = list(NULL, paste0("alpha_", seq.int(2L, K_ord - 1L)))
			)
		} else NULL
	} else {
		alpha <- numeric(0)
		Y_int <- NULL
		tau_prop <- NA_real_
		K_ord <- 0L
		ALPHA <- NULL
	}

	Xbeta_cache <- if (dim(X)[3] > 0) Xbeta(X, beta) else matrix(0, n, n)
	ab_outer_cache <- outer(a, b, "+")
	UV_cache <- U %*% t(V)
	EZ_cache <- Xbeta_cache + ab_outer_cache + UV_cache

	if (verbose) {
		cli::cli_h2("Running MCMC for unipartite network")
		cli::cli_text("Dimensions: {.val {n}} x {.val {n}} nodes")
		cli::cli_text("R = {.val {R}}, symmetric = {.val {symmetric}}")
		cli::cli_text("Settings: Burn-in = {.val {burn}}, MCMC = {.val {nscan}}, Thin = {.val {odens}}")

		start_time <- Sys.time()

		if (burn > 0) {
			cli::cli_progress_bar("Burn-in", total = burn, clear = TRUE)
		}
	}

	# records of the moves the core carries: position gauge, binary and ordinal scale moves
	uv_split_stats <- c(visits = 0, moved = 0)
	bso_stats <- osm_stats <- NULL

	.lame_explicit_ordinal_support(family, ordinal_cutpoints, FALSE, symmetric, dcor, rho)
	.chain_acc <- NULL
	# exactly equal reciprocal pairs (normal): one exact draw of coefficients and effects
	# from the starting state moves the chain off the degenerate start
	if (!is.null(normal_rho_certificate)) {
		initial_draw <- .ame_normal_reciprocity_initial_draw(
			Z,
			EZ_cache,
			Sab,
			rho,
			X_precomp,
			s2,
			UV_cache,
			g,
			normal_rho_certificate,
			rvar,
			cvar
		)
		if (!is.null(initial_draw)) {
			beta <- initial_draw$beta
			a <- initial_draw$a * rvar
			b <- initial_draw$b * cvar
		}
	}
	core_out <- .ame_core_unipartite(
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
		environment(),
		verbose,
		custom = if (gof) .ame_core_custom_gof(custom_gof, n_custom_stats, .cg_tracker, Y),
		ctl_extra = if (isTRUE(periodic_save)) .ame_core_save(
			out_file,
			burn,
			nscan,
			odens,
			save_interval,
			BETA,
			VC,
			if (gof) GOF,
			X,
			Y,
			symmetric,
			model.name,
			sym_keep = if (symmetric) .ame_core_sym_keep(dim(X)[3L], pr, intercept)
		),
		symmetric = symmetric,
		pr_node = pr,
		explicit = if (use_explicit_cutpoints) list(alpha = alpha, tau_prop = tau_prop, levels = ord_lvls)
	)
	s <- core_out$sweeps
	sample_idx <- core_out$n_stored
	# average of the product each draw's reported intercept carries (a margin off)
	uv_mean_draws <- core_out$UV_MEAN
	if (use_explicit_cutpoints) {
		# the free cutpoints of each draw (alpha_1 = 0 not stored), the last cutpoints and proposal scale
		if (!is.null(ALPHA)) ALPHA[seq_len(sample_idx), ] <- core_out$ALPHA[, -1L, drop = FALSE]
		alpha <- as.numeric(core_out$final$alpha)
		tau_prop <- as.numeric(core_out$final$tau_prop)
	}
	if (symmetric) {
		# one coefficient per node covariate (row and column stored tied) and the variances (va, ve)
		beta_nm <- colnames(BETA)
		BETA <- matrix(
			core_out$BETA,
			sample_idx,
			dim(X)[3L]
		)[, .ame_core_sym_keep(dim(X)[3L], pr, intercept), drop = FALSE]
		dimnames(BETA) <- list(NULL, beta_nm)
		VC <- matrix(core_out$VC, sample_idx, 5L)[, c(1L, 5L), drop = FALSE]
		dimnames(VC) <- list(NULL, c("va", "ve"))
	} else {
		BETA <- matrix(core_out$BETA, sample_idx, dim(X)[3L], dimnames = list(NULL, colnames(BETA)))
		VC <- matrix(core_out$VC, sample_idx, 5L, dimnames = list(NULL, colnames(VC)))
	}
	if (gof) {
		GOF[1L + seq_len(sample_idx), 1:5] <- core_out$GOF
		if (!is.null(core_out$GOF_custom)) GOF[1L + seq_len(sample_idx), 5L + seq_len(ncol(core_out$GOF_custom))] <- core_out$GOF_custom
		gof_idx <- 1L + sample_idx
	}
	APS[] <- core_out$APS
	BPS[] <- core_out$BPS
	APS2[] <- core_out$APS2
	BPS2[] <- core_out$BPS2
	UVPS[] <- core_out$UVPS
	YPS[] <- core_out$YPS
	YPS[is.nan(YPS)] <- NA
	if (!is.null(core_out$U_samples)) {
		U_samples <- core_out$U_samples
		V_samples <- core_out$V_samples
		UV_sample_idx <- dim(U_samples)[3L]
	}
	if (!is.null(core_out$a_samples)) a_samples <- core_out$a_samples
	if (!is.null(core_out$b_samples)) b_samples <- core_out$b_samples
	ab_sample_idx <- max(ncol(a_samples) %||% 0L, ncol(b_samples) %||% 0L)
	.chain_acc <- .ame_core_chain_acc(core_out$chain, floor(nscan / odens), TRUE, TRUE, R > 0)
	# the last state, to continue the chain
	Z[] <- core_out$final$Z
	beta <- as.numeric(core_out$final$beta)
	a <- as.numeric(core_out$final$a)
	b <- as.numeric(core_out$final$b)
	U[] <- core_out$final$U
	V[] <- core_out$final$V
	rho <- core_out$final$rho
	s2 <- core_out$final$s2
	Sab <- core_out$final$Sab
	# names on the last state (symmetric: none on binary latent values and positions)
	if (symmetric) {
		if (identical(family, "binary")) dimnames(Z) <- NULL
		U <- unname(U)
		V <- unname(V)
	} else {
		if (identical(family, "binary")) dimnames(Z) <- dimnames(Y)
		if (identical(family, "poisson")) dimnames(Z) <- NULL
	}
	if (isTRUE(rvar) && isTRUE(cvar) && !symmetric) {
		sab_nm <- if (identical(family, "binary")) c("a", "b") else c("a_inf", "b_inf")
		dimnames(Sab) <- list(sab_nm, sab_nm)
	}
	mv <- core_out$moves
	if (!is.null(mv[["split_visits"]])) uv_split_stats[] <- c(mv[["split_visits"]], mv[["split_moved"]])
	if (mv[["scale_visits"]] > 0)
		bso_stats <- c(visits = mv[["scale_visits"]], evals = mv[["scale_evals"]], moved = mv[["scale_moved"]])
	if (mv[["ord_visits"]] > 0) osm_stats <- c(visits = mv[["ord_visits"]], orbit_moved = mv[["ord_moved"]])
	rm(core_out)

	# output assembly
	if (verbose) {
		cli::cli_progress_done()

		end_time <- Sys.time()
		elapsed <- difftime(end_time, start_time, units = "secs")
		cli::cli_alert_success("MCMC complete in {.val {round(elapsed, 1)}} seconds")
	}

	# trim matrices to the actual sample size
	if (sample_idx > 0) {
		BETA <- BETA[1:sample_idx, , drop = FALSE]
		VC <- VC[1:sample_idx, , drop = FALSE]
		if (use_explicit_cutpoints && !is.null(ALPHA)) {
			ALPHA <- ALPHA[1:sample_idx, , drop = FALSE]
		}
	}

	APM <- APS / nrow(VC)
	BPM <- BPS / nrow(VC)
	APM_sd <- sqrt(pmax(APS2 / nrow(VC) - APM^2, 0))
	BPM_sd <- sqrt(pmax(BPS2 / nrow(VC) - BPM^2, 0))
	if (!is.null(rownames(Y))) {
		names(APM) <- rownames(Y)
		names(BPM) <- rownames(Y)
	} else {
		names(APM) <- paste0("Actor", 1:length(APM))
		names(BPM) <- paste0("Actor", 1:length(BPM))
	}
	UVPM <- UVPS / nrow(VC)
	YPM <- YPS / nrow(VC)
	names(APM) <- names(BPM) <- rownames(UVPM) <- colnames(UVPM) <- dimnames(Y)[[1]]

	dimnames(YPM) <- dimnames(Y)
	rownames(BETA) <- NULL

	if (!symmetric) {
		# the chain's final state, to continue it (start_vals of ame())
		start_vals_final <- list(
			Z = Z,
			beta = beta,
			a = a,
			b = b,
			U = if (R > 0) U else NULL,
			V = if (R > 0) V else NULL,
			rho = rho,
			s2 = s2,
			Sab = Sab
		)
		if (use_explicit_cutpoints) start_vals_final <- c(start_vals_final, list(alpha = alpha, tau_prop = tau_prop))
		# resolved g and prior (with sampler defaults filled in), for prior_summary()
		.resolved_prior <- prior
		fit <- list(
			BETA = BETA,
			VC = VC,
			APM = APM,
			BPM = BPM,
			# the sampler's positions; replaced below by the factors of UVPM (see .lame_static_positions)
			U = if (R > 0) U else NULL,
			V = if (R > 0) V else NULL,
			L = NULL,
			UVPM = UVPM,
			YPM = YPM,
			GOF = GOF,
			X = X,
			Y = Y,
			start_vals = start_vals_final,
			model.name = model.name,
			mode = "unipartite",
			family = family,
			symmetric = symmetric,
			R = R,
			n = n,
			p = dim(X)[3],
			rvar = rvar,
			cvar = cvar,
			dcor = dcor,
			g = g,
			prior = .resolved_prior,
			tryErrorChecks = tryErrorChecks,
			mh_counters = tryErrorChecks,
			X_names = colnames(BETA),
			actor_names = rownames(Y)
		)

		if (!is.null(posterior_opts)) {
			if (posterior_opts$save_UV && !is.null(U_samples) && UV_sample_idx > 0) {
				actual_UV_samples <- min(UV_sample_idx, dim(U_samples)[3])
				if (actual_UV_samples > 0) {
					fit$U_samples <- U_samples[, , 1:actual_UV_samples, drop = FALSE]
					if (!is.null(V_samples)) {
						fit$V_samples <- V_samples[, , 1:actual_UV_samples, drop = FALSE]
					}
				}
			}
			if (posterior_opts$save_ab && ab_sample_idx > 0) {
				if (rvar && !is.null(a_samples)) {
					actual_ab_samples <- min(ab_sample_idx, ncol(a_samples))
					if (actual_ab_samples > 0) {
						fit$a_samples <- a_samples[, 1:actual_ab_samples, drop = FALSE]
					}
				}
				if (cvar && !is.null(b_samples)) {
					actual_ab_samples <- min(ab_sample_idx, ncol(b_samples))
					if (actual_ab_samples > 0) {
						fit$b_samples <- b_samples[, 1:actual_ab_samples, drop = FALSE]
					}
				}
			}
		}
	}

	if (symmetric) {
		ULUPM <- UVPM
		YPM <- .5 * (YPM + t(YPM))
		# the chain's final state, to continue it (start_vals of ame())
		start_vals_final <- list(
			Z = Z,
			beta = beta,
			a = a,
			b = b,
			U = if (R > 0) U else NULL,
			V = if (R > 0) V else NULL,
			rho = rho,
			s2 = s2,
			Sab = Sab
		)
		if (use_explicit_cutpoints) start_vals_final <- c(start_vals_final, list(alpha = alpha, tau_prop = tau_prop))
		fit <- list(
			BETA = BETA,
			VC = VC,
			APM = APM,
			BPM = NULL,
			# the sampler's positions; replaced below by the factors of ULUPM (see .lame_static_positions)
			U = if (R > 0) U else NULL,
			V = NULL,
			L = NULL,
			ULUPM = ULUPM,
			YPM = YPM,
			GOF = GOF,
			X = X,
			Y = Y,
			start_vals = start_vals_final,
			model.name = model.name,
			mode = "unipartite",
			family = family,
			symmetric = symmetric,
			R = R,
			call = match.call(),
			n = n,
			p = dim(X)[3],
			rvar = rvar,
			cvar = cvar,
			dcor = dcor,
			g = g,
			prior = prior, # parity with the asymmetric path
			tryErrorChecks = tryErrorChecks,
			mh_counters = tryErrorChecks,
			X_names = colnames(BETA),
			actor_names = rownames(Y)
		)

		if (!is.null(posterior_opts)) {
			if (posterior_opts$save_UV && !is.null(U_samples) && UV_sample_idx > 0) {
				actual_UV_samples <- min(UV_sample_idx, dim(U_samples)[3])
				if (actual_UV_samples > 0) {
					fit$U_samples <- U_samples[, , 1:actual_UV_samples, drop = FALSE]
					if (!is.null(V_samples)) {
						fit$V_samples <- V_samples[, , 1:actual_UV_samples, drop = FALSE]
					}
				}
			}
			if (posterior_opts$save_ab && ab_sample_idx > 0) {
				if (rvar && !is.null(a_samples)) {
					actual_ab_samples <- min(ab_sample_idx, ncol(a_samples))
					if (actual_ab_samples > 0) {
						fit$a_samples <- a_samples[, 1:actual_ab_samples, drop = FALSE]
					}
				}
				if (cvar && !is.null(b_samples)) {
					actual_ab_samples <- min(ab_sample_idx, ncol(b_samples))
					if (actual_ab_samples > 0) {
						fit$b_samples <- b_samples[, 1:actual_ab_samples, drop = FALSE]
					}
				}
			}
		}
	}

	if (!is.null(fit$RHO)) fit$RHO <- as.numeric(fit$RHO)
	if (!is.null(fit$s2)) fit$s2 <- as.numeric(fit$s2)

	# explicit-cutpoint posterior and bookkeeping; alpha_post_mean prepends the anchor 0
	fit$ordinal_cutpoints <- ordinal_cutpoints
	if (use_explicit_cutpoints) fit$ordinal_cutpoint_update <-
		if (!symmetric && dcor) "conditional_gibbs" else "marginal_cowles"
	if (use_explicit_cutpoints) {
		fit$ordinal_levels <- ord_lvls
		if (!is.null(ALPHA)) {
			fit$ALPHA <- ALPHA
			fit$alpha_post_mean <- c(0, colMeans(ALPHA, na.rm = TRUE))
		} else {
			fit$alpha_post_mean <- 0
		}
	}

	# one post-MCMC warning for errors raised by a user custom_gof
	if (exists(".cg_tracker", inherits = FALSE))
		.maybe_warn_custom_gof(.cg_tracker, where = "GOF")

	if (!is.null(s2_prior_scale)) fit$s2_prior_scale <- s2_prior_scale
	if (!is.null(uv_mean_draws)) fit$UV_MEAN <- matrix(as.numeric(uv_mean_draws)[seq_len(nrow(fit$BETA))], ncol = 1L)
	class(fit) <- "ame"
	# reported positions: the factors of the posterior mean product, with posterior sds from the saved draws
	fit <- .lame_static_positions(fit)
	# Poisson fitted count at the posterior means of the predictor and s2 (see .poisson_fitted_mean)
	if (identical(family, "poisson")) fit$YPM <- .poisson_fitted_from_fit(fit)
	# chain summary, and posterior sd of the additive effects for simulate()
	chain_summary <- .lame_chain_acc_finish(.chain_acc)
	if (!is.null(chain_summary)) fit$chain_summary <- chain_summary
	fit$APM_sd <- stats::setNames(APM_sd, names(APM))
	fit$BPM_sd <- stats::setNames(BPM_sd, names(BPM))

	if (use_sparse_matrices) {
		fit <- compact_ame(fit, use_sparse_matrices = use_sparse_matrices)
	}

	if (uv_split_stats[["visits"]] > 0) fit$uv_split_move <- uv_split_stats
	# rank-likelihood scale record: visits and visits at which the whole-state scale moved
	if (!is.null(osm_stats)) fit$ordinal_scale_move <- osm_stats
	if (!is.null(bso_stats)) fit$binary_scale_move <- bso_stats
	fit$sampler_health <- .lame_sampler_health(tryErrorChecks)
	fit$sampler_health_iterations <- s
	.lame_report_sampler_health(fit$sampler_health, fit$sampler_health_iterations)
	.lame_separation_check(fit)
	fit
}


# prior scale of the additive and multiplicative effects of a Poisson fit: the variance across actors
# of the centred log row / column rates, with a half-count pseudo-observation (1 when undefined)
.ame_pois_effect_scale <- function(Y) {
	# Y may be a matrix or an [n, m, t] array; totals run over every dimension but the actor's own
	Y <- pmax(Y, 0)
	obs <- !is.na(Y)
	a_tmp <- log((apply(Y, 1, sum, na.rm = TRUE) + 0.5) / (apply(obs, 1, sum) + 1))
	b_tmp <- log((apply(Y, 2, sum, na.rm = TRUE) + 0.5) / (apply(obs, 2, sum) + 1))
	a_tmp <- a_tmp - mean(a_tmp)
	b_tmp <- b_tmp - mean(b_tmp)
	vscale <- mean(c(stats::var(a_tmp), stats::var(b_tmp)), na.rm = TRUE)
	if (!is.finite(vscale) || vscale <= 0) vscale <- 1
	vscale
}

# default effects prior of a count sampler: the weight of one actor (eta0 = 1) at the effects
# covariance the fast route estimates for the same call (va, cab, vb of .ae_run(), the engine
# of ame_als() and lame_als(), which never calls the sampler). the log-rate scale
# (.ame_pois_effect_scale) also carries the product and the noise, several times the effect variance,
# and its old weight round(4 + 3 n / 100) held va and vb near it; it remains the centre, at weight
# one, where the fast fit fails or its covariance is not positive definite. `prior` is returned with
# Sab0 and eta0 set; the RNG state is left as it was
.ame_pois_effects_prior <- function(prior, Y, Xdyad, Xrow, Xcol, R, mode, symmetric, longitudinal) {
	if (!is.null(prior) && !is.list(prior)) return(prior)
	if (is.null(prior)) prior <- list()
	bip <- identical(mode, "bipartite")
	sym <- isTRUE(symmetric) && !bip
	if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
		rng <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
		on.exit(assign(".Random.seed", rng, envir = globalenv()), add = TRUE)
	} else {
		on.exit(
			if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv()),
			add = TRUE
		)
	}
	notes_top <- .ae_notes_open()
	if (notes_top) on.exit(.ae_notes_close(), add = TRUE)
	# the empirical-bayes fit ame_als() returns; the uncertainty of the
	# factor scale enters its standard errors only, which the centre does not use
	op <- options(lame.eb_scale_uncertainty = FALSE)
	on.exit(options(op), add = TRUE)
	fit <- tryCatch(
		suppressWarnings(suppressMessages(.ae_run(
			Y,
			Xdyad,
			Xrow,
			Xcol,
			R,
			"poisson",
			if (bip) "bipartite" else "unipartite",
			sym,
			200,
			1e-6,
			FALSE,
			6886,
			longitudinal = longitudinal,
			call = quote(ame_als()),
			dcor = .ae_check_dcor(!sym),
			dcor_given = FALSE,
			prior = .ae_check_prior(NULL, "poisson")
		))),
		error = function(e) NULL
	)
	vc <- if (is.list(fit) && !is.null(fit$VC)) suppressWarnings(
		as.numeric(fit$VC[c("va", "cab", "vb")])
	) else rep(NA_real_, 3L)
	S0 <- if (sym) diag(2) * vc[1L] else if (bip) diag(vc[c(1L, 3L)]) else matrix(vc[c(1L, 2L, 2L, 3L)], 2L)
	ok <- all(is.finite(S0)) && isTRUE(
		tryCatch(all(eigen(S0, symmetric = TRUE, only.values = TRUE)$values > 0), error = function(e) FALSE)
	)
	if (!ok) {
		yl <- if (is.list(Y) && !is.data.frame(Y)) simplify2array(lapply(Y, function(y) as.matrix(y))) else Y
		vs <- tryCatch(.ame_pois_effect_scale(yl), error = function(e) 1)
		if (!is.finite(vs) || vs <= 0) vs <- 1
		S0 <- diag(2) * vs
	}
	prior$Sab0 <- S0
	prior$eta0 <- 1
	prior
}

# starting latent log-rates log(y + c), c the mean count capped at 1; missing cells and a
# unipartite diagonal start at the mean log-rate
.ame_pois_init_z <- function(Y, unipartite = TRUE) {
	ybar <- mean(Y, na.rm = TRUE)
	if (!is.finite(ybar) || ybar <= 0) ybar <- 1
	cc <- min(ybar, 1)
	Z <- log(pmax(Y, 0) + cc)
	Z[is.na(Z)] <- log(cc)
	if (unipartite && nrow(Z) == ncol(Z)) diag(Z) <- log(cc)
	Z
}
