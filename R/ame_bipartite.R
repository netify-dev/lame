#' AME model fitting for bipartite (rectangular) networks
#'
#' Internal function that handles AME model fitting for bipartite networks.
#' This function contains the core logic for rectangular adjacency matrices
#' with distinct row and column node sets.
#'
#' @inheritParams ame
#' @param R_row integer: dimension of row node multiplicative effects
#' @param R_col integer: dimension of column node multiplicative effects
#' @return An ame object with posterior samples and estimates
#' @keywords internal
#' @noRd
ame_bipartite <- function(
	Y,
	Xdyad = NULL,
	Xrow = NULL,
	Xcol = NULL,
	rvar = TRUE,
	cvar = TRUE,
	R_row = 0,
	R_col = 0,
	family = "normal",
	intercept = !(family %in% c("ordinal", "ord")),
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
	use_sparse_matrices = FALSE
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
	nA <- nrow(Y)
	nB <- ncol(Y)
	if (is.null(rownames(Y))) {
		rownames(Y) <- paste0("rowNode", 1:nA)
	}
	if (is.null(colnames(Y))) {
		colnames(Y) <- paste0("colNode", 1:nB)
	}

	n_eff <- floor(nscan / odens)

	Sab0 <- prior$Sab0
	if (is.null(Sab0)) Sab0 <- diag(2)
	eta0 <- prior$eta0
	# degrees of freedom as in lame(): round(4 + 3 n / 100), n the row actors
	if (is.null(eta0)) eta0 <- round(4 + 3 * nA / 100)
	etaab <- prior$etaab
	if (is.null(etaab)) etaab <- eta0
	s20 <- prior$s20
	if (is.null(s20)) s20 <- 1
	# the bilinear term U G V' needs both ranks positive
	if (xor(R_row > 0L, R_col > 0L)) {
		cli::cli_warn(c(
			"!" = "Only one of {.arg R_row} ({R_row}) / {.arg R_col} ({R_col}) is positive.",
			"i" = "The multiplicative term U G V' needs both ranks > 0; it is dropped from this fit.",
			"i" = "Set both {.arg R_row} and {.arg R_col} (or pass {.arg R}) to include latent factors."
		))
		R_row <- 0L
		R_col <- 0L
	}
	# bipartite U and V rows have a unit N(0, I) prior with the scale carried by G, so Suv0 is refused
	.lame_refuse_bipartite_suv0(prior)

	# covariate setup
	if (!is.null(Xdyad)) {
		Xdyad <- as.array(Xdyad)
		if (length(dim(Xdyad)) == 2) {
			Xdyad <- array(Xdyad, c(nA, nB, 1))
		}
		p_dyad <- dim(Xdyad)[3]
	} else {
		p_dyad <- 0
	}

	if (!is.null(Xrow)) {
		Xrow <- as.matrix(Xrow)
		p_row <- ncol(Xrow)
	} else {
		p_row <- 0
	}

	if (!is.null(Xcol)) {
		Xcol <- as.matrix(Xcol)
		p_col <- ncol(Xcol)
	} else {
		p_col <- 0
	}

	p <- p_dyad + p_row + p_col + as.numeric(intercept)

	# a cell with a missing covariate becomes an unobserved tie (data-augmented), as in
	# ame_unipartite() and lame(); the covariate is then filled with 0
	if ((p_dyad + p_row + p_col) > 0) {
		n_na_before <- sum(is.na(Y))
		Y <- .ame_propagate_cov_na(
			Y,
			if (p_row > 0) Xrow,
			if (p_col > 0) Xcol,
			if (p_dyad > 0) Xdyad
		)
		.lame_inform_cov_na(sum(is.na(Y)) - n_na_before)
		if (p_dyad > 0 && anyNA(Xdyad)) Xdyad[is.na(Xdyad)] <- 0
		if (p_row > 0 && anyNA(Xrow)) Xrow[is.na(Xrow)] <- 0
		if (p_col > 0 && anyNA(Xcol)) Xcol[is.na(Xcol)] <- 0
	}

	# covariate names for the beta columns (.lame_apply_suffix() does not double-suffix)
	beta_names <- character(0)
	if (intercept) beta_names <- c(beta_names, "intercept")
	if (p_dyad > 0) {
		dyad_nms <- dimnames(Xdyad)[[3]]
		if (is.null(dyad_nms)) dyad_nms <- paste0("Xdyad", 1:p_dyad)
		beta_names <- c(beta_names, .lame_apply_suffix(dyad_nms, "dyad"))
	}
	if (p_row > 0) {
		row_nms <- colnames(Xrow)
		if (is.null(row_nms)) row_nms <- paste0("Xrow", 1:p_row)
		beta_names <- c(beta_names, .lame_apply_suffix(row_nms, "row"))
	}
	if (p_col > 0) {
		col_nms <- colnames(Xcol)
		if (is.null(col_nms)) col_nms <- paste0("Xcol", 1:p_col)
		beta_names <- c(beta_names, .lame_apply_suffix(col_nms, "col"))
	}

	# MCMC initialization
	# slots of start_vals replace the cold-start defaults below; a slot that does not fit
	# the panel is ignored and reported
	sv_in <- if (is.list(start_vals)) .start_vals_plain(start_vals) else list()
	sv_skipped <- character(0)
	sv_fits <- function(nm, ok) {
		x <- sv_in[[nm]]
		if (is.null(x)) return(NULL)
		if (isTRUE(ok(x))) return(x)
		sv_skipped <<- c(sv_skipped, nm)
		NULL
	}
	sv_dims <- function(x, d) is.numeric(x) && length(dim(x)) == length(d) && all(dim(x) == d)
	sv_effect <- function(nm, n) {
		x <- sv_in[[nm]]
		# a per-period start (from a dynamic fit) enters as the actor means
		if (is.numeric(x) && length(dim(x)) == 2L && nrow(x) == n && ncol(x) >= 1L) {
			x <- rowMeans(x)
			sv_in[[nm]] <<- x
		}
		sv_fits(nm, function(x) is.numeric(x) && is.null(dim(x)) && length(x) == n)
	}
	Z <- sv_fits("Z", function(x) sv_dims(x, c(nA, nB)))
	if (is.null(Z)) {
		if (family == "normal") {
			Z <- Y
		} else if (family == "binary") {
			Z <- matrix(rnorm(nA * nB), nA, nB)
			# start Z on the side of zero its observed tie implies
			Z[!is.na(Y) & Y == 1] <- abs(Z[!is.na(Y) & Y == 1])
			Z[!is.na(Y) & Y == 0] <- -abs(Z[!is.na(Y) & Y == 0])
		} else if (family == "ordinal") {
			Z <- matrix(qnorm((Y + 0.5) / (max(Y, na.rm = TRUE) + 1)), nA, nB)
		} else if (family == "poisson") {
			# zero cells start at the mean rate (see .ame_pois_init_z); the square-bipartite diagonal is a real cell
			Z <- .ame_pois_init_z(Y, unipartite = FALSE)
		} else {
			Z <- Y
		}
	}

	beta <- sv_fits("beta", function(x) is.numeric(x) && is.null(dim(x)) && length(x) == p)
	if (is.null(beta)) beta <- rep(0, p)
	a <- sv_effect("a", nA)
	if (is.null(a)) a <- rep(0, nA)
	b <- sv_effect("b", nB)
	if (is.null(b)) b <- rep(0, nB)
	Sab <- sv_fits("Sab", function(x) sv_dims(x, c(2L, 2L)) && all(is.finite(diag(x))) && all(diag(x) > 0))
	sab_start_given <- !is.null(Sab)
	if (is.null(Sab)) Sab <- Sab0
	s2 <- sv_fits("s2", function(x) is.numeric(x) && length(x) == 1L && is.finite(x) && x > 0)
	# unit of the response (R/normal_scale.R): 1 where the link fixes the latent scale, the response
	# variance for the normal family; the starting s2, G and the prior variance of G are in this unit
	unit_var <- .lame_unit_var(Y, family)
	unit_sd <- sqrt(unit_var)
	if (is.null(s2)) s2 <- unit_var

	# a supplied slot is kept as is; a drawn one carries the actor names
	U <- if (R_row > 0) sv_fits("U", function(x) sv_dims(x, c(nA, R_row))) else NULL
	if (R_row > 0 && is.null(U)) {
		U <- matrix(rnorm(nA * R_row, 0, 0.1), nA, R_row)
		rownames(U) <- rownames(Y)
	}

	V <- if (R_col > 0) sv_fits("V", function(x) sv_dims(x, c(nB, R_col))) else NULL
	if (R_col > 0 && is.null(V)) {
		V <- matrix(rnorm(nB * R_col, 0, 0.1), nB, R_col)
		rownames(V) <- colnames(Y)
	}

	if (R_row > 0 && R_col > 0) {
		G <- sv_fits("G", function(x) sv_dims(x, c(R_row, R_col)) && all(is.finite(x)))
		if (is.null(G)) G <- diag(min(R_row, R_col), R_row, R_col) * unit_sd
	} else {
		G <- NULL
	}
	if (length(sv_skipped) > 0L) {
		cli::cli_warn(c(
			"{.arg start_vals} slot{?s} {.val {sv_skipped}} do{?es/} not match this bipartite panel and {?is/are} ignored.",
			"i" = "Expected {.code Z} {nA} x {nB}, {.code beta} of length {p}, {.code a} of length {nA}, {.code b} of length {nB}, {.code U} {nA} x {R_row}, {.code V} {nB} x {R_col}, {.code G} {R_row} x {R_col}, {.code Sab} 2 x 2 and {.code s2} a positive scalar."
		))
	}

	# scale the additive-effects prior to the data, as the unipartite sampler does
	if (is.null(prior$Sab0)) {
		vscale_ab <- switch(
			family,
			normal = {
				Ec <- Y - mean(Y, na.rm = TRUE)
				a_tmp <- rowMeans(Ec, na.rm = TRUE); a_tmp[!is.finite(a_tmp)] <- 0
				b_tmp <- colMeans(Ec, na.rm = TRUE); b_tmp[!is.finite(b_tmp)] <- 0
				mean(c(stats::var(a_tmp), stats::var(b_tmp)))
			},
			poisson = .ame_pois_effect_scale(Y),
			binary = {
				YB <- 1 * (Y > 0)
				ybar <- mean(YB, na.rm = TRUE)
				if (is.finite(ybar) && ybar > 0 && ybar < 1) {
					E <- (YB - ybar) / dnorm(qnorm(ybar))
					a_tmp <- rowMeans(E, na.rm = TRUE); a_tmp[!is.finite(a_tmp)] <- 0
					b_tmp <- colMeans(E, na.rm = TRUE); b_tmp[!is.finite(b_tmp)] <- 0
					mean(c(stats::var(a_tmp), stats::var(b_tmp)))
				} else 1
			},
			# ordinal: the probit-moment scale
			{
				sc_ab <- .lame_probit_ab_scale(Y)
				sc_ab$vscale
			}
		)
		if (!is.finite(vscale_ab) || vscale_ab <= 0) vscale_ab <- unit_var
		Sab0 <- diag(2) * vscale_ab
		# a normal response starts its effect covariance at the prior scale of its own unit
		if (identical(family, "normal") && !sab_start_given) Sab <- Sab0
	}

	if (family == "binary" && is.null(prior$eta0)) {
		ydist <- table(Y)
		ymode <- as.numeric(names(ydist)[ydist == max(ydist)])[1]
		YB <- 1 * (Y != ymode)
		ybar <- mean(YB, na.rm = TRUE)
		mu_bin <- qnorm(ybar)
		E <- (YB - ybar) / dnorm(qnorm(ybar))
		a_tmp <- rowMeans(E, na.rm = TRUE)
		b_tmp <- colMeans(E, na.rm = TRUE)
		a_tmp[is.na(a_tmp)] <- 0
		b_tmp[is.na(b_tmp)] <- 0
		PHAT <- pnorm(mu_bin + outer(a_tmp, b_tmp, "+"))
		vdfmlt <- 0.25 / mean(PHAT * (1 - PHAT))
		eta0 <- round(4 * vdfmlt)
		if (is.null(prior$etaab)) etaab <- eta0
	}

	# the fit reports the prior it used
	prior$Sab0 <- Sab0
	prior$eta0 <- eta0
	prior$etaab <- etaab

	BETA <- matrix(NA_real_, n_eff, p)
	if (length(beta_names) == p) colnames(BETA) <- beta_names
	VC <- matrix(NA_real_, n_eff, 5)
	# same column order as the unipartite and lame samplers; accessors read ve from the last column
	colnames(VC) <- c("va", "cab", "vb", "rho", "ve")

	U_samples <- NULL
	V_samples <- NULL
	a_samples <- NULL
	b_samples <- NULL

	if (!is.null(posterior_opts)) {
		# normalise partially specified lists so a missing field is FALSE, not NULL
		posterior_opts$save_UV <- isTRUE(posterior_opts$save_UV)
		posterior_opts$save_ab <- isTRUE(posterior_opts$save_ab)
		if (is.null(posterior_opts$thin_UV)) posterior_opts$thin_UV <- 1
		if (is.null(posterior_opts$thin_ab)) posterior_opts$thin_ab <- 1
		if (posterior_opts$save_UV && R_row > 0 && R_col > 0) {
			n_UV_samples <- ceiling(n_eff / posterior_opts$thin_UV)
			U_samples <- array(NA_real_, dim = c(nA, R_row, n_UV_samples))
			V_samples <- array(NA_real_, dim = c(nB, R_col, n_UV_samples))
			# the multiplicative mean is U G V' with a full G, so G is saved per draw too
			G_samples <- array(NA_real_, dim = c(R_row, R_col, n_UV_samples))
		}
		if (posterior_opts$save_ab && (rvar || cvar)) {
			n_ab_samples <- ceiling(n_eff / posterior_opts$thin_ab)
			if (rvar) a_samples <- matrix(NA_real_, nA, n_ab_samples)
			if (cvar) b_samples <- matrix(NA_real_, nB, n_ab_samples)
		}
	}

	UV_sample_idx <- 0
	ab_sample_idx <- 0
	APS <- rep(0, nA)
	APS2 <- rep(0, nA)
	BPS2 <- rep(0, nB)
	BPS <- rep(0, nB)
	YPS <- array(0, dim = c(nA, nB))
	UVPS <- array(0, dim = c(nA, nB))

	# custom GOF errors are reported once after fitting
	.cg_tracker <- .new_custom_gof_err_tracker()
	if (gof) {
		n_base_stats <- 3
		custom_gof_names <- NULL
		n_custom_stats <- 0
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
		GOF <- matrix(NA, n_eff + 1, n_total_stats)

		base_names <- .lame_bipartite_gof_names(family)
		all_names <- c(base_names, custom_gof_names)
		colnames(GOF) <- all_names

		# first row holds the observed GOF statistics
		GOF[1, 1:n_base_stats] <- gof_stats_bipartite(Y, warn_square = FALSE, family = family)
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
	} else {
		GOF <- NULL
		custom_gof <- NULL
	}

	if (p > 0) {
		X <- array(0, c(nA, nB, p))
		idx <- 1

		if (intercept) {
			X[, , idx] <- 1
			idx <- idx + 1
		}

		if (p_dyad > 0) {
			for (k in 1:p_dyad) {
				X[, , idx] <- Xdyad[, , k]
				idx <- idx + 1
			}
		}

		if (p_row > 0) {
			for (k in 1:p_row) {
				X[, , idx] <- Xrow[, k]
				idx <- idx + 1
			}
		}

		if (p_col > 0) {
			for (k in 1:p_col) {
				for (j in 1:nB) {
					X[, j, idx] <- Xcol[j, k]
				}
				idx <- idx + 1
			}
		}
		# slice names let predict() hold the intercept and nodal slices at their fitted values
		if (length(beta_names) == p) dimnames(X) <- list(rownames(Y), colnames(Y), beta_names)
		.lame_check_covariate_scale(X)
		.lame_check_design_rank(X, Y)
		# default prior N(0, g s20) per unit of each covariate: g = nA nB over the mean square of a slope's column
		if (length(g) == 1L && is.na(g)) {
			g <- rep(nA * nB, p)
			for (k in setdiff(seq_len(p), if (intercept) 1L else integer(0))) {
				ms_k <- mean(X[, , k]^2, na.rm = TRUE)
				if (is.finite(ms_k) && ms_k > 0) g[k] <- g[k] / ms_k
			}
		}
	} else {
		X <- NULL
	}

	if (verbose) {
		cli::cli_h2("Running MCMC for bipartite network")
		cli::cli_text("Dimensions: {.val {nA}} x {.val {nB}}")
		cli::cli_text("R_row = {.val {R_row}}, R_col = {.val {R_col}}")
		cli::cli_text("Settings: Burn-in = {.val {burn}}, MCMC = {.val {nscan}}, Thin = {.val {odens}}")

		start_time <- Sys.time()

		if (burn > 0) {
			cli::cli_progress_bar("Burn-in", total = burn, clear = TRUE)
		}
	}

	s2_prior_scale <- .lame_residual_prior_scale(Y, family, prior$s20)
	# coefficient prior N(0, g s20 I): s20 is the response variance for a normal response, 1 on the
	# latent scale of the other families, or the user's prior$s20
	s20_beta <- if (identical(family, "normal") && is.null(prior$s20)) s2_prior_scale else s20

	# count failed conditional proposals over all sweeps
	tryErrorChecks <- list(U = 0L, V = 0L, G = 0L)

	# records of the binary and ordinal scale moves the core carries
	bso_stats <- osm_stats <- NULL

	# MCMC loop
	.chain_acc <- NULL
	core_out <- .ame_core_bipartite(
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
			FALSE,
			model.name,
			two_mode = TRUE
		)
	)
	iter_save <- core_out$n_stored
	# average of the product each draw's reported intercept carries (a margin off)
	uv_mean_draws <- core_out$UV_MEAN
	BETA <- matrix(core_out$BETA, iter_save, p, dimnames = list(NULL, colnames(BETA)))
	VC <- matrix(core_out$VC, iter_save, 5L, dimnames = list(NULL, colnames(VC)))
	if (gof) GOF[1L + seq_len(iter_save), 1:3] <- core_out$GOF
	if (gof && !is.null(core_out$GOF_custom)) GOF[1L + seq_len(iter_save), 3L + seq_len(ncol(core_out$GOF_custom))] <- core_out$GOF_custom
	APS[] <- core_out$APS
	BPS[] <- core_out$BPS
	APS2[] <- core_out$APS2
	BPS2[] <- core_out$BPS2
	UVPS[] <- core_out$UVPS
	YPS[] <- core_out$YPS
	if (!is.null(core_out$U_samples)) {
		U_samples <- core_out$U_samples
		V_samples <- core_out$V_samples
		G_samples <- core_out$G_samples
		UV_sample_idx <- dim(U_samples)[3L]
	}
	if (!is.null(core_out$a_samples)) a_samples <- core_out$a_samples
	if (!is.null(core_out$b_samples)) b_samples <- core_out$b_samples
	ab_sample_idx <- max(ncol(a_samples) %||% 0L, ncol(b_samples) %||% 0L)
	uv_on <- R_row > 0 && R_col > 0
	.chain_acc <- .ame_core_chain_acc(core_out$chain, n_eff, isTRUE(rvar), isTRUE(cvar), uv_on, uv_on)
	# the last state, to continue the chain
	Z[] <- core_out$final$Z
	beta <- as.numeric(core_out$final$beta)
	a <- as.numeric(core_out$final$a)
	b <- as.numeric(core_out$final$b)
	if (uv_on) {
		U[] <- core_out$final$U
		V[] <- core_out$final$V
		G[] <- core_out$final$G
	}
	s2 <- core_out$final$s2
	Sab <- core_out$final$Sab
	if (identical(family, "binary")) dimnames(Z) <- dimnames(Y)
	mv <- core_out$moves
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

	chain_summary <- .lame_chain_acc_finish(.chain_acc)
	APM <- APS / n_eff
	APM_sd <- sqrt(pmax(APS2 / n_eff - APM^2, 0))
	BPM_sd <- sqrt(pmax(BPS2 / n_eff - (BPS / n_eff)^2, 0))
	names(APM) <- rownames(Y)
	BPM <- BPS / n_eff
	names(BPM) <- colnames(Y)
	YPM <- YPS / n_eff
	rownames(YPM) <- rownames(Y)
	colnames(YPM) <- colnames(Y)
	UVPM <- UVPS / n_eff
	rownames(UVPM) <- rownames(Y)
	colnames(UVPM) <- colnames(Y)

	fit <- list(
		BETA = BETA,
		VC = VC,
		APM = APM,
		BPM = BPM,
		# the sampler's positions; replaced below by the factors of UVPM (see .lame_static_positions)
		U = U,
		V = V,
		G = G,
		UVPM = UVPM,
		YPM = YPM,
		GOF = GOF,
		X = X,
		Y = Y,
		family = family,
		R = max(R_row, R_col),
		R_row = R_row,
		R_col = R_col,
		rvar = rvar,
		cvar = cvar,
		symmetric = FALSE,
		mode = "bipartite",
		nA = nA,
		nB = nB,
		# numerical failures, distinct from ordinary Metropolis rejections
		tryErrorChecks = tryErrorChecks,
		mh_counters = tryErrorChecks,
		sampler_health = .lame_sampler_health(tryErrorChecks),
		sampler_health_iterations = nscan + burn,
		# resolved g and prior, for prior_summary()
		g = g,
		prior = prior,
		# the chain's final state, to continue it (start_vals of ame())
		start_vals = list(
			Z = Z,
			beta = as.vector(beta),
			a = as.vector(a),
			b = as.vector(b),
			U = U,
			V = V,
			G = G,
			s2 = as.numeric(s2),
			Sab = Sab
		),
		# posterior sd of the additive effects, for simulate()
		APM_sd = APM_sd,
		BPM_sd = BPM_sd
	)

	# rank-likelihood scale record: visits and visits at which the whole-state scale moved
	if (!is.null(osm_stats)) fit$ordinal_scale_move <- osm_stats
	if (!is.null(bso_stats)) fit$binary_scale_move <- bso_stats
	if (!is.null(chain_summary)) fit$chain_summary <- chain_summary

	if (!is.null(posterior_opts)) {
		if (!is.null(U_samples)) {
			actual_UV_samples <- min(UV_sample_idx, dim(U_samples)[3])
			if (actual_UV_samples > 0) {
				fit$U_samples <- U_samples[, , 1:actual_UV_samples, drop = FALSE]
				fit$V_samples <- V_samples[, , 1:actual_UV_samples, drop = FALSE]
				if (exists("G_samples") && !is.null(G_samples))
					fit$G_samples <- G_samples[, , 1:actual_UV_samples, drop = FALSE]
			}
		}
		if (!is.null(a_samples)) {
			actual_ab_samples <- min(ab_sample_idx, ncol(a_samples))
			if (actual_ab_samples > 0 && rvar) {
				fit$a_samples <- a_samples[, 1:actual_ab_samples, drop = FALSE]
			}
		}
		if (!is.null(b_samples)) {
			actual_ab_samples <- min(ab_sample_idx, ncol(b_samples))
			if (actual_ab_samples > 0 && cvar) {
				fit$b_samples <- b_samples[, 1:actual_ab_samples, drop = FALSE]
			}
		}
	}

	# one post-MCMC warning for errors raised by a user custom_gof
	if (exists(".cg_tracker", inherits = FALSE))
		.maybe_warn_custom_gof(.cg_tracker, where = "GOF")

	.lame_report_sampler_health(fit$sampler_health, fit$sampler_health_iterations)
	if (!is.null(s2_prior_scale)) fit$s2_prior_scale <- s2_prior_scale
	if (!is.null(uv_mean_draws)) fit$UV_MEAN <- matrix(as.numeric(uv_mean_draws)[seq_len(nrow(fit$BETA))], ncol = 1L)
	class(fit) <- "ame"
	# reported positions: the factors of UVPM, with posterior sds from the saved draws
	fit <- .lame_static_positions(fit)
	# Poisson fitted count at the posterior means of the predictor and s2 (see .poisson_fitted_mean)
	if (identical(family, "poisson")) fit$YPM <- .poisson_fitted_from_fit(fit)
	.lame_separation_check(fit)

	if (use_sparse_matrices) {
		fit <- compact_ame(fit, use_sparse_matrices = use_sparse_matrices)
	}

	return(fit)
}
