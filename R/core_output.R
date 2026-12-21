# set-up and read-out steps around the cross-sectional sampler core (.ame_core_unipartite,
# .ame_core_bipartite) that ame_unipartite() and ame_bipartite() share, one copy each

#' Custom goodness-of-fit statistics: their number and names, from the check on the observed network
#'
#' A function that fails there, or returns anything but numbers, is refused (.chk_custom_gof_obs).
#' @return list of custom_gof, n_custom_stats and custom_gof_names
#' @keywords internal
#' @noRd
.core_custom_gof_setup <- function(custom_gof, Y, call = parent.frame()) {
	custom_gof_names <- NULL
	n_custom_stats <- 0
	custom_gof <- .custom_gof_own_stream(custom_gof)
	test_output <- .chk_custom_gof_obs(custom_gof, Y, call = call)
	if (!is.null(custom_gof)) {
		if (is.function(custom_gof)) {
			n_custom_stats <- length(test_output)
			custom_gof_names <- names(test_output)
			if (is.null(custom_gof_names)) {
				custom_gof_names <- paste0("custom", seq_len(n_custom_stats))
			}
		} else if (is.list(custom_gof)) {
			n_custom_stats <- length(custom_gof)
			custom_gof_names <- names(custom_gof)
			if (is.null(custom_gof_names)) {
				custom_gof_names <- paste0("custom", seq_len(n_custom_stats))
			}
		}
	}
	# a function's statistics are named once each, as a list's entries are (.chk_names_once)
	if (is.function(custom_gof)) .chk_names_once(as.list(test_output), "custom_gof", "statistic", call)
	list(custom_gof = custom_gof, n_custom_stats = n_custom_stats, custom_gof_names = custom_gof_names)
}

#' One row of custom statistics in a goodness-of-fit table, after the base statistics
#'
#' The statistics of `Y`, or with `average` their average over the periods of a replicate `Y` (a list,
#' .lame_gof_custom_average) checked against the observed ones (`n_custom_stats`, `custom_gof_names`). A
#' failure is recorded on `tracker` and leaves the entries NA.
#' @return GOF
#' @keywords internal
#' @noRd
.core_custom_gof_row <- function(GOF, row, custom_gof, Y, n_base_stats, tracker, average = FALSE, n_custom_stats = NULL,
		custom_gof_names = NULL) {
	if (!is.null(custom_gof)) {
		if (is.function(custom_gof)) {
			tryCatch({
				custom_vals <- if (average) .lame_gof_custom_average(custom_gof, Y) else .custom_gof_value(custom_gof, Y, n_custom_stats)
				if (average && (length(custom_vals) != n_custom_stats ||
						(!is.null(names(custom_vals)) && !identical(names(custom_vals), custom_gof_names))))
					.lame_abort(
						"Custom GOF output names and length must match the observed statistic.", call = NULL
					)
				GOF[row, (n_base_stats + 1):(n_base_stats + length(custom_vals))] <- custom_vals
			}, error = .lame_halt_through(function(e) .record_custom_gof_err(tracker, e)))
		} else if (is.list(custom_gof)) {
			for (i in seq_along(custom_gof)) {
				if (is.function(custom_gof[[i]])) {
					tryCatch({
						GOF[row, n_base_stats + i] <- if (average) .lame_gof_custom_average(
							custom_gof[[i]],
							Y,
							scalar = TRUE
						) else .custom_gof_value(custom_gof[[i]], Y, 1L)
					}, error = .lame_halt_through(function(e) .record_custom_gof_err(tracker, e)))
				}
			}
		}
	}
	GOF
}

#' The goodness-of-fit table of a cross-sectional sampler with the observed statistics in its first row
#'
#' Base statistics of gof_stats_bipartite() (three) or gof_stats() (five), then the custom ones.
#' @param n_draws number of stored draws (rows after the first)
#' @param tracker custom_gof error tracker (.new_custom_gof_err_tracker)
#' @return list of GOF, custom_gof and n_custom_stats
#' @keywords internal
#' @noRd
.core_gof_table <- function(custom_gof, Y, family, n_draws, bipartite, tracker, call = parent.frame()) {
	.cg <- .core_custom_gof_setup(custom_gof, Y, call = call)
	custom_gof <- .cg$custom_gof
	n_base_stats <- if (bipartite) 3 else 5
	GOF <- matrix(NA_real_, nrow = n_draws + 1, ncol = n_base_stats + .cg$n_custom_stats)
	GOF[1, 1:n_base_stats] <- if (bipartite) gof_stats_bipartite(Y, warn_square = FALSE, family = family) else gof_stats(Y, mode = "unipartite")
	GOF <- .core_custom_gof_row(GOF, 1, custom_gof, Y, n_base_stats, tracker)
	if (!bipartite) rownames(GOF) <- c("obs", rep("", n_draws))
	colnames(GOF) <- c(if (bipartite) .lame_bipartite_gof_names(family) else .core_gof_names_unipartite, .cg$custom_gof_names)
	list(GOF = GOF, custom_gof = custom_gof, n_custom_stats = .cg$n_custom_stats)
}

# names of the five base statistics of a one-mode network (gof_stats())
.core_gof_names_unipartite <- c("sd.rowmean", "sd.colmean", "dyad.dep", "cycle.dep", "trans.dep")

#' posterior_opts with its missing fields filled: save_UV and save_ab FALSE, thin_UV and thin_ab 1
#' @return posterior_opts (NULL stays NULL)
#' @keywords internal
#' @noRd
.core_posterior_opts_fill <- function(posterior_opts) {
	if (is.null(posterior_opts)) return(NULL)
	posterior_opts$save_UV <- isTRUE(posterior_opts$save_UV)
	posterior_opts$save_ab <- isTRUE(posterior_opts$save_ab)
	if (is.null(posterior_opts$thin_UV)) posterior_opts$thin_UV <- 1
	if (is.null(posterior_opts$thin_ab)) posterior_opts$thin_ab <- 1
	posterior_opts
}

#' Storage for the saved row and column effect draws of a cross-sectional sampler
#' @param nr,nc numbers of row and column actors
#' @return list of a and b (NULL for a margin that is off or not saved)
#' @keywords internal
#' @noRd
.core_ab_draw_storage <- function(posterior_opts, rvar, cvar, n_draws, nr, nc) {
	a_samples <- b_samples <- NULL
	if (!is.null(posterior_opts) && posterior_opts$save_ab && (rvar || cvar)) {
		n_ab_samples <- ceiling(n_draws / posterior_opts$thin_ab)
		if (rvar) a_samples <- matrix(NA_real_, nr, n_ab_samples)
		if (cvar) b_samples <- matrix(NA_real_, nc, n_ab_samples)
	}
	list(a = a_samples, b = b_samples)
}

#' The saved position and effect draws a cross-sectional fit keeps
#'
#' U, V and G draws (G two-mode only) up to the number stored; a and b draws of the margins that are on.
#' @return fit
#' @keywords internal
#' @noRd
.core_fit_draws <- function(fit, posterior_opts, U_samples, V_samples, G_samples, UV_sample_idx, a_samples, b_samples,
		ab_sample_idx, rvar, cvar) {
	if (is.null(posterior_opts)) return(fit)
	if (!is.null(U_samples)) {
		actual_UV_samples <- min(UV_sample_idx, dim(U_samples)[3])
		if (actual_UV_samples > 0) {
			fit$U_samples <- U_samples[, , 1:actual_UV_samples, drop = FALSE]
			if (!is.null(V_samples)) fit$V_samples <- V_samples[, , 1:actual_UV_samples, drop = FALSE]
			if (!is.null(G_samples)) fit$G_samples <- G_samples[, , 1:actual_UV_samples, drop = FALSE]
		}
	}
	# the stored effect draws of a margin that is on (NULL otherwise)
	kept <- function(S, on) {
		if (is.null(S)) return(NULL)
		actual_ab_samples <- min(ab_sample_idx, ncol(S))
		if (actual_ab_samples > 0 && on) S[, 1:actual_ab_samples, drop = FALSE]
	}
	fit$a_samples <- kept(a_samples, rvar)
	fit$b_samples <- kept(b_samples, cvar)
	fit
}

#' The closing fields of a cross-sectional fit
#'
#' The prior scale of s2 and the draws' mean product (when present), the class, the reported positions
#' (the factors of the posterior mean product, .lame_static_positions) and the Poisson fitted counts at the
#' posterior means of the predictor and s2 (.poisson_fitted_mean).
#' @return fit
#' @keywords internal
#' @noRd
.core_fit_close <- function(fit, s2_prior_scale, uv_mean_draws, family) {
	if (!is.null(s2_prior_scale)) fit$s2_prior_scale <- s2_prior_scale
	if (!is.null(uv_mean_draws)) fit$UV_MEAN <- matrix(as.numeric(uv_mean_draws)[seq_len(nrow(fit$BETA))], ncol = 1L)
	class(fit) <- "ame"
	fit$intercept_level <- "population"
	fit <- .lame_static_positions(fit)
	if (identical(family, "poisson")) fit$YPM <- .poisson_fitted_from_fit(fit)
	fit
}

#' The verbose header of a sampler run and its burn-in progress bar (owned by `env`)
#' @param lines lines of text after the heading, read in `env`
#' @return the start time (NULL when not verbose)
#' @keywords internal
#' @noRd
.core_progress_start <- function(verbose, heading, lines, burn, nscan, odens, env) {
	if (!verbose) return(NULL)
	cli::cli_h2(heading)
	for (ln in lines) cli::cli_text(ln, .envir = env)
	cli::cli_text("Settings: Burn-in = {.val {burn}}, MCMC = {.val {nscan}}, Thin = {.val {odens}}")
	start_time <- .lame_monotonic_seconds()
	if (burn > 0) {
		cli::cli_progress_bar("Burn-in", total = burn, clear = TRUE, .envir = env)
	}
	start_time
}

#' The end of a verbose sampler run: the progress bar of `env` closed and the elapsed time
#' @keywords internal
#' @noRd
.core_progress_done <- function(start_time, env) {
	cli::cli_progress_done(.envir = env)
	elapsed <- .lame_monotonic_seconds() - start_time
	cli::cli_alert_success("MCMC complete in {.val {round(elapsed, 1)}} seconds")
}

#' The sums, saved effect draws and last state the sampler core returns, assigned in `env`
#'
#' APS, BPS, APS2, BPS2, UVPS and YPS keep their shape and names; a_samples, b_samples and
#' ab_sample_idx; Z (in place), beta, a, b, s2 and Sab. Positions, rho and the latent draws are the
#' caller's.
#' @keywords internal
#' @noRd
.core_take_core_out <- function(core_out, env) {
	for (nm in c("APS", "BPS", "APS2", "BPS2", "UVPS", "YPS")) {
		x <- get(nm, envir = env, inherits = FALSE)
		x[] <- core_out[[nm]]
		assign(nm, x, envir = env)
	}
	a_samples <- get("a_samples", envir = env, inherits = FALSE)
	b_samples <- get("b_samples", envir = env, inherits = FALSE)
	if (!is.null(core_out$a_samples)) a_samples <- core_out$a_samples
	if (!is.null(core_out$b_samples)) b_samples <- core_out$b_samples
	assign("a_samples", a_samples, envir = env)
	assign("b_samples", b_samples, envir = env)
	assign("ab_sample_idx", max(ncol(a_samples) %||% 0L, ncol(b_samples) %||% 0L), envir = env)
	Z <- get("Z", envir = env, inherits = FALSE)
	Z[] <- core_out$final$Z
	assign("Z", Z, envir = env)
	assign("beta", as.numeric(core_out$final$beta), envir = env)
	assign("a", as.numeric(core_out$final$a), envir = env)
	assign("b", as.numeric(core_out$final$b), envir = env)
	assign("s2", core_out$final$s2, envir = env)
	assign("Sab", core_out$final$Sab, envir = env)
	invisible(NULL)
}

#' Records of the binary and ordinal whole-state scale moves of a sampler core
#' @return list of bso (binary) and osm (ordinal), each NULL when the move never ran
#' @keywords internal
#' @noRd
.core_scale_move_stats <- function(mv) {
	bso <- osm <- NULL
	if (mv[["scale_visits"]] > 0)
		bso <- c(visits = mv[["scale_visits"]], evals = mv[["scale_evals"]], moved = mv[["scale_moved"]])
	if (mv[["ord_visits"]] > 0) osm <- c(visits = mv[["ord_visits"]], orbit_moved = mv[["ord_moved"]])
	list(bso = bso, osm = osm)
}
