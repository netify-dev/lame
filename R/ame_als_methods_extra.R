# extra S3 methods for ame_als so simulate, gof_plot, ab_plot, prior_summary and
# nobs work the same way on MCMC and ALS fits

#' Number of observed dyads in an ame_als fit
#'
#' Mirrors \code{\link{nobs.ame}} so the MCMC and ALS fits expose the same
#' accessor.
#'
#' @param object an \code{ame_als} fit.
#' @param ... ignored.
#' @return Integer: number of observed dyads.
#' @method nobs ame_als
#' @export
nobs.ame_als <- function(object, ...) {
	Y <- object$Y
	if (is.null(Y)) cli::cli_abort("Cannot compute {.fn nobs}: {.field Y} not stored on the fit.")
	if (is.list(Y)) sum(vapply(Y, function(y) sum(is.finite(y)), integer(1)))
	else sum(is.finite(Y))
}

#' Simulate networks from a fitted ame_als model
#'
#' Draws \code{nsim} replicates of \code{Y} from the fitted ALS mean structure:
#' \code{mu}, \code{beta}, \code{a}, \code{b}, \code{U}, \code{V}, and the
#' family-appropriate noise distribution. For directed unipartite normal,
#' binary and Poisson fits, reciprocal dyads use the fitted \code{rho}. Binary IRLS fits
#' use their stated marginal link and a Gaussian copula with the fitted
#' dyadic correlation. Square bipartite networks retain their diagonal cells.
#' The returned
#' object has class
#' \code{"ame.sim"} so it is compatible with \code{plot_ppc_*}-style consumers
#' (where applicable).
#'
#' With \code{posterior = FALSE} (the default) \code{simulate.ame_als} holds
#' \code{mu, beta, a, b, U, V} at their estimates and draws only the noise.
#' With \code{posterior = TRUE} each replicate first draws the linear
#' predictor from the fit's approximate posterior and then draws the noise
#' around it, as a posterior predictive replicate of the sampler does: the
#' intercept, the dyadic coefficients and the sender and receiver effects
#' are drawn jointly from their Laplace covariance (the one
#' \code{predict()} integrates over), and the rows of the latent factors
#' independently from their variational covariances
#' (\code{fit$eb$factor_posterior}). One draw serves every period of a
#' longitudinal fit, whose effects and positions are static. The variance
#' components and the dyadic correlation stay at their estimates. This holds
#' for every fit without moving terms (\code{ame_als()}, \code{lame_als()},
#' and \code{ame()} or \code{lame()} with \code{method = "als"}); a fit with
#' moving effects, positions or coefficients (\code{dynamic_ab},
#' \code{dynamic_uv}, \code{dynamic_beta}) stores the posterior standard
#' deviations of its estimates but not their joint posterior, and its
#' replicates are drawn at the estimates. Element \code{method} of the result
#' says which (\code{"approximate posterior"} or \code{"point estimate"}).
#' The parameter draws take a random number stream of their own, started
#' from \code{seed}, so for the same seed the noise is the noise of
#' \code{posterior = FALSE}.
#'
#' @param object an \code{ame_als} fit.
#' @param nsim integer; number of replicates to simulate (default 1).
#' @param seed optional RNG seed.
#' @param posterior logical; draw each replicate's linear predictor from the
#'   approximate posterior of the estimates (\code{TRUE}) or hold it at the
#'   estimates (\code{FALSE}, the default).
#' @param ... ignored.
#' @return An object of class \code{"ame.sim"} with element \code{Y} -- a list
#'   of \code{nsim} simulated outcome arrays (one matrix for a cross-section,
#'   one list-of-matrices per slice for a longitudinal fit) -- and
#'   \code{note}, what the replicates are; with \code{posterior = TRUE} also
#'   \code{method}.
#' @method simulate ame_als
#' @export
simulate.ame_als <- function(object, nsim = 1, seed = NULL, posterior = FALSE, ...) {
	if (!isTRUE(posterior) && !isFALSE(posterior)) {
		cli::cli_abort("{.arg posterior} must be {.val TRUE} or {.val FALSE}.")
	}
	if (!is.null(seed)) {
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
	}
	.ae_sim_replicates(object, nsim, posterior)
}

# the replicates of simulate.ame_als() from the current random number state; `draws` (from
# .ae_sim_posterior(), built here when `posterior` and not given) is the posterior the
# linear predictor is drawn from, NULL for replicates at the estimates
.ae_sim_replicates <- function(object, nsim, posterior = FALSE, draws = NULL) {
	nr <- object$dims$n_row; nc <- object$dims$n_col
	Tt <- object$n_time
	family <- object$family
	rho <- as.numeric(object$VC["rho"] %||% 0)
	if (!is.finite(rho) || isTRUE(object$symmetric) ||
			identical(object$mode, "bipartite") || nr != nc) {
		rho <- 0
	}
	if (.ae_rho_required(object)) {
		cli::cli_abort(
			c(
				"Dyadic dependence is not estimated from the available reciprocal pairs.",
				"i" = "Use {.fn ame} or {.fn lame} (MCMC) to integrate uncertainty in dyadic dependence."
			),
			class = "lame_als_prediction"
		)
	}
	rho <- max(min(rho, 1), -1)
	draw_error <- function(sd = 1) {
		E <- matrix(stats::rnorm(nr * nc, 0, sd), nr, nc)
		if (abs(rho) > 1e-12) {
			for (i in seq_len(nr - 1L)) {
				for (j in (i + 1L):nr) {
					z1 <- stats::rnorm(1)
					z2 <- stats::rnorm(1)
					E[i, j] <- sd * z1
					E[j, i] <- sd * (rho * z1 + sqrt(1 - rho^2) * z2)
				}
			}
		}
		if (nr == nc && !identical(object$mode, "bipartite")) diag(E) <- NA_real_
		E
	}
	# linear-predictor base per time slice
	EZ_list <- vector("list", Tt)
	for (t in seq_len(Tt)) {
		EZ_t <- object$EZ
		if (is.list(EZ_t)) EZ_t <- EZ_t[[t]] else EZ_t <- EZ_t
		EZ_list[[t]] <- EZ_t
	}
	# residual sd for the Gaussian response
	sigma_e <- sqrt(max(object$VC["ve"], 0, na.rm = TRUE))
	# an IRLS Poisson fit reports EZ on the latent scale of y ~ Pois(exp(z)),
	# z ~ N(EZ, ve)
	pois_latent_sd <- if (identical(family, "poisson") &&
			identical(object$link, "log")) sigma_e else 0
	if (isTRUE(posterior) && is.null(draws)) draws <- .ae_sim_posterior(object)
	side <- if (!is.null(draws)) .ae_sim_side_stream()
	sim_list <- vector("list", nsim)
	for (s in seq_len(nsim)) {
		# a draw of the linear predictor of every period, on the stream of the parameter draws
		EZ_s <- if (is.null(draws)) EZ_list else side(function() .ae_sim_predictor_draw(draws, EZ_list))
		Yt_list <- vector("list", Tt)
		for (t in seq_len(Tt)) {
			EZ_t <- EZ_s[[t]]
			Yt <- switch(
				family,
				normal = EZ_t + draw_error(sigma_e),
				binary = {
					threshold <- if (identical(object$link, "logit")) {
						-stats::qnorm(stats::plogis(EZ_t, log.p = TRUE), log.p = TRUE)
					} else -EZ_t
					1 * (draw_error(1) > threshold)
				},
				ordinal = EZ_t + draw_error(1),
				# the latent layer is drawn so the replicates are not equidispersed
				poisson = matrix(
					stats::rpois(
						nr * nc,
						lambda = .als_pois_rate(if (pois_latent_sd > 0) {
							EZ_t + draw_error(pois_latent_sd)
						} else EZ_t)
					),
					nr,
					nc
				),
				EZ_t
			)
			if (!identical(object$mode, "bipartite") && nr == nc) diag(Yt) <- NA_real_
			# a symmetric fit gives symmetric draws
			if (isTRUE(object$symmetric) && nr == nc) {
				Yt[lower.tri(Yt)] <- t(Yt)[lower.tri(Yt)]
			}
			dimnames(Yt) <- list(object$row_names, object$col_names)
			Yt_list[[t]] <- Yt
		}
		# a cross-sectional fit returns one matrix per replicate
		sim_list[[s]] <- if (Tt == 1L) Yt_list[[1]] else Yt_list
	}
	out <- list(
		Y = sim_list,
		n = nsim,
		family = family,
		mode = object$mode %||% "unipartite",
		symmetric = isTRUE(object$symmetric),
		n_time = Tt,
		note = if (!is.null(draws)) {
			"Linear predictor drawn from the approximate posterior of the estimates (coefficients with the actor effects, and the latent factors), then the noise; variance components at their estimates."
		} else "Conditional on point-estimate parameters; resampling only the noise. For full uncertainty use ame_als_bootstrap()."
	)
	if (isTRUE(posterior)) out$method <- if (!is.null(draws)) "approximate posterior" else "point estimate"
	class(out) <- c("ame_als.sim", "ame.sim")
	out
}

# the approximate posterior of a fit without moving terms, in the coordinates it is stored in, ready
# for draws of the linear predictor; NULL for a fit that stores no joint posterior to draw from (moving
# effects, positions or coefficients), whose replicates stay at the estimates
.ae_sim_posterior <- function(object) {
	if (.ae_is_dynamic_als(object) || !.ae_fit_eb(object) || !identical(object$eb$estimator, "variational")) {
		return(NULL)
	}
	tryCatch(.ae_sim_posterior_parts(object), error = function(e) NULL)
}

# the blocks the variational posterior factorises into (R/ame_als_meanfield.R): the intercept and dyadic
# coefficients jointly with the sender and receiver effects, at the Laplace covariance that predict()
# integrates over (.ae_mf_predictive()), and each row of the latent factors. the rows are taken in the
# fitted state their covariances refer to (fit$eb$report_fold), so a draw of the predictor is the
# fitted predictor plus the change the drawn quantities make to it
.ae_sim_posterior_parts <- function(object) {
	obj <- .ae_product_restore(object)
	# the additive part alone: the records that put the factors back are left out
	add <- obj
	add$R <- 0L
	add$U <- NULL
	add[["V"]] <- NULL
	add$L <- NULL
	add$eb$retirement$dropped <- NULL
	add$eb$product_withheld <- NULL
	lp <- .ae_eb_laplace_state(add)
	jp <- lp$jp
	idx <- unique(c(jp$ctx$i_th, jp$lay$ia, jp$lay$ib))
	prep <- lp$prep
	nr <- prep$nr
	nc <- prep$nc
	p <- prep$p_dyad
	out <- list(
		root = .ae_sim_root(.ae_ji_sub(jp$S, idx, idx)),
		th = match(jp$ctx$i_th, idx),
		ia = match(jp$lay$ia, idx),
		ib = match(jp$lay$ib, idx),
		X = lapply(seq_len(prep$Tt), function(t) cbind(rep(1, nr * nc), if (p > 0L) matrix(prep[["X"]][, , , t], nr * nc, p))),
		nr = nr,
		nc = nc
	)
	post <- obj$eb$factor_posterior
	if (isTRUE(obj$R > 0L) && !is.null(post)) {
		if (identical(post$kind, "symmetric")) {
			# an undirected product F diag(sg) F'
			out$F <- post$F
			out$sg <- post$sg
			out$F_root <- .ae_sim_rows_root(post$Sig)
		} else {
			out$U <- unname(obj$U)
			out[["V"]] <- unname(obj[["V"]])
			out$U_root <- .ae_sim_rows_root(post$Sig)
			out$V_root <- .ae_sim_rows_root(post$Om)
		}
	}
	out
}

# a matrix W with W W' = A, for a covariance A
.ae_sim_root <- function(A) {
	A <- (A + t(A)) / 2
	ch <- tryCatch(chol(A), error = function(e) NULL)
	if (!is.null(ch)) return(t(ch))
	e <- eigen(A, symmetric = TRUE)
	sweep(e$vectors, 2L, sqrt(pmax(e$values, 0)), "*")
}

# the root of each R x R row covariance of an [R, R, n] array
.ae_sim_rows_root <- function(S) {
	out <- array(0, dim(S))
	for (i in seq_len(dim(S)[3L])) out[, , i] <- .ae_sim_root(matrix(S[, , i], dim(S)[1L], dim(S)[2L]))
	out
}

# rows of `M` drawn around their means with the row roots `root`
.ae_sim_rows <- function(M, root) {
	R <- ncol(M)
	z <- matrix(stats::rnorm(length(M)), nrow(M), R)
	for (r in seq_len(R)) {
		for (s in seq_len(R)) M[, r] <- M[, r] + root[r, s, ] * z[, s]
	}
	M
}

# a draw of the linear predictor of every period: the fitted predictor `EZ_list` plus the change that a
# draw of the coefficients, effects and factor rows from `pd` (.ae_sim_posterior()) makes to it
.ae_sim_predictor_draw <- function(pd, EZ_list) {
	d <- as.vector(pd$root %*% stats::rnorm(ncol(pd$root)))
	shift <- outer(d[pd$ia], d[pd$ib], "+")
	if (!is.null(pd$F)) {
		Fd <- .ae_sim_rows(pd$F, pd$F_root)
		shift <- shift + (tcrossprod(sweep(Fd, 2L, pd$sg, "*"), Fd) - tcrossprod(sweep(pd$F, 2L, pd$sg, "*"), pd$F))
	} else if (!is.null(pd$U)) {
		shift <- shift + (tcrossprod(.ae_sim_rows(pd$U, pd$U_root), .ae_sim_rows(pd[["V"]], pd$V_root)) - tcrossprod(pd$U, pd[["V"]]))
	}
	lapply(seq_along(EZ_list), function(t) EZ_list[[t]] + (matrix(pd$X[[t]] %*% d[pd$th], pd$nr, pd$nc) + shift))
}

# a random number stream of its own for the parameter draws, started from the current state without
# advancing it, so that each replicate's noise is the noise of the replicates at the estimates;
# `side(f)` evaluates f() on that stream
.ae_sim_side_stream <- function() {
	env <- globalenv()
	if (!exists(".Random.seed", envir = env, inherits = FALSE)) stats::runif(1L)
	main <- get(".Random.seed", envir = env)
	s <- sample.int(.Machine$integer.max, 1L)
	set.seed(s)
	state <- get(".Random.seed", envir = env)
	assign(".Random.seed", main, envir = env)
	function(f) {
		main <- get(".Random.seed", envir = env)
		assign(".Random.seed", state, envir = env)
		out <- f()
		state <<- get(".Random.seed", envir = env)
		assign(".Random.seed", main, envir = env)
		out
	}
}

#' Goodness-of-fit check for an ame_als fit
#'
#' The fast-fit counterpart of the posterior predictive check that
#' \code{\link{gof_plot}} draws for a sampler fit: draws
#' \code{nsim} simulated networks from the fitted ALS model, computes the
#' standard network statistics (\code{sd.rowmean}, \code{sd.colmean},
#' \code{dyad.dep}, \code{cycle.dep}, \code{trans.dep} for unipartite;
#' \code{sd.rowmean}, \code{sd.colmean}, \code{four.cycles} for bipartite,
#' replacing the count with weighted \code{four.cycle.dep} for Gaussian
#' outcomes) on
#' each replicate, and compares the observed value with the replicates.
#'
#' A cross-sectional fit gives one histogram per statistic with the observed
#' value overlaid. A longitudinal fit gives, as \code{\link{gof_plot}} does for
#' an MCMC \code{lame} fit, the statistics of \emph{every} time slice: for each
#' statistic, the observed value in each period against the median and the
#' central 95 percent of the simulated values in that period.
#'
#' The replicates are those of \code{\link{simulate.ame_als}} with
#' \code{posterior = TRUE}: each draws the coefficients, the sender and
#' receiver effects and the latent factors from the fit's approximate
#' posterior and then the noise, so that, as in the sampler's check, the
#' replicates carry the uncertainty of the estimates. A fit with moving
#' effects, positions or coefficients stores no joint posterior of them; its
#' replicates are drawn at the estimates, and the subtitle says so.
#'
#' @param fit an \code{ame_als} fit.
#' @param nsim integer; number of replicates (default 100).
#' @param seed optional RNG seed.
#' @param ... reserved.
#' @return A \code{ggplot} (or \code{patchwork}) object.
#' @examples
#' \donttest{
#' set.seed(1)
#' n <- 12
#' Y <- matrix(rnorm(n * n), n, n); diag(Y) <- NA
#' fit <- ame_als(Y, R = 1, family = "normal", verbose = FALSE)
#' gof_plot(fit, nsim = 20, seed = 1)
#' }
#' @export
gof_plot.ame_als <- function(fit, nsim = 100, seed = NULL, ...) {
	if (!inherits(fit, "ame_als")) {
		cli::cli_abort("{.arg fit} must be an {.cls ame_als} object.")
	}
	if (!requireNamespace("ggplot2", quietly = TRUE)) {
		cli::cli_abort("Package {.pkg ggplot2} is required for {.fn gof_plot.ame_als}.")
	}
	mode_arg <- fit$mode %||% "unipartite"
	Tt <- fit$n_time %||% 1L
	sims <- simulate(fit, nsim = nsim, seed = seed, posterior = TRUE)
	drawn <- identical(sims$method, "approximate posterior")
	# slice t of an outcome stored as a matrix, a 3-D array or a list of slices
	slice_of <- function(Y, t) {
		if (is.list(Y)) Y[[t]] else if (length(dim(Y)) == 3L) Y[, , t] else Y
	}
	# statistics of every slice for the observed network and each replicate
	obs <- lapply(seq_len(Tt), function(t) {
		gof_stats(slice_of(fit$Y, t), mode = mode_arg, family = fit$family)
	})
	rep_stats <- lapply(seq_len(Tt), function(t) {
		Y_obs <- slice_of(fit$Y, t)
		m <- vapply(sims$Y, function(Yr) {
			Y1 <- slice_of(Yr, t)
			Y1[!is.finite(Y_obs)] <- NA_real_
			gof_stats(Y1, mode = mode_arg, family = fit$family)
		}, numeric(length(obs[[t]])))
		if (is.null(dim(m))) m <- matrix(m, nrow = length(obs[[t]]))
		rownames(m) <- names(obs[[t]])
		m
	})
	if (Tt > 1L) {
		return(.ae_gof_plot_slices(obs, rep_stats, nsim, bipartite = identical(mode_arg, "bipartite"), drawn = drawn))
	}
	obs <- obs[[1L]]
	rep_stats <- rep_stats[[1L]]
	df <- do.call(rbind, lapply(seq_along(obs), function(j) {
		data.frame(
			statistic = names(obs)[j],
			observed = unname(obs[j]),
			value = unname(rep_stats[j, ]),
			stringsAsFactors = FALSE
		)
	}))
	# observed cue drawn with both colour and linetype
	ggplot2::ggplot(df, ggplot2::aes(x = .data$value)) +
		ggplot2::geom_histogram(
			ggplot2::aes(fill = "Replicates"),
			bins = 30
		) +
		ggplot2::geom_vline(
			ggplot2::aes(
				xintercept = .data$observed,
				colour = "Observed",
				linetype = "Observed"
			),
			linewidth = 1
		) +
		ggplot2::scale_fill_manual(
			NULL,
			values = c("Replicates" = "grey60")
		) +
		ggplot2::scale_colour_manual(
			NULL,
			values = c("Observed" = "black")
		) +
		ggplot2::scale_linetype_manual(
			NULL,
			values = c("Observed" = "dashed")
		) +
		ggplot2::facet_wrap(
			~ .data$statistic,
			scales = "free",
			labeller = ggplot2::as_labeller(function(x) gof_label(x, identical(mode_arg, "bipartite")))
		) +
		ggplot2::labs(
			title = "Goodness of fit",
			subtitle = paste0(nsim, .ae_gof_replicate_text(drawn), "; dashed line = observed"),
			x = NULL,
			y = "Count"
		) +
		ggplot2::theme_bw() +
		ggplot2::theme(
			panel.border = ggplot2::element_blank(),
			plot.caption = ggplot2::element_text(hjust = 0),
			axis.ticks = ggplot2::element_blank(),
			legend.position = "top",
			strip.background = ggplot2::element_rect(fill = "black", color = "black"),
			strip.text.x = ggplot2::element_text(color = "white", hjust = 0),
			strip.text.y = ggplot2::element_text(color = "white", hjust = 0)
		)
}

# what the replicates of a fast fit's check are, for the plot subtitle
.ae_gof_replicate_text <- function(drawn) {
	if (isTRUE(drawn)) " approximate posterior predictive replicates" else " replicates at the estimates"
}

# per-period GOF of a longitudinal ame_als fit, drawn as gof_plot() draws a lame
# fit: observed value against the median and central 95 percent of the replicates
.ae_gof_plot_slices <- function(obs, rep_stats, nsim, bipartite = FALSE, drawn = FALSE) {
	stat_names <- names(obs[[1L]])
	plot_data <- do.call(rbind, lapply(seq_along(obs), function(t) {
		do.call(rbind, lapply(stat_names, function(nm) {
			v <- rep_stats[[t]][nm, ]
			v <- v[is.finite(v)]
			o <- unname(obs[[t]][nm])
			if (!length(v) || !is.finite(o)) return(NULL)
			data.frame(
				time = t,
				statistic = nm,
				observed = o,
				median = stats::median(v),
				lower = stats::quantile(v, 0.025, names = FALSE),
				upper = stats::quantile(v, 0.975, names = FALSE),
				stringsAsFactors = FALSE
			)
		}))
	}))
	if (is.null(plot_data) || nrow(plot_data) == 0L) {
		cli::cli_abort("No finite GOF values are available to plot.")
	}
	plot_data$statistic <- gof_label(plot_data$statistic, bipartite)
	ggplot2::ggplot(plot_data, ggplot2::aes(x = .data$time)) +
		ggplot2::geom_ribbon(
			ggplot2::aes(
				ymin = .data$lower,
				ymax = .data$upper,
				fill = "Simulated 95%"
			),
			alpha = 0.3
		) +
		ggplot2::geom_line(
			ggplot2::aes(
				y = .data$median,
				colour = "Simulated median",
				linetype = "Simulated median"
			),
			linewidth = 1
		) +
		ggplot2::geom_line(
			ggplot2::aes(
				y = .data$observed,
				colour = "Observed",
				linetype = "Observed"
			),
			linewidth = 1
		) +
		ggplot2::geom_point(ggplot2::aes(y = .data$observed, colour = "Observed"), size = 2) +
		ggplot2::scale_fill_manual(NULL, values = c("Simulated 95%" = "grey60")) +
		ggplot2::scale_colour_manual(
			NULL,
			values = c(
				"Observed" = "black",
				"Simulated median" = "grey25"
			)
		) +
		ggplot2::scale_linetype_manual(
			NULL,
			values = c(
				"Observed" = "solid",
				"Simulated median" = "dashed"
			)
		) +
		ggplot2::facet_wrap(~ .data$statistic, scales = "free_y", ncol = 2) +
		ggplot2::labs(
			title = "Goodness of fit over time",
			subtitle = paste0(nsim, .ae_gof_replicate_text(drawn), " per period; band = central 95%"),
			x = "Period",
			y = "Value"
		) +
		gof_theme() +
		ggplot2::theme(panel.spacing = ggplot2::unit(1, "lines")) +
		ggplot2::guides(
			fill = ggplot2::guide_legend(order = 1),
			colour = ggplot2::guide_legend(order = 2),
			linetype = ggplot2::guide_legend(order = 2)
		)
}

#' Additive-effects plot for an ame_als fit
#'
#' Sender (a) and receiver (b) additive-effect estimates as a sorted
#' lollipop chart. Mirrors \code{\link{ab_plot}}, with 95\% Wald intervals
#' from the posterior standard deviations of the effects (\code{fit$a_sd},
#' \code{fit$b_sd}) as error bars. If the fit was produced via
#' \code{ame_als(..., bootstrap = N)}, the bootstrap 95\% intervals are drawn
#' instead.
#'
#' @param fit an \code{ame_als} fit.
#' @param effect \code{"sender"} (default), \code{"receiver"}, or \code{"both"}.
#' @param top_n integer; show only the top / bottom \code{top_n} actors by
#'   absolute effect (default \code{Inf}, show all).
#' @param ... reserved.
#' @return A \code{ggplot} object.
#' @examples
#' \donttest{
#' set.seed(1)
#' n <- 12
#' Y <- matrix(rnorm(n * n), n, n); diag(Y) <- NA
#' fit <- ame_als(Y, R = 1, family = "normal", verbose = FALSE)
#' ab_plot(fit, effect = "sender")
#' }
#' @export
ab_plot.ame_als <- function(
	fit,
	effect = c("sender", "receiver", "both"),
	top_n = Inf,
	...
) {
	if (!inherits(fit, "ame_als")) {
		cli::cli_abort("{.arg fit} must be an {.cls ame_als} object.")
	}
	if (!requireNamespace("ggplot2", quietly = TRUE)) {
		cli::cli_abort("Package {.pkg ggplot2} is required for {.fn ab_plot.ame_als}.")
	}
	effect <- match.arg(effect)
	a <- fit$a; b <- fit$b
	bt <- fit$bootstrap
	mk <- function(vec, lbl) {
		if (is.null(vec)) return(NULL)
		nm <- names(vec) %||% paste0("a", seq_along(vec))
		df <- data.frame(
			actor = nm,
			value = unname(vec),
			effect = lbl,
			stringsAsFactors = FALSE
		)
		# bootstrap intervals from the per-replicate a / b draws ([n_boot x n_actor],
		# failed replicates are NA rows); none for an effect the bootstrap withholds
		coef_mat <- if (!is.null(bt) &&
				!c(sender = "a", receiver = "b")[[lbl]] %in% .ae_boot_withheld_names(bt, "effects")) {
			if (lbl == "sender") bt$a_coefs else bt$b_coefs
		} else NULL
		if (!is.null(coef_mat) && ncol(coef_mat) == nrow(df)) {
			q <- apply(
				coef_mat,
				2,
				stats::quantile,
				probs = .ae_boot_probs(bt, 0.95),
				na.rm = TRUE
			)
			df$lo <- q[1, ]; df$hi <- q[2, ]
		} else {
			# otherwise the Wald interval of the posterior sd of the effect (fit$a_sd, fit$b_sd)
			sdv <- if (lbl == "sender") fit$a_sd else fit$b_sd
			if (length(sdv) == nrow(df)) {
				df$lo <- df$value - stats::qnorm(0.975) * unname(sdv)
				df$hi <- df$value + stats::qnorm(0.975) * unname(sdv)
			} else {
				df$lo <- NA_real_; df$hi <- NA_real_
			}
		}
		# top-n filtering
		if (is.finite(top_n) && nrow(df) > top_n) {
			ord <- order(abs(df$value), decreasing = TRUE)
			df <- df[ord[seq_len(top_n)], , drop = FALSE]
		}
		df$actor <- factor(df$actor, levels = df$actor[order(df$value)])
		df
	}
	dfs <- list(); if (effect %in% c("sender", "both")) dfs$a <- mk(a, "sender")
	if (effect %in% c("receiver", "both")) dfs$b <- mk(b, "receiver")
	df_all <- do.call(rbind, dfs)
	if (is.null(df_all) || nrow(df_all) == 0L) {
		cli::cli_abort("No additive effects to plot for {.arg effect} = {.val {effect}}.")
	}
	# a bipartite network has row and column actors, not senders and receivers
	df_all$effect <- if (identical(fit$mode, "bipartite")) {
		c(sender = "Row", receiver = "Column")[df_all$effect]
	} else {
		c(sender = "Sender", receiver = "Receiver")[df_all$effect]
	}
	ab_subtitle <- if (!all(is.na(df_all$lo)) && !is.null(bt) && !any(c("a", "b") %in% .ae_boot_withheld_names(bt, "effects"))) {
		"With bootstrap 95% intervals"
	} else if (!all(is.na(df_all$lo))) {
		"With 95% intervals from the posterior sds of the effects"
	} else {
		"Estimates"
	}
	p <- ggplot2::ggplot(
		df_all,
		ggplot2::aes(x = .data$value, y = .data$actor)
	) +
		ggplot2::geom_point()
	if (!all(is.na(df_all$lo))) {
		p <- p + ggplot2::geom_errorbar(
			ggplot2::aes(
				xmin = .data$lo,
				xmax = .data$hi
			),
			orientation = "y",
			width = 0.2,
			alpha = 0.6
		)
	}
	p + ggplot2::geom_vline(xintercept = 0, linetype = 3) +
		ggplot2::facet_wrap(~effect, scales = "free_y") +
		ggplot2::labs(
			title = "Additive effects",
			subtitle = ab_subtitle,
			x = "Effect (linear-predictor scale)",
			y = NULL
		) +
		ggplot2::theme_bw() +
		ggplot2::theme(
			panel.border = ggplot2::element_blank(),
			plot.caption = ggplot2::element_text(hjust = 0),
			axis.ticks = ggplot2::element_blank(),
			legend.position = "top",
			strip.background = ggplot2::element_rect(fill = "black", color = "black"),
			strip.text.x = ggplot2::element_text(color = "white", hjust = 0),
			strip.text.y = ggplot2::element_text(color = "white", hjust = 0)
		)
}

#' Print the priors used by an AME / LAME / ame_als fit
#'
#' Bayesian-hygiene helper modelled on \code{rstanarm::prior_summary()}.
#' Prints recorded prior settings and the coefficient-prior specification
#' saved by the fitting build. Older fits without that specification are
#' identified explicitly; their prior is not inferred from the current build. For \code{ame_als} fits it describes the empirical-Bayes
#' priors of the fast fit, whose variances are estimated from the data.
#' A plain list with exactly one such fit among its elements, such as a saved
#' record \code{list(fit = fit, seed = seed)}, gives the summary of that fit,
#' after a message naming the element used.
#'
#' @param object a fitted \code{ame}, \code{lame}, or \code{ame_als} object.
#' @param ... ignored.
#' @return \code{object}, invisibly.
#' @examples
#' set.seed(1)
#' n <- 12
#' Y <- matrix(rnorm(n * n), n, n); diag(Y) <- NA
#' # chains = 1 keeps the example short; the default runs two chains and compares them
#' fit <- ame(Y, R = 1, nscan = 20, burn = 5, odens = 1, verbose = FALSE, chains = 1)
#' prior_summary(fit)
#' @export
prior_summary <- function(object, ...) UseMethod("prior_summary")

#' @rdname prior_summary
#' @method prior_summary default
#' @export
prior_summary.default <- function(object, ...) {
	# a plain list that holds one fit, as a saved record does, gives that fit's summary
	if (is.list(object) && is.null(attr(object, "class")) && length(object)) {
		is_fit <- vapply(object, function(el) {
			any(vapply(class(el), function(k) !is.null(utils::getS3method("prior_summary", k, optional = TRUE)), logical(1)))
		}, logical(1))
		if (sum(is_fit) == 1L) {
			k <- which(is_fit)
			nm <- names(object)[k]
			# a record passed by value (do.call) has no short expression to show
			where <- deparse(substitute(object), width.cutoff = 500L)
			if (length(where) != 1L || nchar(where) > 60L) where <- "object"
			where <- if (is.null(nm) || is.na(nm) || !nzchar(nm)) {
				paste0(where, "[[", k, "]]")
			} else if (identical(make.names(nm), nm)) {
				paste0(where, "$", nm)
			} else {
				paste0(where, "[[\"", nm, "\"]]")
			}
			cli::cli_inform("Using the fit in {.code {where}}.")
			prior_summary(object[[k]], ...)
			return(invisible(object))
		}
	}
	cli::cli_abort("No {.fn prior_summary} method for an object of class {.cls {class(object)[1]}}.")
}

#' @rdname prior_summary
#' @method prior_summary ame
#' @export
prior_summary.ame <- function(object, ...) {
	.lame_cli_stdout({
		fit_kind <- if (inherits(object, "lame")) "lame" else "ame"
		cli::cli_h2("Recorded prior settings ({fit_kind} fit)")
		cp <- object[["coefficient_prior"]]
		if (!is.null(cp$description)) {
			cli::cli_text("{cp$description}")
		} else {
			cli::cli_text("The coefficient-prior specification was not recorded on this fit. Consult the sampler documentation for the build that produced it; g alone does not specify its covariance.")
		}
		uvp <- object[["static_uv_prior"]]
		if (!is.null(uvp$description)) {
			cli::cli_text("{uvp$description}")
		} else if (!is.null(uvp)) {
			scale_uv <- if (is.matrix(uvp$scale)) uvp$scale[1L, 1L] else 1
			cli::cli_text("Static latent-factor row covariance: inverse-Wishart with {uvp$df} degrees of freedom and scale matrix {round(scale_uv, 4)} times the identity in dimension {uvp$dimension}.")
			# data scale of the additive effects the prior is centred on (R/uv_prior.R)
			if (!is.null(uvp$data_scale)) {
				pm <- uvp$df * uvp$data_scale / (uvp$df - uvp$dimension - 1)
				cli::cli_text("That is Suv0 = {signif(uvp$data_scale, 3)} times the identity, the scale of the additive effects in the data, with the degrees of freedom {uvp$dimension + 2} (2R + 2) times {signif(uvp$df_multiplier, 3)} (the inverse Bernoulli information of the cells; 1 for ordinal, Poisson and normal fits), rounded: a prior mean of {signif(pm, 3)} times the identity.")
			}
		}
		g_used <- object$g
		if (is.null(g_used) || all(is.na(g_used))) {
			cli::cli_text("  {.code g} (top-level argument) = {.emph not exposed on this fit object} (sampler-filled default; refit with a newer build to expose the numeric value)")
		} else if (length(g_used) == 1L) {
			cli::cli_text("  {.code g} (top-level argument) = {.val {round(g_used, 4)}}")
		} else {
			cli::cli_text("  {.code g} (vector, top-level argument) = {.val {paste(round(g_used, 4), collapse=', ')}}")
		}
		cli::cli_text("Note: {.code g} is set at top level on {.fn {fit_kind}} -- not inside {.arg prior = list(...)}.")
		pr <- object$prior %||% list()
		# Suv0 and kappa0 are cross-sectional options and do not configure the longitudinal prior
		keys <- c("Sab0", "eta0", "etaab", "s20")
		if (!inherits(object, "lame")) keys <- c(keys, "Suv0", "kappa0")
		for (nm in keys) {
			v <- pr[[nm]]
			if (!is.null(v)) {
				val_str <- if (is.matrix(v)) {
					paste0(
						"matrix(c(",
						paste(round(as.vector(v), 4), collapse = ", "),
						"), ",
						nrow(v),
						", ",
						ncol(v),
						")"
					)
				} else {
					paste(round(unlist(v), 4), collapse = ", ")
				}
				cli::cli_text("  {.code {nm}} = {.val {val_str}}")
			}
		}
		if (!is.null(object$s2_prior_scale)) cli::cli_text("  Resolved residual-variance prior scale = {.val {object$s2_prior_scale}}")
		if (length(pr) == 0L) {
			cli::cli_text(
				cli::col_grey("Other prior hyperparameters: sampler-filled defaults (see ?ame Prior Distributions).")
			)
		}
	})
	invisible(object)
}

#' @rdname prior_summary
#' @method prior_summary lame
#' @export
prior_summary.lame <- function(object, ...) {
	.lame_cli_stdout({
		prior_summary.ame(object, ...)
		pr <- object$prior %||% list()
		if (isTRUE(object$dynamic_uv) || isTRUE(object$dynamic_ab) ||
				isTRUE(object$dynamic_beta)) {
			cli::cli_h3("Dynamic process prior settings")
			dynamic_keys <- c(
				if (isTRUE(object$dynamic_uv)) c(
					"rho_uv_mean", "rho_uv_sd", "sigma_uv_shape", "sigma_uv_scale",
					"uv_var_shape", "uv_var_scale", "uv_var_cap", "sigma_uv_max", "uv_max_abs"
				),
				if (isTRUE(object$dynamic_ab)) c(
					"rho_ab_mean", "rho_ab_sd", "sigma_ab_shape", "sigma_ab_scale", "ab_var_cap"
				)
			)
			for (nm in dynamic_keys) {
				v <- pr[[nm]]
				if (!is.null(v)) cli::cli_text("  {.code {nm}} = {.val {round(v, 4)}}")
			}
			if (isTRUE(object$dynamic_beta)) {
				for (nm in c(
					"rho_beta_mean", "rho_beta_sd",
					"sigma_beta_shape", "sigma_beta_scale",
					"sigma_beta_init",
					"rho_beta_lower", "rho_beta_upper",
					"beta0_mean", "beta0_var"
				)) {
					v <- pr[[nm]]
					if (!is.null(v)) cli::cli_text("  {.code {nm}} = {.val {round(v, 4)}}")
				}
			}
		}
	})
	invisible(object)
}

#' @rdname prior_summary
#' @method prior_summary ame_als
#' @export
prior_summary.ame_als <- function(object, ...) {
	.lame_cli_stdout({
		cli::cli_h2("Priors (ame_als fit)")
		if (identical(object$non_normal_method, "irls") && object$R > 0L) {
			effects <- if (identical(object$mode, "bipartite")) "row and column" else "sender and receiver"
			cli::cli_text("The fast fit is an empirical-Bayes fit with regularized latent factors: the {effects} effects have a Gaussian prior and the factors Gaussian penalties, with their variances estimated from the data. It has no posterior draws.")
		} else {
			cli::cli_text("The fast fit is an empirical-Bayes fit: the actor effects have a Gaussian prior whose variances are estimated from the data. It has no posterior draws.")
		}
		cli::cli_text("Every estimate has a standard error (see {.fn vcov}, {.fn confint} and {.fn summary}); {.code bootstrap = N} adds bootstrap intervals.")
		cli::cli_text("For Bayesian inference (priors, credible intervals, posterior summaries), use {.fn ame} / {.fn lame} (MCMC).")
	})
	invisible(object)
}

# full Poisson rate, zero on missing cells; an overflowing rate is an error, not a zero count
.als_pois_rate <- function(EZ) {
	lam <- exp(EZ)
	if (any(!is.finite(lam[!is.na(EZ)]))) {
		cli::cli_abort(
			c(
				"Poisson simulation rates exceed the finite numerical range.",
				"i" = "Inspect the fitted predictor and latent variance before simulating."
			),
			class = "lame_als_prediction"
		)
	}
	lam[is.na(EZ)] <- 0
	lam
}
