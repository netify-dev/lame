#' Posterior-predictive temporal-trend test
#'
#' For a fitted \code{lame} object, computes a network statistic
#' (\code{density}, \code{reciprocity}, or \code{transitivity}) at each
#' observed period, fits a least-squares linear trend on period index,
#' and compares the observed slope to slopes from posterior-predictive
#' replicates. The two-sided value is \code{min(1, 2 * min(p_up, p_down))},
#' where both empirical tails include ties. The value runs from 0 (observed slope in the extreme tail) to 1 (observed
#' slope central in the predictive distribution).
#'
#' @param fit A fitted \code{lame} object, or a fast fit of a panel
#'   (\code{lame(method = "als")}), whose replicates are drawn by
#'   \code{simulate(fit, posterior = TRUE)}.
#' @param stat One of \code{"auto"} (default), \code{"density"}, \code{"mean"},
#'   \code{"reciprocity"}, \code{"transitivity"}, \code{"sd.rowmean"} or
#'   \code{"sd.colmean"}. Density is the fraction
#'   of nonzero observed cells. Mean is the mean observed value. The last two
#'   are the standard deviation of the row (column) actors' mean values, as
#'   \code{gof()} reports them. Unipartite
#'   checks exclude self ties; square bipartite checks retain diagonal cells.
#'   Reciprocity requires directed unipartite data; transitivity requires
#'   unipartite data. Gaussian density and nonzero transitivity are refused;
#'   use mean or weighted reciprocity for continuous outcomes. The replicates of
#'   a data-induced ordinal fit keep each period's category counts, so mean and
#'   density are refused for it (class \code{lame_gof_uninformative}).
#'   \code{"auto"} picks a statistic whose replicates vary: density for
#'   binary fits; mean for normal, Poisson and explicit-cutpoint ordinal fits;
#'   for data-induced ordinal fits, whose replicates match the observed
#'   category counts of every period (so density and mean cannot vary),
#'   reciprocity on directed networks, transitivity on symmetric ones and
#'   the spread of the row actors' means (\code{"sd.rowmean"}) on two-mode
#'   ones.
#' @param n_rep Number of posterior-predictive replicates to draw (each
#'   replicate is a full \eqn{T}-period network). Must be an integer at least 2.
#' @param seed Optional RNG seed.
#'
#' @return A list with
#' \itemize{
#'   \item \code{stat} (chosen statistic name),
#'   \item \code{slope_obs} (observed slope of stat on period index),
#'   \item \code{slope_rep} (length-\code{n_rep} vector of replicate slopes),
#'   \item \code{p_pp} (two-sided posterior-predictive p-value),
#'   \item \code{stat_obs_by_t}, \code{stat_rep_by_t} (per-period statistics, named by the
#'     fit's periods; \code{stat_rep_by_t} has one row per replicate),
#'   \item \code{n_rep} (number of replicate networks drawn),
#'   \item \code{degenerate} (\code{TRUE} when the replicate slopes have no
#'   spread or fewer than two periods have the statistic defined, in which
#'   case \code{p_pp} is \code{NA}; a message of class
#'   \code{lame_gof_uninformative} says so),
#'   \item \code{reason} and \code{n_undefined} describe an unestimated check,
#'   \item \code{replication_method} and \code{draw_index} identify joint draws
#' }
#'
#' @details
#' Observed and replicated statistics use the same actor labels and observed
#' cells in every period. Transitivity counts only fully observed triples.
#' A period in which the statistic is undefined (reciprocity in a period
#' with no tie, say) is \code{NA} in \code{stat_obs_by_t} and the slopes are
#' taken over the other periods; a replicate undefined in one of those
#' periods has an \code{NA} slope and is left out of \code{p_pp}.
#' Joint posterior draws are required; missing storage is refused. Fit with
#' \code{posterior_options(save_ab = TRUE, save_UV = TRUE, thin_ab = 1,
#' thin_UV = 1)}, omitting latent storage at rank zero. A constant observed
#' series is still tested when the predictive slopes vary.
#'
#' @examples
#' \donttest{
#' data(YX_bin_list)
#' # chains = 1 keeps the example short; the default runs two chains and compares them
#' fit <- lame(lapply(YX_bin_list$Y, function(y) 1 * (y > 0)), YX_bin_list$X, family = "binary", R = 0,
#'             dynamic_beta = "dyad",
#'             posterior_opts = posterior_options(save_ab = TRUE, thin_ab = 1),
#'             nscan = 60, burn = 15, odens = 5, verbose = FALSE, chains = 1)
#' gof_temporal(fit, stat = "density", n_rep = 50)
#' }
#'
#' @export
gof_temporal <- function(
	fit,
	stat = c("auto", "density", "mean", "reciprocity", "transitivity", "sd.rowmean", "sd.colmean"),
	n_rep = 500,
	seed = NULL
) {
	# argument checks (R/check_args.R)
	stat <- .chk_choice(stat)
	.chk_count(n_rep, min = 2)
	.chk_seed(seed, null_ok = TRUE)
	stat <- .chk_choice(stat)
	# a fast fit's replicates are simulate(posterior = TRUE); one network has one period, which the
	# check of the number of periods below refuses
	if (!inherits(fit, c("lame", "ame_als")))
		.lame_abort("{.arg fit} must be a fitted {.cls lame} object.")
	if (length(n_rep) != 1L || !is.finite(n_rep) || n_rep < 2L ||
			n_rep > .Machine$integer.max || n_rep != as.integer(n_rep))
		.lame_abort("n_rep must be an integer at least 2.")
	Y_obs <- .get_Y_list_for_gof(fit)
	n_time <- length(Y_obs)
	if (n_time < 3L) .lame_abort(c(
		"{.fn gof_temporal} tests a trend over periods and needs at least 3; this fit has {n_time}.",
		"i" = "Use {.fn gof} for the posterior-predictive check of the fitted periods."
	))
	family <- tolower(fit$family %||% "normal")
	bip <- identical(fit$mode, "bipartite")
	# data-induced ordinal replicates match each period's category counts, so only the
	# arrangement of ties can vary
	data_induced <- family == "ordinal" && !identical(fit$ordinal_cutpoints, "explicit")
	if (stat == "auto") stat <- if (family %in% c("binary", "bin")) "density" else
		if (data_induced && !bip) (if (isTRUE(fit$symmetric)) "transitivity" else "reciprocity") else
		if (data_induced) "sd.rowmean" else
		"mean"
	# the replicates of a data-induced ordinal fit keep each period's category counts: their mean and
	# density are those of the data in every replicate
	if (data_induced && stat %in% c("mean", "density")) {
		alt <- if (!bip) (if (isTRUE(fit$symmetric)) "transitivity" else "reciprocity") else "sd.rowmean"
		.lame_abort(c(
			"The replicates of a data-induced ordinal fit keep each period's category counts, so their {stat} equals the data's in every replicate and has no trend to check.",
			"i" = "Call {.code gof_temporal(fit)}, which checks the {alt} of the replicates, or {.code gof_temporal(fit, stat = \"{alt}\")}."
		), class = "lame_gof_uninformative", call = NULL)
	}
	if ((bip && stat %in% c("reciprocity", "transitivity")) ||
			(isTRUE(fit$symmetric) && stat == "reciprocity"))
		.lame_abort(
			"This network mode does not support the requested temporal statistic; use density or mean.",
			class = "lame_gof_uninformative"
		)
	if (family == "normal" && stat %in% c("density", "transitivity"))
		.lame_abort(
			"Nonzero-edge density and transitivity cannot check Gaussian predictive fit; use mean or directed reciprocity.",
			class = "lame_gof_uninformative"
		)
	stat_fun <- .pick_temporal_stat(stat, if (bip) "bipartite" else "unipartite")
	stat_obs_by_t <- vapply(Y_obs, stat_fun, numeric(1))
	# slopes over the periods in which the observed statistic is defined
	defined <- is.finite(stat_obs_by_t)
	period <- seq_len(n_time) - mean(seq_len(n_time)[defined])
	slope <- function(x) {
		x <- x[defined]; p <- period[defined]
		if (length(x) >= 2L && all(is.finite(x))) sum(p * x) / sum(p^2) else NA_real_
	}
	slope_obs <- slope(stat_obs_by_t)

	sim_obj <- if (inherits(fit, "ame_als")) {
		stats::simulate(fit, nsim = n_rep, seed = seed, posterior = TRUE)
	} else {
		stats::simulate(fit, nsim = n_rep, seed = seed, type = "posterior")
	}
	if (!is.list(sim_obj$Y) || length(sim_obj$Y) != n_rep)
		.lame_abort("Posterior simulation returned an unexpected number of networks.")
	stat_rep_by_t <- matrix(NA_real_, n_rep, n_time, dimnames = list(NULL, names(Y_obs)))
	for (r in seq_len(n_rep)) {
		ys <- .lame_gof_periods(sim_obj$Y[[r]])
		if (length(ys) != n_time) .lame_abort(
			"Predictive and observed GOF periods differ.",
			class = "lame_gof_alignment"
		)
		for (t in seq_len(n_time)) {
			# under changing composition the observed period holds absent actors with no cell
			obs_t <- .lame_gof_present(Y_obs[[t]], ys[[t]])
			y <- .lame_gof_align_replicate(ys[[t]], obs_t)
			stat_rep_by_t[r, t] <- stat_fun(y)
		}
	}
	slope_rep <- apply(stat_rep_by_t, 1L, slope)
	n_undefined <- sum(!is.finite(stat_obs_by_t)) + sum(!is.finite(stat_rep_by_t))
	usable <- slope_rep[is.finite(slope_rep)]
	reason <- if (sum(defined) < 2L) "The statistic is defined in fewer than two observed periods." else
	if (length(usable) < 2L) "The statistic is undefined in the replicated periods." else
	if (length(unique(usable)) == 1L) "All predictive slopes are identical." else NULL
	degenerate <- !is.null(reason)
	p_pp <- if (degenerate) NA_real_ else
		min(1, 2 * min(mean(usable >= slope_obs), mean(usable <= slope_obs)))
	# the result carries the status; a message says why the check has no p-value
	if (degenerate) cli::cli_inform(
		c(
			"i" = "Temporal-trend check is not estimated: {reason}",
			"i" = "Its status is in {.code $degenerate} and {.code $reason}; a statistic defined on more observed cells may vary."
		),
		class = "lame_gof_uninformative"
	)
	res <- list(
		stat = stat,
		slope_obs = slope_obs,
		slope_rep = slope_rep,
		p_pp = p_pp,
		stat_obs_by_t = stat_obs_by_t,
		stat_rep_by_t = stat_rep_by_t,
		n_rep = n_rep,
		degenerate = degenerate,
		reason = reason,
		n_undefined = n_undefined,
		replication_method = sim_obj$method,
		draw_index = sim_obj$draw_index
	)
	class(res) <- c("gof_temporal", "list")
	res
}

# observed period matrices, keeping singleton axes and actor labels
.get_Y_list_for_gof <- function(fit) {
	.lame_gof_periods(fit$Y_obs %||% fit$Y)
}

# temporal statistics on observed cells and complete observed triples
.pick_temporal_stat <- function(stat, mode = "unipartite") {
	bip <- identical(mode, "bipartite")
	prepare <- function(Y) {
		Y[!is.finite(Y)] <- NA_real_
		if (!bip) diag(Y) <- NA_real_
		Y
	}
	switch(
		stat,
		density = function(Y) {
			Y <- prepare(Y)
			mean(Y[is.finite(Y)] != 0)
		},
		mean = function(Y) mean(prepare(Y), na.rm = TRUE),
		reciprocity = function(Y) {
			if (bip || nrow(Y) != ncol(Y)) return(NA_real_)
			Y <- prepare(Y)
			ut <- Y[upper.tri(Y)]; lt <- t(Y)[upper.tri(Y)]
			ok <- is.finite(ut) & is.finite(lt)
			if (sum(ok) < 3L || stats::sd(ut[ok]) == 0 || stats::sd(lt[ok]) == 0)
				return(NA_real_)
			stats::cor(ut[ok], lt[ok])
		},
		# spread of the actors' mean values, as gof() reports for two-mode data
		sd.rowmean = function(Y) {
			m <- rowMeans(prepare(Y), na.rm = TRUE)
			m <- m[is.finite(m)]
			if (length(m) < 2L) NA_real_ else stats::sd(m)
		},
		sd.colmean = function(Y) {
			m <- colMeans(prepare(Y), na.rm = TRUE)
			m <- m[is.finite(m)]
			if (length(m) < 2L) NA_real_ else stats::sd(m)
		},
		transitivity = function(Y) {
			if (bip || nrow(Y) != ncol(Y)) return(NA_real_)
			Y <- prepare(Y)
			observed <- is.finite(Y)
			A <- (observed & Y != 0) * 1
			paths <- A %*% A
			denom <- sum(paths * observed)
			if (denom <= 0) return(NA_real_)
			sum(paths * A) / denom
		}
	)
}

#' Print method for gof_temporal output
#' @param x A \code{gof_temporal} result.
#' @param digits significant digits of the printed slope and p-value (default 3).
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#' @return \code{x}, invisibly. Called for its side effect of printing a
#'   summary of the temporal-trend posterior-predictive check.
#' @export
#' @method print gof_temporal
print.gof_temporal <- function(x, digits = 3, ...) {
	.lame_refuse_dots(list(...), "print")
	# argument checks (R/check_args.R)
	.chk_digits(digits)
	.lame_cli_stdout(.lame_print_gof_temporal_body(x, digits))
	invisible(x)
}

# cli body of print.gof_temporal, written to standard output
.lame_print_gof_temporal_body <- function(x, digits = 3) {
	cli::cli_h2("Temporal-trend posterior-predictive check")
	if (isTRUE(x$degenerate)) {
		cli::cli_ul(c(
			"Statistic: {.val {x$stat}}",
			"Status: {.val not estimated}",
			"Reason: {x$reason %||% 'Degenerate predictive statistic.'}",
			"Replicates: {.val {x$n_rep}}",
			"Posterior-predictive p-value: {.val NA}"
		))
		cli::cli_text("Test is uninformative for this fit / statistic combination.")
		return(invisible(x))
	}
	cli::cli_ul(c(
		"Statistic: {.val {x$stat}}",
		"Observed slope (per-period): {.val {signif(x$slope_obs, digits)}}",
		"Replicates: {.val {x$n_rep}}",
		"Posterior-predictive p-value (two-sided): {.val {signif(x$p_pp, digits)}}"
	))
	# two-sided p-value: high means well covered, low means incompatible
	interp <- if (!is.finite(x$p_pp)) {
		"Posterior-predictive p-value is NA; the temporal-trend test is uninformative."
	} else if (x$p_pp < 0.05) {
		"Observed temporal trend is incompatible with the fitted model."
	} else if (x$p_pp < 0.2) {
		"Observed temporal trend is in the tails of the predictive distribution."
	} else {
		"Observed temporal trend is well covered by the fitted model."
	}
	cli::cli_text(interp)
	invisible(x)
}
