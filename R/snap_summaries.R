#' Extract posterior draws of snap indices
#'
#' Computes draw-level averages of MCMC snap indicators over selected actors and
#' years. The result is useful for system-level rupture indices and focal-actor
#' rupture indices. Fits should be run with \code{keep_snap_draws = "draws"} for
#' posterior uncertainty. If only \code{snap_prob} is present, the function
#' returns a single posterior-mean score row and a message says so; intervals
#' and rank probabilities then need a refit with \code{keep_snap_draws = "draws"}.
#'
#' @param fit a \code{\link{lame}} fit with snap-shift MCMC output, run with
#'   retained snap draws for posterior uncertainty.
#' @param actors optional actor names or indices. Default uses every actor on
#'   the selected side.
#' @param years optional year/period names or indices. Default uses every
#'   period.
#' @param side \code{"u"} for sender/row-side snap indicators or \code{"v"} for
#'   receiver/column-side indicators.
#' @return A data frame with columns \code{draw}, \code{year}, \code{side},
#'   \code{n_actors}, and \code{snap_index}.
#' @keywords internal
#' @noRd
snap_index_draws <- function(
	fit,
	actors = NULL,
	years = NULL,
	side = c("u", "v")
) {
	# argument checks (R/check_args.R)
	.chk_select(actors)
	.chk_select(years)
	side <- .chk_choice(side)
	.refuse_fast_fit(fit, "snap_index_draws", .lame_snap_fast_hint)
	side <- .chk_choice(side)
	sel <- .lame_snap_selection(fit, side, actors, years)
	draw_names <- dimnames(sel$arr)[[1L]]
	out <- data.frame(
		draw = rep(draw_names, times = length(sel$year_idx)),
		year = rep(sel$year_names, each = length(draw_names)),
		side = side,
		n_actors = length(sel$actor_idx),
		snap_index = as.vector(sel$mat),
		stringsAsFactors = FALSE
	)
	attr(out, "snap_draw_source") <- sel$obj$source
	out
}

#' Summarize posterior snap indices
#'
#' Averages the MCMC snap indicators over the selected actors in each draw and
#' summarises these draw-level snap indices year by year; the result is useful
#' for system-level rupture indices and focal-actor rupture indices. Fits should
#' be run with \code{keep_snap_draws = "draws"} for posterior uncertainty. If
#' only \code{snap_prob} is present, the summary rests on a single
#' posterior-mean score and a message says so; intervals and rank probabilities
#' then need a refit with \code{keep_snap_draws = "draws"}.
#'
#' @param fit a \code{\link{lame}} fit with snap-shift MCMC output, run with
#'   retained snap draws for posterior uncertainty.
#' @param actors optional actor names or indices. Default uses every actor on
#'   the selected side.
#' @param years optional year/period names or indices. Default uses every
#'   period.
#' @param side \code{"u"} for sender/row-side snap indicators or \code{"v"} for
#'   receiver/column-side indicators.
#' @param probs numeric quantiles to report.
#' @return A data frame with one row per selected year.
#' @examples
#' set.seed(1)
#' n <- 12; Tt <- 3
#' Y <- lapply(seq_len(Tt), function(t) {
#'   m <- matrix(rnorm(n * n), n, n); diag(m) <- NA; m
#' })
#' # chains = 1 keeps the example short; the default runs two chains and compares them
#' fit <- lame(Y, R = 1, dynamic_uv = TRUE, dynamic_uv_kind = "snap",
#'             keep_snap_draws = "draws",
#'             nscan = 20, burn = 5, odens = 1, verbose = FALSE, plot = FALSE, chains = 1)
#' snap_index_summary(fit, side = "u")
#' @export
snap_index_summary <- function(
	fit,
	actors = NULL,
	years = NULL,
	side = c("u", "v"),
	probs = c(.025, .1, .5, .9, .975)
) {
	# argument checks (R/check_args.R)
	.chk_select(actors)
	.chk_select(years)
	side <- .chk_choice(side)
	.chk_numbers(probs, lower = 0, upper = 1)
	.refuse_fast_fit(fit, "snap_index_summary", .lame_snap_fast_hint)
	side <- .chk_choice(side)
	d <- snap_index_draws(fit, actors = actors, years = years, side = side)
	years_out <- unique(d$year)
	rows <- lapply(years_out, function(yy) {
		x <- d$snap_index[d$year == yy]
		q <- stats::quantile(x, probs = probs, na.rm = TRUE, names = FALSE)
		if (all(!is.finite(x))) q[] <- NA_real_
		data.frame(
			year = yy,
			side = side,
			n_actors = d$n_actors[d$year == yy][1L],
			mean = mean(x, na.rm = TRUE),
			sd = stats::sd(x, na.rm = TRUE),
			t(q),
			check.names = FALSE,
			stringsAsFactors = FALSE
		)
	})
	out <- do.call(rbind, rows)
	q_names <- .lame_snap_prob_names(probs)
	names(out)[seq.int(ncol(out) - length(q_names) + 1L, ncol(out))] <- q_names
	out$mean[!is.finite(out$mean)] <- NA_real_
	out$sd[!is.finite(out$sd)] <- NA_real_
	attr(out, "snap_draw_source") <- attr(d, "snap_draw_source")
	out
}

#' Summarize snap indices by actor category
#'
#' @inheritParams snap_index_summary
#' @param groups a named list mapping group names to actor names/indices, or a
#'   named vector whose values are group labels and whose names are actors.
#' @return A data frame with one row per group-year.
#' @examples
#' set.seed(1)
#' n <- 12; Tt <- 3
#' Y <- lapply(seq_len(Tt), function(t) {
#'   m <- matrix(rnorm(n * n), n, n); diag(m) <- NA; m
#' })
#' # chains = 1 keeps the example short; the default runs two chains and compares them
#' fit <- lame(Y, R = 1, dynamic_uv = TRUE, dynamic_uv_kind = "snap",
#'             keep_snap_draws = "draws",
#'             nscan = 20, burn = 5, odens = 1, verbose = FALSE, plot = FALSE, chains = 1)
#' snap_category_summary(fit, groups = list(g1 = 1:6, g2 = 7:12), side = "u")
#' @export
snap_category_summary <- function(
	fit,
	groups,
	years = NULL,
	side = c("u", "v")
) {
	# argument checks (R/check_args.R)
	.chk_present("groups", "a named list of actors per group, or a vector of group labels named by actor")
	.chk_select(years)
	side <- .chk_choice(side)
	.refuse_fast_fit(fit, "snap_category_summary", .lame_snap_fast_hint)
	side <- .chk_choice(side)
	groups <- .lame_snap_normalize_groups(groups)
	rows <- lapply(names(groups), function(g) {
		out <- snap_index_summary(
			fit,
			actors = groups[[g]],
			years = years,
			side = side
		)
		out$group <- g
		out
	})
	out <- do.call(rbind, rows)
	out <- out[, c("group", setdiff(names(out), "group")), drop = FALSE]
	rownames(out) <- NULL
	out
}

#' Summarize posterior rank uncertainty for snap years
#'
#' Ranks year-level snap indices within each retained draw, with rank 1 assigned
#' to the highest snap index. Years tied within a draw share the ranks they
#' cover: each takes the average of those ranks, and two years tied at the top
#' each count one half toward \code{prob_rank_1}, so \code{prob_rank_1} sums to
#' one over the years (and \code{prob_top_3} to three, or to the number of
#' years when there are fewer).
#'
#' @inheritParams snap_index_summary
#' @return A data frame with year-level index means and rank probabilities.
#' @examples
#' set.seed(1)
#' n <- 12; Tt <- 3
#' Y <- lapply(seq_len(Tt), function(t) {
#'   m <- matrix(rnorm(n * n), n, n); diag(m) <- NA; m
#' })
#' # chains = 1 keeps the example short; the default runs two chains and compares them
#' fit <- lame(Y, R = 1, dynamic_uv = TRUE, dynamic_uv_kind = "snap",
#'             keep_snap_draws = "draws",
#'             nscan = 20, burn = 5, odens = 1, verbose = FALSE, plot = FALSE, chains = 1)
#' snap_rank_summary(fit, side = "u")
#' @export
snap_rank_summary <- function(
	fit,
	actors = NULL,
	years = NULL,
	side = c("u", "v")
) {
	# argument checks (R/check_args.R)
	.chk_select(actors)
	.chk_select(years)
	side <- .chk_choice(side)
	.refuse_fast_fit(fit, "snap_rank_summary", .lame_snap_fast_hint)
	side <- .chk_choice(side)
	sel <- .lame_snap_selection(fit, side, actors, years)
	mat <- sel$mat
	top_k <- min(3L, length(sel$year_idx))
	# years tied within a draw share the ranks they cover: each takes their average as its rank and an
	# equal part of the ranks that count as first and as the top three
	rank_mat <- first_mat <- top_mat <- matrix(
		NA_real_,
		nrow = nrow(mat),
		ncol = ncol(mat),
		dimnames = dimnames(mat)
	)
	for (ii in seq_len(nrow(mat))) {
		x <- mat[ii, ]
		if (!all(!is.finite(x))) {
			lo <- rank(-x, ties.method = "min", na.last = "keep")
			hi <- rank(-x, ties.method = "max", na.last = "keep")
			rank_mat[ii, ] <- (lo + hi) / 2
			first_mat[ii, ] <- (lo == 1) / (hi - lo + 1)
			top_mat[ii, ] <- pmax(0, pmin(hi, top_k) - lo + 1) / (hi - lo + 1)
		}
	}
	out <- data.frame(
		year = sel$year_names,
		side = side,
		n_actors = length(sel$actor_idx),
		index_mean = colMeans(mat, na.rm = TRUE),
		prob_rank_1 = colMeans(first_mat, na.rm = TRUE),
		prob_top_3 = colMeans(top_mat, na.rm = TRUE),
		rank_mean = colMeans(rank_mat, na.rm = TRUE),
		rank_median = apply(rank_mat, 2L, stats::median, na.rm = TRUE),
		stringsAsFactors = FALSE
	)
	out[] <- lapply(out, function(x) {
		if (is.numeric(x)) {
			x[!is.finite(x)] <- NA_real_
		}
		x
	})
	attr(out, "snap_draw_source") <- sel$obj$source
	out
}

# what a fast fit offers instead of snap indices
.lame_snap_fast_hint <- "Use {.fn latent_positions} for the positions of a fast fit, or refit with {.code method = \"mcmc\"} and {.code dynamic_uv_kind = \"snap\"} for snap indices."

# the snap draws of one side, the selected actors and years (with the years' names), and the draw x
# year index matrix
.lame_snap_selection <- function(fit, side, actors, years) {
	obj <- .lame_snap_draw_array(fit, side)
	arr <- obj$array
	actor_idx <- .lame_snap_select_dim(
		actors,
		dimnames(arr)[[2L]],
		dim(arr)[2L],
		"actors"
	)
	year_idx <- .lame_snap_select_dim(
		years,
		dimnames(arr)[[3L]],
		dim(arr)[3L],
		"years"
	)
	list(obj = obj, arr = arr, actor_idx = actor_idx, year_idx = year_idx,
		year_names = dimnames(arr)[[3L]][year_idx], mat = .lame_snap_index_matrix(arr, actor_idx, year_idx))
}

.lame_snap_draw_array <- function(fit, side) {
	draw_name <- if (identical(side, "u")) "snap_draws" else "snap_draws_v"
	prob_name <- if (identical(side, "u")) "snap_prob" else "snap_prob_v"
	arr <- fit[[draw_name]]
	if (!is.null(arr)) {
		if (length(dim(arr)) != 3L) {
			.lame_abort("{.code fit${draw_name}} must have dimensions draw x actor x time.")
		}
		arr <- .lame_snap_fill_dimnames(arr, draw_prefix = "draw")
		return(list(array = arr, source = "draws"))
	}
	prob <- fit[[prob_name]]
	if (is.null(prob)) {
		if (identical(side, "v") && isTRUE(fit$symmetric)) {
			.lame_abort(c(
				"A symmetric fit has one set of positions, so it has no side {.val v}.",
				"i" = "Use {.code side = \"u\"}."
			), class = "lame_bad_argument")
		}
		.lame_abort(c(
			"No snap output found for side {.val {side}}.",
			"i" = "For MCMC snap uncertainty, refit with {.code keep_snap_draws = \"draws\"}."
		))
	}
	cli::cli_inform(c(
		"i" = "No snap-indicator draws were kept on this fit; {.code fit${prob_name}} is used as one posterior-mean row.",
		"i" = "Intervals and rank probabilities need {.code keep_snap_draws = \"draws\"} when fitting."
	))
	source <- "posterior_mean"
	draw_label <- "posterior_mean"
	actor_names <- rownames(prob)
	if (is.null(actor_names)) actor_names <- paste0("actor", seq_len(nrow(prob)))
	time_names <- colnames(prob)
	if (is.null(time_names)) time_names <- paste0("t", seq_len(ncol(prob)))
	arr <- array(prob, dim = c(1L, nrow(prob), ncol(prob)))
	dimnames(arr) <- list(
		draw = draw_label,
		actor = actor_names,
		time = time_names
	)
	list(array = arr, source = source)
}

.lame_snap_fill_dimnames <- function(arr, draw_prefix = "draw") {
	dn <- dimnames(arr)
	if (is.null(dn)) dn <- vector("list", 3L)
	if (is.null(dn[[1L]])) dn[[1L]] <- paste0(draw_prefix, seq_len(dim(arr)[1L]))
	if (is.null(dn[[2L]])) dn[[2L]] <- paste0("actor", seq_len(dim(arr)[2L]))
	if (is.null(dn[[3L]])) dn[[3L]] <- paste0("t", seq_len(dim(arr)[3L]))
	dimnames(arr) <- dn
	arr
}

.lame_snap_select_dim <- function(x, dim_names, n, arg) {
	if (is.null(dim_names)) dim_names <- as.character(seq_len(n))
	if (is.null(x)) return(seq_len(n))
	if (is.character(x)) {
		if (is.null(dim_names)) {
			.lame_abort("{.arg {arg}} cannot be character because the snap array has no names.")
		}
		m <- match(x, dim_names)
		if (anyNA(m)) {
			.lame_abort("{.arg {arg}} not found: {.val {x[is.na(m)]}}.")
		}
		return(m)
	}
	if (!is.numeric(x) || anyNA(x) || any(x < 1L) || any(x > n)) {
		.lame_abort("{.arg {arg}} must be valid names or 1-based indices.")
	}
	as.integer(x)
}

.lame_snap_index_matrix <- function(arr, actor_idx, year_idx) {
	out <- matrix(NA_real_, nrow = dim(arr)[1L], ncol = length(year_idx))
	for (j in seq_along(year_idx)) {
		slice <- arr[, actor_idx, year_idx[j], drop = FALSE]
		dim(slice) <- c(dim(arr)[1L], length(actor_idx))
		out[, j] <- rowMeans(slice, na.rm = TRUE)
	}
	out[!is.finite(out)] <- NA_real_
	colnames(out) <- dimnames(arr)[[3L]][year_idx]
	rownames(out) <- dimnames(arr)[[1L]]
	out
}

.lame_snap_prob_names <- function(probs) {
	vals <- trimws(formatC(100 * probs, format = "fg", digits = 6))
	paste0("q", gsub("\\.", "_", vals))
}

.lame_snap_normalize_groups <- function(groups) {
	if (is.list(groups)) {
		if (is.null(names(groups)) || any(!nzchar(names(groups)))) {
			names(groups) <- paste0("group", seq_along(groups))
		}
		return(groups)
	}
	if (!is.null(names(groups))) {
		return(split(names(groups), .lame_name_factor(groups)))
	}
	.lame_abort("{.arg groups} must be a named list or a named vector of group labels.", class = "lame_bad_argument")
}
