# autoplot() methods: ribbons for dynamic coefficients, coefplots otherwise

# re-export ggplot2's autoplot generic so plain autoplot(fit) dispatches;
# .onLoad binds it as a promise, so ggplot2 loads on first use, not with lame
#' @title Objects exported from other packages
#'
#' @description
#' These objects are imported from other packages. Follow the links
#' below to see their documentation.
#'
#' \describe{
#'   \item{ggplot2}{\code{\link[ggplot2]{autoplot}}}
#' }
#'
#' @name reexports
#' @aliases autoplot
#' @docType import
#' @keywords internal
#' @rawNamespace export(autoplot)
NULL

# R CMD check globals for bare names in aes()
utils::globalVariables(c(
	"period", "med", "lo", "hi", "coef", "term",
	"estimate", "conf.low", "conf.high"
))

#' Ribbon plot of time-varying coefficients (or coefplot for static fits)
#'
#' For a \code{lame} fit with \code{dynamic_beta} on, returns a faceted
#' ggplot of the posterior mean coefficient path per period with a 95
#' percent credible-interval ribbon. For a static fit (no
#' \code{dynamic_beta}), falls back to a \code{tidy()}-driven horizontal
#' coefplot with posterior-mean point estimate and credible-interval
#' bars so that \code{autoplot(fit)} returns a ggplot regardless of fit
#' type.
#'
#' @param object A fitted \code{ame} / \code{lame} object.
#' @param which One of \code{"beta"} (coefficient plot --
#'   ribbon when dynamic, coefplot when static), \code{"ab"} (sender /
#'   receiver effects when \code{dynamic_ab}), \code{"uv"} (latent
#'   positions when \code{dynamic_uv}). Not given, the first of these the fit
#'   has: \code{"beta"} when it reports a coefficient, else \code{"ab"}, else
#'   \code{"uv"}; a fit with none of them, the traces \code{plot(fit)} draws.
#' @param probs Length-3 vector of quantiles to plot. Default
#'   \code{c(0.025, 0.5, 0.975)} for 95 percent intervals.
#' @param coefs Optional character vector of coefficient names to subset.
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#'
#' @return A \code{ggplot2} object that can be further customised.
#'
#' @examples
#' \donttest{
#' data(YX_bin_list)
#' # chains = 1 keeps the example short; the default runs two chains and compares them
#' fit <- lame(lapply(YX_bin_list$Y, function(y) 1 * (y > 0)), YX_bin_list$X, family = "binary", R = 0,
#'             dynamic_beta = "dyad",
#'             nscan = 60, burn = 15, odens = 5, verbose = FALSE, chains = 1)
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   autoplot(fit)
#' }
#' }
#'
#' @method autoplot lame
#' @exportS3Method ggplot2::autoplot
autoplot.lame <- function(
	object,
	which = c("beta", "ab", "uv"),
	probs = c(0.025, 0.5, 0.975),
	coefs = NULL,
	...
) {
	.lame_refuse_dots(list(...), "autoplot", class = "lame_plot_argument")
	# no which: the first panel the fit has; a fit with none of them gets the traces plot() draws
	if (missing(which)) which <- .autoplot_default_which(object, none = "trace")
	if (identical(which, "trace")) return(trace_plot(object))
	# argument checks (R/check_args.R)
	which <- .chk_choice(which)
	.chk_numbers(probs, lower = 0, upper = 1, len = 3L)
	if (is.unsorted(probs, strictly = TRUE)) .chk_fail("probs", "three increasing probabilities (lower, middle, upper)", probs, environment())
	.chk_strings(coefs, null_ok = TRUE)
	.lame_require_draws(object, "autoplot")
	which <- .chk_choice(which)
	if (which == "beta") {
		if (!is.null(object$BETA) && length(dim(object$BETA)) >= 2L && dim(object$BETA)[2L] == 0L) {
			.lame_abort(c(
				"This fit has no regression coefficients to plot ({.code intercept = FALSE} and no covariates).",
				"i" = "{.code autoplot(fit)} draws the first panel the fit has, and {.code plot(fit)} the traces of its variances."
			), class = "lame_plot_panel")
		}
		# static fits get a tidy()-based coefplot
		if (!isTRUE(object$dynamic_beta) ||
				is.null(object$BETA) ||
				length(dim(object$BETA)) != 3L) {
			return(.autoplot_static_coefplot(object, probs = probs, coefs = coefs))
		}
		# BETA is [iter x p x t] under dynamic_beta
		B <- object$BETA
		if (length(dim(B)) != 3L) {
			.lame_abort("{.code fit$BETA} must be a 3-D array for {.code which = \"beta\"}.")
		}
		nms <- .lame_beta_dim_names(B)
		coef_nms <- nms$p
		per_nms <- nms$t
		if (is.null(coefs)) coefs <- coef_nms
		.autoplot_check_coefs(coefs, coef_nms)

		dfs <- list()
		for (cf in coefs) {
			k <- match(cf, coef_nms)
			if (is.na(k)) next
			mat <- B[, k, , drop = FALSE]
			mat <- matrix(mat, nrow = dim(mat)[1L], ncol = dim(mat)[3L])
			q <- apply(mat, 2, stats::quantile, probs = probs, na.rm = TRUE)
			dfs[[cf]] <- data.frame(
				coef = cf,
				period = seq_along(per_nms),
				period_label = per_nms,
				lo = q[1L, ],
				med = q[2L, ],
				hi = q[3L, ],
				stringsAsFactors = FALSE
			)
		}
		df <- do.call(rbind, dfs)

		ggplot2::ggplot(df, ggplot2::aes(x = period, y = med)) +
			ggplot2::geom_ribbon(ggplot2::aes(ymin = lo, ymax = hi), alpha = 0.25) +
			ggplot2::geom_line() +
			ggplot2::geom_point(size = 1.5) +
			.lame_period_axis(df$period, dimnames(B)[[3L]]) +
			ggplot2::facet_wrap(~coef, scales = "free_y") +
			ggplot2::labs(
				x = "Period",
				y = "Coefficient",
				title = "Time-varying regression coefficients",
				subtitle = sprintf(
					"Posterior median and %d%% credible interval",
					round(100 * (probs[3L] - probs[1L]))
				)
			) +
			.plot_base_theme(strips = "xy")
	} else if (which == "uv") {
		# uv_plot: trajectories for longitudinal fits, a snapshot for static ones
		plot_type <- if (length(dim(object$U)) == 3L) "trajectory" else "snapshot"
		uv_plot(object, plot_type = plot_type)
	} else if (which == "ab") {
		# ab_plot: sender effects as trajectories under dynamic_ab, a lollipop otherwise
		is_dyn_ab <- isTRUE(object$dynamic_ab)
		plot_type <- if (is_dyn_ab) "trajectory" else "snapshot"
		ab_plot(object, effect = "sender", plot_type = plot_type)
	} else {
		.lame_abort("which = {.val {which}} is not implemented. Supported: {.val beta}, {.val uv}, {.val ab}.")
	}
}

# colour encodes significance: an interval excluding 0 is significant,
# signed by the point estimate; an interval covering 0 is not significant
#' @noRd
.coef_significance <- function(estimate, low, high) {
	sig <- !is.na(low) & !is.na(high) & (low > 0 | high < 0)
	lab <- ifelse(
		sig & estimate > 0,
		"Significant positive",
		ifelse(sig, "Significant negative", "Not significant")
	)
	factor(lab, levels = names(.coef_colours))
}

# the rows of a coefficient frame that can be drawn: a term without an estimate or interval (one the
# fit withholds) is left out and named in a caption
.coef_plot_rows <- function(td) {
	ok <- is.finite(td$estimate) & is.finite(td$conf.low) & is.finite(td$conf.high)
	left <- unique(as.character(td$term[!ok]))
	if (!any(ok)) {
		.lame_abort(c(
			"No coefficient of the fit has an estimate and an interval to plot.",
			"i" = "Use {.fn summary} or {.fn tidy} to see why they are withheld."
		), class = "lame_no_coefficients")
	}
	list(
		td = td[ok, , drop = FALSE],
		caption = if (length(left)) paste0("Not shown (no interval): ", paste(left, collapse = ", "), ".")
	)
}

# blue and red from ColorBrewer Set1, grey for intervals covering 0
.coef_colours <- c(
	"Significant positive" = "#377EB8",
	"Significant negative" = "#E41A1C",
	"Not significant" = "grey60"
)

# coefplot for which = "beta" on a static fit, built from tidy(fit)
#' @noRd
.autoplot_static_coefplot <- function(
	object,
	probs = c(0.025, 0.5, 0.975),
	coefs = NULL
) {
	conf_level <- max(probs) - min(probs)
	td <- tidy.ame(object, conf.int = TRUE, conf.level = conf_level)
	if (is.null(td) || nrow(td) == 0L) {
		.lame_abort("No coefficients to plot from {.fn tidy}.")
	}
	# tidy() on a dynamic fit gives one row per coef and period; keep the first period
	if ("period" %in% names(td)) {
		td <- td[td$period == td$period[1L], , drop = FALSE]
	}
	if (!is.null(coefs)) {
		.autoplot_check_coefs(coefs, unique(as.character(td$term)))
		td <- td[td$term %in% coefs, , drop = FALSE]
	}
	drawn <- .coef_plot_rows(td)
	td <- drawn$td
	td$term <- factor(td$term, levels = rev(td$term))
	td$significance <- .coef_significance(td$estimate, td$conf.low, td$conf.high)
	ggplot2::ggplot(td, ggplot2::aes(x = estimate, y = term)) +
		ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
		ggplot2::geom_pointrange(
			ggplot2::aes(
				xmin = conf.low,
				xmax = conf.high,
				colour = .data$significance
			),
			size = 0.4
		) +
		ggplot2::scale_colour_manual(
			name = NULL,
			values = .coef_colours
		) +
		ggplot2::labs(
			x = "Coefficient",
			y = NULL,
			title = "Posterior coefficient estimates",
			subtitle = sprintf(
				"Posterior mean and %d%% credible interval",
				round(100 * conf_level)
			),
			caption = drawn$caption
		) +
		.plot_base_theme()
}

# autoplot.ame is autoplot.lame: the same checks, defaults and panels
#' @rdname autoplot.lame
#' @method autoplot ame
#' @exportS3Method ggplot2::autoplot
autoplot.ame <- autoplot.lame

#' autoplot method for ALS fits
#'
#' Coefficient point-and-interval plot for an \code{\link{ame_als}} or
#' \code{\link{lame_als}} fit. The body builds the same frame
#' \code{\link{autoplot.lame}} uses, sourcing the point estimate from
#' \code{coef(fit)} and the interval from \code{confint(fit)}; a fit whose
#' coefficients move by period (\code{coef()} a coefficient by period matrix)
#' is drawn as paths, one panel per coefficient.
#' \code{which = "uv"} draws the latent positions with \code{\link{uv_plot}}
#' (their paths for a fit with moving positions) and \code{which = "ab"} the
#' sender effects with \code{\link{ab_plot}} (their paths under
#' \code{dynamic_ab}), as \code{\link{autoplot.lame}} does for a sampler fit.
#'
#' @param object A fitted \code{ame_als} / \code{lame_als} object.
#' @param which One of \code{"beta"} (the coefficients),
#'   \code{"uv"} (the latent positions) or \code{"ab"} (the sender effects).
#'   Not given, the first of \code{"beta"}, \code{"ab"}, \code{"uv"} the fit has.
#' @param conf.level Confidence level for the interval. Default
#'   \code{0.95}.
#' @param ... \code{ci_type} of a fit with a bootstrap (passed to its
#'   \code{confint()}); any other argument is refused (class
#'   \code{lame_plot_argument}).
#' @return A \code{ggplot} object.
#' @method autoplot ame_als
#' @exportS3Method ggplot2::autoplot
autoplot.ame_als <- function(
	object,
	which = c("beta", "uv", "ab"),
	conf.level = 0.95,
	...
) {
	.lame_refuse_dots(list(...), "autoplot", if (!is.null(object$bootstrap)) "ci_type", class = "lame_plot_argument")
	# no which: the first panel the fit has
	if (missing(which)) which <- .autoplot_default_which(object)
	# argument checks (R/check_args.R)
	which <- .chk_choice(which)
	.chk_prob(conf.level, lower_open = TRUE, upper_open = TRUE)
	which <- .chk_choice(which)
	# positions and effects are drawn as for a sampler fit (autoplot.lame)
	if (identical(which, "uv")) {
		return(uv_plot(object, plot_type = if (length(dim(object$U)) == 3L) "trajectory" else "snapshot"))
	}
	if (identical(which, "ab")) {
		return(ab_plot(object, effect = "sender", plot_type = if (isTRUE(object$dynamic_ab)) "trajectory" else "snapshot"))
	}
	td <- tidy(object, conf.level = conf.level, ...)
	if ("period" %in% names(td)) return(.coef_path_plot(td, conf.level))
	.coef_interval_plot(td, "ALS coefficient estimates")
}

# the coefficient paths of a fast fit (tidy() with a period column): estimate and interval per period,
# one panel per coefficient, as autoplot.lame() draws a sampler's paths
.coef_path_plot <- function(td, conf.level) {
	td$period_label <- td$period
	td$period <- match(td$period, unique(td$period))
	ggplot2::ggplot(td, ggplot2::aes(x = .data$period, y = .data$estimate)) +
		ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$conf.low, ymax = .data$conf.high), alpha = 0.25) +
		ggplot2::geom_line() +
		ggplot2::geom_point(size = 1.5) +
		.lame_period_axis(td$period, as.character(unique(td$period_label))) +
		ggplot2::facet_wrap(~term, scales = "free_y") +
		ggplot2::labs(
			x = "Period",
			y = "Coefficient",
			title = "Time-varying regression coefficients",
			subtitle = sprintf("Estimate and %d%% confidence interval", round(100 * conf.level))
		) +
		ggplot2::theme_bw() +
		ggplot2::theme(
			panel.border = ggplot2::element_blank(),
			axis.ticks = ggplot2::element_blank(),
			strip.background = ggplot2::element_rect(fill = "black", color = "black"),
			strip.text.x = ggplot2::element_text(color = "white", hjust = 0)
		)
}

#' @rdname autoplot.ame_als
#' @method autoplot lame_als
#' @exportS3Method ggplot2::autoplot
autoplot.lame_als <- function(
	object,
	which = c("beta", "uv", "ab"),
	conf.level = 0.95,
	...
) {
	# no which: the first panel the fit has
	if (missing(which)) which <- .autoplot_default_which(object)
	# argument checks (R/check_args.R)
	which <- .chk_choice(which)
	.chk_prob(conf.level, lower_open = TRUE, upper_open = TRUE)
	autoplot.ame_als(object, which = which, conf.level = conf.level, ...)
}

# the default panel: the coefficients when the fit reports one, else the sender effects, else the
# positions (a default ordinal fit has no coefficient)
.autoplot_default_which <- function(object, none = "beta") {
	b <- tryCatch(suppressMessages(stats::coef(object)), error = .lame_halt_through(function(e) NULL))
	if (any(is.finite(b))) return("beta")
	if (.fit_has_additive(object)) return("ab")
	if (.fit_has_positions(object)) return("uv")
	none
}

# coefficient names the fit does not have stop, with the names it has
.autoplot_check_coefs <- function(coefs, available) {
	bad <- setdiff(coefs, available)
	if (length(bad)) {
		.lame_abort(c(
			"{.arg coefs} names coefficient{?s} the fit does not have: {.val {bad}}.",
			"i" = "Its coefficients are {.val {available}}."
		), class = "lame_bad_argument")
	}
	invisible(TRUE)
}
