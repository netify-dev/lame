#' Simple diagnostic plot for AME model fit
#'
#' Provides a quick visual summary of an AME model fit, focusing on key
#' convergence diagnostics. For more detailed diagnostics, use the specific
#' plotting functions: trace_plot(), gof_plot(), ab_plot(), and uv_plot().
#'
#' @details
#' By default, this function simply calls trace_plot() to show MCMC trace
#' plots and posterior distributions for key parameters. This provides a
#' quick check of model convergence and mixing.
#'
#' For more detailed visualizations, use the specialized functions:
#' \describe{
#'   \item{trace_plot()}{MCMC diagnostics and posterior distributions}
#'   \item{gof_plot()}{Goodness-of-fit assessment}
#'   \item{ab_plot()}{Additive sender/receiver effects}
#'   \item{uv_plot()}{Multiplicative latent factors}
#' }
#'
#' @param x an object of class "ame" from fitting an AME model
#' @param which the panels to draw, by name or number, as for
#'   \code{\link{plot.lame}}: 1 or \code{"trace"} and 2 or \code{"density"}
#'   (\code{trace_plot()}, which draws both), 3 or \code{"gof"}
#'   (\code{gof_plot()}), 4 or \code{"effects"} (\code{ab_plot()} of the
#'   sender and receiver effects the fit has, side by side, and, with latent positions, \code{uv_plot()}; a fit
#'   with neither refuses it with class \code{lame_plot_panel}). Default
#'   \code{"trace"}; a fit with no coefficient and no variance component to
#'   trace draws its effects panel (or its fit checks) by default.
#' @param ... arguments of \code{trace_plot()}, when the trace panel is drawn;
#'   any other argument is refused (class \code{lame_plot_argument}).
#' @return The ggplot2 object drawn (invisibly), or a list of them when
#'   \code{which} names several panels.
#' @author Cassy Dorff, Shahryar Minhas, Tosin Salau
#' @seealso \code{\link{ame}}, \code{\link{trace_plot}}, \code{\link{gof_plot}},
#'          \code{\link{ab_plot}}, \code{\link{uv_plot}}
#' @examples
#' \donttest{
#' # Fit an AME model
#' data(YX_nrm)
#' # chains = 1 keeps the example short; the default runs two chains and compares them
#' fit <- ame(YX_nrm$Y, Xdyad = YX_nrm$X, R = 2, gof = TRUE,
#'            nscan = 100, burn = 10, odens = 1, verbose = FALSE, chains = 1)
#'
#' # Quick diagnostic plot (shows trace plots)
#' plot(fit)
#' }
#' @method plot ame
#' @export
plot.ame <- function(x, which = "trace", ...) {
	# a fit made by amen (same class) goes to amen's own method, which lame's registration replaced
	if (!is.null(m <- .lame_amen_method("plot", x))) return(m(x, ...))
	panels <- .plot_which(which, c("trace", "density", "gof", "effects"))
	.lame_require_draws(x, "plot")
	dots <- list(...)
	tp <- setdiff(names(formals(trace_plot)), "fit")
	.lame_refuse_dots(dots, "plot", c("which", if (any(panels %in% c("trace", "density"))) tp), class = "lame_plot_argument")
	out <- list()
	if (any(panels %in% c("trace", "density"))) {
		# the default plot of a fit with no coefficient and no variance component to trace is the panel it has
		out$trace <- if (missing(which) && !length(dots)) tryCatch(trace_plot(x), lame_no_trace = function(e) NULL) else trace_plot(x, ...)
		if (is.null(out$trace)) {
			panels <- if (.fit_has_additive(x) || .fit_has_positions(x)) "effects" else "gof"
		} else {
			.plot_object_show(out$trace)
		}
	}
	if ("gof" %in% panels) out$gof <- .plot_object_show(gof_plot(x))
	if ("effects" %in% panels) {
		if (!.fit_has_additive(x) && !.fit_has_positions(x)) {
			.lame_abort(c("This fit has no {.val effects} panel: it has neither additive effects nor latent positions.",
				"i" = "Its panels are {.val {c('trace', 'density', 'gof')}}."), class = "lame_plot_panel", call = NULL)
		}
		if (.fit_has_additive(x)) out <- c(out, .plot_effect_pages(x))
		if (.fit_has_positions(x)) out$positions <- .plot_object_show(uv_plot(x))
	}
	invisible(if (length(out) == 1L) out[[1L]] else out)
}

# the sides of the additive effects a fit carries: one for a symmetric one-mode fit, or when the other
# was fitted with its variance off
.plot_effect_sides <- function(x) {
	sym <- isTRUE(x$symmetric) && !identical(x$mode, "bipartite")
	c(
		if (!identical(x[["rvar", exact = TRUE]], FALSE)) "sender",
		if (!sym && !identical(x[["cvar", exact = TRUE]], FALSE)) "receiver"
	)
}

# the additive-effects pages of plot(), drawn: the senders and receivers side by side on one page
# (`effects`); when the effects move over the periods, the trajectories of each side on a page of
# its own (`effects`, and `effects_receiver` for the second side)
.plot_effect_pages <- function(x) {
	sides <- .plot_effect_sides(x)
	if (!length(sides)) return(list())
	if (is.null(x$a_dynamic) && is.null(x$b_dynamic)) {
		return(list(effects = .plot_object_show(ab_plot(x, effect = if (length(sides) == 2L) "both" else sides))))
	}
	out <- lapply(sides, function(s) .plot_object_show(ab_plot(x, effect = s, plot_type = "trajectory")))
	names(out) <- c("effects", "effects_receiver")[seq_along(out)]
	out
}

# the panels `which` names, by name or by number (as plot.lame() reads them)
.plot_which <- function(which, names) {
	by_name <- is.character(which) && is.null(dim(which)) && length(which) >= 1L && !anyNA(which) && all(which %in% names)
	by_number <- is.numeric(which) && !is.factor(which) && is.null(dim(which)) && length(which) >= 1L &&
		!anyNA(which) && all(which %in% seq_along(names))
	if (!by_name && !by_number) {
		.chk_fail("which", paste0("whole numbers from 1 to ", length(names), ", or ",
			paste0("{.val ", names, "}", collapse = ", ")), which, parent.frame())
	}
	if (by_number) names[sort(unique(which))] else unique(which)
}
