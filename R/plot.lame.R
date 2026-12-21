#' Plot diagnostics for a LAME model fit
#'
#' Draws the diagnostic figures of a LAME (Longitudinal Additive and
#' Multiplicative Effects) fit: the chains and posterior densities, the
#' goodness-of-fit checks over time, and the additive effects and latent
#' positions.
#'
#' @details
#' Each panel is the figure of the function that draws it alone, on a page of
#' its own:
#' \describe{
#'   \item{trace and density}{\code{\link{trace_plot}}: the chain of every
#'         coefficient and variance component, one line per chain, above its
#'         posterior density; nine parameters to a page}
#'   \item{gof}{\code{\link{gof_plot}}: observed network statistics against
#'         those of networks replicated from the fit, period by period}
#'   \item{effects}{\code{\link{ab_plot}} of the additive effects: the
#'         sender and receiver (two-mode: row and column) effects side by
#'         side, or, when the effects move over the periods
#'         (\code{dynamic_ab}), the trajectories of each side on a page of
#'         its own; and, for a fit with latent positions,
#'         \code{\link{uv_plot}}, which says the period it shows when the
#'         positions move}
#' }
#'
#' A panel the fit cannot supply is left out with a message that says why:
#' the goodness-of-fit panel when no posterior-predictive draws were stored
#' (\code{gof = FALSE}), the additive effects when both margins are switched
#' off, the positions when the rank is zero. For another view of a panel
#' (one period, a trajectory, chosen parameters) call its function.
#'
#' @param x an object of class "lame" from fitting a LAME model
#' @param which the panels to draw, by number or by name:
#'        1 or "trace" and 2 or "density" (one figure, drawn once),
#'        3 or "gof", 4 or "effects". Default \code{c(1, 2, 3, 4)}: all of them.
#' @param ask logical; if TRUE, the user is asked before each new page (the
#'   trace pages included)
#' @param ... not used; any argument is refused (class \code{lame_plot_argument})
#' @return The ggplot2 object drawn (invisibly), or a list of them when several
#'   panels are drawn; \code{NULL} when the fit can supply none of the panels
#'   asked for.
#' @author Cassy Dorff, Shahryar Minhas, Tosin Salau
#' @seealso \code{\link{lame}}, \code{\link{trace_plot}}, \code{\link{gof_plot}},
#'          \code{\link{ab_plot}}, \code{\link{uv_plot}}
#' @examples
#' \donttest{
#' # Create simple longitudinal network data
#' set.seed(6886)
#' n <- 10
#' nms <- paste0("n", 1:n)
#' Y_list <- list(
#'   matrix(rnorm(n * n), n, n, dimnames = list(nms, nms)),
#'   matrix(rnorm(n * n), n, n, dimnames = list(nms, nms))
#' )
#' diag(Y_list[[1]]) <- diag(Y_list[[2]]) <- NA
#' # chains = 1 keeps the example short; the default runs two chains and compares them
#' fit <- lame(Y_list, family = "normal",
#'             nscan = 50, burn = 10, odens = 1, verbose = FALSE, plot = FALSE, chains = 1)
#'
#' # every panel, one page each
#' plot(fit)
#' # one panel
#' plot(fit, which = "trace")
#' }
#' @method plot lame
#' @export
plot.lame <- function(x, which = c(1, 2, 3, 4), ask = FALSE, ...) {
	panels <- .plot_which(which, c("trace", "density", "gof", "effects"))
	.chk_flag(ask)
	.lame_refuse_dots(list(...), "plot", c("which", "ask"), class = "lame_plot_argument")
	.lame_require_draws(x, "plot")
	if (ask) {
		oask <- grDevices::devAskNewPage(TRUE)
		on.exit(grDevices::devAskNewPage(oask), add = TRUE)
	}
	# each panel is the figure of its own function (as plot.ame() draws them): one line per chain in the
	# traces, the period a moving effect or position is shown at named by the function that draws it
	out <- list()
	if (any(panels %in% c("trace", "density"))) {
		p <- tryCatch(trace_plot(x), lame_no_trace = function(e) NULL)
		if (is.null(p)) {
			cli::cli_inform("No coefficient and no variance component to trace; the trace panel is skipped.")
		} else {
			out$trace <- .plot_object_show(p)
		}
	}
	if ("gof" %in% panels) {
		p <- tryCatch(gof_plot(x), lame_gof_plot_no_draws = function(e) NULL)
		if (is.null(p)) {
			cli::cli_inform("No usable posterior-predictive GOF draws (none stored, or too few finite replicates); the GOF panel is skipped.")
		} else {
			out$gof <- .plot_object_show(p)
		}
	}
	if ("effects" %in% panels) {
		if (.fit_has_additive(x)) {
			out <- c(out, .plot_effect_pages(x))
		} else {
			cli::cli_inform("No additive effects available to plot")
		}
		if (.fit_has_positions(x)) {
			out$positions <- .plot_object_show(uv_plot(x))
		} else {
			cli::cli_inform("No multiplicative effects to plot (R = 0)")
		}
	}
	if (!length(out)) {
		cli::cli_inform("No plots generated - the fit can supply none of the panels asked for")
		return(invisible(NULL))
	}
	invisible(if (length(out) == 1L) out[[1L]] else out)
}
