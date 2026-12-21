# plot(), confint() and update() for the package's own result objects: boot_ame, lame_multi and
# lfo_lame

# a coefficient interval plot from a frame with term, estimate, conf.low and conf.high
.coef_interval_plot <- function(tdf, title, y_lab = "Coefficient") {
	drawn <- .coef_plot_rows(tdf)
	tdf <- drawn$td
	tdf$significance <- .coef_significance(tdf$estimate, tdf$conf.low, tdf$conf.high)
	ggplot2::ggplot(
		tdf,
		ggplot2::aes(
			x = stats::reorder(.data$term, .data$estimate),
			y = .data$estimate
		)
	) +
		ggplot2::geom_pointrange(ggplot2::aes(
			ymin = .data$conf.low,
			ymax = .data$conf.high,
			colour = .data$significance
		)) +
		ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
		ggplot2::scale_colour_manual(name = NULL, values = .coef_colours) +
		ggplot2::coord_flip() +
		ggplot2::labs(x = NULL, y = y_lab, title = title, caption = drawn$caption) +
		.plot_base_theme()
}

# a frame of estimates and equal-tailed intervals from a draws matrix (draws x terms)
.coef_draws_frame <- function(B, level) {
	probs <- c((1 - level) / 2, 1 - (1 - level) / 2)
	q <- apply(B, 2L, stats::quantile, probs = probs, names = FALSE, na.rm = TRUE)
	data.frame(
		term = colnames(B),
		estimate = colMeans(B, na.rm = TRUE),
		conf.low = q[1L, ],
		conf.high = q[2L, ],
		stringsAsFactors = FALSE,
		row.names = NULL
	)
}

# an argument a method does not take (given through `...`) is refused, never ignored: class
# "lame_unused_argument", with `class` before it (a plot method's "lame_plot_argument"). The refusal
# lists what the method does take: its own formals (read from the calling function, past the object it
# is called on) and the names in `allowed` that it reads from `...`
.lame_refuse_dots <- function(dots, fn, allowed = character(0), class = NULL) {
	nms <- names(dots) %||% rep("", length(dots))
	bad <- setdiff(nms, allowed)
	if (!length(bad)) return(invisible())
	bad[!nzchar(bad)] <- "(unnamed)"
	caller <- sys.function(sys.parent())
	takes <- names(formals(caller))
	takes <- unique(c(setdiff(takes[-1L], "..."), allowed))
	.lame_abort(c(
		"{.fn {fn}} does not take {.arg {bad}}.",
		"i" = if (!length(takes)) {
			"For this object it takes no further argument."
		} else if (length(takes) > 12L) {
			"See its help page for the arguments it takes."
		} else "For this object it takes {.arg {takes}}."
	), class = c(class, "lame_unused_argument"))
}

# a plot of a result object prints in an interactive session and is returned invisibly
.plot_object_show <- function(p) {
	# the pages of trace_plot() (a plain list of figures) one after another, under the asking of the caller
	if (is.list(p) && !is.object(p)) for (pg in p) print(pg) else print(p)
	# (a page list of trace_plot(), class lame_figure_pages, prints its pages itself)
	invisible(p)
}

#' Plot the coefficients of a bootstrap of a fast fit
#'
#' Draws the estimate and bootstrap interval of every coefficient of an
#' \code{\link{ame_als_bootstrap}} result, as \code{tidy()} reports them; a
#' coefficient the bootstrap withholds is left out and named in a caption.
#'
#' @param x A \code{boot_ame} object.
#' @param level Interval level (default \code{0.95}).
#' @param ... Not used; any argument is refused (class
#'   \code{lame_plot_argument}).
#' @param object A \code{boot_ame} object, for \code{autoplot()}.
#' @return \code{plot()}: the \code{ggplot} object, invisibly; the plot is
#'   printed. \code{autoplot()}: the same \code{ggplot} object.
#' @export
plot.boot_ame <- function(x, level = 0.95, ...) .plot_object_show(autoplot.boot_ame(x, level = level, ...))

#' @rdname plot.boot_ame
#' @method autoplot boot_ame
#' @exportS3Method ggplot2::autoplot
autoplot.boot_ame <- function(object, level = 0.95, ...) {
	.lame_refuse_dots(list(...), "plot", "level", class = "lame_plot_argument")
	.chk_prob(level, lower_open = TRUE, upper_open = TRUE)
	.coef_interval_plot(
		tidy.boot_ame(object, conf.level = level),
		"Bootstrap of the fast fit: coefficients"
	)
}

# the joint draws of a multi-panel fit as a draws x terms matrix (term[t] for coefficient paths)
.lame_multi_draws <- function(x) {
	B <- x$BETA_joint
	if (is.null(B) || length(dim(B)) < 2L || dim(B)[2L] == 0L) {
		.lame_abort(c(
			"This multi-panel fit has no shared coefficient.",
			"i" = "Use {.code plot(x$fits[[k]])} for panel {.var k}."
		), class = "lame_no_coefficients", call = NULL)
	}
	# no panel entered the pool (each stored fewer than two draws): nothing to summarise
	if (dim(B)[1L] == 0L || (is.logical(x$pooled) && !any(x$pooled))) {
		.lame_abort(c(
			"No panel of this multi-panel fit stored two draws, so it has no shared coefficients.",
			"i" = "The panel fits are in {.code x$fits}; continue their chains with {.fn lame_resume}, or call {.fn lame_multi} again with a larger {.arg max_seconds}."
		), class = c("lame_multi_not_pooled", "lame_no_coefficients"), call = NULL)
	}
	# the coefficient names, from the panel fits when the joint draws carry none
	B1 <- x$fits[[1L]]$BETA
	if (is.null(dimnames(B)) && !is.null(dimnames(B1)) && length(dim(B1)) == length(dim(B)) &&
			all(dim(B1)[-1L] == dim(B)[-1L])) {
		dimnames(B) <- c(list(NULL), dimnames(B1)[-1L])
	}
	if (length(dim(B)) == 3L) {
		nms <- .lame_beta_dim_names(B)
		B <- .lame_beta_wide(B, dimnames = list(NULL, .lame_beta_wide_names(nms$p, nms$t)))
	}
	if (is.null(colnames(B))) colnames(B) <- paste0("v", seq_len(ncol(B)))
	# a coefficient a panel fit withholds (the intercept of a sparse binary panel) is withheld here too
	hide <- unique(unlist(lapply(x$fits, function(f) .lame_coef_withheld(f, sub("\\[.*$", "", colnames(B))))))
	B[, sub("\\[.*$", "", colnames(B)) %in% hide] <- NA_real_
	B
}

# the columns of a draws x terms matrix that confint() is asked for: all of them when parm is
# missing or NULL, none for an empty selection, else the named or numbered columns (anything else is
# refused, class lame_confint_parm)
.lame_draw_columns <- function(B, parm) {
	# an empty selection gives no rows
	if (!missing(parm) && (is.character(parm) || is.numeric(parm)) && !length(parm)) B <- B[, 0L, drop = FALSE]
	if (!missing(parm) && length(parm)) {
		ok <- (is.character(parm) && !anyNA(parm) && all(parm %in% colnames(B))) ||
			(is.numeric(parm) && all(is.finite(parm)) && all(parm == floor(parm) & parm >= 1 & parm <= ncol(B)))
		if (!ok) {
			.lame_abort(c(
				"{.arg parm} must name coefficients of the fit or give their positions.",
				"i" = "Its coefficients are {.val {colnames(B)}}."
			), class = "lame_confint_parm", call = NULL)
		}
		B <- B[, parm, drop = FALSE]
	}
	B
}

#' Methods for multi-panel fits
#'
#' \code{plot()} draws the shared coefficients of a \code{\link{lame_multi}}
#' fit with their intervals; \code{confint()} gives those intervals, from the
#' joint draws (\code{x$BETA_joint}); \code{update()} refits with changed
#' arguments where \code{update()} is called, taking what that frame does not
#' hold from the arguments the fit was given (\code{x$call_values}); a
#' coefficient a panel fit withholds is \code{NA} in \code{confint()} and left
#' out of \code{plot()}. The joint draws follow \code{seed}. The panel fits
#' are \code{x$fits}, each with the methods of a \code{lame()} fit.
#' \code{coef()}, \code{vcov()}, \code{summary()}, \code{tidy()} and
#' \code{glance()} give the shared coefficients from the same draws. What
#' belongs to one panel (\code{fitted()}, \code{residuals()},
#' \code{predict()}, \code{simulate()}, \code{latent_positions()},
#' \code{gof()}, \code{logLik()}, \code{nobs()}) is refused with class
#' \code{lame_multi_per_panel} and asked of a panel's fit.
#'
#' @param x,object A \code{lame_multi} fit.
#' @param level Interval level (default \code{0.95}).
#' @param parm Optional coefficient names or positions (\code{term[t]} names on
#'   a fit with coefficient paths).
#' @param ... For \code{update()}, the arguments to change; otherwise not used.
#' @param evaluate For \code{update()}: \code{FALSE} returns the call.
#' @return \code{plot()}: the \code{ggplot} object, invisibly (the plot is
#'   printed). \code{confint()}: a matrix with one row per coefficient and the
#'   lower and upper limits. \code{update()}: the refitted \code{lame_multi}
#'   fit, or its call. A fit made before the call was kept with the fit has
#'   none to update and is refused (class \code{lame_no_method}).
#' @name lame_multi_methods
NULL

#' @rdname lame_multi_methods
#' @export
plot.lame_multi <- function(x, level = 0.95, ...) .plot_object_show(autoplot.lame_multi(x, level = level, ...))

#' @rdname lame_multi_methods
#' @method autoplot lame_multi
#' @exportS3Method ggplot2::autoplot
autoplot.lame_multi <- function(object, level = 0.95, ...) {
	.lame_refuse_dots(list(...), "plot", "level", class = "lame_plot_argument")
	.chk_prob(level, lower_open = TRUE, upper_open = TRUE)
	.coef_interval_plot(
		.coef_draws_frame(.lame_multi_draws(object), level),
		paste0("Multi-panel fit (K = ", object$K, "): shared coefficients")
	)
}

#' @rdname lame_multi_methods
#' @export
confint.lame_multi <- function(object, parm, level = 0.95, ...) {
	.lame_refuse_dots(list(...), "confint")
	.chk_prob(level, lower_open = TRUE, upper_open = TRUE)
	B <- .lame_multi_draws(object)
	B <- .lame_draw_columns(B, parm)
	probs <- c((1 - level) / 2, 1 - (1 - level) / 2)
	out <- if (ncol(B)) t(apply(B, 2L, stats::quantile, probs = probs, names = FALSE, na.rm = TRUE)) else
		matrix(numeric(0), 0L, 2L)
	if (ncol(B) == 1L && nrow(out) != 1L) out <- t(out)
	dimnames(out) <- list(colnames(B), paste0(format(100 * probs, trim = TRUE), "%"))
	out
}

# the table of the shared coefficients: posterior mean, sd and interval of the joint draws
.lame_multi_table <- function(object, level = 0.95) {
	B <- .lame_multi_draws(object)
	ci <- confint.lame_multi(object, level = level)
	tab <- cbind(Estimate = colMeans(B, na.rm = TRUE), StdError = apply(B, 2L, stats::sd, na.rm = TRUE), CI_lower = ci[, 1L], CI_upper = ci[, 2L])
	rownames(tab) <- colnames(B)
	tab
}

#' @rdname lame_multi_methods
#' @export
coef.lame_multi <- function(object, ...) {
	.lame_refuse_dots(list(...), "coef")
	.lame_multi_table(object)[, "Estimate"]
}

#' @rdname lame_multi_methods
#' @export
vcov.lame_multi <- function(object, ...) {
	.lame_refuse_dots(list(...), "vcov")
	stats::cov(.lame_multi_draws(object), use = "pairwise.complete.obs")
}

#' @rdname lame_multi_methods
#' @method summary lame_multi
#' @export
summary.lame_multi <- function(object, level = 0.95, digits = NULL, ...) {
	.lame_refuse_dots(list(...), "summary")
	.chk_prob(level, lower_open = TRUE, upper_open = TRUE)
	.lame_summary_digits(structure(
		list(call = object$call, K = object$K, level = level, coefficients = .lame_multi_table(object, level),
			var_shrinkage = object$var_shrinkage),
		class = "summary.lame_multi"
	), digits)
}

#' @rdname lame_multi_methods
#' @param digits For a summary and its print: the number of decimals shown.
#' @method print summary.lame_multi
#' @export
print.summary.lame_multi <- function(x, digits = attr(x, "digits") %||% 3, ...) {
	.lame_refuse_dots(list(...), "print")
	.chk_digits(digits)
	.lame_cli_stdout({
		cli::cli_h2("Multi-panel lame fit (K = {.val {x$K}}): shared coefficients")
		cli::cli_verbatim(utils::capture.output(print(round(x$coefficients, digits))))
		cli::cli_text(cli::col_grey("Posterior mean, sd and {format(100 * x$level)}% interval of the joint draws; each panel's fit is in {.code fit$fits}."))
	})
	invisible(x)
}

#' @rdname lame_multi_methods
#' @param conf.int,conf.level For \code{tidy()}: whether to add the interval
#'   columns, and their level.
#' @export
#' @exportS3Method generics::tidy
tidy.lame_multi <- function(x, conf.int = TRUE, conf.level = 0.95, ...) {
	.lame_refuse_dots(list(...), "tidy")
	.lame_tidy_frame(function(level) .lame_multi_table(x, level)[, c("Estimate", "StdError", "CI_lower", "CI_upper"), drop = FALSE],
		conf.int, conf.level)
}

# the tidy() table of an object that reports coefficients with an interval: `table(level)` gives one row
# per term, named, with the estimate, its standard error and the two bounds at that level
.lame_tidy_frame <- function(table, conf.int, conf.level) {
	.chk_flag(conf.int)
	.chk_prob(conf.level, lower_open = TRUE, upper_open = TRUE)
	tab <- table(conf.level)
	out <- data.frame(term = rownames(tab), estimate = unname(tab[, 1L]), std.error = unname(tab[, 2L]), stringsAsFactors = FALSE)
	if (isTRUE(conf.int)) {
		out$conf.low <- unname(tab[, 3L])
		out$conf.high <- unname(tab[, 4L])
	}
	out
}

#' @rdname lame_multi_methods
#' @export
#' @exportS3Method generics::glance
glance.lame_multi <- function(x, ...) {
	.lame_refuse_dots(list(...), "glance")
	B <- .lame_multi_draws(x)
	data.frame(panels = x$K, coefficients = ncol(B), draws = nrow(B), var_shrinkage = x$var_shrinkage)
}

# what belongs to one panel: a multi-panel fit holds one fit per panel and has no fitted network of its own
.lame_multi_per_panel <- function(fn) {
	.lame_abort(
		c(
			"{.fn {fn}} works on the fit of one panel; a multi-panel fit holds one fit per panel.",
			"i" = "Call it on a panel, as in {.code {fn}(fit$fits[[1]])}. {.fn coef}, {.fn confint}, {.fn vcov}, {.fn summary} and {.fn plot} give the shared coefficients."
		),
		class = "lame_multi_per_panel",
		call = NULL
	)
}

#' @rdname lame_multi_methods
#' @export
fitted.lame_multi <- function(object, ...) .lame_multi_per_panel("fitted")

#' @rdname lame_multi_methods
#' @export
residuals.lame_multi <- function(object, ...) .lame_multi_per_panel("residuals")

#' @rdname lame_multi_methods
#' @export
predict.lame_multi <- function(object, ...) .lame_multi_per_panel("predict")

#' @rdname lame_multi_methods
#' @param nsim,seed Not used: \code{simulate()} works on one panel's fit.
#' @export
simulate.lame_multi <- function(object, nsim = 1, seed = NULL, ...) .lame_multi_per_panel("simulate")

#' @rdname lame_multi_methods
#' @export
latent_positions.lame_multi <- function(object, ...) .lame_multi_per_panel("latent_positions")

#' @rdname lame_multi_methods
#' @export
logLik.lame_multi <- function(object, ...) .lame_multi_per_panel("logLik")

#' @rdname lame_multi_methods
#' @export
nobs.lame_multi <- function(object, ...) .lame_multi_per_panel("nobs")

#' @rdname lame_multi_methods
#' @method update lame_multi
#' @export
update.lame_multi <- function(object, ..., evaluate = TRUE) {
	.lame_update_kept(object, match.call(expand.dots = FALSE)$..., evaluate, parent.frame(), "lame_multi")
}

# update() of a result that keeps its call and the arguments it was given: the call with the changes,
# evaluated where update() is called; what that frame does not hold comes from object$call_values
.lame_update_kept <- function(object, extras, evaluate, env, fn) {
	.chk_flag(evaluate)
	cl <- object[["call", exact = TRUE]]
	if (!is.call(cl)) {
		.lame_abort(c(
			"This fit keeps no call to update.",
			"i" = "Call {.fn {fn}} again with the changed arguments."
		), class = "lame_no_method", call = NULL)
	}
	cl <- .lame_update_args(cl, extras)
	.lame_update_unknown(cl, names(extras))
	if (!isTRUE(evaluate)) return(cl)
	setup <- .fit_saved_values_env(object, cl, names(extras), env)
	# the refit writes its likelihood chunks beside those of the fit it is made from, never over them
	beside <- .lame_update_beside(object, setup$cl, names(extras), setup$envir)
	if (!is.null(beside)) setup$cl["log_lik_path"] <- list(beside)
	.lame_update_eval(setup$cl, setup$envir)
}

#' Plot leave-future-out scores
#'
#' Draws the expected log predictive density of each period that
#' \code{\link{lfo}} forecast, one point per period, labelled by the
#' period's name in the fit (its number when the periods have none).
#'
#' @param x,object An \code{lfo_lame} result.
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#' @return \code{plot()}: the \code{ggplot} object, invisibly; the plot is
#'   printed. \code{autoplot()}: the same \code{ggplot} object.
#' @export
plot.lfo_lame <- function(x, ...) .plot_object_show(autoplot.lfo_lame(x, ...))

#' @rdname plot.lfo_lame
#' @method autoplot lfo_lame
#' @exportS3Method ggplot2::autoplot
autoplot.lfo_lame <- function(object, ...) {
	.lame_refuse_dots(list(...), "plot", class = "lame_plot_argument")
	x <- object
	pp <- x$per_period
	if (!is.data.frame(pp) || !nrow(pp)) {
		.lame_abort("This leave-future-out result holds no period to plot.", class = "lame_no_method", call = NULL)
	}
	# the axis shows the period names (the number in a result made before the names were kept)
	lab <- as.character(if (is.null(pp[["name"]])) pp$period else pp[["name"]])
	pp$label <- factor(lab, levels = unique(lab))
	# one forecast period is a point; several are joined in their order
	p <- ggplot2::ggplot(pp, ggplot2::aes(x = .data$label, y = .data$elpd, group = 1)) +
		(if (nrow(pp) > 1L) ggplot2::geom_line(colour = "grey60")) +
		ggplot2::geom_point() +
		ggplot2::labs(
			x = "Forecast period", y = "Expected log predictive density",
			title = "Leave-future-out scores",
			caption = paste0("Total elpd: ", format(round(x$elpd_lfo, 2), nsmall = 2), ".")
		) +
		ggplot2::theme_bw() +
		ggplot2::theme(
			panel.border = ggplot2::element_blank(),
			plot.caption = ggplot2::element_text(hjust = 0),
			axis.ticks = ggplot2::element_blank()
		)
	p
}
