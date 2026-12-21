# global variables for R CMD check
if (getRversion() >= "2.15.1") {
	utils::globalVariables("lab")
}

#' Visualize goodness-of-fit statistics for AME and LAME models
#'
#' @description
#' Plots observed network statistics against their posterior predictive
#' distributions to assess model fit.
#'
#' @details
#' \strong{Overview:}
#'
#' Goodness-of-fit (GOF) assessment is crucial for network models because standard
#' residual diagnostics are often inadequate for capturing network dependencies.
#' This function implements posterior predictive checking by:
#'
#' 1. Computing key network statistics from the observed data
#' 2. Generating multiple networks from the model's posterior predictive distribution
#' 3. Computing the same statistics on simulated networks
#' 4. Visualizing the comparison to identify model inadequacies
#'
#' \strong{Network Statistics Evaluated:}
#'
#' \emph{For unipartite (square) networks:}
#' \describe{
#'   \item{\code{sd.row} (Out-degree heterogeneity)}{
#'     Standard deviation of row means. High values indicate substantial variation
#'     in how active nodes are as senders/initiators. If the model underestimates
#'     this, it may be missing important sender effects or covariates.
#'   }
#'   \item{\code{sd.col} (In-degree heterogeneity)}{
#'     Standard deviation of column means. High values indicate substantial variation
#'     in node popularity as receivers. Underestimation suggests missing receiver
#'     effects or popularity-related covariates.
#'   }
#'   \item{\code{dyad.dep} (Reciprocity/Mutuality)}{
#'     Correlation between \code{Y[i,j]} and \code{Y[j,i]}. Positive values indicate reciprocity
#'     (mutual ties are more likely). The AME model captures this through the
#'     dyadic correlation parameter rho. Poor fit here points to adjusting
#'     the dcor parameter.
#'   }
#'   \item{\code{triad.dep} (Transitivity/Clustering)}{
#'     Measures tendency for triadic closure (friend of a friend is a friend).
#'     Calculated as correlation between \code{Y[i,j]} and \code{sum(Y[i,k]*Y[k,j])/sqrt(n-2)}.
#'     AME captures this through multiplicative effects (U,V). Poor fit suggests
#'     increasing the latent dimension R.
#'   }
#' }
#'
#' \emph{For bipartite (rectangular) networks:}
#' Rows and columns are different node sets, so the panels are labelled by row
#' and column rather than by sender and receiver.
#' \describe{
#'   \item{\code{sd.row} (Row degree heterogeneity)}{
#'     Standard deviation of row means. Indicates heterogeneity in how actively
#'     the row nodes connect to the column nodes.
#'   }
#'   \item{\code{sd.col} (Column degree heterogeneity)}{
#'     Standard deviation of column means. Indicates heterogeneity in how
#'     often the column nodes are connected to by the row nodes.
#'   }
#'   \item{\code{four.cycles} (Bipartite clustering)}{
#'     Count of 4-cycles (rectangular paths A1-B1-A2-B2-A1). High values indicate
#'     that pairs of Type A nodes tend to connect to the same Type B nodes.
#'     Used for families with structural zeros, including binary outcomes.
#'     A tie is a nonzero cell; for an ordinal response, a cell above the
#'     lowest category observed in that network (period).
#'   }
#'   \item{\code{four.cycle.dep} (Weighted bipartite dependence)}{
#'     For Gaussian outcomes, averages products of centered, standardized cell
#'     values around fully observed rectangles. This measures weighted dependence;
#'     a nonzero-edge count would be fixed by the observed-cell pattern.
#'   }
#' }
#'
#' \strong{Interpretation Guide:}
#'
#' \emph{Histogram plots (static models):}
#' - Dashed black vertical line: observed statistic
#'   value (dual-encoded on colour and linetype)
#' - Grey histogram: distribution from posterior predictive simulations
#' - Good fit: dashed line falls within the bulk of the histogram
#' - Poor fit: dashed line in the tail or outside the distribution
#'
#' \emph{Common model inadequacies and solutions:}
#' \describe{
#'   \item{Observed sd.row/sd.col too high}{
#'     Model underestimates degree heterogeneity.
#'     Solutions: Add row/column covariates (Xrow, Xcol), enable random effects
#'     (rvar=TRUE, cvar=TRUE), or increase their variance.
#'   }
#'   \item{Observed dyad.dep outside distribution}{
#'     Reciprocity not captured well.
#'     Solutions: For positive reciprocity, ensure dcor=TRUE. For negative,
#'     consider transformation or different family.
#'   }
#'   \item{Observed triad.dep too high}{
#'     Clustering/transitivity underestimated.
#'     Solutions: Increase latent dimension R, add network covariates that
#'     capture homophily, or consider including community structure covariates.
#'   }
#'   \item{Multiple statistics showing poor fit}{
#'     Fundamental model misspecification.
#'     Solutions: Change family, add missing covariates, or consider
#'     different model class.
#'   }
#' }
#'
#' \strong{Mathematical Details:}
#'
#' The posterior predictive p-value for statistic s is:
#' \deqn{p = P(s(Y_{rep}) \geq s(Y_{obs}) | Y_{obs})}
#'
#' where Y_rep is drawn from the posterior predictive distribution.
#' Values near 0 or 1 indicate poor fit. The function visualizes the full
#' distribution rather than just p-values for richer diagnostics.
#'
#' \strong{Customization:}
#'
#' The function accepts custom GOF statistics through the model's custom_gof
#' argument. These are automatically included in the plot. Custom statistics
#' should capture network features important for your specific application.
#'
#' \strong{Computational Notes:}
#'
#' GOF computation involves simulating multiple networks, which can be
#' computationally intensive. The model uses the networks simulated during
#' MCMC if gof=TRUE was specified. For post-hoc GOF, use the gof() function
#' which generates new simulations.
#'
#' Good model fit is indicated when:
#' - Observed statistics fall within the central 95% of posterior predictive distributions
#' - No systematic patterns of over/underestimation across statistics
#' - Custom statistics (if provided) also show adequate fit
#' - For longitudinal models, observed trajectories track within credible bands
#'
#' @param fit An object of class "ame" or "lame" containing GOF statistics.
#'   A fit made with \code{gof = FALSE} holds no replicated statistics; the
#'   call stops and points to \code{gof(fit)}.
#' @param type Character string: "auto" (default), "static", or "longitudinal".
#'        If "auto", determined by model class. "longitudinal" needs
#'        goodness-of-fit draws indexed by period (a \code{lame()} fit) and is
#'        refused for draws without periods, such as those of an \code{ame()} fit
#'        (class \code{lame_gof_plot_type}). Its x axis is labelled by the
#'        fit's period names when the periods have them.
#' @param statistics Character vector of statistics to plot, or \code{NULL}
#'        (default) for the standard panels plus any custom GOF columns.
#'        Unipartite names: "sd.row", "sd.col", "dyad.dep", "triad.dep",
#'        "trans.dep"; bipartite names: "sd.row", "sd.col", and
#'        "four.cycle.dep" for Gaussian outcomes or "four.cycles" otherwise.
#'        The internal GOF column names reported by \code{names(fit$GOF)}
#'        ("sd.rowmean", "sd.colmean", "cycle.dep") are accepted as
#'        equivalents; custom GOF columns may also be named. An unknown name,
#'        or a statistic the fit does not hold, stops with a message that
#'        lists the statistics the fit has. A fast-route fit
#'        (\code{ame_als}) takes the same names.
#' @param credible.level Numeric between 0 and 1; credible interval level for
#'        longitudinal plots (default 0.95)
#' @param ncol Number of columns for faceted plot layout (default 2)
#' @param point.size Size of points in longitudinal plots (default 2)
#' @param line.size Width of lines in plots (default 1)
#' @param title Optional title for the plot
#' @param ... A sampler fit takes no further argument (an extra one is
#'   refused). For a fast fit (class \code{ame_als}): \code{nsim}, the number of
#'   replicated networks (default 100), and \code{seed}, an optional RNG seed;
#'   \code{statistics} selects its panels as for the other fits. Its replicates draw the
#'   estimates from the fit's approximate posterior and then the noise (see
#'   \code{\link{simulate.ame_als}}); a fit with moving terms is simulated at
#'   its estimates.
#' @return A ggplot2 object that can be further customized. A fit made with
#'   \code{gof = FALSE} holds no replicated statistics and is refused (class
#'   \code{lame_gof_plot_no_draws}), pointing to \code{gof(fit)}.
#' @author Cassy Dorff, Shahryar Minhas, Tosin Salau
#' @examples
#' \donttest{
#' # Fit an AME model
#' data(YX_nrm)
#' # chains = 1 keeps the example short; the default runs two chains and compares them
#' fit_ame <- ame(YX_nrm$Y, Xdyad = YX_nrm$X, gof = TRUE,
#'                nscan = 100, burn = 10, odens = 1, verbose = FALSE, chains = 1)
#'
#' # Basic GOF plot
#' gof_plot(fit_ame)
#'
#' # Plot only degree-related statistics
#' gof_plot(fit_ame, statistics = c("sd.row", "sd.col"))
#' }
#' @export
gof_plot <- function(
	fit,
	type = c("auto", "static", "longitudinal"),
	statistics = NULL,
	credible.level = 0.95,
	ncol = 2,
	point.size = 2,
	line.size = 1,
	title = NULL,
	...
) {
	# argument checks (R/check_args.R)
	type <- .chk_choice(type)
	.chk_strings(statistics, null_ok = TRUE)
	.chk_prob(credible.level, lower_open = TRUE, upper_open = TRUE)
	.chk_count(ncol, min = 1, null_ok = TRUE)
	.chk_number(point.size, lower = 0)
	.chk_number(line.size, lower = 0)
	.lame_require_draws(fit, "gof_plot")

	# ALS fits have no posterior-predictive GOF chain: .ae_gof_plot simulates one from the
	# approximate posterior, passing extra arguments (nsim, seed) through the dots
	if (inherits(fit, "ame_als")) {
		dots <- list(...)
		return(do.call(.ae_gof_plot, c(list(fit = fit, statistics = statistics), dots)))
	}
	.lame_refuse_dots(list(...), "gof_plot", class = "lame_plot_argument")

	if (!inherits(fit, c("ame", "lame"))) {
		.lame_abort("fit must be an object of class 'ame', 'lame', or 'ame_als'")
	}

	if (is.null(fit$GOF)) {
		.lame_abort(c(
			"This fit holds no goodness-of-fit statistics to plot.",
			"i" = "Call {.code gof(fit)} for the statistics of networks replicated from the fit, or refit with {.code gof = TRUE}."
		), class = "lame_gof_plot_no_draws", call = NULL)
	}
	# a fit made with gof = FALSE holds the observed statistics and no replicate
	if (.gof_observed_only(fit$GOF)) {
		.lame_abort(c(
			"This fit holds no replicated statistics to plot: it was fitted with {.code gof = FALSE}.",
			"i" = "Call {.code gof(fit)} for the statistics of networks replicated from the fit, or refit with {.code gof = TRUE}."
		), class = "lame_gof_plot_no_draws", call = NULL)
	}

	type <- .chk_choice(type)
	if (type == "auto") {
		type <- ifelse(inherits(fit, "lame"), "longitudinal", "static")
		# a single-period fit has no trajectory to draw
		if (type == "longitudinal" && is.list(fit$GOF) && is.matrix(fit$GOF[[1]]) &&
				nrow(fit$GOF[[1]]) == 1L) type <- "static"
	}

	is_bipartite <- .gof_is_bipartite(fit)
	G <- fit$GOF
	held <- if (is.list(G) && !is.data.frame(G)) names(G) else if (length(dim(G)) == 3L) dimnames(G)[[1]] else colnames(G)
	if (is_bipartite && identical(fit$family, "normal")) {
		if ("four.cycles" %in% statistics) .lame_abort(
			c(
				"A nonzero four-cycle count cannot assess Gaussian predictive fit.",
				"i" = "Use {.val four.cycle.dep}; recompute older stored checks with {.fn gof}."
			),
			class = "lame_gof_uninformative"
		)
		if ("four.cycles" %in% held) cli::cli_inform(c(
			"Stored nonzero four-cycle counts cannot check Gaussian predictive fit.",
			"i" = "Use {.fn gof} to recompute weighted four-cycle dependence."
		))
	}
	stat.names <- .gof_stat_table(is_bipartite, fit$family, held)
	statistics <- .gof_select_statistics(statistics, stat.names, held)

	if (type == "static") {
		p <- gof_plot_static(fit, statistics, stat.names, ncol, line.size, title)
	} else {
		p <- gof_plot_longitudinal(
			fit,
			statistics,
			stat.names,
			credible.level,
			ncol,
			point.size,
			line.size,
			title
		)
	}

	return(p)
}


# the statistics a goodness-of-fit plot can draw, by alias, with the column of the stored or computed
# statistics each reads (`held` = those columns); a column that is no standard statistic is a custom one
.gof_stat_table <- function(bipartite, family, held) {
	stat.names <- if (bipartite) {
		c("sd.row" = "sd.rowmean", "sd.col" = "sd.colmean", "four.cycles" = "four.cycles", "four.cycle.dep" = "four.cycle.dep")
	} else {
		c("sd.row" = "sd.rowmean", "sd.col" = "sd.colmean", "dyad.dep" = "dyad.dep", "triad.dep" = "cycle.dep", "trans.dep" = "trans.dep")
	}
	# a nonzero four-cycle count cannot check a Gaussian fit
	if (bipartite && identical(family, "normal")) stat.names <- stat.names[names(stat.names) != "four.cycles"]
	custom <- setdiff(held, c(unname(stat.names), "four.cycles", "n_observed"))
	for (col in custom) stat.names[col] <- col
	stat.names
}

# the statistics to draw: NULL gives every statistic of the table the fit holds; a requested name (alias
# or column) is drawn when the fit holds it, an unknown one or one this fit does not hold is refused by name
.gof_select_statistics <- function(statistics, stat.names, held) {
	has <- names(stat.names)[stat.names %in% held]
	if (is.null(statistics)) return(has)
	canonical <- names(stat.names)
	names(canonical) <- unname(stat.names)
	resolved <- ifelse(statistics %in% names(canonical), canonical[statistics], statistics)
	known <- resolved %in% names(stat.names)
	bad <- unique(statistics[!known])
	if (length(bad) > 0) {
		.lame_abort(c(
			"Unknown gof statistic{?s} in {.arg statistics}: {.val {bad}}.",
			"i" = "Statistics this fit has: {.val {has}}."
		), class = "lame_bad_argument")
	}
	missing <- unique(statistics[!resolved %in% has])
	if (length(missing) > 0) {
		.lame_abort(c(
			"This fit holds no {.val {missing}} statistic{?s}.",
			"i" = "Statistics this fit has: {.val {has}}."
		), class = "lame_bad_argument")
	}
	unique(resolved)
}

# display labels for GOF statistics
gof_stat_labels <- c(
	"sd.row" = "Sender degree heterogeneity",
	"sd.col" = "Receiver degree heterogeneity",
	"sd.rowmean" = "Sender degree heterogeneity",
	"sd.colmean" = "Receiver degree heterogeneity",
	"dyad.dep" = "Dyadic dependence",
	"triad.dep" = "Triadic dependence",
	"cycle.dep" = "Triadic dependence",
	"four.cycles" = "Four cycles",
	"four.cycle.dep" = "Weighted four-cycle dependence",
	"trans.dep" = "Transitivity"
)

# display label of a statistic name; a bipartite network has rows and columns,
# not senders and receivers
gof_label <- function(x, bipartite = FALSE) {
	labels <- gof_stat_labels
	if (isTRUE(bipartite)) {
		labels[c("sd.row", "sd.rowmean")] <- "Row degree heterogeneity"
		labels[c("sd.col", "sd.colmean")] <- "Column degree heterogeneity"
	}
	ifelse(x %in% names(labels), labels[x], x)
}

# whether the GOF panels of a fit describe a bipartite network
.gof_is_bipartite <- function(fit) {
	if (!is.null(colnames(fit$GOF))) {
		any(c("four.cycles", "four.cycle.dep") %in% colnames(fit$GOF))
	} else {
		identical(fit$mode, "bipartite")
	}
}

# standard theme for GOF plots, and for the panels of plot.lame
gof_theme <- function() {
	ggplot2::theme_bw() +
		ggplot2::theme(
			panel.border = ggplot2::element_blank(),
			plot.caption = ggplot2::element_text(hjust = 0),
			axis.ticks = ggplot2::element_blank(),
			legend.position = "top",
			strip.background = ggplot2::element_rect(fill = "black", color = "black"),
			strip.text = ggplot2::element_text(color = "white", hjust = 0, size = 9),
			panel.spacing = ggplot2::unit(0.5, "lines")
		)
}

# legend scales of a GOF plot: the replicates filled grey under `fill_label`; the observed values in
# black, dashed when they are the only line, solid against the dashed median line `median_label`;
# `lines = FALSE` for a plot that draws no line (every statistic held in a single period)
.gof_legend_scales <- function(fill_label, median_label = NULL, lines = TRUE) {
	if (!isTRUE(lines)) {
		return(list(
			ggplot2::scale_fill_manual(NULL, values = stats::setNames("grey60", fill_label)),
			ggplot2::scale_colour_manual(NULL, values = c("Observed" = "black"))
		))
	}
	if (is.null(median_label)) {
		colours <- c("Observed" = "black")
		lines <- c("Observed" = "dashed")
	} else {
		colours <- stats::setNames(c("black", "grey25"), c("Observed", median_label))
		lines <- stats::setNames(c("solid", "dashed"), c("Observed", median_label))
	}
	list(
		ggplot2::scale_fill_manual(NULL, values = stats::setNames("grey60", fill_label)),
		ggplot2::scale_colour_manual(NULL, values = colours),
		ggplot2::scale_linetype_manual(NULL, values = lines)
	)
}

# legend order of a GOF plot: the replicates first, then the lines
.gof_legend_order <- function() {
	ggplot2::guides(
		fill = ggplot2::guide_legend(order = 1),
		colour = ggplot2::guide_legend(order = 2),
		linetype = ggplot2::guide_legend(order = 2)
	)
}

# static GOF plots
gof_plot_static <- function(fit, statistics, stat.names, ncol, line.size, title) {

	gof_data <- fit$GOF

	if (is.list(gof_data) && !is.data.frame(gof_data)) {
		stat_names_full <- names(gof_data)
		n_iter <- ncol(gof_data[[1]])
		gof_matrix <- matrix(NA, n_iter, length(stat_names_full))
		colnames(gof_matrix) <- stat_names_full

		for (i in seq_along(stat_names_full)) {
			if (stat_names_full[i] %in% names(gof_data)) {
				gof_matrix[, i] <- colMeans(gof_data[[stat_names_full[i]]], na.rm = TRUE)
			}
		}
		gof_data <- gof_matrix
	}


	obs_vals <- gof_data[1, ]
	pred_vals <- gof_data[-1, , drop = FALSE]

	plot_list <- list()

	for (stat in statistics) {
		if (stat %in% names(stat.names)) {
			stat_col <- stat.names[stat]
		} else {
			stat_col <- stat
		}

		if (nrow(pred_vals) == 0) {
			cli::cli_warn("No posterior predictive samples available for GOF plots")
			next
		}

		pred_stat <- as.numeric(pred_vals[, stat_col])
		pred_stat <- pred_stat[is.finite(pred_stat)]
		if (length(pred_stat) == 0L || !is.finite(obs_vals[stat_col])) {
			next
		}

		df <- data.frame(
			value = pred_stat,
			statistic = stat,
			stringsAsFactors = FALSE
		)

		# observed value as a dashed vline with its own legend entry
		obs_df <- data.frame(value = obs_vals[stat_col], lab = "Observed")
		p_stat <- ggplot2::ggplot(df, ggplot2::aes(x = value)) +
			ggplot2::geom_histogram(
				ggplot2::aes(y = ggplot2::after_stat(density), fill = "Posterior predictive"),
				bins = 30
			) +
			ggplot2::geom_vline(
				data = obs_df,
				ggplot2::aes(xintercept = value, colour = lab, linetype = lab),
				linewidth = line.size
			) +
			.gof_legend_scales("Posterior predictive") +
			ggplot2::labs(
				x = "Statistic value",
				y = "Density",
				title = gof_label(stat, .gof_is_bipartite(fit))
			) +
			gof_theme() +
			ggplot2::theme(
				plot.title = ggplot2::element_text(size = 10, hjust = 0),
				legend.title = ggplot2::element_blank()
			) +
			.gof_legend_order()

		plot_list[[stat]] <- p_stat
	}


	if (length(plot_list) == 0L) {
		.lame_abort("No finite GOF values are available to plot.")
	} else if (length(plot_list) == 1) {
		p <- plot_list[[1]]
	} else {
		p <- patchwork::wrap_plots(plot_list, ncol = ncol)
	}

	p <- p + patchwork::plot_annotation(title = title %||% "Goodness of fit: observed vs posterior predictive")

	return(p)
}


# TRUE when a stored GOF table holds the observed statistics only: one row of a static table, one
# column of each period-by-draw matrix of a panel, one draw of a statistic x period x draw cube, or
# replicate rows, columns or draws that are all missing (a fit made with gof = FALSE)
.gof_observed_only <- function(G) {
	empty <- function(x) !length(x) || all(is.na(x))
	if (is.matrix(G) || is.data.frame(G)) return(nrow(G) <= 1L || empty(as.matrix(G)[-1L, ]))
	if (length(dim(G)) == 3L) return(dim(G)[3L] <= 1L || empty(G[, , -1L]))
	if (is.list(G) && length(G) && all(vapply(G, is.matrix, logical(1))))
		return(all(vapply(G, function(g) ncol(g) <= 1L || empty(g[, -1L]), logical(1))))
	FALSE
}

# longitudinal GOF plots
# GOF draws with no period index (an ame() fit, one network) have no longitudinal view
.gof_plot_refuse_longitudinal <- function() {
	.lame_abort(c(
		"The goodness-of-fit draws of this fit are not indexed by period, so they have no longitudinal view.",
		"i" = "Draw them with {.code gof_plot(fit, type = \"static\")}."
	), class = "lame_gof_plot_type", call = NULL)
}

gof_plot_longitudinal <- function(
	fit,
	statistics,
	stat.names,
	credible.level,
	ncol,
	point.size,
	line.size,
	title
) {

	if (!is.null(fit$GOF) && is.list(fit$GOF) && !is.data.frame(fit$GOF)) {
		# take the statistics from the GOF list itself so bipartite and custom
		# columns are included
		stat_names_full <- names(fit$GOF)

		# GOF list: rows are periods, columns are draws (first observed, rest simulated)
		if (ncol(fit$GOF[[1]]) > 1) {
			gof_data <- list()
			n_time <- nrow(fit$GOF[[1]])
			n_iter <- ncol(fit$GOF[[1]]) # observed plus simulated draws

			for (t in 1:n_time) {
				# rows are draws, columns are statistics
				gof_t <- matrix(NA, n_iter, length(stat_names_full))
				colnames(gof_t) <- stat_names_full

				for (i in seq_along(stat_names_full)) {
					if (stat_names_full[i] %in% names(fit$GOF)) {
						gof_t[, i] <- fit$GOF[[stat_names_full[i]]][t, ]
					}
				}
				gof_data[[t]] <- gof_t
			}
		} else {
			.gof_plot_refuse_longitudinal()
		}
	} else {
		.gof_plot_refuse_longitudinal()
	}


	alpha <- (1 - credible.level) / 2
	n_time <- length(gof_data)
	plot_data <- data.frame()

	for (t in 1:n_time) {
		gof_t <- gof_data[[t]]
		obs_t <- gof_t[1, ]
		pred_t <- gof_t[-1, , drop = FALSE]

		for (stat in statistics) {
			if (stat %in% names(stat.names)) {
				stat_col <- stat.names[stat]
			} else {
				stat_col <- stat
			}

			pred_stat <- as.numeric(pred_t[, stat_col])
			pred_stat <- pred_stat[is.finite(pred_stat)]
			obs_val <- as.numeric(obs_t[stat_col])
			if (length(pred_stat) == 0L || !is.finite(obs_val)) {
				next
			}

			plot_data <- rbind(
				plot_data,
				data.frame(
					time = t,
					statistic = stat,
					observed = unname(obs_val),
					median = median(pred_stat),
					lower = quantile(pred_stat, alpha, names = FALSE),
					upper = quantile(pred_stat, 1 - alpha, names = FALSE),
					stringsAsFactors = FALSE
				)
			)
		}
	}


	if (nrow(plot_data) == 0L) {
		.lame_abort("No finite GOF values are available to plot.")
	}

	plot_data$statistic <- gof_label(plot_data$statistic, .gof_is_bipartite(fit))
	series <- .gof_series_rows(plot_data)

	# observed series as a solid line with points, predictive median dashed grey,
	# interval as a grey band
	band_label <- paste0("Posterior predictive ", signif(100 * credible.level, 3), "%")
	p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = time)) +
		ggplot2::geom_ribbon(
			ggplot2::aes(
				ymin = lower,
				ymax = upper,
				fill = band_label
			),
			alpha = 0.3
		) +
		(if (nrow(series) > 0L) ggplot2::geom_line(
			ggplot2::aes(
				y = median,
				colour = "Predictive median",
				linetype = "Predictive median"
			),
			data = series,
			linewidth = line.size
		)) +
		(if (nrow(series) > 0L) ggplot2::geom_line(
			ggplot2::aes(
				y = observed,
				colour = "Observed",
				linetype = "Observed"
			),
			data = series,
			linewidth = line.size
		)) +
		.gof_single_period_layers(plot_data) +
		.lame_period_axis(plot_data$time, rownames(fit$GOF[[1]])) +
		ggplot2::geom_point(
			ggplot2::aes(y = observed, colour = "Observed"),
			size = point.size
		) +
		.gof_legend_scales(band_label, "Predictive median", lines = nrow(series) > 0L) +
		ggplot2::facet_wrap(~statistic, scales = "free_y", ncol = ncol) +
		ggplot2::labs(
			x = "Period",
			y = "Value"
		) +
		gof_theme() +
		ggplot2::theme(
			panel.spacing = ggplot2::unit(1, "lines")
		) +
		.gof_legend_order()

	if (!is.null(title)) {
		p <- p + ggplot2::ggtitle(title)
	} else {
		p <- p + ggplot2::ggtitle(sprintf(
			"Goodness of fit over time: observed vs %d%% credible intervals",
			round(credible.level * 100)
		))
	}

	return(p)
}

# a statistic held in a single period has no line over time: the lines keep the statistics of two
# or more periods, and the single period shows its interval as a bar and its median as an open point
.gof_series_rows <- function(plot_data) {
	plot_data[stats::ave(plot_data$time, plot_data$statistic, FUN = length) > 1, , drop = FALSE]
}
.gof_single_period_layers <- function(plot_data) {
	alone <- plot_data[stats::ave(plot_data$time, plot_data$statistic, FUN = length) == 1, , drop = FALSE]
	if (nrow(alone) == 0L) return(NULL)
	list(
		ggplot2::geom_linerange(
			ggplot2::aes(x = .data$time, ymin = .data$lower, ymax = .data$upper),
			data = alone,
			colour = "grey70",
			linewidth = 3,
			alpha = 0.6,
			inherit.aes = FALSE
		),
		ggplot2::geom_point(
			ggplot2::aes(x = .data$time, y = .data$median),
			data = alone,
			colour = "grey40",
			shape = 1,
			size = 2.5,
			inherit.aes = FALSE
		)
	)
}

# x axis of a figure over periods: with period names, a mark at each period drawn labelled by its
# name (labels that would overlap are skipped); without, the default marks, or the one period drawn
.lame_period_axis <- function(times, labels = NULL) {
	times <- sort(unique(times))
	if (!is.null(labels) && length(labels) >= max(times)) {
		return(ggplot2::scale_x_continuous(
			breaks = times, labels = labels[times], guide = ggplot2::guide_axis(check.overlap = TRUE)
		))
	}
	if (length(times) == 1L) ggplot2::scale_x_continuous(breaks = times)
}
