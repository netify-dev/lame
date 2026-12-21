#' MCMC trace plots and density plots for AME/LAME model parameters
#'
#' Creates diagnostic plots for Markov Chain Monte Carlo (MCMC) samples from
#' AME or LAME models. Displays trace plots to assess convergence and mixing,
#' alongside density plots to visualize posterior distributions.
#'
#' @details
#' This function produces two types of diagnostic plots:
#' \describe{
#'   \item{Trace plots}{Show the evolution of parameter values across MCMC
#'         iterations. Good mixing is indicated by rapid exploration of the
#'         parameter space with no trends or stuck periods.}
#'   \item{Density plots}{Show the posterior distribution of parameters.
#'         Multiple modes may indicate identification issues or convergence problems.}
#' }
#'
#' The plots help diagnose:
#' - Convergence: Has the chain reached the stationary distribution?
#' - Mixing: Is the chain exploring the parameter space efficiently?
#' - Autocorrelation: Are successive samples highly correlated?
#'
#' Parameters displayed include:
#' - Regression coefficients (beta)
#' - Variance components (va, vb, cab, rho, ve)
#' - Dynamic hyperparameters, when the fit has them: the persistence and
#'   innovation of the actor effects (\code{rho_ab}, \code{sigma_ab}) and of
#'   the latent positions (\code{rho_uv}, \code{sigma_uv}), the reset rate of
#'   snap positions (\code{pi_snap}), the per-group persistence and innovation
#'   of dynamic coefficients (\code{rho_beta}, \code{sigma_beta}), the
#'   long-run mean of each AR(1) coefficient path (\code{mu_beta}) and the
#'   per-period dyadic correlation and error variance of \code{dynamic_rho} fits
#'
#' A quantity the model fixes draws no panel: the error variance of the
#' binary and ordinal families (fixed at 1), the dyadic correlation
#' and sender-receiver covariance of bipartite fits, the dyadic correlation of
#' a fit with \code{dcor = FALSE}, the variances of additive effects the fit
#' was made without (\code{rvar}, \code{cvar} or \code{nvar = FALSE}) and the
#' receiver terms of a symmetric fit.
#' Such a quantity is left out only when its draws are constant, so a stuck
#' chain on an estimated quantity always shows. A quantity that
#' \code{summary()} reports as not estimated (for example the effect
#' variances of a sparse panel) is left out as well, with a message naming it.
#' A fit that estimates nothing of what \code{params} asks for stops and says
#' so (class \code{lame_no_trace} when it has neither a coefficient nor a
#' variance component).
#'
#' For a fit with several chains, \code{burn.in} and \code{thin} apply within
#' each chain.
#'
#' A quantity with one value per period (a coefficient under
#' \code{dynamic_beta}, including the intercept path of a \code{dynamic_ab}
#' fit, and the per-period dyadic correlation and error variance of a
#' \code{dynamic_rho} fit)
#' draws one panel, named \code{"<name> by period"}, holding the traces and
#' densities of every period, each labelled with its period at the right of
#' the trace and above the peak of the density. A single period is selected
#' with \code{include}, e.g. \code{include = "intercept[t3]"}. A coefficient
#' that a \code{dynamic_beta} fit holds static draws one panel, as in a
#' static fit.
#'
#' @param fit An object of class "ame" or "lame" containing MCMC samples
#' @param params Character vector specifying which parameters to plot:
#'        "beta" for regression coefficients, "variance" for variance components,
#'        "dynamic" for the dynamic hyperparameters, or "all" (default) for all three.
#'        A selection the fit has nothing for (\code{"beta"} on a fit with no
#'        regression coefficient) stops and names the selection to use instead.
#' @param include Character vector of specific parameter names to include.
#'        Raw names ("va", "ve", "rho", "rho_uv", "sigma_ab", ...) and their
#'        display labels ("Error variance", "Position persistence (rho_uv)", ...)
#'        are both accepted; display labels match regardless of case.
#'        For dynamic_beta fits, per-period traces are named like
#'        \code{"x_dyad[t1]"}; supplying the base name (e.g. \code{"x_dyad"})
#'        selects all of its periods
#' @param exclude Character vector of specific parameter names to exclude.
#'        Base names match all per-period traces, as with \code{include}
#' @param ncol Number of columns for plot layout (default 3)
#' @param nrow Number of rows for plot layout (default NULL, determined automatically).
#'        When \code{nrow * ncol} is less than the number of panels, the
#'        layout takes as many columns as the panels need.
#' @param burn.in Number of initial iterations of each chain to exclude as
#'        burn-in (default 0, assumes burn-in already removed)
#' @param thin Thinning interval for display, within each chain (default 1, no thinning)
#' @param title Optional title for the plot
#' @return A ggplot2 object that can be further customized: the traces above
#'   their posterior densities. A selection of more than nine parameters is
#'   drawn nine to a page: the result is then a list of such figures, one per
#'   page (class \code{"lame_figure_pages"}), which \code{print()} draws in
#'   turn; \code{+} and \code{&} act on every page as on one figure, a part of
#'   the list (\code{pages[1:2]}) is again such a list, and \code{ggsave()} of the
#'   list draws every page (a pdf holds them all).
#' @author Cassy Dorff, Shahryar Minhas, Tosin Salau
#' @examples
#' \donttest{
#' # Fit an AME model
#' data(YX_nrm)
#' # chains = 1 keeps the example short; the default runs two chains and compares them
#' fit <- ame(YX_nrm$Y, Xdyad = YX_nrm$X,
#'            nscan = 50, burn = 10, odens = 1, verbose = FALSE, chains = 1)
#'
#' # Basic trace plots for all parameters
#' trace_plot(fit)
#'
#' # Only regression coefficients
#' trace_plot(fit, params = "beta")
#'
#' # Only variance components
#' trace_plot(fit, params = "variance")
#'
#' # The persistence and innovation of dynamic actor effects
#' Y <- lapply(1:3, function(t) YX_nrm$Y[1:20, 1:20])
#' fit_dyn <- lame(Y, R = 0, dynamic_ab = TRUE, nscan = 100, burn = 20, odens = 2,
#'                 verbose = FALSE, chains = 1)
#' trace_plot(fit_dyn, params = "dynamic")
#' }
#' @export
#' @importFrom stats ave
trace_plot <- function(
	fit,
	params = c("all", "beta", "variance", "dynamic"),
	include = NULL,
	exclude = NULL,
	ncol = 3,
	nrow = NULL,
	burn.in = 0,
	thin = 1,
	title = NULL
) {
	# argument checks (R/check_args.R)
	params <- .chk_choice(params)
	.chk_strings(include, null_ok = TRUE)
	.chk_strings(exclude, null_ok = TRUE, min_len = 0L)
	# an empty selection excludes nothing
	if (length(exclude) == 0L) exclude <- NULL
	.chk_count(ncol, min = 1, null_ok = TRUE)
	.chk_count(nrow, min = 1, null_ok = TRUE)
	.chk_count(burn.in)
	.chk_count(thin, min = 1)
	.chk_string(title, null_ok = TRUE, nonempty = FALSE)
	.refuse_fast_fit(fit, "trace_plot", "Use {.fn plot} for the convergence path of a fast fit and {.fn summary} for its estimates.")
	.lame_require_draws(fit, "trace_plot")

	if (!inherits(fit, c("ame", "lame"))) {
		.lame_abort("fit must be an object of class 'ame' or 'lame'")
	}

	params <- .chk_choice(params)
	draws <- .trace_plot_draws(fit, params, burn.in, thin)
	plot_data <- draws$plot_data
	has_chains <- draws$has_chains
	all_labels <- draws$all_labels
	beta_names <- draws$beta_names
	left_out <- draws$left_out

	if (length(left_out)) {
		cli::cli_inform(c("i" = "Not drawn: {.val {unique(left_out)}}, which {.fn summary} reports as not estimated."))
	}


	# display labels
	if (nrow(plot_data) > 0L) {
		plot_data$parameter <- ifelse(
			plot_data$parameter %in% names(all_labels),
			all_labels[plot_data$parameter],
			plot_data$parameter
		)
	}

	# include / exclude match the panel, the trace name or its base name without a
	# trailing '[..]' suffix (so "x_dyad" selects every period), and accept raw names
	# ("ve", "rho_uv") or display labels in any case
	.map_filter <- function(x) {
		hit <- x %in% names(all_labels)
		x[hit] <- all_labels[x[hit]]
		lab_hit <- match(tolower(x), tolower(all_labels))
		x[!is.na(lab_hit)] <- all_labels[lab_hit[!is.na(lab_hit)]]
		x
	}
	include <- if (!is.null(include)) .map_filter(include) else include
	exclude <- if (!is.null(exclude)) .map_filter(exclude) else exclude
	base_name <- sub("\\[[^]]*\\]$", "", plot_data$series)
	if (!is.null(include)) {
		keep <- plot_data$parameter %in% include | plot_data$series %in% include | base_name %in% include
		plot_data <- plot_data[keep, ]
		base_name <- base_name[keep]
	}
	if (!is.null(exclude)) {
		keep <- !(plot_data$parameter %in% exclude | plot_data$series %in% exclude | base_name %in% exclude)
		plot_data <- plot_data[keep, ]
	}

	if (nrow(plot_data) == 0) {
		# what a fit without the traces asked for says; the coefficients of a fit that has none and the dynamic
		# panel say it whatever was filtered, the others when nothing was filtered
		no_trace <- list(
			beta = c(
				if (length(beta_names)) "This fit estimates no regression coefficient to trace." else "This fit has no regression coefficients to trace.",
				"i" = "Use {.code params = \"variance\"} for the variance components."
			),
			dynamic = c(
				"This fit has no dynamic hyperparameters to trace.",
				"i" = "Use {.code params = \"all\"} for the coefficients and variance components."
			),
			variance = c(
				"This fit estimates no variance component to trace.",
				"i" = "Use {.code params = \"beta\"} for the coefficients."
			),
			all = c(
				"This fit estimates no coefficient and no variance component to trace.",
				"i" = "Its other panels are drawn by {.code plot(fit, which = \"effects\")} and {.code plot(fit, which = \"gof\")}."
			)
		)
		named <- identical(params, "dynamic") || (identical(params, "beta") && !length(beta_names)) ||
			(is.null(include) && is.null(exclude))
		if (named && params %in% names(no_trace)) {
			.lame_abort(no_trace[[params]], call = NULL, class = if (identical(params, "all")) "lame_no_trace")
		}
		.lame_abort(c(
			"No parameter is left to plot after {.arg include} and {.arg exclude}.",
			"i" = "Name parameters as {.fn summary} labels them, or leave {.arg include} and {.arg exclude} unset."
		), call = NULL, class = "lame_bad_argument")
	}


	# at most nine panels on a page: a fit with more traces gives one page for each nine, in order
	panels <- unique(as.character(plot_data$parameter))
	if (length(panels) <= .trace_page_panels) {
		return(.trace_plot_figure(plot_data, has_chains, ncol, nrow, title))
	}
	page_of <- ceiling(match(as.character(plot_data$parameter), panels) / .trace_page_panels)
	n_pages <- max(page_of)
	pages <- lapply(seq_len(n_pages), function(k) {
		.trace_plot_figure(plot_data[page_of == k, , drop = FALSE], has_chains, ncol, nrow,
			paste0(title %||% .trace_default_title, " (page ", k, " of ", n_pages, ")"))
	})
	structure(pages, class = "lame_figure_pages")
}

# the pages of a figure drawn nine panels to a page (trace_plot()): a list of ggplot figures that prints each
# page in turn and takes `+` (a theme, labels, a scale) on every page, as one figure does
#' @exportS3Method print lame_figure_pages
print.lame_figure_pages <- function(x, ...) {
	for (pg in unclass(x)) print(pg, ...)
	invisible(x)
}

#' @exportS3Method plot lame_figure_pages
plot.lame_figure_pages <- function(x, ...) print.lame_figure_pages(x, ...)

#' @exportS3Method "+" lame_figure_pages
`+.lame_figure_pages` <- function(e1, e2) {
	if (!inherits(e1, "lame_figure_pages")) return(e2 + e1)
	structure(lapply(unclass(e1), function(pg) pg + e2), class = class(e1))
}

#' @exportS3Method "&" lame_figure_pages
`&.lame_figure_pages` <- function(e1, e2) {
	if (!inherits(e1, "lame_figure_pages")) return(e2 & e1)
	structure(lapply(unclass(e1), function(pg) pg & e2), class = class(e1))
}

# a part of a page list is a page list (pages[1:2], rev(pages))
#' @exportS3Method "[" lame_figure_pages
`[.lame_figure_pages` <- function(x, i) structure(unclass(x)[i], class = class(x))

# grid.draw() of a page list (ggsave() of it) draws every page in turn: a pdf holds them all
#' @exportS3Method grid::grid.draw lame_figure_pages
grid.draw.lame_figure_pages <- function(x, recording = TRUE) {
	# a bitmap or svg file without a page number in its name holds one page: the last one drawn
	dev <- names(grDevices::dev.cur())
	if (length(x) > 1L && grepl("png|jpeg|bmp|tiff|svg", dev, ignore.case = TRUE)) {
		cli::cli_warn(c(
			"A {.val {dev}} file holds one page: unless its name carries a page number ({.val trace_%02d.png}), it keeps the last of the {length(x)} pages.",
			"i" = "Save each page ({.code ggsave(file, pages[[k]])}), name the file with a page number, or use a pdf, which holds them all."
		), class = "lame_figure_pages_one_file")
	}
	for (pg in unclass(x)) print(pg, newpage = TRUE)
	invisible(x)
}

# R 4.3 and later ask both operands' classes which `+` or `&` method to use; a page list's is the one
.lame_pages_ops <- function(x, y, mx, my, cl, reverse) TRUE

# panels on one page of trace_plot()
.trace_page_panels <- 9L
.trace_default_title <- "MCMC diagnostics: trace plots (top) and posterior densities (bottom)"

# the figure of trace_plot(): the traces above their posterior densities, one panel per parameter
.trace_plot_figure <- function(plot_data, has_chains, ncol, nrow, title) {
	# one line per chain and period; panels keep the order the series were added in
	plot_data$parameter <- factor(plot_data$parameter, levels = unique(plot_data$parameter))
	plot_data$line <- interaction(
		plot_data$chain,
		ifelse(is.na(plot_data$period), "", plot_data$period),
		drop = TRUE
	)
	labels <- .lame_trace_period_labels(plot_data)
	trace_aes <- if (has_chains) {
		ggplot2::aes(x = iteration, y = value, color = chain, group = line)
	} else ggplot2::aes(x = iteration, y = value, group = line)
	dens_aes <- if (has_chains) {
		ggplot2::aes(x = value, color = chain, group = line)
	} else ggplot2::aes(x = value, group = line)
	trace_theme <- ggplot2::theme_bw() +
		ggplot2::theme(
			panel.border = ggplot2::element_blank(),
			axis.line = ggplot2::element_blank(),
			axis.ticks = ggplot2::element_blank(),
			legend.position = "top",
			plot.title = ggplot2::element_text(hjust = 0),
			plot.subtitle = ggplot2::element_text(hjust = 0),
			plot.caption = ggplot2::element_text(hjust = 0),
			strip.background = ggplot2::element_rect(fill = "black", color = "black"),
			strip.text = ggplot2::element_text(color = "white", hjust = 0, size = 9),
			panel.spacing = ggplot2::unit(0.5, "lines")
		)

	# a fixed number of rows takes as many columns as the panels need
	if (!is.null(nrow) && !is.null(ncol) && nrow * ncol < length(unique(plot_data$parameter))) {
		ncol <- ceiling(length(unique(plot_data$parameter)) / nrow)
	}
	trace_plots <- ggplot2::ggplot(plot_data, trace_aes) +
		ggplot2::geom_line(alpha = 0.7) +
		ggplot2::facet_wrap(
			~parameter,
			scales = "free_y",
			ncol = ncol,
			nrow = nrow
		) +
		ggplot2::labs(x = "Iteration", y = "Value", color = if (has_chains) "Chain") +
		trace_theme

	density_plots <- ggplot2::ggplot(plot_data, dens_aes) +
		ggplot2::geom_density() +
		ggplot2::facet_wrap(~parameter, scales = "free", ncol = ncol, nrow = nrow) +
		ggplot2::labs(x = "Value", y = "Density", color = if (has_chains) "Chain") +
		trace_theme

	# period labels: at the right of each trace, at its median, and above the peak of each density
	if (!is.null(labels)) {
		trace_plots <- trace_plots +
			ggplot2::geom_text(
				data = labels$trace,
				ggplot2::aes(x = x, y = y, label = label),
				inherit.aes = FALSE,
				hjust = 0,
				size = 2.6
			) +
			ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.02, 0.1)))
		density_plots <- density_plots +
			ggplot2::geom_text(
				data = labels$density,
				ggplot2::aes(x = x, y = y, label = label),
				inherit.aes = FALSE,
				vjust = -0.4,
				size = 2.6
			) +
			ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.02, 0.15)))
	}


	# the `/` of two plots is patchwork's method, registered when its namespace loads
	loadNamespace("patchwork")
	# trace 60% height, density 40%
	p <- trace_plots / density_plots + patchwork::plot_layout(heights = c(3, 2))
	p <- p + patchwork::plot_annotation(title = title %||% .trace_default_title)

	p
}

# the draws trace_plot() draws, one row per kept draw of each trace (plot_data, after burn-in and
# thinning within each chain), with whether the fit has several chains, the display labels of the
# variance components and hyperparameters, the coefficient names and the quantities left out because
# summary() reports them as not estimated
.trace_plot_draws <- function(fit, params, burn.in, thin) {
	plot_data <- data.frame()
	# multi-chain fits carry a per-iteration chain_indicator; traces are then
	# coloured by chain
	chain_vec <- fit$chain_indicator
	has_chains <- !is.null(chain_vec) && length(unique(chain_vec)) > 1L

	# display labels for variance components and dynamic hyperparameters; a
	# bipartite network has rows and columns, not senders and receivers
	bip <- identical(fit$mode, "bipartite")
	vc_labels <- c(
		"va" = if (bip) "Row variance" else if (isTRUE(fit$symmetric)) "Nodal variance" else "Sender variance",
		"vb" = if (bip) "Column variance" else "Receiver variance",
		"cab" = "Sender-receiver covariance",
		"rho" = "Dyadic correlation",
		"ve" = "Error variance"
	)
	dyn_labels <- c(
		"rho_ab" = "Effect persistence (rho_ab)",
		"sigma_ab" = "Effect innovation (sigma_ab)",
		"rho_uv" = "Position persistence (rho_uv)",
		"sigma_uv" = "Position innovation (sigma_uv)",
		"pi_snap" = "Position reset rate (pi_snap)",
		"rho_beta" = "Coefficient persistence (rho_beta)",
		"sigma_beta" = "Coefficient innovation (sigma_beta)",
		"mu_beta" = "Coefficient long-run mean (mu_beta)"
	)
	all_labels <- c(vc_labels, dyn_labels)

	# draws kept after burn-in and thinning within each chain, with the chain and
	# within-chain iteration of each kept draw
	.keep_draws <- function(n) {
		chain <- if (has_chains && length(chain_vec) == n) chain_vec else rep(1L, n)
		pos <- ave(seq_len(n), chain, FUN = seq_along)
		# a burn-in as long as a chain leaves that chain whole
		len <- ave(seq_len(n), chain, FUN = length)
		b <- ifelse(burn.in > 0 & burn.in < len, burn.in, 0)
		idx <- which(pos > b & ((pos - b - 1) %% thin == 0))
		list(
			idx = idx,
			chain = factor(chain[idx]),
			iter = ave(seq_along(idx), chain[idx], FUN = seq_along)
		)
	}
	# `series` names the trace (`x[t1]` for one period of a per-period quantity) and
	# `parameter` the panel, which holds every period of such a quantity
	.series_frame <- function(kd, value, param_name, type, series = param_name, period = NA_character_) {
		data.frame(
			iteration = kd$iter,
			value = value,
			parameter = param_name,
			type = type,
			chain = kd$chain,
			series = series,
			period = period,
			stringsAsFactors = FALSE
		)
	}

	# quantities summary() reports as not estimated draw no panel
	hidden <- character(0)
	ab_reason <- .lame_ab_var_unident_reason(fit)
	if (!is.na(ab_reason)) hidden <- .lame_ab_var_hidden_rows(ab_reason)
	beta_names <- if (!is.null(fit$BETA) && length(dim(fit$BETA)) >= 2L) dimnames(fit$BETA)[[2L]] else NULL
	coef_hidden <- if (length(beta_names)) .lame_coef_withheld(fit, beta_names) else character(0)
	left_out <- character(0)

	# quantities the model fixes; one is left out only when its draws are
	# constant, so a stuck chain on an estimated quantity still shows
	fixed_vc <- c(
		if (isTRUE(fit$family %in% c("binary", "ordinal"))) "ve",
		if (identical(fit$mode, "bipartite")) c("cab", "rho"),
		if (identical(fit$dcor, FALSE)) "rho",
		if (identical(fit$rvar, FALSE)) c("va", "cab"),
		if (identical(fit$cvar, FALSE)) c("vb", "cab"),
		if (isTRUE(fit$symmetric)) c("vb", "cab", "rho")
	)
	.is_constant <- function(x) {
		x <- x[is.finite(x)]
		length(x) > 0L && diff(range(x)) <= 1e-10 * max(1, max(abs(x)))
	}


	# regression coefficients
	if (params %in% c("all", "beta") && length(beta_names) && dim(fit$BETA)[1] > 0L) {
		beta_data <- fit$BETA
		beta_is_dyn <- length(dim(beta_data)) == 3L
		kd <- .keep_draws(dim(beta_data)[1])
		nms_p <- beta_names %||% paste0("beta[", seq_len(dim(beta_data)[2]), "]")
		left_out <- c(left_out, intersect(nms_p, coef_hidden))
		if (beta_is_dyn) {
			# dynamic beta: one panel per coefficient and one trace per period; a static coefficient is drawn once
			Tt_ <- dim(beta_data)[3]
			nms_t <- dimnames(beta_data)[[3]] %||% paste0("t", seq_len(Tt_))
			mask <- fit$beta_dynamic_mask
			for (k in which(!nms_p %in% coef_hidden)) {
				if (length(mask) == length(nms_p) && !isTRUE(mask[k])) {
					plot_data <- rbind(
						plot_data,
						.series_frame(kd, beta_data[kd$idx, k, 1L], nms_p[k], "Regression")
					)
					next
				}
				for (t in seq_len(Tt_)) {
					plot_data <- rbind(
						plot_data,
						.series_frame(
							kd,
							beta_data[kd$idx, k, t],
							paste0(nms_p[k], " by period"),
							"Regression",
							series = paste0(nms_p[k], "[", nms_t[t], "]"),
							period = nms_t[t]
						)
					)
				}
			}
		} else {
			for (j in which(!nms_p %in% coef_hidden)) {
				plot_data <- rbind(plot_data, .series_frame(kd, beta_data[kd$idx, j], nms_p[j], "Regression"))
			}
		}
	}


	# variance components
	if (params %in% c("all", "variance") && !is.null(fit$VC) && nrow(fit$VC) > 0L) {
		vc_data <- fit$VC
		kd <- .keep_draws(nrow(vc_data))
		vc_names <- colnames(vc_data) %||% paste0("vc[", seq_len(ncol(vc_data)), "]")
		for (j in seq_len(ncol(vc_data))) {
			if (vc_names[j] %in% hidden) {
				left_out <- c(left_out, vc_names[j])
				next
			}
			if (vc_names[j] %in% fixed_vc && .is_constant(vc_data[, j])) next
			plot_data <- rbind(plot_data, .series_frame(kd, vc_data[kd$idx, j], vc_names[j], "Variance"))
		}
	}


	# dynamic hyperparameters: one draw per stored sweep, as BETA and VC
	if (params %in% c("all", "dynamic")) {
		for (v in c("rho_ab", "sigma_ab", "rho_uv", "sigma_uv", "pi_snap")) {
			x <- fit[[v]]
			if (!is.numeric(x) || length(x) < 2L) next
			kd <- .keep_draws(length(x))
			plot_data <- rbind(plot_data, .series_frame(kd, as.numeric(x)[kd$idx], v, "Dynamic"))
		}
		# per-group coefficient hyperparameters, long-run means, per-period dyadic correlations and
		# error variances
		for (v in c("RHO_BETA", "SIGMA_BETA", "MU_BETA", "RHO", "VE")) {
			# skip blocks whose persistence is 1 by construction (rw1, rw2, matern32)
			M <- if (identical(v, "RHO_BETA")) .lame_rho_beta_ar1(fit) else fit[[v]]
			if (!is.numeric(M) || length(M) < 2L) next
			M <- as.matrix(M)
			kd <- .keep_draws(nrow(M))
			base <- if (v == "RHO") vc_labels[["rho"]] else if (v == "VE") vc_labels[["ve"]] else dyn_labels[[tolower(v)]]
			grp <- colnames(M) %||% paste0("g", seq_len(ncol(M)))
			for (j in seq_len(ncol(M))) {
				# a period with no data (dynamic_rho) has no draws
				if (all(is.na(M[, j]))) next
				param_name <- if (ncol(as.matrix(fit[[v]])) > 1L || v %in% c("RHO", "VE", "MU_BETA")) {
					paste0(base, "[", grp[j], "]")
				} else base
				# the per-period dyadic correlations share one panel, as do the error variances
				if (v %in% c("RHO", "VE")) {
					plot_data <- rbind(
						plot_data,
						.series_frame(
							kd,
							M[kd$idx, j],
							paste0(base, " by period"),
							"Dynamic",
							series = param_name,
							period = grp[j]
						)
					)
				} else {
					plot_data <- rbind(plot_data, .series_frame(kd, M[kd$idx, j], param_name, "Dynamic"))
				}
			}
		}
	}
	list(plot_data = plot_data, has_chains = has_chains, all_labels = all_labels, beta_names = beta_names,
		left_out = left_out)
}

# spread label positions `y` at least `gap` apart, keeping their order and their mean
.lame_trace_spread <- function(y, gap) {
	if (length(y) < 2L || !is.finite(gap) || gap <= 0) return(y)
	o <- order(y)
	s <- y[o]
	for (i in 2:length(s)) s[i] <- max(s[i], s[i - 1L] + gap)
	s <- s - (mean(s) - mean(y))
	out <- numeric(length(y))
	out[o] <- s
	out
}

# positions of the period labels of the panels that hold several periods, or NULL
.lame_trace_period_labels <- function(plot_data) {
	per <- plot_data[!is.na(plot_data$period), , drop = FALSE]
	if (nrow(per) == 0L) return(NULL)
	trace <- list()
	dens <- list()
	for (pn in unique(as.character(per$parameter))) {
		d <- per[as.character(per$parameter) == pn, , drop = FALSE]
		periods <- unique(d$period)
		n_p <- length(periods)
		rng <- diff(range(d$value, na.rm = TRUE))
		med <- vapply(
			periods,
			function(p) stats::median(d$value[d$period == p], na.rm = TRUE),
			numeric(1)
		)
		trace[[pn]] <- data.frame(
			parameter = pn,
			x = max(d$iteration) * 1.01,
			y = .lame_trace_spread(unname(med), rng / max(6, n_p)),
			label = periods,
			stringsAsFactors = FALSE
		)
		# peak of the density of each period, pooled over chains
		pk <- vapply(periods, function(p) {
			v <- d$value[d$period == p]
			v <- v[is.finite(v)]
			if (length(v) < 2L || diff(range(v)) == 0) return(c(NA_real_, NA_real_))
			k <- stats::density(v)
			c(k$x[which.max(k$y)], max(k$y))
		}, numeric(2))
		ok <- is.finite(pk[1L, ])
		if (any(ok)) {
			dens[[pn]] <- data.frame(
				parameter = pn,
				x = .lame_trace_spread(unname(pk[1L, ok]), rng / max(8, n_p)),
				y = unname(pk[2L, ok]),
				label = periods[ok],
				stringsAsFactors = FALSE
			)
		}
	}
	lev <- levels(plot_data$parameter)
	trace <- do.call(rbind, trace)
	trace$parameter <- factor(trace$parameter, levels = lev)
	dens <- if (length(dens)) do.call(rbind, dens) else trace[0L, , drop = FALSE]
	dens$parameter <- factor(dens$parameter, levels = lev)
	list(trace = trace, density = dens)
}
