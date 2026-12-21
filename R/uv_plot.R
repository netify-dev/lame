#' Visualize multiplicative effects (latent factors) from AME models
#'
#' Visualizes the multiplicative effects (U and V) of an AME or LAME model:
#' maps of two latent dimensions at a time, or a heatmap that uses every
#' fitted dimension. These latent factors capture network structure beyond
#' what is explained by covariates and additive effects, including
#' clustering, transitivity, and other higher-order dependencies.
#'
#' @details
#' The multiplicative effects in AME models provide a low-rank representation
#' of network structure through latent factors:
#' \describe{
#'   \item{U matrix}{Sender-specific latent positions (row factors)}
#'   \item{V matrix}{Receiver-specific latent positions (column factors)}
#'   \item{UV' product}{Captures dyad-specific effects beyond additive terms}
#' }
#'
#' The visualization can show:
#' \describe{
#'   \item{Circular layout}{Default layout placing nodes on a circle with
#'         latent positions shown as deviations}
#'   \item{Biplot layout}{Shows U and V positions in latent space on one
#'         common scale: every shown dimension of both sides is divided by
#'         the same number (the largest standard deviation of a shown
#'         dimension on either side), and the column positions are then
#'         multiplied by \code{vscale}. Directions, angles and relative
#'         lengths can be read from it as those of the positions.}
#'   \item{Heatmap layout}{Uses every fitted dimension. With
#'         \code{nodes = "row"} or \code{"col"} it shows the similarity of
#'         the nodes of that side (see \code{\link{latent_similarity}}),
#'         ordered by clustering; with \code{nodes = "both"} it shows the
#'         latent product, rows against columns. The latent product is
#'         centred, so positions are relative to the average node of each
#'         side: a node with no structure of its own sits opposite the average
#'         pattern rather than at the origin, and several such nodes look
#'         similar to each other.}
#'   \item{Network overlay}{Optional display of actual network ties}
#' }
#'
#' A map shows two dimensions. When the fit has more than two, the axis labels
#' give each dimension's share of the latent product and a caption names the
#' dimensions shown; three or four values of \code{dims} draw every pair of
#' them as panels of one plot. When a side has more than 50 nodes and
#' \code{show.usernames} is not set, only its 20 nodes with the longest
#' position vectors in the plotted dimensions are labelled and the rest are
#' drawn as small light points; with no side over 50 but more than 50 nodes
#' in all, the tenth with the longest position vectors are labelled. The
#' biplot of a bipartite fit rescales the
#' row positions for display so that their root-mean-square radius equals
#' that of the column positions, and says so in the caption; directions and
#' the relative lengths within each side are kept. A symmetric fit
#' has one set of positions, so its maps draw each actor once, with no
#' node-type legend.
#'
#' Interpretation (this is an eigenmodel, not a latent-distance model):
#' - The latent contribution to a tie i -> j is the inner product u_i' v_j:
#'   sender and receiver vectors that align (small angle, large magnitude) raise
#'   the tie propensity, opposed vectors lower it. Euclidean distance between
#'   plotted points is not the operative quantity.
#' - Actors with similar sender (or receiver) vectors have similar connection
#'   patterns; clustering of vectors indicates community structure.
#'
#' @param fit An object of class "ame" or "lame" containing multiplicative effects,
#'        or a network matrix Y if U and V are provided separately
#' @param Y Network matrix (only needed if fit is not provided)
#' @param U Matrix of sender latent factors (extracted from fit if not provided)
#' @param V Matrix of receiver latent factors (extracted from fit if not provided)
#' @param row.names Names for row nodes (defaults to rownames of Y or U)
#' @param col.names Names for column nodes (defaults to colnames of Y or V)
#' @param layout Character string specifying layout: \code{"circle"}
#'        (default), \code{"biplot"} or \code{"heatmap"}
#' @param dims Which latent dimensions to draw in the circle and biplot
#'        layouts: distinct whole numbers within the fitted rank. The default
#'        is the first two (the single one when the fitted rank is 1). Two
#'        values draw one map; three or four values draw every pair of them as
#'        panels. Dynamic fits take exactly two values. The heatmap uses every
#'        dimension and takes no \code{dims}.
#' @param nodes Which side to draw: \code{"both"} (default), \code{"row"}
#'        (row actors; senders in a one-mode network) or \code{"col"} (column
#'        actors; receivers). A symmetric fit has one set of positions: the maps
#'        draw each actor once and take only \code{"both"}, and the heatmap takes
#'        \code{"row"} or \code{"col"} (the same similarity of its nodes) or
#'        \code{"both"}.
#' @param vscale Scaling factor for V positions relative to U (default 0.8). It
#'        does nothing for a symmetric fit, which has one set of positions.
#' @param show.edges Logical; if TRUE, show network edges (default FALSE)
#' @param edge.alpha Transparency for edges (default 0.3)
#' @param node.size Node size: a numeric value, \code{"degree"} to scale by degree (needs \code{Y}), or \code{"magnitude"} (the default) to scale by the length of each latent vector
#' @param label.nodes Logical; if TRUE, show node labels (default TRUE)
#' @param label.size Size of node labels (default 3)
#' @param show.usernames Which nodes to label: an integer (that many nodes, those with the longest position vectors in the plotted dimensions), \code{TRUE} for all, a character vector of actor names, \code{0} or \code{FALSE} for none, or \code{NULL} for the default
#' @param sender.color Color for sender/row nodes, and for the nodes of a
#'        symmetric fit (default "darkred")
#' @param receiver.color Color for receiver/column nodes (default "darkblue")
#' @param colors Optional vector with one value per drawn node: a group label,
#'        such as a community. Nodes are coloured by group through the default
#'        palette and a legend names the groups; add
#'        \code{ggplot2::scale_colour_manual()} to the plot to set the colours.
#'        A vector of another length stops with a message.
#' @param title Optional title for the plot
#' @param time_point For dynamic UV, which time point to plot (default: last).
#'                   Can be numeric index or "average" for time-averaged
#'                   positions (not for the heatmap, which draws one period).
#'                   A message says which is drawn: the last period when
#'                   \code{time_point} is not given, or the time-averaged
#'                   positions for \code{"average"} (each actor over the
#'                   periods it is present in); the caption of the map names
#'                   the period.
#' @param plot_type For dynamic UV: "snapshot" (single time), "trajectory" (evolution),
#'                  "faceted" (grid of time points). For static UV, this is ignored.
#' @param show_arrows For trajectory plots, whether to show directional arrows
#' @param highlight Optional character vector of actor names to highlight on a
#'        \code{plot_type = "trajectory"} plot. Highlighted actors are coloured
#'        with the ColorBrewer Dark2 palette; all other actors are
#'        rendered in grey at lower alpha. Ignored for static or snapshot plots.
#' @return A ggplot2 object that can be further customized. A fit without
#'   latent positions is refused (class \code{lame_no_positions}).
#' @author Cassy Dorff, Shahryar Minhas, Tosin Salau
#' @seealso \code{\link{latent_similarity}}, \code{\link{latent_positions}}
#' @examples
#' \donttest{
#' # Fit an AME model with multiplicative effects
#' data(YX_nrm)
#' # chains = 1 keeps the example short; the default runs two chains and compares them
#' fit <- ame(YX_nrm$Y, Xdyad = YX_nrm$X, R = 2,
#'            nscan = 100, burn = 10, odens = 1, verbose = FALSE, chains = 1)
#'
#' # Basic visualization
#' uv_plot(fit)
#'
#' # Use biplot layout
#' uv_plot(fit, layout = "biplot")
#'
#' # three dimensions: every pair as a panel, and the heatmap of all of them
#' fit3 <- ame(YX_nrm$Y, Xdyad = YX_nrm$X, R = 3,
#'             nscan = 100, burn = 10, odens = 1, verbose = FALSE, chains = 1)
#' uv_plot(fit3, layout = "biplot", dims = 1:3)
#' uv_plot(fit3, layout = "heatmap", nodes = "row")
#' }
#' @export
#' @import cli
uv_plot <- function(
	fit = NULL,
	Y = NULL,
	U = NULL,
	V = NULL,
	row.names = NULL,
	col.names = NULL,
	layout = c("circle", "biplot", "heatmap"),
	dims = NULL,
	nodes = c("both", "row", "col"),
	vscale = 0.8,
	show.edges = FALSE,
	edge.alpha = 0.3,
	node.size = "magnitude",
	label.nodes = TRUE,
	label.size = 3,
	show.usernames = NULL,
	sender.color = "darkred",
	receiver.color = "darkblue",
	colors = NULL,
	title = NULL,
	time_point = NULL,
	plot_type = c("snapshot", "trajectory", "faceted"),
	show_arrows = TRUE,
	highlight = NULL
) {
	# argument checks (R/check_args.R)
	if (!is.null(Y)) .chk_network(Y)
	.chk_matrix(U, periods = TRUE)
	.chk_matrix(V, periods = TRUE)
	.chk_strings(row.names, null_ok = TRUE)
	.chk_strings(col.names, null_ok = TRUE)
	layout <- .chk_choice(layout)
	.chk_numbers(dims, lower = 1, whole = TRUE, null_ok = TRUE)
	nodes <- .chk_choice(nodes)
	.chk_number(vscale, lower = 0, lower_open = TRUE)
	.chk_flag(show.edges)
	.chk_prob(edge.alpha)
	# a named length-one value is a scalar
	if (length(node.size) == 1L && is.atomic(node.size)) node.size <- unname(node.size)
	if (!(identical(node.size, "magnitude") || identical(node.size, "degree") || (.chk_is_number(node.size) && is.finite(node.size) && node.size >= 0))) .chk_fail("node.size", "{.val magnitude}, {.val degree} or a non-negative number", node.size, environment())
	.chk_flag(label.nodes)
	.chk_number(label.size, lower = 0)
	# 0 names no actor, as FALSE does
	if ((.chk_is_number(show.usernames) && show.usernames == 0) || (!is.null(show.usernames) && is.atomic(show.usernames) && length(show.usernames) == 0L)) show.usernames <- FALSE
	if (!(is.null(show.usernames) || (is.logical(show.usernames) && length(show.usernames) == 1L && !is.na(show.usernames)) || (is.character(show.usernames) && length(show.usernames) >= 1L && !anyNA(show.usernames)) || (.chk_is_number(show.usernames) && is.finite(show.usernames) && show.usernames >= 1 && show.usernames == round(show.usernames)))) .chk_fail("show.usernames", "{.code NULL}, {.code TRUE}, {.code FALSE}, a whole number of at least 1 or actor names", show.usernames, environment())
	.chk_colour(sender.color)
	.chk_colour(receiver.color)
	.chk_time_point(time_point)
	# the caption line that names the period a map of moving positions is of
	shown_period <- NULL
	plot_type <- .chk_choice(plot_type)
	.chk_flag(show_arrows)
	.chk_strings(highlight, null_ok = TRUE, min_len = 0L)
	# an empty selection highlights nothing
	if (length(highlight) == 0L) highlight <- NULL
	if (!is.null(colors) && !(is.atomic(colors) && is.null(dim(colors)) && length(colors) > 0L)) .chk_fail("colors", "{.code NULL} or a vector with one value per drawn node", colors, environment())
	.lame_require_draws(fit, "uv_plot")

	layout <- .chk_choice(layout)
	nodes <- .chk_choice(nodes)
	plot_type <- .chk_choice(plot_type)
	if (layout == "heatmap" && !is.null(dims)) {
		.lame_abort(c(
			"{.code layout = \"heatmap\"} uses every fitted dimension, so it takes no {.arg dims}.",
			"i" = "Drop {.arg dims}, or use {.code layout = \"circle\"} or {.code \"biplot\"} to draw chosen dimensions."
		))
	}
	user_uv <- !is.null(U) || !is.null(V)
	is_sym <- FALSE
	is_dynamic <- FALSE
	st <- NULL
	rank_txt <- NULL

	if (!is.null(fit)) {
		if (!inherits(fit, c("ame", "lame", "ame_als"))) {
			.lame_abort("fit must be an object of class 'ame', 'lame' or 'ame_als'")
		}
		# positions factored from the posterior mean products
		fit <- .lame_positions(fit)
		is_sym <- isTRUE(fit$symmetric)
		# the similarity heatmap is defined for symmetric fits; the maps are not
		if (is_sym && nodes != "both" && layout != "heatmap") .uv_abort_symmetric_nodes(nodes)
		# positions given next to a fit replace the fit's own, actor for actor and dimension for dimension
		for (side in c("U", "V")) {
			given <- get(side, inherits = FALSE)
			own <- fit[[side]]
			if (!is.null(given) && !is.null(own) && !identical(as.integer(dim(given)[1:2]), as.integer(dim(own)[1:2]))) {
				.lame_abort(c(
					"{.arg {side}} must have the shape of the fit's {.code {side}} ({paste(dim(own)[1:2], collapse = ' x ')}).",
					"x" = "It is {paste(dim(given), collapse = ' x ')}."
				), class = "lame_bad_argument")
			}
		}
		if (is.null(U)) U <- fit$U
		if (is.null(V)) V <- fit[["V"]]
		# symmetric fits store U and L only; plot one latent space with V = U
		if (is_sym && is.null(V) && !is.null(U)) V <- U
		# positions given for one side need the fit's positions of the other
		if (user_uv && xor(is.null(U), is.null(V))) {
			.lame_abort(c(
				"{.arg {if (is.null(U)) 'V' else 'U'}} was given, but the fit has no {.code {if (is.null(U)) 'U' else 'V'}} to pair it with.",
				"i" = "Give both {.arg U} and {.arg V}."
			), class = "lame_bad_argument")
		}
		# positions given next to a fit have the form of the fit's other side
		if (user_uv && !is.null(U) && !is.null(V) && length(dim(U)) != length(dim(V))) {
			.lame_abort(c(
				"{.arg U} and {.arg V} must have the same form: both n x R matrices, or both n x R x T arrays for moving positions.",
				"x" = "One has {length(dim(U))} dimensions and the other {length(dim(V))}."
			), class = "lame_bad_argument")
		}
		if (is.null(U)) {
			.refuse_no_positions("plot")
		}
		if (layout == "heatmap" && NCOL(U) > 0L) {
			h_fit <- if (user_uv) .uv_matrix_fit(U, V, row.names, col.names) else fit
			return(.uv_heatmap(h_fit, nodes, time_point, plot_type, title))
		}
		rank_txt <- .lame_rank_text(fit)
		if (length(dim(U)) == 3) {
			is_dynamic <- TRUE
			k <- .uv_rank(U, V, is_sym)
			dims <- .uv_check_dims(dims, k, rank_txt, dynamic = TRUE)
			# snapshots use the static layout below; trajectory and faceted plots
			# use the dynamic renderer
			if (plot_type != "snapshot") {
				return(uv_plot_dynamic_internal(
					fit,
					U,
					V,
					plot_type,
					show_arrows,
					title,
					label.nodes,
					label.size,
					colors,
					highlight = highlight,
					dims = dims,
					nodes = nodes,
					k = k,
					symmetric = is_sym
				))
			}
			snap <- .uv_snapshot_period(U, V, time_point)
			U <- snap$U
			V <- snap$V
			shown_period <- snap$shown
		} else if (!user_uv) {
			st <- .lame_dim_strength(fit)
		}
		if (is.null(Y)) Y <- .uv_fit_network(fit)
	}


	# null or zero-size factors mean no latent space (a rank-0 fit stores none; a two-mode rank-0 fit
	# saved by an earlier version holds placeholder positions)
	.uv_empty <- function(M) is.null(M) || NCOL(M) == 0L || NROW(M) == 0L
	rr <- if (!is.null(fit)) c(fit[["R_row", exact = TRUE]], fit[["R_col", exact = TRUE]])
	if (length(rr) == 2L && is.numeric(rr) && all(rr == 0)) U <- V <- NULL
	if (.uv_empty(U) && .uv_empty(V)) {
		# an R = 0 fit has no latent space, so no SVD of the data is used
		if (!is.null(fit)) .refuse_no_positions("plot")
		if (is.null(Y)) {
			.lame_abort("Must provide either a fit object with U and V, or a Y matrix to compute factors")
		}
		Y_centered <- Y - mean(Y, na.rm = TRUE)
		Y_centered[is.na(Y_centered)] <- 0
		svd_Y <- svd(Y_centered)
		U <- svd_Y$u
		V <- svd_Y$v * vscale
		if (is.null(rownames(U))) rownames(U) <- rownames(Y)
		if (is.null(rownames(V))) rownames(V) <- colnames(Y)
	}
	if (is.null(fit) && layout == "heatmap") {
		return(.uv_heatmap(.uv_matrix_fit(U, V, row.names, col.names), nodes, NULL, plot_type, title))
	}

	k <- .uv_rank(U, V, is_sym)
	if (!is_dynamic) dims <- .uv_check_dims(dims, k, rank_txt, dynamic = FALSE)

	n_row <- nrow(U)
	n_col <- nrow(V)
	is_bip <- !is.null(fit) && identical(fit$mode, "bipartite")
	row_type_label <- if (is_bip) "Row actor" else if (is_sym) "Actor" else "Sender"
	col_type_label <- if (is_bip) "Column actor" else "Receiver"
	if (is.null(row.names)) {
		row.names <- rownames(U)
		if (is.null(row.names)) row.names <- paste0(if (is_bip) "R" else "S", 1:n_row)
	}
	if (is.null(col.names)) {
		col.names <- rownames(V)
		if (is.null(col.names)) col.names <- paste0(if (is_bip) "C" else "R", 1:n_col)
	}
	if (length(row.names) != n_row || length(col.names) != n_col) {
		bad_nm <- if (length(row.names) != n_row) "row.names" else "col.names"
		.lame_abort(c(
			"{.arg {bad_nm}} must have one name per {if (bad_nm == 'row.names') 'row' else 'column'} actor ({if (bad_nm == 'row.names') n_row else n_col}).",
			"x" = "It has length {length(if (bad_nm == 'row.names') row.names else col.names)}."
		), class = "lame_bad_argument")
	}
	show_row <- nodes != "col"
	# a symmetric fit has one set of positions, drawn once
	show_col <- nodes != "row" && !is_sym
	if (show.edges && !is.null(Y) && nodes != "both") {
		.lame_abort(c(
			"Edges join row and column nodes, so {.arg show.edges} needs both sides.",
			"i" = "Use {.code nodes = \"both\"}, or drop {.arg show.edges}."
		))
	}

	# one panel per pair of the shown dimensions
	panels <- if (length(dims) <= 2L) list(dims) else utils::combn(dims, 2L, simplify = FALSE)
	multi <- length(panels) > 1L
	two_cols <- function(A, pr) {
		if (length(pr) == 1L) cbind(A[, pr, drop = FALSE], 0) else A[, pr, drop = FALSE]
	}

	# biplot coordinates: the positions times one constant, the inverse of the largest sd of a
	# shown dimension on either side, so that directions and relative lengths are those of U and V
	rescaled <- FALSE
	if (layout == "biplot") {
		sds <- c(
			apply(U[, dims, drop = FALSE], 2L, sd, na.rm = TRUE),
			apply(V[, dims, drop = FALSE], 2L, sd, na.rm = TRUE)
		)
		sds <- sds[is.finite(sds)]
		scale_factor <- if (length(sds) && max(sds) > 1e-10) max(sds) else 1
		U_s <- U[, dims, drop = FALSE] / scale_factor
		V_r <- V[, dims, drop = FALSE] / scale_factor
		V_s <- V_r * vscale
		# bipartite sides differ in size, so the row cloud is rescaled for display
		if (is_bip && show_row && show_col) {
			rms_u <- sqrt(mean(rowSums(U_s^2), na.rm = TRUE))
			rms_v <- sqrt(mean(rowSums(V_r^2), na.rm = TRUE))
			if (rms_u > 1e-10 && rms_v > 1e-10) {
				U_s <- U_s * (rms_v / rms_u)
				rescaled <- TRUE
			}
		}
	}

	# per-node attributes shared by all panels
	# an actor absent from the drawn period (changing composition) has no position there
	keep <- c(rep(show_row, n_row) & rowSums(!is.finite(U)) == 0, rep(show_col, n_col) & rowSums(!is.finite(V)) == 0)
	side <- c(rep("row", n_row), rep("col", n_col))
	node_base <- data.frame(
		name = c(row.names, col.names),
		type = .lame_name_factor(c(rep(row_type_label, n_row), rep(col_type_label, n_col))),
		label = "",
		stringsAsFactors = FALSE
	)
	strength <- c(
		sqrt(rowSums(U[, dims, drop = FALSE]^2)),
		sqrt(rowSums(V[, dims, drop = FALSE]^2))
	)
	degree <- if (!is.null(Y)) c(rowSums(Y > 0, na.rm = TRUE), colSums(Y > 0, na.rm = TRUE))
	node_base <- node_base[keep, , drop = FALSE]
	strength <- strength[keep]
	side <- side[keep]
	if (!is.null(degree)) degree <- degree[keep]

	if (!is.null(colors)) {
		if (length(colors) != nrow(node_base)) {
			.lame_abort(c(
				"{.arg colors} must have one value per drawn node ({nrow(node_base)}).",
				"x" = "It has length {length(colors)}."
			), class = "lame_bad_argument")
		} else {
			node_base$color <- colors
		}
	}

	# a side over 50 nodes shows its 20 strongest; the rest are light points
	side_n <- table(factor(side, levels = c("row", "col")))
	large <- names(side_n)[side_n > 50]
	auto_large <- is.null(show.usernames) && length(large) > 0L
	faint <- .uv_faint_nodes(side, strength, large, auto_large)

	node_base$label <- .uv_node_labels(node_base, strength, faint, label.nodes, show.usernames, auto_large)

	# coordinates of every panel
	panel_names <- vapply(panels, function(pr) .uv_panel_name(pr, st), character(1))
	node_data <- do.call(rbind, lapply(seq_along(panels), function(i) {
		pr <- panels[[i]]
		if (layout == "circle") {
			xy <- .uv_circle_xy(two_cols(U, pr), two_cols(V, pr), vscale)
			pos <- rbind(xy$u, xy$v)
			mag <- c(xy$mu, xy$mv)
		} else {
			cols <- match(pr, dims)
			pos <- rbind(two_cols(U_s, cols), two_cols(V_s, cols))
			mag <- NULL
		}
		out <- data.frame(
			x = pos[keep, 1],
			y = pos[keep, 2],
			node_base,
			stringsAsFactors = FALSE
		)
		if (!is.null(mag)) out$magnitude <- mag[keep]
		if (multi) out$panel <- factor(panel_names[i], levels = panel_names)
		out
	}))
	rownames(node_data) <- NULL
	faint_all <- rep(faint, length(panels))

	if (is.character(node.size)) {
		if (node.size == "degree" && !is.null(Y)) {
			sz <- degree
			sz <- 1 + 4 * (sz - min(sz)) / (max(sz) - min(sz) + 1)
			node_data$size <- rep(sz, length(panels))
		} else if (node.size == "magnitude" && layout == "circle") {
			# sizes rank the magnitudes within each panel
			grp <- if (multi) node_data$panel else rep(1L, nrow(node_data))
			node_data$size <- stats::ave(
				node_data$magnitude,
				grp,
				FUN = function(m) 1 + 4 * (m - min(m)) / (max(m) - min(m) + 0.01)
			)
		} else {
			node_data$size <- 3
		}
	} else {
		node_data$size <- node.size
	}


	p <- ggplot2::ggplot(node_data, ggplot2::aes(x = x, y = y))

	if (layout == "circle") {
		circle_df <- data.frame(
			r = c(vscale, 1), # inner circle for receivers, outer for senders
			type = c(paste(col_type_label, "circle"), paste(row_type_label, "circle"))
		)
		circle_df <- circle_df[c(show_col, show_row), , drop = FALSE]
		p <- p +
			ggforce::geom_circle(
				data = circle_df,
				ggplot2::aes(x0 = 0, y0 = 0, r = r),
				color = "gray80",
				fill = NA,
				linetype = "dotted",
				inherit.aes = FALSE
			)
	}

	if (show.edges && !is.null(Y)) {
		edge_data <- .uv_edge_data(Y, node_data, panels, panel_names, multi, is_sym, n_row, n_col)
		if (!is.null(edge_data) && nrow(edge_data) > 0) {
			p <- p + ggplot2::geom_segment(
				data = edge_data,
				ggplot2::aes(x = x, y = y, xend = xend, yend = yend),
				alpha = edge.alpha,
				color = "gray50"
			)
		}
	}

	# an actor without a position in a panel (absent from that period under changing composition) is
	# left out of that panel's points and labels; the ties above were placed by row, before this
	placed <- is.finite(node_data$x) & is.finite(node_data$y)
	node_data <- node_data[placed, , drop = FALSE]
	faint_all <- faint_all[placed]
	point_data <- if (any(faint_all)) node_data[!faint_all, , drop = FALSE] else node_data
	if (any(faint_all)) {
		faint_data <- node_data[faint_all, , drop = FALSE]
		p <- p + ggplot2::geom_point(
			data = faint_data,
			mapping = if (!is.null(colors)) {
				ggplot2::aes(color = color, shape = type)
			} else {
				ggplot2::aes(color = type, shape = type)
			},
			size = 0.6,
			alpha = 0.3,
			show.legend = FALSE
		)
	}
	if (!is.null(colors)) {
		p <- p + ggplot2::geom_point(
			data = point_data,
			ggplot2::aes(color = color, shape = type, size = size)
		)
		if (is_sym) p <- p + ggplot2::guides(shape = "none")
	} else {
		# one legend name so colour and shape merge into a single legend
		p <- p + ggplot2::geom_point(
			data = point_data,
			ggplot2::aes(color = type, shape = type, size = size)
		) +
			ggplot2::scale_color_manual(
				values = setNames(
					c(sender.color, receiver.color),
					c(row_type_label, col_type_label)
				),
				name = if (!is_sym) "Node type",
				guide = if (is_sym) "none" else "legend"
			) +
			ggplot2::scale_shape_discrete(name = if (!is_sym) "Node type", guide = if (is_sym) "none" else "legend")
	}

	if (any(node_data$label != "")) {
		if (is.null(colors)) {
			p <- p + ggrepel::geom_text_repel(
				data = node_data[node_data$label != "", ],
				ggplot2::aes(x = x, y = y, label = label, color = type),
				size = label.size,
				max.overlaps = Inf,
				show.legend = FALSE
			)
		} else {
			p <- p + ggrepel::geom_text_repel(
				data = node_data[node_data$label != "", ],
				ggplot2::aes(x = x, y = y, label = label),
				size = label.size,
				max.overlaps = Inf
			)
		}
	}

	p <- .uv_plot_finish(p, node_data, multi, k, dims, st, layout, rescaled, title, shown_period)

	return(p)
}

# the ties of Y between the drawn nodes of each panel (one row per tie and panel, a symmetric tie
# once), from the node coordinates node_data; ties of an actor without a position in a panel are
# left out. NULL when Y has no tie
.uv_edge_data <- function(Y, node_data, panels, panel_names, multi, is_sym, n_row, n_col) {
	ij <- which(!is.na(Y) & Y > 0, arr.ind = TRUE)
	ij <- ij[order(ij[, 1], ij[, 2]), , drop = FALSE]
	# a symmetric tie joins two drawn nodes and is drawn once
	if (is_sym) ij <- ij[ij[, 1] < ij[, 2], , drop = FALSE]
	to_off <- if (is_sym) 0L else n_row
	if (nrow(ij) > 0) {
		n_nodes <- if (is_sym) n_row else n_row + n_col
		edge_data <- do.call(rbind, lapply(seq_along(panels), function(i) {
			off <- (i - 1L) * n_nodes
			out <- data.frame(
				x = node_data$x[off + ij[, 1]],
				y = node_data$y[off + ij[, 1]],
				xend = node_data$x[off + to_off + ij[, 2]],
				yend = node_data$y[off + to_off + ij[, 2]],
				weight = Y[ij]
			)
			if (multi) out$panel <- factor(panel_names[i], levels = panel_names)
			out
		}))
		# a tie of an actor without a position in the panel (absent under changing composition)
		# has no end to draw, and is left out
		edge_data <- edge_data[stats::complete.cases(edge_data[c("x", "y", "xend", "yend")]), , drop = FALSE]
	}
	if (nrow(ij) > 0) edge_data else NULL
}

# the theme, panel strips or axis titles, aspect, caption and title of a uv_plot() map
.uv_plot_finish <- function(p, node_data, multi, k, dims, st, layout, rescaled, title, shown_period = NULL) {
	p <- p +
		ggplot2::scale_size_continuous(range = c(2, 6), guide = "none") +
		ggplot2::theme_bw() +
		ggplot2::theme(
			panel.border = ggplot2::element_blank(),
			plot.caption = ggplot2::element_text(hjust = 0),
			axis.ticks = ggplot2::element_blank(),
			axis.text = ggplot2::element_blank(),
			legend.position = "top"
		)
	if (multi) {
		# the strips name the two dimensions of each panel
		p <- p +
			ggplot2::facet_wrap(~panel, ncol = 3L) +
			ggplot2::theme(
				axis.title = ggplot2::element_blank(),
				strip.background = ggplot2::element_rect(fill = "black", color = "black"),
				strip.text = ggplot2::element_text(color = "white", hjust = 0)
			)
	} else if (k > 2L) {
		p <- p + ggplot2::labs(
			x = .uv_dim_label(dims[1], st),
			y = if (length(dims) > 1L) .uv_dim_label(dims[2], st)
		)
		if (length(dims) == 1L) p <- p + ggplot2::theme(axis.title.y = ggplot2::element_blank())
	} else if (identical(layout, "biplot")) {
		# axis titles only for the biplot; circle coordinates are arbitrary
		d2 <- if (length(dims) > 1L) dims[2] else 2L
		p <- p + ggplot2::labs(x = paste("Latent dimension", dims[1]), y = paste("Latent dimension", d2))
	} else {
		p <- p + ggplot2::theme(axis.title = ggplot2::element_blank())
	}
	# a biplot keeps one unit on both axes; a narrow side of the cloud is widened to at least 3/4 of the
	# other so that the panel leaves room for the labels
	if (nrow(node_data) > 0L) p <- p + .lame_aspect_limits(node_data$x, node_data$y)
	p <- p + ggplot2::coord_fixed(clip = "off")

	caption <- c(
		shown_period,
		.uv_dims_caption(dims, k, st),
		if (rescaled) "Row positions rescaled for display."
	)
	if (length(caption) > 0L) p <- p + ggplot2::labs(caption = .uv_wrap(caption))

	if (!is.null(title)) {
		p <- p + ggplot2::ggtitle(title)
	} else if (layout == "circle") {
		p <- p + ggplot2::ggtitle("Multiplicative effects (circular layout)")
	} else {
		p <- p + ggplot2::ggtitle("Multiplicative effects (biplot)")
	}
	p
}

# the positions of one period of moving positions for a snapshot: period time_point (by number or
# name; the last period when NULL) or the time average ("average"), as n x R matrices (list U, V)
.uv_snapshot_period <- function(U, V, time_point) {
	n_times <- dim(U)[3]
	if (is.null(time_point)) {
		time_point <- n_times
		cli::cli_inform(c(
			"i" = "Detected dynamic UV effects",
			"*" = "Using last time point for visualization"
		))
	}
	tp_names <- dimnames(U)[[3]]
	tp_ok <- identical(time_point, "average") ||
		(is.numeric(time_point) && time_point <= n_times) ||
		(is.character(time_point) && time_point %in% tp_names)
	if (!tp_ok) {
		.lame_abort(c(
			"{.arg time_point} must be a period from 1 to {n_times}{if (length(tp_names)) ', a period name' else ''} or {.val average}.",
			"x" = "It is {.val {time_point}}."
		), class = "lame_bad_argument")
	}
	if (time_point == "average") {
		# over the periods an actor is present in (an actor absent from a period has no position there)
		avg <- function(A) {
			m <- apply(A, c(1, 2), mean, na.rm = TRUE)
			m[is.nan(m)] <- NA_real_
			m
		}
		U <- avg(U)
		if (!is.null(V) && length(dim(V)) == 3) V <- avg(V)
		cli::cli_inform("Using time-averaged positions")
		shown <- "Positions averaged over the periods."
	} else {
		shown <- paste0("Positions at period ", if (is.numeric(time_point) && length(tp_names)) tp_names[time_point] else time_point, ".")
		# keep the n x R shape and actor names when slicing a period
		U <- .uv_period_slice(U, time_point)
		if (!is.null(V) && length(dim(V)) == 3) {
			V <- .uv_period_slice(V, time_point)
		}
	}
	# `shown`: the line of the caption that says which period the map is of
	list(U = U, V = V, shown = shown)
}

# the network drawn behind the positions when none is given: the fit's Y (else YPM), averaged over
# the periods of a panel
.uv_fit_network <- function(fit) {
	Y <- NULL
	if (!is.null(fit$Y)) {
		Y <- fit$Y
	} else if (!is.null(fit$YPM)) {
		Y <- fit$YPM
	}
	if (is.list(Y)) {
		if (length(Y) > 0) {
			Y_avg <- Y[[1]]
			if (length(Y) > 1) {
				for (t in 2:length(Y)) {
					Y_avg <- Y_avg + Y[[t]]
				}
				Y_avg <- Y_avg / length(Y)
			}
			Y <- Y_avg
		}
	} else if (length(dim(Y)) == 3) {
		Y <- apply(Y, c(1, 2), mean, na.rm = TRUE)
	}
	Y
}

# the nodes drawn as light points: on a side of over 50 nodes (`large`), all but its 20 with the
# longest position vectors, when show.usernames is not given (auto_large)
.uv_faint_nodes <- function(side, strength, large, auto_large) {
	faint <- rep(FALSE, length(side))
	if (auto_large) {
		for (s in large) {
			idx <- which(side == s)
			top <- idx[order(strength[idx], decreasing = TRUE)[seq_len(20L)]]
			faint[setdiff(idx, top)] <- TRUE
		}
	}
	faint
}

# the label of each drawn node: the names asked for by show.usernames (all, those named, or that many
# with the longest position vectors), else the strong nodes of a large side, else under label.nodes
# every node, or the tenth with the longest vectors when there are over 50; "" for an unlabelled node
.uv_node_labels <- function(node_base, strength, faint, label.nodes, show.usernames, auto_large) {
	if (label.nodes || !is.null(show.usernames)) {
		if (!is.null(show.usernames)) {
			if (is.logical(show.usernames) && show.usernames) {
				node_base$label <- node_base$name
			} else if (is.character(show.usernames)) {
				node_base$label <- ifelse(
					node_base$name %in% show.usernames,
					node_base$name,
					""
				)
			} else if (is.numeric(show.usernames)) {
				# that many nodes with the longest position vectors in the plotted dimensions
				n_top <- min(show.usernames, nrow(node_base))
				top_indices <- order(strength, decreasing = TRUE)[seq_len(n_top)]
				node_base$label <- ifelse(
					seq_len(nrow(node_base)) %in% top_indices,
					node_base$name,
					""
				)
			}
		} else if (auto_large) {
			node_base$label <- ifelse(faint, "", node_base$name)
		} else if (label.nodes) {
			if (nrow(node_base) <= 50) {
				node_base$label <- node_base$name
			} else {
				# more than 50 nodes in all: the tenth with the longest position vectors
				top_nodes <- strength >= quantile(strength, 0.9)
				node_base$label <- ifelse(top_nodes, node_base$name, "")
			}
		}
	}
	node_base$label
}

# circle coordinates of two latent columns: directions on the unit circle for
# rows and the vscale circle for columns, radii jittered by magnitude rank
.uv_circle_xy <- function(U2, V2, vscale) {
	n_row <- nrow(U2)
	n_col <- nrow(V2)
	mu <- sqrt(rowSums(U2^2))
	mv <- sqrt(rowSums(V2^2))
	u_norm <- U2
	v_norm <- V2
	ok_u <- is.finite(mu) & mu > 1e-10
	ok_v <- is.finite(mv) & mv > 1e-10
	u_norm[ok_u, ] <- U2[ok_u, , drop = FALSE] / mu[ok_u]
	v_norm[ok_v, ] <- V2[ok_v, , drop = FALSE] / mv[ok_v]
	v_norm <- v_norm * vscale
	jitter_factor <- 0.15
	u_radii <- 1 + jitter_factor * (rank(mu) / (n_row + 1) - 0.5)
	u_plot <- u_norm * u_radii
	v_radii <- vscale + jitter_factor * vscale * (rank(mv) / (n_col + 1) - 0.5)
	angle <- atan2(v_norm[, 2], v_norm[, 1])
	v_plot <- cbind(v_radii * cos(angle), v_radii * sin(angle))
	list(u = unname(u_plot), v = unname(v_plot), mu = mu, mv = mv)
}

# fitted rank of the positions: the number of dimensions of the product
.uv_rank <- function(U, V, symmetric) {
	r_u <- dim(U)[2L]
	if (symmetric || is.null(V)) return(r_u)
	min(r_u, dim(V)[2L])
}

# the dimensions to draw: the first two by default (one at rank 1); a dynamic
# fit is drawn one plane at a time
.uv_check_dims <- function(dims, k, rank_txt = NULL, dynamic = FALSE) {
	rank_say <- if (is.null(rank_txt)) paste("rank", k) else rank_txt
	if (is.null(dims)) return(seq_len(min(2L, k)))
	ok <- is.numeric(dims) && length(dims) >= 1L && all(is.finite(dims)) &&
		all(dims == round(dims)) && !anyDuplicated(dims)
	if (!ok || any(dims < 1) || any(dims > k)) {
		.lame_abort(c(
			"{.arg dims} must be distinct whole numbers between 1 and {k}: this fit has {rank_say}.",
			"x" = "You supplied {.code dims = {deparse(dims)}}."
		), class = "lame_bad_argument")
	}
	dims <- as.integer(dims)
	if (length(dims) > 4L) {
		.lame_abort(c(
			"{.fn uv_plot} draws at most four dimensions at once (every pair as a panel); you asked for {length(dims)}.",
			"i" = "Pick up to four, e.g. {.code dims = 1:4}, or use {.code layout = \"heatmap\"}, which uses all {k} dimensions."
		))
	}
	if (dynamic && length(dims) != min(2L, k)) {
		.lame_abort(c(
			"A fit with dynamic positions is drawn one plane at a time: give {.arg dims} exactly two values, e.g. {.code dims = c(1, 3)}.",
			"i" = "This fit has {rank_say}."
		))
	}
	dims
}

# period `time_point` of an n x R x T array of positions as an n x R matrix, keeping the actor names
# (a rank-1 slice stays a column)
.uv_period_slice <- function(U, time_point) {
	dU <- dim(U)
	matrix(
		U[, , time_point],
		nrow = dU[1],
		ncol = dU[2],
		dimnames = list(dimnames(U)[[1]], NULL)
	)
}

# axis label of a dimension, with its share of the latent product when known
.uv_dim_label <- function(d, st) .uv_dim_text(d, st, "Dimension", " of latent product")

# "<word> d", with the share of dimension d in the latent product when known: "<word> d (s%<suffix>)"
.uv_dim_text <- function(d, st, word, suffix) {
	if (is.null(st) || !is.finite(st$share[d])) return(paste(word, d))
	sprintf("%s %d (%s%%%s)", word, d, formatC(100 * st$share[d], format = "f", digits = 0), suffix)
}

# strip label of a panel: the across and up dimensions
.uv_panel_name <- function(pr, st) {
	short <- function(d) .uv_dim_text(d, st, "dimension", "")
	if (length(pr) == 1L) return(paste0("D", substring(short(pr[1]), 2L)))
	paste0("Across: ", short(pr[1]), "; up: ", short(pr[2]))
}

# "1 and 2", "1, 2 and 3"
.uv_and <- function(x) {
	if (length(x) == 1L) return(as.character(x))
	paste(paste(utils::head(x, -1L), collapse = ", "), "and", utils::tail(x, 1L))
}

# caption naming the dimensions shown when the fit has more than two, with their
# share of the latent product when known, and the tie sentence for a shown
# dimension tied with one that is not shown
.uv_dims_caption <- function(dims, k, st) {
	if (k <= 2L) return(NULL)
	head_txt <- sprintf(
		"%s %s of %d shown",
		if (length(dims) == 1L) "Dimension" else "Dimensions",
		.uv_and(dims),
		k
	)
	line <- if (!is.null(st) && all(is.finite(st$share[dims]))) {
		sprintf("%s: %s%% of the latent product.", head_txt, formatC(100 * sum(st$share[dims]), format = "f", digits = 0))
	} else {
		paste0(head_txt, ".")
	}
	runs <- Filter(function(r) any(r %in% dims) && any(!r %in% dims), .lame_tie_runs(st))
	c(line, .lame_tie_sentence(st, runs))
}

# caption lines wrapped for the plot width
.uv_wrap <- function(lines, width = 85L) {
	paste(vapply(lines, function(l) paste(strwrap(l, width), collapse = "\n"), character(1)), collapse = "\n")
}

# a symmetric fit has one set of positions
.uv_abort_symmetric_nodes <- function(nodes) {
	.lame_abort(c(
		"A symmetric fit has one set of positions, so {.arg nodes} takes only {.val both}; you supplied {.val {nodes}}.",
		"i" = "Drop {.arg nodes}, or use {.code layout = \"heatmap\"} with {.code nodes = \"row\"} for the similarity of its nodes."
	))
}

# a fit-like object for positions passed as matrices: identity middle matrix,
# no posterior sds
.uv_matrix_fit <- function(U, V, row.names = NULL, col.names = NULL) {
	U <- as.matrix(U)
	V <- as.matrix(V)
	if (!is.null(row.names)) rownames(U) <- row.names
	if (!is.null(col.names)) rownames(V) <- col.names
	if (is.null(rownames(U))) rownames(U) <- paste0("S", seq_len(nrow(U)))
	if (is.null(rownames(V))) rownames(V) <- paste0("R", seq_len(nrow(V)))
	k <- min(ncol(U), ncol(V))
	structure(
		list(
			U = U[, seq_len(k), drop = FALSE],
			V = V[, seq_len(k), drop = FALSE],
			mode = "unipartite",
			symmetric = FALSE,
			uv_positions = "posterior_mean_product"
		),
		class = "ame"
	)
}

# heatmap of a fit's positions over every dimension: similarity of one side's
# nodes (latent_similarity), or the latent product of rows against columns
.uv_heatmap <- function(fit, nodes, time_point, plot_type, title) {
	if (plot_type != "snapshot") {
		.lame_abort(c(
			"{.code layout = \"heatmap\"} draws one period, so it takes only {.code plot_type = \"snapshot\"}.",
			"i" = "Choose the period with {.arg time_point}."
		))
	}
	is_dyn <- length(dim(fit$U)) == 3L
	tp <- if (is_dyn) time_point
	parts <- .uv_similarity_parts(fit, tp)
	is_bip <- identical(fit$mode, "bipartite")
	is_sym <- isTRUE(fit$symmetric)
	side_lab <- c(
		row = if (is_bip) "row actors" else if (is_sym) "nodes" else "senders",
		col = if (is_bip) "column actors" else if (is_sym) "nodes" else "receivers"
	)
	k <- parts$k
	dims_txt <- if (k == 1L) "1 dimension" else sprintf("all %d dimensions", k)
	at_txt <- if (!is.null(parts$period)) paste(" at", parts$period) else ""
	div_low <- "#2166AC"
	div_high <- "#B2182B"
	cap <- 2000L

	if (nodes != "both") {
		n_side <- if (nodes == "row") nrow(parts$U) else nrow(parts$V)
		if (n_side > cap) {
			other <- if (nodes == "row") "col" else "row"
			n_other <- if (nodes == "row") nrow(parts$V) else nrow(parts$U)
			.lame_abort(c(
				"The {nodes} side ({side_lab[[nodes]]}) has {format(n_side, big.mark = ',')} nodes; the similarity heatmap draws at most {format(cap, big.mark = ',')}.",
				"i" = "Use {.code nodes = \"{other}\"} ({format(n_other, big.mark = ',')} {side_lab[[other]]}), or {.code nodes = \"both\"} for the latent product of rows against columns."
			))
		}
		sim <- latent_similarity(fit, nodes, tp)
		ord <- attr(sim, "order")
		weak <- attr(sim, "weak")
		nm <- rownames(sim)
		n <- nrow(sim)
		S_plot <- unclass(sim)
		attr(S_plot, "order") <- NULL
		attr(S_plot, "weak") <- NULL
		is_weak <- nm %in% weak
		S_plot[is_weak, ] <- NA
		S_plot[, is_weak] <- NA
		pos <- .uv_heat_positions(ord, n)
		p <- .uv_heat_raster(pos, pos, S_plot)
		p <- p + ggplot2::scale_fill_gradient2(
			low = div_low,
			mid = "white",
			high = div_high,
			midpoint = 0,
			limits = c(-1, 1),
			na.value = "grey75",
			name = paste0("Similarity (", dims_txt, ")")
		)
		axis_lab <- paste0(toupper(substring(side_lab[[nodes]], 1, 1)), substring(side_lab[[nodes]], 2))
		long_lab <- paste(axis_lab, "(ordered by clustering)")
		p <- .uv_heat_axes(
			p,
			n,
			nm[ord],
			n,
			nm[ord],
			long_lab,
			long_lab,
			axis_lab,
			axis_lab
		)
		p <- p + ggplot2::coord_fixed()
		caption <- NULL
		if (length(weak) > 0L) {
			shown <- if (length(weak) > 10L) {
				paste0(paste(utils::head(weak, 10L), collapse = ", "), " and ", length(weak) - 10L, " more")
			} else .uv_and(weak)
			caption <- sprintf("Not distinguishable from zero (grey, placed last): %s.", shown)
		}
		p <- p + ggplot2::labs(
			title = title %||% paste0("Latent similarity of ", side_lab[[nodes]], at_txt),
			caption = if (!is.null(caption)) .uv_wrap(caption)
		)
		return(.uv_heat_theme(p, n))
	}

	# latent product of rows against columns
	U <- parts$U
	V <- parts$V
	P <- (U %*% parts$M) %*% t(V)
	side_order <- function(A, which_side) {
		if (nrow(A) <= cap) {
			sim <- latent_similarity(fit, which_side, tp)
			return(list(
				ord = match(rownames(sim)[attr(sim, "order")], rownames(A)),
				how = "ordered by clustering",
				n_weak = length(attr(sim, "weak"))
			))
		}
		ang <- if (ncol(A) >= 2L) atan2(A[, 2], A[, 1]) else A[, 1]
		list(
			ord = order(ang),
			how = if (ncol(A) >= 2L) "ordered by angle in dimensions 1 and 2" else "ordered by dimension 1",
			n_weak = 0L
		)
	}
	ro <- side_order(U, "row")
	co <- side_order(V, "col")
	n_r <- nrow(P)
	n_c <- ncol(P)
	r_pos <- .uv_heat_positions(ro$ord, n_r)
	c_pos <- .uv_heat_positions(co$ord, n_c)
	lim <- max(abs(P), na.rm = TRUE)
	if (!is.finite(lim) || lim == 0) lim <- 1
	is_sym <- isTRUE(fit$symmetric)
	row_lab <- if (is_bip) "Row actors" else if (is_sym) "Actors" else "Senders"
	col_lab <- if (is_bip) "Column actors" else if (is_sym) "Actors" else "Receivers"
	p <- .uv_heat_raster(c_pos, r_pos, P)
	p <- p + ggplot2::scale_fill_gradient2(
		low = div_low,
		mid = "white",
		high = div_high,
		midpoint = 0,
		limits = c(-lim, lim),
		name = paste0("Latent product (", dims_txt, ")")
	)
	p <- .uv_heat_axes(
		p,
		n_c,
		colnames(P)[co$ord] %||% rownames(V)[co$ord],
		n_r,
		rownames(P)[ro$ord] %||% rownames(U)[ro$ord],
		paste0(col_lab, " (", co$how, ")"),
		paste0(row_lab, " (", ro$how, ")"),
		col_lab,
		row_lab
	)
	# nodes without a defined direction sit at the end of their side
	weak_txt <- c(
		if (ro$n_weak > 0L) sprintf("%d %s", ro$n_weak, tolower(row_lab)),
		if (co$n_weak > 0L && !is_sym) sprintf("%d %s", co$n_weak, tolower(col_lab))
	)
	p <- p + ggplot2::labs(
		title = title %||% paste0("Latent product of ", if (is_sym) "actors" else paste(tolower(row_lab), "and", tolower(col_lab)), at_txt),
		caption = if (length(weak_txt) > 0L) {
			.uv_wrap(sprintf("Placed last: %s not distinguishable from zero.", .uv_and(weak_txt)))
		}
	)
	.uv_heat_theme(p, n_c)
}

# the place of each item in the order `ord` of n items
.uv_heat_positions <- function(ord, n) {
	pos <- integer(n)
	pos[ord] <- seq_len(n)
	pos
}

# raster of the matrix `values` (rows on y, columns on x), each cell at the places x_pos of its column
# and y_pos of its row
.uv_heat_raster <- function(x_pos, y_pos, values) {
	n_x <- length(x_pos)
	n_y <- length(y_pos)
	heat_data <- data.frame(
		x = x_pos[rep(seq_len(n_x), each = n_y)],
		y = y_pos[rep(seq_len(n_y), times = n_x)],
		fill_value = as.vector(values)
	)
	p <- ggplot2::ggplot(heat_data, ggplot2::aes(x = x, y = y, fill = fill_value))
	p + ggplot2::geom_raster()
}

# heatmap axes: names on a side with at most 60 nodes, else only its order
.uv_heat_axes <- function(p, n_x, x_names, n_y, y_names, x_title_long, y_title_long, x_title, y_title) {
	if (n_x <= 60L) {
		p <- p + ggplot2::scale_x_continuous(breaks = seq_len(n_x), labels = x_names, expand = c(0, 0))
	} else {
		p <- p + ggplot2::scale_x_continuous(breaks = NULL, expand = c(0, 0))
	}
	if (n_y <= 60L) {
		p <- p + ggplot2::scale_y_reverse(breaks = seq_len(n_y), labels = y_names, expand = c(0, 0))
	} else {
		p <- p + ggplot2::scale_y_reverse(breaks = NULL, expand = c(0, 0))
	}
	p + ggplot2::labs(
		x = if (n_x <= 60L) x_title else x_title_long,
		y = if (n_y <= 60L) y_title else y_title_long
	)
}

.uv_heat_theme <- function(p, n_x) {
	p <- p + ggplot2::theme_bw()
	p <- p + ggplot2::theme(
		panel.border = ggplot2::element_blank(),
		axis.line = ggplot2::element_blank(),
		axis.ticks = ggplot2::element_blank(),
		legend.position = "top",
		plot.title = ggplot2::element_text(hjust = 0),
		plot.caption = ggplot2::element_text(hjust = 0)
	)
	# many column names need rotating to fit
	if (n_x > 10L && n_x <= 60L) {
		p <- p + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5))
	}
	p
}


#' Internal function for dynamic UV plotting
#' @keywords internal
#' @noRd
uv_plot_dynamic_internal <- function(
	fit,
	U,
	V,
	plot_type,
	show_arrows,
	title,
	label.nodes,
	label.size,
	colors,
	highlight = NULL,
	dims = 1:2,
	nodes = "both",
	k = dim(U)[2],
	symmetric = FALSE
) {

	# colorbrewer Dark2 for small actor sets
	dark2 <- c("#1B9E77", "#D95F02", "#7570B3", "#E7298A", "#66A61E", "#E6AB02", "#A6761D", "#666666")

	n_U <- dim(U)[1]
	n_V <- if (!is.null(V)) dim(V)[1] else n_U
	n <- n_U
	n_times <- dim(U)[3]
	is_bip <- !is.null(fit) && identical(fit$mode, "bipartite")

	u_names <- rownames(U)
	if (is.null(u_names)) u_names <- paste0(if (is_bip) "R" else "S", 1:n_U)
	v_names <- if (!is.null(V)) rownames(V) else u_names
	if (is.null(v_names)) v_names <- paste0(if (is_bip) "C" else "R", 1:n_V)

	time_labels <- dimnames(U)[[3]]
	if (is.null(time_labels)) time_labels <- paste0("T", 1:n_times)

	# the two shown dimensions of each side; rank 1 gets a zero second coordinate
	.uv_dim_cols <- function(A) {
		if (is.null(A)) return(NULL)
		if (length(dims) == 2L) return(A[, dims, , drop = FALSE])
		A_pad <- array(
			0,
			dim = c(dim(A)[1], 2, dim(A)[3]),
			dimnames = list(dimnames(A)[[1]], NULL, dimnames(A)[[3]])
		)
		A_pad[, 1, ] <- A[, dims[1], ]
		A_pad
	}
	U <- .uv_dim_cols(U)
	V <- .uv_dim_cols(V)
	show_u <- nodes != "col"
	show_v <- nodes != "row" && !is.null(V) && !symmetric
	u_type <- if (is_bip) "Row" else if (symmetric) "Actor" else "Sender"
	type_title <- if (!symmetric) "Node type"
	x_lab <- paste("Dimension", dims[1])
	y_lab <- paste("Dimension", if (length(dims) == 2L) dims[2] else 2L)
	caption <- .uv_dims_caption(dims, k, NULL)
	caption <- if (length(caption) > 0L) .uv_wrap(caption)

	# one row per node and period, nodes outer, periods inner
	.uv_paths <- function(A, nm, type) {
		n_a <- dim(A)[1]
		data.frame(
			x = as.vector(t(matrix(A[, 1, ], n_a, n_times))),
			y = as.vector(t(matrix(A[, 2, ], n_a, n_times))),
			time = rep(seq_len(n_times), n_a),
			time_label = rep(time_labels, n_a),
			node = rep(nm, each = n_times),
			type = type,
			stringsAsFactors = FALSE
		)
	}

	if (plot_type == "trajectory") {
		traj_data <- rbind(
			if (show_u) .uv_paths(U, u_names, u_type),
			if (show_v) .uv_paths(V, v_names, if (is_bip) "Col" else "Receiver")
		)

		# colour by actor: the highlighted subset, else Dark2 for up to 8 actors
		n_actors <- length(unique(traj_data$node))
		if (!is.null(highlight)) {
			traj_data$highlight <- ifelse(
				traj_data$node %in% highlight,
				as.character(traj_data$node),
				"Other"
			)
			# highlighted actors first in the legend, "Other" last
			lvl <- c(intersect(unique(traj_data$node), highlight), "Other")
			traj_data$highlight <- factor(traj_data$highlight, levels = lvl)
			n_h <- length(highlight)
			h_cols <- dark2[seq_len(min(n_h, length(dark2)))]
			names(h_cols) <- highlight[seq_len(min(n_h, length(dark2)))]
			h_cols <- c(h_cols, Other = "grey75")
		}
		p <- ggplot2::ggplot(traj_data, ggplot2::aes(x = x, y = y, group = interaction(node, type))) +
			ggplot2::geom_path(
				ggplot2::aes(
					color = if (!is.null(highlight)) highlight else node,
					linetype = type
				),
				alpha = if (!is.null(highlight)) 0.4 else 0.5,
				# a period without an actor's position breaks its path; leading and trailing ones are dropped
				na.rm = TRUE
			) +
			.plot_base_theme() +
			ggplot2::coord_fixed(clip = "off") +
			.lame_aspect_limits(traj_data$x, traj_data$y) +
			ggplot2::labs(
				x = x_lab,
				y = y_lab,
				colour = if (!is.null(highlight)) "Actor" else NULL,
				linetype = type_title,
				shape = type_title
			)
		# one unit on both axes, as in the biplot: a narrow side is widened to 3/4 of the other, so
		# positions shrunk to (nearly) zero on one axis still leave a panel to draw in
		xr <- range(traj_data$x, finite = TRUE)
		yr <- range(traj_data$y, finite = TRUE)
		span <- max(diff(xr), diff(yr))
		if (is.finite(span) && span > 0) {
			widen <- function(r) mean(r) + c(-1, 1) * max(diff(r), 0.75 * span) / 2
			p <- p + ggplot2::expand_limits(x = widen(xr), y = widen(yr))
		}
		if (symmetric) p <- p + ggplot2::guides(linetype = "none", shape = "none")
		if (!is.null(caption)) p <- p + ggplot2::labs(caption = caption)
		if (!is.null(highlight)) {
			p <- p + ggplot2::scale_colour_manual(values = h_cols)
		} else if (n_actors <= 8L) {
			p <- p + ggplot2::scale_colour_manual(values = dark2[seq_len(n_actors)])
		}

		# each actor's first and last period with a position (under changing composition an actor
		# can be absent at either end), and the move between its last two
		seen <- traj_data[is.finite(traj_data$x) & is.finite(traj_data$y), ]
		# grouped by actor and side in the order they come, by their place and not by their text: a radix
		# order of names read from a file (accented, encoding not declared) stops with R's error
		seen <- seen[order(match(seen$node, unique(seen$node)), match(seen$type, unique(seen$type)), seen$time), ]
		key <- paste(seen$node, seen$type, sep = "\r")
		start_data <- seen[!duplicated(key), ]
		end_data <- seen[!duplicated(key, fromLast = TRUE), ]
		if (show_arrows) {
			last <- !duplicated(key, fromLast = TRUE)
			before <- c(last[-1L], FALSE) & c(key[-1L], "") == key
			arrow_data <- seen[last & key %in% key[before], ]
			prev_data <- seen[before, ]
			arrow_data$x_prev <- prev_data$x[match(paste(arrow_data$node, arrow_data$type, sep = "\r"), key[before])]
			arrow_data$y_prev <- prev_data$y[match(paste(arrow_data$node, arrow_data$type, sep = "\r"), key[before])]

			p <- p + ggplot2::geom_segment(
				data = arrow_data,
				ggplot2::aes(
					x = x_prev,
					y = y_prev,
					xend = x,
					yend = y,
					color = node
				),
				arrow = ggplot2::arrow(length = ggplot2::unit(0.2, "cm")),
				linewidth = 1
			)
		}

		p <- p +
			ggplot2::geom_point(
				data = start_data,
				ggplot2::aes(color = node, shape = type),
				size = 3,
				alpha = 0.5
			) +
			ggplot2::geom_point(
				data = end_data,
				ggplot2::aes(color = node, shape = type),
				size = 4
			)

		if (label.nodes && n <= 20) {
			p <- p + ggrepel::geom_text_repel(
				data = end_data,
				ggplot2::aes(label = node, color = node),
				size = label.size,
				max.overlaps = Inf
			)
		}

		if (!is.null(title)) {
			p <- p + ggplot2::ggtitle(title)
		} else {
			p <- p + ggplot2::ggtitle("UV trajectories over time")
		}

		return(p)


	} else if (plot_type == "faceted") {
		show_times <- .plot_six_periods(n_times)

		facet_data <- do.call(rbind, lapply(show_times, function(t) {
			rbind(
				if (show_u) {
					data.frame(
						x = U[, 1, t],
						y = U[, 2, t],
						node = u_names,
						time = time_labels[t],
						type = u_type,
						stringsAsFactors = FALSE
					)
				},
				if (show_v) {
					data.frame(
						x = V[, 1, t],
						y = V[, 2, t],
						node = v_names,
						time = time_labels[t],
						type = if (is_bip) "Col" else "Receiver",
						stringsAsFactors = FALSE
					)
				}
			)
		}))
		rownames(facet_data) <- NULL
		# an actor without a position in a period (absent from it under changing composition) is left
		# out of that period's panel
		placed <- is.finite(facet_data$x) & is.finite(facet_data$y)
		if (!is.null(colors) && length(colors) == nrow(facet_data)) colors <- colors[placed]
		facet_data <- facet_data[placed, , drop = FALSE]

		p <- ggplot2::ggplot(facet_data, ggplot2::aes(x = x, y = y)) +
			ggplot2::geom_point(
				ggplot2::aes(
					color = if (!is.null(colors)) colors else type,
					shape = type
				),
				size = 2
			) +
			# coord_fixed() needs fixed facet scales
			ggplot2::facet_wrap(~time, scales = "fixed") +
			.plot_base_theme(strips = TRUE) +
			ggplot2::coord_fixed(clip = "off") +
			.lame_aspect_limits(facet_data$x, facet_data$y) +
			ggplot2::labs(
				x = x_lab,
				y = y_lab,
				colour = if (is.null(colors)) type_title else NULL,
				shape = type_title
			)
		if (symmetric) p <- p + ggplot2::guides(shape = "none")
		if (symmetric && is.null(colors)) p <- p + ggplot2::guides(colour = "none")
		if (!is.null(caption)) p <- p + ggplot2::labs(caption = caption)

		if (label.nodes && n <= 10) {
			p <- p + ggrepel::geom_text_repel(
				ggplot2::aes(label = node),
				size = label.size * 0.8,
				max.overlaps = Inf
			)
		}

		if (!is.null(title)) {
			p <- p + ggplot2::ggtitle(title)
		} else {
			p <- p + ggplot2::ggtitle("UV positions over time")
		}

		return(p)
	}
}

# limits that keep a fixed-aspect panel from collapsing: each axis spans at least three quarters of the
# wider one (a rank-one or constant coordinate has no spread of its own), and a single point spans one
.lame_aspect_limits <- function(x, y) {
	x <- x[is.finite(x)]; y <- y[is.finite(y)]
	if (!length(x) || !length(y)) return(NULL)
	xr <- range(x); yr <- range(y)
	span <- max(diff(xr), diff(yr))
	if (!is.finite(span) || span <= 0) span <- 1
	widen <- function(r) mean(r) + c(-1, 1) * max(diff(r), 0.75 * span) / 2
	ggplot2::expand_limits(x = widen(xr), y = widen(yr))
}
