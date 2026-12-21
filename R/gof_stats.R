#' Goodness of fit statistics
#'
#' Calculates goodness of fit statistics for relational data matrices,
#' evaluating second-order (dyadic) and third-order (triadic) dependence
#' patterns. Can handle both unipartite and bipartite networks.
#'
#' @usage gof_stats(Y, mode = NULL, custom_gof = NULL, family = NULL)
#' @param Y a relational data matrix. For unipartite networks, a square n x n
#'   matrix where Y\\[i,j\\] represents the relationship from node i to node j.
#'   For bipartite networks, an nA x nB matrix where Y\\[i,j\\]
#'   represents the relationship from node i in set A to node j in set B.
#'   Missing values (NA) are allowed: a statistic is computed from the observed
#'   cells, and a network without an observed cell returns \code{NA} for every statistic.
#' @param mode character string specifying the network type: "unipartite" or "bipartite".
#'   If NULL (default), attempts to infer from matrix dimensions (rectangular = bipartite,
#'   square = unipartite). Note: square bipartite networks must specify mode="bipartite".
#' @param family optional outcome family, passed to bipartite diagnostics.
#'   Gaussian outcomes use \code{four.cycle.dep}, the mean standardized
#'   product around fully observed rectangles; see Details.
#' @param custom_gof optional function or list of functions to compute custom GOF statistics.
#'   Each function should take Y as input and return a named numeric value or vector.
#'   Custom statistics will be added to the standard statistics. Anything else
#'   (a number, a name) is refused, as in the fits.
#' @return A named numeric vector containing goodness-of-fit statistics.
#'   For unipartite networks:
#'   \describe{
#'     \item{sd.rowmean}{Standard deviation of row means. Measures the
#'       heterogeneity in out-degree centrality (sender effects).}
#'     \item{sd.colmean}{Standard deviation of column means. Measures the
#'       heterogeneity in in-degree centrality (receiver effects).}
#'     \item{dyad.dep}{Dyadic dependence/reciprocity correlation.}
#'     \item{cycle.dep}{Cyclic/transitive triadic dependence.}
#'     \item{trans.dep}{Transitive triadic dependence.}
#'   }
#'   For bipartite networks:
#'   \describe{
#'     \item{sd.rowmean}{Standard deviation of row means (sender heterogeneity).}
#'     \item{sd.colmean}{Standard deviation of column means (receiver heterogeneity).}
#'     \item{four.cycles}{Count of four-cycles in the bipartite network of ties
#'       (nonzero cells; for an ordinal response, cells above the lowest category
#'       observed in that network (period)): two row nodes that both connect to the
#'       same two column nodes. The count does not depend on how ordinal
#'       categories are coded.}
#'     \item{four.cycle.dep}{For Gaussian outcomes (\code{family = "normal"}),
#'       weighted dependence over complete observed rectangles, as defined in
#'       Details. Replaces the count.}
#'   }
#'
#'   If custom_gof is provided, additional statistics will be included with their
#'   user-specified names.
#'
#'   \strong{Naming note.} The columns above are the internal names used by
#'   \code{gof_stats()} and stored on \code{fit$GOF}. \code{\link{gof_plot}}
#'   exposes a shorter user-facing alias for some of them; the mapping is:
#'   \tabular{ll}{
#'     \strong{internal (this column)} \tab \strong{gof_plot alias} \cr
#'     \code{sd.rowmean}               \tab \code{sd.row}           \cr
#'     \code{sd.colmean}               \tab \code{sd.col}           \cr
#'     \code{dyad.dep}                 \tab \code{dyad.dep}         \cr
#'     \code{cycle.dep}                \tab \code{triad.dep}        \cr
#'     \code{trans.dep}                \tab \code{trans.dep}        \cr
#'     \code{four.cycles} (bipartite)  \tab \code{four.cycles}      \cr
#'   }
#' @details
#' The function computes network statistics that capture different aspects of
#' network structure beyond simple density. These statistics are particularly
#' useful for:
#' \itemize{
#'   \item Model checking: comparing observed statistics to those from simulated networks
#'   \item Model selection: choosing between models that better capture network dependencies
#'   \item Descriptive analysis: summarizing key structural features of the network
#' }
#'
#' For bipartite networks with square dimensions (nA = nB), you must explicitly
#' specify mode="bipartite" to ensure correct statistics are calculated.
#'
#' For Gaussian outcomes, \code{four.cycle.dep} is the mean product of
#' four globally centered, sample-standardized values around each fully
#' observed rectangle. It measures dependence among edge magnitudes.
#' It returns \code{NA} when no complete rectangle is observed or the
#' observed values have zero variance. Missing cells are not zeros.
#' A nonzero-edge count is unsuitable for Gaussian predictive checks:
#' continuous draws are nonzero almost surely, so fixing the observation
#' mask fixes their four-cycle count regardless of model fit.
#'
#' Missing values in Y are handled by pairwise deletion for correlations and
#' are excluded from matrix products in triadic calculations.
#' @author Cassy Dorff, Shahryar Minhas, Tosin Salau
#' @examples
#'
#' data(YX_nrm)
#'
#' # Auto-detect unipartite
#' gof_stats(YX_nrm$Y)
#'
#' # Bipartite (rectangular) networks are auto-detected; mode can also
#' # be given explicitly (required when a bipartite network is square)
#' Y_bip <- matrix(rnorm(120), 10, 12)
#' gof_stats(Y_bip, mode = "bipartite", family = "normal")
#'
#' # Custom GOF function
#' my_stat <- function(Y) { c(my_measure = sum(Y > 0, na.rm = TRUE)) }
#' gof_stats(YX_nrm$Y, custom_gof = my_stat)
#'
#' @export gof_stats
gof_stats <- function(Y, mode = NULL, custom_gof = NULL, family = NULL) {
	if (is.character(family)) family <- unname(family)
	# the check of the fits: a function or a list of functions, each returning numbers on Y
	Y <- .chk_one_network(Y)
	.chk_fit_specs$custom_gof(custom_gof, "custom_gof", environment())
	.chk_custom_gof_obs(custom_gof, Y)

	if (is.null(mode)) {
		if (nrow(Y) != ncol(Y)) {
			mode <- "bipartite"
		} else {
			mode <- "unipartite"
			if (!isTRUE(.lame_state$gof_stats_msg_shown)) {
				cli::cli_inform(paste0(
					"Note: Square matrix assumed to be unipartite. ",
					"Use mode='bipartite' for square bipartite networks."
				))
				.lame_state$gof_stats_msg_shown <- TRUE
			}
		}
	} else {
		mode <- .chk_choice(mode, c("unipartite", "bipartite"))
	}

	if (mode == "bipartite") {
		standard_gof <- gof_stats_bipartite(Y, warn_square = FALSE, family = family)
	} else {
		# rows that name the columns' actors in another order are read by name
		Y <- .lame_rows_as_cols(Y)
		standard_gof <- gof_stats_unipartite(Y)
	}

	gof_result <- standard_gof
	if (is.function(custom_gof)) {
		gof_result <- c(standard_gof, .custom_gof_value(custom_gof, Y))
	} else if (is.list(custom_gof)) {
		for (i in seq_along(custom_gof)) {
			stat_result <- .custom_gof_value(custom_gof[[i]], Y, 1L)
			stat_name <- names(custom_gof)[i]
			if (is.null(stat_name) || stat_name == "") {
				stat_name <- paste0("custom", i)
			}
			names(stat_result) <- stat_name
			gof_result <- c(gof_result, stat_result)
		}
	}

	return(gof_result)
}
