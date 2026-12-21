#' Print method for AME model objects
#'
#' @description
#' Displays a formatted summary of a fitted AME (Additive and Multiplicative Effects) model.
#' This method provides a concise overview of model structure, parameter estimates,
#' and goodness-of-fit statistics without generating new data.
#'
#' @param x an object of class "ame" from fitting an AME model
#' @param compact logical; the print has one form, which both values give.
#' @param digits number of digits of the posterior means of the coefficients
#'   (default 3).
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#'
#' @return Invisibly returns the input object (for method chaining)
#'
#' @details
#' The print method displays:
#' \itemize{
#'   \item Model type (unipartite/bipartite, symmetric/asymmetric)
#'   \item Network dimensions and observation count
#'   \item Family and link function used
#'   \item Number of MCMC iterations
#'   \item Parameter counts for regression coefficients and latent factors
#'   \item Basic convergence diagnostics if available
#' }
#'
#' Unlike \code{simulate}, this method only formats existing results
#' for display and does not perform any new computations or data generation.
#'
#' @examples
#' \donttest{
#' # Fit model
#' data(YX_nrm)
#' # chains = 1 keeps the example short; the default runs two chains and compares them
#' fit <- ame(YX_nrm$Y, Xdyad = YX_nrm$X, R = 2,
#'            nscan = 100, burn = 10, odens = 1, verbose = FALSE, chains = 1)
#'
#' # Display summary
#' print(fit)
#' }
#'
#' @author Cassy Dorff, Shahryar Minhas, Tosin Salau
#'
#' @seealso
#' \code{\link{summary.ame}} for detailed summaries,
#' \code{\link{simulate.ame}} for generating new networks,
#' \code{\link{predict.ame}} for predictions
#' @method print ame
#' @export
print.ame <- function(x, compact = TRUE, digits = 3, ...) {
	.lame_refuse_dots(list(...), "print")
	# argument checks (R/check_args.R)
	.chk_flag(compact)
	.chk_digits(digits)
	.lame_cli_stdout({
		cli::cli_h1("Additive and multiplicative effects (AME) model")

		# number of actors
		if (!is.null(x$n)) {
			n <- x$n
		} else if (!is.null(x$APM)) {
			n <- length(x$APM)
		} else if (!is.null(x[["Y", exact = TRUE]])) {
			n <- nrow(x[["Y", exact = TRUE]])
		} else {
			n <- NA
		}

		# bipartite dimensions; identical() handles a fit without $mode, and the
		# exact lookup keeps $Y from partial-matching $YPM
		if (identical(x$mode, "bipartite") && !is.null(x[["Y", exact = TRUE]])) {
			n_row <- nrow(x[["Y", exact = TRUE]])
			n_col <- ncol(x[["Y", exact = TRUE]])
		} else {
			n_row <- n
			n_col <- n
		}
		n_stored <- nrow(x$BETA)
		cli::cli_h3("Network structure")
		cli::cli_bullets(c(
			"*" = "Network dimensions: {.val {n_row}} x {.val {n_col}}",
			"*" = "Stored posterior samples: {.val {n_stored}}"
		))

		config_info <- character()
		if (!is.null(x$model.name)) {
			config_info <- c(config_info, "*" = "Model name: {.field {x$model.name}}")
		}
		config_info <- .lame_family_mode_info(x, config_info)
		if (!is.null(x$symmetric)) {
			config_info <- c(config_info, "*" = "Symmetric: {.val {x$symmetric}}")
		}
		if (isTRUE(x$dynamic_uv)) {
			config_info <- c(config_info, "*" = "Dynamic latent positions: {.code dynamic_uv = TRUE}")
		}
		if (isTRUE(x$dynamic_ab)) {
			config_info <- c(config_info, "*" = "Dynamic additive effects: {.code dynamic_ab = TRUE}")
		}
		if (length(config_info)) {
			cli::cli_h3("Model configuration")
			cli::cli_bullets(config_info)
		}

		cli::cli_h3("Model parameters")
		param_info <- c("*" = "Regression coefficients: {.val {ncol(x$BETA)}}")

		# a bipartite network has rows and columns, not senders and receivers; a symmetric one has one
		# nodal effect per actor
		bip <- identical(x$mode, "bipartite")
		if (isTRUE(x$symmetric)) {
			if (isTRUE(x$rvar) || isTRUE(x$cvar)) param_info <- c(param_info, "*" = "Nodal effects: enabled")
		} else {
			if (isTRUE(x$rvar)) {
				param_info <- c(param_info, "*" = if (bip) "Row effects: enabled" else "Row/sender effects: enabled")
			}
			if (isTRUE(x$cvar)) {
				param_info <- c(param_info, "*" = if (bip) "Column effects: enabled" else "Column/receiver effects: enabled")
			}
		}
		if (isTRUE(x$dcor) && !isTRUE(x$symmetric)) {
			param_info <- c(param_info, "*" = "Dyadic correlation: enabled")
		} else if (isTRUE(x$rho_no_pairs)) {
			param_info <- c(param_info, "*" = .lame_rho_no_pairs_text)
		}

		if (!is.null(x$R) && x$R > 0) {
			# unequal bipartite ranks give a product of the smaller rank
			rank_txt <- .lame_rank_text(x)
			param_info <- c(param_info, "*" = if (is.null(rank_txt)) {
				"Multiplicative effects dimension: {.val {x$R}}"
			} else "Multiplicative effects: {rank_txt}")
		}
		cli::cli_bullets(param_info)

		# statements on what the fit does not report (.lame_ab_statements)
		for (st_ in .lame_ab_statements(x)) cli::cli_alert_info("{st_}")

		if (!is.null(drop_line <- .lame_dropped_line(x$dropped_actors))) cli::cli_alert_info("{drop_line}")
		if (!is.null(.chain_line <- .lame_chain_print_line(x$auto_extend, x))) cli::cli_alert_info(.chain_line)

		.lame_print_coef_means(x, digits)
		cli::cli_alert_info("Use {.code summary(object)} for detailed results")
	})
	invisible(x)
}

# what the intercept of a fit is (R121, ?lame), from the field intercept_level that every fit and its
# summary carry: lame() and its fast routes centre the actor effects over the observed actors and report
# their level ("observed"); ame() and its fast route report the population intercept ("population").
# A fit made before the field existed is read by its class
.lame_intercept_level <- function(x) {
	x[["intercept_level"]] %||%
		if (inherits(x, c("lame", "lame_als", "summary.lame", "summary.lame_dynamic_als"))) "observed" else "population"
}

# the sentence on the intercept that print() and summary() of every fit give; NULL for a fit without an
# intercept or without actor effects
.lame_intercept_sentence <- function(x) {
	b <- x[["BETA"]]
	coef_nms <- c(if (length(dim(b)) == 3L) dimnames(b)[[2L]] else colnames(b), rownames(x[["beta"]]),
		names(x[["coefficients"]]), rownames(x[["coefficients"]]))
	eff_nms <- c(colnames(x[["VC"]]), names(x[["VC"]]), rownames(x[["variance"]]), rownames(x[["vc_table"]]))
	if (!any(grepl("^intercept", coef_nms)) || !any(c("va", "vb") %in% eff_nms)) return(NULL)
	if (identical(.lame_intercept_level(x), "observed")) {
		return("The actor effects have mean zero over the observed actors, and the intercept is their level.")
	}
	# a fast fit with a latent product folds the product's grand, row and column means into the
	# intercept and the effects, as the sampler's draws carry them
	if (isTRUE(x[["report_fold"]]) || !is.null(x[["eb"]][["report_fold"]])) {
		return("The intercept, a and b carry the grand, row and column means of the latent product, as ame() reports them; fit$eb$population keeps the population intercept.")
	}
	"The actor effects are not re-centred, and the intercept is the population intercept."
}

# the posterior means of the regression coefficients rounded to digits (coef(), a coefficient by
# period matrix for dynamic coefficients): the estimates the print of a sampler fit shows
.lame_print_coef_means <- function(x, digits) {
	if (.lame_has_no_draws(x) || is.null(x$BETA) || !length(est <- stats::coef(x))) return(invisible(NULL))
	cli::cli_h3("Regression coefficients (posterior mean)")
	cli::cli_verbatim(utils::capture.output(print(round(est, digits))))
	if (!is.null(s <- .lame_intercept_sentence(x))) cli::cli_bullets(c(" " = s))
	invisible(NULL)
}
