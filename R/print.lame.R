#' Print method for LAME objects
#'
#' Provides a concise print output for fitted LAME models. When the fit has
#' two or more dynamic effects active simultaneously
#' (\code{dynamic_uv + dynamic_ab + dynamic_beta} in any
#' combination), a
#' compact joint table summarising the AR(1) hyperparameters of each
#' dynamic block is printed instead of a separate paragraph per component.
#' \code{compact = FALSE} gives the long form, one line per dynamic block.
#' A fit that stores no posterior draws (\code{max_seconds} elapsed before the
#' first stored draw) prints its dimensions and says so.
#'
#' @param x an object of class "lame"
#' @param compact logical: when \code{TRUE} (default), use a compact joint
#'   table for fits with 2+ dynamic components; \code{FALSE} gives one line
#'   per component.
#' @param digits Number of digits of the printed estimates. Default 3.
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#' @return the lame object invisibly
#' @author Cassy Dorff, Shahryar Minhas, Tosin Salau
#' @method print lame
#' @export
#' @import cli
print.lame <- function(x, compact = TRUE, digits = 3, ...) {
	.lame_refuse_dots(list(...), "print")
	# argument checks (R/check_args.R)
	.chk_flag(compact)
	.chk_digits(digits)
	.lame_cli_stdout(.lame_print_lame_body(x, compact = compact, digits = digits))
	invisible(x)
}

# the cli output of print.lame; the method writes it to standard output
.lame_print_lame_body <- function(x, compact = TRUE, digits = 3) {
	cli::cli_h1("Longitudinal additive and multiplicative effects (LAME) model")

	n_periods <- .lame_print_structure(x)

	# the first dimension of BETA indexes draws in both 2-d and 3-d storage
	n_stored <- dim(x$BETA)[1]
	cli::cli_bullets(c(
		"*" = "Stored posterior samples: {.val {n_stored}}"
	))
	if (.lame_has_no_draws(x)) {
		cli::cli_alert_warning("No posterior draw was stored: {.arg max_seconds} elapsed before the first stored draw, so the fit has no estimates.")
		cli::cli_alert_info("Continue the chains with {.code lame_resume(fit, nscan_more = N, max_seconds = Inf)}, or refit with a larger {.arg max_seconds} or a shorter {.arg burn}.")
		return(invisible(x))
	}

	if (!is.null(x$model.name)) {
		cli::cli_bullets(c(
			"*" = "Model type: {.field {x$model.name}}"
		))
	}

	# dynamic flags come from the fit, since a static bipartite fit can also store U as a 3-d array
	is_dynamic_uv <- isTRUE(x$dynamic_uv)
	is_dynamic_ab <- isTRUE(x$dynamic_ab) || !is.null(x$a_dynamic)
	is_dynamic_beta <- isTRUE(x$dynamic_beta) || length(dim(x$BETA)) == 3L

	.lame_print_parameters(x, is_dynamic_uv, is_dynamic_ab, is_dynamic_beta)

	if (!is.null(.bound_line <- .lame_bound_share_line(x))) cli::cli_alert_info(.bound_line)
	if (!is.null(drop_line <- .lame_dropped_line(x$dropped_actors))) cli::cli_alert_info("{drop_line}")
	if (!is.null(.chain_line <- .lame_chain_print_line(x$auto_extend, x))) cli::cli_alert_info(.chain_line)

	# what the fit does not report: the effect variances and intercept of a
	# sparse panel, the intercept of a one-period cap
	for (st_ in .lame_ab_statements(x)) cli::cli_alert_info("{st_}")

	# note when a panel fit keeps U, a and b time-invariant
	if (!is.null(n_periods) && !is.na(n_periods) && n_periods > 1L &&
			!is_dynamic_uv && !is_dynamic_ab && !is_dynamic_beta) {
		cli::cli_alert_info(c(
			"Static fit: {.code U}, {.code V}, {.code a} and {.code b} are shared across the {n_periods} periods. ",
			"{.code dynamic_uv = TRUE} and {.code dynamic_ab = TRUE} let them vary over time."
		))
	}

	.lame_print_dynamic(x, compact, digits, is_dynamic_uv, is_dynamic_ab, is_dynamic_beta)

	.lame_print_coef_means(x, digits)
	cli::cli_alert_info("Use {.code summary(object)} for detailed results")

	invisible(x)
}

# the period count and network dimensions of print.lame(), with the actors per period under a
# changing composition; returns the number of periods
.lame_print_structure <- function(x) {
	# number of periods, from n_time or else the stored responses
	n_periods <- x$n_time
	if (is.null(n_periods)) {
		n_periods <- if (is.array(x$Y) && length(dim(x$Y)) == 3L) dim(x$Y)[3]
		else if (is.list(x$Y)) length(x$Y)
		else NA_integer_
	}
	# row and column counts, so a bipartite fit prints nA x nB
	n_row <- NULL; n_col <- NULL
	if (is.array(x$Y) && length(dim(x$Y)) == 3L) {
		n_row <- dim(x$Y)[1]; n_col <- dim(x$Y)[2]
	} else if (is.list(x$Y) && length(x$Y) > 0) {
		n_row <- nrow(x$Y[[1]]); n_col <- ncol(x$Y[[1]])
	}
	if (!is.null(n_row)) {
		cli::cli_h3("Network structure")
		mode_str <- if (identical(x$mode, "bipartite")) " (bipartite)" else ""
		# under a changing composition the stored network spans every actor; the periods hold fewer
		per_period <- .lame_period_sizes(x)
		changing <- !is.null(per_period) && (any(per_period[, 1L] < n_row) || any(per_period[, 2L] < n_col))
		cli::cli_bullets(c(
			"*" = "Time periods: {.val {n_periods}}",
			"*" = if (changing) {
				"Network dimensions: {.val {n_row}} x {.val {n_col}} actors in all{mode_str}; the composition changes over the periods"
			} else "Network dimensions: {.val {n_row}} x {.val {n_col}} per period{mode_str}"
		))
		if (changing) {
			rng <- function(v) if (min(v) == max(v)) as.character(min(v)) else paste(min(v), "to", max(v))
			cli::cli_bullets(c("*" = if (identical(x$mode, "bipartite")) {
				"Actors per period: {rng(per_period[, 1L])} row and {rng(per_period[, 2L])} column actors"
			} else "Actors per period: {rng(per_period[, 1L])}"))
		}
	}
	n_periods
}

# the model-parameter bullets of print.lame(): coefficients, dynamic coefficient blocks, the
# multiplicative term and dynamic additive effects
.lame_print_parameters <- function(x, is_dynamic_uv, is_dynamic_ab, is_dynamic_beta) {
	cli::cli_h3("Model parameters")
	param_info <- character()
	n_coef <- if (length(dim(x$BETA)) == 3L) dim(x$BETA)[2] else ncol(x$BETA)
	param_info <- c(param_info, "*" = "Regression coefficients: {.val {n_coef}}")
	if (is_dynamic_beta) {
		n_dyn <- if (!is.null(x$beta_dynamic_mask)) sum(x$beta_dynamic_mask) else NA_integer_
		grp_str <- if (!is.null(x$beta_dynamic_groups))
			paste(unique(x$beta_dynamic_groups[x$beta_dynamic_groups != ""]), collapse = ", ")
		else ""
		if (isTRUE(x$dynamic_intercept_from_ab)) grp_str <- paste0(grp_str, "; intercept dynamic under dynamic_ab")
		kind_txt <- .lame_beta_kind_text(.lame_beta_block_kinds(x))
		if (!is.null(kind_txt)) grp_str <- paste0(grp_str, "; kind ", kind_txt)
		param_info <- c(
			param_info,
			"*" = "Dynamic regression coefficients: {.val {n_dyn}}{if (nzchar(grp_str)) paste0(' (blocks: ', grp_str, ')') else ''}"
		)
	}

	rank_txt <- .lame_rank_text(x)
	# exact: a fit of rank 0 has no U, and U_fit would match UVPM
	U_fit <- x[["U", exact = TRUE]]
	if (!length(U_fit)) U_fit <- NULL
	# a two-mode fit of rank 0 keeps placeholder positions, which are not effects
	rr <- c(x[["R_row", exact = TRUE]], x[["R_col", exact = TRUE]])
	if (length(rr) == 2L && is.numeric(rr) && all(rr == 0)) U_fit <- NULL
	if (!is.null(U_fit) && !is.null(rank_txt)) {
		# unequal bipartite ranks give a product of the smaller rank
		param_info <- c(
			param_info,
			"*" = if (is_dynamic_uv) {
				"Multiplicative effects: {rank_txt} {.emph (dynamic over {dim(U_fit)[3]} periods)}"
			} else "Multiplicative effects: {rank_txt}"
		)
	} else if (!is.null(U_fit)) {
		if (is_dynamic_uv) {
			R <- dim(U_fit)[2]
			Tn <- dim(U_fit)[3]
			param_info <- c(
				param_info,
				"*" = "Multiplicative effects: {.val {R}}-dimensional {.emph (dynamic over {Tn} periods)}"
			)
		} else {
			param_info <- c(
				param_info,
				"*" = "Multiplicative effects: {.val {ncol(U_fit)}}-dimensional"
			)
		}
	}
	if (is_dynamic_ab) {
		param_info <- c(
			param_info,
			"*" = "Additive effects: {.emph dynamic} (per-actor level plus AR(1) deviation)"
		)
	}

	if (isTRUE(x$rho_no_pairs)) param_info <- c(param_info, "*" = .lame_rho_no_pairs_text)
	cli::cli_bullets(param_info)
}

# the hyperparameters of the dynamic components of print.lame(): a table when two or more are active
# and compact, else one line per component, and the long-run means of the ar1 coefficient paths
.lame_print_dynamic <- function(x, compact, digits, is_dynamic_uv, is_dynamic_ab, is_dynamic_beta) {
	# the snap kind's reset rate
	pi_snap_shown <- identical(x$dynamic_uv_kind, "snap") && is.numeric(x$pi_snap) &&
		length(x$pi_snap) > 0L
	# a bipartite fit trades scale between the paths and G at no cost to the predictor, so the prior
	# sets its innovation sd
	uv_sd_note <- if (identical(x$mode, "bipartite")) " (set by the prior; G carries the scale)" else ""
	# compact table when two or more dynamic components are active, else (and under compact = FALSE)
	# one line per component
	n_dyn <- sum(c(is_dynamic_uv, is_dynamic_ab, is_dynamic_beta))
	if (n_dyn >= 1L) {
		.qfmt <- function(v) {
			if (is.null(v) || length(v) == 0L) return("")
			# the posterior mean and 95% interval of the draws, the statistic summary() and the fit's field give
			v <- as.numeric(v)
			q <- stats::quantile(v, c(0.025, 0.975), na.rm = TRUE)
			sprintf("%.*f [%.*f, %.*f]", digits, mean(v, na.rm = TRUE), digits, q[1L], digits, q[2L])
		}
		# the coefficient blocks (draws by block): one value when the blocks share it, else each block by name,
		# as summary() and the fit's fields give them
		.bfmt <- function(M) {
			if (!is.matrix(M)) {
				if (length(M) > 1L && !is.null(names(M))) return(paste(sprintf("%s %.*f", names(M), digits, as.numeric(M)), collapse = "; "))
				return(.qfmt(M))
			}
			if (ncol(M) == 0L) return("")
			if (ncol(M) == 1L || isTRUE(all(M == M[, 1L]))) return(.qfmt(M[, 1L]))
			nm <- colnames(M) %||% paste0("block ", seq_len(ncol(M)))
			paste(paste0(nm, " ", apply(M, 2, .qfmt)), collapse = "; ")
		}
		if (isTRUE(compact) && n_dyn >= 2L) {
			cli::cli_h3("Dynamic components")
			rows <- list()
			if (is_dynamic_uv) {
				rows[[length(rows) + 1L]] <- data.frame(
					component = "U/V",
					dim = if (!is.null(x$U)) dim(x$U)[2] else NA_integer_,
					rho = .qfmt(x$rho_uv),
					sigma_innov = if (isTRUE(x$symmetric)) "sqrt(1 - rho^2) (gauge)" else paste0(
						.qfmt(x$sigma_uv),
						uv_sd_note
					),
					stringsAsFactors = FALSE
				)
			}
			if (is_dynamic_ab) {
				rows[[length(rows) + 1L]] <- data.frame(
					component = "a/b",
					dim = if (!is.null(x$APM)) length(x$APM) else NA_integer_,
					rho = .qfmt(x$rho_ab),
					sigma_innov = .qfmt(x$sigma_ab),
					stringsAsFactors = FALSE
				)
			}
			if (is_dynamic_beta) {
				n_dyn_beta <- if (!is.null(x$beta_dynamic_mask))
					sum(x$beta_dynamic_mask) else NA_integer_
				hyper_beta <- .lame_print_beta_hyper(x)
				rb <- hyper_beta$rho
				sb <- hyper_beta$sigma
				rows[[length(rows) + 1L]] <- data.frame(
					component = "beta",
					dim = n_dyn_beta,
					# blocks with no ar1 kind have no persistence to report
					rho = if (is.null(rb)) {
						paste0("none (", .lame_beta_kind_text(.lame_beta_block_kinds(x)) %||% "path", ")")
					} else .bfmt(rb),
					sigma_innov = .bfmt(sb),
					stringsAsFactors = FALSE
				)
			}
			if (length(rows) > 0L) {
				tbl <- do.call(rbind, rows)
				cli::cli_verbatim(utils::capture.output(print(tbl, row.names = FALSE)))
				cli::cli_alert_info("{.field sigma_innov} columns are AR(1) innovation SDs (not marginal/stationary SDs).")
				if (pi_snap_shown) {
					pi_txt <- .qfmt(x$pi_snap)
					cli::cli_alert_info("Reset rate {.code pi_snap}: {pi_txt}.")
				}
			}
		} else if (n_dyn >= 1L) {
			# the long form: each dynamic component's AR(1) hyperparameters, one line each
			hp <- character()
			if (is_dynamic_uv) {
				hp <- c(
					hp,
					"*" = paste0(
						"Latent positions AR(1): rho_uv ",
						.qfmt(x$rho_uv),
						if (isTRUE(x$symmetric)) ", innovation sd sqrt(1 - rho_uv^2) (gauge)" else paste0(
							", innovation sd ",
							.qfmt(x$sigma_uv),
							uv_sd_note
						),
						if (pi_snap_shown) paste0(", reset rate pi_snap ", .qfmt(x$pi_snap)) else ""
					)
				)
			}
			if (is_dynamic_ab) {
				hp <- c(
					hp,
					"*" = paste0(
						"Additive effects AR(1): rho_ab ",
						.qfmt(x$rho_ab),
						", innovation sd ",
						.qfmt(x$sigma_ab)
					)
				)
			}
			if (is_dynamic_beta) {
				hyper_beta <- .lame_print_beta_hyper(x)
				rb <- hyper_beta$rho
				sb <- hyper_beta$sigma
				hp <- c(hp, "*" = if (is.null(rb)) {
					paste0(
						"Coefficient path (",
						.lame_beta_kind_text(.lame_beta_block_kinds(x)) %||% "path",
						"): innovation sd ",
						.bfmt(sb)
					)
				} else paste0("Coefficient AR(1): rho_beta ", .bfmt(rb), ", innovation sd ", .bfmt(sb)))
			}
			if (length(hp) > 0L) {
				cli::cli_h3("AR(1) hyperparameters")
				cli::cli_bullets(hp)
			}
		}
		# long-run means of the ar1 coefficient paths, toward which their forecasts revert
		if (is_dynamic_beta && is.matrix(x$MU_BETA) && ncol(x$MU_BETA) > 0L) {
			mu_txt <- vapply(
				colnames(x$MU_BETA),
				function(k) paste0("Long-run mean mu_beta[", k, "]: ", .qfmt(x$MU_BETA[, k])),
				character(1)
			)
			cli::cli_bullets(stats::setNames(unname(mu_txt), rep("*", length(mu_txt))))
		}
	}
}

# the hyperparameters of the coefficient paths that print.lame() shows: `rho`, the AR(1) blocks of the
# RHO_BETA draws (NULL when no block is AR(1)) or x$rho_beta when there are no draws, and `sigma`, the
# SIGMA_BETA draws or x$sigma_beta
.lame_print_beta_hyper <- function(x) {
	rb <- if (!is.null(x$RHO_BETA)) {
		rb_ar1 <- .lame_rho_beta_ar1(x)
		if (is.matrix(rb_ar1) && ncol(rb_ar1) > 0L) rb_ar1 else NULL
	} else x$rho_beta
	sb <- if (!is.null(x$SIGMA_BETA)) x$SIGMA_BETA else x$sigma_beta
	list(rho = rb, sigma = sb)
}

# write the cli output of a display method to standard output, keeping its styling,
# so capture.output(), sink() and knitr see it
.lame_cli_stdout <- function(expr) {
	lines <- cli::cli_fmt(expr)
	if (length(lines)) cli::cat_line(lines)
	invisible(NULL)
}

# rows and columns of each period of the data as given (fit$data_print), one row per period; NULL for
# data given as one array (one composition) or a fit without the record
.lame_period_sizes <- function(x) {
	dp <- x[["data_print", exact = TRUE]]
	dp <- if (is.list(dp)) dp[["Y"]] else NULL
	if (!is.list(dp) || !is.null(dp[["dim"]]) || length(dp) < 2L) return(NULL)
	d <- lapply(dp, function(p) if (is.list(p)) p[["dim"]] else NULL)
	if (any(vapply(d, length, integer(1L)) < 2L)) return(NULL)
	do.call(rbind, lapply(d, function(v) as.integer(v[1:2])))
}
