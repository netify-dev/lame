#' Run AME model with multiple parallel chains
#'
#' \code{ame_parallel(Y, n_chains = k, ...)} is \code{ame(Y, chains = k, ...)}:
#' the same chains (seeds \code{seed + 1000 * (k - 1)}), the same drift check,
#' between-chain gate and extensions, and the same pooled fit. It is kept for the
#' older argument names; \code{combine_method = "list"} returns the fits of the
#' chains instead of the pooled fit.
#'
#' @param Y Network data matrix
#' @param n_chains Number of chains to run (default = 4)
#' @param cores Number of CPU cores to use: the chains run forked on Unix (one
#'   core per chain at most) and one after the other on Windows. Default is
#'   n_chains. Use 1 for sequential processing.
#' @param combine_method Method for combining chains: "pool" (default) or "list"
#' @param fitter Which fitter to use: \code{"auto"} (default; pick
#'   \code{\link{lame}} when \code{Y} is a list / 3-D array with >1 time slice,
#'   else \code{\link{ame}}), \code{"ame"} (force cross-sectional), or
#'   \code{"lame"} (force longitudinal -- required for \code{dynamic_*} flags).
#' @param ... Additional arguments passed to \code{ame()} or \code{lame()}.
#'
#' @return If combine_method = "pool": A single ame object with pooled chains
#'         (its call recorded as one of \code{ame()} and its evaluated
#'         arguments kept in \code{fit$call_values}, for \code{update()}),
#'         If combine_method = "list": A list of ame objects, one per chain.
#'         A call whose chains are not settled after the extensions returns the
#'         fit with a warning of class \code{lame_chain_unsettled} and
#'         \code{fit$auto_extend$settled = FALSE} (see \code{\link{ame}}).
#'         The pooled fit records the call as the equivalent call of
#'         \code{ame()} or \code{lame()} (\code{n_chains} as \code{chains}),
#'         so \code{update()} and \code{lame_resume()} work on it as on a fit
#'         made by those functions.
#'
#' @seealso \code{\link{lame_multi}} for the unrelated multi-\emph{panel}
#'   wrapper that fits K \emph{distinct} networks with shared regression
#'   coefficients. \code{ame_parallel} / \code{lame_parallel} run K MCMC
#'   chains of the \emph{same} model (for R-hat / ESS diagnostics);
#'   \code{lame_multi} runs one chain across K panels with pooled beta.
#'
#' @examples
#' \donttest{
#' # Run 2 chains sequentially
#' data(YX_nrm)
#' fit_parallel <- ame_parallel(YX_nrm$Y, Xdyad = YX_nrm$X,
#'                              n_chains = 2, cores = 1,
#'                              nscan = 100, burn = 10, odens = 1,
#'                              verbose = FALSE)
#' }
#'
#' @author Cassy Dorff, Shahryar Minhas, Tosin Salau
#'
#' @export
ame_parallel <- function(
	Y,
	n_chains = 4,
	cores = n_chains,
	combine_method = c("pool", "list"),
	fitter = c("auto", "ame", "lame"),
	...
) {
	# argument checks (R/check_args.R)
	.chk_count(n_chains, min = 1)
	.chk_count(cores, min = 1)
	combine_method <- .chk_choice(combine_method)
	fitter <- .chk_choice(fitter)

	combine_method <- .chk_choice(combine_method)
	fitter <- .chk_choice(fitter)

	# dispatch to lame() for longitudinal Y (a list or a 3-d array with more than one slice)
	if (fitter == "auto") {
		is_longitudinal <-
			(is.list(Y) && length(Y) > 1L) ||
			(is.array(Y) && length(dim(Y)) == 3L && dim(Y)[3] > 1L)
		fitter_name <- if (is_longitudinal) "lame" else "ame"
	} else fitter_name <- fitter

	.parallel_fit(Y, n_chains, cores, combine_method, fitter_name, list(...), match.call())
}

# the fit of ame_parallel() and lame_parallel(). the pooled fit records the user's call as the
# fitter's own (n_chains as chains), so that update() and lame_resume() evaluate it where the
# user's data live, as for a fit made by ame() or lame() directly
.parallel_fit <- function(Y, n_chains, cores, combine_method, fitter_name, dots, user_call) {
	# chains as in ame() / lame(): seeds seed + 1000 * (k - 1), the between-chain gate and the
	# single-chain extensions
	args <- c(list(Y = Y), dots)
	args$chains <- as.integer(n_chains)
	args$cores <- cores
	if (identical(combine_method, "list")) {
		prior <- args$prior %||% list()
		attr(prior, "lame_chain_list") <- TRUE
		args$prior <- prior
	}
	# a NULL argument stays a literal NULL in the call, so the fitter records the seed it draws
	# a matrix Xdyad is named by the user's expression (a symbol), as on ame() and lame()
	xd_sym <- .ae_dyad_expr_name(user_call[["Xdyad"]])
	if (!is.null(xd_sym) && (xd_sym %in% names(args) || !"Xdyad" %in% names(args))) xd_sym <- NULL
	sym_of <- function(a) if (identical(a, "Xdyad") && !is.null(xd_sym)) xd_sym else a
	cl <- as.call(c(list(as.name(fitter_name)), stats::setNames(lapply(names(args), function(a)
		if (is.null(args[[a]])) NULL else as.name(sym_of(a))), names(args))))
	env_args <- args
	names(env_args) <- vapply(names(args), sym_of, character(1L))
	out <- eval(cl, list2env(env_args, parent = asNamespace("lame")))
	if (identical(combine_method, "list") && inherits(out, "ame") && !isTRUE(out$is_combined)) {
		attr(out$prior, "lame_chain_list") <- NULL
		out$chain_id <- 1L
		out <- list(out)
	}
	if (inherits(out, "ame") && !is.null(out$call)) {
		drawn <- out$call[["seed"]]
		out$call <- .parallel_user_call(user_call, fitter_name)
		# the evaluated arguments, for update() and lame_resume() when the names in the call are
		# not reachable from where they are called
		out$call_values <- c(list(Y = Y), dots, list(chains = as.integer(n_chains), cores = cores))
		# seed = NULL: the seed the fitter drew is recorded, as ame() and lame() record it
		if ("seed" %in% names(dots) && is.null(dots$seed) && is.numeric(drawn) && length(drawn) == 1L) {
			out$call["seed"] <- list(drawn)
			out$call_values["seed"] <- list(drawn)
		}
	}
	out
}

# the user's ame_parallel() / lame_parallel() call as a call of the fitter: n_chains becomes
# chains (4 when not given, the default of these wrappers) and cores keeps its default n_chains
.parallel_user_call <- function(user_call, fitter_name) {
	cl <- as.list(user_call)
	cl[[1L]] <- as.name(fitter_name)
	names(cl)[names(cl) == "n_chains"] <- "chains"
	cl$combine_method <- NULL
	cl$fitter <- NULL
	if (is.null(cl$chains)) cl$chains <- 4L
	if (is.null(cl$cores)) cl$cores <- cl$chains
	as.call(cl)
}

#' Run LAME (longitudinal AME) with multiple parallel chains
#'
#' Thin wrapper around \code{\link{ame_parallel}} that forces
#' \code{fitter = "lame"}. Use this for longitudinal data; in particular,
#' multi-chain \code{dynamic_beta} / \code{dynamic_uv} / \code{dynamic_ab}
#' fits are reached through here. The combined fit's \code{$BETA} is a 3-D
#' array when \code{dynamic_beta} is on, and
#' \code{posterior::summarise_draws(as_draws(fit), "rhat")}
#' gives R-hat across chains for every per-period coefficient.
#'
#' @param Y Longitudinal network: list of T relational matrices, or a 3-D
#'   array \code{[n, n, T]}.
#' @param n_chains Number of parallel chains (default 4).
#' @param cores CPU cores to use (default \code{n_chains}; 1 = sequential).
#' @param combine_method \code{"pool"} (default) or \code{"list"}.
#' @param ... Additional arguments forwarded to \code{\link{lame}}, including
#'   \code{dynamic_beta}, \code{dynamic_uv}, \code{dynamic_ab}, \code{family},
#'   \code{nscan}, \code{burn}, \code{odens}, etc.
#'
#' @return Same as \code{ame_parallel}: a combined \code{lame} fit (when
#'   \code{combine_method = "pool"}) or a list of fits.
#'   The pooled fit records the call as one of \code{lame()} and keeps the
#'   evaluated arguments in \code{fit$call_values}, so \code{update()} and
#'   \code{lame_resume()} work as on a \code{lame()} fit, also where the
#'   names of the data in the call are no longer reachable.
#'
#' @examples
#' \donttest{
#' data(YX_bin_list)
#' fit_pll <- lame_parallel(lapply(YX_bin_list$Y, function(y) 1 * (y > 0)), Xdyad = YX_bin_list$X,
#'                          family = "binary", n_chains = 2, cores = 1,
#'                          nscan = 50, burn = 10, odens = 5,
#'                          dynamic_beta = "dyad", verbose = FALSE)
#' dim(fit_pll$BETA)        # [iter * n_chains, p, T]
#' fit_pll$chain_indicator  # length iter * n_chains
#' if (requireNamespace("posterior", quietly = TRUE)) {
#'   posterior::summarise_draws(posterior::as_draws(fit_pll))
#' }
#' }
#'
#' @export
lame_parallel <- function(
	Y,
	n_chains = 4,
	cores = n_chains,
	combine_method = c("pool", "list"),
	...
) {
	# argument checks (R/check_args.R)
	.chk_count(n_chains, min = 1)
	.chk_count(cores, min = 1)
	combine_method <- .chk_choice(combine_method)
	combine_method <- .chk_choice(combine_method)
	.parallel_fit(Y, n_chains, cores, combine_method, "lame", list(...), match.call())
}

#' Combine multiple AME chains
#'
#' @param chain_list List of ame fit objects from multiple chains: fits of one
#'   model on the same data that differ in \code{seed} (and, if at all, in
#'   \code{nscan}, \code{burn}, \code{odens}). Fits of different models, data
#'   or priors are refused (class \code{lame_chains_differ}); the comparison is
#'   of the fit records (\code{fit$record}). A fit that already holds several
#'   chains brings every one of them, so two fits of two chains pool to four.
#' @param diagnostics Logical; whether to compute convergence diagnostics
#'   (default TRUE). They are stored in \code{fit$diagnostics} and, as by
#'   \code{\link{compute_mcmc_diagnostics}}, shown as messages (chains, draws
#'   per chain and the between-chain verdict). \code{FALSE} computes and shows
#'   none.
#'
#' @return A single ame object with combined chains. Conditional sampler
#'   health counts are summed when every chain supplies them. The original
#'   conditional counts and joint-move diagnostics are retained in
#'   \code{sampler_diagnostics_by_chain}; move diagnostics from a single
#'   chain are not presented as pooled values. If a chain from an earlier release lacks the
#'   numerical/bound decomposition, the combined \code{sampler_health}
#'   is \code{NULL}; its available per-chain records remain accessible.
#'   The stored position draws (\code{U_samples}, \code{V_samples},
#'   \code{G_samples}, \code{U_draws}, \code{V_draws}) of every chain are
#'   rotated or reflected onto the first chain's orientation, one transform
#'   per chain, which leaves every product of positions unchanged.
#'   \code{fit$record} lists every chain with its seed and draws, and
#'   \code{\link{lame_resume}} continues each of them. The R-hat table and the
#'   extension record of the pooled fits (\code{rhat}, \code{auto_extend}) are
#'   not carried over: \code{fit$diagnostics} holds the diagnostics of the new
#'   pool.
#'
#' @examples
#' \donttest{
#' set.seed(1)
#' n <- 12
#' Y <- matrix(rnorm(n * n), n, n); diag(Y) <- NA
#' # each fit is one chain (chains = 1); combine_ame_chains() pools them
#' fit1 <- ame(Y, R = 1, nscan = 200, burn = 50, odens = 1, seed = 1, verbose = FALSE, chains = 1)
#' fit2 <- ame(Y, R = 1, nscan = 200, burn = 50, odens = 1, seed = 2, verbose = FALSE, chains = 1)
#' pooled <- combine_ame_chains(list(fit1, fit2))
#' }
#'
#' @author Cassy Dorff, Shahryar Minhas, Tosin Salau
#'
#' @export
combine_ame_chains <- function(chain_list, diagnostics = TRUE) {
	# argument checks (R/check_args.R)
	.chk_flag(diagnostics)
	.refuse_fast_fit(chain_list, "combine_ame_chains", "Use {.fn summary} for a fast fit; to pool chains fit with {.code method = \"mcmc\"} and {.code chains} above 1.")
	if (length(chain_list)) .chk_fit_list(chain_list)
	if (length(chain_list) > 1L) .lame_chains_one_model(chain_list)
	.lame_combine_chains(chain_list, diagnostics)
}

# combine_ame_chains(): the fits pooled are chains of one model on the same data, by their records
# (R/fit_record.R): the function that fitted them, every field of the resolved model and the data as
# fitted. What a chain is run with (seed, nscan, burn, odens, gof) may differ
.lame_chains_one_model <- function(chain_list, arg = "chain_list", call = parent.frame()) {
	records <- lapply(chain_list, .lame_record)
	for (j in seq_along(chain_list)[-1L]) {
		differs <- .lame_record_differs(records[[j]], records[[1L]])
		if (!identical(class(chain_list[[j]]), class(chain_list[[1L]]))) differs <- union("class", differs)
		if (length(differs)) {
			.lame_abort(c(
				"The fits in {.arg {arg}} are not chains of one model on the same data.",
				"x" = "Fit {j} differs from the first in {.field {differs}}.",
				"i" = "Chains are fits of one call that differ in {.arg seed} (and, if at all, in {.arg nscan}, {.arg burn}, {.arg odens})."
			), class = c("lame_chains_differ", "lame_bad_argument"), call = call)
		}
	}
	invisible(TRUE)
}

# the chains of one model pooled (combine_ame_chains() after its checks, and the fit functions)
.lame_combine_chains <- function(chain_list, diagnostics = TRUE) {
	n_chains <- length(chain_list)

	if (n_chains == 0) {
		.lame_abort("No chains provided")
	}

	if (n_chains == 1) {
		cli::cli_warn("Only one chain provided, returning as-is")
		return(chain_list[[1]])
	}

	chain_list <- .lame_pool_log_lik_prepare(chain_list)
	combined <- chain_list[[1]]
	combined[["log_lik_chunks"]] <- .lame_pool_log_lik_chunks(chain_list)
	combined <- .lame_pool_sampler_diagnostics(combined, chain_list)
	chain_sizes <- vapply(chain_list, function(f) dim(f[["BETA"]])[1L], integer(1))
	chain_weights <- chain_sizes / sum(chain_sizes)
	# a chain that stored no draw (max_seconds during burn-in) has weight 0 and is left out of the averages
	weighted_mean <- function(xs) {
		use <- chain_weights > 0
		Reduce(`+`, Map(function(x, w) x * w, xs[use], chain_weights[use]))
	}

	# the draws of every chain stacked, in the order of the chains
	combined <- .lame_pool_draws(combined, chain_list, n_chains)
	# the hyperparameter fields: posterior means over the pooled draws
	combined <- .lame_hyper_draw_means(combined)
	offsets <- c(0L, utils::head(cumsum(chain_sizes), -1L))
	# draw indices continue across the chains
	for (nm in c("ab_draw_index", "uv_draw_index")) {
		xs <- lapply(chain_list, `[[`, nm)
		combined[[nm]] <- if (.support_any_null(xs)) NULL else unlist(Map(`+`, xs, offsets), use.names = FALSE)
	}
	combined[["forecast_state"]] <- .lame_pool_forecast_states(chain_list, offsets)
	for (nm in c("a_dynamic", "b_dynamic", "a_level", "b_level")) {
		xs <- lapply(chain_list, `[[`, nm)
		if (!.support_any_null(xs)) combined[[nm]] <- weighted_mean(xs)
	}

	# the chains' weighted mean of field `nm`
	pool_mean <- function(nm) weighted_mean(lapply(chain_list, `[[`, nm))

	# U and V are identified only up to rotation, so the chains pool the rotation-invariant product UV'
	combined <- .lame_pool_product(combined, chain_list, weighted_mean, pool_mean)

	# symmetric fits store the multiplicative mean as ULUPM with V = NULL; pool it when every chain has one
	if (!is.null(combined[["ULUPM"]]) && !.support_any_null(lapply(chain_list, `[[`, "ULUPM"))) {
		combined[["ULUPM"]] <- pool_mean("ULUPM")
	}

	for (nm in c("APM", "BPM")) {
		if (!is.null(combined[[nm]])) combined[[nm]] <- pool_mean(nm)
	}

	# lame fits store YPM and EZ as per-period lists, ame fits as one matrix
	.avg_maybe_list <- function(items) {
		if (is.list(items[[1]]) && !is.matrix(items[[1]])) {
			T_ <- length(items[[1]])
			lapply(seq_len(T_), function(t) {
				weighted_mean(lapply(items, function(x) x[[t]]))
			})
		} else {
			weighted_mean(items)
		}
	}
	for (nm in c("YPM", "EZ")) {
		if (is.null(combined[[nm]])) next
		items <- lapply(chain_list, `[[`, nm)
		combined[[nm]] <- .avg_maybe_list(items)
		if (is.list(combined[[nm]])) names(combined[[nm]]) <- names(items[[1]])
	}
	# Poisson fitted counts at the pooled posterior means of the predictor and residual variance
	if (identical(combined[["family"]], "poisson") && !is.null(combined[["YPM"]])) {
		combined[["YPM"]] <- .poisson_fitted_from_fit(combined)
	}

	# convergence diagnostics
	if (diagnostics && !is.null(combined[["BETA"]])) {
		combined[["diagnostics"]] <- .lame_chains_diagnose(chain_list)
	} else if (!is.null(combined[["BETA"]])) {
		# without the diagnostics a chain pooled twice is still named
		.lame_chains_copies(chain_list)
	}

	# actor uncertainty combines within- and between-chain variation
	for (pair in list(
		c("APM", "APM_sd"),
		c("BPM", "BPM_sd"),
		c("a_dynamic", "a_dynamic_sd"),
		c("b_dynamic", "b_dynamic_sd")
	)) {
		means <- lapply(chain_list, `[[`, pair[1L]); sds <- lapply(chain_list, `[[`, pair[2L])
		combined[[pair[2L]]] <- if (.support_any_null(c(means, sds))) NULL else
			sqrt(pmax(
				weighted_mean(Map(function(mu, sd) mu^2 + sd^2, means, sds)) -
					combined[[pair[1L]]]^2,
				0
			))
	}
	# coordinate summaries cannot inherit one chain's uncertainty after pooling: the positions are refactored
	# from the pooled product and their sds come from the pooled draws
	combined[["U_sd"]] <- combined[["V_sd"]] <- NULL
	combined <- if (isTRUE(combined[["dynamic_uv"]])) {
		.lame_dynamic_positions(combined)
	} else {
		.lame_static_positions(combined)
	}
	if (!is.null(combined[["ALPHA"]])) combined[["alpha_post_mean"]] <- c(0, colMeans(combined[["ALPHA"]]))
	combined <- .lame_pool_theta_actor(combined, chain_list, chain_sizes, weighted_mean)
	# what a chain summarises from its own draws is summarised again over the draws of every chain: the
	# snap probabilities (from the indicator draws when they are kept, else from the chains' probabilities)
	# with their summaries, the mean path of moving coefficients and the persistence of the aligned positions
	for (sfx in c("", "_v")) {
		pk <- paste0("snap_prob", sfx); dk <- paste0("snap_draws", sfx); sk <- paste0("snap_draws_summary", sfx)
		probs <- lapply(chain_list, `[[`, pk)
		if (!is.null(combined[[dk]])) {
			combined[[pk]] <- apply(combined[[dk]], c(2, 3), mean)
			# labelled as a chain's own (actor by time)
			if (identical(dim(probs[[1L]]), dim(combined[[pk]]))) dimnames(combined[[pk]]) <- dimnames(probs[[1L]])
		} else if (!.support_any_null(probs)) {
			combined[[pk]] <- weighted_mean(probs)
		}
		sums <- lapply(chain_list, `[[`, sk)
		if (!is.null(combined[[pk]]) && !.support_any_null(sums)) {
			combined[[sk]] <- .lame_snap_summary(combined[[pk]], Reduce(`+`, lapply(sums, `[[`, "n")))
		}
	}
	if (!is.null(combined[["beta_path"]]) && length(dim(combined[["BETA"]])) == 3L)
		combined[["beta_path"]] <- apply(combined[["BETA"]], c(2, 3), mean)
	if (!is.null(combined[["rho_uv_aligned"]])) {
		rho_hat <- estimate_rho_from_U(combined[["U"]])
		combined[["rho_uv_aligned"]] <- if (is.finite(rho_hat)) as.numeric(rho_hat)
	}
	if (!is.null(combined[["snap_draws_meta"]]) && !is.null(combined[["snap_draws"]]))
		combined[["snap_draws_meta"]][["n_draws"]] <- dim(combined[["snap_draws"]])[1L]
	# which chains the pooled fit holds, from the records of the fits pooled (R/fit_record.R): a fit that
	# already pools several chains brings every one of them. The state each chain stopped in is kept for
	# lame_resume(); the R-hat table and the extension record of one run are the fit functions' to write
	combined[["record"]] <- .lame_record_pool(lapply(chain_list, .lame_record))
	combined <- .lame_record_views(combined)
	combined[["chain_start_vals"]] <- .lame_record_states(chain_list)
	combined[["rhat"]] <- NULL
	combined[["auto_extend"]] <- NULL
	# every chain's stored position draws in the first chain's orientation, after the summaries
	combined <- .lame_pool_orient(combined, chain_list)

	return(combined)
}

# combine_ame_chains(): the draws of every chain stacked in the order of the chains: BETA (bound along the
# draws when 3-D) with its chain indicator, VC, GOF (one observed row or column, then each chain's draws)
# and every saved posterior component, matching draw rows aligned
# the arrays of the chains bound along one dimension; arrays without dimnames give one without them, as a
# chain's own is (abind leaves a list of NULLs)
.lame_abind <- function(xs, along) {
	out <- abind::abind(xs, along = along)
	if (is.null(dimnames(xs[[1L]]))) dimnames(out) <- NULL
	out
}

.lame_pool_draws <- function(combined, chain_list, n_chains) {
	# stack BETA and VC across chains; a dynamic_beta BETA [n_iter, p, T] is bound along the draws
	if (!is.null(combined[["BETA"]])) {
		BETA_list <- lapply(chain_list, function(x) x[["BETA"]])
		beta_is_dyn <- length(dim(BETA_list[[1]])) == 3L
		if (beta_is_dyn) {
			combined[["BETA"]] <- .lame_abind(BETA_list, 1L)
		} else {
			combined[["BETA"]] <- do.call(rbind, BETA_list)
		}
		n_samples <- sapply(BETA_list, function(B) dim(B)[1])
		combined[["chain_indicator"]] <- rep(seq_len(n_chains), n_samples)
	}

	if (!is.null(combined[["VC"]])) {
		VC_list <- lapply(chain_list, function(x) x[["VC"]])
		combined[["VC"]] <- do.call(rbind, VC_list)
	}

	if (!is.null(combined[["GOF"]])) {
		GOF_list <- lapply(chain_list, function(x) x[["GOF"]])
		# one observed column or row, then the simulated draws of every chain
		if (is.list(GOF_list[[1]]) && !is.matrix(GOF_list[[1]])) {
			combined[["GOF"]] <- lapply(names(GOF_list[[1]]), function(nm) {
				do.call(
					cbind,
					c(
						list(GOF_list[[1]][[nm]][, 1L, drop = FALSE]),
						lapply(GOF_list, function(g) g[[nm]][, -1L, drop = FALSE])
					)
				)
			})
			names(combined[["GOF"]]) <- names(GOF_list[[1]])
		} else {
			combined[["GOF"]] <- do.call(
				rbind,
				c(
					list(GOF_list[[1]][1L, , drop = FALSE]),
					lapply(GOF_list, function(g) g[-1L, , drop = FALSE])
				)
			)
		}
	}

	# keep matching draw rows aligned across every saved posterior component
	combined <- .support_pool_fields(
		combined, chain_list,
		c(
			"U_samples", "V_samples", "G_samples", "U_draws", "V_draws",
			"a_samples", "b_samples", "a_draws", "b_draws",
			"a_level_samples", "b_level_samples"
		),
		function(xs) .lame_abind(xs, length(dim(xs[[1L]])))
	)
	combined <- .support_pool_fields(
		combined, chain_list,
		c("rho_ab", "sigma_ab", "rho_uv", "sigma_uv", "pi_snap"),
		function(xs) unlist(xs, use.names = FALSE)
	)
	combined <- .support_pool_fields(
		combined, chain_list,
		c(
			"RHO", "VE", "RHO_BETA", "SIGMA_BETA", "MU_BETA", "RHO_ACTOR", "SIGMA_ACTOR",
			"snap_draws", "snap_draws_v", "THETA_ACTOR", "ALPHA", "log_lik", "UV_MEAN"
		),
		function(xs) if (is.null(dim(xs[[1L]]))) unlist(xs, use.names = FALSE) else .lame_abind(xs, 1L)
	)
	combined
}

# combine_ame_chains(): the pooled product mean UVPM: the chains' stored UVPM, else each chain's factor
# product (U V', U G V' two-mode, per period under dynamic_uv), averaged with `weighted_mean`; positions are
# identified only up to rotation, so the rotation-invariant product is pooled rather than the factors
.lame_pool_product <- function(combined, chain_list, weighted_mean, pool_mean) {
	if (!is.null(combined[["U"]]) && !is.null(combined[["V"]]) &&
			ncol(combined[["U"]]) > 0L && ncol(combined[["V"]]) > 0L) {
		U_list <- lapply(chain_list, function(x) x[["U"]])
		V_list <- lapply(chain_list, function(x) x[["V"]])
		# under dynamic_uv, U and V are 3-d and averaged element-wise to keep the dynamics
		u_is_dyn <- length(dim(U_list[[1]])) == 3L
		# bipartite fits pool U G V'; exact [["G"]] avoids matching GOF
		bip_G <- !is.null(chain_list[[1]][["G"]])
		G_list <- lapply(chain_list, function(x) x[["G"]])
		.slice2d <- function(A, t) matrix(A[, , t], nrow = dim(A)[1L], ncol = dim(A)[2L])
		# one chain's factor product, per period under dynamic_uv (positions are refactored from the
		# pooled product below)
		product <- function(U, V, G) {
			if (!u_is_dyn) return(if (bip_G) U %*% G %*% t(V) else U %*% t(V))
			out <- array(0, c(nrow(U), nrow(V), dim(U)[3L]))
			for (t in seq_len(dim(U)[3L])) {
				Ut <- .slice2d(U, t); Vt <- .slice2d(V, t)
				out[, , t] <- if (bip_G) Ut %*% G %*% t(Vt) else Ut %*% t(Vt)
			}
			out
		}
		# pool the stored per-chain UVPM, else the per-chain factor products
		UVPM_list <- lapply(chain_list, `[[`, "UVPM")
		combined[["UVPM"]] <- weighted_mean(
			if (!.support_any_null(UVPM_list)) UVPM_list else Map(product, U_list, V_list, G_list)
		)
	} else if (!is.null(combined[["UVPM"]])) {
		combined[["UVPM"]] <- pool_mean("UVPM")
	}
	combined
}

# combine_ame_chains(): the per-actor coefficient summaries from the pooled draws, else from each chain's mean
# and sd (the pooled mean and the sd of the pooled draws)
.lame_pool_theta_actor <- function(combined, chain_list, chain_sizes, weighted_mean) {
	if (!is.null(combined[["THETA_ACTOR"]])) {
		combined[["theta_actor_mean"]] <- apply(combined[["THETA_ACTOR"]], c(2, 3), mean)
		combined[["theta_actor_sd"]] <- apply(combined[["THETA_ACTOR"]], c(2, 3), stats::sd)
	} else {
		means <- lapply(chain_list, `[[`, "theta_actor_mean")
		sds <- lapply(chain_list, `[[`, "theta_actor_sd")
		combined[["theta_actor_mean"]] <- if (.support_any_null(means)) NULL else weighted_mean(means)
		combined[["theta_actor_sd"]] <- if (is.null(combined[["theta_actor_mean"]]) ||
				.support_any_null(sds) || sum(chain_sizes) < 2L) NULL else {
					sums <- Map(
						function(mu, sd, n) (n - 1) * sd^2 +
							n * (mu - combined[["theta_actor_mean"]])^2,
						means,
						sds,
						chain_sizes
					)
					sqrt(Reduce(`+`, sums) / (sum(chain_sizes) - 1))
				}
	}
	for (nm in c("theta_actor_mean", "theta_actor_sd")) {
		if (is.matrix(combined[[nm]])) dimnames(combined[[nm]]) <- dimnames(chain_list[[1L]][["theta_actor_mean"]])
	}
	combined
}

# rotate each chain's stored position draws to the first chain's orientation (Procrustes on the
# mean positions; signed permutation for symmetric fits), leaving U V', U G V' and U L U' unchanged
.lame_pool_orient <- function(pooled, chain_list) {
	k <- length(chain_list)
	if (k < 2L) return(pooled)
	pair <- if (!is.null(pooled[["U_draws"]]) && !is.null(pooled[["V_draws"]])) {
		c("U_draws", "V_draws")
	} else if (!is.null(pooled[["U_samples"]]) && !is.null(pooled[["V_samples"]])) {
		c("U_samples", "V_samples")
	} else return(pooled)
	bip <- identical(pooled[["mode"]], "bipartite")
	sym <- !bip && isTRUE(pooled[["symmetric"]])
	G <- if (bip) pooled[["G_samples"]]
	sizes <- vapply(chain_list, function(f) {
		A <- f[[pair[1L]]]
		if (is.null(A)) NA_integer_ else as.integer(utils::tail(dim(A), 1L))
	}, integer(1))
	U <- pooled[[pair[1L]]]
	V <- pooled[[pair[2L]]]
	nd <- length(dim(U))
	if (anyNA(sizes) || sum(sizes) != dim(U)[nd] || dim(V)[nd] != dim(U)[nd]) return(pooled)
	if (bip && !is.null(G) && dim(G)[3L] != dim(U)[nd]) return(pooled)
	R_u <- dim(U)[2L]
	R_v <- dim(V)[2L]
	if (R_u == 0L || R_v == 0L) return(pooled)
	# the draws idx along the last margin
	block <- function(A, idx) if (length(dim(A)) == 4L) A[, , , idx, drop = FALSE] else A[, , idx, drop = FALSE]
	block_col <- function(A, j) if (length(dim(A)) == 4L) A[, j, , ] else A[, j, ]
	# the chain's mean positions, the periods of a moving fit stacked as rows
	mean_rows <- function(A) {
		d <- dim(A)
		m <- rowMeans(A, dims = length(d) - 1L, na.rm = TRUE)
		if (length(d) == 4L) m <- matrix(aperm(m, c(1L, 3L, 2L)), d[1L] * d[3L], d[2L])
		matrix(m, ncol = d[2L])
	}
	# sign of each column's eigen-weight in a symmetric chain: V = U L
	weight_sign <- function(Ub, Vb) {
		w <- vapply(seq_len(R_u), function(j) sum(block_col(Ub, j) * block_col(Vb, j), na.rm = TRUE), numeric(1))
		ifelse(w < 0, -1, 1)
	}
	ends <- cumsum(sizes)
	idx1 <- seq_len(sizes[1L])
	U1 <- mean_rows(block(U, idx1))
	V1 <- mean_rows(block(V, idx1))
	s1 <- if (sym) weight_sign(block(U, idx1), block(V, idx1))
	for (j in seq_len(k)[-1L]) {
		if (sizes[j] == 0L || sizes[1L] == 0L) next
		idx <- ends[j] - sizes[j] + seq_len(sizes[j])
		Uj <- mean_rows(block(U, idx))
		Vj <- mean_rows(block(V, idx))
		if (sym) {
			Q_u <- Q_v <- .lame_orient_signed_perm(Uj, U1, weight_sign(block(U, idx), block(V, idx)), s1)
		} else if (bip && !is.null(G)) {
			Q_u <- .lame_orient_procrustes(Uj, U1)
			Q_v <- .lame_orient_procrustes(Vj, V1)
		} else if (R_u == R_v) {
			Q_u <- Q_v <- .lame_orient_procrustes(rbind(Uj, Vj), rbind(U1, V1))
		} else next
		if (isTRUE(all(Q_u == diag(R_u))) && isTRUE(all(Q_v == diag(R_v)))) next
		U <- .lame_orient_set(U, idx, .lame_orient_right(block(U, idx), Q_u))
		V <- .lame_orient_set(V, idx, .lame_orient_right(block(V, idx), Q_v))
		if (bip && !is.null(G)) {
			Gj <- block(G, idx)
			left <- array(crossprod(Q_u, matrix(Gj, R_u)), dim(Gj), dimnames(Gj))
			G <- .lame_orient_set(G, idx, .lame_orient_right(left, Q_v))
		}
	}
	pooled[[pair[1L]]] <- U
	pooled[[pair[2L]]] <- V
	if (bip && !is.null(G)) pooled[["G_samples"]] <- G
	pooled
}

# orthogonal Procrustes rotation Q minimising ||X Q - Y|| over rows finite in both, else identity
.lame_orient_procrustes <- function(X, Y) {
	ok <- rowSums(!is.finite(X)) == 0L & rowSums(!is.finite(Y)) == 0L
	M <- crossprod(X[ok, , drop = FALSE], Y[ok, , drop = FALSE])
	if (!all(is.finite(M)) || max(abs(M)) == 0) return(diag(ncol(X)))
	s <- svd(M)
	s$u %*% t(s$v)
}

# signed permutation matching the columns of X to those of Y by agreement, a column going only
# to one whose eigen-weight has the same sign
.lame_orient_signed_perm <- function(X, Y, sx, sy) {
	R <- ncol(X)
	ok <- rowSums(!is.finite(X)) == 0L & rowSums(!is.finite(Y)) == 0L
	agree <- crossprod(X[ok, , drop = FALSE], Y[ok, , drop = FALSE])
	agree[!is.finite(agree)] <- 0
	score <- ifelse(outer(sx, sy, "=="), abs(agree), -Inf)
	Q <- matrix(0, R, R)
	free_a <- free_b <- rep(TRUE, R)
	while (any(is.finite(score))) {
		best <- which(score == max(score), arr.ind = TRUE)[1L, ]
		Q[best[1L], best[2L]] <- if (agree[best[1L], best[2L]] < 0) -1 else 1
		free_a[best[1L]] <- FALSE
		free_b[best[2L]] <- FALSE
		score[best[1L], ] <- -Inf
		score[, best[2L]] <- -Inf
	}
	Q[cbind(which(free_a), which(free_b))] <- 1
	Q
}

# A (positions along its second margin) times Q on the right, for every other index
.lame_orient_right <- function(A, Q) {
	d <- dim(A)
	perm <- c(2L, seq_along(d)[-2L])
	p <- aperm(A, perm)
	out <- aperm(array(crossprod(Q, matrix(p, d[2L])), dim(p)), order(perm))
	# cells missing in the draws (an actor absent from a period) stay as stored
	na <- is.na(A)
	out[na] <- A[na]
	dimnames(out) <- dimnames(A)
	out
}

# A with its draws idx (last margin) set to B
.lame_orient_set <- function(A, idx, B) {
	if (length(dim(A)) == 4L) A[, , , idx] <- B else A[, , idx] <- B
	A
}

#' Compute MCMC convergence diagnostics for multiple chains
#'
#' @description
#' Computes R-hat and effective sample size (ESS) across two or
#' more independently-seeded chains, for both the regression coefficients
#' (\code{BETA}) and the variance components (\code{VC}). ESS is computed on
#' the pooled draws, so genuinely non-converged chains report a low ESS rather
#' than an inflated one.
#'
#' @param chain_list A list of independently seeded fits from the same model:
#'   \code{ame}/\code{lame} objects carrying \code{BETA}. Fits of different models,
#'   data or priors are refused (class \code{lame_chains_differ}). A single fit made with
#'   \code{chains} of two or more is accepted too, and its stored diagnostics are
#'   returned. In a list, a fit that holds several chains counts as that many
#'   chains.
#'
#' @return A list (class \code{c("lame_mcmc_diagnostics", "lame_list")}, whose \code{$} matches names exactly) with \code{rhat}, \code{rhat_classic}, \code{ess} (the total
#'   effective draws over all chains, the \code{ESS} column of \code{summary()}; the
#'   \code{ess} and \code{ess_chain} columns of \code{fit$rhat} count effective draws
#'   per split chain instead),
#'   \code{rhat_threshold}, \code{informative}, \code{param_names} (over
#'   \code{BETA} and \code{VC}; a fit without coefficients has its variance
#'   components alone), \code{n_chains} and \code{n_samples}.
#'
#' @details
#' \code{rhat} is the split rank-normalised R-hat of Vehtari et al. (2021), the
#' larger of the bulk and tail values, as \code{posterior::rhat()} reports it.
#' It is the statistic of the between-chain gate of \code{\link{ame}} and
#' \code{\link{lame}}, computed on the first \code{min(n_samples)} draws of
#' every chain, so for a two-chain fit it equals \code{fit$rhat} for every
#' monitored coefficient and variance component, and it is the Rhat column of
#' \code{summary()}. It is \code{NA} for a quantity that is constant in every
#' chain and for chains with fewer than 8 draws. \code{rhat_classic} is the
#' Gelman-Rubin statistic of the whole chains, without splitting or rank
#' normalisation. \code{rhat_threshold} and \code{informative} are the gate's
#' rule applied to these quantities (the threshold of each, at the family-wise
#' level over all of them, and whether the chains hold enough effective draws to
#' be compared on it; see \emph{Gate thresholds} in \code{\link{lame}}), and the
#' printed verdict names every quantity above its threshold or short of effective
#' draws.
#'
#' @examples
#' \donttest{
#' set.seed(1)
#' n <- 12
#' Y <- matrix(rnorm(n * n), n, n); diag(Y) <- NA
#' # each fit is one chain (chains = 1); compute_mcmc_diagnostics() compares them
#' fit1 <- ame(Y, R = 1, nscan = 200, burn = 50, odens = 1, seed = 1, verbose = FALSE, chains = 1)
#' fit2 <- ame(Y, R = 1, nscan = 200, burn = 50, odens = 1, seed = 2, verbose = FALSE, chains = 1)
#' diag_out <- compute_mcmc_diagnostics(list(fit1, fit2))
#' diag_out$rhat
#' }
#'
#' @author Cassy Dorff, Shahryar Minhas, Tosin Salau
#'
#' @export
compute_mcmc_diagnostics <- function(chain_list) {
	.refuse_fast_fit(chain_list, "compute_mcmc_diagnostics", "Use {.fn summary} for the estimates and standard errors of a fast fit; chain diagnostics need {.code method = \"mcmc\"}.")

	# a fit of several chains carries its diagnostics
	if (inherits(chain_list, c("ame", "lame"))) {
		if (!is.null(chain_list$diagnostics)) return(.lame_list_class(chain_list$diagnostics, "lame_mcmc_diagnostics"))
		.lame_abort(c(
			"{.arg chain_list} is a fit of one chain, which has no between-chain diagnostics.",
			"i" = "Fit with {.code chains = 2} or more, or pass a list of per-chain fits."
		))
	}

	# input contract: a list of per-chain fits, each carrying $BETA
	if (!is.list(chain_list) ||
			length(chain_list) == 0L ||
			!all(vapply(
				chain_list,
				function(x) is.list(x) && !is.null(x$BETA),
				logical(1)
			))) {
		.lame_abort(c(
			"{.arg chain_list} must be a list of fitted {.cls ame}/{.cls lame} objects, one per chain.",
			"i" = "Pass the per-chain fits (e.g. run {.fn ame} with {.arg chains} > 1, or supply a list of fits)."
		))
	}

	if (length(chain_list) > 1L) .lame_chains_one_model(chain_list)
	.lame_chains_diagnose(chain_list)
}

# chains run with the same seed hold the same draws: with every chain a copy the between-chain variance is
# zero and R-hat would falsely signal convergence, and a copy among other chains is counted twice in the
# pooled draws (the diagnostics leave it out); compared on the stored BETA and VC draws of every chain the
# fits hold. Returns the chains that are copies
.lame_chains_copies <- function(chain_list, beta_chains = .lame_record_split(chain_list, function(x) .lame_flatten_beta(x$BETA))) {
	n_chains <- length(beta_chains)
	if (n_chains < 2L || !any(vapply(beta_chains, NROW, integer(1)) > 0L)) return(invisible(integer(0)))
	vc_chains <- if (is.null(chain_list[[1]]$VC)) NULL else .lame_record_split(chain_list, function(x) x$VC)
	if (length(vc_chains) != n_chains) vc_chains <- NULL
	copy <- vapply(seq_len(n_chains), function(j) {
		any(vapply(seq_len(j - 1L), function(i) {
			identical(beta_chains[[i]], beta_chains[[j]]) && (is.null(vc_chains) || identical(vc_chains[[i]], vc_chains[[j]]))
		}, logical(1)))
	}, logical(1))
	copies <- which(copy)
	if (all(copy[-1L])) {
		cli::cli_warn(c(
			"All chains are identical; between-chain diagnostics are meaningless.",
			"i" = "Vary the sampler across chains by passing a different {.arg seed} to each fit.",
			"i" = "Note an external {.fn set.seed} does not affect the sampler; use the {.arg seed} argument."
		), class = "lame_chains_copies")
	} else if (length(copies)) {
		shown <- as.character(copies)
		cli::cli_warn(c(
			"Chain{?s} {shown} hold{?s/} the draws of an earlier chain: the chain diagnostics leave {?it/them} out, and pooled draws count {?it/them} twice.",
			"i" = "Chains run with the same {.arg seed} are copies. A fit of several chains runs chain k with {.code seed + 1000 * (k - 1)}: give the fits seeds that do not meet these.",
			"i" = "Note an external {.fn set.seed} does not affect the sampler; use the {.arg seed} argument."
		), class = "lame_chains_copies")
	}
	invisible(copies)
}

# the between-chain diagnostics of the chains of one model (compute_mcmc_diagnostics() after its checks,
# and the fit functions)
.lame_chains_diagnose <- function(chain_list) {
	# every chain the fits hold: a fit that pools several is taken apart by its record (R/fit_record.R)
	beta_chains <- .lame_record_split(chain_list, function(x) .lame_flatten_beta(x$BETA))
	n_chains <- length(beta_chains)
	if (n_chains < 2) {
		cli::cli_warn("Need at least 2 chains for convergence diagnostics")
		return(NULL)
	}
	copies <- .lame_chains_copies(chain_list, beta_chains)
	chains_identical <- length(copies) == n_chains - 1L
	# a chain that is the copy of an earlier one is left out (with every chain a copy there is nothing to leave)
	keep <- if (chains_identical) seq_len(n_chains) else setdiff(seq_len(n_chains), copies)
	beta_chains <- beta_chains[keep]
	n_chains <- length(keep)

	bd <- .lame_diag_block(beta_chains)
	rhat <- bd$rhat; rhat_classic <- bd$rhat_classic; ess <- bd$ess; parts <- bd$parts
	if (!is.null(chain_list[[1]]$VC)) {
		absent <- .lame_vc_absent(chain_list[[1]])
		vd <- .lame_diag_block(.lame_record_split(chain_list, function(x) x$VC[, !colnames(x$VC) %in% absent, drop = FALSE])[keep])
		rhat <- c(rhat, vd$rhat); rhat_classic <- c(rhat_classic, vd$rhat_classic); ess <- c(ess, vd$ess)
		parts <- cbind(parts, vd$parts)
	}
	param_names <- names(rhat)
	# the gate's verdict on these quantities, at the family-wise level over all of them
	gate <- cbind(data.frame(parameter = param_names, stringsAsFactors = FALSE), .lame_gate_verdict(parts))
	# stored-draw count for both 2-D and 3-D BETA
	n_samples <- vapply(.lame_record_split(chain_list, function(x) x$BETA)[keep], function(b) dim(as.array(b))[1L], integer(1))

	diagnostics <- list(
		rhat = rhat,
		rhat_classic = rhat_classic,
		ess = ess,
		rhat_threshold = stats::setNames(gate$threshold, param_names),
		informative = stats::setNames(gate$informative, param_names),
		param_names = param_names,
		n_chains = n_chains,
		n_samples = n_samples
	)

	cli::cli_h3("MCMC convergence diagnostics")
	cli::cli_text("Number of chains: {.val {n_chains}}")
	cli::cli_text("Samples per chain: {paste(n_samples, collapse = ', ')}")
	if (length(bd$rhat) > 0L) {
		cli::cli_text("Diagnostics cover regression coefficients and variance components.")
	} else cli::cli_text("Diagnostics cover variance components (the fit has no regression coefficients).")

	bad <- .lame_gate_flagged(gate)
	if (chains_identical) {
		# R-hat carries no information for identical chains (zero between-chain variance)
		cli::cli_text("Skipping the R-hat convergence verdict for identical chains.")
	} else if (nrow(bad) == 0L) {
		cli::cli_alert_success("Every parameter passes the between-chain check (R-hat at most its threshold).")
	} else {
		txt <- .lame_gate_text(bad)
		cli::cli_alert_warning("{.val {nrow(bad)}} parameter{?s} {?fails/fail} the between-chain check:")
		for (t in utils::head(txt, 5L)) cli::cli_text("  {t}")
		if (length(txt) > 5L) cli::cli_text("  ... and {.val {length(txt) - 5L}} more")
	}

	.lame_list_class(diagnostics, "lame_mcmc_diagnostics")
}

# R-hat and ESS for a block of per-chain matrices: rhat is the gate's split rank-normalised R-hat
# on the first min(ns) draws (.lame_rhat_chains), rhat_classic the Gelman-Rubin statistic of the
# whole chains
.lame_diag_block <- function(mats) {
	mats <- lapply(mats, as.matrix)
	p <- ncol(mats[[1]])
	ns <- vapply(mats, nrow, integer(1))
	nm <- colnames(mats[[1]])
	# a fit without coefficients stores a BETA with no columns
	if (is.null(nm)) nm <- if (p > 0L) paste0("p", seq_len(p)) else character(0)
	rh <- rc <- es <- stats::setNames(numeric(p), nm)
	parts <- matrix(NA_real_, 5L, p, dimnames = list(c("rhat", "ess", "ess_chain", "n", "chains"), nm))
	for (j in seq_len(p)) {
		ch <- lapply(mats, function(x) x[, j])
		parts[, j] <- .lame_rhat_parts(vapply(ch, function(x) x[seq_len(min(ns))], numeric(min(ns))))
		rh[j] <- parts["rhat", j]
		W <- mean(vapply(ch, stats::var, numeric(1)))
		B <- stats::var(vapply(ch, mean, numeric(1))) * min(ns)
		vp <- ((min(ns) - 1) * W + B) / min(ns)
		rc[j] <- if (is.finite(W) && W > 0) sqrt(vp / W) else NA_real_
		# ESS on the pooled draws so between-chain disagreement counts, capped at the pooled draw count
		pooled <- unlist(ch, use.names = FALSE)
		es[j] <- min(
			as.numeric(coda::effectiveSize(coda::mcmc(pooled))),
			length(pooled)
		)
	}
	list(rhat = rh, rhat_classic = rc, ess = es, parts = parts)
}

# a dynamic_beta BETA [n_stored, p, T] becomes [n_stored, p*T] so R-hat and ESS are per coefficient-period
.lame_flatten_beta <- function(B) {
	if (length(dim(B)) == 3L) {
		nms <- .lame_beta_dim_names(B, p_prefix = "b")
		M <- matrix(B, nrow = dim(B)[1])
		cn <- nms$p
		tn <- nms$t
		colnames(M) <- as.vector(outer(
			cn,
			tn,
			function(a, b)
				paste0(a, "[", b, "]")
		))
		M
	} else B
}

#' Helper function to handle NULL with default (base R has it from 4.4; the
#' package supports R 4.3)
#' @noRd
`%||%` <- function(x, y) {
	if (is.null(x)) y else x
}

# chains that mix chunked and in-memory likelihood storage are pooled in memory
.lame_pool_log_lik_prepare <- function(chain_list) {
	chunked <- vapply(chain_list, function(f) !is.null(f[["log_lik_chunks"]]), logical(1))
	in_mem <- vapply(chain_list, function(f) !is.null(f[["log_lik"]]), logical(1))
	if (!any(chunked) || !any(in_mem)) return(chain_list)
	for (j in which(chunked & !in_mem)) {
		chain_list[[j]]$log_lik <- read_log_lik(chain_list[[j]])
		chain_list[[j]]$log_lik_chunks <- NULL
	}
	chain_list
}

# the chunk records of the chains, one per chain in pooled draw order
.lame_pool_log_lik_chunks <- function(chain_list) {
	metas <- lapply(chain_list, function(f) f[["log_lik_chunks"]])
	if (.support_any_null(metas)) return(NULL)
	parts <- unlist(lapply(metas, function(m) if (is.null(m$chains)) list(m) else m$chains), recursive = FALSE)
	list(
		path = vapply(parts, function(m) m$path, character(1)),
		n_obs_total = parts[[1L]]$n_obs_total,
		n_stored = sum(vapply(parts, function(m) m$n_stored, numeric(1))),
		chains = parts
	)
}
