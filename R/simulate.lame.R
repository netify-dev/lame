#' Simulate longitudinal networks from a fitted LAME model
#'
#' Generates network replicates at fitted periods from aligned posterior
#' trajectories. A fit that did not save them, and the trajectory
#' scenarios of \code{start_from} and an extended \code{n_time}, use the conditional
#' approximation by asking for it with \code{type = "approximate"}; see Details.
#'
#' @param object fitted model object of class "lame"
#' @param nsim number of network trajectories to simulate (default: 100)
#' @param seed Optional random seed. An explicit seed is local to this call:
#'   the caller's RNG state is restored on return or error. With NULL, the
#'   caller's current RNG stream advances normally.
#' @param newdata optional list containing new covariate data:
#'   \describe{
#'     \item{Xdyad}{dyadic covariate arrays (n x n x p or nA x nB x p)}
#'     \item{Xrow}{row/sender covariate matrices (n x p or nA x p)}
#'     \item{Xcol}{column/receiver covariate matrices (n x p or nB x p)}
#'   }
#'   If NULL, uses covariates from original model fit. Entries are matched to
#'   the fitted actors by their row (and column) names: actors left out of the
#'   fit are removed, every actor the fit has in a period must be given for
#'   that period (class \code{lame_covariate_actors}, as in
#'   \code{\link{predict.lame}}), and a kind of covariate not given keeps its
#'   fitted value; entries without names
#'   are read on the actors of the period's data as given at fit time. With T
#'   fitted periods, each kind is read by one rule at every \code{n_time}: a
#'   single array is used for every simulated period; an unnamed list of
#'   \code{n_time} elements gives one per simulated period, by position; an
#'   unnamed list of T elements gives the fitted periods by position; a list
#'   named with the fit's periods is placed by name and must hold every fitted
#'   period simulated (all T when \code{n_time} is T or more). A shorter
#'   \code{n_time} uses the first \code{n_time} fitted periods; past the
#'   fitted periods (the approximation with a longer \code{n_time}) the
#'   fitted periods' covariates repeat in turn, as the fit's own covariates do
#'   when \code{newdata} is NULL. An actor x actor x covariate x period array
#'   is read as the list of its periods. Anything else is refused (class
#'   \code{lame_bad_argument}, in the wording of \code{\link{predict.lame}};
#'   names the fit does not hold, class \code{lame_newdata_periods}; actors
#'   the fit does not hold, class \code{lame_newdata_actors}). A cell where a
#'   covariate given in \code{newdata} is missing has no replicate (\code{NA}).
#' @param n_time number of time periods to simulate. If NULL, uses same as original data
#' @param burn_in number of initial MCMC samples to discard (default: 0)
#' @param thin thinning interval for MCMC samples (default: 1, use every sample)
#' @param return_latent logical: return latent Z matrices in addition to Y? (default: FALSE)
#' @param start_from character: how to initialize the simulation
#'   \describe{
#'     \item{"posterior"}{use saved trajectories for joint replication; posterior summaries for the approximation (default)}
#'     \item{"random"}{random initialization}
#'     \item{"data"}{use first time point from original data}
#'   }
#' @param type simulation route: \code{"posterior"} (default) replicates the
#'   network from aligned saved posterior trajectories; \code{"approximate"} is
#'   the conditional approximation. See Details.
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#'
#' @return A list with components:
#'   \describe{
#'     \item{Y}{list of nsim simulated longitudinal network trajectories,
#'            each element is a list of T networks named by the fit's periods
#'            (periods past the fitted ones are unnamed), with the fit's
#'            actor names. Replicates are complete networks; cells missing in
#'            the data are simulated as well (the diagonal of a one-mode
#'            network is \code{NA}).}
#'     \item{method}{joint posterior or conditional approximation}
#'     \item{draw_index}{sampled coefficient-row indices for joint replication}
#'     \item{Z}{if return_latent=TRUE, list of nsim latent Z trajectories}
#'     \item{family}{the family of the model (binary, normal, etc.)}
#'     \item{mode}{network mode (unipartite or bipartite)}
#'     \item{n_time}{number of time periods}
#'   }
#'
#' @details
#' With \code{type = "posterior"}, every replicate uses the same saved MCMC
#' iteration for coefficients, actor effects, positions, coupling and observation
#' variance and period-specific reciprocity. Saved blocks may be thinned differently when their iteration indices
#' are available; only shared iterations are sampled. Missing joint storage is an
#' error (class \code{lame_simulate_draws}) that names \code{type = "approximate"}.
#' Store effects and positions with \code{posterior_options(save_ab = TRUE,
#' save_UV = TRUE, thin_ab = 1, thin_UV = 1)} when fitting.
#'
#' \code{type = "approximate"} is the conditional approximation: it substitutes
#' posterior summaries for the latent trajectories and does not propagate their
#' joint posterior uncertainty. It runs only when requested. The returned \code{method} identifies the route.
#'
#' Joint longitudinal replication uses saved trajectories at fitted periods;
#' it does not evolve the final state through the historical covariates. Use
#' \code{predict(fit, h = ...)} for future periods. The \code{start_from}
#' and extended \code{n_time} options apply to the conditional approximation
#' only; with \code{type = "posterior"} they are an error (class
#' \code{lame_simulate_periods}). The approximation extends \code{n_time} past
#' the fitted periods only for static coefficients; a \code{dynamic_beta} fit
#' has coefficients for its fitted periods alone, so a longer \code{n_time} is
#' the same error.
#' In the approximation, moving positions and the deviations of moving
#' effects step from period to period as the fit's did: over the gaps of
#' \code{time_index} where the fit took them (positions of kinds ar1, t and snap,
#' moving effects; the last fitted gap past the fitted periods), one step per
#' period otherwise.
#' Ordinal fits with explicit cutpoints use the corresponding saved cutpoint
#' draw. Data-induced ordinal fits match the observed category frequencies, so
#' these replications assess dependence conditional on those frequencies; a
#' period with no observed cell takes the frequencies of all periods.
#'
#' @examples
#' \donttest{
#' # Create simple longitudinal network data
#' set.seed(1)
#' n <- 10
#' nms <- paste0("n", 1:n)
#' Y_list <- list(
#'   matrix(rnorm(n * n), n, n, dimnames = list(nms, nms)),
#'   matrix(rnorm(n * n), n, n, dimnames = list(nms, nms))
#' )
#' diag(Y_list[[1]]) <- diag(Y_list[[2]]) <- NA
#' # chains = 1 keeps the example short; the default runs two chains and compares them
#' fit <- lame(Y_list, family = "normal", R = 1,
#'             nscan = 50, burn = 10, odens = 1, verbose = FALSE, plot = FALSE,
#'             posterior_opts = posterior_options(save_ab = TRUE, save_UV = TRUE), chains = 1)
#'
#' # Simulate 10 network trajectories from posterior
#' sims <- simulate(fit, nsim = 10)
#' }
#'
#' @author Shahryar Minhas
#' @method simulate lame
#' @export
simulate.lame <- function(
	object,
	nsim = 100,
	seed = NULL,
	newdata = NULL,
	n_time = NULL,
	burn_in = 0,
	thin = 1,
	return_latent = FALSE,
	start_from = "posterior",
	type = c("posterior", "approximate"),
	...
) {
	.lame_refuse_dots(list(...), "simulate")
	# argument checks (R/check_args.R)
	.chk_count(nsim, min = 1)
	.chk_seed(seed, null_ok = TRUE)
	.chk_sim_newdata(newdata)
	# a covariate given once is used for every period, as at fit time; each fitted period's newdata
	# covers that period's actors, as predict() reads it (R/entry_data.R)
	if (is.list(newdata)) {
		n_new <- if (is.numeric(n_time) && length(n_time) == 1L) n_time else object$n_time %||% length(object$Xlist)
		for (nm in intersect(names(newdata), c("Xdyad", "Xrow", "Xcol"))) {
			newdata[[nm]] <- .lame_newdata_panel(newdata[[nm]], object, n_new, switch(nm, Xdyad = "dyad", Xrow = "row", Xcol = "col"),
				strict = TRUE, arg = paste0("newdata$", nm))
		}
	}
	.chk_count(n_time, min = 1, null_ok = TRUE)
	.chk_count(burn_in)
	.chk_count(thin, min = 1)
	.chk_flag(return_latent)
	start_from <- .chk_choice(start_from, c("posterior", "random"))
	type <- .chk_choice(type)
	.lame_require_draws(object, "simulate")

	if (!is.null(seed)) .local_seed(seed)

	type <- .chk_choice(type)
	if (identical(type, "posterior")) {
		T_fit <- object$n_time %||% length(object$Xlist)
		nt <- n_time %||% T_fit
		compatible <- identical(start_from, "posterior") && length(nt) == 1L && is.finite(nt) && nt >= 1L && nt == as.integer(nt) && nt <= T_fit
		if (!compatible) .lame_abort(
			c(
				"Posterior replication uses the fitted periods and {.code start_from = \"posterior\"}.",
				"i" = "Use {.code predict(h = ...)} for future trajectories, or {.code type = \"approximate\"} for the {.arg start_from} and {.arg n_time} options."
			),
			class = "lame_simulate_periods"
		)
		joint <- .simulate_joint_state(object, burn_in, thin)
		if (!is.null(newdata)) newdata <- .sim_newdata_periods(object, newdata, nt)
		designs <- if (is.null(newdata)) NULL else lapply(
			seq_len(nt),
			function(t) .joint_new_design(object, newdata, t)
		)
		return(.simulate_joint(object, joint, nsim, nt, return_latent, designs))
	}

	fit <- object
	# positions factored from the posterior mean products
	fit <- .lame_positions(fit)
	family <- if (!is.null(fit$family)) fit$family else "normal"
	symmetric <- if (!is.null(fit$symmetric)) fit$symmetric else FALSE
	mode <- if (!is.null(fit$mode)) fit$mode else "unipartite"
	bip <- (mode == "bipartite")
	dynamic_uv <- if (!is.null(fit$dynamic_uv)) fit$dynamic_uv else FALSE
	dynamic_ab <- if (!is.null(fit$dynamic_ab)) fit$dynamic_ab else FALSE

	if (bip) {
		n_row <- fit$nA
		n_col <- fit$nB
	} else {
		if (is.matrix(fit$APM)) {
			n <- nrow(fit$APM)
		} else {
			n <- length(fit$APM)
		}
		n_row <- n_col <- n
	}

	# number of periods
	if (is.null(n_time)) {
		if (!is.null(fit$n_time)) {
			n_time <- fit$n_time
		} else if (!is.null(fit$Xlist)) {
			n_time <- length(fit$Xlist)
		} else {
			n_time <- 10 # default
			cli::cli_warn("Could not determine number of time periods from model. Using n_time=10")
		}
	}

	# 3-d BETA under dynamic_beta; the first dimension is the iteration
	beta_is_dyn <- length(dim(fit$BETA)) == 3L

	# burn-in and thinning
	draws <- .sim_thin_draws(fit$BETA, fit$VC, burn_in, thin)
	BETA <- draws$BETA
	VC <- draws$VC
	stored_index <- draws$stored_index

	n_mcmc <- dim(BETA)[1]
	period_rho <- .sim_lame_period_rho(fit, stored_index, n_mcmc, n_time, bip, symmetric)
	rho_period <- period_rho$rho
	ve_period <- period_rho$ve
	# per-period coefficients exist for the fitted periods only
	if (beta_is_dyn && n_time > dim(BETA)[3L]) {
		.lame_abort(
			c(
				"Simulation beyond the {dim(BETA)[3L]} fitted period{?s} of a {.arg dynamic_beta} fit needs future coefficient paths.",
				"i" = "Use {.code predict(h = ...)} for future periods, or set {.arg n_time} to at most {dim(BETA)[3L]}."
			),
			class = "lame_simulate_periods"
		)
	}

	Xlist <- .sim_lame_designs(fit, newdata, n_time, n_row, n_col)

	# temporal correlation parameters, drawn per iteration to carry their uncertainty
	rho_ab_samples <- if (!is.null(fit$rho_ab)) fit$rho_ab else rep(0, n_mcmc)
	rho_uv_samples <- if (!is.null(fit$rho_uv)) fit$rho_uv else rep(0, n_mcmc)
	# dynamic additive effects are a per-actor level plus an AR(1) deviation with
	# innovation sd sigma_ab; the level is the fit's posterior mean (or the time
	# average of the stored paths)
	sigma_ab_samples <- if (!is.null(fit$sigma_ab)) fit$sigma_ab else rep(NA_real_, n_mcmc)
	a_level_fit <- .sim_effect_level(fit$a_level, fit$a_dynamic)
	b_level_fit <- .sim_effect_level(fit$b_level, fit$b_dynamic)

	# the dynamic_uv AR(1) keeps the stationary spread of the reported positions; transitions take the
	# gaps of time_index where the fit's did (the last fitted gap past the fitted periods)
	uv_gaps <- .lame_uv_period_gaps(fit, n_time)
	# the moving effects' deviations likewise
	ab_gaps <- .lame_ab_period_gaps(fit, n_time)
	u_marginal_sd <- v_marginal_sd <- 0
	if (dynamic_uv && !is.null(fit$U) && length(dim(fit$U)) == 3) {
		u_marginal_sd <- stats::sd(as.vector(fit$U), na.rm = TRUE)
		v_marginal_sd <- if (!is.null(fit[["V"]]) && length(dim(fit[["V"]])) == 3) {
			stats::sd(as.vector(fit[["V"]]), na.rm = TRUE)
		} else {
			u_marginal_sd
		}
	}

	Y_sims <- vector("list", nsim)
	if (return_latent) {
		Z_sims <- vector("list", nsim)
	}
	# replicates carry the fit's actor and period names
	grid_names <- .fit_actor_order(fit)
	label_grid <- function(M) {
		if (is.null(rownames(M)) && length(grid_names$rows) == nrow(M)) rownames(M) <- grid_names$rows
		if (is.null(colnames(M)) && length(grid_names$cols) == ncol(M)) colnames(M) <- grid_names$cols
		M
	}
	period_names <- .sim_period_names(fit, n_time)

	# simulate trajectories
	for (i in 1:nsim) {
		s <- sample(1:n_mcmc, 1)
		# beta_per_t is p x T (coefficient by period): the dynamic_beta draw, or the
		# static draw repeated across periods
		if (beta_is_dyn) {
			beta_per_t <- BETA[s, , , drop = FALSE]
			beta_per_t <- matrix(beta_per_t, nrow = dim(BETA)[2], ncol = dim(BETA)[3])
		} else {
			beta_per_t <- matrix(BETA[s, ], nrow = ncol(BETA), ncol = n_time)
		}
		# named so a symmetric fit's <v>_node coefficient reaches its row and column slices
		rownames(beta_per_t) <- dimnames(BETA)[[2L]]

		# per-iteration temporal parameters
		rho_ab <- rho_ab_samples[min(s, length(rho_ab_samples))]
		sigma_ab_s <- sigma_ab_samples[min(s, length(sigma_ab_samples))]
		rho_uv <- rho_uv_samples[min(s, length(rho_uv_samples))]

		# extract variance components
		vc <- .sim_vc_draw(VC, s, symmetric, bip)
		s2 <- vc$s2
		rho <- vc$rho
		sigma_a <- sqrt(vc$va)
		sigma_b <- sqrt(vc$vb)

		Y_t_list <- vector("list", n_time)
		if (return_latent) {
			Z_t_list <- vector("list", n_time)
		}

		# initialize effects
		start <- .sim_lame_start(fit, start_from, vc, sigma_a, sigma_b, rho_ab, sigma_ab_s, a_level_fit, b_level_fit,
			n_row, n_col, bip, symmetric, dynamic_ab)
		a_t <- start$a_t
		b_t <- start$b_t
		a_lev <- start$a_lev
		b_lev <- start$b_lev
		U_t <- start$U_t
		V_t <- start$V_t

		for (t in 1:n_time) {
			X_t <- Xlist[[t]]
			if (!is.null(rho_period)) rho <- rho_period[s, t]
			if (!is.null(ve_period)) s2 <- ve_period[s, t]

			# dynamic additive effects: AR(1) on the deviation from the level; without a
			# stored innovation sd, the effect variance sets it through the stationary form
			if (dynamic_ab && t > 1) {
				ab_next <- .sim_lame_ab_step(a_t, b_t, a_lev, b_lev, rho_ab, ab_gaps[t - 1L], sigma_ab_s, sigma_a, sigma_b,
					n_row, n_col, bip, symmetric)
				a_t <- ab_next$a_t
				b_t <- ab_next$b_t
			}

			# dynamic multiplicative effects AR(1), over the gap into period t as the fit's positions moved
			if (dynamic_uv && t > 1 && !is.null(U_t)) {
				uv_next <- .sim_lame_uv_step(U_t, V_t, rho_uv, uv_gaps[t - 1L], u_marginal_sd, v_marginal_sd, symmetric)
				U_t <- uv_next$U_t
				V_t <- uv_next$V_t
			}

			EZ <- .sim_lame_eta(fit, beta_per_t[, t], X_t, a_t, b_t, U_t, V_t, stored_index[s], t, n_row, n_col, bip, symmetric)

			# simulate Y; a dynamic_rho period with no data has no reciprocity or error variance.
			# simY_ord needs Y for the category lookup; a period with no observed cell takes the
			# category shares of all periods. Poisson draws take the fit's period_exposure when stored
			no_rho <- !is.null(rho_period) && is.na(rho)
			Y_sim <- .sim_family_draw(family, EZ, rho, s2, bip, symmetric, fit, stored_index[s], t,
				exposure = if (!is.null(fit$period_exposure)) fit$period_exposure[min(t, length(fit$period_exposure))] else 1,
				blank = no_rho)

			# a unipartite fit under changing composition reports each period
			# on its own actors; the draw is returned on the same grid
			Y_t_list[[t]] <- .sim_period_grid(label_grid(Y_sim), fit, t, bip)
			if (return_latent) {
				Z_t_list[[t]] <- .sim_period_grid(
					label_grid(if (no_rho) Y_sim else simZ(EZ, rho, s2, bipartite = bip)),
					fit,
					t,
					bip
				)
			}
		}

		names(Y_t_list) <- period_names
		Y_sims[[i]] <- Y_t_list
		if (return_latent) {
			names(Z_t_list) <- period_names
			Z_sims[[i]] <- Z_t_list
		}
	}

	result <- list(
		Y = Y_sims,
		family = family,
		method = "conditional approximation",
		mode = mode,
		n_time = n_time
	)

	if (return_latent) {
		result$Z <- Z_sims
	}

	class(result) <- "lame.sim"
	return(result)
}

# per-period reciprocity and error variance draws of a dynamic_rho fit for the stored draws kept
# (`stored_index`, n_mcmc of them) over n_time periods: list(rho, ve), both NULL for other fits
.sim_lame_period_rho <- function(fit, stored_index, n_mcmc, n_time, bip, symmetric) {
	rho_period <- ve_period <- NULL
	if (isTRUE(fit$dynamic_rho) && !bip && !symmetric) {
		if (is.matrix(fit$RHO) && nrow(fit$RHO) == dim(fit$BETA)[1L]) {
			rho_period <- fit$RHO[stored_index, , drop = FALSE]
		} else if (is.numeric(fit$rho_path) && length(fit$rho_path)) {
			rho_period <- matrix(rep(fit$rho_path, each = n_mcmc), nrow = n_mcmc)
		} else .lame_abort("Period-specific reciprocity requires saved RHO draws or a rho_path summary.")
		if (ncol(rho_period) < n_time)
			.lame_abort("Simulation beyond the fitted reciprocity periods requires a future reciprocity model.")
		# a period with no data has NA throughout and gives no replicate
		rho_has <- colSums(!is.na(rho_period)) > 0L
		if (any(!is.finite(rho_period[, rho_has]) | abs(rho_period[, rho_has]) > 1))
			.lame_abort("Period-specific reciprocity must be finite and between -1 and 1.")
		# the error variance of each period, drawn with its reciprocity
		ve_period <- if (is.matrix(fit$VE) && nrow(fit$VE) == dim(fit$BETA)[1L]) {
			fit$VE[stored_index, , drop = FALSE]
		} else if (is.numeric(fit$ve_path) && length(fit$ve_path)) {
			matrix(rep(fit$ve_path, each = n_mcmc), nrow = n_mcmc)
		}
	}
	list(rho = rho_period, ve = ve_period)
}

# the per-period covariate lists of newdata read for the n simulated periods (one element per period),
# as predict() reads its newdata (.lame_newdata_period_list()): a kind given once (read as one element
# per period by .lame_newdata_panel()), one element per simulated period, one per fitted period or a
# list named with the fit's periods; past the fitted periods the fitted periods' elements repeat in turn
# as the fit's own covariates do. Anything else is refused
.sim_newdata_periods <- function(fit, newdata, n) {
	n_fit <- fit$n_time %||% length(fit$Xlist)
	roles <- c(Xdyad = "dyad", Xrow = "row", Xcol = "col")
	for (nm in intersect(names(newdata), names(roles))) {
		x <- newdata[[nm]]
		if (is.null(x)) next
		if (!is.list(x) || is.data.frame(x)) {
			if ((is.numeric(x) || is.logical(x)) && !is.null(dim(x))) {
				newdata[[nm]] <- rep(list(x), n)
				next
			}
			thing <- switch(roles[[nm]], dyad = "dyadic covariate array", row = "row covariate matrix", col = "column covariate matrix")
			.lame_abort(c(
				"{.arg newdata${nm}} must be a list of {thing}s, one per period.",
				"i" = "Give {.code list(<period> = <{thing}>, ...)}, named with the fit's periods or in their order, or one {thing} for every period."
			), class = "lame_bad_argument")
		}
		newdata[[nm]] <- .lame_newdata_period_list(x, fit, n_fit, n, paste0("newdata$", nm), roles[[nm]])
	}
	newdata
}

# the design of each of the n_time simulated periods: built from newdata, else the fit's designs
# cycled or truncated to n_time, else one zero covariate (with a warning). Past the fitted periods a
# period takes the actors and the fitted design of the fitted period the fit's own covariates repeat
.sim_lame_designs <- function(fit, newdata, n_time, n_row, n_col) {
	if (!is.null(newdata)) {
		newdata <- .sim_newdata_periods(fit, newdata, n_time)
		n_fit <- max(1L, fit$n_time %||% length(fit$Xlist))
		# the design of each period, built as the fit's: intercept, nodal and dyadic layers in coefficient order
		Xlist <- lapply(seq_len(n_time), function(t) .joint_new_design(fit, newdata, t, (t - 1L) %% n_fit + 1L))
	} else if (!is.null(fit$Xlist)) {
		Xlist <- fit$Xlist
		# extend or truncate to n_time
		orig_length <- length(Xlist)
		if (orig_length < n_time) {
			for (t in (orig_length + 1):n_time) {
				cycle_index <- ((t - 1) %% orig_length) + 1
				if (cycle_index > 0 && cycle_index <= orig_length) {
					Xlist[[t]] <- Xlist[[cycle_index]]
				} else {
					.lame_abort(paste0("Invalid cycle index: ", cycle_index, " for orig_length: ", orig_length))
				}
			}
		} else if (orig_length > n_time) {
			Xlist <- Xlist[1:n_time]
		}
	} else {
		cli::cli_warn("No covariates found. Using zero covariates.")
		Xlist <- lapply(1:n_time, function(t) {
			array(0, dim = c(n_row, n_col, 1))
		})
	}
	Xlist
}

# the state a simulated trajectory starts from: sender and receiver effects (a_t, b_t), their levels
# under dynamic effects (a_lev, b_lev) and the positions (U_t, V_t, NULL without factors); from the
# posterior (start_from = "posterior") or drawn afresh ("random")
.sim_lame_start <- function(fit, start_from, vc, sigma_a, sigma_b, rho_ab, sigma_ab_s, a_level_fit, b_level_fit,
		n_row, n_col, bip, symmetric, dynamic_ab) {
	U_t <- V_t <- NULL
	if (start_from == "posterior") {
		if (bip) {
			a_t <- fit$APM
			b_t <- fit$BPM
		} else {
			a_t <- fit$APM
			b_t <- if (symmetric) fit$APM else fit$BPM
		}
		# static effects, each side on its own: a saved draw of that side, else its posterior
		# mean with the posterior-sd spread the shrunk mean lacks, else a draw from its
		# variance (dynamic effects get their spread below)
		if (!dynamic_ab) {
			a_t <- .sim_effect_draw(fit$a_samples, fit$APM, fit$APM_sd, n_row, vc$va)
			b_t <- if (symmetric && !bip) a_t else .sim_effect_draw(fit$b_samples, fit$BPM, fit$BPM_sd, n_col, vc$vb)
		}
		# under dynamic effects the posterior start is the actor level
		a_lev <- if (dynamic_ab && !is.null(a_level_fit)) a_level_fit else a_t
		b_lev <- if (dynamic_ab && !is.null(b_level_fit)) { if (symmetric) a_lev else b_level_fit } else b_t
		if (dynamic_ab) {
			# jitter the level by its posterior sd: a plug-in mean has less spread than
			# the effects, and a convex link would then under-predict the mean of the
			# simulated networks
			a_jit <- .sim_level_jitter(a_lev, fit$a_dynamic_sd)
			b_jit <- .sim_level_jitter(b_lev, fit$b_dynamic_sd)
			a_lev <- a_lev + a_jit
			b_lev <- if (!bip && symmetric) a_lev else b_lev + b_jit
			# the last fitted period's deviation from the level is the state
			# the trajectory continues from
			a_dev <- .sim_last_deviation(fit$a_dynamic, a_level_fit, length(a_lev))
			b_dev <- .sim_last_deviation(fit$b_dynamic, b_level_fit, length(b_lev))
			a_t <- a_lev + a_dev
			b_t <- if (!bip && symmetric) a_t else b_lev + b_dev
		}

		if (!is.null(fit$U)) {
			# dynamic U/V are n x r x T; take the last slice and keep the matrix shape
			# when R = 1
			uv_sd_mean <- 0
			if (length(dim(fit$U)) == 3) {
				U_t <- .sim_last_slice(fit$U)
				u_sd <- .sim_last_slice_sd(fit$U_sd, fit$U)
				if (!is.null(u_sd)) {
					U_t <- U_t + matrix(rnorm(length(U_t), 0, as.numeric(u_sd)), nrow(U_t), ncol(U_t))
					uv_sd_mean <- mean(u_sd)
				}
			} else {
				U_t <- fit$U
			}
			# a symmetric term is U L U', so V mirrors U even when the fit also carries V = U L
			if (!is.null(fit[["V"]]) && (bip || !symmetric)) {
				if (length(dim(fit[["V"]])) == 3) {
					V_t <- .sim_last_slice(fit[["V"]])
					# receiver positions use their own posterior sd when stored, else the sender average
					v_sd <- .sim_last_slice_sd(fit$V_sd, fit[["V"]])
					if (!is.null(v_sd)) {
						V_t <- V_t + matrix(rnorm(length(V_t), 0, as.numeric(v_sd)), nrow(V_t), ncol(V_t))
					} else if (uv_sd_mean > 0) {
						V_t <- V_t + matrix(rnorm(length(V_t), 0, uv_sd_mean), nrow(V_t), ncol(V_t))
					}
				} else {
					V_t <- fit[["V"]]
				}
			} else {
				V_t <- U_t # symmetric case
			}
		}
	} else if (start_from == "random") {
		if (bip) {
			a_t <- rnorm(n_row, 0, sigma_a)
			b_t <- rnorm(n_col, 0, sigma_b)
		} else {
			a_t <- rnorm(n_row, 0, sigma_a)
			b_t <- if (symmetric) a_t else rnorm(n_row, 0, sigma_b)
		}
		# a fresh actor draws its level from the level variance; the
		# deviation then starts from its stationary distribution
		a_lev <- a_t
		b_lev <- b_t
		if (dynamic_ab && is.finite(sigma_ab_s) && abs(rho_ab) < 1) {
			sd_stat <- sigma_ab_s / sqrt(1 - rho_ab^2)
			a_t <- a_lev + rnorm(length(a_lev), 0, sd_stat)
			b_t <- if (!bip && symmetric) a_t else b_lev + rnorm(length(b_lev), 0, sd_stat)
		}

		if (!is.null(fit$U)) {
			R <- ncol(fit$U)
			# scale random init to match the fitted latent factor scale
			u_scale <- sd(as.vector(fit$U), na.rm = TRUE)
			if (is.na(u_scale) || u_scale < 0.01) u_scale <- 0.1
			if (bip) {
				U_t <- matrix(rnorm(n_row * R, 0, u_scale), n_row, R)
				V_t <- matrix(rnorm(n_col * R, 0, u_scale), n_col, R)
			} else {
				U_t <- matrix(rnorm(n_row * R, 0, u_scale), n_row, R)
				V_t <- if (symmetric) U_t else matrix(rnorm(n_row * R, 0, u_scale), n_row, R)
			}
		}
	}
	list(a_t = a_t, b_t = b_t, a_lev = a_lev, b_lev = b_lev, U_t = U_t, V_t = V_t)
}

# one step of the dynamic additive effects into the next period, over the gap `gap` as the fit's
# effects moved: the deviation from the level (a_lev, b_lev) follows an AR(1) with coefficient
# rho_ab^gap and innovation variance sigma_ab^2 (1 - rho_ab^(2 gap)) / (1 - rho_ab^2); without a
# stored innovation sd, the effect variance sets it through the stationary form
.sim_lame_ab_step <- function(a_t, b_t, a_lev, b_lev, rho_ab, gap, sigma_ab_s, sigma_a, sigma_b, n_row, n_col, bip,
		symmetric) {
	ab_step <- .lame_uv_gap_step(rho_ab, gap)
	f_ab <- ab_step$f
	innov_a <- (if (is.finite(sigma_ab_s)) sigma_ab_s else sigma_a * sqrt(1 - rho_ab^2)) * sqrt(ab_step$q)
	innov_b <- (if (is.finite(sigma_ab_s)) sigma_ab_s else sigma_b * sqrt(1 - rho_ab^2)) * sqrt(ab_step$q)
	if (bip) {
		a_t <- a_lev + f_ab * (a_t - a_lev) + rnorm(n_row, 0, innov_a)
		b_t <- b_lev + f_ab * (b_t - b_lev) + rnorm(n_col, 0, innov_b)
	} else {
		a_t <- a_lev + f_ab * (a_t - a_lev) + rnorm(n_row, 0, innov_a)
		if (!symmetric) {
			b_t <- b_lev + f_ab * (b_t - b_lev) + rnorm(n_row, 0, innov_b)
		} else {
			b_t <- a_t
		}
	}
	list(a_t = a_t, b_t = b_t)
}

# one AR(1) step of the dynamic positions into the next period over the gap `gap`, keeping the
# stationary spread u_marginal_sd (v_marginal_sd) of the reported positions; a symmetric fit's V is U
.sim_lame_uv_step <- function(U_t, V_t, rho_uv, gap, u_marginal_sd, v_marginal_sd, symmetric) {
	uv_step <- .lame_uv_gap_step(rho_uv, gap)
	innov_scale <- sqrt(max(1 - rho_uv^2, 0) * uv_step$q)
	U_t <- uv_step$f * U_t + matrix(
		rnorm(
			prod(dim(U_t)),
			0,
			u_marginal_sd * innov_scale
		),
		nrow(U_t),
		ncol(U_t)
	)
	if (!symmetric) {
		V_t <- uv_step$f * V_t + matrix(
			rnorm(
				prod(dim(V_t)),
				0,
				v_marginal_sd * innov_scale
			),
			nrow(V_t),
			ncol(V_t)
		)
	} else {
		V_t <- U_t
	}
	list(U_t = U_t, V_t = V_t)
}

# linear predictor of period t of a simulated trajectory: the coefficients beta_t on the design X_t,
# the additive effects, and the multiplicative term less the average the draw's reported intercept
# carries (fit$UV_MEAN at stored draw `draw`); a symmetric fit's term is U L U' and its predictor
# is symmetrised
.sim_lame_eta <- function(fit, beta_t, X_t, a_t, b_t, U_t, V_t, draw, t, n_row, n_col, bip, symmetric) {
	EZ <- .sim_linear_predictor(beta_t, X_t, n_row, n_col)

	EZ <- EZ + outer(a_t, b_t, "+")

	# multiplicative effects; a symmetric fit's term is U L U', so V mirrors U and
	# L has to be applied
	if (!is.null(U_t) && !is.null(V_t)) {
		uv_c <- .lame_uv_mean_at(fit, draw, t)
		if (bip && !is.null(fit[["G"]])) {
			EZ <- EZ + (U_t %*% fit[["G"]] %*% t(V_t) - uv_c)
		} else if (!bip && symmetric && !is.null(fit$L)) {
			EZ <- EZ + (U_t %*% .sim_L_matrix(fit$L) %*% t(V_t) - uv_c)
		} else if (!bip) {
			EZ <- EZ + (U_t %*% t(V_t) - uv_c)
		}
	}

	if (symmetric && !bip) {
		EZ <- (EZ + t(EZ)) / 2
	}
	EZ
}

# the fit's period names for the simulated periods; periods past the fitted ones have none
.sim_period_names <- function(fit, n_time) {
	nm <- names(fit[["YPM", exact = TRUE]]) %||% names(fit[["EZ", exact = TRUE]])
	if (length(nm) >= n_time) nm[seq_len(n_time)] else NULL
}

# cut a simulated period matrix, drawn over every actor of the fit, to the
# actors the fit reports for that period (fit$YPM[[t]]) when the two differ
.sim_period_grid <- function(M, fit, t, bip) {
	if (!is.list(fit$YPM) || length(fit$YPM) < t) return(M)
	yp <- fit$YPM[[t]]
	if (is.null(yp) || identical(dim(yp), dim(M)) || is.null(rownames(yp)) || is.null(colnames(yp))) return(M)
	ord <- .fit_actor_order(fit)
	rn <- rownames(M) %||% ord$rows
	cn <- colnames(M) %||% (if (isTRUE(bip)) ord$cols else rn)
	if (length(rn) != nrow(M) || length(cn) != ncol(M) || !all(rownames(yp) %in% rn) || !all(colnames(yp) %in% cn)) return(M)
	dimnames(M) <- list(rn, cn)
	M[rownames(yp), colnames(yp), drop = FALSE]
}
