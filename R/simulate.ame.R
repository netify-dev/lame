#' Simulate networks from a fitted AME model
#'
#' @description
#' Generates networks from aligned joint posterior draws. A fit that did not
#' save them can use the conditional approximation by asking for it with
#' \code{type = "approximate"}; see Details.
#'
#' @param object fitted model object of class "ame"
#' @param nsim number of networks to simulate (default: 100)
#' @param seed Optional random seed. An explicit seed is local to this call:
#'   the caller's RNG state is restored on return or error. With NULL, the
#'   caller's current RNG stream advances normally.
#' @param newdata optional list containing new covariate data:
#'   \describe{
#'     \item{Xdyad}{dyadic covariates (n x n x p array or nA x nB x p for bipartite)}
#'     \item{Xrow}{row/sender covariates (n x p matrix or nA x p for bipartite)}
#'     \item{Xcol}{column/receiver covariates (n x p matrix or nB x p for bipartite)}
#'   }
#'   If NULL, uses covariates from original model fit. Named entries are
#'   matched to the fit's actors by name (unnamed ones are read on the actors
#'   of the data as given at fit time); actors the fit dropped are removed,
#'   actors it never held are refused (class \code{lame_newdata_actors}) and so are covariates that
#'   lack a fitted actor (class \code{lame_covariate_actors}), as in \code{\link{predict.ame}}. A kind of
#'   covariate not given keeps the fitted design. A cell where a covariate given in
#'   \code{newdata} is missing has no replicate (\code{NA}).
#' @param burn_in number of initial MCMC samples to discard (default: 0, assumes
#'   burn-in already removed)
#' @param thin thinning interval for MCMC samples (default: 1, use every sample)
#' @param return_latent logical: return latent Z matrices in addition to Y? (default: FALSE)
#' @param type simulation route: \code{"posterior"} (default) replicates the
#'   network from aligned saved posterior draws; \code{"approximate"} is the
#'   conditional approximation. See Details.
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#'
#' @return A list with components:
#'   \describe{
#'     \item{Y}{list of nsim simulated networks with the dimensions and actor
#'       names of the data. Replicates are complete networks: cells missing in
#'       the data are simulated as well (the diagonal of a one-mode network
#'       stays \code{NA}; with \code{newdata}, so does a cell whose given
#'       covariate is missing).}
#'     \item{method}{joint posterior or conditional approximation}
#'     \item{draw_index}{sampled coefficient-row indices for joint replication}
#'     \item{Z}{if return_latent=TRUE, list of nsim latent Z matrices}
#'     \item{family}{the family of the model (binary, normal, etc.)}
#'     \item{mode}{network mode (unipartite or bipartite)}
#'   }
#'
#' @details
#' With \code{type = "posterior"}, every replicate uses the same saved MCMC
#' iteration for coefficients, actor effects, positions, coupling and observation
#' variance. Saved blocks may be thinned differently when their iteration indices
#' are available; only shared iterations are sampled. Missing joint storage is an
#' error (class \code{lame_simulate_draws}) that names \code{type = "approximate"}.
#' Store effects and positions with \code{posterior_options(save_ab = TRUE,
#' save_UV = TRUE, thin_ab = 1, thin_UV = 1)} when fitting.
#'
#' \code{type = "approximate"} is the conditional approximation: it substitutes
#' posterior summaries for the latent trajectories and does not propagate their
#' joint posterior uncertainty. It runs only when requested. The returned \code{method} identifies the route.
#'
#' Ordinal fits with explicit cutpoints use the corresponding saved cutpoint
#' draw. Data-induced ordinal fits match the observed category frequencies, so
#' these replications assess dependence conditional on those frequencies.
#'
#' @examples
#' \donttest{
#' # Fit a model
#' data(YX_bin)
#' # chains = 1 keeps the example short; the default runs two chains and compares them
#' fit <- ame(YX_bin$Y, Xdyad = YX_bin$X, burn = 50, nscan = 250, odens = 5,
#'            family = "binary", verbose = FALSE,
#'            posterior_opts = posterior_options(save_ab = TRUE, save_UV = TRUE), chains = 1)
#'
#' # Simulate 10 networks from posterior
#' sims <- simulate(fit, nsim = 10)
#' }
#'
#' @author Cassy Dorff, Shahryar Minhas, Tosin Salau
#' @importFrom stats simulate
#' @method simulate ame
#' @export
simulate.ame <- function(
	object,
	nsim = 100,
	seed = NULL,
	newdata = NULL,
	burn_in = 0,
	thin = 1,
	return_latent = FALSE,
	type = c("posterior", "approximate"),
	...
) {
	.lame_refuse_dots(list(...), "simulate")
	# argument checks (R/check_args.R)
	.chk_count(nsim, min = 1)
	.chk_seed(seed, null_ok = TRUE)
	.chk_sim_newdata(newdata)
	# newdata in the forms the fit takes, read by actor name where named and refused where it lacks an
	# actor of the fit, as predict() reads it (R/entry_data.R)
	if (is.list(newdata)) {
		for (nm in intersect(names(newdata), c("Xdyad", "Xrow", "Xcol"))) {
			newdata[[nm]] <- .lame_newdata_one(newdata[[nm]], object, 1L, switch(nm, Xdyad = "dyad", Xrow = "row", Xcol = "col"),
				strict = TRUE, arg = paste0("newdata$", nm))
		}
	}
	.chk_count(burn_in)
	.chk_count(thin, min = 1)
	.chk_flag(return_latent)
	type <- .chk_choice(type)
	.lame_require_draws(object, "simulate")

	if (!is.null(seed)) .local_seed(seed)

	type <- .chk_choice(type)
	if (identical(type, "posterior")) {
		joint <- .simulate_joint_state(object, burn_in, thin)
		designs <- if (is.null(newdata)) NULL else list(.joint_new_design(object, newdata))
		return(.simulate_joint(object, joint, nsim, 1L, return_latent, designs))
	}

	# positions factored from the posterior mean product
	fit <- .lame_positions(object)
	family <- if (!is.null(fit$family)) fit$family else "normal"
	symmetric <- if (!is.null(fit$symmetric)) {
		if (is.na(fit$symmetric)) FALSE else fit$symmetric
	} else FALSE
	mode <- if (!is.null(fit$mode)) fit$mode else "unipartite"
	bip <- (mode == "bipartite")

	if (bip) {
		nA <- fit$nA
		nB <- fit$nB
		n_row <- nA
		n_col <- nB
	} else {
		n <- length(fit$APM)
		n_row <- n_col <- n
	}

	# burn-in and thinning
	draws <- .sim_thin_draws(fit$BETA, fit$VC, burn_in, thin)
	BETA <- draws$BETA
	VC <- draws$VC
	stored_index <- draws$stored_index

	n_mcmc <- nrow(BETA)

	# covariates
	X <- .sim_ame_design(fit, object, newdata, BETA, n_row, n_col)

	Y_sims <- vector("list", nsim)
	if (return_latent) {
		Z_sims <- vector("list", nsim)
	}

	# simulate networks
	for (i in 1:nsim) {
		s <- sample(1:n_mcmc, 1)
		beta <- BETA[s, ]

		# variance components of this draw
		vc <- .sim_vc_draw(VC, s, symmetric, bip)
		s2 <- vc$s2
		rho <- vc$rho

		EZ <- .sim_ame_eta(fit, beta, X, vc, n_row, n_col, bip, symmetric)

		# simulate Y; an ordinal draw takes the fitted network (one period) as its category template
		Y_sim <- .sim_family_draw(family, EZ, rho, s2, bip, symmetric, fit, stored_index[s], 1L)

		# the actor names of the data, as the posterior route gives them
		cell_names <- if (identical(dim(fit$YPM), dim(Y_sim))) dimnames(fit$YPM)
		dimnames(Y_sim) <- cell_names
		Y_sims[[i]] <- Y_sim
		if (return_latent) {
			Z_sim <- simZ(EZ, rho, s2, bipartite = bip)
			dimnames(Z_sim) <- cell_names
			Z_sims[[i]] <- Z_sim
		}
	}

	result <- list(
		Y = Y_sims,
		family = family,
		method = "conditional approximation",
		mode = mode
	)

	if (return_latent) {
		result$Z <- Z_sims
	}

	class(result) <- "ame.sim"
	return(result)
}

# the design of the simulated networks: newdata built as the fit's design, else the fit's design,
# else one zero covariate (with a warning when the fit has coefficients)
.sim_ame_design <- function(fit, object, newdata, BETA, n_row, n_col) {
	if (!is.null(newdata)) {
		# the design built as the fit's, in coefficient order, as the joint replicates build it:
		# covariates by name or on the data's actors as given, others at their fitted values
		X <- .joint_new_design(object, newdata)
	} else {
		if (!is.null(fit[["X"]])) {
			X <- fit[["X"]]
		} else {
			if (ncol(BETA) > 0L) cli::cli_warn(paste0(
				"Original covariates not stored in model. Using zero covariates. ",
				"Consider providing covariates via newdata argument."
			))
			X <- array(0, dim = c(n_row, n_col, 1))
		}
	}
	X
}

# the linear predictor of one simulated network: coefficients beta on the design X, sender and
# receiver effects (saved draws, else the posterior means with their spread, at the variances of vc)
# and the multiplicative term (a saved draw, else the posterior-mean factors) less the average the
# reported intercept carries; symmetrised for a symmetric fit
.sim_ame_eta <- function(fit, beta, X, vc, n_row, n_col, bip, symmetric) {
	# additive effects from saved draws when available, else from the posterior means
	a <- .sim_effect_draw(fit$a_samples, fit$APM, fit$APM_sd, n_row, vc$va)
	if (isTRUE(symmetric) && !bip) {
		b <- a
	} else {
		b <- .sim_effect_draw(fit$b_samples, fit$BPM, fit$BPM_sd, n_col, vc$vb)
	}

	# linear predictor
	EZ <- .sim_linear_predictor(beta, X, n_row, n_col)

	EZ <- EZ + outer(a, b, "+")

	# multiplicative effects from a saved draw (its own product: U G V' with its G draw, and
	# U V' otherwise, symmetric draws storing V = U L), else the posterior-mean factors
	if (!is.null(fit$U_samples) && !is.null(fit$V_samples) &&
			(!bip || !is.null(fit$G_samples))) {
		uidx <- sample.int(dim(fit$U_samples)[3], 1)
		U_s <- matrix(fit$U_samples[, , uidx], dim(fit$U_samples)[1L])
		V_s <- matrix(fit$V_samples[, , uidx], dim(fit$V_samples)[1L])
		EZ <- EZ + if (bip) {
			U_s %*% matrix(fit$G_samples[, , uidx], ncol(U_s)) %*% t(V_s)
		} else U_s %*% t(V_s)
		# less the average that draw's reported intercept carries (fit$UV_MEAN)
		EZ <- EZ - .lame_uv_mean_at(fit, if (length(fit$uv_draw_index) >= uidx) fit$uv_draw_index[uidx] else uidx, 1L)
	} else if (!is.null(fit$U) && NCOL(fit$U) > 0L) {
		# the posterior-mean factors carry UVPM plus the mean average the reported intercept carries
		if (is.matrix(fit[["UV_MEAN", exact = TRUE]])) EZ <- EZ - mean(fit[["UV_MEAN", exact = TRUE]])
		U_s <- fit$U
		if (bip && !is.null(fit[["V"]]) && !is.null(fit[["G"]])) {
			EZ <- EZ + U_s %*% fit[["G"]] %*% t(fit[["V"]])
		} else if (!bip && isTRUE(symmetric) && !is.null(fit$L)) {
			# symmetric fits store U and L: the term is U L U'
			EZ <- EZ + U_s %*% .sim_L_matrix(fit$L) %*% t(U_s)
		} else if (!bip && !is.null(fit[["V"]])) {
			EZ <- EZ + U_s %*% t(fit[["V"]])
		}
	}

	if (symmetric && !bip) {
		EZ <- (EZ + t(EZ)) / 2
	}
	EZ
}
