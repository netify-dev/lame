#' Predict method for AME models
#'
#' @description
#' Generate predictions from fitted AME models, including point estimates
#' and predictive distributions.
#'
#' @param object Fitted AME model object
#' @param newdata Optional dyadic covariates for prediction: a single
#'   3-D array (\code{n x n x p_dyad}) whose slices match the dyadic
#'   covariates the model was fit with (same order; do not include the
#'   intercept or nodal-covariate slices). Nodal covariates cannot be
#'   changed at prediction time -- their fitted contribution is reused.
#'   Rows and columns without names are read on the actors of the data as
#'   given at fit time, in that order; named ones by name. Actors the fit left
#'   out (\code{fit$dropped_actors}) are removed first.
#'   A matrix (one covariate), a data frame, a \code{Matrix} matrix or a named list of
#'   matrices is read as the fit reads \code{Xdyad}. Named actors the data did not hold are
#'   dropped; an actor of the data they lack is refused (class \code{lame_covariate_actors}).
#'   When omitted, the fitted design is used. On the response scale a binary
#'   fit's probabilities are averaged over the stored joint draws, as its
#'   \code{YPM} is (when the fit kept no draws of its effects and positions, the
#'   fitted probability moved along the probit scale by the change of the
#'   linear predictor, so the fit's own covariates return its \code{YPM}); a Poisson fit gives the mean count at the
#'   posterior-mean predictor and variance, as its \code{YPM} does. Explicit ordinal response predictions
#'   average numeric category expectations over matched predictor and cutpoint
#'   draws. Ordinal fits with data-induced cutpoints predict the response by
#'   the rule of their \code{YPM}: at each stored draw, one network is
#'   replicated at the new predictor and cut at the observed category shares,
#'   and the categories are averaged over the draws; the replicates are simulated from the
#'   stored draws with the fit's seed, so a call repeats its values and leaves the session's stream
#'   unchanged; at the fit's own covariates they differ from the fitted values
#'   by simulation error only. Ordinal newdata predictions require saved draws for enabled
#'   additive and latent effects; disabled effects and zero latent rank require
#'   no such draws.
#' @param type Character; type of prediction:
#'   - "response": predicted values on response scale (default)
#'   - "link": predicted values on link scale
#'   - "distribution": full posterior predictive distribution
#' @param n_samples For type="distribution", number of posterior samples
#' @param include_uncertainty Logical; include joint parameter uncertainty (default TRUE).
#'   Requires aligned additive and latent draws saved through
#'   \code{posterior_options(save_ab = TRUE, save_UV = TRUE)}. With FALSE,
#'   only observation noise is simulated around the fitted mean predictor.
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#'
#' @return Depending on type:
#'   - "response"/"link": Matrix of predictions
#'   - "distribution": Array of posterior predictive samples
#'
#' @details Without \code{newdata}, \code{type = "response"} returns the
#'   stored \code{YPM} (see \code{\link{fitted.ame}}). Response and link
#'   predictions of a one-mode network hold \code{NA} on the diagonal, as
#'   \code{fitted()} does.
#'
#'   For MCMC Poisson models the response is the mean count of a cell,
#'   \eqn{\exp(\eta + \sigma^2 / 2)}, at the posterior mean \eqn{\eta} of its
#'   linear predictor and the posterior mean \eqn{\sigma^2} of the residual
#'   variance (the model is \eqn{Y \sim \mathrm{Poisson}(\exp(z))},
#'   \eqn{z \sim N(\eta, \sigma^2)}). The stored \code{YPM} holds it, and
#'   \code{newdata} predictions use the same form at the new linear predictor.
#'   \code{type = "distribution"} draws counts from the posterior predictive
#'   distribution instead.
#'
#' @author Cassy Dorff, Shahryar Minhas, Tosin Salau
#'
#' @examples
#' \donttest{
#' # Fit model
#' data(YX_nrm)
#' # chains = 1 keeps the example short; the default runs two chains and compares them
#' fit <- ame(YX_nrm$Y, Xdyad = YX_nrm$X, R = 2,
#'            nscan = 100, burn = 10, odens = 1, verbose = FALSE, chains = 1)
#'
#' # Point predictions
#' Y_pred <- predict(fit)
#'
#' # Predictions on link scale
#' Y_link <- predict(fit, type = "link")
#' }
#'
#' @export
predict.ame <- function(
	object,
	newdata = NULL,
	type = c("response", "link", "distribution"),
	n_samples = 100,
	include_uncertainty = TRUE,
	...
) {
	.lame_refuse_dots(list(...), "predict")
	# newdata in the forms the fit takes, read by actor name where named (R/entry_data.R)
	newdata <- .lame_newdata_one(newdata, object, 1L, "dyad", strict = TRUE)
	# argument checks (R/check_args.R)
	.chk_newdata(newdata)
	type <- .chk_choice(type)
	.chk_count(n_samples, min = 1)
	.chk_flag(include_uncertainty)
	.lame_require_draws(object, "predict")

	type <- .chk_choice(type)
	# unnamed newdata is read on the data's actors as given, named newdata by name; the actors the
	# fit left out are removed (decision R14)
	newdata <- .lame_newdata_on_grid(newdata, object, 1L, "dyad")

	# network dimensions
	n <- ifelse(object$mode == "bipartite", object$nA, nrow(object$YPM))
	m <- ifelse(object$mode == "bipartite", object$nB, ncol(object$YPM))

	# newdata must carry one slice per dyadic coefficient
	if (!is.null(newdata)) {
		if (!is.array(newdata) || length(dim(newdata)) != 3) {
			.lame_abort("newdata must be a 3-dimensional array", class = "lame_bad_argument")
		}
		if (dim(newdata)[1] != n || dim(newdata)[2] != m) {
			.lame_abort(c(
				"{.arg newdata} must cover the {n} x {m} actors of the fit; it has {dim(newdata)[1]} x {dim(newdata)[2]}.",
				"i" = "Give a value for every fitted actor ({.code NA} where it is not known)."
			), class = c("lame_covariate_actors", "lame_bad_argument"))
		}
		# one slice per dyadic coefficient, by name or by position (R96, R107)
		beta_names <- colnames(object$BETA)
		if (!is.null(beta_names)) .lame_newdata_cov_index(dimnames(newdata)[[3L]], dim(newdata)[3L], grep("_dyad$|\\.dyad$", beta_names, value = TRUE))
		# realign named newdata to the fit's sorted actor order, which APM, BPM and UVPM follow
		actor_order <- .fit_actor_order(object)
		X <- .reorder_newdata_actors(newdata, actor_order$rows, actor_order$cols)
	} else {
		X <- NULL
		actor_order <- .fit_actor_order(object)
	}

	if (type == "distribution") {
		return(predict_distribution(object, X, n_samples, include_uncertainty))
	} else {
		if (!is.null(X)) {
			# linear predictor: dyad slices from newdata, intercept and nodal slices held at their
			# fitted values (.xbeta_newdata(), shared with predict.lame() and the forecaster)
			beta_mean <- if (length(dim(object$BETA)) == 3L)
				apply(object$BETA, 2, mean) else colMeans(object$BETA)
			beta_names <- if (length(dim(object$BETA)) == 3L)
				dimnames(object$BETA)[[2]] else colnames(object$BETA)
			names(beta_mean) <- beta_names
			XB <- .xbeta_newdata(beta_mean, X, object[["X"]], n, m)

			# additive effects; symmetric fits store one effect (BPM is NULL) that enters both margins
			if (!is.null(object$APM)) {
				for (i in 1:n) XB[i, ] <- XB[i, ] + object$APM[i]
			}
			if (!is.null(object$BPM)) {
				for (j in 1:m) XB[, j] <- XB[, j] + object$BPM[j]
			} else if (isTRUE(object$symmetric) && !is.null(object$APM)) {
				for (j in 1:m) XB[, j] <- XB[, j] + object$APM[j]
			}

			# multiplicative effects
			UVPM <- reconstruct_UVPM(object)
			if (!is.null(UVPM)) {
				XB <- XB + UVPM
			}

			EZ <- XB
			# label with the fit's sorted actor order, matching fitted() and YPM
			row_nm <- rownames(object$YPM) %||% actor_order$rows
			col_nm <- colnames(object$YPM) %||% actor_order$cols
			if (!is.null(row_nm) && length(row_nm) == nrow(EZ))
				rownames(EZ) <- row_nm
			if (!is.null(col_nm) && length(col_nm) == ncol(EZ))
				colnames(EZ) <- col_nm
			# no self-tie on a one-mode network, as in fitted()
			one_mode <- !identical(object$mode, "bipartite") && n == m
			if (one_mode) diag(EZ) <- NA_real_
			# inverse link for type = "response", else EZ on the link scale; an ordinal
			# response is the expected category by the rule of the fit's own YPM
			if (type == "response") {
				out <- if (identical(object$family, "ordinal")) {
					design <- .build_full_design(X, beta_names, object[["X"]], n, m)
					if (identical(object$ordinal_cutpoints, "explicit")) .ordinal_joint_response_mean(object, design)
					else .ordinal_induced_response_mean(object, design)
				} else if (identical(object$family, "binary")) {
					# the probability averaged over the stored joint draws, as the fit's YPM is; without
					# the draws, the fitted probability moved by the change of the predictor
					.ame_newdata_binary_mean(object, X, beta_names, n, m) %||%
						.binary_mean_from_fitted(EZ, object$YPM, reconstruct_EZ(object))
				} else .fit_to_response(object, EZ)
				dimnames(out) <- dimnames(EZ)
				if (one_mode) diag(out) <- NA_real_
				return(out)
			}
			return(EZ)
		} else {
			if (type == "link") {
				EZ <- reconstruct_EZ(object)
				return(EZ)
			} else {
				# YPM is the stored response-scale posterior summary
				return(object$YPM)
			}
		}
	}
}

#' Generate posterior predictive distribution
#' @noRd
predict_distribution <- function(object, X, n_samples, include_uncertainty) {
	if (length(n_samples) != 1L || !is.finite(n_samples) || n_samples < 1L || n_samples != as.integer(n_samples))
		.lame_abort("n_samples must be a positive integer.")
	if (include_uncertainty) {
		state <- .joint_predictive_state(object)
		design <- if (is.null(X)) NULL else .build_full_design(
			X,
			colnames(object$BETA),
			object[["X"]],
			nrow(object$YPM),
			ncol(object$YPM)
		)
		out <- .simulate_joint(object, state, n_samples, designs = if (is.null(design)) NULL else list(design))
		y <- simplify2array(out$Y)
		attr(y, "draw_index") <- out$draw_index
		return(y)
	}
	eta <- predict(object, newdata = X, type = "link")
	fixed <- object
	fixed$BETA <- matrix(colMeans(object$BETA), nrow = 1L, dimnames = list(NULL, colnames(object$BETA)))
	fixed$VC <- matrix(colMeans(object$VC), nrow = 1L, dimnames = list(NULL, colnames(object$VC)))
	if (!is.null(object$ALPHA)) fixed$ALPHA <- matrix(colMeans(object$ALPHA), nrow = 1L)
	simplify2array(lapply(seq_len(n_samples), function(i) .predictive_observation(eta, fixed, 1L)$Y))
}

# probabilities of a binary fit at a new design, averaged over the stored joint draws as the fit's
# YPM is; NULL when the fit did not keep the draws of its effects and positions
.ame_newdata_binary_mean <- function(object, X, beta_names, n, m) {
	state <- tryCatch(.joint_predictive_state(object), error = .lame_halt_through(function(e) NULL))
	if (is.null(state)) return(NULL)
	design <- .build_full_design(X, beta_names, object[["X"]], n, m)
	sym <- isTRUE(object$symmetric) && !identical(object$mode, "bipartite")
	p <- 0
	for (s in state$index) {
		eta <- .joint_predictor(object, state, s, 1L, design)
		if (sym) eta <- (eta + t(eta)) / 2
		p <- p + stats::pnorm(eta)
	}
	p / length(state$index)
}

# probabilities of a binary fit at a new linear predictor `eta` when the fit kept no draws of its
# effects and positions: the fitted probability `ypm` moved along the probit scale by the change of
# the predictor from the fitted `ez`, scaled by the slope of qnorm(ypm) on ez over the fit's cells
# (the attenuation that averaging over the draws gave the fitted probabilities). At the fitted
# design it is the fitted probability; cells are matched by actor name where both are named
.binary_mean_from_fitted <- function(eta, ypm, ez) {
	q_all <- stats::qnorm(ypm)
	ok <- is.finite(q_all) & is.finite(ez)
	k <- sum(q_all[ok] * ez[ok]) / sum(ez[ok]^2)
	k <- if (is.finite(k) && k > 0) min(k, 1) else 1
	dn <- dimnames(eta)
	if (!is.null(dn[[1L]]) && !is.null(dn[[2L]]) && all(dn[[1L]] %in% rownames(ypm)) && all(dn[[2L]] %in% colnames(ypm))) {
		q_all <- q_all[dn[[1L]], dn[[2L]], drop = FALSE]
		ez <- ez[dn[[1L]], dn[[2L]], drop = FALSE]
	} else if (!identical(dim(eta), dim(ypm))) {
		q_all <- ez <- matrix(NA_real_, nrow(eta), ncol(eta))
	}
	# a cell the fit holds no probability for is read at the attenuated predictor itself
	anchored <- !is.na(q_all) & is.finite(ez)
	p <- stats::pnorm(k * eta)
	p[anchored] <- stats::pnorm(q_all[anchored] + k * (eta[anchored] - ez[anchored]))
	matrix(p, nrow(eta), ncol(eta), dimnames = dn)
}

# expected category of a data-induced ordinal fit at a new design, by the rule of the fit's YPM:
# at each stored draw, one replicated network cut at the observed category shares, averaged over
# the draws. the replicates use a fixed stream so that a prediction repeats, and the caller's
# stream is restored
.ordinal_induced_response_mean <- function(fit, design) {
	state <- .joint_predictive_state(fit)
	.lame_with_fit_seed(fit)
	eta <- .joint_predictor_draws(fit, state, state$index, 1L, design)
	d <- attr(eta, "grid_dim")
	out <- .predictive_mean_draws(eta, fit, state$index, 1L, d[1L], d[2L])
	if (identical(dim(out), dim(fit$YPM))) dimnames(out) <- dimnames(fit$YPM)
	out
}

#' Transform linear predictor to response scale
#' @noRd
transform_to_response <- function(Z, family, s2 = 0, exposure = 1) {
	switch(
		family,
		normal = Z,
		binary = pnorm(Z),
		# mean count of a Poisson-lognormal cell: Z is the unexposed log rate, s2 the
		# variance of its lognormal layer, exposure the offset
		poisson = if (exposure == 0) Z * 0 else exp(Z + s2 / 2 + log(exposure)),
		ordinal = Z, # link scale: no cutpoints here
		Z # default passthrough
	)
}

#' Extract fitted values from AME model
#'
#' Returns the stored response-scale summary (YPM): the average over the
#' stored draws of the mean response given each draw. For binary models these
#' are tie probabilities, for normal models the linear predictor, and for
#' ordinal models with explicit cutpoints the expected category value. For
#' data-induced ordinal models they are the average of ten
#' outcomes replicated at each stored draw. For MCMC Poisson models, these are mean counts,
#' \eqn{\exp(\eta + \sigma^2 / 2)}, at the posterior mean \eqn{\eta} of the
#' linear predictor and the posterior mean \eqn{\sigma^2} of the residual
#' variance, the form the fast estimators report. Predictive quantiles and
#' event probabilities come from \code{predict(type = "distribution")}.
#'
#' @param object Fitted AME model object (class "ame").
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#'
#' @return An n x n matrix (unipartite) or nA x nB matrix (bipartite) of
#'   fitted values on the response scale. Diagonal entries are \code{NA} for
#'   unipartite networks.
#'
#' @seealso \code{\link{predict.ame}} for predictions with type control,
#'   \code{\link{residuals.ame}} for residuals
#'
#' @author Cassy Dorff, Shahryar Minhas, Tosin Salau
#'
#' @export
fitted.ame <- function(object, ...) {
	.lame_refuse_dots(list(...), "fitted")
	.lame_require_draws(object, "fitted")
	return(object$YPM)
}

#' Extract residuals from AME model
#'
#' Computes residuals as the difference between observed values and fitted
#' values. For \code{type = "response"}, returns \code{Y - fitted(object)}.
#' For \code{type = "pearson"}, returns response residuals scaled by the
#' standard deviation the family assigns to a response with that fitted value
#' \eqn{\mu} (\code{fitted(object)}, which for a Poisson fit already carries
#' the exposure):
#' \tabular{ll}{
#'   \strong{family} \tab \strong{variance} \cr
#'   normal \tab \eqn{\sigma^2_e}, the posterior mean residual variance \cr
#'   binary \tab \eqn{\mu (1 - \mu)} \cr
#'   poisson \tab \eqn{\mu + \mu^2 (e^{\sigma^2_e} - 1)}, the variance of a
#'     count when \eqn{y \sim \mathrm{Poisson}(e^z)} and
#'     \eqn{z \sim N(\eta, \sigma^2_e)} \cr
#'   ordinal \tab the variance of the category distribution whose mean is
#'     \eqn{\mu}; with explicit cutpoints the posterior-mean cutpoints, with
#'     data-induced cutpoints those that reproduce the observed category
#'     shares (the rule the posterior predictive draws use)
#' }
#' A fitted value on the edge of the response (a probability of exactly 0 or
#' 1, a mean count of 0, the lowest or highest ordinal level) has variance
#' zero: a cell observed at that value has residual 0, any other cell there
#' has no standardised residual and is \code{NA}.
#'
#' @param object Fitted AME model object (class "ame").
#' @param type Character; \code{"response"} (default) for raw residuals or
#'   \code{"pearson"} for standardized residuals.
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#'
#' @return An n x n matrix (unipartite) or nA x nB matrix (bipartite) of
#'   residuals. Entries where the original data was \code{NA} remain \code{NA}.
#'
#' @seealso \code{\link{fitted.ame}}, \code{\link{predict.ame}}
#'
#' @author Cassy Dorff, Shahryar Minhas, Tosin Salau
#'
#' @export
residuals.ame <- function(object, type = c("response", "pearson"), ...) {
	.lame_refuse_dots(list(...), "residuals")
	# argument checks (R/check_args.R)
	type <- .chk_choice(type)
	.lame_require_draws(object, "residuals")
	type <- .chk_choice(type)

	# exact lookup: `$Y` would partial-match `$YPM` on fits without Y (amen fits) and zero every residual
	Y <- object[["Y", exact = TRUE]] %||% object[["Y_obs", exact = TRUE]]
	if (is.null(Y)) {
		.lame_abort(c(
			"This fit does not store the observed {.var Y}, so residuals cannot be computed.",
			"i" = "Refit with {.fn lame::ame}, which retains {.var Y} on the fit object."
		))
	}

	if (type == "response") {
		return(Y - object$YPM)
	} else {
		# Pearson residuals scaled by the family's variance at the fitted value
		eta <- if (identical(object[["family", exact = TRUE]], "ordinal")) reconstruct_EZ(object)
		return(.pearson_residual(object, Y, object$YPM, eta))
	}
}

#' Predict method for LAME models
#'
#' @description
#' Generate predictions from a fitted longitudinal AME model. Returns a list of
#' matrices (one per time point) on the requested scale.
#'
#' @param object Fitted LAME model object.
#' @param newdata Optional dyadic covariate arrays. With \code{h = 0}, a list of
#'   \code{T} arrays (\code{[n_row, n_col, p]} each, same actors as the fit) for
#'   counterfactual in-sample predictions; \code{NULL} returns the training-data
#'   predictions. With \code{h > 0}, a list of \code{h} arrays for the future
#'   periods; \code{NULL} reuses the last fitted period's covariates, which
#'   scores the forecast against stale covariates whenever they vary over time.
#'   A list named with the fit's periods is placed by period name, an unnamed
#'   one by position (other names are refused, class \code{lame_newdata_periods}).
#'   One array (or matrix, or data frame) given instead of a list is used for
#'   every period, as a covariate given once is at fit time. Rows and
#'   columns without names are read on the actors of that period's data as given
#'   at fit time; named ones by name, and actors the fit left out
#'   (\code{fit$dropped_actors}) are removed first. The predictions at
#'   \code{h = 0} are named by period, and a one-mode network has \code{NA} on
#'   the diagonal, as without \code{newdata}. On the response scale a binary
#'   fit's probabilities are averaged over the stored draws, as the fit's own
#'   are, so the fit's own covariates return \code{predict(fit)}; a fit that
#'   kept no draws of its effects and positions moves its fitted probability
#'   along the probit scale by the change of the linear predictor, scaled by
#'   the slope of the fitted probit on the fitted predictor, so the fit's own
#'   covariates again return \code{predict(fit)}. A data-induced ordinal fit predicts the
#'   category by the rule of its own fitted values: at each stored draw, one
#'   network is replicated at the new predictor and cut at the observed
#'   category shares, and the categories are averaged over the draws. These predictions are
#'   simulated from the stored draws with the fit's seed, so a call repeats its
#'   values and leaves the session's stream unchanged; at the fit's own
#'   covariates they differ from \code{predict(fit)} by simulation error only.
#'   A Poisson fit gives the mean count at the posterior-mean predictor and
#'   variance, as its fitted values do (the mean count per draw has no finite
#'   posterior mean).
#' @param type Character; \code{"response"} (default) or \code{"link"}.
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#'
#' @return With \code{interval = "none"} and \code{by_draw = FALSE}, a list of
#'   prediction matrices (one per period, or per horizon when \code{h > 0}).
#'   With \code{by_draw = TRUE}, an \code{[n_row, n_col, h, n_draws]} array.
#'   With \code{interval = "credible"} or \code{"prediction"}, a list of
#'   \code{h} lists holding \code{$lower}, \code{$median} and \code{$upper}
#'   matrices.
#'
#' @details For \code{h > 0} only \eqn{U_t V_t'} is identified, so each
#'   posterior draw of the coordinates carries its own rotation and sign and
#'   the product of the posterior-mean coordinates falls well short of the
#'   posterior mean of the product (\code{UVPM}, or \code{ULUPM} on symmetric
#'   fits). Under the element-wise AR(1),
#'   \eqn{E[u_{T+h} v_{T+h}'] = \rho_{uv}^{2h} E[u_T v_T']} off the diagonal,
#'   so the forecast carries \code{UVPM} at period \eqn{T} forward by
#'   \eqn{\rho_{uv}^{2h}} and each draw's propagated coordinates enter only as
#'   the deviation around that mean. On a fit with moving positions whose
#'   reported intercept carries the product's average the decay acts on the product as drawn, \code{UVPM}
#'   plus the average that the reported intercept carries (\code{UV_MEAN} at
#'   period \eqn{T}), and that average comes off the intercept. Static
#'   positions are carried forward unchanged. Dynamic additive effects are
#'   propagated as
#'   their actor level plus an AR(1) deviation.
#'
#'   For MCMC Poisson models the response is the mean count of a cell in a
#'   period, \eqn{e_t \exp(\eta + \sigma^2 / 2)}, with \eqn{e_t} the exposure
#'   of the period (\code{period_exposure}; one without), \eqn{\eta} the
#'   posterior mean of the linear predictor and \eqn{\sigma^2} the posterior
#'   mean of the residual variance. The stored \code{YPM} holds it in sample,
#'   \code{newdata} predictions use the same form at the new linear predictor,
#'   and a forecast point (\code{h > 0}) uses the means of the forecast linear
#'   predictor and of the variance over the forecast draws, and the exposure
#'   \code{newexposure}. With \code{by_draw = TRUE} the draws' own conditional
#'   means, \eqn{e \exp(\eta_s + \sigma_s^2 / 2)}, are returned and
#'   \code{interval = "credible"} summarizes them; with
#'   \code{interval = "prediction"} the summaries are of simulated counts.
#'
#' @param h Integer >= 0: forecast horizon. When \code{h = 0} (default),
#'   returns in-sample predictions as before. When \code{h > 0}, propagates
#'   the AR(1) (or RW1) state-space model forward by \code{h} periods and
#'   returns a list of \code{h} matrices (one per future period). For a fit
#'   with no dynamic component the forecast repeats the fitted values of the
#'   last period. On the response scale a data-induced ordinal forecast is the
#'   expected category, its outcomes replicated with the category shares of the
#'   last period, as \code{YPM} in sample. Warns
#'   when posterior
#'   \eqn{\rho_\beta} is near 1.
#'   Coefficient innovations retain the fitted design-based scale. An AR(1)
#'   coefficient reverts to its long-run mean and an RW1 coefficient keeps its
#'   last level; an RW2 or Matern 3/2 coefficient is drawn from the Gaussian
#'   conditional of its prior over the fitted and future periods (an RW2 path
#'   extends its last slope, a Matern path returns toward zero over its length
#'   scale), each at the draw's innovation scale. Actor-specific slopes
#'   (\code{dynamic_beta_per_actor}) move from each draw's last-period slopes by
#'   their AR(1) conditioned on the sum over actors being zero: over gap \eqn{d},
#'   \eqn{\theta_{T+d} = \rho^d \theta_T} plus independent innovations of variance
#'   \eqn{\sigma^2 (1 - \rho^{2d}) / (1 - \rho^2)}, centred over the actors
#'   (\code{RHO_ACTOR}, \code{SIGMA_ACTOR}).
#'   Moving coefficients, moving positions and moving effects take the gaps of
#'   \code{time_index} and move over the last fitted gap \eqn{d} into every
#'   future period: an AR(1) coefficient with persistence \eqn{\rho^d} and
#'   innovation variance \eqn{\sigma^2 (1 - \rho^{2d}) / (1 - \rho^2)}, an RW1
#'   path (and the intercept path of \code{dynamic_ab}) with variance
#'   \eqn{\sigma^2 d}, RW2 and Matern 3/2 paths by their conditional at the
#'   future times; positions of kinds ar1, t and snap and the deviations of
#'   \code{dynamic_ab} likewise, a snap position resetting over gap \eqn{d}
#'   with probability \eqn{1 - (1 - \pi)^d}, \eqn{\pi} = \code{pi_snap}.
#'   In a model with an intercept the innovations of the \code{dynamic_ab}
#'   deviations are centred over the actors in each future period, as in the
#'   sampler: they sum to zero over the \eqn{n} actors (rows for the sender
#'   effects, columns for the receiver effects), and one actor's innovation
#'   has variance \eqn{(1 - 1/n)} times the one above.
#' @param by_draw When \code{TRUE} and \code{h > 0}, returns an
#'   \code{n x n x h x n_draws} array of per-draw forecasts instead of
#'   per-period means.
#' @param interval One of \code{"none"} (default), \code{"credible"} or
#'   \code{"prediction"}. When \code{h > 0}, the per-period output is a list
#'   of length-3 lists with \code{$lower}, \code{$median}, \code{$upper}
#'   matrices computed at the \code{probs} quantiles across posterior draws.
#'   \code{"credible"} is the interval of the conditional mean
#'   \eqn{E[Y_{T+h} \mid \theta_{T+h}]} given each propagated parameter state:
#'   it carries the posterior uncertainty in that state
#'   and adds no observation noise, so it is narrower than the spread of
#'   realised outcomes and under-covers them (on simulated 30-actor normal
#'   panels its nominal 95 percent interval covered 51 to 61 percent of
#'   held-out cells). \code{"prediction"} adds the outcome noise on top of
#'   that mean: a draw from \eqn{N(\eta, ve)} per posterior draw and cell for
#'   \code{"normal"}, a count from \eqn{Poisson(e^{z})} with
#'   \eqn{z \sim N(\eta, ve)} for \code{"poisson"}. For explicit ordinal models,
#'   credible intervals summarize numeric category expectations using matched
#'   saved cutpoints; prediction intervals summarize category draws including
#'   unit Gaussian observation noise. For \code{"binary"} and data-induced
#'   ordinal models, this option retains the
#'   existing credible interval convention and reports that choice. Ignored for in-sample
#'   (\code{h = 0}) predictions.
#'   Outcome forecasts preserve symmetric and within-dyad observation dependence.
#'   Their unipartite diagonals are missing; bipartite diagonal cells are retained.
#'   They are refused for \code{dynamic_rho = TRUE}, which supplies no law
#'   for future reciprocity; conditional-mean forecasts remain available.
#' @param probs Length-2 vector of lower / upper quantiles for the
#'   interval when \code{interval} is \code{"credible"} or
#'   \code{"prediction"}. Default \code{c(0.025, 0.975)}.
#' @param newexposure Optional length-\code{h} non-negative numeric
#'   vector of future-period exposures (Poisson only). When omitted
#'   and the fit has \code{period_exposure} stored, defaults to the
#'   last observed exposure; when both are absent, defaults to 1.
#' @param n_draws Number of posterior draws to use when \code{h > 0}.
#'   Default \code{NULL} uses all stored draws. Ignored for in-sample
#'   (\code{h = 0}) predictions.
#' @param seed Optional RNG seed for the \code{h > 0} forecast draws,
#'   making forecasts reproducible. Ignored when \code{h = 0}.
#' @method predict lame
#' @export
predict.lame <- function(
	object,
	newdata = NULL,
	type = c("response", "link"),
	h = 0L,
	by_draw = FALSE,
	interval = c("none", "credible", "prediction"),
	probs = c(0.025, 0.975),
	newexposure = NULL,
	n_draws = NULL,
	seed = NULL,
	...
) {
	.lame_refuse_dots(list(...), "predict")
	# a covariate given once is used for every period, as at fit time (R/entry_data.R)
	fc <- is.numeric(h) && length(h) == 1L && is.finite(h) && h > 0
	newdata <- .lame_newdata_panel(newdata, object, if (fc) h else length(object$YPM %||% object$EZ), "dyad", forecast = fc, strict = !fc)
	# argument checks (R/check_args.R)
	.chk_newdata(newdata)
	type <- .chk_choice(type)
	.chk_count(h)
	.chk_flag(by_draw)
	interval <- .chk_choice(interval)
	.chk_numbers(probs, lower = 0, upper = 1, len = 2L)
	.chk_numbers(newexposure, lower = 0, null_ok = TRUE)
	.chk_count(n_draws, min = 1, null_ok = TRUE)
	.chk_seed(seed, null_ok = TRUE)
	.lame_require_draws(object, "predict")
	type <- .chk_choice(type)
	interval <- .chk_choice(interval)
	family <- object$family %||% "normal"
	# a forecast's newdata (future periods) loses the actors the fit left out, by name; in-sample
	# newdata is placed below, by period and on each period's actors (decision R14)
	if (!is.null(h) && length(h) == 1L && is.finite(h) && h > 0L) newdata <- .lame_newdata_kept(newdata, object$dropped_actors)

	# h > 0 forecasts the AR(1)/rw1 state forward through .forecast_lame(); negative h is refused
	if (!is.null(h) && length(h) == 1L && is.finite(h) && h < 0L) {
		.lame_abort("{.arg h} must be at least 0; got {.val {h}}.")
	}
	explicit_ordinal <- identical(family, "ordinal") && identical(object$ordinal_cutpoints, "explicit")
	want_interval <- interval %in% c("credible", "prediction")
	if (!is.null(h) && h > 0L) {
		return(.predict_lame_forecast(object, newdata, type, h, by_draw, interval, probs, newexposure, n_draws, seed,
			family, explicit_ordinal, want_interval))
	} else if (want_interval) {
		cli::cli_warn(c(
			"{.code interval = \"{interval}\"} only has an effect for {.code h > 0} forecasts.",
			"i" = "Ignoring for in-sample predictions."
		))
	}

	# training-data predictions
	if (is.null(newdata)) {
		if (type == "response") {
			# return the stored response-scale summary, as in fitted.lame
			if (!is.null(object$YPM)) return(.lame_stored_fitted(object))
		}
		EZ <- if (is.null(object$EZ)) NULL else .lame_stored_link(object)
		if (is.null(EZ)) {
			cli::cli_warn("EZ not available in model object")
			return(object$YPM)
		}
		if (type == "link") return(EZ)
		out <- lapply(seq_along(EZ), function(t) .fit_to_response(object, EZ[[t]], t))
		names(out) <- names(EZ)
		return(out)
	}

	# newdata counterfactual predictions
	actor_slopes <- !is.null(object$dynamic_beta_per_actor)
	if (actor_slopes && (!identical(object$per_actor_model_version, 2L) ||
			!is.matrix(object$theta_actor_mean) || is.null(object$per_actor_design_idx))) {
		.lame_abort(c(
			"Counterfactual predictions require corrected actor-specific coefficient summaries.",
			"i" = "Refit with the current package and {.code keep_per_actor = \"summary\"} or {.code \"draws\"}."
		))
	}
	# the new design of each period, other terms held fixed
	nd <- .lame_newdata_designs(object, newdata)
	n_t <- length(nd$designs)
	ez_new <- .predict_lame_newdata_link(object, nd, type, explicit_ordinal, actor_slopes)
	actor_order <- nd$actor_order
	new_designs <- nd$designs
	# periods named as the fit's, and no self-ties in a one-mode network
	one_mode <- !identical(object$mode, "bipartite")
	finish <- function(out) {
		out <- lapply(out, function(x) {
			if (one_mode && nrow(x) == ncol(x)) diag(x) <- NA_real_
			x
		})
		names(out) <- names(object$EZ)
		out
	}
	if (type == "link" || explicit_ordinal) return(finish(ez_new))
	# the response-scale mean by the rule of the fit's own fitted values: a binary probability
	# averaged over the stored joint draws, a data-induced ordinal category averaged over replicates
	# drawn at each stored draw (with the fit's seed); without the draws, a binary probability is the
	# fitted one moved by the change of the predictor and an ordinal category is drawn at the posterior means
	if (family %in% c("binary", "ordinal")) {
		avg <- .lame_newdata_response_mean(object, new_designs, actor_order, ez_new)
		return(finish(lapply(seq_len(n_t), function(t) {
			p <- avg[[t]]
			dimnames(p) <- dimnames(ez_new[[t]])
			p
		})))
	}
	finish(lapply(seq_along(ez_new), function(t) .fit_to_response(object, ez_new[[t]], t)))
}

# the forecast of predict.lame() for h > 0 periods: the draw mean of each period, or with an interval
# its lower, median and upper quantiles (probs) per cell; "prediction" draws the outcome of the families
# with response-scale noise
.predict_lame_forecast <- function(object, newdata, type, h, by_draw, interval, probs, newexposure, n_draws, seed,
		family, explicit_ordinal, want_interval) {
	# "credible" is the interval of the conditional mean; "prediction" draws the outcome,
	# which only families with response-scale noise need
	predictive <- identical(interval, "prediction")
	if (predictive && !family %in% c("normal", "nrm", "poisson") && !explicit_ordinal) {
		cli::cli_inform(if (identical(family, "ordinal")) c(
			"i" = "{.code interval = \"prediction\"} on a data-induced ordinal fit reports the interval of the expected category.",
			"i" = "A draw of the outcome itself is one category, so its own prediction interval carries little information; this is the {.code interval = \"credible\"} interval of the expected category."
		) else c(
			"i" = "{.code interval = \"prediction\"} on family {.val {family}} reports the interval on the tie probability.",
			"i" = "A draw of the outcome itself is 0 or 1, so its own prediction interval carries no information; this is the {.code interval = \"credible\"} interval of the probability."
		))
		predictive <- FALSE
	}
	if (predictive && identical(type, "link") &&
			!family %in% c("normal", "nrm")) {
		.lame_abort(c(
			"{.code interval = \"prediction\"} needs {.code type = \"response\"} on family {.val {family}}.",
			"i" = "The outcome noise is on the response scale; the link scale has no outcome to draw."
		))
	}
	# draws are kept (by_draw) so the interval quantiles can be taken
	raw <- .forecast_lame(
		object,
		h = as.integer(h),
		newdata = newdata,
		newexposure = newexposure,
		type = if (type == "response") "response" else "link",
		by_draw = isTRUE(by_draw) || want_interval,
		predictive = predictive,
		n_draws = n_draws,
		seed = seed
	)
	if (!want_interval) return(raw)
	# raw is [n_a, n_b, h, n_draws]; summarise lower/median/upper per step
	if (length(dim(raw)) != 4L) {
		.lame_abort("Internal: expected a 4-D forecast array for interval summarisation.")
	}
	if (length(probs) != 2L || any(!is.finite(probs)) ||
			any(probs <= 0) || any(probs >= 1) || probs[1L] >= probs[2L]) {
		.lame_abort("{.arg probs} must be a strictly-ordered length-2 vector in (0, 1).")
	}
	h_int <- as.integer(h)
	return(lapply(seq_len(h_int), function(k) {
		slab <- raw[, , k, , drop = FALSE]
		# drop the singleton third dim, keeping the actor dimnames as in the point path
		slab <- array(
			slab,
			c(dim(slab)[1L], dim(slab)[2L], dim(slab)[4L]),
			dimnames = list(dimnames(raw)[[1L]], dimnames(raw)[[2L]], NULL)
		)
		list(
			lower = apply(
				slab,
				c(1L, 2L),
				stats::quantile,
				probs = probs[1L],
				na.rm = TRUE
			),
			median = apply(
				slab,
				c(1L, 2L),
				stats::quantile,
				probs = 0.5,
				na.rm = TRUE
			),
			upper = apply(
				slab,
				c(1L, 2L),
				stats::quantile,
				probs = probs[2L],
				na.rm = TRUE
			)
		)
	}))
}

# the posterior-mean linear predictor of each period of in-sample newdata (nd, from
# .lame_newdata_designs()): the coefficients on the new design, the actor-specific slopes, the additive
# effects and the stored multiplicative term, symmetrised for a symmetric fit and labelled by the
# prediction's actors; an explicit-cutpoint ordinal fit gives its response mean directly
.predict_lame_newdata_link <- function(object, nd, type, explicit_ordinal, actor_slopes) {
	n_t <- length(nd$designs)
	# posterior-mean coefficients per period: p x T for dynamic_beta, the static mean repeated otherwise
	if (length(dim(object$BETA)) == 3L) {
		beta_per_t <- apply(object$BETA, c(2, 3), mean)
	} else {
		beta_per_t <- matrix(
			colMeans(object$BETA),
			ncol(object$BETA),
			length(object$EZ %||% list(1))
		)
	}
	# per-period multiplicative term from the stored posterior-mean product, the identified
	# quantity that fit$EZ, fitted() and the forecaster use
	uv_pm <- object[["UVPM", exact = TRUE]] %||% object[["ULUPM", exact = TRUE]]
	UVPM <- if (is.null(uv_pm)) {
		NULL
	} else if (length(dim(uv_pm)) == 3L) {
		lapply(seq_len(dim(uv_pm)[3L]), function(k) uv_pm[, , k])
	} else {
		rep(list(uv_pm), n_t)
	}
	actor_order <- nd$actor_order
	ez_new <- vector("list", n_t)
	# per period, the new design and the positions of its actors, for the draw average below
	new_designs <- nd$designs
	for (t in seq_len(n_t)) {
		sel <- new_designs[[t]]
		Xfull_t <- sel$X
		n_row <- length(sel$rows); n_col <- length(sel$cols)
		if (explicit_ordinal && type == "response") {
			xb <- .ordinal_joint_response_mean(object, Xfull_t, t, sel$rows, sel$cols)
			dimnames(xb) <- list(
				sel$row_names %||% actor_order$rows[sel$rows],
				sel$col_names %||% actor_order$cols[sel$cols]
			)
			ez_new[[t]] <- xb
			next
		}
		xb <- matrix(0, n_row, n_col)
		for (k in seq_len(dim(Xfull_t)[3L])) xb <- xb + beta_per_t[k, t] * Xfull_t[, , k]
		if (actor_slopes) {
			margin <- if (identical(object$dynamic_beta_per_actor, "row")) 1L else 2L
			actors <- if (margin == 1L) sel$rows else sel$cols
			x_actor <- matrix(Xfull_t[, , object$per_actor_design_idx], n_row, n_col)
			xb <- xb + sweep(x_actor, margin, object$theta_actor_mean[actors, t], "*")
		}
		# additive effects, per period when dynamic_ab
		ab_t <- .lame_ab_period(object, t)
		a_t <- ab_t$a
		b_t <- ab_t$b
		if (!is.null(a_t) && length(a_t) != n_row) a_t <- a_t[sel$rows]
		if (!is.null(b_t) && length(b_t) != n_col) b_t <- b_t[sel$cols]
		if (!is.null(a_t)) for (i in seq_along(a_t)) xb[i, ] <- xb[i, ] + a_t[i]
		if (!is.null(b_t)) for (j in seq_along(b_t)) xb[, j] <- xb[, j] + b_t[j]
		if (!is.null(UVPM) && length(UVPM) >= t) {
			uv_t <- UVPM[[t]]
			if (!identical(dim(uv_t), c(n_row, n_col))) uv_t <- uv_t[sel$rows, sel$cols, drop = FALSE]
			xb <- xb + uv_t
		}
		# the stored predictor of a symmetric fit is symmetrised
		if (isTRUE(object$symmetric) && nrow(xb) == ncol(xb)) {
			xb <- (xb + t(xb)) / 2
		}
		# label with the sorted actor order of the prediction
		if (!is.null(actor_order$rows) && length(actor_order$rows) == n_row)
			rownames(xb) <- actor_order$rows
		if (!is.null(actor_order$cols) && length(actor_order$cols) == n_col)
			colnames(xb) <- actor_order$cols
		if (!is.null(sel$row_names)) rownames(xb) <- sel$row_names
		if (!is.null(sel$col_names)) colnames(xb) <- sel$col_names
		ez_new[[t]] <- xb
	}
	ez_new
}

# in-sample newdata of a panel fit, as .lame_newdata_panel() reads it, turned into the full design of
# each period: placed by period, on the data's actor grid, in the fit's actor order (a named subset of
# actors by name, changing composition), with the intercept and nodal slices at their fitted values.
# predict() reads it; each period gives the design `X` and the
# positions (`rows`, `cols`) and names of its actors in the fit's order
.lame_newdata_designs <- function(object, newdata) {
	if (!is.list(newdata)) {
		.lame_abort(
			c(
				"{.arg newdata} must be a list of dyadic covariate arrays, one per period.",
				"i" = "Give {.code newdata = list(<period> = <actor x actor x covariate array>, ...)}, named with the fit's periods or in their order."
			),
			class = "lame_newdata_form"
		)
	}
	n_t <- length(object$EZ)
	newdata <- .lame_newdata_period_list(newdata, object, n_t)
	newdata <- lapply(seq_len(n_t), function(t) .lame_newdata_on_grid(newdata[[t]], object, t, "dyad"))
	beta_names <- if (length(dim(object$BETA)) == 3L) dimnames(object$BETA)[[2L]] else colnames(object$BETA)
	# fitted per-period design (intercept, nodal and dyad slices); NULL for a dyad-only fit,
	# where .build_full_design() adds the intercept slice
	fitted_design_list <- object[["Xlist", exact = TRUE]] %||% object[["X", exact = TRUE]]
	actor_order <- .fit_actor_order(object)
	designs <- lapply(seq_len(n_t), function(t) {
		Xn <- newdata[[t]]
		if (length(dim(Xn)) == 2L) Xn <- array(Xn, c(dim(Xn), 1L), dimnames = c(dimnames(Xn) %||% list(NULL, NULL), list(NULL)))
		# realign the slice by name to the fit's sorted actor order
		Xn <- .reorder_newdata_actors(Xn, actor_order$rows, actor_order$cols)
		Xn <- .lame_tempered_prediction_design(object, Xn)
		n_row <- dim(Xn)[1L]; n_col <- dim(Xn)[2L]
		fd_t <- if (is.list(fitted_design_list)) fitted_design_list[[t]] else fitted_design_list
		# a slice may cover a subset of the actors (changing composition): effects, product and
		# nodal design are selected by name; an unnamed slice of another size cannot be placed
		sel <- .newdata_actor_select(Xn, actor_order, n_row, n_col, t)
		if (!is.null(sel$row_perm) || !is.null(sel$col_perm))
			Xn <- Xn[sel$row_perm %||% seq_len(n_row), sel$col_perm %||% seq_len(n_col), , drop = FALSE]
		if (!is.null(fd_t) && length(dim(fd_t)) == 3L &&
				(dim(fd_t)[1L] != n_row || dim(fd_t)[2L] != n_col)) {
			fd_t <- fd_t[sel$rows, sel$cols, , drop = FALSE]
		}
		# full design: dyad slices from newdata, intercept and nodal slices at their fitted values
		c(list(X = .build_full_design(Xn, beta_names, fd_t, n_row, n_col)), sel)
	})
	list(designs = designs, actor_order = actor_order)
}

# response-scale mean of a binary or data-induced ordinal panel fit at new designs: per stored
# joint draw, the tie probability or the category of one replicate, averaged over the draws as the
# fit's own YPM is. a fit without the draws of its effects and positions: a binary probability by
# .binary_mean_from_fitted(), an ordinal category at the posterior-mean predictor `ez_new` with the
# posterior-mean variances (.predictive_replicates * 10 replicates)
.lame_newdata_response_mean <- function(object, new_designs, actor_order, ez_new) {
	ordinal <- identical(object$family, "ordinal")
	state <- tryCatch(.joint_predictive_state(object), error = .lame_halt_through(function(e) NULL))
	fitted_design <- object[["Xlist", exact = TRUE]]
	if (!is.list(fitted_design)) state <- NULL
	if (ordinal) .lame_with_fit_seed(object)
	if (is.null(state) && !ordinal) {
		link <- .lame_stored_link(object)
		return(lapply(seq_along(ez_new), function(t) .binary_mean_from_fitted(ez_new[[t]], object$YPM[[t]], link[[t]])))
	}
	if (is.null(state)) {
		fixed <- object
		fixed$VC <- matrix(colMeans(object$VC), nrow = 1L, dimnames = list(NULL, colnames(object$VC)))
		if (is.matrix(object$RHO)) fixed$RHO <- matrix(colMeans(object$RHO, na.rm = TRUE), nrow = 1L)
		if (is.matrix(object$VE)) fixed$VE <- matrix(colMeans(object$VE, na.rm = TRUE), nrow = 1L)
		fixed$BETA <- if (length(dim(object$BETA)) == 3L) object$BETA[1L, , , drop = FALSE] else object$BETA[1L, , drop = FALSE]
		n_rep <- if (ordinal) .predictive_replicates * 10L else 1L
		return(lapply(seq_along(ez_new), function(t) {
			d <- dim(ez_new[[t]])
			.predictive_mean_draws(matrix(as.vector(ez_new[[t]]), prod(d), n_rep), fixed, rep(1L, n_rep), t, d[1L], d[2L])
		}))
	}
	beta_names <- dimnames(object$BETA)[[2L]]
	rows <- actor_order$rows; cols <- actor_order$cols
	n <- length(rows); m <- length(cols)
	lapply(seq_along(new_designs), function(t) {
		nd <- new_designs[[t]]
		# the new slice placed on the fit's actor grid, other actors at their fitted design
		X <- .lame_forecast_design(fitted_design[[t]], beta_names, rows, cols, n, m)
		X[nd$rows, nd$cols, ] <- nd$X
		eta <- .joint_predictor_draws(object, state, state$index, t, X)
		# the cells of the slice's actors
		if (length(nd$rows) != n || length(nd$cols) != m) eta <- eta[as.vector(outer(nd$rows, (nd$cols - 1L) * n, `+`)), , drop = FALSE]
		.predictive_mean_draws(eta, object, state$index, t, length(nd$rows), length(nd$cols))
	})
}

# replicates from the fit's own stream, so that a prediction repeats; the caller's stream is
# restored when the calling function exits
.lame_with_fit_seed <- function(fit, envir = parent.frame()) {
	.local_seed(if (is.numeric(fit$seed) && length(fit$seed) == 1L && is.finite(fit$seed)) fit$seed else 6886L, envir)
}

# positions of a slice's actors in the fit's actor order: all of them, a named subset
# (changing composition), or an error for an unnamed slice of another size
.newdata_actor_select <- function(Xn, actor_order, n_row, n_col, t) {
	dn <- dimnames(Xn)
	rn <- if (length(dn) >= 1L) dn[[1L]] else NULL
	cn <- if (length(dn) >= 2L) dn[[2L]] else NULL
	pick <- function(nm, order, n, what) {
		if (is.null(order) || length(order) == n) return(list(idx = seq_len(n), names = NULL))
		# a named subset is placed in the fit's actor order, as predict() without newdata reports it
		if (!is.null(nm) && all(nm %in% order)) {
			i <- match(nm, order); o <- order(i)
			return(list(idx = i[o], names = nm[o], perm = o))
		}
		.lame_abort(c(
			"{.arg newdata} period {t} has {n} {what} actor{?s} but the fit has {length(order)}.",
			"i" = "Name the {what}s of every {.arg newdata} slice with the fitted actor names so a subset of actors can be placed."
		))
	}
	r <- pick(rn, actor_order$rows, n_row, "row")
	c <- pick(cn, actor_order$cols, n_col, "column")
	list(rows = r$idx, cols = c$idx, row_names = r$names, col_names = c$names, row_perm = r$perm, col_perm = c$perm)
}

#' Extract fitted values from LAME model
#'
#' Returns the stored response-scale summaries, computed per period as in
#' \code{\link{fitted.ame}}. For MCMC Poisson models these
#' are mean counts, \eqn{e_t \exp(\eta + \sigma^2 / 2)}, at the posterior mean
#' \eqn{\eta} of the linear predictor and the posterior mean \eqn{\sigma^2} of
#' the residual variance, with \eqn{e_t} the exposure of the period
#' (\code{period_exposure}; one without); the form the fast estimators report.
#' Predictive quantiles and event probabilities come from \code{simulate()} and
#' from \code{predict(fit, h = 1, interval = "prediction")}.
#'
#' @param object Fitted LAME model
#' @param ... Additional arguments
#'
#' @return List of fitted value matrices (one per time point)
#'
#' @method fitted lame
#' @export
fitted.lame <- function(object, ...) {
	.lame_refuse_dots(list(...), "fitted")
	.lame_require_draws(object, "fitted")
	.lame_stored_fitted(object)
}

#' Extract residuals from LAME model
#'
#' Response residuals are \code{Y - fitted(object)} in each period. Pearson
#' residuals scale them by the standard deviation the family assigns to a
#' response with that fitted value, as in \code{\link{residuals.ame}}: the
#' residual variance for the normal family, \eqn{\mu (1 - \mu)} for binary,
#' \eqn{\mu + \mu^2 (e^{\sigma^2_e} - 1)} for Poisson (the fitted mean
#' \eqn{\mu} carries the exposure of the period), and the variance of the
#' category distribution whose mean is \eqn{\mu} for ordinal fits. Where the
#' variance is zero a cell observed at its fitted value has residual 0 and
#' any other cell is \code{NA}.
#'
#' @param object Fitted LAME model
#' @param type Type of residuals ("response" or "pearson")
#' @param ... Additional arguments
#'
#' @return List of residual matrices, one per time period, named by period as
#'   \code{fitted()} is
#'
#' @method residuals lame
#' @export
residuals.lame <- function(object, type = c("response", "pearson"), ...) {
	.lame_refuse_dots(list(...), "residuals")
	# argument checks (R/check_args.R)
	type <- .chk_choice(type)
	.lame_require_draws(object, "residuals")
	type <- .chk_choice(type)

	# exact lookup: `$Y` would partial-match `$YPM` on fits without Y
	Y <- object[["Y", exact = TRUE]]
	if (is.null(Y)) {
		.lame_abort(c(
			"This fit does not store the observed {.var Y}, so residuals cannot be computed.",
			"i" = "Refit with {.fn lame::lame}, which retains {.var Y} on the fit object."
		))
	}

	# 3-D array to a list of matrices
	if (is.array(Y) && length(dim(Y)) == 3) {
		n_time <- dim(Y)[3]
		Y <- lapply(seq_len(n_time), function(t) Y[, , t])
	}

	# the ordinal variance is that of the category distribution at the
	# posterior-mean linear predictor of the period
	eta <- if (type == "pearson" && identical(object[["family", exact = TRUE]], "ordinal"))
		reconstruct_EZ(object)
	ypm <- .lame_stored_fitted(object)
	if (is.null(eta)) eta <- vector("list", length(ypm))

	# lame stores Y and YPM as lists; the residuals carry the period names of the fit
	out <- mapply(function(y, ypm, eta_t) {
		# under changing composition Y covers every actor and YPM only the period's own:
		# take Y's cells for those actors (.lame_match_cells)
		y <- .lame_match_cells(y, ypm)
		if (type == "response") {
			y - ypm
		} else {
			eta_t <- .lame_match_cells(eta_t, ypm)
			.pearson_residual(object, y, ypm, eta_t)
		}
	}, Y, ypm, eta, SIMPLIFY = FALSE, USE.NAMES = FALSE)
	names(out) <- names(ypm)
	out
}
