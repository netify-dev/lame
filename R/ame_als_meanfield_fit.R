# the variational refinement stage of the empirical-Bayes fit: it turns a converged
# mode (.ae_irls_run) into the reported fit, with the predictive moments, evidence and
# coefficient covariance of such a fit (the engine is in ame_als_meanfield.R).
# fit$eb$log_marginal, which compares ranks, is the Laplace evidence of the starting
# mode, not the lower bound, whose slack grows with the rank

# refine the converged mode `ir` (from .ae_irls_run) to the variational posterior of
# its effects and factors; with `start` (a state from .ae_mf_object_state) the
# iteration starts there, as in a refit on new data
#
# with `defer_uncertainty` the scale part of the coefficient covariance is left to
# .ae_mf_finish (`pending`), so fits that are never reported skip it
.ae_mf_refine <- function(
	prep,
	ir,
	ab,
	R,
	symmetric,
	link,
	max_iter,
	tol,
	start = NULL,
	pair = NULL,
	ve_fixed = FALSE,
	defer_uncertainty = FALSE
) {
	scale <- .ae_mf_scale_rule(R)
	fit_with <- function(stat) .ae_mf_fit(
		prep,
		ir$fit,
		ab,
		R,
		link,
		ir$W,
		max_iter = .ae_mf_budget(max_iter, scale),
		tol = .ae_mf_tol(tol),
		start = start,
		scale = scale,
		pair = pair,
		ve_fixed = ve_fixed,
		scale_stat = stat
	)
	res <- fit_with(NULL)
	# the posterior-mean scale update is not a stationary point of the objective the damped
	# steps compare, so when no step improves the fit is repeated with the plug-in update
	if (!isTRUE(res$converged) && identical(res$termination, "no improving step") && R > 0L && !is.null(res$scale) &&
			identical(res$scale$stat, "mean")) {
		res <- fit_with("plugin")
	}
	# a normal fit: the noise its factor columns take up beyond the regular count goes back into
	# the noise variance (.ae_gauss_bulk_ve); an undirected one has the same bulk edge and spike
	# relation, its matrix being the square case of the singular values with eigenvalues of either sign
	if (identical(link, "identity") && R > 0L && !isTRUE(ve_fixed)) {
		res <- .ae_gauss_bulk_ve(res, function(S1, stat) .ae_mf_fit(
			prep,
			NULL,
			ab,
			R,
			link,
			NULL,
			max_iter = .ae_mf_budget(max_iter, scale),
			tol = .ae_mf_tol(tol),
			start = S1,
			scale = scale,
			pair = pair,
			ve_fixed = TRUE,
			scale_stat = stat
		))
	}
	# a factor column the iteration drove below the precision of the predictor (every product cell
	# under 1e-10 response units, read from the largest entries since their squares can underflow)
	# is zero, the state of a column held at zero (.ae_mf_info_state)
	if (R > 0L && !isTRUE(symmetric) && is.matrix(res$S$U) && is.matrix(res$S[["V"]])) {
		mag <- apply(abs(res$S$U), 2L, max) * apply(abs(res$S[["V"]]), 2L, max)
		dead <- is.finite(mag) & mag < 1e-10 * res$cx$ysd
		if (any(dead)) {
			res$S$U[, dead] <- 0
			res$S[["V"]][, dead] <- 0
		}
	}
	cx <- res$cx
	S <- res$S
	# the fit reports the cavity covariances (.ae_mf_cavity_cov); the state of the updates,
	# its weights and its lower bound are kept so a refit and the bound start there
	Sr <- S
	evr <- res$ev
	if (!is.null(res$scale)) {
		rest <- .ae_mf_cavity_cov(cx, S, res$scale$C)
		Sr$Sig <- rest$Sig; if (!cx$sym) Sr$Om <- rest$Om
		# the predictor at the cavity covariances (with the dyad covariance under a dyadic correlation)
		evr <- .ae_mf_eval_state(cx, Sr, S)
	}
	f <- ir$fit
	f$mu <- S$mu; f$beta <- S$beta; f$a <- S$a; f$b <- S$b; f$gamma <- S$gamma
	f$sab <- S$sab
	f$sab_change <- 0
	if (cx$has_ve) f$ve <- S$ve
	if (R > 0L) {
		f$Omat <- res$ev$Pm
		if (cx$sym) {
			rep <- .ae_mf_sym_rep(S$F, S$sg)
			f$U <- rep$U; f[["V"]] <- rep$U; f$L <- rep$L
			f$sig2_u <- f$sig2_v <- rep_len(S$prior$tau, R)
		} else {
			f$U <- S$U; f[["V"]] <- S[["V"]]; f$L <- NULL
			if (identical(S$prior$kind, "joint")) {
				f$sig2_u <- diag(S$prior$Suv)[seq_len(R)]
				f$sig2_v <- diag(S$prior$Suv)[R + seq_len(R)]
			} else {
				f$sig2_u <- S$prior$su; f$sig2_v <- S$prior$sv
			}
		}
	}
	W <- res$ev$wk$w; W[!cx$obs] <- NA_real_
	Z <- res$ev$wk$z; Z[!cx$obs] <- NA_real_
	eta <- res$ev$eta
	elbo <- res$elbo
	# converged when both the variational iteration and its starting mode are; a refit
	# has no mode of its own
	mode_converged <- if (is.null(start)) isTRUE(ir$fit$converged) else TRUE
	# events per loading: below about three the product is weakly identified and the
	# rank is not determined by the data
	loadings <- R * (if (cx$sym) cx$nr else cx$nr + cx$nc)
	events <- cx$nu * (if (cx$pln) sum(cx$y > 0, na.rm = TRUE) else sum(cx$y == 1, na.rm = TRUE))
	record <- list(
		mode_converged = mode_converged,
		information = if (R > 0L && !cx$gauss) .ae_glm_information(res$ev$Pm, W, loadings, events) else
		if (R > 0L) .ae_gauss_information(cx, res$ev$Pm, S$ve, loadings),
		converged = res$converged,
		termination = res$termination,
		iterations = res$iterations,
		residual = res$residual,
		gain = res$gain,
		step = res$step,
		tolerance = res$tol,
		objective = res$merit,
		elbo = elbo$elbo,
		ell = elbo$ell,
		kl_actors = elbo$kl_actors,
		kl_factors = elbo$kl_factors,
		scale = if (!is.null(res$scale)) list(
			rule = res$scale$rule,
			s = res$scale$s,
			rho = res$scale$rho,
			sd_log = NA_real_
		) else list(rule = "plugin"),
		start = if (is.null(start)) "posterior mode" else "previous variational fit",
		mode_log_marginal = if (!is.null(ir$fit$eb_vcov$evidence)) ir$fit$eb_vcov$evidence$log_marginal else NA_real_
	)
	# the part of the uncertainty of the coefficients that comes from the scale of the factor prior
	extra <- NULL
	pending <- NULL
	# the record of the uncertainty terms deferred to .ae_mf_finish()
	pending_of <- function(...) c(list(prep = prep, ab = ab, R = R, symmetric = cx$sym, link = link, res = res), list(...))
	if (!is.null(res$scale) && identical(res$scale$rule, "cavity") && isTRUE(defer_uncertainty)) {
		pending <- pending_of()
	} else if (!is.null(res$scale) && identical(res$scale$rule, "cavity") && .ae_mf_uncertainty_on()) {
		st <- .ae_mf_scale_or_note(prep, ab, R, cx$sym, link, res)
		record$uncertainty_terms <- c(record$uncertainty_terms, scale = st$path)
		su <- st$term
		if (!is.null(su)) {
			extra <- list(J = su$J, var = su$sd_log^2, J_fold = su$J_fold, J_cells = su$J_cells, what = "factor scale")
			record$scale$sd_log <- su$sd_log
		}
	}
	# a count fit holds the noise variance of its mode: its uncertainty enters as well (.ae_mf_ve_term())
	ve_curve <- if (isTRUE(ve_fixed)) ir$fit$ve_search$curve
	if (!is.null(ve_curve) && .ae_mf_uncertainty_on()) {
		if (isTRUE(defer_uncertainty)) {
			if (is.null(pending)) pending <- pending_of(scale_on = FALSE)
			pending$ve_curve <- ve_curve
		} else {
			vt <- tryCatch(.ae_mf_ve_term(prep, ab, R, cx$sym, link, res, ve_curve), error = .lame_halt_through(function(e) NULL))
			if (!is.null(vt)) extra <- c(if (!is.null(extra)) list(extra), list(vt))
		}
	}
	# a binary fit: the uncertainty of the variance components too (.ae_mf_vc_term())
	if (!cx$gauss && !cx$pln && .ae_mf_uncertainty_on()) {
		if (isTRUE(defer_uncertainty)) {
			if (is.null(pending)) pending <- pending_of(scale_on = FALSE)
			pending$vc <- TRUE
		} else {
			vt_c <- .ae_mf_vc_or_note(prep, ab, R, cx$sym, link, res)
			record$uncertainty_terms <- c(record$uncertainty_terms, components = vt_c$path)
			vc <- vt_c$term
			if (!is.null(vc)) extra <- c(if (!is.null(extra$var)) list(extra) else extra, vc)
		}
	}
	if (!is.null(res$pair)) record$pair <- res$pair
	posterior <- list(
		kind = cx$ab$kind,
		Sig = Sr$Sig,
		Om = Sr$Om,
		F = S$F,
		sg = S$sg,
		prior = S$prior,
		Sig_mf = if (!is.null(res$scale)) S$Sig,
		Om_mf = if (!is.null(res$scale)) S$Om
	)
	# expected cross weights of the pairs, for the joint information of the predictor
	f$eb_mf <- list(
		record = record,
		posterior = posterior,
		cross = if (!is.null(cx$pair)) res$ev$pair$cw
	)
	f$converged <- isTRUE(res$converged) && mode_converged
	# coefficient covariance under the variational posterior; the rank evidence stays
	# the Laplace value of the starting mode
	mode_evidence <- ir$fit$eb_vcov$evidence
	# a count network with a dyadic correlation (ame_als_pln_pair.R): the pair correlation
	# and information at the fitted state change the standard errors, not the effects
	pair_fit <- NULL
	if (cx$pln && !is.null(pair)) {
		pair_fit <- tryCatch(.ae_pln_pair_stage(cx, Sr, evr, S$ve), error = .lame_halt_through(function(e) {
			cli::cli_warn(
				c(
					"The dyadic correlation of the counts could not be computed; the cells of a dyad are treated as independent.",
					"x" = conditionMessage(e)
				),
				class = "lame_als_pair"
			)
			NULL
		}))
		if (!is.null(pair_fit)) {
			record$pair <- list(
				rho = pair_fit$rho,
				score = 0,
				curvature = pair_fit$prec,
				sd = pair_fit$sd,
				n_pairs = pair_fit$n_pairs,
				quad = pair_fit$quad,
				method = "integrated pair likelihood"
			)
			f$eb_mf$record <- record
			W[pair_fit$one] <- pair_fit$w[pair_fit$one]; W[pair_fit$two] <- pair_fit$w[pair_fit$two]
		}
	}
	# under the cavity rule the coefficient information uses the cavity weight; the
	# plug-in rule and a fit without factors keep the expected weight
	cross <- NULL
	# a Gaussian cell's information does not depend on the predictor, so the expected
	# weight 1 / ve is exact there
	# (a column held at zero enters at the covariances of the fixed point, .ae_mf_info_state())
	si <- if (!is.null(res$scale) && !cx$gauss) .ae_mf_info_state(cx, S, Sr, evr) else list(S = Sr, ev = evr)
	Winfo <- if (!is.null(res$scale) && !cx$gauss) {
		wi <- if (!is.null(cx$pair)) {
			ci <- .ae_mf_info_pair(cx, si$ev)
			cross <- ci$cw
			ci$w
		} else .ae_mf_info_w(cx$y, si$ev$eta, array(si$ev$V, dim(cx$y)), link, ve = S$ve)
		wi[!cx$obs] <- NA_real_
		wi
	} else {
		if (!is.null(cx$pair)) cross <- res$ev$pair$cw
		W
	}
	if (!is.null(pair_fit)) {
		Winfo[pair_fit$one] <- pair_fit$w[pair_fit$one]; Winfo[pair_fit$two] <- pair_fit$w[pair_fit$two]
		cross <- pair_fit$cw
		f$eb_mf$cross <- cross
	}
	vb_cov <- list(S = si$S, elbo = elbo, evidence = mode_evidence, cross = cross)
	f_in <- .ae_mf_vcov_key(f)
	f$eb_vcov <- tryCatch(
		.ae_eb_vcov(prep, f, Winfo, ab, R, eta = eta, link = link, vb = vb_cov, extra = extra, keep_inverse = !is.null(pending)),
		error = .lame_halt_through(function(e) structure(list(), message = conditionMessage(e)))
	)
	# the finish forms the covariance again from the same information: it takes these inverses when
	# the fit it is handed is the one they were formed at
	if (!is.null(pending)) {
		pending$vcov <- list(W = Winfo, eta = eta, vb = vb_cov, inverse = f$eb_vcov$inverse, fit = f_in)
	}
	f$eb_vcov$inverse <- NULL
	list(
		fit = f,
		W = W,
		Z = Z,
		eta = eta,
		record = record,
		converged = res$converged,
		objective = -2 * elbo$elbo / ab$nu,
		pending = pending
	)
}

# the noise variance of a converged normal fit `res` with the excess its factor
# columns take up (.ae_gauss_bulk_excess) added to the noise sum of squares of its EM image,
# ve = (nu0 s20 + nu (SS + excess)) / (nu N + nu0 - 2), N the observed cells over all periods: the
# fit is solved again with ve held there (`solve(start, scale_stat)`, warm-started), and the
# excess is recomputed at that state, for at most `rounds` rounds and until ve moves less than
# `rtol` relative (a strong fit, whose first move is a small fraction of the sd of ve, is left as it
# is). a solve that does not converge where the fit did is not taken
.ae_gauss_bulk_ve <- function(res, solve, rounds = 5L, rtol = 1e-4) {
	cur <- res
	for (k in seq_len(rounds)) {
		cx <- cur$cx
		ex <- tryCatch(.ae_gauss_bulk_excess(cx, cur$ev, cx$R), error = .lame_halt_through(function(e) 0))
		if (!isTRUE(is.finite(ex)) || ex == 0) break
		ve <- .ae_pln_ve_image(sum(cur$ev$wk$ee) + ex, cx$n_obs, cx$nu, cx$ab$ve_prior, .ae_ve_floor(cx$ab))
		if (!isTRUE(is.finite(ve) && ve > 0) || abs(ve / cur$S$ve - 1) < rtol) break
		# a first move under a quarter of the sd of ve, ve sqrt(2 / (nu N)), is not worth a solve
		if (k == 1L && abs(ve / cur$S$ve - 1) < 0.25 * sqrt(2 / (cx$nu * cx$n_obs))) break
		S1 <- cur$S
		S1$ve <- ve
		stat <- if (!is.null(cur$scale)) cur$scale$stat
		r1 <- tryCatch(solve(S1, stat), error = .lame_halt_through(function(e) NULL))
		if (!is.null(r1) && !isTRUE(r1$converged) && identical(r1$termination, "no improving step") &&
				identical(stat, "mean")) {
			r1 <- tryCatch(solve(S1, "plugin"), error = .lame_halt_through(function(e) NULL))
		}
		if (is.null(r1) || (isTRUE(res$converged) && !isTRUE(r1$converged))) break
		cur <- r1
	}
	cur
}

# the fit the inverses of .ae_eb_vcov() are formed from: all but its covariance, its convergence
# flag and the record of its iteration, which the finish and the evidence of a normal fit write
.ae_mf_vcov_key <- function(f) {
	f$eb_vcov <- NULL
	f$converged <- NULL
	if (!is.null(f$eb_mf)) f$eb_mf$record <- NULL
	f
}

# add the scale uncertainty a refinement with `defer_uncertainty` left out to the
# reported fit `ir` (the same computation and state as in .ae_mf_refine)
.ae_mf_finish <- function(ir, separated = 0L) {
	pd <- ir$mf_pending
	ir$mf_pending <- NULL
	if (is.null(pd) || !.ae_mf_uncertainty_on()) return(ir)
	f_in <- .ae_mf_vcov_key(ir$fit)
	# latent factors that fit observed cells with probability 1 leave the objective without a finite
	# optimum, where the refits at a shifted scale or shifted components cannot converge: they are not run
	# which path gave each term (.ae_mf_term_retry), in the record of the variational iteration
	paths <- character(0)
	if (isTRUE(separated > 0L)) {
		why <- "not run: the latent factors fit observed cells with probability 1, so the refits have no optimum"
		if (!isFALSE(pd$scale_on)) {
			.ae_note_failure("mf_scale_uncertainty", "the uncertainty of the factor-prior scale in the standard errors", why)
			paths["scale"] <- "not run"
		}
		if (isTRUE(pd[["vc"]])) {
			.ae_note_failure("mf_vc_uncertainty", "the uncertainty of the variance components in the standard errors", why)
			paths["components"] <- "not run"
		}
		if (length(paths)) ir$fit$eb_mf$record$uncertainty_terms <- paths
		if (is.null(pd$ve_curve)) return(ir)
		pd$scale_on <- FALSE
		pd$vc <- FALSE
	}
	vt <- if (!is.null(pd$ve_curve)) tryCatch(.ae_mf_ve_term(pd$prep, pd$ab, pd$R, pd$symmetric, pd$link, pd$res, pd$ve_curve), error = .lame_halt_through(function(e) NULL))
	su <- NULL
	if (!isFALSE(pd$scale_on)) {
		st <- .ae_mf_scale_or_note(pd$prep, pd$ab, pd$R, pd$symmetric, pd$link, pd$res)
		su <- st$term
		paths["scale"] <- st$path
	}
	vct <- NULL
	if (isTRUE(pd[["vc"]])) {
		vt_c <- .ae_mf_vc_or_note(pd$prep, pd$ab, pd$R, pd$symmetric, pd$link, pd$res)
		vct <- vt_c$term
		paths["components"] <- vt_c$path
	}
	if (length(paths)) ir$fit$eb_mf$record$uncertainty_terms <- paths
	if (is.null(su) && is.null(vt) && is.null(vct)) return(ir)
	f <- ir$fit
	inv <- if (identical(f_in, pd$vcov$fit)) pd$vcov$inverse
	# a covariance that could not be formed stays as it is
	if (!is.null(f$eb_vcov$vcov)) {
		vc <- tryCatch(
			.ae_eb_vcov(
				pd$prep,
				f,
				pd$vcov$W,
				pd$ab,
				pd$R,
				eta = pd$vcov$eta,
				link = pd$link,
				vb = pd$vcov$vb,
				extra = c(if (!is.null(su)) list(list(J = su$J, var = su$sd_log^2, J_fold = su$J_fold, what = "factor scale")), if (!is.null(vt)) list(vt), vct),
				report = FALSE,
				inverse = inv
			),
			error = .lame_halt_through(function(e) {
				.ae_note_failure("mf_scale_uncertainty", "the uncertainty of the factor-prior scale in the standard errors", e)
				NULL
			})
		)
		if (!is.null(vc)) {
			f$eb_vcov$vcov <- vc$vcov
			f$eb_vcov$vcov_centred <- vc$vcov_centred
			f$eb_vcov$vcov_population <- vc$vcov_population
			f$eb_vcov$vcov_includes <- vc$vcov_includes
			# the product cells respond to the scale of the factor prior too
			cells <- f$eb_vcov$report_se$cells
			if (!is.null(su) && !is.null(cells) && identical(dim(su$J_cells), dim(cells))) {
				f$eb_vcov$report_se$cells <- sqrt(cells^2 + su$sd_log^2 * su$J_cells^2)
				f$eb_vcov$report_se$cells_scale <- c(f$eb_vcov$report_se$cells_scale, list(su$sd_log * su$J_cells))
			}
			for (ex in vct) if (!is.null(f$eb_vcov$report_se$cells) && identical(dim(ex$J_cells), dim(f$eb_vcov$report_se$cells))) {
				f$eb_vcov$report_se$cells <- sqrt(f$eb_vcov$report_se$cells^2 + ex$var * ex$J_cells^2)
				f$eb_vcov$report_se$cells_scale <- c(f$eb_vcov$report_se$cells_scale, list(sqrt(ex$var) * ex$J_cells))
			}
			if (!is.null(su)) f$eb_mf$record$scale$sd_log <- su$sd_log
		}
	}
	ir$fit <- f
	ir
}
# the evaluation of the refinement at the state `Sx`: its predictor and predictive variances, the noise
# variance and dyadic correlation of the state `S`
.ae_mf_eval_state <- function(cx, Sx, S) {
	pr <- .ae_mf_predictor(cx, Sx)
	ev <- list(eta = pr$eta, V = pr$Vt, ve = S$ve)
	if (!is.null(cx$pair)) ev$pair <- list(cv = .ae_pair_cov(cx, Sx), rho = S$rho)
	ev
}

# state the information of the fit is evaluated at (the weights, and the second moments of the
# other side in the factor block, .ae_eb_extend()): the cavity covariances `Sr` and their
# predictor `evr`, except for a column the fit holds at zero (a zero sender or receiver column, or
# a zero column of an undirected fit). the cavity covariance of a row conditions on the other side
# at its mean, so at a zero column it is the prior, and the column's cell variance tr(Sig_i Om_j)
# is the product of two prior widths, which the data exclude; such a column enters at the
# covariances of the fixed point `S`, which integrate the spread of the other side. returns the
# state `S` and its predictor `ev`
.ae_mf_info_state <- function(cx, S, Sr, evr) {
	keep <- list(S = Sr, ev = evr)
	if (cx$R < 1L || is.null(S$Sig) || is.null(Sr$Sig)) return(keep)
	held <- if (cx$sym) colSums(S$F^2) == 0 else colSums(S$U^2) == 0 | colSums(S$V^2) == 0
	if (!any(held)) return(keep)
	Si <- Sr
	Si$Sig[held, , ] <- S$Sig[held, , , drop = FALSE]
	Si$Sig[, held, ] <- S$Sig[, held, , drop = FALSE]
	if (!cx$sym && !is.null(S$Om)) {
		Si$Om[held, , ] <- S$Om[held, , , drop = FALSE]
		Si$Om[, held, ] <- S$Om[, held, , drop = FALSE]
	}
	ev <- .ae_mf_eval_state(cx, Si, S)
	list(S = Si, ev = ev)
}

# step and refit budget of the uncertainty terms (.ae_mf_scale_uncertainty(), .ae_mf_vc_term()); a term
# whose refits fail is tried once more at half the step with four times the budget (.ae_mf_term_retry())
.ae_mf_term_h <- 0.15
.ae_mf_term_max_iter <- 200L

# one uncertainty term from its refits `run(h, max_iter)`: at the default step and budget, then, when that
# fails (an error, or a value `usable()` rejects), once at half the step with four times the budget. returns
# the term (NULL when both fail), the path that gave it ("first try", "retry" or "dropped") and the first
# try's failure, which the note of a dropped term reports
.ae_mf_term_retry <- function(run, usable) {
	tries <- list(c(h = 1, budget = 1), c(h = 0.5, budget = 4))
	first <- NULL
	for (k in seq_along(tries)) {
		tr <- tries[[k]]
		out <- tryCatch(run(tr[["h"]] * .ae_mf_term_h, as.integer(tr[["budget"]] * .ae_mf_term_max_iter)), error = .lame_halt_through(function(e) e))
		if (!inherits(out, "error") && usable(out)) return(list(term = out, path = if (k == 1L) "first try" else "retry"))
		if (k == 1L) first <- out
	}
	list(term = NULL, path = "dropped", failure = first)
}
# an uncertainty term `term` with its retry (.ae_mf_term_retry(); `ok` accepts a result), or the failure
# noted under `key` (`what` the term, `why_default` the reason when no error was raised)
.ae_mf_term_or_note <- function(term, ok, key, what, why_default) {
	tr <- .ae_mf_term_retry(term, ok)
	if (identical(tr$path, "dropped")) {
		why <- if (inherits(tr$failure, "error")) tr$failure else why_default
		.ae_note_failure(key, what, why)
	}
	tr
}

# the factor-scale term (.ae_mf_scale_uncertainty()) with its retry, or NULL with the failure noted
.ae_mf_scale_or_note <- function(prep, ab, R, symmetric, link, res) {
	.ae_mf_term_or_note(
		function(h, max_iter) .ae_mf_scale_uncertainty(prep, ab, R, symmetric, link, res, h = h, max_iter = max_iter),
		function(su) is.finite(su$sd_log) && isTRUE(su$ok),
		"mf_scale_uncertainty", "the uncertainty of the factor-prior scale in the standard errors",
		"the refits at the shifted scale did not converge or gave no curvature"
	)
}

# uncertainty of the coefficients from the scale of the factor prior: the log scale
# has precision c = c_data + c_prior, so the covariance gains J J' / c with
# J = d coefficients / d log scale, both from two fits at the scale times exp(+-h). the refits of a
# normal fit stop at 1e-6, the tolerance of the fit, so that the differences are unit free to that tolerance
.ae_mf_scale_uncertainty <- function(prep, ab, R, symmetric, link, res, h = .ae_mf_term_h, tol = if (identical(link, "identity")) 1e-6 else 1e-4, max_iter = .ae_mf_term_max_iter) {
	S <- res$S
	one <- function(sgn) {
		S1 <- S
		S1$prior <- .ae_mf_prior_shift(S$prior, exp(sgn * h))
		r1 <- .ae_mf_fit(
			prep,
			NULL,
			ab,
			R,
			link,
			NULL,
			max_iter = max_iter,
			tol = tol,
			start = S1,
			scale = "fixed",
			ve_fixed = isTRUE(res$cx$ve_fixed),
			pair = if (!is.null(res$cx$pair)) list(rho = S$rho, quad = res$cx$pair_quad, update = FALSE)
		)
		C1 <- .ae_mf_info_sum(r1$cx, r1$ev)
		# grand mean of the product, which the reported intercept carries (.ae_report_fold)
		gm <- .fast_mf_grand_mean(r1$S, R, symmetric)
		# the centred product, which the reported product cells are (.ae_report_fold)
		cells <- .fast_mf_centred_product(r1$S, R, symmetric)
		list(theta = c(r1$S$mu, r1$S$beta, r1$S$gamma), gm = gm, cells = cells, g = .ae_mf_scale_score(r1$cx, r1$S, C1), ok = r1$converged)
	}
	a <- one(1); b <- one(-1)
	c_data <- -(a$g - b$g) / (2 * h)
	c_prior <- .ae_mf_scale_prior_curvature(res$cx, S)
	cc <- max(c_data, 0) + c_prior
	J <- (a$theta - b$theta) / (2 * h)
	list(
		J = J,
		J_fold = (a$gm - b$gm) / (2 * h),
		J_cells = if (!is.null(a$cells)) (a$cells - b$cells) / (2 * h),
		c = cc,
		c_data = c_data,
		c_prior = c_prior,
		sd_log = if (is.finite(cc) && cc > 0) 1 / sqrt(cc) else NA_real_,
		ok = a$ok && b$ok
	)
}

# the point of a refit `r1` that a finite-difference term differences: the coefficients (mu, beta,
# gamma), the actor effects and the grand mean of the product
.ae_mf_term_point <- function(r1, R, symmetric) {
	gm <- .fast_mf_grand_mean(r1$S, R, symmetric)
	list(
		theta = c(r1$S$mu, r1$S$beta, r1$S$gamma),
		s = if (isTRUE(symmetric)) r1$S$a else c(r1$S$a, r1$S$b),
		gm = gm
	)
}

# uncertainty of the variance components in the coefficients of a variational fit (Kass and Steffey,
# 1989): the coefficients are those at the estimated components phi, so their covariance gains
# J Sigma J', J = d coefficients / d phi and Sigma the covariance of phi. phi holds the free entries
# of the effect covariance (va; va, vb; or va, cab, vb) and, when estimated, the dyadic correlation
# rho; the factor-prior scale has its own term (.ae_mf_scale_uncertainty). each component is moved by
# +-h of its size, h * sd for a variance, h * sqrt(va vb) (1 - r^2) for cab (r their correlation),
# h (1 - rho^2) for rho, and the fit is redone with phi held; J is the central difference of the
# coefficients (and of the effects, the grand mean and the cells of the product), and the precision
# of phi is the central difference of the score of the bound. the score of the effect covariance at
# held phi is that of its EM step (.ae_eb_update_sab), n' / 2 S^-1 (S_em - S) S^-1 with
# n' = actors + eta0 + shift its denominator; that of rho is the pairs' score plus the log prior's
# derivative, and its own precision the inverse variance of its posterior (.ae_pair_rho_sd), the rule
# its update follows. returns the term as rank-one terms var J J' (an eigen decomposition of Sigma),
# NULL when a refit does not converge or the precision is not positive definite
.ae_mf_vc_term <- function(prep, ab, R, symmetric, link, res, h = .ae_mf_term_h, tol = 1e-4, max_iter = .ae_mf_term_max_iter) {
	S <- res$S
	cx <- res$cx
	sab <- S$sab
	kind <- ab$kind
	has_rho <- !is.null(cx$pair) && isTRUE(cx$pair_update) && !cx$gauss && is.finite(S$rho)
	comp <- if (identical(kind, "symmetric")) "va" else if (identical(kind, "bipartite")) c("va", "vb") else c("va", "cab", "vb")
	if (has_rho) comp <- c(comp, "rho")
	r_ab <- if (identical(kind, "directed")) sab[1L, 2L] / sqrt(sab[1L, 1L] * sab[2L, 2L]) else 0
	delta <- c(
		va = h * sab[1L, 1L],
		cab = h * sqrt(sab[1L, 1L] * sab[2L, 2L]) * (1 - r_ab^2),
		vb = h * sab[2L, 2L],
		rho = if (has_rho) h * (1 - S$rho^2) else NA_real_
	)[comp]
	shift <- function(S1, k, d) {
		if (k == "rho") { S1$rho <- S1$rho + d; return(S1) }
		if (k == "va") { S1$sab[1L, 1L] <- S1$sab[1L, 1L] + d; if (identical(kind, "symmetric")) S1$sab[2L, 2L] <- S1$sab[1L, 1L] }
		if (k == "vb") S1$sab[2L, 2L] <- S1$sab[2L, 2L] + d
		if (k == "cab") S1$sab[1L, 2L] <- S1$sab[2L, 1L] <- S1$sab[1L, 2L] + d
		S1
	}
	n_a <- sum(ab$act_a) + ab$eta0 + ab$shift
	n_b <- if (identical(kind, "bipartite")) sum(ab$act_b) + ab$eta0 + ab$shift else n_a
	# score of the bound in phi at a state whose phi is held
	score <- function(r1) {
		tg <- .ae_mf_target(r1$cx, r1$S, r1$ev, 3L)
		Sg <- r1$S$sab; Se <- tg$sab
		g <- if (identical(kind, "symmetric")) {
			c(va = n_a / 2 * (Se[1L, 1L] - Sg[1L, 1L]) / Sg[1L, 1L]^2)
		} else if (identical(kind, "bipartite")) {
			c(va = n_a / 2 * (Se[1L, 1L] - Sg[1L, 1L]) / Sg[1L, 1L]^2, vb = n_b / 2 * (Se[2L, 2L] - Sg[2L, 2L]) / Sg[2L, 2L]^2)
		} else {
			Si <- solve(Sg)
			G <- n_a / 2 * Si %*% (Se - Sg) %*% Si
			c(va = G[1L, 1L], cab = 2 * G[1L, 2L], vb = G[2L, 2L])
		}
		if (has_rho) {
			lp <- function(x) .lame_rho_prior_log(x, .ae_rho_prior_power())
			e <- 1e-6
			g <- c(g, rho = cx$nu * r1$ev$pair$rs + (lp(r1$S$rho + e) - lp(r1$S$rho - e)) / (2 * e))
		}
		g
	}
	one <- function(S1) {
		r1 <- .ae_mf_fit(
			prep,
			NULL,
			ab,
			R,
			link,
			NULL,
			max_iter = max_iter,
			tol = tol,
			start = S1,
			scale = "fixed",
			ve_fixed = isTRUE(cx$ve_fixed),
			pair = if (!is.null(cx$pair)) list(rho = S1$rho, quad = cx$pair_quad, update = FALSE),
			sab_fixed = TRUE
		)
		cells <- .fast_mf_centred_product(r1$S, R, symmetric)
		c(.ae_mf_term_point(r1, R, symmetric), list(cells = cells, g = score(r1), ok = isTRUE(r1$converged)))
	}
	k_n <- length(comp)
	fd <- lapply(comp, function(k) {
		up <- one(shift(S, k, delta[[k]]))
		dn <- one(shift(S, k, -delta[[k]]))
		d2 <- 2 * delta[[k]]
		list(
			J = (up$theta - dn$theta) / d2,
			J_s = (up$s - dn$s) / d2,
			J_fold = (up$gm - dn$gm) / d2,
			J_cells = if (!is.null(up$cells)) (up$cells - dn$cells) / d2,
			dg = (up$g - dn$g) / d2,
			ok = up$ok && dn$ok
		)
	})
	if (!all(vapply(fd, function(x) x$ok, logical(1)))) return(NULL)
	# precision of phi: minus the symmetrised derivative of the score; rho's own entry is its posterior's
	Q <- -do.call(cbind, lapply(fd, function(x) x$dg))
	dimnames(Q) <- list(comp, comp)
	Q <- (Q + t(Q)) / 2
	if (has_rho) {
		sd_rho <- .ae_pair_rho_sd(res$ev$pair, S$rho)
		if (!isTRUE(is.finite(sd_rho) && sd_rho > 0)) return(NULL)
		Q["rho", "rho"] <- 1 / sd_rho^2
	}
	eg <- eigen(Q, symmetric = TRUE)
	if (!all(is.finite(eg$values)) || min(eg$values) <= 0) return(NULL)
	Jm <- do.call(cbind, lapply(fd, function(x) x$J))
	Jsm <- do.call(cbind, lapply(fd, function(x) x$J_s))
	Jfm <- vapply(fd, function(x) x$J_fold, numeric(1))
	if (!all(is.finite(c(Jm, Jsm, Jfm)))) return(NULL)
	# J Sigma J' as rank-one terms: Sigma = sum_i q_i q_i' / lambda_i
	lapply(seq_len(k_n), function(i) {
		q <- eg$vectors[, i]
		list(
			J = as.vector(Jm %*% q),
			J_s = as.vector(Jsm %*% q),
			J_fold = sum(Jfm * q),
			J_cells = if (!is.null(fd[[1L]]$J_cells)) Reduce(`+`, Map(function(x, w) w * x$J_cells, fd, q)),
			var = 1 / eg$values[i],
			what = comp
		)
	})
}

# the variance-component term (.ae_mf_vc_term()) with its retry, or NULL with the failure noted
.ae_mf_vc_or_note <- function(prep, ab, R, symmetric, link, res) {
	.ae_mf_term_or_note(
		function(h, max_iter) .ae_mf_vc_term(prep, ab, R, symmetric, link, res, h = h, max_iter = max_iter),
		function(vc) !is.null(vc),
		"mf_vc_uncertainty", "the uncertainty of the variance components in the standard errors",
		"the refits at the shifted components did not converge or gave no positive-definite precision"
	)
}

# uncertainty of the held count noise variance in the coefficients of a variational fit
# (delta method): two fits at ve exp(+-h), each holding ve and the factor-prior scale and
# started at the fit's state, give J = d coefficients / d log ve, with that of the
# effects (J_s) and of the grand mean of the product (J_fold); the variance of log ve is
# that of the evidence curve of the mode's search (.ae_pln_ve_sd_log()). NULL when a refit
# does not converge or the curve has no curvature
.ae_mf_ve_term <- function(prep, ab, R, symmetric, link, res, curve, h = 0.1, tol = 1e-4, max_iter = 200L) {
	sdl <- .ae_pln_ve_sd_log(curve)
	S <- res$S
	if (!isTRUE(is.finite(sdl) && sdl > 0) || !isTRUE(S$ve > 0)) return(NULL)
	one <- function(sgn) {
		S1 <- S
		S1$ve <- S$ve * exp(sgn * h)
		r1 <- .ae_mf_fit(
			prep,
			NULL,
			ab,
			R,
			link,
			NULL,
			max_iter = max_iter,
			tol = tol,
			start = S1,
			scale = "fixed",
			ve_fixed = TRUE,
			pair = if (!is.null(res$cx$pair)) list(rho = S$rho, quad = res$cx$pair_quad, update = FALSE)
		)
		c(.ae_mf_term_point(r1, R, symmetric), list(ok = isTRUE(r1$converged)))
	}
	up <- one(1)
	dn <- one(-1)
	out <- list(
		J = (up$theta - dn$theta) / (2 * h),
		J_s = (up$s - dn$s) / (2 * h),
		J_fold = (up$gm - dn$gm) / (2 * h),
		var = sdl^2,
		what = "ve"
	)
	if (!(up$ok && dn$ok) || !length(out$J) || !all(is.finite(c(out$J, out$J_fold)))) return(NULL)
	out
}

# the refit of a variational fit on new data: the iteration starts at the fit's
# own variational state (the previous fit is the warm start, so no mode is
# computed), on the same actors and the same rank. the rule of a fit holds for a refit (.ae_retire_columns):
# one that settles with columns that carry no product is not the fit of its rank, so those columns are
# dropped and the rank that is left is fitted from the posterior mode of the new data, where a fit starts
# (the steps down are in `no_product` of the value)
.ae_mf_refit <- function(
	prep,
	object,
	ab,
	link,
	max_iter,
	tol,
	mode_args = NULL,
	ve_hold = FALSE,
	R_start = NULL
) {
	# the fitted state behind the report (.ae_product_restore)
	object <- .ae_product_restore(object)
	ms <- .ae_mf_object_state(object)
	pln <- identical(object$family, "poisson")
	sym <- isTRUE(object$symmetric)
	mode_evidence <- NULL
	steps <- 0L
	# what every refit ends with
	finish <- function(vb, steps, Rr = object$R) {
		# the reweighting steps this refit ran (none for a binary fit, which computes no mode)
		vb$irls_iters <- steps
		# a normal fit: the evidence of the new data is that of the mode at the variance of the noise the refit settled on
		if (!is.null(mode_args) && identical(object$family, "normal")) {
			ir2 <- .ae_gauss_evidence(
				prep,
				list(fit = vb$fit),
				ab,
				Rr,
				sym,
				link,
				max(max_iter, 50L),
				tol,
				mode_args$lowrank_method,
				mode_args$linear_solver
			)
			vb$fit <- ir2$fit
		}
		vb
	}
	# the fit of the new data from its own posterior mode at rank Rr (.ae_mode_at_rank), where a fit starts
	from_mode <- function(Rr) {
		ir <- .ae_mode_at_rank(
			prep,
			object$family,
			link,
			Rr,
			sym,
			200L,
			1e-6,
			.ae_default(object$lowrank_method, "mm"),
			.ae_default(object$linear_solver, "eigen"),
			ab,
			pln
		)
		vb <- .ae_mf_refine(
			prep,
			ir,
			ab,
			Rr,
			sym,
			link,
			max(max_iter, 50L),
			tol,
			pair = if (!is.null(object$eb$pair)) list(rho = object$eb$pair$rho, quad = object$eb$pair$quad),
			ve_fixed = pln
		)
		finish(vb, as.integer(ir$irls_iters), Rr)
	}
	# a settled refit whose columns carry no product: the next rank down, fitted from its mode
	unit <- if (identical(object$family, "normal")) max(stats::sd(prep$Yarr[!is.na(prep$Yarr)]), .Machine$double.eps) else 1
	lower <- function(vb) {
		Rr <- .ae_fit_rank(vb$fit)
		down <- list()
		while (Rr > 0L && isTRUE(vb$converged)) {
			zero <- .ae_zero_columns(vb$fit, sym, unit)
			if (length(zero) != Rr || !any(zero)) break
			strength <- .ae_column_strength(vb$fit, sym)
			down[[length(down) + 1L]] <- list(
				rank = Rr,
				column = which(zero),
				strength = strength[zero],
				share = 0,
				strengths = strength,
				stage = "variational refinement",
				termination = vb$record$termination %||% "converged",
				iterations = as.integer(vb$record$iterations %||% NA_integer_),
				to = Rr - 1L,
				reason = "no product"
			)
			# the next rank down, as a fit steps (.ae_retire_columns)
			Rr <- Rr - 1L
			vb <- from_mode(Rr)
		}
		if (length(down)) vb$no_product <- down
		vb
	}
	# a replicate that neither the fit's state nor a cold start settles (.ae_boot_refit) starts where a fit
	# does: at the posterior mode of its own data, at the fit's rank
	# a refit on new data is also started there, at the rank the fit was asked for (R_start, ame_als_refit())
	if (!is.null(R_start)) return(lower(from_mode(R_start)))
	if (isTRUE(getOption("lame.refit_from_mode"))) return(lower(from_mode(object$R)))
	if (pln) {
		# a count network: the noise variance of the new data maximises the Laplace marginal
		# likelihood of its mode, by a local search about the fit's value (.ae_pln_ve_search)
		lrm <- .ae_default(object$lowrank_method, "mm")
		lsv <- .ae_default(object$linear_solver, "eigen")
		run <- function(ve, from) {
			.ae_irls_run(
				prep,
				object$family,
				link,
				object$R,
				isTRUE(object$symmetric),
				max_iter,
				tol,
				lowrank_method = lrm,
				init = if (is.null(from)) NULL else .ae_pln_mode_init(from$fit, ve),
				linear_solver = lsv,
				warm = !is.null(from),
				ab_prior = ab,
				ve_fixed = ve,
				warm_retry = FALSE
			)
		}
		from0 <- list(
			fit = list(
				mu = ms$S$mu,
				beta = ms$S$beta,
				a = ms$S$a,
				b = ms$S$b,
				gamma = ms$S$gamma,
				sab = ms$S$sab,
				U = object$U,
				V = object[["V"]],
				L = object$L
			)
		)
		if (isTRUE(ve_hold)) {
			# a converged fit's own data: hold its noise variance so the refit does not move the
			# estimates; the mode at that value gives the evidence
			r0 <- run(ms$S$ve, from0)
			mode_evidence <- r0$fit$eb_vcov$evidence
			steps <- as.integer(r0$irls_iters)
		} else {
			search <- .ae_pln_ve_search(run, ms$S$ve, from0 = from0, local = TRUE, ve_prior = ab$ve_prior)
			ms$S$ve <- search$ve
			mode_evidence <- search$ir$fit$eb_vcov$evidence
			steps <- as.integer(sum(search$curve$iterations))
		}
	} else if (!is.null(mode_args) && !identical(object$family, "normal")) {
		# the marginal likelihood of the new data (Laplace at its mode) when the caller wants it
		mode_evidence <- tryCatch(
			.ae_irls_run(
				prep,
				object$family,
				link,
				object$R,
				isTRUE(object$symmetric),
				200L,
				1e-6,
				lowrank_method = mode_args$lowrank_method,
				linear_solver = mode_args$linear_solver,
				ab_prior = ab
			)$fit$eb_vcov$evidence,
			error = .lame_halt_through(function(e) {
				.ae_note_failure("mode_evidence", "the Laplace evidence at the mode of the new data", e)
				NULL
			})
		)
	}
	fit0 <- list(
		mu = ms$S$mu,
		beta = ms$S$beta,
		a = ms$S$a,
		b = ms$S$b,
		gamma = ms$S$gamma,
		sab = ms$S$sab,
		ab_prior = ab,
		Omat = matrix(0, prep$nr, prep$nc),
		U = object$U,
		V = object[["V"]],
		L = object$L,
		sig2_u = object$eb$sig2_u,
		sig2_v = object$eb$sig2_v,
		iterations = object$iterations,
		converged = TRUE,
		sse = NA_real_,
		dev_history = NULL,
		eb_vcov = list(evidence = mode_evidence)
	)
	ir <- list(fit = fit0, W = object$obs_weights)
	# the refits run at least 50 iterations: the variational iteration may need more steps on new data
	vb <- .ae_mf_refine(
		prep,
		ir,
		ab,
		object$R,
		isTRUE(object$symmetric),
		link,
		max(max_iter, 50L),
		tol,
		start = ms$S,
		pair = if (!is.null(object$eb$pair)) list(rho = object$eb$pair$rho, quad = object$eb$pair$quad),
		ve_fixed = pln
	)
	lower(finish(vb, steps))
}

# the variational stage of one converged mode `ir`, in the form the multistart
# selection and the assembly read; `defer_uncertainty` leaves the scale
# uncertainty for .ae_mf_finish (`mf_pending`)
.ae_mf_stage <- function(
	prep,
	ir,
	ab,
	R,
	symmetric,
	link,
	max_iter,
	tol,
	pair = NULL,
	ve_fixed = FALSE,
	defer_uncertainty = FALSE
) {
	vb <- .ae_mf_refine(
		prep,
		ir,
		ab,
		R,
		symmetric,
		link,
		max_iter,
		tol,
		pair = pair,
		ve_fixed = ve_fixed,
		defer_uncertainty = defer_uncertainty
	)
	ir$fit <- vb$fit
	ir$W <- vb$W; ir$Z <- vb$Z; ir$eta <- vb$eta
	ir$best_obj <- vb$objective
	ir$selection_converged <- vb$converged && isTRUE(ir$stationarity$pass)
	ir$mf_pending <- vb$pending
	ir
}

# budget multiple of a refinement run again after it stopped at its iteration limit (settle in .ae_run)
.ae_mf_extend <- 5L

# the iteration budget and tolerance of the refinement for the caller's
# `max_iter` and `tol`: the variational iteration is a damped fixed point and
# needs more iterations than a reweighting step
.ae_mf_budget <- function(max_iter, scale = "plugin") {
	(if (identical(scale, "cavity")) 20L else 2L) * as.integer(max_iter)
}

# rule for the scale of the factor prior: "cavity" (default) updates it from the cavity
# second moments of the rows, "plugin" (options(lame.eb_scale)) from the mean-field
# ones, which understate them on weak data; a fit without factors has no scale
.ae_mf_scale_rule <- function(R) {
	opt <- getOption("lame.eb_scale", "cavity")
	if (!is.character(opt) || length(opt) != 1L || !opt %in% c("cavity", "plugin")) {
		.lame_abort("{.code options(lame.eb_scale)} must be {.val cavity} or {.val plugin}.")
	}
	if (R == 0L || identical(opt, "plugin")) "plugin" else "cavity"
}
# whether the standard errors carry the uncertainty of the scale (lame.eb_scale_uncertainty, default TRUE)
.ae_mf_uncertainty_on <- function() {
	opt <- getOption("lame.eb_scale_uncertainty", TRUE)
	if (!is.logical(opt) || length(opt) != 1L || is.na(opt)) {
		.lame_abort("{.code options(lame.eb_scale_uncertainty)} must be {.val TRUE} or {.val FALSE}.")
	}
	opt
}
.ae_mf_tol <- function(tol) max(tol, 1e-8)

# refuse a refinement that stopped before its fixed point (class lame_als_convergence),
# reporting its state and the remedy
.ae_mf_refuse <- function(record, R = NULL, requested = NULL) {
	why <- switch(
		record$termination,
		"iteration limit" = paste0("it reached the limit of ", record$iterations, " iterations"),
		"no improving step" = paste0("no damped step improved the objective after ", record$iterations, " iterations"),
		"stalled" = paste0("it stopped moving towards a solution after ", record$iterations, " iterations"),
		record$termination
	)
	rk <- if (is.null(R)) "this rank" else paste0("rank ", R)
	# a fit without factors: nearly collinear covariates are the usual cause
	if (!is.null(R) && R == 0L && (is.null(requested) || requested <= R)) {
		.lame_abort(
			c(
				"The variational refinement of the coefficients and effects did not converge: {why}.",
				"x" = "The largest step a full update would still take is {signif(record$residual, 2)} (tolerance {signif(record$tolerance, 2)}); the data do not determine the coefficients and effects.",
				"i" = "Nearly collinear covariates are the usual cause: drop or combine them. Otherwise increase {.arg max_iter}, or use {.fn ame} / {.fn lame} (MCMC)."
			),
			class = "lame_als_convergence"
		)
	}
	# a fit whose columns were retired down to the rank it is refused at (R/ame_als_retire.R)
	left <- if (!is.null(requested) && !is.null(R) && requested > R) paste0(
		" (rank ",
		requested,
		" was requested and ",
		requested - R,
		" column",
		if (requested - R > 1L) "s were" else " was",
		" retired)"
	) else ""
	.lame_abort(
		c(
			"The variational refinement of the latent factors did not converge: {why}.",
			"x" = "The largest step a full update would still take is {signif(record$residual, 2)} (tolerance {signif(record$tolerance, 2)}); the data do not determine the product at {rk}{left}.",
			"i" = "Fit a smaller rank, increase {.arg max_iter}, or use {.fn ame} / {.fn lame} (MCMC) at this rank."
		),
		class = "lame_als_convergence"
	)
}

# the eigen representation of an undirected factor: F S F' = U diag(L) U' with
# orthonormal columns U and signed eigenvalues L, by decreasing |L|
.ae_mf_sym_rep <- function(Fm, sg) {
	R <- ncol(Fm)
	sv <- svd(Fm, nu = R, nv = R)
	N <- crossprod(sv$v, sg * sv$v)
	N <- (sv$d * N) * rep(sv$d, each = R)
	eg <- eigen((N + t(N)) / 2, symmetric = TRUE)
	ord <- order(abs(eg$values), decreasing = TRUE)
	list(U = sv$u %*% eg$vectors[, ord, drop = FALSE], L = eg$values[ord])
}

# the variational state of a fitted object (the inverse of the packing in
# .ae_mf_refine): the means and covariances of the factors, the effects and
# their covariance, recomputed from the weights the fit stores
.ae_mf_object_state <- function(object) {
	# the fitted state behind the report (.ae_product_restore)
	object <- .ae_product_restore(object)
	st <- .ae_eb_state(object)
	ab <- st$ab; fit <- st$fit; R <- st$R
	post <- object$eb$factor_posterior
	S <- .ae_mf_point_state(fit)
	if (object$family %in% c("poisson", "normal")) S$ve <- fit$ve
	if (!is.null(object$eb$pair)) S$rho <- object$eb$pair$rho
	W <- st$w; W[!is.finite(W)] <- 0
	# the cross weights of the pairs of a fit with a dyadic correlation couple the effects of the two actors of a dyad
	cross <- NULL
	if (!is.null(st$cross)) {
		Cx <- rowSums(st$cross, dims = 2L)
		cross <- list(Csum = Cx, d = rowSums(Cx))
	}
	S$Sc <- .ae_ak_inverse(.ae_ak_build(.ae_ak_ctx(rowSums(W, dims = 2L), ab, cross), .ae_eb_precision(S$sab, ab)))
	S$vact <- .ae_mf_vact(S$Sc, ab)
	if (R > 0L) {
		S$prior <- post$prior
		# the state of the updates: the mean-field covariances when the fit reports cavity ones
		S$Sig <- if (!is.null(post$Sig_mf)) post$Sig_mf else post$Sig
		if (identical(ab$kind, "symmetric")) {
			S$F <- post$F; S$sg <- post$sg
		} else {
			S$U <- fit$U; S$V <- fit[["V"]]; S$Om <- if (!is.null(post$Om_mf)) post$Om_mf else post$Om
		}
	}
	list(S = S, prep = st$prep, ab = ab, R = R, w = st$w)
}

# posterior mean and variance of the linear predictor of every cell of `X` (the fit's
# own when NULL) under the variational posterior, as [n_row, n_col, T] arrays: the
# Gaussian additive part at the expected weights plus the product's mean and variance
.ae_mf_predictive <- function(object, X = NULL) {
	# the fitted state behind the report (.ae_product_restore)
	object <- .ae_product_restore(object)
	add <- object
	add$R <- 0L; add$U <- NULL; add[["V"]] <- NULL; add$L <- NULL
	pr <- .ae_eb_predictive(add, X, displace = FALSE)
	if (object$R > 0L) {
		post <- object$eb$factor_posterior
		pm <- as.matrix(object$UVPM)
		vp <- if (identical(post$kind, "symmetric")) {
			.ae_mf_prod_var_sym(post$F, post$sg, post$Sig)
		} else {
			.ae_mf_prod_var(object$U, object[["V"]], post$Sig, post$Om)
		}
		Tt <- dim(pr$mean)[3L]
		pr$mean <- pr$mean + array(rep(pm, Tt), dim(pr$mean))
		pr$var <- pr$var + array(rep(vp, Tt), dim(pr$var))
	}
	pr
}
