# multistart ALS: the low-rank objective is non-convex for R > 0, so the BCD runs from
# the deterministic cold start plus random low-rank starts and keeps the best one (lowest
# SSE, IRLS objective, or Laplace evidence for an empirical-Bayes fit with a latent
# rank). random starts use `seed` and restore the caller's RNG state

# the n_starts initialisations: the deterministic cold start (NULL) plus n_starts - 1
# random low-rank starts sized from the working response
.ae_multistart_starts <- function(Z, R, symmetric, n_starts, seed) {
	starts <- vector("list", n_starts)
	starts[1] <- list(NULL) # deterministic cold start
	if (n_starts <= 1L) return(starts)

	d <- dim(Z); nr <- d[1]; nc <- d[2]
	z_sd <- stats::sd(Z[is.finite(Z)])
	if (!is.finite(z_sd) || z_sd == 0) z_sd <- 1
	# random factors give u_i' v_j an sd of about 0.5 sd(z), since sd(u' v) = sqrt(R) sc^2
	sc <- sqrt(0.5 * z_sd / sqrt(R))

	# save and restore the caller's RNG stream
	had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
	old_seed <- if (had_seed) {
		get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
	} else {
		NULL
	}
	on.exit({
		if (had_seed) {
			assign(".Random.seed", old_seed, envir = .GlobalEnv)
		} else if (exists(
			".Random.seed",
			envir = .GlobalEnv,
			inherits = FALSE
		)) {
			rm(".Random.seed", envir = .GlobalEnv)
		}
	}, add = TRUE)
	set.seed(seed)

	for (s in 2:n_starts) {
		Us <- matrix(stats::rnorm(nr * R, 0, sc), nr, R)
		if (symmetric) {
			starts[[s]] <- list(U = Us, V = Us, L = rep(sc, R))
		} else {
			Vs <- matrix(stats::rnorm(nc * R, 0, sc), nc, R)
			starts[[s]] <- list(U = Us, V = Vs)
		}
	}
	starts
}

# the best finite criterion, preferring converged runs
.ae_multistart_choose <- function(values, converged) {
	eligible <- is.finite(values) & converged
	pool <- which(if (any(eligible)) eligible else is.finite(values))
	if (!length(pool)) {
		.lame_abort(
			"No ALS start returned a finite selection criterion.",
			class = "lame_als_numerical"
		)
	}
	pool[which.min(values[pool])]
}

# the value an IRLS start is compared by: the objective its reweighting loop minimises,
# plus the hyperprior of Sab (the raw deviance always favours the least-shrunk optimum)
.ae_irls_objective <- function(ir, ab_prior) {
	obj <- ir$best_obj
	if (is.finite(obj)) {
		obj <- obj + tryCatch(
			.ae_eb_hyper(ir$fit$sab, ab_prior),
			error = .lame_halt_through(function(e) {
				.ae_note_fallback("multistart_hyper")
				NA_real_
			})
		)
	}
	obj
}

# Laplace marginal likelihood of an empirical-Bayes start (minus twice its log,
# ame_als_eb.R), or NA; it integrates the factors, so starts at one optimum agree
.ae_irls_evidence <- function(ir) {
	ev <- ir$fit$eb_vcov$evidence$value
	if (is.null(ev) || !is.finite(ev)) NA_real_ else ev
}

# deviance units above which a start's distance from the kept start (.ae_irls_distance)
# counts as a materially different optimum
.ae_multistart_material <- 1

# distance between the fitted predictors of two IRLS starts on the deviance scale: the
# squared predictor difference weighted by the mean Fisher weights, independent of the
# factor scales and their representation
.ae_irls_distance <- function(ir, ref) {
	sum((ir$W + ref$W) / 2 * (ir$eta - ref$eta)^2, na.rm = TRUE)
}

# deviance units below which two converged modes are one optimum (.ae_irls_distance): the distance is the
# Fisher-weighted squared difference of the two predictors, the quadratic approximation of the deviance between
# them. two modes that pass the stationarity certificate (scores below sqrt(tol) = 1e-3 of their information) and
# lie at one optimum differ by the certificate's slack, below about 1e-6 (the starts of the chapter's panels at one
# optimum: 1e-18 to 6e-8); two distinct optima are separated by a barrier on the deviance and lie at least
# .ae_multistart_material (one deviance unit) apart where the warning compares them (70 to 300 units in the
# book's data), so a distance below 1e-6 cannot hold two optima
.ae_mode_same <- 1e-6

# the start an IRLS multistart keeps, the value each start is compared by, each start's
# distance from the kept one, and which converged starts reached a different optimum
.ae_irls_select <- function(irs, ab_prior, tol = .ae_multistart_material) {
	value <- vapply(irs, .ae_irls_objective, numeric(1), ab_prior = ab_prior)
	# a start followed by a variational refinement converged when the refinement did
	converged <- vapply(irs, function(z) {
		if (!is.null(z$selection_converged)) isTRUE(z$selection_converged)
		else isTRUE(z$stationarity$pass)
	}, logical(1))
	criterion <- "empirical-Bayes objective"
	log_marginal <- rep(NA_real_, length(irs))
	# an empirical-Bayes start with a latent rank is rated by its Laplace marginal
	# likelihood when every converged start has one
	if (any(converged) &&
			all(vapply(irs, function(z) !is.null(z$fit$U), logical(1)))) {
		ev <- vapply(irs, .ae_irls_evidence, numeric(1))
		if (all(is.finite(ev[converged]))) {
			value <- ev
			criterion <- "Laplace marginal likelihood"
			log_marginal <- vapply(irs, function(z) {
				lm <- z$fit$eb_vcov$evidence$log_marginal
				if (is.numeric(lm) && length(lm) == 1L) lm else NA_real_
			}, numeric(1))
		}
	}
	best <- .ae_multistart_choose(value, converged)
	distance <- vapply(irs, .ae_irls_distance, numeric(1), ref = irs[[best]])
	different <- converged & is.finite(distance) & distance > tol
	list(
		value = value,
		converged = converged,
		best = best,
		excess = value - value[best],
		distance = distance,
		different = different,
		material = any(different),
		criterion = criterion,
		log_marginal = log_marginal
	)
}

# standard errors by which the reported coefficients of the refined best alternative start may differ from
# the kept fit's before the fit warns of different optima (.ae_multistart_compare)
.ae_multistart_se_tol <- 0.1

# the comparison of the kept fit `out` with the refined best start at a materially different mode
# (`alt`, from the multistart of .ae_run): the largest difference of their reported coefficients in the
# kept fit's standard errors, recorded and warned about (class lame_als_multistart) when it exceeds
# .ae_multistart_se_tol, or when the alternative could not be refined and assembled
.ae_multistart_compare <- function(out, alt) {
	b <- out$coefficients
	se <- sqrt(diag(as.matrix(out$eb$vcov)))
	a <- alt$coefficients
	ok <- !is.null(a) && identical(names(a), names(b)) && !is.null(names(se)) && all(names(b) %in% names(se))
	d <- if (ok) abs(a - b) / se[names(b)] else NA_real_
	worst <- if (ok && any(is.finite(d))) names(b)[which.max(d)] else NA_character_
	rec <- list(
		start = alt$start,
		distance = alt$distance,
		excess = alt$excess,
		coefficients = a,
		se_difference = if (ok) d else NULL,
		max_se_difference = if (ok) max(d, na.rm = TRUE) else NA_real_,
		tolerance = .ae_multistart_se_tol,
		warned = !ok || isTRUE(max(d, na.rm = TRUE) > .ae_multistart_se_tol)
	)
	if (rec$warned) {
		crit <- alt$criterion
		n_far <- alt$n_far
		n_cmp <- alt$n_cmp
		gap <- signif(alt$gap, 2)
		j <- alt$start
		how <- if (ok) {
			dd <- signif(rec$max_se_difference, 2)
			"Refined as the kept start was, the best of them (start {j}) reports coefficients up to {dd} standard error{?s} from the kept fit's (largest for {.val {worst}})."
		} else "The best of them (start {j}) could not be refined and assembled to compare its reported coefficients with the kept fit's."
		# the marginal likelihood is compared as minus 2 / nu times its log: smaller is better
		lml <- identical(crit, "Laplace marginal likelihood")
		gap_log <- signif(alt$gap_log %||% NA_real_, 2)
		far_txt <- "{n_far} of the {n_cmp} other converged start{?s} ended at a fitted predictor more than one deviance unit from the kept start's"
		cmp_txt <- if (!lml) {
			"; their {crit} is higher by up to {gap}."
		} else if (is.finite(gap_log)) {
			"; their log marginal likelihood is lower by up to {gap_log}."
		} else "; their Laplace marginal likelihood is lower."
		keep_txt <- if (lml) "The converged start with the highest {crit} is kept" else
			"The converged start with the lowest {crit} is kept"
		cli::cli_warn(c(
			"Multi-start found materially different local optima.",
			"i" = paste0(far_txt, cmp_txt),
			"i" = how,
			"i" = paste0(keep_txt, "; inspect {.code fit$multistart_alternative}, {.code fit$multistart_sse} and {.code fit$multistart_distance}.")
		), class = "lame_als_multistart")
	}
	rec
}

# relative Frobenius distance of a start's product from the kept start's (a vanishing
# kept product is measured against sqrt(eps)); NA without a product
.ae_product_distance <- function(m, ref) {
	if (is.null(m) || is.null(ref)) return(NA_real_)
	sqrt(sum((m - ref)^2)) / max(sqrt(sum(ref^2)), sqrt(.Machine$double.eps))
}

# the coefficients each start reports and the distance of its product from the kept
# start's; `assemble(j)` builds start j as the kept fit is (.ae_assemble), and a start
# that cannot be assembled gets a row of NA
.ae_multistart_summary <- function(assemble, n_starts, best) {
	grab <- function(j) {
		a <- tryCatch(suppressWarnings(assemble(j)), error = .lame_halt_through(function(e) {
			.ae_note_failure(paste0("multistart_start_", j), paste0("the summary of start ", j, " in fit$multistart_coefficients"), e)
			NULL
		}))
		if (is.null(a)) NULL else list(coefficients = a$coefficients, product = a$UVPM)
	}
	ref <- grab(best)
	if (is.null(ref)) return(NULL)
	nm <- names(ref$coefficients)
	coefficients <- matrix(NA_real_, n_starts, length(nm), dimnames = list(NULL, nm))
	distance <- rep(NA_real_, n_starts)
	for (j in seq_len(n_starts)) {
		s <- if (j == best) ref else grab(j)
		if (is.null(s) || length(s$coefficients) != length(nm)) next
		coefficients[j, ] <- s$coefficients
		distance[j] <- if (j == best) {
			if (is.null(ref$product)) NA_real_ else 0
		} else {
			.ae_product_distance(s$product, ref$product)
		}
	}
	list(coefficients = coefficients, product_distance = distance)
}

# start of a binary rank-R posterior mode of a directed one-mode network (.ae_run): the effects,
# coefficients and actor covariance of the rank-0 mode `ir0`, and factors at the leading R singular pairs
# of its working residual averaged over the periods with the reweighting weights,
# rbar_ij = sum_t w_ijt (z_ijt - eta_ijt) / sum_t w_ijt, u = u_k sqrt(d_k), v = v_k sqrt(d_k). the cold start
# (.ae_bcd_fit on the rank scores, with the factor ridge at the prior scale) shrinks a product of moderate
# strength to zero, which the alternating update keeps. a multistart start (`start`) keeps its own factors
.ae_spectral_start <- function(ir0, R, start = NULL) {
	f0 <- ir0$fit
	w <- ir0$W; r <- ir0$Z - ir0$eta
	ok <- is.finite(w) & is.finite(r)
	w[!ok] <- 0; r[!ok] <- 0
	rbar <- rowSums(w * r, dims = 2L) / pmax(rowSums(w, dims = 2L), .Machine$double.eps)
	if (nrow(rbar) == ncol(rbar)) diag(rbar) <- 0
	init <- list(mu = f0$mu, beta = f0$beta, a = f0$a, b = f0$b, sab = f0$sab, gamma = f0$gamma)
	if (!is.null(start$U)) {
		init$U <- start$U; init[["V"]] <- start[["V"]]
	} else {
		sv <- svd(rbar, nu = R, nv = R)
		d <- sqrt(sv$d[seq_len(R)])
		init$U <- sweep(sv$u, 2L, d, "*"); init[["V"]] <- sweep(sv$v, 2L, d, "*")
	}
	init
}
