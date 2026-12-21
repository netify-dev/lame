# the run of one dynamic empirical-Bayes fit: its pass budget, its progress lines, and the
# evaluations a reweighting loop keeps

# a pass is one step of a reweighting loop (.lde_fit_core(), .lde_fit_core_dyn()); a fit of
# lame_dynamic_als() spends at most .lde_budget_factor * max_iter of them over all its stages
# (start fit, position-scale search, polish), while max_iter still caps each stage
.lde_budget_factor <- 20L

# passes between two progress lines under verbose = TRUE
.lde_progress_every <- 25L

.lde_run <- new.env(parent = emptyenv())

# open the run of a fit; returns the state it replaces, which .lde_run_close() restores (a fit
# may run inside another one, as the moving-intercept refit does)
.lde_run_open <- function(budget, verbose = FALSE) {
	prev <- as.list(.lde_run)
	rm(list = ls(.lde_run), envir = .lde_run)
	.lde_run$active <- TRUE
	.lde_run$budget <- as.numeric(budget)
	.lde_run$passes <- 0L
	.lde_run$inner <- 0L
	.lde_run$stage <- "start"
	.lde_run$verbose <- isTRUE(verbose)
	.lde_run$t0 <- .lame_monotonic_seconds()
	.lde_run$exhausted_at <- NA_character_
	prev
}

.lde_run_close <- function(prev) {
	rm(list = ls(.lde_run), envir = .lde_run)
	for (nm in names(prev)) assign(nm, prev[[nm]], envir = .lde_run)
	invisible(NULL)
}

.lde_run_active <- function() isTRUE(.lde_run$active)

# whether a loop may take another pass
.lde_run_left <- function() !.lde_run_active() || .lde_run$passes < .lde_run$budget

# the stage the passes are spent in, announced under verbose = TRUE
.lde_run_stage <- function(stage, text = NULL) {
	if (!.lde_run_active()) return(invisible(NULL))
	.lde_run$stage <- stage
	if (.lde_run$verbose && !is.null(text)) cli::cli_text("{text}")
	invisible(NULL)
}

# a reweighting loop starts: one inner fit more
.lde_run_inner <- function() {
	if (.lde_run_active()) .lde_run$inner <- .lde_run$inner + 1L
	invisible(NULL)
}

# one pass taken, with a progress line every .lde_progress_every passes under verbose = TRUE
.lde_run_pass <- function(merit, objective) {
	if (!.lde_run_active()) return(invisible(NULL))
	.lde_run$passes <- .lde_run$passes + 1L
	n <- .lde_run$passes
	if (n >= .lde_run$budget && is.na(.lde_run$exhausted_at)) .lde_run$exhausted_at <- .lde_run$stage
	if (.lde_run$verbose && n %% .lde_progress_every == 0L) {
		cli::cli_verbatim(sprintf(
			"pass %d of at most %d (%s, inner fit %d): residual %.3e, objective %.6g, %.0f s",
			n,
			as.integer(min(.lde_run$budget, .Machine$integer.max)),
			.lde_run$stage,
			.lde_run$inner,
			merit,
			objective,
			.lame_monotonic_seconds() - .lde_run$t0
		))
	}
	invisible(NULL)
}

# the record of the run so far
.lde_run_record <- function() {
	if (!.lde_run_active()) return(NULL)
	list(
		passes = .lde_run$passes,
		inner_fits = .lde_run$inner,
		budget = .lde_run$budget,
		exhausted = !is.na(.lde_run$exhausted_at),
		stage = if (is.na(.lde_run$exhausted_at)) .lde_run$stage else .lde_run$exhausted_at
	)
}

# the parts of an evaluation that a loop reads once the next evaluation has begun; the
# evaluation that a loop returns is formed again in full from its record (.lde_reeval())
.lde_ev_slim <- function(ev) {
	out <- ev[intersect(names(ev), c("st", "cand", "cert", "objective", "pos_in", "ve_gap", "rho_step"))]
	out$slim <- TRUE
	out
}

# the pair-quadrature cache (lame_dynamic_als_eb_pairgrid.R), which an evaluation reads and
# advances
.lde_pair_snapshot <- function() {
	list(fam = .lde_pair_env$fam, hint = .lde_pair_env$hint, calls = .lde_pair_env$calls)
}

.lde_pair_restore <- function(s) {
	.lde_pair_env$fam <- s$fam
	.lde_pair_env$hint <- s$hint
	.lde_pair_env$calls <- s$calls
	invisible(NULL)
}

# the record of an evaluation: the evaluator, its arguments and the cache it met
.lde_ev_record <- function(fun, args) list(fun = fun, args = args, pair = .lde_pair_snapshot())

# an evaluation formed again as it was formed: the same arguments against the cache as it stood
# then, leaving the cache as it stands now
.lde_reeval <- function(rec) {
	now <- .lde_pair_snapshot()
	on.exit(.lde_pair_restore(now), add = TRUE)
	.lde_pair_restore(rec$pair)
	do.call(rec$fun, rec$args, quote = TRUE)
}

# the record of a fit returned before it settled (fit$eb$unsettled), as the static fast route's
.lde_unsettled_record <- function(fit, ctx, run, max_iter, unsettled) {
	pr <- fit$profile
	exhausted <- isTRUE(run$exhausted)
	scale <- !exhausted && isTRUE(unsettled)
	list(
		rank = ctx$R,
		stage = if (exhausted) run$stage else if (scale) "position-scale search" else .ae_default(run$stage, "reweighting"),
		termination = if (exhausted) "pass budget" else if (scale) "scale search unsettled" else fit$termination,
		iterations = fit$iterations,
		passes = run$passes,
		inner_fits = run$inner_fits,
		budget = run$budget,
		max_iter = max_iter,
		n_near = if (scale) pr$n_near,
		n_unsettled = if (scale) max(.ae_default(pr$n_unsettled, 1L), 1L),
		dcor_reached = !(isTRUE(ctx$dcor_requested) && !isTRUE(ctx$dcor))
	)
}

# the warning for such a fit, of the static fast route's class
.lde_warn_unsettled <- function(un) {
	what <- switch(
		un$termination,
		"pass budget" = paste0(
			"it spent its pass budget (", un$passes, " passes over ", un$inner_fits, " inner fits) in the ", un$stage
		),
		"diverged predictor" = paste0(
			"its ", un$stage, " stage stopped after ", un$iterations, " iteration", if (identical(un$iterations, 1L)) "" else "s",
			" because the cell predictors diverged (the pair quadrature of the dyadic correlation would need a table beyond 2 GB): the positions or factors reproduce the panel"
		),
		"scale edge" = paste0(
			"the objective of its position-scale search keeps falling up to the largest scale searched, ",
			signif(un$range[2L], 3), ": the positions reproduce the panel",
			if (isTRUE(un$separated > 0L)) paste0(", fitting ", un$separated, " observed cell", if (un$separated == 1L) "" else "s", " with probability 1") else ""
		),
		"scale search unsettled" = paste0(
			"its position-scale search did not settle at ", un$n_unsettled, " of the ", un$n_near,
			" scales nearest its minimum within ", un$max_iter, " passes each"
		),
		paste0("its ", un$stage, " stage ", .ae_stop_words(un$termination, un$iterations))
	)
	cli::cli_warn(
		c(
			paste0(
				"The rank-", un$rank, " dynamic fit did not converge: ", what,
				". Its estimates are those at the last iterate", if (identical(un$termination, "scale search unsettled")) ", polished at the best scale found" else if (identical(un$termination, "scale edge")) ", at the largest scale searched" else "", "."
			),
			"i" = if (!isTRUE(un$dcor_reached)) "The search stopped before the dyadic correlation: the fit treats the two cells of a dyad as independent.",
			"i" = if (un$termination %in% c("scale edge", "diverged predictor")) {
				"The objective has no finite optimum at this rank: a lower {.arg R}, or {.code method = \"mcmc\"}, fits it. The record is in {.code fit$eb$unsettled}."
			} else if (identical(un$termination, "pass budget")) {
				paste0("The fit spends at most ", .lde_budget_factor, " times {.arg als_max_iter} passes (", un$budget, " here); a larger {.arg als_max_iter} continues it. The record is in {.code fit$eb$unsettled}.")
			} else if (identical(un$termination, "no improving step")) {
				"A larger {.arg als_max_iter} does not help: a lower {.arg R}, or {.code method = \"mcmc\"}, fits it. The record is in {.code fit$eb$unsettled}."
			} else {
				"A larger {.arg als_max_iter} continues the fit; a lower {.arg R} or {.code method = \"mcmc\"} also fits it. The record is in {.code fit$eb$unsettled}."
			}
		),
		class = "lame_als_unsettled"
	)
	invisible(NULL)
}

# the signal statistics and thresholds that decide whether the persistence and innovation sd of an AR(1) law
# (moving additive effects, moving positions) are reported as estimates, calibrated on truth-known panels
# (normal, Poisson and binary responses; dense and weak signal; truth persistence 0.30, 0.60, 0.95)
# effects: the data share dshare = I / (I + 1 / sd^2) of the information I about the persistence at the
# fit's state (.lde_ab_signal()) against the prior's precision 1 / sd^2; positions: the product signal per
# loading of the fit (.lde_withhold_product()) in units of its weak-product threshold
.lde_ab_signal_threshold <- 0.93
.lde_uv_signal_threshold <- 2

.lde_dynamics_statistic <- c(
	ab = "data share of the information about the persistence (against the prior's precision)",
	uv = "product signal per loading, in units of its weak-product threshold"
)

# what fit$eb$ab_dynamics and fit$eb$uv_dynamics are, by the flag
.lde_dynamics_role <- function(estimated) {
	if (isTRUE(estimated)) {
		"estimates of the persistence and innovation scale of the AR(1) law under the lame() hyperprior: the data carry enough signal to determine them"
	} else {
		"working values of the fast route's search under the lame() hyperprior, not estimates: the data carry too little signal to determine them; use method = \"mcmc\" to estimate them"
	}
}

# the persistence, innovation sd and stationary variance of an AR(1) law (moving additive effects or
# positions) with the signal statistic that decides whether they are estimates (side "ab" or "uv"), its
# threshold and the flag, and for moving positions the search over the stationary variance (its stationary
# variances and objectives)
.lde_dynamics_record <- function(persistence, innovation_sd, stationary_variance, signal, side, search = NULL) {
	threshold <- if (identical(side, "ab")) .lde_ab_signal_threshold else .lde_uv_signal_threshold
	estimated <- isTRUE(is.finite(signal) && signal >= threshold)
	out <- list(
		persistence = persistence,
		innovation_sd = innovation_sd,
		stationary_variance = stationary_variance,
		signal = unname(signal),
		signal_statistic = unname(.lde_dynamics_statistic[side]),
		threshold = threshold,
		estimated = estimated,
		role = .lde_dynamics_role(estimated)
	)
	if (!is.null(search)) out$search <- search
	out
}

# the positions' record once the product signal is known (.lde_withhold_product())
.lde_uv_dynamics_signal <- function(out) {
	rec <- out$eb$uv_dynamics
	if (is.null(rec)) return(out)
	info <- out$eb$information
	signal <- if (is.null(info)) NA_real_ else info[["per_loading"]] / info[["threshold"]]
	out$eb$uv_dynamics <- .lde_dynamics_record(
		rec$persistence, rec$innovation_sd, rec$stationary_variance, signal, "uv", rec$search
	)
	out
}

# the data share of the information about the persistence of the additive paths at the fit's state: the
# observed information by Louis' identity (the expected complete-data information minus the posterior
# variance of the complete-data score; paths independent, innovation variance held) from the posterior
# moments of the paths, against the prior's precision of the persistence
.lde_ab_signal <- function(mom, rho, s2, rho_sd) {
	d <- mom$d; V <- mom$V; C <- mom$C
	Tt <- ncol(d)
	if (Tt < 3L || !all(is.finite(c(d, V, C, rho, s2, rho_sd))) || s2 <= 0 || abs(rho) >= 1) return(NA_real_)
	B <- matrix(0, Tt, Tt)
	B[1L, 1L] <- rho
	for (t in 2:Tt) {
		B[t - 1L, t - 1L] <- B[t - 1L, t - 1L] - rho
		B[t - 1L, t] <- B[t, t - 1L] <- 0.5
	}
	info <- 0
	for (i in seq_len(nrow(d))) {
		# covariances of the path from its marginal variances and lag-one covariances (a Markov chain)
		step <- C[i, ] / V[i, -Tt]
		Sg <- matrix(0, Tt, Tt)
		kk <- seq_len(Tt - 1L)
		for (s in seq_len(Tt)) Sg[s, s:Tt] <- V[i, s] * c(1, cumprod(step[kk[kk >= s]]))
		Sg[lower.tri(Sg)] <- t(Sg)[lower.tri(Sg)]
		mi <- d[i, ]
		e2 <- mi^2 + V[i, ]
		ic <- (1 + rho^2) / (1 - rho^2)^2 + (sum(e2[-Tt]) - e2[1L]) / s2
		BS <- B %*% Sg
		vm <- (2 * sum(BS * t(BS)) + 4 * sum(mi * (B %*% (Sg %*% (B %*% mi))))) / s2^2
		info <- info + ic - vm
	}
	if (!is.finite(info)) return(NA_real_)
	info <- max(info, 0)
	info / (info + 1 / rho_sd^2)
}
