# retirement of factor columns the data do not support (empirical-bayes route)
# a column the data barely inform leaves no settled iteration, so the weakest column is dropped
# and the fit refit at the next rank down, provided the lower rank's variational lower bound is
# at least as high; retired columns are in fit$eb$retirement. a rank whose bound is higher is
# kept: its last iterate is the fit, with a warning (fit$eb$unsettled), unless some reported
# quantity cannot be formed there, when the fit of the next rank down is returned

# the number of factor columns of a fit (0 when it has none)
.ae_fit_rank <- function(fit) {
	if (is.null(fit$U)) return(0L)
	ncol(as.matrix(fit$U))
}

# whether the empirical-bayes iteration `ir` meets its stationarity certificate and,
# when a variational refinement follows, the refinement has converged
.ae_ir_settled <- function(ir, vb_follows) {
	isTRUE(ir$stationarity$pass) && (!vb_follows || isTRUE(ir$fit$eb_mf$record$converged))
}

# strength of every factor column: ||u_k|| ||v_k||, or |l_k| for the undirected eigenmodel
.ae_column_strength <- function(fit, symmetric) {
	if (.ae_fit_rank(fit) == 0L) return(numeric(0))
	if (isTRUE(symmetric) && !is.null(fit$L)) return(abs(as.numeric(fit$L)))
	sqrt(colSums(as.matrix(fit$U)^2) * colSums(as.matrix(fit[["V"]])^2))
}

# columns that carry no product: every cell of u_k v_k' (|l_k| u_k u_k' for the undirected eigenmodel) below
# .ae_zero_product times `unit` on the scale of the linear predictor, read from the largest entries; such a column
# moves no fitted value (an iteration that drives a column to zero stops there with its cells at 1e-5 or below).
# `unit` is the sd of a normal response, whose product is in the units of y, and 1 where the link fixes the scale
.ae_zero_product <- 1e-4
.ae_zero_columns <- function(fit, symmetric, unit = 1) {
	if (.ae_fit_rank(fit) == 0L) return(logical(0))
	mx <- function(M) apply(abs(as.matrix(M)), 2L, max)
	mag <- if (isTRUE(symmetric) && !is.null(fit$L)) abs(as.numeric(fit$L)) * mx(fit$U)^2 else mx(fit$U) * mx(fit[["V"]])
	is.finite(mag) & mag < .ae_zero_product * unit
}
# start of a lower-rank run: the columns of a start that stay
.ae_init_keep <- function(init, keep) {
	if (is.null(init)) return(NULL)
	# no column left means the cold start, whose rank-0 fit has no factor matrices
	if (!length(keep)) return(NULL)
	for (nm in c("U", "V")) {
		if (!is.null(init[[nm]])) init[[nm]] <- as.matrix(init[[nm]])[, keep, drop = FALSE]
	}
	if (!is.null(init$L)) init$L <- init$L[keep]
	init
}

# what stopped the iteration, in words, for the record of a retirement
.ae_ir_stop <- function(ir) {
	if (!isTRUE(ir$stationarity$pass)) {
		return(list(stage = "posterior mode", termination = ir$stationarity$termination %||% "not converged"))
	}
	rec <- ir$fit$eb_mf$record
	list(stage = "variational refinement", termination = rec$termination %||% "not converged")
}

# default iteration budget of ame_als() and lame_als() (their `max_iter`)
.ae_retire_min_iter <- 200L

# variational lower bound of an iteration, NA when it has none (its variational stage did not
# produce one)
.ae_ir_elbo <- function(ir) {
	elbo <- ir$fit$eb_mf$record$elbo
	if (is.null(elbo)) NA_real_ else elbo
}

# run the empirical-bayes iteration at rank R and retire columns until it settles. an unsettled
# rank keeps its columns when its lower bound is finite and above that of the next rank down, or
# the next rank down did not settle and has no bound to compare with (a rank is never retired
# against a missing bound), and `formed` can form everything the fit reports at its last iterate: that iteration is
# returned with the record `unsettled`. when `formed` cannot (it returns NULL, or the reason as a
# string, such as "bootstrap" for a bootstrap the call asks for), the rank is
# retired as one that did not converge and the fit of the next rank down, already computed,
# continues the loop. an iteration that only ran out of a budget below the default is refused,
# not retired
.ae_retire_columns <- function(run, init, R, symmetric, vb_follows, max_iter = .ae_retire_min_iter, formed = identity, unit = 1) {
	ir <- run(init, R)
	if (!vb_follows || R == 0L) return(ir)
	budget_ok <- isTRUE(max_iter >= .ae_retire_min_iter)
	steps <- list()
	Rr <- R
	keep_init <- init
	# a settled iteration whose columns carry no product (.ae_zero_columns) is not the fit of its rank: the
	# iteration holds such a column at zero with its scale where it stood, so the estimates would carry a
	# factor variance that no column supports, at a point that depends on the path taken. the next rank
	# down is fitted, one rank at a time, so a fit that keeps k columns is the rank-k fit and k is the
	# highest rank up to the one asked for whose own fit holds all its columns. (the number of columns left is
	# not that rank: an iteration at a rank above what the data support can lose every column. a binary
	# network of 25 actors with a clear rank-2 product kept 2 columns at rank 2 and none at ranks 3 to 5,
	# and a fit that went to the number left returned no factors where rank 2 was asked for less.)
	drop_empty <- function() {
		while (Rr > 0L && .ae_ir_settled(ir, vb_follows)) {
			zero <- .ae_zero_columns(ir$fit, symmetric, unit)
			if (length(zero) != Rr || !any(zero)) break
			strength <- .ae_column_strength(ir$fit, symmetric)
			steps[[length(steps) + 1L]] <<- list(
				rank = Rr,
				column = which(zero),
				strength = strength[zero],
				share = 0,
				strengths = strength,
				stage = "variational refinement",
				termination = ir$fit$eb_mf$record$termination %||% "converged",
				iterations = .ae_ir_stop_iterations(ir, "variational refinement"),
				to = Rr - 1L,
				reason = "no product"
			)
			# start values given by the caller keep their strongest columns
			keep <- if (length(strength) == Rr && all(is.finite(strength))) {
				sort(order(strength, decreasing = TRUE)[seq_len(Rr - 1L)])
			} else seq_len(Rr - 1L)
			keep_init <<- .ae_init_keep(keep_init, keep)
			Rr <<- Rr - 1L
			ir <<- run(keep_init, Rr)
		}
		invisible()
	}
	drop_empty()
	while (!.ae_ir_settled(ir, vb_follows) && Rr > 0L) {
		strength <- .ae_column_strength(ir$fit, symmetric)
		if (length(strength) != Rr || !all(is.finite(strength))) break
		weakest <- which.min(strength)
		stop_now <- .ae_ir_stop(ir)
		if (!budget_ok && identical(stop_now$termination, "iteration limit")) break
		keep <- setdiff(seq_len(Rr), weakest)
		lower_init <- .ae_init_keep(keep_init, keep)
		lower <- run(lower_init, Rr - 1L)
		elbo_r <- .ae_ir_elbo(ir); elbo_lower <- .ae_ir_elbo(lower)
		reason <- "lower bound"
		# a lower rank without a bound is preferred only if it settled
		above <- if (is.finite(elbo_lower)) elbo_r > elbo_lower else !.ae_ir_settled(lower, vb_follows)
		if (is.finite(elbo_r) && above) {
			done <- formed(ir)
			if (is.list(done)) {
				ir <- done
				ir$unsettled <- c(
					list(rank = Rr, iterations = .ae_ir_stop_iterations(ir, stop_now$stage)),
					stop_now,
					list(elbo = elbo_r, elbo_lower = elbo_lower)
				)
				break
			}
			reason <- if (is.character(done)) done else "not formed"
		}
		steps[[length(steps) + 1L]] <- list(
			rank = Rr,
			column = weakest,
			strength = strength[weakest],
			share = strength[weakest] / max(strength),
			strengths = strength,
			stage = stop_now$stage,
			termination = stop_now$termination,
			iterations = .ae_ir_stop_iterations(ir, stop_now$stage),
			reason = reason
		)
		keep_init <- lower_init
		Rr <- Rr - 1L
		ir <- lower
		drop_empty()
	}
	if (length(steps)) {
		ir$retirement <- list(
			requested_rank = R,
			effective_rank = Rr,
			steps = steps,
			settled = .ae_ir_settled(ir, vb_follows)
		)
	}
	ir
}

# iterations of the stage that stopped (reweighting steps of the mode, or variational iterations)
.ae_ir_stop_iterations <- function(ir, stage) {
	n <- if (identical(stage, "posterior mode")) ir$irls_iters else ir$fit$eb_mf$record$iterations
	if (is.null(n)) NA_integer_ else as.integer(n)
}

# what stopped a stage, in words
.ae_stop_words <- function(termination, iterations) {
	it <- if (isTRUE(is.finite(iterations))) paste0(" after ", iterations, " iteration", if (iterations == 1L) "" else "s") else ""
	switch(
		termination,
		"iteration limit" = paste0("reached its iteration limit", it),
		"no improving step" = ,
		"no improving conditional step" = paste0("found no step that improves its objective", it),
		"stalled" = paste0("stopped moving towards a solution", it),
		paste0("stopped (", termination, ")", it)
	)
}

# whether every quantity a fit reports is formed and finite: coefficients, standard errors,
# covariance, intervals, positions, fitted values, predictions and a simulated network
# (missing cells, such as a diagonal or an actor without ties, stay missing)
.ae_fit_formed <- function(out) {
	if (!is.list(out) || !inherits(out, "ame_als")) return(FALSE)
	num <- function(x) as.numeric(unlist(x, use.names = FALSE))
	all_finite <- function(x) { v <- num(x); length(v) > 0L && all(is.finite(v)) }
	no_bad <- function(x) { v <- num(x); !any(is.nan(v) | is.infinite(v)) }
	eb <- out$eb
	if (is.null(eb$vcov) || !is.null(eb$vcov_singular) || !all_finite(eb$vcov) || !all_finite(eb$se)) return(FALSE)
	ez <- num(out$EZ)
	if (!any(is.finite(ez)) || !no_bad(ez)) return(FALSE)
	# an observed cell with a finite predictor has a finite value (a list of periods is checked as a whole)
	y <- num(out$Y)
	cell <- if (length(y) == length(ez)) is.finite(ez) & !is.na(y) else is.finite(ez)
	cells_ok <- function(x) {
		v <- num(x)
		if (length(v) != length(ez)) return(any(is.finite(v)) && no_bad(v))
		no_bad(v) && all(is.finite(v[cell]))
	}
	for (nm in c("U", "V", "L", "UVPM", "ULUPM", "a", "b")) if (!no_bad(out[[nm]])) return(FALSE)
	# a method that refuses by design (class lame_als_prediction) refuses for a settled fit too
	can <- function(expr) tryCatch(isTRUE(expr), lame_als_prediction = function(e) TRUE, error = .lame_halt_through(function(e) FALSE))
	# the fitted values in both their forms: the mean of a count over the posterior of its predictor overflows
	# where the variance of the effects has run away, with the value at the estimates still finite
	ok <- can(all_finite(stats::coef(out))) && can(all_finite(stats::vcov(out))) &&
		can(all_finite(stats::confint(out))) && cells_ok(out$YPM) && can(cells_ok(stats::fitted(out))) &&
		can(cells_ok(stats::fitted(out, plug_in = FALSE))) &&
		can(cells_ok(stats::predict(out))) && can(cells_ok(stats::simulate(out, nsim = 1L, seed = 1L)$Y))
	ok
}

# the sentences that describe a retirement: the rule of the lower bound, or a rank whose
# estimates could not be formed after it did not converge
.ae_retirement_text <- function(ret, family) {
	req <- ret$requested_rank
	eff <- ret$effective_rank
	none <- if (eff == 0L) " (no latent factors)" else ""
	# a fit of a build before 1.4.5 kept the estimates of the rank it stopped at and dropped its columns without
	# product from the report only (steps with refit = FALSE; `fitted_rank` is that rank)
	fr <- ret$fitted_rank %||% eff
	kept_estimates <- function(st) identical(st$reason, "no product") && identical(st$refit, FALSE)
	unformed <- Filter(function(st) isTRUE(st$reason %in% c("not formed", "bootstrap")), ret$steps)
	zero <- Filter(function(st) identical(st$reason, "no product"), ret$steps)
	zero_why <- vapply(zero, function(st) {
		k <- length(st$column)
		# the rank fitted next: one down (`to`); a fit of a build before 1.4.5 went to the number of columns left
		left <- st$to %||% (st$rank - k)
		paste0(
			"At rank ", st$rank, ", ", if (k == 1L) "one factor column" else paste(k, "factor columns"),
			" retained no product (every cell below ", format(.ae_zero_product),
			if (identical(family, "normal")) " standard deviations of the response" else " on the scale of the linear predictor", ")",
			if (kept_estimates(st)) paste0(
				" and ", if (k == 1L) "is" else "are", " dropped from the report; the estimates and standard errors are those of the rank-",
				st$rank, " fit, with no refit at a lower rank."
			) else paste0(", so rank ", left, " was fitted", if (left == 0L) " (no latent factors)" else "", ".")
		)
	}, character(1))
	refits <- Filter(function(st) !kept_estimates(st), ret$steps)
	if (!length(refits)) {
		return(list(
			head = paste0(
				"Rank ", req, " was requested; ", if (req - eff == 1L) "one" else req - eff, " of its factor columns",
				" retained no product, so the fit reports rank ", eff, none, "."
			),
			why = zero_why,
			more = FALSE
		))
	}
	if (!length(unformed)) {
		return(list(
			head = paste0(
				"Rank ", req, " was requested; the data support ", eff, ". ",
				cli::pluralize("{req - eff} factor column{?s} not supported by the data {?was/were} retired"),
				", and the fit is the rank-", fr, " fit", if (fr == eff) none else paste0(" reported at rank ", eff), "."
			),
			why = zero_why,
			more = FALSE
		))
	}
	why <- vapply(unformed, function(st) {
		paste0(
			"Rank ", st$rank, " did not converge: its ", st$stage, " ",
			.ae_stop_words(st$termination, st$iterations),
			if (identical(st$reason, "bootstrap")) ", and the bootstrap asked for is not formed at an iterate that has not settled." else
				", and its estimates could not all be formed at the last iterate."
		)
	}, character(1))
	list(
		head = paste0("Rank ", req, " was requested; the fit is the rank-", fr, " fit", if (fr == eff) none else paste0(" reported at rank ", eff), "."),
		why = c(zero_why, why),
		more = any(vapply(unformed, function(st) identical(st$termination, "iteration limit"), logical(1)))
	)
}

# the statement of a fit that kept fewer multiplicative dimensions than were requested: how many were
# requested and kept, why, and for a binary fit that a weaker product may remain (the fast route keeps a
# binary product only from some strength; normal and count fits keep weak products)
.ae_retirement_statement <- function(ret, family) {
	tx <- .ae_retirement_text(ret, family)
	req <- ret$requested_rank
	eff <- ret$effective_rank
	why <- sub("^Rank [0-9]+ was requested; ", "", tx$head)
	why <- paste0(toupper(substring(why, 1L, 1L)), substring(why, 2L))
	list(
		head = paste0("Rank ", req, " was requested; the fit kept ", eff, " multiplicative dimension", if (eff == 1L) "" else "s", "."),
		why = c(why, tx$why),
		binary = if (identical(family, "binary")) paste(
			"A multiplicative structure too weak for the fast route to resolve may remain; the standard errors do not account for it.",
			"method = \"mcmc\" resolves weaker structure."
		),
		more = tx$more
	)
}

# message for a fit with retired columns (print and summary repeat its statement): information on the
# fit returned, the rank it reports, not a doubt about it (R10)
.ae_inform_retirement <- function(ret, family) {
	if (is.null(ret)) return(invisible(NULL))
	st <- .ae_retirement_statement(ret, family)
	esc <- function(x) gsub("}", "}}", gsub("{", "{{", x, fixed = TRUE), fixed = TRUE)
	cli::cli_inform(
		c(
			esc(st$head),
			stats::setNames(esc(st$why), rep("i", length(st$why))),
			if (!is.null(st$binary)) c("!" = esc(st$binary)),
			if (st$more) c("i" = "A larger {.arg max_iter} continues the fit at the rank asked for."),
			" " = "{.code fit$R} is the rank of the fit and {.code fit$R_requested} the rank asked for; the record is in {.code fit$eb$retirement}."
		),
		class = "lame_als_retirement"
	)
	invisible(NULL)
}

# the lines the print and summary methods show for a retirement
.ae_print_retirement <- function(ret, family) {
	if (is.null(ret)) return(invisible(NULL))
	st <- .ae_retirement_statement(ret, family)
	cli::cli_alert_warning(paste(c(st$head, st$why, st$binary), collapse = " "))
	invisible(NULL)
}

# observed cells of a binary fit that its predictor fits with probability exactly 1 of the observed value
# (in double precision) while its predictor without the latent product does not: there the factors
# separate the ties and the objective has no finite maximiser at that rank. 0 without a product
.ae_separated_cells <- function(out, link) {
	if (is.null(out$UVPM) || !length(out$UVPM)) return(0L)
	cdf <- if (identical(link, "logit")) stats::plogis else stats::pnorm
	as_list <- function(x) {
		if (is.list(x)) return(x)
		if (length(dim(x)) == 3L) return(lapply(seq_len(dim(x)[3L]), function(t) x[, , t]))
		list(x)
	}
	Y <- as_list(out$Y); EZ <- as_list(out$EZ)
	if (length(Y) != length(EZ)) return(0L)
	n <- 0L
	for (t in seq_along(Y)) {
		y <- Y[[t]]
		z <- EZ[[t]]
		if (!is.null(rownames(y)) && !is.null(rownames(z))) z <- z[rownames(y), colnames(y), drop = FALSE]
		# a dynamic fit holds one product per period
		uv <- if (length(dim(out$UVPM)) == 3L) out$UVPM[, , t] else out$UVPM
		if (!is.null(rownames(y)) && !is.null(rownames(uv))) uv <- uv[rownames(y), colnames(y), drop = FALSE]
		if (!identical(dim(z), dim(y)) || !identical(dim(uv), dim(y))) return(0L)
		s <- ifelse(y == 1, 1, -1)
		ok <- !is.na(y) & is.finite(z)
		n <- n + sum(ok & cdf(s * z) == 1 & cdf(s * (z - uv)) < 1)
	}
	n
}

# the sentence for a fit returned at a rank whose iteration did not settle (fit$eb$unsettled)
.ae_unsettled_text <- function(un) {
	if (isTRUE(un$separated > 0L)) {
		return(paste0(
			"The rank-", un$rank, " fit did not converge: its latent factors separate ties from non-ties, fitting ", un$separated,
			" observed cell", if (un$separated == 1L) "" else "s", " with probability 1 that the rest of the predictor does not,",
			" so its objective has no finite optimum at this rank. Its estimates are those at the last iterate."
		))
	}
	paste0(
		"The rank-", un$rank, " fit did not converge: its ", un$stage, " ",
		.ae_stop_words(un$termination, un$iterations),
		". Its estimates are those at the last iterate."
	)
}

# warning for such a fit, given once when it is made
.ae_warn_unsettled <- function(un, log_marginal_missing) {
	cli::cli_warn(
		c(
			.ae_unsettled_text(un),
			"i" = paste0(
				if (identical(un$lower, "none")) {
					if (un$rank == 0L) "A fit without latent factors has no lower rank to return in its place" else
						paste0("No lower rank settled in place of rank ", un$rank)
				} else if (isTRUE(is.finite(un$elbo_lower))) {
					paste0("Rank ", un$rank, " has a higher variational lower bound than rank ", un$rank - 1L)
				} else {
					paste0("Rank ", un$rank - 1L, " has no variational lower bound to compare with")
				},
				if (identical(un$lower, "none")) ", so its last iterate is returned" else paste0(", so the rank-", un$rank, " fit is returned"),
				if (log_marginal_missing) "; the Laplace marginal likelihood {.code fit$eb$log_marginal}, defined at a settled mode, is NA." else "."
			),
			"i" = if (isTRUE(un$separated > 0L)) {
				"A lower rank, or the sampler ({.fn ame} / {.fn lame}), fits it; the record is in {.code fit$eb$unsettled}."
			} else paste0(
				if (identical(un$termination, "iteration limit")) "A larger {.arg max_iter} continues the fit; the record is in " else "The record is in ",
				"{.code fit$eb$unsettled}."
			)
		),
		class = "lame_als_unsettled"
	)
	invisible(NULL)
}

# the line the print and summary methods show for it
.ae_print_unsettled <- function(un) {
	if (is.null(un)) return(invisible(NULL))
	more <- if (identical(un$termination, "iteration limit")) "A larger max_iter continues the fit."
	cli::cli_alert_warning(paste(c(.ae_unsettled_text(un), more), collapse = " "))
	invisible(NULL)
}

# an unsettled fit stores as missing what is defined only at a settled mode: the Laplace
# evidence at the mode (the rank criterion), which a normal fit also reads at the settled
# noise variance of its variational stage
.ae_mark_unsettled <- function(out, un, family) {
	out$converged <- FALSE
	out$eb$unsettled <- un
	at_mode <- identical(un$stage, "posterior mode") || identical(family, "normal")
	if (at_mode) {
		out$eb$log_marginal <- NA_real_
		if (is.list(out$eb$laplace)) out$eb$laplace[] <- lapply(out$eb$laplace, function(x) if (is.numeric(x)) NA_real_ else x)
		if (!is.null(out$eb$variational$mode_log_marginal)) out$eb$variational$mode_log_marginal <- NA_real_
	}
	out
}
