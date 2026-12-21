# split each step's failure count into numerical failures and prior-bound rejections
.lame_sampler_health <- function(counts, uv_bounds = 0L, g_bounds = 0L) {
	total <- unlist(counts, use.names = TRUE)
	bounds <- setNames(numeric(length(total)), names(total))
	if ('UV' %in% names(bounds)) bounds['UV'] <- uv_bounds
	if ('G' %in% names(bounds)) bounds['G'] <- g_bounds
	if (any(
		!is.finite(total) | total < 0 | !is.finite(bounds) |
			bounds < 0 | bounds > total
	)) {
		stop('Invalid sampler failure and prior-bound counts.', call. = FALSE)
	}
	data.frame(
		step = names(total),
		numerical_failures = unname(total - bounds),
		prior_bound_rejections = unname(bounds),
		stringsAsFactors = FALSE
	)
}

# abort when a conditional failed numerically: it kept its state, so the chain is not a posterior draw.
# prior-bound rejections are Metropolis rejections, counted in fit$sampler_health (see .lame_bound_share_line)
.lame_report_sampler_health <- function(health, total_iters) {
	bad <- health$numerical_failures > 0
	if (any(bad)) {
		labels <- paste0(health$step[bad], ' (', health$numerical_failures[bad], ')')
		.lame_abort(
			c(
				'The sampler failed numerically in {.val {labels}} of {total_iters} sweeps.',
				'i' = 'A conditional update that fails keeps its previous state, so the chain is not a draw from the posterior and no fit is returned. The failure counts are in the {.code health} field of the condition.'
			),
			class = 'lame_sampler_failure',
			health = health
		)
	}
	invisible(health)
}

# share of sweeps in which a latent proposal fell outside the prior box (|u| <= uv_max_abs, |G| <= G_max),
# as a plain statement; NULL below one percent of the sweeps
.lame_bound_share_line <- function(x, min_share = 0.01) {
	h <- x[['sampler_health']]; it <- x[['sampler_health_iterations']]
	if (!is.data.frame(h) || !is.numeric(it) || length(it) != 1L || !is.finite(it) || it <= 0) return(NULL)
	share <- setNames(h$prior_bound_rejections / it, h$step)
	share <- share[intersect(names(share), c('UV', 'G'))]
	share <- share[is.finite(share) & share >= min_share]
	if (!length(share)) return(NULL)
	box <- c(
		UV = 'the positions fell outside the prior box |u| <= prior$uv_max_abs', G = 'the interaction matrix fell outside the prior box |G| <= prior$G_max'
	)
	paste0(
		'A conditional proposal for ',
		paste0(box[names(share)], ' on ', round(100 * share), '% of sweeps', collapse = ', and for '),
		'; that conditional kept its state, as a Metropolis rejection does.'
	)
}

.lame_pool_sampler_diagnostics <- function(combined, chains) {
	move_fields <- c('uv_split_move', 'ordinal_scale_move', 'binary_scale_move')
	fields <- c('sampler_health', 'sampler_health_iterations', 'tryErrorChecks', move_fields)
	records <- lapply(chains, function(f) {
		setNames(lapply(fields, function(nm) f[[nm]]), fields)
	})
	combined$sampler_diagnostics_by_chain <- records
	# the counts of a move add up over the chains that made it (each chain's own stay in the records)
	for (nm in move_fields) {
		xs <- Filter(Negate(is.null), lapply(chains, `[[`, nm))
		combined[[nm]] <- if (length(xs)) Reduce(`+`, xs)
	}
	hs <- lapply(chains, `[[`, 'sampler_health')
	complete <- all(vapply(hs, is.data.frame, logical(1)))
	combined['sampler_health'] <- list(NULL) # exact name, no partial match
	if (complete) {
		steps <- hs[[1L]]$step
		complete <- all(vapply(hs, function(h) setequal(h$step, steps), logical(1)))
		if (complete) {
			total <- hs[[1L]]
			for (nm in c('numerical_failures', 'prior_bound_rejections'))
				total[[nm]] <- Reduce(`+`, lapply(hs, function(h) h[[nm]][match(steps, h$step)]))
			combined$sampler_health <- total
		}
	}
	counts <- lapply(chains, `[[`, 'tryErrorChecks')
	named <- !any(vapply(counts, is.null, logical(1))) &&
		all(vapply(counts, function(x) setequal(names(x), names(counts[[1L]])), logical(1)))
	combined$tryErrorChecks <- if (named) {
		keys <- names(counts[[1L]])
		setNames(lapply(keys, function(nm) sum(vapply(counts, function(x) x[[nm]], numeric(1)))), keys)
	} else NULL
	combined$mh_counters <- combined$tryErrorChecks
	iterations <- lapply(chains, `[[`, 'sampler_health_iterations')
	known <- all(vapply(iterations, function(x) is.numeric(x) && length(x) == 1L && is.finite(x) && x > 0, logical(1)))
	combined$sampler_health_iterations <- if (known) sum(unlist(iterations)) else NULL
	combined$refusal_share <- if (known && named && all(c('UV', 'G') %in% names(combined$tryErrorChecks))) {
		unlist(combined$tryErrorChecks[c('UV', 'G')]) / combined$sampler_health_iterations
	} else NULL
	combined
}

# quasi-separation check for binary probit fits: a fitted predictor beyond |8| (pnorm(-8) < 1e-15)
# is a probability the data cannot tell from 0 or 1, so its size comes from the prior, unless the
# covariates put it there through slopes the other dyads determine (.lame_pinned_slopes).
# warn when the dyads that remain are a sizeable share of the observed ones
.lame_separation_check <- function(fit, eta_max = 8, share_max = 0.05) {
	if (!identical(fit[['family', exact = TRUE]], 'binary')) return(invisible(NA_real_))
	EZ <- tryCatch(reconstruct_EZ(fit), error = .lame_halt_through(function(e) {
		cli::cli_warn(
			c(
				'The separation check was not run: the fitted linear predictor could not be formed.',
				'x' = '{conditionMessage(e)}'
			),
			class = 'lame_separation_unchecked'
		)
		NULL
	}))
	if (is.null(EZ)) return(invisible(NA_real_))
	Y <- fit[['Y', exact = TRUE]]
	if (is.list(EZ)) {
		# lame stores one matrix per period, holding only that period's actors
		# when the actor set changes; Y is the cube over all actors
		Xlist <- fit[['Xlist', exact = TRUE]]
		parts <- lapply(seq_along(EZ), function(t) {
			y <- if (length(dim(Y)) == 3L && dim(Y)[3L] == length(EZ)) Y[, , t] else NULL
			keep <- .lame_observed_cells(EZ[[t]], y)
			x <- if (is.list(Xlist) && length(Xlist) == length(EZ)) Xlist[[t]] else NULL
			list(eta = EZ[[t]][keep], x = .lame_design_rows(x, EZ[[t]], keep))
		})
	} else {
		if (length(dim(EZ)) == 3L) EZ <- matrix(EZ, nrow = dim(EZ)[1L])
		keep <- .lame_observed_cells(EZ, if (is.matrix(Y)) Y else NULL)
		parts <- list(list(eta = EZ[keep], x = .lame_design_rows(fit[['X', exact = TRUE]], EZ, keep)))
	}
	eta <- unlist(lapply(parts, `[[`, 'eta'), use.names = FALSE)
	# without a design or coefficient draws nothing is taken off the predictor
	pinned <- tryCatch(.lame_pinned_part(fit, parts), error = .lame_halt_through(function(e) NULL))
	if (length(pinned) != length(eta)) pinned <- numeric(length(eta))
	ok <- is.finite(eta)
	if (!any(ok)) return(invisible(NA_real_))
	beyond <- abs(eta[ok]) > eta_max
	share <- mean(beyond & abs(eta[ok] - pinned[ok]) > eta_max)
	if (share >= share_max) {
		R_fit <- max(
			c(
				fit[['R', exact = TRUE]],
				fit[['R_row', exact = TRUE]],
				fit[['R_col', exact = TRUE]],
				0
			),
			na.rm = TRUE
		)
		pct <- sprintf('%.0f%%', 100 * share)
		hint <- if (R_fit > 0) {
			'The multiplicative term of rank {R_fit} reproduces those ties; a smaller {.arg R} (down to {.code R = 0} when few ties change over time) reproduces them without saturating.'
		} else {
			'A covariate, actor or block whose ties are all present or all absent separates the fit; check for one.'
		}
		cli::cli_warn(
			c(
				if (share < mean(beyond)) {
					'The fit has separated: on {pct} of the observed dyads the fitted linear predictor exceeds {eta_max} in absolute value beyond what the covariates account for.'
				} else {
					'The fit has separated: the fitted linear predictor exceeds {eta_max} in absolute value on {pct} of the observed dyads.'
				},
				'i' = 'Those probabilities are numerically 0 or 1, so the data do not fix the size of the predictor on them: its posterior is its prior. The signs and the fitted probabilities are determined by the data; the size of the coefficients, effects and positions behind them is not.',
				'i' = hint
			),
			class = 'lame_separation'
		)
	}
	invisible(share)
}

# the separation warning of ame() on a binary network: the directions of the coefficients that the data do
# not bound (.ae_coef_separation, the criterion of the fast route) over the intercept, the Xdyad slices and
# the sender and receiver covariates. a direction on one dyadic covariate states the sd of its prior
.ame_separation_warn <- function(Y, Xdyad, Xrow, Xcol, intercept, mode, symmetric, g, prior) {
	if (!is.matrix(Y)) return(invisible(NULL))
	nr <- nrow(Y); nc <- ncol(Y)
	Xrow0 <- Xrow; Xcol0 <- Xcol
	if (!is.null(Xdyad) && length(dim(Xdyad)) == 2L) Xdyad <- array(Xdyad, c(dim(Xdyad), 1L))
	if (!is.null(Xdyad) && !(is.numeric(Xdyad) && identical(dim(Xdyad)[1:2], c(nr, nc)))) Xdyad <- NULL
	node <- function(W, n) {
		if (is.null(W) || !is.numeric(W)) return(NULL)
		W <- as.matrix(W)
		if (nrow(W) != n || !ncol(W)) return(NULL)
		W
	}
	Xrow <- node(Xrow, nr)
	Xcol <- if (isTRUE(symmetric)) NULL else node(Xcol, nc)
	pd <- if (is.null(Xdyad)) 0L else dim(Xdyad)[3L]
	nm_d <- if (pd) dimnames(Xdyad)[[3L]] %||% as.character(seq_len(pd)) else character(0)
	stem <- function(W, sfx) if (is.null(W)) character(0) else paste0(colnames(W) %||% seq_len(ncol(W)), sfx)
	nms <- c("intercept", nm_d, stem(Xrow, if (isTRUE(symmetric)) "_node" else "_row"), stem(Xcol, "_col"))
	des <- .ae_sep_design(1 * (Y > 0), if (pd) Xdyad, Xrow, Xcol, symmetric, nms)
	D <- des$D
	if (!isTRUE(intercept)) D <- D[, -1L, drop = FALSE]
	rec <- .ae_coef_separation(D, des$y)
	if (!isTRUE(rec$separated)) return(invisible(rec))
	for (v in rec$directions) {
		cov_nm <- setdiff(names(v), "intercept")
		k <- match(cov_nm, nm_d)
		if (length(cov_nm) == 1L && !is.na(k)) {
			xk <- Xdyad[, , k]
			ok <- !is.na(Y) & !is.na(xk)
			x1 <- xk[ok & Y > 0]
			x0 <- xk[ok & !(Y > 0)]
			above <- v[[cov_nm]] > 0
			strict <- length(x1) && length(x0) && (if (above) min(x1) > max(x0) else max(x1) < min(x0))
			dir_word <- paste0(if (strict) "" else "at or ", if (above) "above" else "below")
			sep_sd <- .ame_separation_prior_sd(Y, Xdyad, Xrow0, Xcol0, intercept, mode, g, prior, k)
			sd_txt <- if (is.finite(sep_sd)) paste0(", a normal with sd ", signif(sep_sd, 2L), ",") else ""
			cli::cli_warn(c(
				"{.arg Xdyad} covariate {.val {cov_nm}} separates the ties from the non-ties: every tie lies {dir_word} every non-tie on it.",
				"i" = "The likelihood increases with its coefficient without a bound, so the data do not determine it: its posterior is its prior{sd_txt} carried out to where the dyads nearest the boundary are classified. Read its sign and the fitted probabilities, not its size.",
				"i" = "The sampler draws the scale of the coefficients and additive effects exactly ({.code prior$binary_scale_move}), so the posterior does not depend on the number of sweeps."
			), class = "lame_separation")
		} else {
			many <- length(cov_nm) > 1L
			with_int <- if ("intercept" %in% names(v)) " (with the intercept)" else ""
			cli::cli_warn(c(
				"{if (many) 'Covariates' else 'Covariate'} {.val {cov_nm}} {if (many) 'separate' else 'separates'} the ties from the non-ties: along {if (many) 'a combination of their coefficients' else 'its coefficient'}{with_int} no observed cell bounds the likelihood.",
				"i" = "The likelihood increases along it without a bound, so the data do not determine it: its posterior there is its prior, carried out to where the dyads nearest the boundary are classified. Read the signs and the fitted probabilities, not the sizes.",
				"i" = "The sampler draws the scale of the coefficients and additive effects exactly ({.code prior$binary_scale_move}), so the posterior does not depend on the number of sweeps."
			), class = "lame_separation")
		}
	}
	invisible(rec)
}

# prior sd of the Xdyad coefficients `k` in ame() (Zellner g-prior when unipartite, N(0, g s20) when
# bipartite), for the separation message; NA when the design cannot be formed
.ame_separation_prior_sd <- function(Y, Xdyad, Xrow, Xcol, intercept, mode, g, prior, k) {
	tryCatch({
		bip <- identical(mode, 'bipartite')
		g_def <- length(g) == 1L && is.na(g)
		g_eff <- if (g_def) {
			if (bip) as.numeric(nrow(Y)) * ncol(Y) else sum(!is.na(Y))
		} else g[1L]
		if (bip) {
			# default bipartite g of a slope per unit of its covariate, as in ame_bipartite()
			ms <- vapply(k, function(j) {
				x <- if (length(dim(Xdyad)) == 3L) Xdyad[, , j] else Xdyad
				m <- mean(x[!is.na(Y)]^2, na.rm = TRUE)
				if (g_def && is.finite(m) && m > 0) m else 1
			}, numeric(1))
			return(sqrt(g_eff / ms * (prior[['s20']] %||% 1)))
		}
		n <- nrow(Y)
		X <- precomputeX(design_array(Xrow, Xcol, Xdyad, intercept, n, warn = FALSE, Y = Y))
		# the cross product of the cells that hold an outcome, as in the fit (.lame_prior_cross)
		XX <- .lame_prior_cross(attributes(X)$mX, .lame_cells_without_outcome(Y), attributes(X)$XX)
		V0 <- solve(.beta_prior_precision(XX, attributes(X)$mX, g_eff))
		unname(sqrt(diag(V0))[dim(X)[3L] - dim(Xdyad)[3L] + k])
	}, error = .lame_halt_through(function(e) rep(NA_real_, length(k))))
}

# the cells of the observed matrix y on the fitted matrix e: by name when both name their actors
# (e's actors among y's), by position when one is unnamed and the dimensions are equal, else refused
.lame_match_cells <- function(y, e) {
	if (is.null(y)) return(y)
	named <- !is.null(rownames(e)) && !is.null(colnames(e)) && !is.null(rownames(y)) && !is.null(colnames(y))
	if (named && all(rownames(e) %in% rownames(y)) && all(colnames(e) %in% colnames(y))) {
		return(y[rownames(e), colnames(e), drop = FALSE])
	}
	if (!named && identical(dim(y), dim(e))) return(y)
	.lame_abort(
		c(
			"The observed network does not match the fitted one.",
			"x" = if (named) "The fitted actors are not all among the observed ones." else
				"One of them does not name its actors, and their dimensions differ."
		),
		class = "lame_bad_argument"
	)
}

# observed cells of y on the fitted matrix e, matching actors by name when
# e covers only some of y's actors
.lame_observed_cells <- function(e, y) {
	y <- .lame_match_cells(y, e)
	if (!is.null(y) && identical(dim(y), dim(e))) return(!is.na(y))
	if (nrow(e) == ncol(e)) row(e) != col(e) else matrix(TRUE, nrow(e), ncol(e))
}

# rows of the design array X on the cells `keep` of the fitted matrix e, one column per slice;
# NULL when X is not a design for e
.lame_design_rows <- function(X, e, keep) {
	if (length(dim(X)) != 3L || !identical(dim(X)[1:2], dim(e))) return(NULL)
	named <- !is.null(rownames(X)) && !is.null(rownames(e)) && !is.null(colnames(X)) && !is.null(colnames(e))
	if (named && !(identical(rownames(X), rownames(e)) && identical(colnames(X), colnames(e)))) return(NULL)
	p <- dim(X)[3L]
	matrix(X[rep(keep, p)], ncol = p, dimnames = list(NULL, dimnames(X)[[3L]]))
}

# covariate part of the predictor that the ties determine, on the dyads of `parts` (a list of
# list(eta, x), one per period, or one in all): static coefficients are judged on every period
# together, dynamic ones period by period. NULL when the fit carries no design or coefficient draws
.lame_pinned_part <- function(fit, parts) {
	B <- fit[['BETA', exact = TRUE]]
	if (is.null(B) || any(vapply(parts, function(p) is.null(p$x), logical(1)))) return(NULL)
	sym <- isTRUE(fit[['symmetric', exact = TRUE]])
	if (length(dim(B)) == 3L) {
		if (dim(B)[3L] != length(parts)) return(NULL)
		bm <- apply(B, c(2L, 3L), mean)
		out <- lapply(seq_along(parts), function(t) {
			b <- .beta_on_design(stats::setNames(bm[, t], dimnames(B)[[2L]]), colnames(parts[[t]]$x))
			if (length(b) != ncol(parts[[t]]$x)) return(NULL)
			.lame_pinned_slopes(parts[[t]]$eta, parts[[t]]$x, b, sym)
		})
		if (any(vapply(out, is.null, logical(1)))) return(NULL)
		return(unlist(out, use.names = FALSE))
	}
	x <- do.call(rbind, lapply(parts, `[[`, 'x'))
	b <- .beta_on_design(colMeans(B), colnames(x))
	if (length(b) != ncol(x)) return(NULL)
	.lame_pinned_slopes(unlist(lapply(parts, `[[`, 'eta'), use.names = FALSE), x, b, sym)
}

# slopes times covariates on each dyad, centred at the information-weighted mean of the covariates,
# where the ties determine that product to within `sd_max` on the probit scale; zero elsewhere.
# the information is that of the probit likelihood at the fitted predictor, the effects and positions
# held there: a dyad beyond the cut carries none, so a slope met only on such dyads is not determined,
# while a strong covariate with informative dyads along its range is
.lame_pinned_slopes <- function(eta, X, beta, symmetric = FALSE, sd_max = 1) {
	out <- numeric(length(eta))
	ok <- is.finite(eta) & rowSums(!is.finite(X)) == 0L
	if (!any(ok)) return(out)
	vary <- apply(X[ok, , drop = FALSE], 2L, function(x) max(x) > min(x)) & is.finite(beta)
	if (!any(vary)) return(out)
	X <- X[ok, vary, drop = FALSE]
	e <- eta[ok]
	# expected information of one probit observation at predictor e; a symmetric tie is stored twice
	w <- exp(2 * stats::dnorm(e, log = TRUE) - stats::pnorm(e, log.p = TRUE) - stats::pnorm(-e, log.p = TRUE))
	if (symmetric) w <- w / 2
	sw <- sum(w)
	if (!is.finite(sw) || sw <= 0) return(out)
	Xc <- sweep(X, 2L, colSums(w * X) / sw)
	ev <- eigen(crossprod(Xc * sqrt(w)), symmetric = TRUE)
	if (!is.finite(ev$values[1L]) || ev$values[1L] <= 0) return(out)
	# variance of the product on each dyad under that information
	lam <- pmax(ev$values, ev$values[1L] * 1e-12)
	v <- drop((Xc %*% ev$vectors)^2 %*% (1 / lam))
	out[ok] <- ifelse(v <= sd_max^2, drop(Xc %*% beta[vary]), 0)
	out
}
