# The zero and the unit of a covariate with a constant coefficient enter nothing.
#
# In a model that carries its level (an intercept, or the ranks of an ordinal response with data-induced
# cutpoints) y = b0 + x b is the same model as y = (b0 + m b) + ((x - m) / s) (s b) for every constant m
# and every unit s > 0. A prior scale read off the design as given breaks the first: the mean square of
# a covariate far from zero is its squared mean, the prior of its coefficient narrows with it, and a year
# or a logged size has its coefficient pulled to zero. Arithmetic on the design as given breaks the
# second: a covariate in dollars beside one in shares gives cross products no solver can separate, and a
# start or a tolerance written for coefficients near one is far from a coefficient near 1e-12. Every
# route therefore works on covariates measured from their mean over the observed cells, in units of
# their standard deviation there: every prior scale read off the design is then a spread, the prior of
# the intercept applies to the level of the response at the average covariates, and the coefficients are
# reported for the covariates as given (.lame_coef_as_given). The design the fit stores is the one given.
# Without a level in the model a covariate keeps its zero and is measured in units of its root mean
# square.
#
# A covariate whose coefficient moves (dynamic_beta, the per-actor slopes) is left as given: its
# coefficient turns around the covariate's zero and its moves are priced in the covariate's unit, which
# are part of that model (.lame_inform_far_zero says so when the zero lies far from the data).

# the cells of a network that hold an outcome (the cells of an actor with itself left out of a one-mode
# network), as an n_row x n_col x periods array
.lame_design_seen <- function(Y, one_mode) {
	seen <- is.finite(Y)
	if (length(dim(seen)) == 2L) seen <- array(seen, c(dim(seen), 1L))
	if (one_mode && dim(seen)[1L] == dim(seen)[2L]) {
		off <- diag(dim(seen)[1L]) != 1
		for (t in seq_len(dim(seen)[3L])) seen[, , t] <- seen[, , t] & off
	}
	seen
}

# mean and standard deviation of every slice of a design (a list of n_row x n_col x p arrays, one per
# period, or one such array) over the cells `seen`
.lame_design_moments <- function(xlist, seen) {
	if (!is.list(xlist)) xlist <- list(xlist)
	p <- dim(xlist[[1L]])[3L]
	out <- matrix(NA_real_, p, 2L, dimnames = list(dimnames(xlist[[1L]])[[3L]], c("mean", "sd")))
	for (k in seq_len(p)) {
		v <- unlist(lapply(seq_along(xlist), function(t) {
			xk <- xlist[[t]][, , k]
			xk[seen[, , t] & is.finite(xk)]
		}), use.names = FALSE)
		if (length(v)) out[k, ] <- c(mean(v), if (length(v) > 1L) stats::sd(v) else 0)
	}
	out
}

# the unit a fit works in: covariate k enters as (x_k - center[k]) / scale[k]
.lame_unit <- function(p, center = numeric(p), scale = rep(1, p)) list(center = center, scale = scale)
.lame_unit_moved <- function(unit) any(unit$center != 0) || any(unit$scale != 1)

# the design with the slices `cols` measured from their mean over the cells `seen` and the slices
# `scaled` in units of their spread there (the standard deviation of a centred slice, the root mean
# square of one that keeps its zero), with that mean (`center`, zero for the other slices) and that unit
# (`scale`, one for the others). `x` is a list of n_row x n_col x p arrays (one per period), one such
# array, or an n_row x n_col x p x periods array. `tie` is a two-column matrix of slices that carry one
# covariate (the row and the column slice of a nodal covariate of a symmetric network): they share
# their mean and their unit
.lame_design_centre <- function(x, seen, cols, scaled = cols, tie = NULL) {
	p <- length(cols)
	center <- numeric(p)
	scale <- rep(1, p)
	if (!any(cols) && !any(scaled)) return(list(x = x, center = center, scale = scale))
	as_list <- if (is.list(x)) x else if (length(dim(x)) == 4L) {
		lapply(seq_len(dim(x)[4L]), function(t) array(x[, , , t], dim(x)[1:3]))
	} else list(x)
	mom <- .lame_design_moments(as_list, seen)
	m <- mom[, "mean"]; sd <- mom[, "sd"]
	center[cols] <- ifelse(is.finite(m[cols]), m[cols], 0)
	spread <- ifelse(cols, sd, sqrt(sd^2 + m^2))
	scale[scaled] <- ifelse(is.finite(spread[scaled]) & spread[scaled] > 0, spread[scaled], 1)
	if (is.matrix(tie) && nrow(tie)) {
		for (k in seq_len(nrow(tie))) {
			center[tie[k, ]] <- mean(center[tie[k, ]])
			scale[tie[k, ]] <- mean(scale[tie[k, ]])
		}
	}
	list(x = .lame_design_to_unit(x, center, scale), center = center, scale = scale)
}

# a design with slice k as (x_k - center[k]) / scale[k]
.lame_design_to_unit <- function(x, center, scale) {
	if (is.null(x)) return(x)
	if (is.list(x)) return(lapply(x, .lame_design_to_unit, center = center, scale = scale))
	for (k in which(center != 0 | scale != 1)) {
		if (length(dim(x)) == 4L) x[, , k, ] <- (x[, , k, ] - center[k]) / scale[k] else x[, , k] <- (x[, , k] - center[k]) / scale[k]
	}
	x
}

# coefficients of the design in the unit `unit`, written for the covariates as given: every slope over
# its unit, and the intercept (the first entry, where the design has one: only then is a centre other
# than zero) less the centres times those slopes. `b` is one draw, or a matrix with a draw or a period in
# each row; `inverse = TRUE` goes the other way (a start given for the covariates as given, carried to
# the design the fit works on)
.lame_coef_as_given <- function(b, unit, inverse = FALSE) {
	if (!length(b) || !.lame_unit_moved(unit)) return(b)
	m <- unit$center; s <- unit$scale
	if (is.matrix(b)) {
		if (inverse) {
			b[, 1L] <- b[, 1L] + as.numeric(b %*% m)
			b <- sweep(b, 2L, s, `*`)
		} else {
			b <- sweep(b, 2L, s, `/`)
			b[, 1L] <- b[, 1L] - as.numeric(b %*% m)
		}
	} else if (inverse) {
		b[1L] <- b[1L] + sum(b * m)
		b <- b * s
	} else {
		b <- b / s
		b[1L] <- b[1L] - sum(b * m)
	}
	b
}

# start values whose `beta` is written for the covariates as given, or for the unit the start_vals of a
# fit name (`design_center`, `design_scale`), carried to the design in the unit `unit`. A start written
# for that very unit is left as it is, to the last digit
.lame_start_beta_unit <- function(start_vals, unit) {
	if (!is.list(start_vals)) return(start_vals)
	sv_beta <- start_vals[["beta"]]
	p <- length(unit$center)
	if (is.numeric(sv_beta) && !is.matrix(sv_beta) && length(sv_beta) == p) {
		from <- .lame_unit(p)
		if (is.numeric(start_vals[["design_center"]]) && length(start_vals[["design_center"]]) == p) {
			from$center <- as.numeric(start_vals[["design_center"]])
		}
		if (is.numeric(start_vals[["design_scale"]]) && length(start_vals[["design_scale"]]) == p) {
			from$scale <- as.numeric(start_vals[["design_scale"]])
		}
		same <- identical(from$center, as.numeric(unit$center)) && identical(from$scale, as.numeric(unit$scale))
		if (!same) start_vals[["beta"]] <- .lame_coef_as_given(.lame_coef_as_given(sv_beta, from), unit, inverse = TRUE)
	}
	start_vals[["design_center"]] <- NULL
	start_vals[["design_scale"]] <- NULL
	start_vals
}

# the unit of a fit's design as its start values carry it: nothing for a design left as given
.lame_unit_stamp <- function(start_vals, unit) {
	if (.lame_unit_moved(unit)) {
		start_vals$design_center <- unit$center
		start_vals$design_scale <- unit$scale
	}
	start_vals
}

# the covariates of a panel (a list with a period in each entry, n x n x p arrays or n x n matrices for
# Xdyad and n x p matrices or vectors for Xrow and Xcol; or one array with the periods last), each
# measured from the mean of its values in units of their standard deviation, with those means (`m`) and
# units (`s`): what the fast start of a chain with moving positions is fitted on (its plain fit penalises
# the coefficients of the design it is given). Periods
# that do not list the same covariates in the same order are left as they are
.lame_cov_centred <- function(Xdyad, Xrow, Xcol) {
	one <- function(X, kdim) {
		none <- list(x = X, m = numeric(0), s = numeric(0))
		if (is.null(X) || !length(X)) return(none)
		per <- if (is.list(X)) X else list(X)
		if (!all(vapply(per, is.numeric, NA))) return(none)
		# covariate k of one entry, whatever its shape, and the entry with a constant taken off it
		take <- function(el, k) {
			d <- length(dim(el))
			if (d == kdim + 1L) { if (kdim == 3L) el[, , k, ] else el[, k, ] } else if (d == kdim) {
				if (kdim == 3L) el[, , k] else el[, k]
			} else el
		}
		less <- function(el, k, by, over) {
			d <- length(dim(el))
			if (d == kdim + 1L) {
				if (kdim == 3L) el[, , k, ] <- (el[, , k, ] - by) / over else el[, k, ] <- (el[, k, ] - by) / over
			} else if (d == kdim) {
				if (kdim == 3L) el[, , k] <- (el[, , k] - by) / over else el[, k] <- (el[, k] - by) / over
			} else el <- (el - by) / over
			el
		}
		count <- function(el) if (length(dim(el)) >= kdim) dim(el)[kdim] else 1L
		label <- function(el) if (length(dim(el)) >= kdim) dimnames(el)[[kdim]] else NULL
		p <- unique(vapply(per, count, 1L))
		if (length(p) != 1L || p == 0L || length(unique(lapply(per, label))) != 1L) return(none)
		m <- numeric(p)
		s <- rep(1, p)
		for (k in seq_len(p)) {
			v <- unlist(lapply(per, function(el) as.numeric(take(el, k))), use.names = FALSE)
			v <- v[is.finite(v)]
			mk <- mean(v)
			if (!is.finite(mk)) next
			sk <- if (length(v) > 1L) stats::sd(v) else 0
			m[k] <- mk
			if (is.finite(sk) && sk > 0) s[k] <- sk
			per <- lapply(per, less, k = k, by = mk, over = s[k])
		}
		list(x = if (is.list(X)) per else per[[1L]], m = m, s = s)
	}
	list(d = one(Xdyad, 3L), r = one(Xrow, 2L), c = one(Xcol, 2L))
}

# which slices of the assembled design of lame() carry a coefficient that does not move: the mask of
# parse_dynamic_beta() on the stored coefficient layout, carried to the design layout (a symmetric fit
# stores one coefficient for the row and the column slice of a nodal covariate). A request that cannot be
# read is refused where the coefficients are set up; here it centres nothing
.lame_design_static_cols <- function(
	dynamic_beta, design_names, Xrow, Xcol, intercept, symmetric, pr, N
) {
	p <- length(design_names)
	if (p == 0L || is.null(dynamic_beta) ||
			(is.logical(dynamic_beta) && length(dynamic_beta) == 1L && isFALSE(dynamic_beta))) {
		return(rep(TRUE, p))
	}
	pr <- if (symmetric) as.integer(pr) else 0L
	rb <- intercept + seq_len(pr)
	cb <- intercept + pr + seq_len(pr)
	stored <- if (symmetric) .lame_sym_beta_names(design_names, intercept, rb, cb) else design_names
	bd <- tryCatch(
		suppressWarnings(suppressMessages(parse_dynamic_beta(
			dynamic_beta = dynamic_beta,
			coef_names = stored,
			coef_block = .lame_coef_blocks(stored, Xrow, Xcol, intercept, symmetric),
			Tn = N
		))),
		error = function(e) NULL
	)
	if (is.null(bd) || length(bd$mask) != length(stored)) return(rep(FALSE, p))
	mask <- bd$mask
	if (symmetric && p > length(stored)) {
		to_store <- integer(p)
		if (intercept) to_store[1L] <- 1L
		to_store[rb] <- intercept + seq_len(pr)
		to_store[cb] <- intercept + seq_len(pr)
		rest <- setdiff(seq_len(p), c(if (intercept) 1L else integer(0), rb, cb))
		to_store[rest] <- intercept + pr + seq_along(rest)
		mask <- mask[to_store]
	}
	!mask
}

# a covariate with a moving coefficient whose zero lies far from its values: the coefficient turns
# around that zero, so its moves shift the level of the network more than they change the effect of the
# covariate. `mom` is .lame_design_moments() of the design as given, `moving` the slices concerned
.lame_inform_far_zero <- function(mom, moving, far = 5) {
	m <- mom[, "mean"]; s <- mom[, "sd"]
	hit <- moving & is.finite(m) & is.finite(s) & s > 0 & abs(m) > far * s
	if (!any(hit)) return(invisible(FALSE))
	nm <- rownames(mom)[hit] %||% paste0("covariate ", which(hit))
	cli::cli_inform(c(
		"i" = "{cli::qty(length(nm))}Covariate{?s} {.val {nm}} {?has/have} a moving coefficient and {?lies/lie} far from zero (the mean is more than {far} standard deviations away).",
		"i" = "A moving coefficient turns around the zero of its covariate. Far from zero it moves the level of the network more than the effect of the covariate, so measure the covariate from a meaningful zero, such as its mean."
	), class = "lame_covariate_zero")
	invisible(TRUE)
}
