# separation of the coefficients, a property of the data alone. along a direction d of the coefficients the
# predictor of the observed cells moves by D d (D the cells-by-coefficients design: intercept, dyadic
# covariates and the node covariates of the sender and the receiver). a cell bounds the likelihood along d
# when moving along d makes its fit worse: a tie whose predictor falls or a non-tie whose predictor rises
# (binary), a positive count whose predictor moves either way or a zero count whose predictor rises (counts).
# the other cells only gain, so far out along d the information left is that of the bounding cells, in
# units of the information of an average cell (mean (D d)^2, the unit information)
#   information(d) = sum over the bounding cells of (D d)^2 / mean (D d)^2.
# a direction that fewer than one observed cell bounds (none: information zero to rounding) is separated:
# the likelihood rises along it without a bound and the prior alone sets the estimate there. one bounding
# cell, however small its share, gives the likelihood a finite maximum along d. no prior and no fitted value
# enters, so the record does not depend on the prior's weight. the least bounded direction is searched from
# each coordinate direction d0 of the orthonormalised design by minimising the convex information on the
# plane d0' d = 1 (a separating direction projects positively on one of them, so none is missed, as in
# the linear program of Konis), restarted from the minimiser until it settles.
# a direction on the intercept alone is the all-tie or all-non-tie case the density warning
# (.lame_fast_binary_warn) already reports, or the all-zero count network the fast route refuses
.ae_sep_cells <- 1
.ae_sep_loading <- 0.2
# a cell bounds a direction when its projection exceeds this share of the largest one (rounding below it)
.ae_sep_round <- 1e-8

# the cells-by-coefficients design of the observed cells of a network: Yarr nr x nc x Tt, X nr x nc x p x Tt
# (or NULL), node covariates W_row (nr x pr) and W_col (nc x pc) or NULL; a symmetric network counts each
# dyad once and gives a node covariate the sum of the two members' values. NA design entries are zero
.ae_sep_design <- function(Yarr, X = NULL, W_row = NULL, W_col = NULL, symmetric = FALSE, names = NULL) {
	d <- dim(Yarr)
	nr <- d[1L]; nc <- d[2L]; Tt <- if (length(d) == 3L) d[3L] else 1L
	Yarr <- array(Yarr, c(nr, nc, Tt))
	pd <- if (is.null(X)) 0L else dim(X)[3L]
	if (pd > 0L) X <- array(X, c(nr, nc, pd, Tt))
	keep <- if (isTRUE(symmetric)) upper.tri(matrix(0, nr, nc)) else matrix(TRUE, nr, nc)
	rows <- lapply(seq_len(Tt), function(t) {
		y <- Yarr[, , t]
		if (isTRUE(symmetric)) y <- .ae_symmetrize(y)
		o <- which(is.finite(y) & keep)
		ij <- arrayInd(o, c(nr, nc))
		cols <- list(rep(1, length(o)))
		if (pd > 0L) cols <- c(cols, list(matrix(X[, , , t], nr * nc, pd)[o, , drop = FALSE]))
		if (isTRUE(symmetric)) {
			for (W in list(W_row, W_col)) if (!is.null(W) && ncol(W)) {
				cols <- c(cols, list(W[ij[, 1L], , drop = FALSE] + W[ij[, 2L], , drop = FALSE]))
			}
		} else {
			if (!is.null(W_row) && ncol(W_row)) cols <- c(cols, list(W_row[ij[, 1L], , drop = FALSE]))
			if (!is.null(W_col) && ncol(W_col)) cols <- c(cols, list(W_col[ij[, 2L], , drop = FALSE]))
		}
		list(D = do.call(cbind, cols), y = y[o])
	})
	D <- do.call(rbind, lapply(rows, `[[`, "D"))
	D[!is.finite(D)] <- 0
	colnames(D) <- names %||% c("intercept", paste0("coef", seq_len(ncol(D) - 1L)))
	list(D = D, y = unlist(lapply(rows, `[[`, "y")))
}

#' @noRd
.ae_coef_separation <- function(D, y, family = "binary") {
	if (is.null(D) || !is.matrix(D) || !nrow(D) || !ncol(D) || length(y) != nrow(D)) return(NULL)
	ok <- is.finite(y) & rowSums(!is.finite(D)) == 0L
	D <- D[ok, , drop = FALSE]
	y <- y[ok]
	n <- nrow(D)
	nm <- colnames(D) %||% c("intercept", paste0("coef", seq_len(ncol(D) - 1L)))
	if (n < 2L) return(list(cells = Inf, information = Inf, separated = FALSE, directions = list()))
	# cells bounded when their predictor rises (sgn 1: non-ties, zero counts), falls (sgn -1: ties) or moves
	# either way (two: positive counts)
	sgn <- ifelse(y > 0, -1, 1)
	two <- if (identical(family, "poisson")) y > 0 else y > 0 & y < 1
	qd <- qr(D, tol = 1e-9)
	r <- qd$rank
	Q <- qr.Q(qd)[, seq_len(r), drop = FALSE]
	piv <- qd$pivot[seq_len(r)]
	Rr <- qr.R(qd)[seq_len(r), seq_len(r), drop = FALSE]
	bound <- function(z) {
		e <- drop(Q %*% z)
		u <- pmax(sgn * e, 0)
		if (any(two)) u[two] <- e[two]
		u
	}
	fval <- function(z) sum(bound(z)^2)
	# minimise the bounding sum on the plane z0' z = 1: newton steps on the active cells, halved until it falls
	descend <- function(z0) {
		z <- z0
		u <- bound(z)
		fz <- sum(u^2)
		for (it in seq_len(60L)) {
			if (fz <= 0) break
			H <- crossprod(Q[u != 0, , drop = FALSE]) + diag(1e-10, r)
			w <- tryCatch(solve(H, z0), error = .lame_halt_through(function(err) NULL))
			if (is.null(w) || !(sum(z0 * w) > 0)) break
			dz <- w / sum(z0 * w) - z
			step <- 1
			un <- bound(z + dz)
			fn <- sum(un^2)
			while (fn > fz && step > 1e-8) {
				step <- step / 2
				un <- bound(z + step * dz)
				fn <- sum(un^2)
			}
			if (!(fn < fz * (1 - 1e-12))) break
			z <- z + step * dz
			u <- un
			fz <- fn
		}
		z
	}
	info_of <- function(z) n * fval(z) / sum(z^2)
	# the observed cells that bound the direction
	count_of <- function(z) {
		u <- bound(z)
		sum(abs(u) > .ae_sep_round * max(abs(drop(Q %*% z))))
	}
	found <- list()
	for (k in seq_len(r)) for (sg in c(1, -1)) {
		z <- numeric(r)
		z[k] <- sg
		c0 <- Inf
		# restart on the plane through the unit minimiser: the bounding information falls each round
		for (round in seq_len(4L)) {
			z <- descend(z / sqrt(sum(z^2)))
			c1 <- info_of(z)
			if (!(c1 < c0 * (1 - 1e-6))) break
			c0 <- c1
		}
		found[[length(found) + 1L]] <- list(z = z / sqrt(sum(z^2)), info = info_of(z), cells = count_of(z))
	}
	info <- vapply(found, `[[`, numeric(1), "info")
	cells <- vapply(found, `[[`, numeric(1), "cells")
	# loadings in units of each column's root mean square, scaled to a largest of one
	rms <- sqrt(colMeans(D^2))
	rms[!(rms > 0)] <- 1
	load_of <- function(z) {
		b <- numeric(ncol(D))
		b[piv] <- backsolve(Rr, z)
		v <- b * rms
		v <- v / max(abs(v))
		names(v) <- nm
		v
	}
	dirs <- list()
	eta <- list()
	best <- Inf
	best_info <- Inf
	for (j in order(cells, info)) {
		v <- load_of(found[[j]]$z)
		big <- v[abs(v) >= .ae_sep_loading]
		# directions on the intercept alone are left to the density warning
		if (!any(names(big) != "intercept")) next
		best <- min(best, cells[j])
		best_info <- min(best_info, info[j])
		if (!(cells[j] < .ae_sep_cells)) next
		# one record per separated combination of covariates
		e <- drop(Q %*% found[[j]]$z)
		same <- vapply(seq_along(dirs), function(i) {
			setequal(names(dirs[[i]]), names(big)) || abs(sum(e * eta[[i]])) > 0.95
		}, logical(1))
		if (any(same)) next
		dirs[[length(dirs) + 1L]] <- big
		eta[[length(eta) + 1L]] <- e
	}
	list(cells = best, information = best_info, separated = length(dirs) > 0L, directions = dirs, family = family)
}

# the warning of a user-facing binary or count fast fit whose record names separated directions
.ae_coef_separation_warn <- function(fit) {
	rec <- if (is.list(fit) && is.list(fit$eb)) fit$eb$coef_separation
	if (!is.list(rec) || !isTRUE(rec$separated)) return(invisible(NULL))
	for (v in rec$directions) {
		cov_nm <- setdiff(names(v), "intercept")
		with_int <- if ("intercept" %in% names(v)) " (with the intercept)" else ""
		many <- length(cov_nm) > 1L
		what <- if (many) "a combination of their coefficients" else "its coefficient"
		lead <- if (many) "Covariates" else "Covariate"
		verb <- if (many) "separate" else "separates"
		counts <- identical(rec$family, "poisson")
		what_sep <- if (counts) "the zero counts from the positive counts" else "the ties from the non-ties"
		read <- if (counts) "fitted rates" else "fitted probabilities"
		cli::cli_warn(c(
			"{lead} {.val {cov_nm}} {verb} {what_sep}: along {what}{with_int} no observed cell bounds the likelihood.",
			"i" = "The likelihood increases along it without a bound, so the data do not determine it: its value and standard error come from the coefficient prior. Read the sign and the {read}, not the size."
		), class = "lame_als_separation")
	}
	invisible(rec)
}
