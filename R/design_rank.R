# refuse a pooled design (observed cells, all periods) with a column that is a
# linear combination of earlier ones to relative tolerance tol. the coefficient
# updates work with the cross products X'X, whose condition number is the square
# of that of X, so the default tolerance, sqrt(100 eps), is the collinearity below
# which X'X keeps fewer than two digits; designs less collinear are fitted. the fast routes iterate to a
# fixed point through those cross products and come to rest only while they keep about six digits: their
# doors pass .lame_fast_design_tol (two covariates equal to five digits stalled every kind of fast fit,
# static and dynamic, and a two-mode one stopped without its covariance; at 1e-5 all of them settle). each
# period is reduced to its triangular factor so only one period's design is held
# in memory. the refusal names, for each aliased column, the cure: drop it (the model has an
# intercept, for a constant column) or one column of its set. `cures`, named by column, replaces
# the cure of a column where the route has its own (a fast fit's time-varying node covariate).
# the design tested is the one the fit works on: where its covariates are measured from a centre in a
# unit (R/design_centre.R), `unit` (`center` and `scale`, one entry per column) carries both and the
# refusal states each relation for the columns as they were given
.lame_check_design_rank <- function(xlist, y, tol = sqrt(100 * .Machine$double.eps), cures = NULL, unit = NULL) {
	if (is.array(xlist) && length(dim(xlist)) == 3L) xlist <- list(xlist)
	if (is.null(xlist) || !length(xlist)) return(invisible(NULL))
	if (length(dim(y)) == 2L) y <- array(y, c(dim(y), 1L))
	p <- dim(xlist[[1L]])[3L]
	if (is.null(p) || p == 0L) return(invisible(NULL))
	nm <- dimnames(xlist[[1L]])[[3L]]
	if (is.null(nm) || length(nm) != p) nm <- paste0("column ", seq_len(p))
	# a two-mode fast fit run transposed names the columns as the user gave them (R/ame_als_orientation.R)
	nm <- .ae_orient_user_names(nm)
	red <- .lame_design_blocks(xlist, y, p)
	if (is.null(red$r)) return(invisible(NULL))
	r <- red$r
	scale <- red$scale
	zero <- red$zero
	n_obs <- red$n_obs
	rm(red)
	q <- qr(r, tol = tol)
	if (q$rank == p) return(invisible(NULL))
	aliased <- sort(q$pivot[(q$rank + 1L):p])
	# exact aliasing leaves a remainder at rounding level
	rd <- abs(diag(qr.R(q)))
	# fewer observed cells than columns: the columns beyond them have no remainder at all
	rd <- c(rd, rep(0, p - length(rd)))
	exact <- all(rd[(q$rank + 1L):p] <= 1e-10 * max(rd, 1e-300))
	kept <- setdiff(seq_len(p), aliased)
	# each aliased column as the combination of the others it equals, and the cure
	tick <- function(x) paste0("`", x, "`", collapse = ", ")
	int_cure <- function(a) {
		paste0("Drop ", tick(nm[a]), ": the model has an intercept, which a covariate constant over the observed cells duplicates.")
	}
	parts <- lapply(aliased, function(a) {
		zero_cure <- paste0("Drop ", tick(nm[a]), ": it is zero on every observed cell.")
		# a column left at zero by its centre is constant over the observed cells
		if (zero[a] && !is.null(unit) && unit$center[a] != 0 && "intercept" %in% nm[kept]) {
			return(c(paste0(nm[a], " = ", signif(unit$center[a], 4L), " intercept"), int_cure(a)))
		}
		if (zero[a]) return(c(paste0(nm[a], " is zero on every observed cell"), zero_cure))
		if (!length(kept)) return(c(paste0(nm[a], " has no other column to be told from"), paste0("Drop ", tick(nm[a]), ".")))
		b <- qr.coef(qr(r[, kept, drop = FALSE]), r[, a])
		b <- b * scale[a] / scale[kept]
		b[!is.finite(b) | abs(b) < 1e-8] <- 0
		const <- 0
		if (!is.null(unit)) {
			# the same relation among the columns as they were given
			b <- b * unit$scale[a] / unit$scale[kept]
			const <- unit$center[a] - sum(b * unit$center[kept])
			if (abs(const) < 1e-8 * max(abs(unit$center[a]), unit$scale[a])) const <- 0
			i0 <- match("intercept", nm[kept])
			if (!is.na(i0)) { b[i0] <- b[i0] + const; const <- 0 }
		}
		use <- which(b != 0)
		if (!length(use)) return(c(paste0(nm[a], " is zero on every observed cell"), zero_cure))
		use <- use[order(-round(abs(b[use]), 6L), use)]
		set <- nm[kept][use]
		cure <- if (identical(set, "intercept")) {
			int_cure(a)
		} else {
			others <- setdiff(set, "intercept")
			paste0("Drop ", tick(nm[a]), if (length(others)) paste0(", or one of ", tick(others), ","), " so the rest can be told apart", if ("intercept" %in% set) " and from the intercept", ".")
		}
		if (!is.null(cures) && !is.na(cures[nm[a]])) cure <- unname(cures[nm[a]])
		use <- use[seq_len(min(4L, length(use)))]
		c(paste0(nm[a], " = ", paste(c(paste(signif(b[use], 4L), nm[kept][use]), if (const != 0) signif(const, 4L)), collapse = " + ")), cure)
	})
	relation <- gsub("+ -", "- ", vapply(parts, `[`, character(1L), 1L), fixed = TRUE)
	cure <- unique(vapply(parts, `[`, character(1L), 2L))
	one <- length(aliased) == 1L
	cols <- paste0("`", nm[aliased], "`", collapse = ", ")
	header <- paste0(
		"The regression design is ",
		if (exact) "exactly" else "numerically",
		" rank-deficient: ",
		cols,
		if (one) " is" else " are",
		" aliased with the other columns."
	)
	detail <- paste0(
		"On the ",
		n_obs,
		" observed cell",
		if (n_obs != 1L) "s",
		" of ",
		length(xlist),
		" period",
		if (length(xlist) != 1L) "s",
		" the design has rank ",
		q$rank,
		" for its ",
		p,
		if (p == 1L) " column" else " columns",
		", so the data cannot separate ",
		if (one) "that coefficient" else "those coefficients",
		" from the others and the posterior along ",
		if (one) "that direction" else "those directions",
		" would be the prior's alone."
	)
	# escape braces in covariate names so cli does not read them as markup
	esc <- function(x) gsub("}", "}}", gsub("{", "{{", x, fixed = TRUE), fixed = TRUE)
	.lame_abort(
		c(
			esc(header),
			stats::setNames(esc(relation), rep("x", length(relation))),
			"i" = esc(detail),
			if (!exact) c("i" = paste0(
				"The columns are not exactly aliased, but they differ by less than a relative ",
				signif(tol, 2L),
				", below which the cross products the coefficient updates use keep fewer than ",
				c("one digit", "two digits", "three digits", "four digits", "five digits", "six digits")[
					min(max(round(-log10(.Machine$double.eps) + 2 * log10(tol)), 1), 6)
				],
				if (tol > 1e-6) ", too few for the iteration of a fast fit to come to rest.",
				if (tol <= 1e-6) "."
			)),
			stats::setNames(esc(cure), rep("i", length(cure))),
			"i" = "A design that is only nearly collinear is fitted."
		),
		class = "lame_design_rank",
		aliased = nm[aliased],
		rank = q$rank,
		n_col = p
	)
}

# the observed cells of a panel design (one n x n x p array per period, `y` n x n x T) reduced period by
# period to triangular factors stacked by rows, so only one period's design is held in memory; `add_one`
# appends a constant column. list of r (columns scaled to unit length, NULL when no cell is observed),
# scale (the column lengths, 1 where zero), zero (the columns that are zero) and n_obs (cells kept)
.lame_design_blocks <- function(xlist, y, p, add_one = FALSE) {
	n_obs <- 0L
	blocks <- lapply(seq_along(xlist), function(t) {
		x <- matrix(xlist[[t]], ncol = p)
		keep <- !is.na(c(y[, , t])) & rowSums(!is.finite(x)) == 0L
		if (!any(keep)) return(NULL)
		n_obs <<- n_obs + sum(keep)
		q <- qr(if (add_one) cbind(x[keep, , drop = FALSE], 1) else x[keep, , drop = FALSE], LAPACK = TRUE)
		qr.R(q)[, order(q$pivot), drop = FALSE]
	})
	r <- do.call(rbind, blocks)
	if (is.null(r)) return(list(r = NULL, n_obs = n_obs))
	scale <- sqrt(colSums(r^2))
	zero <- scale == 0
	scale[zero] <- 1
	r <- sweep(r, 2L, scale, "/")
	list(r = r, scale = scale, zero = zero, n_obs = n_obs)
}

# relative collinearity of a design below which a fast fit is refused (.lame_check_design_rank)
.lame_fast_design_tol <- 1e-5
