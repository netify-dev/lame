#' Joint Gibbs update of regression and additive effects (single relation)
#'
#' Draws jointly from the full conditional of the regression coefficients
#' \code{beta} together with the additive sender/receiver effects
#' \code{a}, \code{b} for a single social-relations regression matrix. The
#' within-dyad reciprocity covariance is whitened through the symmetric and
#' antisymmetric parts of the relation, the additive-effect prior
#' \code{N(0,Sab)} is written through a square-root factor so a
#' rank-deficient \code{Sab} is handled without inverting it, and the actor
#' effects are eliminated block by block over an orthonormal Helmert basis.
#' Regression coefficients are drawn from their marginal Gaussian
#' conditional, followed by the conditionally independent actor coordinates.
#'
#' @param Z n x n relational matrix (multiplicative effects already removed)
#' @param Sab 2 x 2 covariance of the additive row/column effects
#' @param rho within-dyad (reciprocity) correlation
#' @param X n x n x p covariate design array
#' @param s2 dyadic variance
#' @param offset matrix subtracted from \code{Z} before sampling
#' @param iV0 prior precision for \code{beta}; a g-prior is used when NULL
#' @param m0 prior mean for \code{beta}; zero when NULL
#' @param g g-prior variance scale used when \code{iV0} is NULL
#' @return \item{beta}{regression coefficients} \item{a}{additive row effects}
#' \item{b}{additive column effects}
#' @author lame authors
#' @keywords internal
#' @noRd
rbeta_ab_fc <- function(
	Z,
	Sab,
	rho,
	X = NULL,
	s2 = 1,
	offset = 0,
	iV0 = NULL,
	m0 = NULL,
	g = length(Z)
) {
	Z <- Z - offset
	if (!is.matrix(Z) || nrow(Z) != ncol(Z) || nrow(Z) < 1L)
		.lame_abort("Gaussian conditional response must be a nonempty square matrix.")
	n <- nrow(Z)
	if (!is.matrix(Sab) || !identical(dim(Sab), c(2L, 2L)) || any(!is.finite(Sab)))
		.lame_abort("Sab must be a finite two by two covariance matrix.")
	if (is.null(X)) X <- design_array(intercept = FALSE, n = n)
	if (is.null(attributes(X)$XX)) {
		X <- precomputeX(X)
		cli::cli_warn(paste0(
			"Summary statistics of X are not precomputed. ",
			"Run X<-precomputeX(X) to speed up calculations."
		))
	}
	mX <- attributes(X)$mX
	mXt <- attributes(X)$mXt
	XX <- attributes(X)$XX
	p <- dim(X)[3L]
	if (length(dim(X)) != 3L || !identical(dim(X)[1:2], c(n, n)) ||
			!identical(dim(mX), c(n * n, p)) || !identical(dim(mXt), c(n * n, p)))
		.lame_abort("Gaussian conditional design dimensions must match the response.")
	if (p > 0L && is.null(iV0)) iV0 <- .beta_prior_precision(XX, mX, g)
	if (p == 0L) iV0 <- matrix(0, 0L, 0L)
	if (is.null(m0)) m0 <- rep(0, p)
	if (length(m0) != p || any(!is.finite(m0)) ||
			(p > 0L && (!is.matrix(iV0) || !identical(dim(iV0), c(p, p)))))
		.lame_abort("Gaussian coefficient prior dimensions and mean must match the design.")
	if (length(s2) != 1L || !is.finite(s2) || s2 <= 0 ||
			length(rho) != 1L || !is.finite(rho) || abs(rho) >= 1)
		.lame_abort("Residual variance must be positive and rho must lie strictly between -1 and 1.")
	if (any(is.infinite(Z)) || any(!is.finite(mX)) || any(!is.finite(mXt)))
		.lame_abort("Gaussian conditional residuals and design must be finite apart from missing residuals.")
	# missing dyads and their reciprocals enter as zero on the complete grid
	Z[is.na(Z) | is.na(t(Z))] <- 0
	out <- replicated_gaussian_draw_cpp(
		.lame_replicated_design(mX, n, p, 1L),
		array(Z, c(n, n, 1L)),
		Sab,
		rho,
		s2,
		iV0,
		m0
	)
	list(beta = as.numeric(out$beta), a = as.numeric(out$a), b = as.numeric(out$b))
}

# the cells of a network (one period) that hold no outcome and are not the diagonal of a one-mode
# network: missing ties, those left unobserved by a missing covariate included. The coefficient
# prior is built from the other cells, so that what a covariate holds behind a missing outcome cannot
# move a coefficient
.lame_cells_without_outcome <- function(Y, one_mode = TRUE) {
	gone <- is.na(Y)
	if (one_mode && length(dim(gone)) == 2L && nrow(gone) == ncol(gone)) diag(gone) <- FALSE
	which(gone)
}

# period t of a network given as an array with its periods last or as a list of periods
.lame_period_cells <- function(Y, t) {
	if (is.list(Y)) Y[[t]] else if (length(dim(Y)) == 3L) Y[, , t] else Y
}

# the cross product of a design (cells by coefficients) over the cells that hold an outcome; the
# whole cross product `full` where every cell does, or where a coefficient has no value left
.lame_prior_cross <- function(mX, gone, full) {
	if (!length(gone) || !ncol(mX)) return(full)
	out <- crossprod(mX[-gone, , drop = FALSE])
	if (any(diag(out) <= 0 & diag(full) > 0)) return(full)
	dimnames(out) <- dimnames(full)
	out
}

# a missing covariate value at its covariate's average over the observed ties. A tie whose covariate is
# missing is an unobserved tie (.ame_propagate_cov_na and its counterparts), and the cell of an actor with
# itself is no tie (.lame_dyad_no_self), so the value the design holds there moves no estimate: it is what
# the tie's fitted and predicted values are computed at, and what the sampler imputes the cell around.
# Each missing value takes the average of its covariate over the cells of its period that hold an outcome
# (`seen`; over the period's other cells when none does, over the panel when the period holds no value,
# 0 when nothing does): the tie is predicted at an average covariate, and its imputed value has no pull
# on the coefficient draw (at 0 a covariate far from 0 gave it one).
# kind "dyad": x is n_row x n_col (x p (x N)) and `seen` n_row x n_col (x N), TRUE for a cell with an
# outcome; kind "node": x is a vector of n actors or n (x p (x N)) and `seen` n (x N), the number of
# observed ties of the actor on that side (the average then weighs an actor by its ties, as the cells of
# a design slice do). `one_mode` leaves the cells of an actor with itself out of the averages
.lame_cov_fill <- function(x, kind = c("dyad", "node"), seen = NULL, one_mode = FALSE) {
	if (!anyNA(x)) {
		# the design is numeric whatever it was built from (an empty one is logical)
		if (is.logical(x)) storage.mode(x) <- "double"
		return(x)
	}
	kind <- match.arg(kind)
	d <- dim(x) %||% length(x)
	d4 <- if (kind == "dyad") c(d, 1L, 1L)[1:4] else c(d[1L], 1L, c(d[-1L], 1L, 1L)[1:2])
	if (prod(d4) != length(x)) return(x)
	X <- array(as.numeric(x), d4)
	nT <- d4[4L]
	S <- if (!is.null(seen) && length(seen) == d4[1L] * d4[2L] * nT) {
		w <- as.numeric(seen)
		w[!is.finite(w) | w < 0] <- 0
		array(w, c(d4[1:2], nT))
	}
	off <- if (one_mode && d4[1L] == d4[2L]) as.numeric(diag(d4[1L]) != 1) else rep(1, d4[1L] * d4[2L])
	# the average of covariate k over period t (every period when t is NULL): over the observed ties, else
	# over every cell that holds a value
	avg <- function(k, t = NULL) {
		tt <- if (is.null(t)) seq_len(nT) else t
		xk <- as.vector(X[, , k, tt])
		w <- rep(as.vector(off), length(tt)) * is.finite(xk)
		if (!is.null(S) && any(w * as.vector(S[, , tt]) > 0)) w <- w * as.vector(S[, , tt])
		ok <- w > 0
		if (any(ok)) sum(xk[ok] * w[ok]) / sum(w[ok]) else NA_real_
	}
	for (k in seq_len(d4[3L])) {
		pooled <- NULL
		for (t in seq_len(nT)) {
			xk <- as.vector(X[, , k, t])
			gone <- is.na(xk)
			if (!any(gone)) next
			v <- avg(k, t)
			if (is.na(v)) {
				if (is.null(pooled)) {
					pooled <- avg(k)
					if (is.na(pooled)) pooled <- 0
				}
				v <- pooled
			}
			xk[gone] <- v
			X[, , k, t] <- xk
		}
	}
	x[] <- as.vector(X)
	x
}

# start of a chain when some cells hold no outcome: the coefficients at their least-squares values given
# the starting additive effects (a light ridge), over the cells that hold an outcome and the periods
# together, and every cell without an outcome at its predictor under them. The first coefficient draw
# then meets the imputed ties where the start put them: a tie imputed away from its predictor pulls on
# the coefficients by its covariate value, and a chain leaves that pull slowly when the value is far from
# the others. Z and Y are n_row x n_col (x N), `Xlist` the designs n_row x n_col x p of the periods (one
# array for one period), `a` and `b` the starting effects of the chain (per actor, or actor x period;
# NULL: none). NULL when every cell holds an outcome, the model has no coefficient or the regression
# cannot be solved: the start is kept
.lame_start_unobserved <- function(Z, Y, Xlist, one_mode = TRUE, a = NULL, b = NULL, rvar = TRUE, cvar = TRUE) {
	if (is.null(Xlist) || is.null(Z)) return(NULL)
	if (!is.list(Xlist)) Xlist <- list(Xlist)
	p <- dim(Xlist[[1L]])[3L]
	N <- length(Xlist)
	if (is.null(p) || !p) return(NULL)
	nr <- dim(Z)[1L]
	nc <- dim(Z)[2L]
	if (length(Z) != nr * nc * N) return(NULL)
	gone <- lapply(seq_len(N), function(t) .lame_cells_without_outcome(.lame_period_cells(Y, t), one_mode))
	if (!sum(lengths(gone))) return(NULL)
	# the starting effects of period t as the cells' offset (0 for a margin that is off or not given)
	margin <- function(x, n, on, t) {
		if (!isTRUE(on) || is.null(x) || !is.numeric(x)) return(rep(0, n))
		v <- if (is.matrix(x) && nrow(x) == n && ncol(x) == N) x[, t] else if (length(x) == n) as.numeric(x) else rep(0, n)
		v[!is.finite(v)] <- 0
		v
	}
	offset <- lapply(seq_len(N), function(t) outer(margin(a, nr, rvar, t), margin(b, nc, cvar, t), "+"))
	Z3 <- array(as.numeric(Z), c(nr, nc, N))
	own <- if (one_mode && nr == nc) as.vector(diag(nr) == 1) else rep(FALSE, nr * nc)
	xtx <- matrix(0, p, p)
	xtz <- numeric(p)
	n_seen <- 0L
	for (t in seq_len(N)) {
		z <- as.vector(Z3[, , t] - offset[[t]])
		keep <- !is.na(as.vector(.lame_period_cells(Y, t))) & is.finite(z) & !own
		m <- matrix(Xlist[[t]], ncol = p)[keep, , drop = FALSE]
		if (anyNA(m)) return(NULL)
		xtx <- xtx + crossprod(m)
		xtz <- xtz + as.vector(crossprod(m, z[keep]))
		n_seen <- n_seen + sum(keep)
	}
	if (!n_seen) return(NULL)
	beta <- tryCatch(
		as.vector(solve(xtx + diag(1e-6 * mean(diag(xtx)), p), xtz)),
		error = .lame_halt_through(function(e) NULL)
	)
	if (is.null(beta) || !all(is.finite(beta))) return(NULL)
	for (t in seq_len(N)) {
		if (!length(gone[[t]])) next
		zt <- Z3[, , t]
		zt[gone[[t]]] <- (matrix(matrix(Xlist[[t]], ncol = p) %*% beta, nr, nc) + offset[[t]])[gone[[t]]]
		Z3[, , t] <- zt
	}
	list(beta = beta, Z = array(Z3, dim(Z), dimnames = dimnames(Z)))
}

# the word when covariate values behind ties without an outcome will hold the chain. The sampler imputes
# such a tie around its predictor, so a covariate value far from those of the observed ties gives the
# imputed tie a pull on the coefficient that a chain leaves slowly. The pull of a covariate is the sum of
# squares of its values at the cells without an outcome, about its average over the cells that hold
# one, over the sum of squares of those cells: successive draws of the coefficient are correlated by
# about pull / (1 + pull). Past `at` (100: 0.99) the call is told, with the cure. Y is n_row x n_col
# (x N), `Xlist` the designs of the periods (one array for one period); the pulls, invisibly
.lame_warn_unobserved_pull <- function(Y, Xlist, one_mode = TRUE, at = 100) {
	if (is.null(Xlist)) return(invisible(NULL))
	if (!is.list(Xlist)) Xlist <- list(Xlist)
	p <- dim(Xlist[[1L]])[3L]
	if (is.null(p) || !p) return(invisible(NULL))
	N <- length(Xlist)
	seen <- gone <- vector("list", N)
	for (t in seq_len(N)) {
		y <- .lame_period_cells(Y, t)
		gone[[t]] <- .lame_cells_without_outcome(y, one_mode)
		seen[[t]] <- which(!is.na(as.vector(y)))
	}
	if (!sum(lengths(gone)) || !sum(lengths(seen))) return(invisible(NULL))
	pull <- vapply(seq_len(p), function(k) {
		at_seen <- unlist(lapply(seq_len(N), function(t) as.vector(Xlist[[t]][, , k])[seen[[t]]]))
		at_gone <- unlist(lapply(seq_len(N), function(t) as.vector(Xlist[[t]][, , k])[gone[[t]]]))
		ss <- sum((at_seen - mean(at_seen))^2)
		if (!is.finite(ss) || ss <= 0) return(0)
		sum((at_gone - mean(at_seen))^2) / ss
	}, numeric(1L))
	far <- which(is.finite(pull) & pull > at)
	if (!length(far)) return(invisible(pull))
	nm <- dimnames(Xlist[[1L]])[[3L]] %||% paste0("covariate ", seq_len(p))
	cli::cli_warn(c(
		"{cli::qty(length(far))}Covariate{?s} {.val {nm[far]}} hold{?s/} values at ties without an outcome that lie far from {?its/their} values at the observed ties.",
		"i" = "{cli::qty(length(far))}The sampler imputes those ties around these values, and the coefficient{?s} then move{?s/} very slowly along the chain.",
		"i" = "If the values stand for missing ones, set them to {.code NA}: the tie is then imputed at the covariate's average and holds nothing back."
	), class = "lame_unobserved_leverage")
	invisible(pull)
}

# default beta prior precision: a Zellner g-prior plus a ridge proportional to diag(XX),
# so it keeps the 1/scale(Y)^2 units; the intercept prior variance is widened by
# 100 per-cell g-prior variances. shared by rbeta_ab_fc() and ame_unipartite()
.beta_prior_precision <- function(XX, mX, g) {
	iV0 <- (XX + 1e-6 * diag(diag(XX), nrow = nrow(XX))) / g
	if (all(mX[, 1] == 1)) {
		V0 <- solve(iV0)
		V0[1, 1] <- V0[1, 1] + 100 * g / XX[1, 1]
		iV0 <- solve(V0)
	}
	iV0
}
