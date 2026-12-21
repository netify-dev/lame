#' Bipartite network helper functions
#'
#' @name bipartite_helpers
#' @noRd

#' @description Initialize bipartite starting values
#' @return List of starting values for bipartite MCMC
#' @keywords internal
init_bipartite_startvals <- function(
	Y,
	family,
	nA,
	nB,
	RA,
	RB,
	Tn,
	Xlist = NULL,
	unit_var = 1,
	loff = NULL,
	intercept = FALSE
) {

	# seed Z
	Z <- array(dim = c(nA, nB, Tn))

	for (t in 1:Tn) {
		Yt <- Y[, , t]

		if (family == "normal") {
			Z[, , t] <- Yt
		} else if (family == "binary") {
			Z[, , t] <- matrix(qnorm((Yt + 0.5) / 2), nA, nB)

			if (sum(Yt == 0, na.rm = TRUE) > 0 && sum(Yt == 1, na.rm = TRUE) > 0) {
				z0_max <- max(Z[, , t][Yt == 0], na.rm = TRUE)
				z1_min <- min(Z[, , t][Yt == 1], na.rm = TRUE)
				z_split <- (z0_max + z1_min) / 2
				Z[, , t] <- Z[, , t] - z_split
			}
		} else if (family == "poisson") {
			# log(y + 1) on observed cells; missing cells are drawn around the median so the first sweep is finite
			Z[, , t] <- log(Yt + 1)
			miss <- is.na(Z[, , t])
			if (any(miss)) {
				slice <- Z[, , t]
				# a period with no observed cell is drawn around zero
				slice[miss] <- stats::rnorm(
					sum(miss),
					mean = if (all(miss)) 0 else stats::median(slice, na.rm = TRUE),
					sd = 1
				)
				Z[, , t] <- slice
			}
			# the latent log-rate is per unit of exposure (`loff`, the log exposure of each period)
			if (length(loff) == Tn && is.finite(loff[t])) Z[, , t] <- Z[, , t] - loff[t]
		} else if (family == "ordinal") {
			# rank-normal start on observed cells; missing cells (every cell of an empty period) get a
			# standard normal draw
			y_top <- if (any(!is.na(Yt))) max(Yt, na.rm = TRUE) else 0
			# categories below 0 (negative values) start at the rank-based scores instead
			Z[, , t] <- if (!any(!is.na(Yt)) || min(Yt, na.rm = TRUE) > -0.5) matrix(
				qnorm((Yt + 0.5) / (y_top + 1)),
				nA,
				nB
			) else matrix(zscores(Yt), nA, nB)
			miss <- is.na(Z[, , t])
			if (any(miss)) Z[, , t][miss] <- stats::rnorm(sum(miss), 0, 1)
		}
	}

	# starting effects, positions and G
	a <- rep(0, nA)
	b <- rep(0, nB)

	U <- .lame_bip_position_start(nA, RA, Tn)
	V <- .lame_bip_position_start(nB, RB, Tn)

	if (RA > 0 && RB > 0) {
		min_rank <- min(RA, RB)
		G <- matrix(0, RA, RB)
		diag(G)[1:min_rank] <- sqrt(unit_var)
	} else {
		G <- matrix(0, max(1, RA), max(1, RB))
	}

	# coefficients and variances
	if (!is.null(Xlist)) {
		p <- dim(Xlist[[1]])[3]
		beta <- rep(0, p)
		# the intercept of a normal or count fit starts at the level of the response (see
		# .lame_level_free): the chain of a response moved by a constant is then the same chain, moved
		if (p > 0 && .lame_level_free(family, intercept)) {
			lev <- mean(Z[is.finite(Y)])
			if (is.finite(lev)) beta[1L] <- lev
		}
	} else {
		beta <- numeric(0)
	}

	# the starting variances are written in the unit of the response (1 where the link fixes the scale)
	sigma2_a <- unit_var
	sigma2_b <- unit_var
	s2 <- unit_var
	rho <- NULL

	list(
		Z = Z,
		a = a,
		b = b,
		U = U,
		V = V,
		G = G,
		beta = beta,
		sigma2_a = sigma2_a,
		sigma2_b = sigma2_b,
		s2 = s2,
		rho = rho
	)
}

# overlay user-supplied start values, checked against the model by .lame_start_vals_model(), on the
# bipartite initialiser's output, in the initialiser's layout
.lame_bip_overlay_start <- function(
	sv,
	start_vals,
	nA,
	nB,
	RA,
	RB,
	N,
	dynamic_ab = FALSE
) {
	if (!is.list(start_vals) || length(start_vals) == 0L) return(sv)
	# a one-period panel may give Z as a matrix
	Z <- start_vals[["Z"]]
	if (!is.null(Z)) sv$Z <- if (length(dim(Z)) == 2L) array(Z, c(nA, nB, 1L)) else Z
	if (!is.null(start_vals[["beta"]])) sv$beta <- start_vals[["beta"]]
	# additive effects: one value per actor, or one per actor and period for a dynamic fit; a static
	# fit takes the actor means of a per-period start
	for (nm in c("a", "b")) {
		x <- start_vals[[nm]]
		if (is.null(x)) next
		if (length(dim(x)) == 2L && !dynamic_ab) x <- rowMeans(x)
		sv[[nm]] <- x
	}
	# latent positions: the initialiser carries one slice per period, so a static matrix is replicated
	# across periods
	for (side in list(list(nm = "U", n = nA, r = RA), list(nm = "V", n = nB, r = RB))) {
		x <- start_vals[[side$nm]]
		if (is.null(x) || side$r == 0L) next
		sv[[side$nm]] <- if (length(dim(x)) == 2L) array(x, c(side$n, side$r, N)) else x
	}
	g <- start_vals[["G"]]
	if (!is.null(g) && RA > 0L && RB > 0L) {
		# a per-period G enters as its period mean
		sv$G <- if (length(dim(g)) == 3L) apply(g, c(1L, 2L), mean) else g
	}
	if (!is.null(start_vals[["s2"]])) sv$s2 <- start_vals[["s2"]]
	Sab <- .lame_bip_sab_start(start_vals[["Sab"]])
	if (!is.null(Sab)) {
		sv$sigma2_a <- Sab[1L, 1L]
		sv$sigma2_b <- Sab[2L, 2L]
	}
	for (nm in c("rho_uv", "sigma_uv", "rho_ab", "sigma_ab")) if (!is.null(start_vals[[nm]])) sv[[nm]] <- start_vals[[nm]]
	sv
}

# the two-mode samplers draw the effects given Sab before they update it, so a start with a zero
# effect variance starts Sab as a cold start does (NULL)
.lame_bip_sab_start <- function(Sab) {
	if (is.null(Sab) || any(diag(Sab) <= 0)) return(NULL)
	Sab
}

#' Convert bipartite list data to array format
#' @return List with components \code{Y}, \code{Xdyad}, \code{Xrow}, \code{Xcol} in array format
#' @noRd
list_to_array_bipartite <- function(
	rowActorSet,
	colActorSet,
	Y_list,
	Xdyad = NULL,
	Xrow = NULL,
	Xcol = NULL
) {
	# the panel stacker shared with the one-mode form (R/support_stack.R)
	.support_stack_panel(rowActorSet, colActorSet, Y_list, Xdyad, Xrow, Xcol, bip = TRUE)
}

# starting positions of one mode of a two-mode panel: n x R x Tn draws N(0, 0.1^2), or an n x 1 x Tn
# zero array when the rank is 0
.lame_bip_position_start <- function(n, R, Tn) {
	if (R > 0) {
		array(rnorm(n * R * Tn, 0, 0.1), c(n, R, Tn))
	} else {
		array(0, c(n, 1, Tn))
	}
}
