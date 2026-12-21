# bootstrap inference for the fast AME estimator (ame_als() / lame_als()), adapted from the social
# influence regression work of Minhas and Hoff (sir::boot_sir(); Minhas and Hoff 2025, Political Analysis)

# internal helpers

# a fresh additive contribution for the full parametric bootstrap: redrawing a and b from Sab per
# replicate gives the intercept and node-covariate standard errors their actor-level component
.ae_boot_draw_ab <- function(object) {
	nr <- object$dims$n_row; nc <- object$dims$n_col
	va <- as.numeric(object$VC["va"])
	vb <- as.numeric(object$VC["vb"])
	cab <- as.numeric(object$VC["cab"])
	if (!is.finite(va)) va <- 0
	if (!is.finite(vb)) vb <- 0
	if (!is.finite(cab)) cab <- 0
	# a cross-sectional fit keeps uncentred effects (its intercept is the population intercept); a
	# longitudinal one centres the draws to its sum-to-zero gauge, so the refit intercept does not
	# absorb identification noise
	centred <- inherits(object, "lame_als")
	ctr <- function(x) if (length(x) > 1L && centred) x - mean(x) else x
	finish <- function(a, b) outer(a, b, "+")
	if (object$symmetric) {
		a <- ctr(stats::rnorm(nr, 0, sqrt(max(va, 0))))
		return(finish(a, a))
	}
	if (identical(object$mode, "bipartite")) {
		a <- ctr(stats::rnorm(nr, 0, sqrt(max(va, 0))))
		b <- ctr(stats::rnorm(nc, 0, sqrt(max(vb, 0))))
		return(finish(a, b))
	}
	# unipartite directed: joint (a_i, b_i) draw preserving cab
	Sab <- matrix(c(va, cab, cab, vb), 2, 2)
	eg <- eigen((Sab + t(Sab)) / 2, symmetric = TRUE)
	eg$values[eg$values < 0] <- 0
	Sroot <- eg$vectors %*% (sqrt(eg$values) * t(eg$vectors))
	ab <- matrix(stats::rnorm(2 * nr), nr, 2) %*% Sroot
	finish(ctr(ab[, 1]), ctr(ab[, 2]))
}

# additive effects of a replicate: actors the original fit left out stay NA, and `ok` is FALSE when
# any other effect is not finite
.ae_boot_effects <- function(fit_b, object) {
	a <- as.numeric(fit_b$a)
	b <- as.numeric(fit_b$b)
	orig_a <- is.na(object$a)
	orig_b <- is.na(object$b)
	a[orig_a] <- NA_real_
	b[orig_b] <- NA_real_
	# every effect the original fit estimates is a finite number in the replicate
	ok <- !anyNA(a[!orig_a]) && !anyNA(b[!orig_b]) && !any(is.infinite(a)) && !any(is.infinite(b))
	list(a = a, b = b, ok = ok)
}

# replicate sd of each column over valid replicates: NA with no value, Inf when a replicate is at the boundary
.ae_boot_col_sd <- function(M, v) {
	apply(M[v, , drop = FALSE], 2, function(x) {
		x <- x[!is.na(x)]
		if (!length(x)) return(NA_real_)
		if (any(is.infinite(x))) return(Inf)
		if (length(x) < 2L) return(NA_real_)
		stats::sd(x)
	})
}

# orthogonal Procrustes rotation R minimizing || M_src R - M_tgt ||
.ae_procrustes <- function(M_src, M_tgt) {
	M <- crossprod(M_src, M_tgt)
	sv <- tryCatch(svd(M), error = .lame_halt_through(function(e) NULL))
	if (!is.null(sv)) return(sv$u %*% t(sv$v))
	# the same rotation as the polar factor M (M'M)^(-1/2)
	eg <- eigen(crossprod(M), symmetric = TRUE)
	keep <- eg$values > max(eg$values) * 1e-12
	M %*% eg$vectors[, keep, drop = FALSE] %*% (t(eg$vectors[, keep, drop = FALSE]) / sqrt(eg$values[keep]))
}

# minimal "prep" list (as .ae_assemble() consumes) from canonical arrays, for ame_als_refit()
.ae_prep_from_canonical <- function(
	Yarr,
	X,
	W_row,
	W_col,
	mode,
	row_names,
	col_names,
	time_names
) {
	d <- dim(Yarr)
	xn <- if (dim(X)[3] > 0 && !is.null(dimnames(X))) {
		dimnames(X)[[3]]
	} else {
		character(0)
	}
	list(
		Yarr = Yarr,
		X = X,
		p_dyad = dim(X)[3],
		x_names_dyad = xn,
		W_row = W_row,
		W_col = W_col,
		nr = d[1],
		nc = d[2],
		Tt = d[3],
		bip = identical(mode, "bipartite"),
		row_names = row_names,
		col_names = col_names,
		time_names = time_names
	)
}

# dynamic refits

# dynamic ALS fits carry time-indexed parameters, so they are refit by the fitter that produced them
.ae_is_dynamic_als <- function(object) {
	inherits(object, "lame_dynamic_als")
}

# whether a fast fit is the empirical-Bayes fit: every fit this release returns carries no
# estimator record; fits of earlier releases record it in fit$bias_correct ("eb" by default), and
# the internal penalised and transform fits record "none"
.ae_fit_eb <- function(object) {
	bc <- object$bias_correct
	is.null(bc) || identical(bc$method, "eb")
}

# the estimator of a fast fit, read where a method needs it: the empirical-Bayes fit of this
# release, and of the releases before it with their default settings. a fit an earlier release
# made with a fast-route setting removed in 1.4.2 stops here, with the advice to refit it
.ae_fit_estimator <- function(object) {
	requested <- object$als_refit$args$bias_correct
	eb <- .ae_fit_eb(object) && (is.null(requested) || identical(requested, "eb")) &&
		(.ae_is_dynamic_als(object) || identical(object$eb$estimator, "variational"))
	if (!eb) .ae_abort_removed_setting()
	"eb"
}

.ae_abort_removed_setting <- function() {
	.lame_abort(
		c(
			"This fit was made with a fast-route estimator setting that lame 1.4.2 removed.",
			"i" = "Refit the model with this release ({.fn ame_als}, {.fn lame_als} or {.code method = \"als\"}); the fit reports a standard error for every estimate."
		),
		class = "lame_als_removed_setting",
		call = NULL
	)
}

# static seed for a dynamic refit: each trajectory collapsed to its time mean (the shape the dynamic
# initialiser expands back into paths); symmetric fits keep their eigenvalue sign pattern
.ae_static_seed <- function(object) {
	# the fitted state behind the report (.ae_product_restore)
	object <- .ae_product_restore(object)
	flatten <- function(x) {
		if (is.null(x) || length(dim(x)) != 3L) return(x)
		out <- apply(x, c(1, 2), mean, na.rm = TRUE)
		out[!is.finite(out)] <- 0
		out
	}
	U <- flatten(object$U)
	V <- flatten(object[["V"]])
	L <- object$L
	if (isTRUE(object$symmetric) && is.null(L) && is.matrix(U) &&
			is.matrix(V) && ncol(U) > 0L) {
		L <- vapply(seq_len(ncol(U)), function(r) {
			cs <- sum(U[, r] * V[, r], na.rm = TRUE)
			if (!is.finite(cs) || cs >= 0) 1 else -1
		}, numeric(1))
	}
	cube <- function(x) if (length(dim(x)) == 3L) x else NULL
	path <- function(x) if (is.matrix(x)) x else NULL
	mu <- object$mu
	coefficients <- object$coefficients
	coef_path <- path(object$coef_path)
	list(
		mu = mu,
		beta = object$beta,
		coefficients = coefficients,
		a = as.numeric(object$a),
		b = as.numeric(object$b),
		U = U,
		V = V,
		L = L,
		G = object[["G"]],
		s2 = object$s2,
		# the trajectories themselves, used by a fitter that can seed paths
		coef_path = coef_path,
		a_path = path(object$a_dynamic),
		b_path = path(object$b_dynamic),
		U_path = cube(object$U),
		V_path = cube(object[["V"]]),
		# what an empirical-bayes fit adds: the levels of the additive paths and
		# the variance components, which a refit starts its updates from
		a_level = object$a_level,
		b_level = object$b_level,
		eb = object$eb
	)
}

# per-slice inputs for a dynamic fitter, rebuilt from the stored canonical arrays (with the
# per-slice actor sets of a changing-composition panel)
.ae_dynamic_refit_data <- function(object, Yarr, Xarr) {
	Tt <- dim(Yarr)[3L]
	rn <- dimnames(Yarr)[[1L]] %||% object$row_names
	cn <- dimnames(Yarr)[[2L]] %||% object$col_names
	tn <- dimnames(Yarr)[[3L]] %||% object$time_names
	changing <- isTRUE(object$changing_composition)
	row_pres <- object$row_listed %||% object$row_presence %||% object$actor_presence
	col_pres <- object$col_listed %||% object$col_presence %||% object$actor_presence
	p <- if (!is.null(Xarr) && length(dim(Xarr)) == 4L) dim(Xarr)[3L] else 0L
	xn <- if (p > 0L) dimnames(Xarr)[[3L]] else NULL
	Ylist <- vector("list", Tt)
	Xlist <- if (p > 0L) vector("list", Tt) else NULL
	for (t in seq_len(Tt)) {
		ri <- if (changing && !is.null(row_pres)) {
			which(row_pres[, t])
		} else seq_len(dim(Yarr)[1L])
		ci <- if (changing && !is.null(col_pres)) {
			which(col_pres[, t])
		} else seq_len(dim(Yarr)[2L])
		Ylist[[t]] <- matrix(
			Yarr[ri, ci, t],
			length(ri),
			length(ci),
			dimnames = list(rn[ri], cn[ci])
		)
		if (p > 0L) {
			Xlist[[t]] <- array(
				Xarr[ri, ci, , t],
				dim = c(length(ri), length(ci), p),
				dimnames = list(rn[ri], cn[ci], xn)
			)
		}
	}
	names(Ylist) <- tn
	if (!is.null(Xlist)) names(Xlist) <- tn
	list(Y = Ylist, Xdyad = Xlist)
}

# the data fingerprint of a refit (update() checks the saved call against it, R/update.ame.R): the
# refit fit's own on its data, and on new data a print of those, which the saved call does not name
.ae_refit_print <- function(object, Y_new, X_new) {
	if (is.null(Y_new) && is.null(X_new)) return(object[["data_print", exact = TRUE]])
	tryCatch(.lame_data_print(list(Y = if (is.null(Y_new)) object$Y else Y_new, Xdyad = if (is.null(X_new)) object[["X"]] else X_new)),
		error = .lame_halt_through(function(e) NULL))
}

# Y_new or X_new of a refit given as a list of periods (the form the fitters take) or as a named array
# of the fit's form is put on the fit's canonical grid: periods by the fit's period names where it
# carries them, else by position;
# actors by name, unnamed ones by the data's actor grid as given at fit time (R14); actors the fit left
# out are not used. Other forms pass unchanged
.ae_refit_canon <- function(object, x, design = FALSE) {
	if (is.null(x) || is.data.frame(x)) return(x)
	arg <- if (design) "X_new" else "Y_new"
	ref <- if (design) object[["X"]] else object$Y
	d <- dim(ref)
	k <- length(d)
	Tt <- d[k]
	# one network of a one-period fit is placed as a list of one period; so is the matrix of its one covariate,
	# the form the fit took it in
	if (!is.list(x)) {
		one_covariate <- design && d[3L] == 1L && length(dim(x)) == 2L
		if (Tt == 1L && (length(dim(x)) == k - 1L || one_covariate)) {
			x <- list(x)
		} else {
			if (!identical(as.integer(dim(x)), as.integer(d))) {
				.lame_abort(c(
					"{.arg {arg}} must be an array of the fit's form ({paste(d, collapse = ' x ')}) or a list of its periods.",
					"x" = "It is {if (is.null(dim(x))) paste('a vector of length', length(x)) else paste(dim(x), collapse = ' x ')}."
				), class = "lame_bad_argument")
			}
			# a bootstrap replicate (.ae_boot_refit) is the fit's grid as it stands
			if (isTRUE(attr(x, "lame_grid"))) {
				attr(x, "lame_grid") <- NULL
				return(x)
			}
			# an array of the fit's form: a dimension without names is the fit's own, in its order;
			# actors, covariates or periods named otherwise are placed by those names, as a list is
			dn <- dimnames(x) %||% vector("list", k)
			dr <- dimnames(ref) %||% vector("list", k)
			for (j in seq_len(k)) if (is.null(dn[[j]])) dn[j] <- list(dr[[j]])
			dimnames(x) <- unname(dn)
			if (identical(unname(dn), unname(dr))) return(x)
			x <- .lame_array_periods(x, k)
		}
	}
	tn <- dimnames(ref)[[k]] %||% object$time_names
	if (length(x) != Tt) {
		.lame_abort(c(
			"{.arg {arg}} has {length(x)} period{?s}; the fit has {Tt}.",
			"i" = "A refit keeps the fit's periods; fit the new panel with {.fn lame} and {.code method = \"als\"}."
		), class = "lame_refit_periods")
	}
	nx <- names(x)
	if (!is.null(nx) && !is.null(tn) && all(nx %in% tn)) {
		if (anyDuplicated(nx) || !setequal(nx, tn)) {
			.lame_abort("{.arg {arg}} must name each of the fit's periods once: {.val {tn}}.", class = "lame_refit_periods")
		}
		x <- x[tn]
	}
	x <- .lame_newdata_kept(.ae_newdata_name_unnamed(unname(x), object), object$dropped_actors)
	rn <- dimnames(ref)[[1L]]
	cn <- dimnames(ref)[[2L]]
	out <- array(NA_real_, dim = d, dimnames = dimnames(ref))
	for (t in seq_len(Tt)) {
		m <- x[[t]]
		if (is.data.frame(m)) m <- as.matrix(m)
		dm <- dim(m)
		if (design && length(dm) == 2L && d[3L] == 1L) {
			m <- array(m, c(dm, 1L), dimnames = c(dimnames(m) %||% list(NULL, NULL), list(dimnames(ref)[[3L]])))
			dm <- dim(m)
		}
		if (length(dm) != k - 1L || (design && dm[3L] != d[3L])) {
			.lame_abort(c(
				"Period {t} of {.arg {arg}} is not {if (design) 'an actor by actor by covariate array' else 'an actor by actor matrix'} of the fit's form.",
				"i" = "The fit holds {d[1L]} by {d[2L]}{if (design) paste0(' by ', d[3L]) else ''} per period."
			), class = "lame_refit_form")
		}
		r <- rownames(m) %||% (if (dm[1L] == d[1L]) rn)
		cc <- colnames(m) %||% (if (dm[2L] == d[2L]) cn)
		if (is.null(r) || is.null(cc) || is.null(rn) || is.null(cn)) {
			if (dm[1L] != d[1L] || dm[2L] != d[2L]) {
				.lame_abort(c(
					"Period {t} of {.arg {arg}} is {dm[1L]} by {dm[2L]}; the fit holds {d[1L]} by {d[2L]} actors.",
					"i" = "Name its actors, or fit the new network with {.fn lame} and {.code method = \"als\"}."
				), class = "lame_refit_actors")
			}
			r <- seq_len(d[1L])
			cc <- seq_len(d[2L])
		} else {
			new <- union(setdiff(r, rn), setdiff(cc, cn))
			if (length(new)) {
				.lame_abort(c(
					"{.arg {arg}} holds actor{?s} the fit does not: {.val {new}}.",
					"i" = "A refit keeps the fit's actors; fit the new network with {.fn lame} and {.code method = \"als\"}."
				), class = "lame_refit_actors")
			}
		}
		if (design) {
			vn <- dimnames(m)[[3L]]
			vr <- dimnames(ref)[[3L]]
			if (!is.null(vn) && !is.null(vr)) {
				# the covariates by name (as the fit was given them, or as it reports them) or by
				# position, as predict() reads a newdata (.lame_dyad_slice_index)
				at <- tryCatch(.lame_dyad_slice_index(vn, vr), lame_newdata_covariates = function(e) NULL)
				if (is.null(at)) {
					.lame_abort("{.arg {arg}} must hold the fit's covariates {.val {sub('_dyad$', '', vr)}}.", class = "lame_refit_form")
				}
				m <- m[, , at, drop = FALSE]
			}
			out[r, cc, , t] <- m
		} else {
			out[r, cc, t] <- m
		}
	}
	out
}

# Y_new with the cells the fit left out for a missing covariate (fit$cov_na_cells) unobserved
.ae_refit_mask <- function(object, Y) {
	cells <- object[["cov_na_cells", exact = TRUE]]
	if (is.null(Y) || is.null(cells) || !nrow(cells)) return(Y)
	one <- is.matrix(Y)
	if (one) Y <- array(Y, c(dim(Y), 1L), dimnames = c(dimnames(Y) %||% list(NULL, NULL), list(NULL)))
	if (length(dim(Y)) != 3L) return(Y)
	ref <- dimnames(object$Y)
	dn <- dimnames(Y) %||% vector("list", 3L)
	same <- identical(dim(Y), dim(object$Y))
	for (k in 1:3) if (is.null(dn[[k]]) && same) dn[[k]] <- ref[[k]]
	if (is.null(dn[[3L]]) && dim(Y)[3L] == length(object$time_names)) dn[[3L]] <- object$time_names
	at <- cbind(match(cells[, "row"], dn[[1L]]), match(cells[, "col"], dn[[2L]]), match(cells[, "time"], dn[[3L]]))
	at <- at[stats::complete.cases(at), , drop = FALSE]
	Y[at] <- NA
	if (one) Y[, , 1L] else Y
}

# warm restart of a dynamic als fit: the fitter that produced it, run on the
# same configuration and seeded from the stored trajectories
.ae_dynamic_refit <- function(
	object,
	Y_new = NULL,
	X_new = NULL,
	max_iter = NULL,
	tol = NULL,
	verbose = FALSE
) {
	# the fitted state behind the report (.ae_product_restore)
	object <- .ae_product_restore(object)
	cfg <- object$als_refit
	if (is.null(cfg) || is.null(cfg$args) || is.null(cfg$fitter)) {
		.lame_abort(c(
			"This dynamic ALS fit does not carry the arguments a refit needs.",
			"i" = "Refit the model with the current version of {.fn lame} before refitting or bootstrapping it."
		))
	}
	fitter <- switch(
		cfg$fitter,
		lame_dynamic_als = lame_dynamic_als,
		.lame_abort("Unknown dynamic ALS fitter {.val {cfg$fitter}}.")
	)
	Yarr <- if (is.null(Y_new)) object$Y else Y_new
	Xarr <- if (is.null(X_new)) object[["X"]] else X_new
	dat <- .ae_dynamic_refit_data(object, Yarr, Xarr)
	args <- cfg$args
	# a fit asked for the default estimator by name (bias_correct = "eb") is refit with the default
	if (identical(args$bias_correct, "eb")) args["bias_correct"] <- list(NULL)
	args$Y <- dat$Y
	args$Xdyad <- dat$Xdyad
	args$verbose <- isTRUE(verbose)
	args$stability <- "none"
	args$seed <- cfg$seed
	# on its own data a dynamic fit is refit from its state (a fixed point stays where it is); on new data it is
	# fitted as a direct fit of that data is, from the default start: the state of other data can lead the
	# dynamic route to another fixed point (a binary panel: product sd 0 from the state, 0.21 direct, 0.23 by
	# the sampler)
	own_data <- is.null(Y_new) && is.null(X_new)
	args$start <- if (own_data) .ae_static_seed(object)
	# a fit that retired factor columns (fit$eb$retirement) is refit at the rank it kept, where its state is
	if (own_data && !is.null(object$eb$retirement) && !is.null(object$R)) {
		args$R <- as.integer(object$R)
		if (!is.null(args$R_row)) args$R_row <- as.integer(.ae_default(object$R_row, object$R))
		if (!is.null(args$R_col)) args$R_col <- as.integer(.ae_default(object$R_col, object$R))
		if (args$R == 0L) args$dynamic_uv <- FALSE
	}
	# a symmetric fit saved before 1.4.3 kept its Xcol covariates apart (W_col) and is refit so
	if (isTRUE(object$symmetric) && !is.null(object$W_col)) args$sym_node_legacy <- TRUE
	if ("bootstrap" %in% names(formals(fitter))) args$bootstrap <- 0L
	if (!is.null(max_iter)) args$max_iter <- max_iter
	if (!is.null(tol)) args$tol <- tol
	out <- do.call(fitter, args)
	out$call <- object$call
	out <- .ae_refit_stamp(out, object, Y_new, X_new)
	out
}

# warm-start refit

#' Refit a fast AME model with a warm start
#'
#' @description
#' Refits the model of an existing \code{ame_als} fit with that fit's own
#' estimator, initialised (\dQuote{warm-started}) from its estimates. This is the
#' workhorse of \code{\link{ame_als_bootstrap}}: every bootstrap replicate
#' is refit from the original point estimate rather than from a cold random
#' start, which prevents replicates from converging to different local optima
#' or rotations and is essential for meaningful bootstrap standard errors.
#'
#' @details
#' A fit of \code{\link{ame_als}} or \code{\link{lame_als}} is refit with the
#' empirical-Bayes estimator of \code{\link{ame_als}}: its variational iteration
#' starts at the fit's own variational state, on the same actors and at the same
#' rank, without a new posterior mode (a count fit first finds the noise variance
#' of the new data by a local search of the Laplace marginal likelihood of its
#' mode about the fit's value). Each bootstrap replicate is warm-started from the
#' original point estimate.
#' A refit that settles with factor columns that carry no product follows the rule
#' of a fit (\code{\link{ame_als}}): the next rank down is fitted from the
#' posterior mode of the new data until a rank holds all its columns, so the refit's
#' \code{R} may be below the fit's, with the record in \code{eb$retirement}.
#'
#' A fit from one of the dynamic ALS routes (\code{lame(..., method = "als")}
#' with \code{dynamic_uv}, \code{dynamic_ab} or \code{dynamic_beta}) stores
#' trajectories rather than a single
#' value per parameter. Such a fit is refit through the dynamic fitter that
#' produced it, seeded from the stored trajectories on its own data and from the
#' default start on new data (as a direct fit of that data), and the result is
#' again a dynamic fit of the same class.
#'
#' On its own data a fit is refit from its estimates. On new data (\code{Y_new}
#' or \code{X_new}) the refit is the fit of that data: a static fit starts
#' where a fit of that data starts, at the posterior mode of the new data at the
#' rank \code{object} was asked for, and starts from its estimates only when
#' that start does not settle; a dynamic fit starts from its default start.
#'
#' A refit that does not settle is returned at its last iterate with the
#' warning of an unsettled fit (class \code{"lame_als_unsettled"}, record in
#' \code{fit$eb$unsettled}) where the fit itself would be: when \code{object}
#' was returned so, or at rank 0; otherwise it stops with the reason.
#'
#' A fit saved by an earlier release with a fast-route estimator setting that
#' this release no longer has stops with an error of class
#' \code{"lame_als_removed_setting"}; refit the model with \code{\link{ame_als}},
#' \code{\link{lame_als}} or \code{lame(..., method = "als")}.
#'
#' @param object an \code{ame_als} object supplying the warm-start values
#'   (\code{mu}, \code{beta}, \code{a}, \code{b}, \code{U}, \code{V}) and the
#'   model configuration (\code{family}, \code{mode}, \code{symmetric},
#'   \code{R}).
#' @param Y_new optional outcome to refit on: a canonical array
#'   \code{[n_row, n_col, T]}, a list of \code{T} period matrices as
#'   \code{\link{lame}} takes them, or one matrix for a fit of one network. A list or an array named by the fit's
#'   periods is placed by period name, an unnamed one by position; actors are placed by name, and
#'   unnamed ones on the data's actor grid as given at fit time. Actors the fit
#'   left out are not used; actors or periods the fit does not hold are refused
#'   (classes \code{"lame_refit_actors"}, \code{"lame_refit_periods"}).
#'   Cells the fit left out for a missing covariate stay out when
#'   \code{X_new} is not given. Defaults to \code{object$Y}.
#' @param X_new optional design: a canonical array \code{[n_row, n_col, p, T]},
#'   or a list of \code{T} arrays \code{[n_row, n_col, p]} (matrices where the
#'   fit has one covariate; a fit of one network also takes its one array or
#'   matrix), placed as \code{Y_new} is. Defaults to \code{object$X}.
#' @param max_iter iteration budget (default 30), used as
#'   \code{max(max_iter, 50)} in the budgets of the variational stage that
#'   \code{\link{ame_als}} describes; the posterior modes of a count fit take at
#'   most \code{max_iter} reweighting steps. On the dynamic route, left
#'   unset it keeps the original fit's iteration budget.
#' @param tol convergence tolerance (default \code{1e-5}). On the dynamic
#'   route, left unset it keeps the original fit's tolerance.
#' @param verbose logical; print progress (default \code{FALSE}).
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#'
#' @return An object of class \code{"ame_als"}; see \code{\link{ame_als}}. Its \code{call}
#'   is the call of \code{object} and its arguments are those of \code{object} with
#'   the new data in their place, so \code{\link{update.ame_als}} of a refit fits
#'   that call on the refit's data: a fit from the default starting values, where
#'   the refit starts from the estimates of \code{object}.
#'
#' @references
#' Minhas, S. and Hoff, P. D. (2025). Decomposing Network Dynamics: Social
#' Influence Regression. \emph{Political Analysis}. The iterative block
#' coordinate descent estimator refit here originates with that work
#' (implemented in \code{sir::sir_alsfit()}).
#'
#' @seealso \code{\link{ame_als}}, \code{\link{ame_als_bootstrap}}.
#'
#' @examples
#' # a network with one multiplicative dimension
#' set.seed(1)
#' u <- rnorm(20); v <- rnorm(20)
#' Y <- outer(u, v) + matrix(rnorm(400), 20, 20); diag(Y) <- NA
#' fit <- ame_als(Y, R = 1, family = "normal", verbose = FALSE)
#' refit <- ame_als_refit(fit, verbose = FALSE)
#' coef(refit)
#'
#' @author Cassy Dorff, Shahryar Minhas, Tosin Salau
#' @export
ame_als_refit <- function(
	object,
	Y_new = NULL,
	X_new = NULL,
	max_iter = 30,
	tol = 1e-5,
	verbose = FALSE,
	...
) {
	.lame_refuse_dots(as.list(match.call(expand.dots = FALSE)$...), "ame_als_refit")
	# argument checks (R/check_args.R)
	if (!is.null(Y_new)) .chk_network(Y_new)
	.chk_newdata(X_new)
	.chk_count(max_iter, min = 1)
	.chk_number(tol, lower = 0, lower_open = TRUE)
	.chk_flag(verbose)
	if (!inherits(object, "ame_als")) {
		.lame_abort("{.arg object} must be an {.cls ame_als} object.")
	}
	.ae_fit_estimator(object)
	# update() of the refit fits the call of the fit on the data as given here (.ae_refit_values)
	refit_vals <- .ae_refit_values(object, Y_new, X_new)
	as_given <- local({
		vals <- refit_vals
		model <- .lame_record(object)[["model"]]
		function(out) {
			out$call_values <- vals
			# a refit is a fit of the same model: its record is written anew, on the data it was refitted to
			.lame_record_fast(out, dcor = model[["dcor"]], prior = model[["prior"]])
		}
	})
	# a refit keeps the orientation of its fit (R/ame_als_orientation.R)
	hold_old <- .ae_orient$hold
	.ae_orient$hold <- TRUE
	on.exit(.ae_orient$hold <- hold_old, add = TRUE)
	# new data given as a list of periods is put on the fit's grid; on the fit's own design, the cells
	# the fit left out for a missing covariate stay out
	Y_new <- .ae_refit_canon(object, Y_new)
	X_new <- .ae_refit_canon(object, X_new, design = TRUE)
	if (is.null(X_new)) Y_new <- .ae_refit_mask(object, Y_new)
	# on new data a static fit is refit as the fit of that data: the call of the fit on it, which is what
	# update() of the refit fits. Its own state can end at another fixed point (20 of 160 reviewer cells:
	# another rank, or fitted values 1 to 2.6 sd apart); a bootstrap replicate has its own check starts
	# (lame.refit_warm, .ae_boot_refit), and a fit with no call to repeat is refit from its state below
	# (new data placed on the fit's grid and named as its own; the fit's own data given anew is its own data)
	own <- identical(as.vector(Y_new %||% object$Y), as.vector(object$Y)) &&
		identical(as.vector(X_new %||% object[["X"]]), as.vector(object[["X"]]))
	if ((!is.null(Y_new) || !is.null(X_new)) && !own && !.ae_is_dynamic_als(object) &&
			!isTRUE(getOption("lame.refit_warm", FALSE))) {
		# a fit that dropped actors without an observed cell pairs new covariates with its own network, which
		# no longer holds them (the call's network does)
		Y_direct <- if (is.null(Y_new) && length(object$dropped_actors)) object$Y else Y_new
		direct <- .ae_refit_direct(object, .ae_refit_values(object, Y_direct, X_new), max_iter, tol, missing(max_iter), missing(tol))
		if (!is.null(direct)) {
			direct$call <- object$call
			direct$data_print <- .ae_refit_print(object, Y_new, X_new)
			return(as_given(direct))
		}
	}
	# a two-mode fit transposed to the user's orientation is refit in its canonical orientation, on the
	# new data transposed, and the refit transposed back
	if (!is.null(object$orientation)) {
		args <- list(
			object = .ae_orient_canonical(object),
			Y_new = .ae_orient_t(Y_new),
			X_new = .ae_orient_t(X_new),
			verbose = verbose
		)
		if (!missing(max_iter)) args$max_iter <- max_iter
		if (!missing(tol)) args$tol <- tol
		out <- .ae_orient_back(do.call(ame_als_refit, args), object)
		out$data_print <- .ae_refit_print(object, Y_new, X_new)
		return(as_given(out))
	}
	# restore a withheld product to its variational means, where the refit starts
	object <- .ae_product_restore(object)
	if (.ae_is_dynamic_als(object)) {
		# a dynamic fit is refit dynamically: the static block coordinate
		# descent has no time dimension to put the trajectories in
		out <- .ae_dynamic_refit(
			object,
			Y_new = Y_new,
			X_new = X_new,
			max_iter = if (missing(max_iter)) NULL else max_iter,
			tol = if (missing(tol)) NULL else tol,
			verbose = verbose
		)
		if (verbose) {
			cli::cli_text("Warm-start refit (dynamic): converged = {.val {out$converged}} ({out$iterations} iter)")
		}
		return(as_given(out))
	}
	Yarr <- if (is.null(Y_new)) object$Y else Y_new
	X <- if (is.null(X_new)) object[["X"]] else X_new
	# accept a plain matrix for a cross-sectional refit (canonical form is 3-D)
	if (is.matrix(Yarr)) {
		Yarr <- array(Yarr, dim = c(nrow(Yarr), ncol(Yarr), 1L))
	}
	if (is.matrix(X)) {
		X <- array(X, dim = c(nrow(X), ncol(X), 1L, 1L))
	}

	prep <- .ae_prep_from_canonical(
		Yarr,
		X,
		object$W_row,
		object$W_col,
		object$mode,
		object$row_names,
		object$col_names,
		object$time_names
	)

	same_data <- isTRUE(object$converged) && identical(dim(Yarr), dim(object$Y)) &&
		identical(as.vector(Yarr), as.vector(object$Y)) &&
		identical(as.vector(X), as.vector(object[["X"]]))
	# the refit runs in the unit of these covariates, from the fit carried there, and is returned for the
	# covariates as given (.ae_prep_unit(), R/ame_als_rescale.R)
	x_unit <- .ae_prep_unit(prep, isTRUE(object$symmetric))
	prep <- x_unit$prep
	x_unit <- x_unit$unit
	object_given <- object
	object <- .ae_fit_to_work(object, x_unit)

	# init$beta holds the dyadic coefficients only (the head of object$beta); node-covariate
	# coefficients are recovered in .ae_assemble()
	init <- list(
		mu = object$mu,
		beta = object$beta[seq_len(prep$p_dyad)],
		a = .ae_na_zero(object$a),
		b = .ae_na_zero(object$b),
		U = object$U,
		V = object[["V"]],
		L = object$L
	)
	# an empirical-Bayes count fit starts its lognormal variance at the fitted value
	if (identical(object$family, "poisson") && !is.null(object$eb$ve)) init$ve <- object$eb$ve

	lrm <- .ae_default(object$lowrank_method, "mm")
	lsv <- .ae_default(object$linear_solver, "eigen")
	# a normal fit is refit with the estimator of ame_als_gauss.R
	if (identical(object$family, "normal") && is.null(object$link)) object$link <- "identity"

	prep$Yarr <- .ae_check_als_response(prep$Yarr, object$family)
	# an empirical-Bayes fit is refit with its own estimator: every actor stays in (the penalty keeps
	# effects finite) and the actor-effect covariance starts from the fit's
	ab_prior <- .ae_eb_prior(
		prep,
		isTRUE(object$symmetric),
		object$family,
		s20 = object$eb$ve_prior[["s20"]],
		nu0 = object$eb$ve_prior[["nu0"]]
	)
	if (is.matrix(object$eb$sab) && all(dim(object$eb$sab) == dim(ab_prior$sab))) {
		ab_prior$sab <- object$eb$sab
	}
	# a variational fit is refit with its own estimator from its own variational state; the Laplace
	# evidence is formed unless lame.refit_evidence is FALSE (bootstrap replicates), and a converged
	# fit refit on its own data keeps its noise variance
	vb <- .ae_mf_refit(
		prep,
		object,
		ab_prior,
		object$link,
		max_iter,
		tol,
		mode_args = if (isTRUE(getOption("lame.refit_evidence", TRUE)))
			list(lowrank_method = lrm, linear_solver = lsv),
		ve_hold = same_data
	)
	# on new data the refit is the fit of that data: it starts where a fit of that data starts, at its own
	# posterior mode at the rank the fit was asked for, and the state of the fit is kept only when that start
	# does not settle. The state of other data can end at another fixed point (a symmetric normal panel of
	# 11 actors: rank 0 from the state, RSS 64.1; rank 1 from the mode, RSS 25.6, as the direct fit and the
	# sampler; 20 of 160 reviewer cells with another rank or fitted values 1 to 2.6 sd apart). A bootstrap
	# replicate has its own check starts (lame.refit_warm, .ae_boot_refit)
	if ((!is.null(Y_new) || !is.null(X_new)) && !same_data && !isTRUE(getOption("lame.refit_warm", FALSE))) {
		vb_mode <- tryCatch(
			.ae_mf_refit(prep, object, ab_prior, object$link, max_iter, tol,
				mode_args = list(lowrank_method = lrm, linear_solver = lsv),
				R_start = as.integer(.ae_default(object$R_requested, object$R))),
			error = .lame_halt_through(function(e) NULL)
		)
		if (!is.null(vb_mode) && isTRUE(vb_mode$converged)) vb <- vb_mode
	}
	# the rank the refit kept: that of the fit unless columns carried no product on the new data (.ae_mf_refit)
	R_kept <- .ae_fit_rank(vb$fit)
	# a refit that does not settle is returned at its last iterate, with the warning of an unsettled fit, where
	# the fit itself would be (.ae_retire_fit): a fit returned so, or one with no lower rank left
	unsettled <- NULL
	if (!isTRUE(vb$converged)) {
		if (is.null(object$eb$unsettled) && R_kept > 0L) .ae_mf_refuse(vb$record, R_kept)
		unsettled <- list(
			rank = R_kept,
			iterations = vb$record$iterations,
			stage = "variational refinement",
			termination = vb$record$termination,
			elbo = vb$record$elbo
		)
	}
	out <- .ae_assemble(
		vb$fit,
		prep,
		object$family,
		object$mode,
		object$symmetric,
		R_kept,
		object$longitudinal,
		# the refit is a fit of the same call, as on the dynamic route (.ae_dynamic_refit)
		call = object$call,
		Zwork = vb$Z,
		link = object$link,
		Wobs = vb$W
	)
	out$objective <- vb$objective
	out$irls_iterations <- vb$irls_iters
	out$irls_diagnostics <- list(
		pass = vb$converged,
		stage = "variational",
		termination = vb$record$termination
	)
	out$iterations <- vb$irls_iters
	out$gaussian_diagnostics <- vb$fit$gaussian_diagnostics
	out$lowrank_method <- lrm
	out$meta$lowrank_method <- lrm
	out$non_normal_method <- "irls"
	out$link <- object$link
	out$linear_solver <- lsv
	out$obs_weights <- vb$W
	out <- .ae_refit_retirement(out, object, vb)
	if (!is.null(unsettled)) {
		out <- .ae_mark_unsettled(out, unsettled, object$family)
		.ae_warn_unsettled(unsettled, !isTRUE(is.finite(out$eb$log_marginal)))
	}
	out <- .ae_fit_as_given(out, x_unit)
	out <- as_given(.ae_refit_stamp(out, object_given, Y_new, X_new))

	if (verbose) {
		cli::cli_text("Warm-start refit: converged = {.val {out$converged}} ({vb$fit$iterations} iter)")
	}
	# a one-mode fit reports its coefficients in the samplers' order, as the fit refit does
	.ae_report_order(out)
}

# the retirement record of a refit: the fit's own, and the steps down in rank the refit took where columns
# carried no product on its data (.ae_mf_refit), with the rank the refit kept. a fit of a build before 1.4.5
# is refit at the rank it was fitted at (the columns its report dropped are restored first), so the entries
# of that report leave its record
.ae_refit_retirement <- function(out, object, vb) {
	ret <- object$eb$retirement
	down <- vb$no_product
	if (is.null(ret) && !length(down)) return(out)
	if (is.null(ret)) ret <- list(requested_rank = object$R, steps = list())
	ret$dropped <- ret$empty_columns <- ret$fitted_rank <- NULL
	ret$steps <- c(Filter(function(st) !identical(st$refit, FALSE), ret$steps), down)
	ret$effective_rank <- .ae_fit_rank(vb$fit)
	ret$settled <- isTRUE(vb$converged)
	out$R_requested <- object$R_requested %||% ret$requested_rank
	# a refit at the rank asked for, of a fit whose record held only the columns its report dropped, has none
	if (!length(ret$steps) && identical(as.integer(ret$effective_rank), as.integer(ret$requested_rank))) {
		out$eb$retirement <- NULL
		out$R_requested <- object$R_requested
		return(out)
	}
	out$eb$retirement <- ret
	out
}

# bootstrap

# draw on the stated response scale, with independent cells in bipartite networks even when the
# two actor sets have equal size
.ae_boot_draw_response <- function(object, ez, rho, s2) {
	nr <- nrow(ez)
	nc <- ncol(ez)
	draw_normal <- function(eta, variance) {
		if (identical(object$mode, "bipartite")) {
			eta + matrix(stats::rnorm(nr * nc, sd = sqrt(variance)), nr, nc)
		} else simZ(eta, rho, variance)
	}
	if (identical(object$family, "normal")) {
		return(draw_normal(ez, s2))
	}
	if (identical(object$family, "poisson")) {
		z_lat <- if (is.finite(s2) && s2 > 0) draw_normal(ez, s2) else ez
		return(matrix(stats::rpois(nr * nc, .als_pois_rate(z_lat)), nr, nc))
	}
	eta <- if (identical(object$link, "logit")) {
		stats::qnorm(stats::plogis(ez, log.p = TRUE), log.p = TRUE)
	} else ez
	1 * (draw_normal(eta, 1) > 0)
}

# replicate accounting, single-replicate refits and checks on the replicate distribution

# fewest replicates. The ends of a level-`level` interval from B replicates are the (B + 1) p-th
# ordered replicates (.ae_boot_quantile, type 6), p = (1 - level) / 2: they are the smallest and largest
# replicate unless (1 - level) / 2 * (B + 1) >= 1, that is B >= 2 / (1 - level) - 1, 39 at 95%.
# `bootstrap = N` and ame_als_bootstrap(R = N) take at least 40 replicates, of which at least 39 stay valid
.ae_boot_level_need <- function(level) as.integer(ceiling(2 / (1 - level) - 1e-9)) - 1L
.ae_boot_min_requested <- 40L

# share of the requested replicates that may be dropped before the bootstrap is refused; 5 percent
# keeps a 95% percentile interval at 90% or more in the worst case
.ae_boot_max_fail <- 0.05

# separation of adjacent singular values (eigenvalues for symmetric fits), in bootstrap sds of the gap,
# below which the columns rotate between replicates and get no column-wise standard error
.ae_boot_sv_z <- 5

# a bootstrap of fewer than .ae_boot_min_requested replicates is refused; `arg` names the argument
.ae_check_bootstrap_n <- function(n, arg = "bootstrap", call = parent.frame()) {
	min_req <- .ae_boot_min_requested
	if (n > 0L && n < min_req) {
		need <- .ae_boot_level_need(0.95)
		.lame_abort(
			c(
				"{.arg {arg}} = {n} is below the minimum of {.val {min_req}} replicates.",
				"x" = "The ends of a 95% interval from B replicates are the (B + 1) x 0.025-th smallest and largest replicates: below B = {need} they are the smallest and largest replicate themselves. {min_req} leaves room for a replicate that cannot be refit.",
				"i" = if (arg == "bootstrap") {
					"Use {.code bootstrap = 200}, any value of at least {.val {min_req}}, or {.code bootstrap = 0} for the fit with its analytic standard errors."
				} else "Use {.code {arg} = 200}, or any value of at least {.val {min_req}}."
			),
			class = "lame_als_bootstrap_replicates",
			call = call
		)
	}
	invisible(n)
}

# a level asked of a bootstrap of n valid replicates: refused when its ends would be the smallest and
# largest replicate, with the number of replicates the level needs and the highest level n supports
# (`arg` names the level argument; NULL where the level is fixed, as in summary())
.ae_boot_check_level <- function(n, level, arg = "level", call = parent.frame()) {
	need <- .ae_boot_level_need(level)
	if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n >= need) return(invisible(NULL))
	top <- floor(1000 * (1 - 2 / (n + 1))) / 1000
	.lame_abort(
		c(
			"A {100 * level}% interval needs at least {need} bootstrap replicates; this bootstrap has {n}.",
			"x" = "With fewer, its ends are the smallest and largest replicate: (1 - level) / 2 x (B + 1) must be at least 1.",
			"i" = if (is.null(arg)) {
				"Rerun the bootstrap with {.code bootstrap = {max(need + 1L, .ae_boot_min_requested)}} or more replicates."
			} else "Ask {.arg {arg}} = {top} or lower, or rerun the bootstrap with {.code bootstrap = {max(need + 1L, .ae_boot_min_requested)}} or more replicates."
		),
		class = "lame_als_bootstrap_replicates",
		call = call
	)
}

# objective that compares two refits of one replicate: the penalised IRLS deviance, or the Gaussian
# residual sum of squares
.ae_boot_objective <- function(fit) {
	obj <- fit$objective
	if (is.null(obj) || !is.finite(obj)) obj <- fit$raw$deviance
	if (is.null(obj) || !is.finite(obj)) obj <- fit$deviance
	if (is.null(obj)) NA_real_ else as.numeric(obj)
}

# what the refit of a replicate checks the point estimate's optimum against
.ae_boot_optimum_check <- "none: an empirical-Bayes refit starts from the variational state of the fit"

# the arguments a refit carries (R49): those of the fit, with the data the refit was given in their
# place, in the form the call of the fit takes, so that update() of the refit fits that call on the
# refit's data
.ae_refit_values <- function(object, Y_new, X_new) {
	vals <- object[["call_values", exact = TRUE]]
	if (!is.list(vals)) return(NULL)
	if (!is.null(Y_new)) vals["Y"] <- list(.ae_refit_entry_form(object, Y_new, FALSE))
	if (!is.null(X_new)) vals["Xdyad"] <- list(.ae_refit_entry_form(object, X_new, TRUE))
	vals
}

# new data of a refit in the form the call of the fit takes. A fit of one network (ame_als(), ame())
# takes the network and its covariates themselves: a list of one period, or an array of the fit's
# form with one period, is that period. A panel fit takes periods: one network given to a panel of one
# period is that period, under its name
.ae_refit_entry_form <- function(object, x, design) {
	if (is.data.frame(x)) return(x)
	# the dimensions of one period: a network has two, its covariates three
	k <- if (design) 3L else 2L
	head <- if (is.call(object$call)) .lame_call_fn(object$call) else ""
	panel <- if (nzchar(head)) head %in% c("lame", "lame_als") else inherits(object, "lame_als")
	listed <- is.list(x) && is.null(dim(x))
	if (!panel) {
		if (listed && length(x) == 1L) x <- x[[1L]]
		d <- dim(x)
		if (length(d) == k + 1L && d[k + 1L] == 1L) x <- array(x, d[seq_len(k)], dimnames = dimnames(x)[seq_len(k)])
		return(x)
	}
	if (!listed && length(dim(x)) == k && dim(object$Y)[3L] == 1L) {
		x <- stats::setNames(list(x), dimnames(object$Y)[[3L]] %||% object$time_names)
	}
	x
}

# what a refit `out` takes over: its data fingerprint and the fit's actors: the data's grid, the actors
# left out and, on the fit's own design, the cells left out for a missing covariate
.ae_refit_stamp <- function(out, object, Y_new, X_new) {
	out$data_print <- .ae_refit_print(object, Y_new, X_new)
	out$input_grid <- object[["input_grid", exact = TRUE]]
	if (is.null(out$dropped_actors)) out$dropped_actors <- object$dropped_actors
	if (is.null(X_new)) out$cov_na_cells <- object[["cov_na_cells", exact = TRUE]]
	out
}

# the fit of new data by the call of the fit (`vals`, .ae_refit_values()): NULL for a fit that carries no call
# to repeat (one made before 1.4.5). max_iter and tol of the refit replace the fit's when given
.ae_refit_direct <- function(object, vals, max_iter, tol, default_iter, default_tol) {
	fn <- if (is.call(object$call)) .lame_call_fn(object$call) else ""
	if (!is.list(vals) || !fn %in% c("ame_als", "lame_als", "ame", "lame")) return(NULL)
	f <- get(fn, mode = "function", envir = asNamespace("lame"))
	# the call orients its data as a fit does (a refit holds its fit's orientation)
	hold <- .ae_orient$hold
	.ae_orient$hold <- FALSE
	on.exit(.ae_orient$hold <- hold, add = TRUE)
	vals$verbose <- FALSE
	if (!default_iter && "max_iter" %in% names(formals(f))) vals$max_iter <- max_iter
	if (!default_tol && "tol" %in% names(formals(f))) vals$tol <- tol
	do.call(f, vals)
}

# refit one replicate: warm from the point estimate (the budget, then four times it), checked against
# the original fit's cold and multistart starts; a check start wins only with a lower objective and a
# fit more than a deviance unit away. returns list(fit, attempts, iterations, start, error, last_fit)
.ae_boot_refit <- function(object, Y_b, X_b, max_iter, tol) {
	family <- object$family
	Rlat <- object$R
	gaussian <- identical(family, "normal")
	# replicates are summarised, not reported, so a withheld product is restored to its variational means;
	# they stay in the reported form the point estimate is compared in
	# a replicate that does not settle is dropped (not converged), without the warning a refit gives
	refit_with <- function(seed_object, budget, from_mode = FALSE) {
		fit <- withCallingHandlers(
			refit_raw(seed_object, budget, from_mode),
			lame_als_unsettled = function(w) invokeRestart("muffleWarning")
		)
		at_rank(.ae_product_restore(fit, state = FALSE))
	}
	# a replicate that kept fewer columns than the fit (its other columns carried no product, .ae_mf_refit) is
	# summarised at the fit's rank, with zero for the positions and strengths of the columns it does not have
	at_rank <- function(fit) {
		r <- .ae_fit_rank(fit)
		if (r >= Rlat || is.null(object$U) || .ae_is_dynamic_als(object)) return(fit)
		wide <- function(M, like) {
			Z <- as.matrix(like)
			Z[] <- 0
			if (r > 0L) Z[, seq_len(r)] <- as.matrix(M)
			Z
		}
		fit$U <- wide(fit$U, object$U)
		if (!is.null(object[["V"]])) fit$V <- wide(fit[["V"]], object[["V"]])
		if (!is.null(object$L)) fit$L <- c(as.numeric(fit$L), numeric(Rlat - r))
		fit
	}
	# a replicate is the fit's own grid cell for cell, whatever names its resampled periods carry
	on_grid <- function(x) if (is.null(x)) NULL else `attr<-`(x, "lame_grid", TRUE)
	refit_raw <- function(seed_object, budget, from_mode = FALSE) {
		# the start at the replicate's own mode (.ae_mf_refit)
		op <- options(lame.refit_from_mode = from_mode, lame.refit_warm = TRUE)
		on.exit(options(op), add = TRUE)
		# a replicate keeps the estimator of the fit it resamples
		suppressWarnings(ame_als_refit(
			seed_object,
			Y_new = on_grid(Y_b),
			X_new = on_grid(X_b),
			max_iter = budget,
			tol = tol,
			verbose = FALSE
		))
	}
	attempts <- 0L
	last_budget <- as.integer(max_iter)
	first_error <- NULL
	last_fit <- NULL
	# check starts run at the budget; the four-times budget is for the start a replicate depends on
	run_start <- function(seed_object, escalate = TRUE, from_mode = FALSE) {
		for (budget in if (escalate) c(max_iter, 4L * max_iter) else max_iter) {
			attempts <<- attempts + 1L
			last_budget <<- as.integer(budget)
			fit <- tryCatch(.ae_notes_isolated(refit_with(seed_object, budget, from_mode)), error = .lame_halt_through(function(e) e))
			if (inherits(fit, "error")) {
				if (is.null(first_error)) first_error <<- fit
				return(NULL)
			}
			last_fit <<- fit
			if (isTRUE(fit$converged)) {
				attr(fit, "boot_budget") <- as.integer(budget)
				return(fit)
			}
		}
		NULL
	}
	found <- list()
	warm <- run_start(object)
	if (!is.null(warm)) found$warm <- warm
	# a warm refit that is refused or does not converge is refit from a cold start, as the fit itself was
	if (is.null(warm)) {
		cold <- object
		cold$mu <- 0
		cold$beta[] <- 0
		cold$a[] <- 0
		cold$b[] <- 0
		cold$U <- cold$V <- cold$L <- NULL
		f <- run_start(cold, escalate = is.null(warm))
		if (!is.null(f)) found$cold <- f
		# a replicate neither start settles is started at the posterior mode of its own data, as a fit is
		if (!length(found) && !.ae_is_dynamic_als(object)) {
			f <- run_start(cold, from_mode = TRUE)
			if (!is.null(f)) found$mode <- f
		}
		# seven random starts for retrying an unfinished Gaussian refit
		n_random <- if (gaussian && !length(found) && Rlat > 0L) 7L else 0L
		if (n_random > 0L) {
			Zsize <- .ae_working_response(Y_b, family)
			starts <- .ae_multistart_starts(
				Zsize,
				Rlat,
				isTRUE(object$symmetric),
				n_random + 1L,
				6886L
			)
			for (j in 2:(n_random + 1L)) {
				alternate <- cold
				alternate$U <- starts[[j]]$U
				alternate$V <- starts[[j]]$V
				alternate$L <- starts[[j]]$L
				f <- run_start(alternate, escalate = !length(found))
				if (!is.null(f)) found[[paste0("random", j - 1L)]] <- f
			}
		}
	}
	if (!length(found)) {
		return(list(
			fit = NULL,
			attempts = attempts,
			iterations = last_budget,
			start = NA_character_,
			error = first_error,
			last_fit = last_fit
		))
	}
	ref_label <- if ("warm" %in% names(found)) "warm" else names(found)[1L]
	best <- found[[ref_label]]
	best_label <- ref_label
	best_obj <- .ae_boot_objective(best)
	for (nm in setdiff(names(found), ref_label)) {
		f <- found[[nm]]
		o <- .ae_boot_objective(f)
		lower <- is.finite(o) &&
			(!is.finite(best_obj) || o < best_obj - 1e-6 * max(1, abs(best_obj)))
		# several converged starts arise only for a gaussian replicate (the random starts)
		if (lower) {
			best <- f
			best_label <- nm
			best_obj <- o
		}
	}
	list(
		fit = best,
		attempts = attempts,
		iterations = .ae_default(attr(best, "boot_budget"), last_budget),
		start = best_label,
		error = first_error,
		last_fit = last_fit
	)
}

# refusal of a bootstrap whose dropped replicates exceed the cap
.ae_boot_abort_failed <- function(
	fail_reason,
	R,
	max_fail,
	first_failed,
	max_iter,
	b
) {
	n_fail <- sum(nzchar(fail_reason))
	n_nc <- sum(fail_reason == "nonconverged")
	n_er <- sum(fail_reason %in% c("error", "nonfinite"))
	share <- round(100 * .ae_boot_max_fail)
	need95 <- .ae_boot_level_need(0.95)
	budget <- 4L * as.integer(max_iter)
	# what stopped the first replicate dropped, when its refit stopped with a reason
	why <- if (inherits(first_failed$error, "condition")) gsub("[[:space:]]+", " ", first_failed$error$message %||% conditionMessage(first_failed$error))
	.lame_abort(
		c(
			"Too many bootstrap replicates could not be refit: {n_fail} of the first {b} (of {R}) were dropped, and at most {max_fail} may be ({share}% of them, leaving the {need95} a 95% interval needs).",
			"x" = "{n_nc} did not converge within {.arg max_iter} = {max_iter} iterations nor within {budget}; {n_er} failed to refit or returned non-finite values.",
			if (length(why) && nzchar(why)) c("x" = "The first one dropped stopped with: {why}"),
			"i" = "Increase {.arg max_iter}, or simplify the model. No interval is returned from the remaining replicates: dropping many replicates keeps the ones that are easiest to fit."
		),
		class = "lame_als_bootstrap_convergence",
		replicate = first_failed$replicate,
		fit = first_failed$fit,
		n_failed = n_fail,
		n_total = R,
		max_failed = max_fail,
		reasons = c(nonconverged = n_nc, error = n_er)
	)
}

# singular values of the multiplicative term, largest first (signed eigenvalues for symmetric
# fits), from the r x r product (U'U)(V'V)
.ae_boot_sv <- function(fit) {
	if (isTRUE(fit$symmetric)) return(sort(as.numeric(fit$L), decreasing = TRUE))
	m <- crossprod(fit$U) %*% crossprod(fit[["V"]])
	ev <- Re(eigen(m, only.values = TRUE)$values)
	sort(sqrt(pmax(ev, 0)), decreasing = TRUE)
}

# columns whose singular value is separated from both neighbours by .ae_boot_sv_z bootstrap sds of the gap
.ae_boot_separation <- function(object, sv_rep) {
	Rlat <- ncol(sv_rep)
	sv0 <- .ae_boot_sv(object)
	# column of each sorted singular value
	idx <- if (isTRUE(object$symmetric)) order(as.numeric(object$L), decreasing = TRUE) else seq_len(Rlat)
	resolved <- rep(TRUE, Rlat)
	gap <- z <- sd_gap <- rep(NA_real_, max(Rlat - 1L, 0L))
	for (k in seq_len(max(Rlat - 1L, 0L))) {
		gap[k] <- sv0[k] - sv0[k + 1L]
		sd_gap[k] <- stats::sd(sv_rep[, k] - sv_rep[, k + 1L], na.rm = TRUE)
		z[k] <- if (is.finite(sd_gap[k]) && sd_gap[k] > 0) gap[k] / sd_gap[k] else
		if (is.finite(gap[k]) && gap[k] > 0) Inf else 0
		if (!(z[k] >= .ae_boot_sv_z)) resolved[idx[c(k, k + 1L)]] <- FALSE
	}
	list(
		threshold = .ae_boot_sv_z,
		values = sv0,
		gap = gap,
		sd_gap = sd_gap,
		z = z,
		resolved = resolved
	)
}

# principal angles, in degrees, between the column spaces of `a` and `b` (both n x r): all r
# of them, 90 for a direction one of the two lacks
.ae_boot_angles <- function(a, b) {
	r <- ncol(b)
	qa <- qr(a); qb <- qr(b)
	ra <- min(qa$rank, r); rb <- min(qb$rank, r)
	out <- rep(90, r)
	if (ra < 1L || rb < 1L) return(out)
	sv <- svd(
		crossprod(
			qr.Q(qa)[, seq_len(ra), drop = FALSE],
			qr.Q(qb)[, seq_len(rb), drop = FALSE]
		),
		nu = 0,
		nv = 0
	)$d
	ang <- acos(pmin(pmax(sv, 0), 1)) * 180 / pi
	out[seq_along(ang)] <- sort(ang)
	out
}

# subspace uncertainty, invariant to column rotation: principal angles (degrees) of each
# replicate's U and V spaces to the point estimate's
.ae_boot_subspace <- function(object, U_raw, V_raw) {
	Rlat <- ncol(object$U)
	angles <- function(raw, point) {
		if (!nrow(raw)) return(matrix(NA_real_, 0L, Rlat))
		# one row per replicate at every rank (apply() gives one row of replicates for a fit of rank 1, whose
		# median and percentile were then those of the first replicate alone)
		a <- vapply(seq_len(nrow(raw)), function(i) .ae_boot_angles(matrix(raw[i, ], nrow(point), Rlat), point), numeric(Rlat))
		matrix(a, ncol = Rlat, byrow = TRUE)
	}
	au <- angles(U_raw, object$U)
	av <- if (isTRUE(object$symmetric)) au else angles(V_raw, object[["V"]])
	largest <- function(a) c(
		median = stats::median(a[, Rlat]),
		q95 = unname(stats::quantile(a[, Rlat], 0.95))
	)
	list(
		unit = "degrees",
		U = au,
		V = av,
		largest = rbind(U = largest(au), V = largest(av))
	)
}

# the point estimate must lie inside the central 95% of its replicates: a coefficient outside is an
# error carrying the bootstrap, a variance component outside has its interval withheld (vc_uncentred)
.ae_boot_check_centred <- function(out) {
	slack <- function(x) 1e-8 * pmax(1, abs(x))
	outside <- function(est, lo, hi) {
		which(is.finite(est) & is.finite(lo) & is.finite(hi) &
				(est < lo - slack(est) | est > hi + slack(est)))
	}
	# a coefficient outside the interval of its own replicates (a replicate refit at another local
	# optimum) takes the analytic error of the fit (.ae_boot_fill)
	# the entries `i` of one block (fields `pre`point_est, `pre`ci_lo, `pre`ci_hi, `pre`se) outside: listed in
	# out[[record]] under their `labels` (column `label_col`) and their error and interval blanked
	uncentre <- function(out, i, pre, labels, label_col, record) {
		f <- paste0(pre, c("point_est", "ci_lo", "ci_hi", "se"))
		cols <- list(labels, unname(out[[f[1L]]][i]), unname(out[[f[2L]]][i]), unname(out[[f[3L]]][i]))
		names(cols) <- c(label_col, "estimate", "lo", "hi")
		out[[record]] <- do.call(data.frame, c(cols, list(stringsAsFactors = FALSE)))
		out[[f[4L]]][i] <- NA_real_
		out[[f[2L]]][i] <- NA_real_
		out[[f[3L]]][i] <- NA_real_
		out
	}
	ib <- outside(out$point_est, out$ci_lo, out$ci_hi)
	if (length(ib)) out <- uncentre(out, ib, "", out$param_names[ib], "parameter", "coef_uncentred")
	iv <- outside(out$vc_point_est, out$vc_ci_lo, out$vc_ci_hi)
	if (length(iv)) out <- uncentre(out, iv, "vc_", names(out$vc_point_est)[iv], "component", "vc_uncentred")
	out
}

# quantile levels of a bootstrap interval

# probabilities of the end points of a `level` interval: nominal for a parametric bootstrap, and the
# expanded levels Phi(sqrt(B / (B - 1)) * qt(alpha / 2, B - 1)) for B blocks (Hesterberg 2015)
.ae_level_probs <- function(level, type, n_blocks) {
	a <- (1 - level) / 2
	if (identical(type, "block") && is.numeric(n_blocks) && length(n_blocks) == 1L &&
			is.finite(n_blocks) && n_blocks > 2) {
		a <- stats::pnorm(sqrt(n_blocks / (n_blocks - 1)) * stats::qt(a, n_blocks - 1))
	}
	c(a, 1 - a)
}

# the same for a bootstrap object
.ae_boot_probs <- function(x, level = 0.95) {
	.ae_level_probs(level, x$type, x$n_blocks)
}

# parameters the bootstrap gives no standard error or interval for

# end points of an interval from replicates: the (B + 1) p-th ordered replicate (quantile type 6),
# the rule under which an interval between two ordered replicates holds a further draw at its level;
# the default rule of quantile() reads them further in and gave 0.94 where this one gave 0.955 for
# the coefficients at 100 replicates
.ae_boot_quantile <- function(x, pr) stats::quantile(x, probs = pr, names = FALSE, na.rm = TRUE, type = 6)

# percentile end points `q` of the finite replicates `x`, and whether they are the interval as they
# stand (`final`: no finite replicate, or an estimate or an end point that is not finite)
.ae_boot_ends <- function(x, est, pr) {
	x <- x[is.finite(x)]
	if (!length(x)) return(list(x = x, q = c(NA_real_, NA_real_), final = TRUE))
	q <- .ae_boot_quantile(x, pr)
	list(x = x, q = q, final = !is.finite(est) || any(!is.finite(q)))
}

# interval of a variance (va, vb) from the replicates x of a parametric bootstrap at the levels pr: at
# each end the wider of two intervals (decision R104). the first is the percentile interval, the
# quantiles q of the replicates. the second removes the shift of the estimator: est = (v + c) w, with w
# a factor with mean one, as of a variance, and c an upward shift that does not scale with v (the
# prior of the model and the estimation error of the effects keep the estimate of a variance of zero
# above zero). the replicates are drawn at v = est, so their mean m is est + c and w is x / m; the
# interval is est / w - c at the quantiles of w, est m / q - (m - est), and not below zero. the
# estimate lies inside the result, the intervals of two levels nest, and no end divides by a
# difference. on simulated networks (44 cells: normal, binary and count networks of 10 to 40 actors,
# one to six periods, true variances from zero to 0.36, 200 to 300 networks each) it held the true
# variance 0.92 to 1.00 of the time; the percentile interval alone held it 0.00 to 0.98 (never when
# the true variance is zero), the shifted interval alone 0.89 to 1.00. zero is the lower end when the
# estimate or a lower quantile is zero
.ae_vc_interval <- function(x, est, pr) {
	e <- .ae_boot_ends(x, est, pr); q <- e$q
	if (e$final) return(q)
	if (est <= 0 || q[1L] <= 0) return(c(0, q[2L]))
	m <- mean(e$x)
	piv <- est * m / rev(q) - (m - est)
	c(max(0, min(piv[1L], q[1L])), max(piv[2L], q[2L]))
}

# interval of rho or cab from the replicates x of a parametric bootstrap at the levels pr: at each end
# the wider of the percentile interval and the one with the shift of the estimator removed. the fit
# reads rho short where the positions are thinly informed (a binary network of 50 actors at rank 2 with
# rho = 0.8: 0.73 on average), the replicates, drawn at the estimate, repeat the shift, and their
# quantiles then sit below the estimate itself. with the replicates' offset from the estimate taken
# out the end points are 2 est - q, on the Fisher z scale for rho (`z`). the estimate lies inside the
# result and the intervals of two levels nest
.ae_shift_interval <- function(x, est, pr, z = FALSE) {
	e <- .ae_boot_ends(x, est, pr); q <- e$q
	if (e$final) return(q)
	to <- if (z) function(v) atanh(pmax(pmin(v, 1 - 1e-9), -1 + 1e-9)) else identity
	from <- if (z) tanh else identity
	piv <- from(2 * to(est) - rev(to(q)))
	c(min(piv[1L], q[1L]), max(piv[2L], q[2L]))
}

# kind of each entry of fit$coefficients, in its order: the design holds the intercept, the dyadic, then
# the node-covariate (sender, receiver) coefficients, and a one-mode fit reports them in the samplers'
# order (.ae_report_order), so the kinds are matched by name
.ae_coef_kinds <- function(object) {
	cn <- names(object$coefficients)
	p <- length(cn)
	des <- c("intercept", names(object$beta) %||% object$x_names)
	pd <- dim(object[["X"]])[3L]
	pd <- if (length(pd) == 1L && is.finite(pd)) min(as.integer(pd), p - 1L) else 0L
	kinds <- c("intercept", rep("dyad", pd), rep("node", p - 1L - pd))
	if (length(des) == p && setequal(des, cn)) kinds <- kinds[match(cn, des)]
	kinds
}

# parameters the bootstrap of scheme `type` gives no standard error or interval for, one row each
# with the reason; NULL when it covers all (?ame_als_bootstrap, "Block bootstrap")
.ae_boot_withheld <- function(object, type) {
	nm <- names(object$coefficients)
	kinds <- .ae_coef_kinds(object)
	rows <- list()
	add <- function(parameter, kind, reason) {
		if (length(parameter)) {
			rows[[length(rows) + 1L]] <<- data.frame(
				parameter = parameter,
				kind = kind,
				reason = reason,
				stringsAsFactors = FALSE
			)
		}
	}
	# a reciprocity the fit does not report (.ae_rho_not_estimated_text) has no interval either
	rho_note <- .ae_rho_not_estimated_text(object)
	if (!is.null(rho_note) && "rho" %in% setdiff(names(object$VC), .lame_vc_absent(object))) {
		add("rho", "vc", sub("\\.$", "", sub("^rho is not reported: ", "the fit does not report it: ", rho_note)))
	}
	if (identical(type, "block")) {
		# a block resample redraws time slices and holds actors fixed, so it misses the variability over actors
		add(
			nm[kinds == "node"],
			"coefficient",
			"slice resampling holds the actors fixed, and the sampling variability of a node-covariate coefficient is that over actors"
		)
		vc <- c("va", "cab", "vb")
		add(
			vc[vc %in% names(object$VC) & is.finite(object$VC[vc])],
			"vc",
			"slice resampling holds the actors fixed, and the sampling variability of the variances of the actor effects is that over actors"
		)
		# a resample repeats some slices and omits others, so the refit absorbs more noise and the
		# replicate residual variances sit below the estimate
		if (!identical(object$family, "binary") && is.finite(object$VC["ve"])) {
			add(
				"ve", "vc",
				"the refit to resampled slices, which repeat some and omit others, absorbs more of the noise than the original fit, so the replicate residual variances sit below the estimate"
			)
		}
		if (!inherits(object, "lame_als") || any(kinds == "node")) {
			add(
				"intercept",
				"coefficient",
				if (inherits(object, "lame_als")) {
					"the intercept refers to the uncentred node covariates, so it carries the node-covariate coefficients, whose sampling variability is that over actors"
				} else {
					"the sampling variability of this estimator's intercept includes that over actors, which slice resampling holds fixed"
				}
			)
		}
		# empirical-Bayes effects (and factors) are shrunk toward their prior mean, and the replicates
		# vary around the shrunk estimates
		shrunk <- c(
			"a",
			if (!isTRUE(object$symmetric)) "b",
			if (object$R > 0L && is.matrix(object$U)) c("U", if (isTRUE(object$symmetric)) "L" else "V")
		)
		add(
			shrunk,
			"effects",
			"the effects of this estimator are shrunk toward their prior mean, and the replicates of a resample vary around the shrunk estimates, not around the effects"
		)
	}
	if (identical(type, "parametric")) {
		# each replicate draws the actor effects afresh (.ae_boot_draw_ab()): a replicate's effects are
		# those of its own draw, and their spread over replicates is that of an effect, not the error of
		# this fit's estimate of it
		add(
			c("a", if (!isTRUE(object$symmetric)) "b"),
			"effects",
			"each replicate draws the actor effects afresh, so the replicate effects do not vary around the effects of this fit"
		)
	}
	# the eigenvalues of a symmetric fit are shrunk, and those of a refit to a network drawn from the
	# fit are shrunk a second time: the replicates sit below the estimate, and their interval covered
	# the eigenvalue behind simulated networks 0.11 to 0.81 of the time at the 95% level
	if (isTRUE(object$symmetric) && object$R > 0L && is.matrix(object$U)) {
		add(
			"L",
			"effects",
			"the eigenvalues of a refit are shrunk a second time, so the replicates are not centred on the eigenvalues of this fit"
		)
	}
	if (!length(rows)) return(NULL)
	out <- do.call(rbind, rows)
	# a fit with coefficient paths is bootstrapped by coefficient and period: a withheld coefficient
	# withholds each of its periods
	cells <- .ae_coef_cells(object)
	if (!is.null(cells) && any(out$kind == "coefficient")) {
		base <- sub("\\[[^]]*\\]$", "", names(cells))
		out <- do.call(rbind, lapply(seq_len(nrow(out)), function(i) {
			r <- out[i, , drop = FALSE]
			if (r$kind != "coefficient" || !r$parameter %in% base) return(r)
			k <- names(cells)[base == r$parameter]
			data.frame(parameter = k, kind = r$kind, reason = r$reason, stringsAsFactors = FALSE)
		}))
	}
	out[!duplicated(out[c("parameter", "kind")]), , drop = FALSE]
}

# names of the parameters of `kind` ("coefficient" or "vc") with no bootstrap interval
.ae_boot_withheld_names <- function(x, kind) {
	w <- x$withheld
	if (is.null(w) || !nrow(w)) return(character(0))
	w$parameter[w$kind == kind]
}

# the bootstrap reports the variance components of the model only (.lame_vc_absent names the others)
.ae_boot_drop_vc <- function(out, absent) {
	if (!length(absent) || !is.matrix(out$vc_coefs)) return(out)
	vc <- setdiff(colnames(out$vc_coefs), absent)
	out$vc_coefs <- out$vc_coefs[, vc, drop = FALSE]
	for (k in c("vc_se", "vc_ci_lo", "vc_ci_hi", "vc_point_est")) out[[k]] <- out[[k]][vc]
	out
}

# the bootstrap of a symmetric fit: the model has one effect per actor (a), the variances va and ve, the
# positions U and the eigenvalues L, so the refit's b and V (copies of a and U) leave the object (its
# variance components leave with .ae_boot_drop_vc); every method reports what is left
.ae_boot_symmetric <- function(out, reported) {
	out[c("b_coefs", "se_b", "point_b", "V_raw", "V_aligned", "point_V", "se_V", "se_V_raw")] <- NULL
	if (!is.null(out$subspace)) {
		out$subspace[["V"]] <- NULL
		out$subspace$largest <- out$subspace$largest["U", , drop = FALSE]
	}
	if (out$R > 0L && is.null(out$point_L) && length(reported$L)) out$point_L <- reported$L
	out
}

# set the replicate summaries of withheld parameters to NA (the replicates stay in the object)
.ae_boot_apply_withheld <- function(out, withheld) {
	if (is.null(withheld) || !nrow(withheld)) return(out)
	out$withheld <- withheld
	w <- .ae_boot_withheld_names(out, "coefficient")
	out$se[w] <- NA_real_
	out$ci_lo[w] <- NA_real_
	out$ci_hi[w] <- NA_real_
	v <- .ae_boot_withheld_names(out, "vc")
	out$vc_se[v] <- NA_real_
	out$vc_ci_lo[v] <- NA_real_
	out$vc_ci_hi[v] <- NA_real_
	e <- .ae_boot_withheld_names(out, "effects")
	if ("a" %in% e) out$se_a[] <- NA_real_
	if ("b" %in% e) out$se_b[] <- NA_real_
	if ("U" %in% e && !is.null(out$se_U)) out$se_U[] <- out$se_U_raw[] <- NA_real_
	if ("V" %in% e && !is.null(out$se_V)) out$se_V[] <- out$se_V_raw[] <- NA_real_
	if ("L" %in% e && !is.null(out$se_L)) {
		out$se_L[] <- out$ci_L_lo[] <- out$ci_L_hi[] <- NA_real_
	}
	out
}

# one sentence per reason on the parameters without an interval, for print() and summary()
.ae_boot_withheld_lines <- function(x) {
	w <- x$se_source
	filled <- !is.null(w) && nrow(w) > 0L
	if (!filled) w <- x$withheld
	if (is.null(w) || !nrow(w)) return(character(0))
	by <- split(w$parameter, .lame_name_factor(w$reason))
	vapply(names(by), function(r) {
		paste0(
			if (filled) "Analytic standard errors and intervals for " else "No standard error or interval for ",
			paste(unique(by[[r]]), collapse = ", "),
			if (filled) ", where the bootstrap gives none: " else ": ",
			r,
			"."
		)
	}, character(1L), USE.NAMES = FALSE)
}

# the analytic standard errors of a fit (the reported quantities), kept on its bootstrap for the
# quantities the bootstrap gives none
.ae_boot_analytic <- function(object) {
	if (is.null(object$eb$se) && is.null(object$VC_se) && is.null(object$a_sd)) return(NULL)
	# a fit with coefficient paths: those of its coefficient x period cells
	cells <- !is.null(.ae_coef_cells(object))
	Vc <- if (cells) tryCatch(.ae_vcov_cells(object), error = .lame_halt_through(function(e) NULL))
	# a symmetric model has no b or V (.ae_boot_symmetric); the variance components the model does not
	# have leave the analytic errors as they leave the replicates (.lame_vc_absent)
	sym <- isTRUE(object$symmetric)
	absent <- .lame_vc_absent(object)
	vc_se <- object$VC_se
	vc_ci <- object$VC_ci
	if (length(absent)) {
		vc_se <- vc_se[setdiff(names(vc_se), absent)]
		if (is.matrix(vc_ci)) vc_ci <- vc_ci[setdiff(rownames(vc_ci), absent), , drop = FALSE]
	}
	list(
		coef_se = if (cells) {
			if (is.null(Vc)) NULL else sqrt(diag(Vc))
		} else object$eb$se,
		coef_vcov = if (cells) Vc else object$eb$vcov,
		vc_se = vc_se,
		vc_ci = vc_ci,
		a = object$a_sd,
		b = if (!sym) object$b_sd,
		U = object$U_sd,
		V = if (!sym) object$V_sd,
		L = object$L_sd,
		L_ci = object$L_ci
	)
}

# fill the standard errors and 95% intervals the bootstrap gives none with the analytic ones, and
# record which (se_source: parameter, kind, source and the reason the bootstrap gives none)
.ae_boot_fill <- function(out, an = out$analytic) {
	if (is.null(an)) return(out)
	zq <- stats::qnorm(0.975)
	src <- list()
	put <- function(parameter, kind, reason) {
		if (length(parameter)) {
			src[[length(src) + 1L]] <<- data.frame(
				parameter = parameter,
				kind = kind,
				source = "analytic",
				reason = reason,
				stringsAsFactors = FALSE
			)
		}
	}
	why <- function(parameter, default) {
		w <- out$withheld
		r <- if (!is.null(w) && nrow(w)) w$reason[match(parameter, w$parameter)] else rep(
			NA_character_,
			length(parameter)
		)
		r[is.na(r)] <- default
		r
	}
	good <- function(x) is.finite(x) & x > 0
	se_an <- unname(an$coef_se[out$param_names])
	f <- which(!good(out$se) & good(se_an))
	if (length(f)) {
		out$se[f] <- se_an[f]
		out$ci_lo[f] <- out$point_est[f] - zq * se_an[f]
		out$ci_hi[f] <- out$point_est[f] + zq * se_an[f]
		put(
			out$param_names[f],
			"coefficient",
			why(
				out$param_names[f],
				"the point estimate lies outside the interval of its replicates"
			)
		)
	}
	if (!is.null(out$vc_se) && !is.null(an$vc_se) && !is.null(an$vc_ci)) {
		k <- names(out$vc_se)
		sv <- unname(an$vc_se[k])
		f <- which(!good(out$vc_se) & good(sv) & k %in% rownames(an$vc_ci))
		if (length(f)) {
			out$vc_se[f] <- sv[f]
			out$vc_ci_lo[f] <- an$vc_ci[k[f], 1L]
			out$vc_ci_hi[f] <- an$vc_ci[k[f], 2L]
			put(k[f], "vc", why(k[f], "the estimate lies outside the interval of its replicates"))
		}
	}
	for (e in c("a", "b", "U", "V", "L")) {
		nm <- paste0("se_", e)
		s <- as.vector(an[[e]])
		if (!length(s)) next
		if (e %in% c("U", "V", "L") && is.null(out[[nm]])) out[[nm]] <- rep(NA_real_, length(s))
		if (length(out[[nm]]) != length(s)) next
		f <- !good(out[[nm]]) & good(s)
		if (any(f)) {
			out[[nm]][f] <- s[f]
			if (e %in% c("U", "V") && length(out[[paste0(nm, "_raw")]]) == length(s)) out[[paste0(nm, "_raw")]][f] <- s[f]
			# the eigenvalues of a symmetric fit carry their interval with them (confint() reads it)
			pl <- as.vector(out$point_L)
			if (e == "L" && length(pl) == length(s)) {
				if (length(out$ci_L_lo) != length(s)) out$ci_L_lo <- out$ci_L_hi <- rep(NA_real_, length(s))
				# the interval of the fit (fit$L_ci, .ae_eb_eigen_interval()), the wald one without it
				own <- is.matrix(an$L_ci) && nrow(an$L_ci) == length(s) && all(is.finite(an$L_ci[f, ]))
				out$ci_L_lo[f] <- if (own) an$L_ci[f, 1L] else pl[f] - zq * s[f]
				out$ci_L_hi[f] <- if (own) an$L_ci[f, 2L] else pl[f] + zq * s[f]
			}
			put(
				e,
				"effects",
				why(e, "the columns of the replicate positions are not separated, or too few replicates resolve them")
			)
		}
	}
	out$se_source <- if (length(src)) do.call(rbind, src)
	out
}

# analytic Wald interval at `level` for parameters of `kind` whose bootstrap interval is missing
# the interval of an eigenvalue at `level` from the 95% one the fit stores (lo, hi) and its sd. the
# gamma of .ae_eb_eigen_interval() is recovered from the sd and the outer end point (its shape k
# solves qgamma(0.975, k) / sqrt(k) = |end| / sd, its scale is sd / sqrt(k)); an interval that is not
# that gamma (the linearised one, or one that spans zero) is rescaled about its centre
.ae_eigen_interval_level <- function(lo, hi, sd, level) {
	if (isTRUE(all.equal(level, 0.95)) || !all(is.finite(c(lo, hi)))) return(c(lo, hi))
	a <- (1 - level) / 2
	scaled <- (lo + hi) / 2 + c(-1, 1) * (hi - lo) / 2 * stats::qnorm(1 - a) / stats::qnorm(0.975)
	if (!is.finite(sd) || !(sd > 0) || lo * hi <= 0) return(scaled)
	far <- max(abs(lo), abs(hi)); near <- min(abs(lo), abs(hi))
	gap <- function(k) stats::qgamma(0.975, k) / sqrt(k) - far / sd
	if (gap(1e-6) > 0 || gap(1e10) < 0) return(scaled)
	k <- stats::uniroot(gap, c(1e-6, 1e10), tol = 1e-10)$root
	if (abs(stats::qgamma(0.025, k) * sd / sqrt(k) - near) > 1e-4 * far) return(scaled)
	sort(sign(hi) * stats::qgamma(c(a, 1 - a), k) * sd / sqrt(k))
}

.ae_boot_fill_ci <- function(ci, object, kind, est, se, level) {
	if (is.null(ci) || !nrow(ci) || is.null(object$se_source)) return(ci)
	miss <- which(!is.finite(ci[, 1L]) | !is.finite(ci[, 2L]))
	ok <- miss[is.finite(se[miss]) & se[miss] > 0]
	if (!length(ok)) return(ci)
	z <- stats::qnorm(1 - (1 - level) / 2)
	if (identical(kind, "vc")) {
		k <- names(est)[ok]
		an <- object$analytic
		for (i in seq_along(ok)) {
			e <- est[[ok[i]]]; s <- se[[ok[i]]]
			ci[ok[i], ] <- if (isTRUE(all.equal(level, 0.95)) && k[i] %in% rownames(an$vc_ci)) {
				an$vc_ci[k[i], ]
			} else .ae_vc_analytic_ci(k[i], e, s, z, an$vc_ci, est)
		}
		return(ci)
	}
	ci[ok, 1L] <- est[ok] - z * se[ok]
	ci[ok, 2L] <- est[ok] + z * se[ok]
	ci
}

# the analytic interval of variance component `k` (estimate e, sd s) at the normal quantile z, in the
# form of the fit's 95% interval `ci95` (.ae_eb_vc_se), so the intervals of two levels nest: a variance
# on the log scale and the dyadic correlation on the fisher z scale, about the centre of the 95%
# interval with its half-width scaled by z / qnorm(0.975), and the covariance by its score-type
# interval inside |cab| < sqrt(va vb); without a 95% interval, the same scales about the estimate
.ae_vc_analytic_ci <- function(k, e, s, z, ci95, est) {
	r <- z / stats::qnorm(0.975)
	q <- if (!is.null(ci95) && k %in% rownames(ci95)) ci95[k, ] else c(NA_real_, NA_real_)
	if (all(is.finite(q))) {
		if (k %in% c("va", "vb", "ve") && all(q > 0)) {
			lq <- log(q)
			return(exp(mean(lq) + c(-1, 1) * r * diff(lq) / 2))
		}
		if (identical(k, "rho") && all(abs(q) < 1)) {
			aq <- atanh(q)
			return(tanh(mean(aq) + c(-1, 1) * r * diff(aq) / 2))
		}
		if (identical(k, "cab") && all(c("va", "vb") %in% names(est))) {
			sc <- sqrt(est[["va"]] * est[["vb"]])
			if (is.finite(sc) && sc > 0) {
				iv <- .ae_eb_cab_score_ci(e, s, sc^2, z)
				return(c(max(iv[1L], -sc), min(iv[2L], sc)))
			}
		}
	}
	if (k %in% c("va", "vb", "ve") && e > 0) return(e * exp(c(-1, 1) * z * s / e))
	if (identical(k, "rho") && abs(e) < 1) return(tanh(atanh(e) + c(-1, 1) * z * s / (1 - e^2)))
	e + c(-1, 1) * z * s
}

#' Bootstrap uncertainty for the fast AME estimator
#'
#' @description
#' Computes bootstrap standard errors and percentile confidence intervals for
#' a fast AME fit produced by \code{\link{ame_als}} or
#' \code{\link{lame_als}}. Two strategies are available:
#' \describe{
#'   \item{\code{parametric}}{(default) Simulates fresh outcomes from the
#'     fitted model on the response scale and refits.
#'     Available for both cross-sectional and longitudinal fits.}
#'   \item{\code{block}}{Resamples time slices with replacement. With
#'     \code{block_length = 1} slices are resampled independently;
#'     \code{block_length > 1} draws contiguous blocks (a moving-block
#'     bootstrap), which preserves short-run temporal dependence. Longitudinal
#'     fits only, and only when the panel supplies at least
#'     \code{ceiling(T / block_length) >= 10} resampling blocks: below that the
#'     ends of the interval are the extreme replicates (a plain percentile
#'     interval covered the dyadic coefficient in 0.83 of the panels at five
#'     blocks), so a block bootstrap of fewer blocks is refused (class
#'     \code{"lame_als_bootstrap_block_short"}) before any replicate is
#'     drawn. The interval end points are read at expanded
#'     percentile levels, and the parameters that vary over actors and not over
#'     time keep the analytic standard errors of the fit; see
#'     \emph{Block bootstrap} below.}
#' }
#'
#' Every replicate is refit by \code{\link{ame_als_refit}}, warm-started
#' from the original point estimate so that replicates do not drift to
#' different local optima. Every replicate is refit with the empirical-Bayes
#' estimator of the fit (see \code{\link{ame_als}}), re-estimating the
#' covariance of the actor effects from the fitted one; the replicate effects
#' are drawn in the fitted coordinates (uncentred for \code{ame_als()},
#' centred for \code{lame_als()}) and every refit is summarised as the fit
#' reports it. The intervals then describe the empirical-Bayes estimator, and
#' agree with the Laplace standard errors of \code{\link{vcov.ame_als}} where
#' those are calibrated. A dynamic fit (\code{lame(..., method = "als")} with
#' \code{dynamic_ab}, \code{dynamic_beta} or \code{dynamic_uv}) carries its own
#' standard errors in \code{vcov()}, \code{confint()} and \code{summary()}
#' (Laplace ones for a binary or Poisson fit, the exact Gaussian marginal ones
#' for a normal fit) and has no bootstrap: \code{bootstrap = N} on such a fit
#' leaves it with them and a message, and \code{ame_als_bootstrap()} refuses it
#' with an error of class \code{"lame_dynamic_eb_unsupported"} before the
#' replicate count is checked. A fit saved by an earlier release with a
#' fast-route estimator setting that this release no longer has stops with an
#' error of class \code{"lame_als_removed_setting"}; refit the model first.
#' Standard errors are replicate column standard deviations; confidence
#' intervals use the percentile method, with each end point read at the
#' \eqn{(B + 1) p}-th of the \eqn{B} ordered replicates (quantile type 6).
#'
#' \strong{Replicates.} At least 40 replicates are needed, here and through
#' \code{bootstrap = N} (fewer is an error of class
#' \code{"lame_als_bootstrap_replicates"}): the ends of a 95 percent interval
#' from fewer than 39 are the smallest and largest replicate. A 95 percent
#' percentile interval is best read from 200 or more. A replicate whose refit has
#' not converged is retried on the same data with four times the budget and,
#' failing that, dropped: it never enters an interval. A replicate that errors
#' or returns non-finite values is dropped too, and every dropped replicate is counted
#' (\code{n_failed}, with the reason in \code{fail_reason}). A dropped replicate
#' is usually an extreme one, so the nominal level of a percentile interval can
#' move by at most the share dropped; more than 5 percent of the \code{R}
#' replicates dropped is an error of class
#' \code{"lame_als_bootstrap_convergence"}, raised at the replicate that crosses
#' the cap, with no interval from the rest. Where the dropped replicates leave
#' fewer than the 39 valid ones a 95 percent interval needs (\code{R = 40} with
#' two dropped), one more is drawn for each, and \code{n_total} counts them. Through \code{bootstrap = N} in
#' \code{\link{ame_als}}, \code{\link{lame_als}}, \code{\link{ame}} and
#' \code{\link{lame}} a bootstrap that stops with an error leaves the fit with its
#' analytic standard errors and a message of class
#' \code{"lame_als_bootstrap_not_run"}.
#'
#' \strong{One optimum per replicate.} Every replicate is refit from the
#' variational state of the fit. A replicate whose warm refit does not converge
#' or stops is also refit from a cold start, then from the posterior mode of
#' the replicate (where a fit starts) and, for the normal family with a
#' multiplicative term, from seven random starts, and the converged refit with
#' the lowest objective is kept. The start each replicate kept is in
#' \code{boot_refit_start}, and \code{optimum_check} says what was compared.
#' The point estimate of every
#' coefficient should lie inside the central 95 percent of its own replicates:
#' if it does not, the replicates are distributed around another optimum, or
#' the estimator is biased by more than two standard errors, and the
#' coefficient takes the analytic standard error and Wald interval of the fit
#' instead, named in \code{coef_uncentred} with the estimate and the replicate
#' range. A variance component whose estimate lies outside its replicate
#' interval is the bias of its estimator in a regime a percentile interval
#' cannot describe (the variance of the lognormal layer of a count network
#' without extra-Poisson noise is the usual case): it takes the analytic
#' standard error and interval of the fit, it is named in \code{vc_uncentred},
#' and the rest of the bootstrap stands.
#'
#' \strong{Block bootstrap.} A statistic that varies over \eqn{B} resampling
#' blocks has a percentile interval that falls short of its level. The end
#' points of a block interval are therefore read at the expanded percentile levels
#' \eqn{\Phi(\sqrt{B / (B - 1)}\, t_{B - 1, \alpha / 2})}{Phi(sqrt(B / (B - 1)) * qt(alpha / 2, B - 1))}
#' (Hesterberg, 2015): 0.9 and 99.1 percent for a 95 percent interval at ten
#' blocks, 1.6 and 98.4 percent at twenty. \code{n_blocks} records \eqn{B}, and
#' \code{confint()}, \code{tidy()} and the interval columns of \code{print()}
#' and \code{summary()} use these levels. The number of replicates matters
#' more here than for a parametric bootstrap, since the end points sit in the
#' tails of the replicates: use 200 or more.
#'
#' A block resample redraws the time slices and holds the actors fixed, so it
#' carries the variability of the data over time and none of the variability
#' over actors. The parameters whose sampling variability is that over actors
#' have no replicate standard error under \code{type = "block"}: they take the
#' analytic standard errors and intervals of the fit, are named in
#' \code{withheld} and \code{se_source} with the reason, and \code{print()} and
#' \code{summary()} say so. \code{type = "parametric"} gives replicate ones. They are
#' the node-covariate coefficients, \code{va}, \code{vb} and \code{cab},
#' the intercept when the model has node covariates
#' (it refers to the uncentred covariates, so it carries their coefficients)
#' and the additive effects and factors, which are shrunk toward their prior
#' mean: the
#' replicates vary around the shrunk estimates, not around the effects. The
#' residual variance \code{ve} has none either: a refit to a resample, which
#' repeats some slices and omits others, absorbs more of the noise than the
#' original fit, so its replicates sit below the estimate. The intercept is
#' the mean of the linear predictor over the observed actors (the additive
#' effects sum to zero), and its interval is for that quantity and not for a
#' population intercept.
#'
#' On simulated directed normal panels (20 actors, 12 to 20 periods, 160
#' panels, 200 replicates; a time-varying dyadic covariate, static node
#' covariates, random actor effects and reciprocal errors) the block intervals
#' covered the dyadic coefficient in 0.96 to 1.00 of the panels and \code{rho}
#' in 0.93 to 0.98, and the intercept in 0.03 to 0.13, the node-covariate
#' coefficients in 0.05 to 0.10, \code{va}, \code{vb} and \code{cab} in 0.02
#' to 0.18 and the additive effects in 0.27 to 0.39, which is why those take the
#' analytic errors of the fit; \code{ve} covered 0.91 to 0.95 and has no
#' interval. The variances \code{va} and \code{vb} are estimated above a
#' true variance of zero by an amount that does not scale with them (the
#' prior of the model, as in the samplers, and the estimation error of the
#' effects), and their replicates repeat that shift (a percentile interval
#' covered 0.65 to 0.75 of the panels). Their parametric interval is, at each
#' end, the wider of two: the percentile interval, and the interval with the
#' shift removed, whose end point is \eqn{est\, m / q - (m - est)} with
#' \eqn{m} the mean of the replicates and \eqn{q} a replicate quantile, and
#' which is not below zero. On simulated networks of 10 to 40 actors (normal,
#' binary and count, directed and undirected, one period to six, true
#' variances of the actor effects from zero to 0.36; 200 to 300 networks
#' each, 100 replicates) the 95 percent intervals held \code{va} and
#' \code{vb} in 0.92 to 1.00 of the networks, also where the true variance
#' is zero; the interval of the fit itself is the posterior interval under
#' the prior of the model, as the samplers' is, and stays above zero. On the
#' networks of 15 to 40 actors with a variance of 0.36 (normal and binary)
#' the intervals held \code{ve} in 0.92 to 0.97, the intercept and the
#' dyadic coefficient in 0.92 to 0.97, the actor effects and the positions in
#' 0.94 to 0.99 and the eigenvalues of an undirected fit in 0.96 to 1.00. The
#' covariance \code{cab} was held in 0.95 to 0.97 of the normal networks and
#' in 0.87 to 0.90 of the binary ones, where the correlation between the two
#' effects of an actor is estimated low. The covariance \code{cab} and the
#' dyadic correlation \code{rho} therefore take the same rule as the
#' variances: at each end the wider of the percentile interval and the one with
#' the shift of the replicates from the estimate removed, whose end point is
#' \eqn{2\, est - q} (for \code{rho} on Fisher's z scale); the estimate is
#' always inside. On simulated binary networks of 50 actors (200 a cell, 40
#' replicates) the intervals of \code{va}, \code{cab}, \code{vb} and
#' \code{rho} held the truth in 0.96 to 1.00 of the networks at rank 0, and at
#' rank 2 with a strong product in 0.94 to 0.96 (\code{va}, \code{vb}), 0.90
#' to 0.92 (\code{cab}) and 0.96 (\code{rho} at a dyadic correlation of 0.5)
#' and 0.84 (at 0.8, where the percentile interval alone held it in 0.42 of the
#' networks: the fit reads so strong a correlation low when the positions take
#' up much of the network). With 200 replicates the same rank 2 cells gave 0.96
#' (\code{va}, \code{vb}), 0.86 to 0.88 (\code{cab}) and 0.95 and 0.83
#' (\code{rho}): more replicates do not change the coverage.
#'
#' @details
#' \strong{Choice of inference.} Every fit already carries Laplace standard
#' errors (\code{\link{vcov.ame_als}}). The bootstrap, which mirrors
#' \code{sir::boot_sir()}, gives the replicate distribution of the estimator
#' instead; its intervals agree with the Laplace ones where those are
#' calibrated.
#'
#' \strong{Alignment-sensitive quantities.} The regression coefficients
#' \code{beta}, the additive effects \code{a}, \code{b} and the variance
#' components are rotation-invariant and are aggregated directly. The
#' multiplicative factors \code{U}, \code{V} are \emph{not}: each replicate is
#' Procrustes-aligned to the original fit before its standard errors are
#' computed. The object stores both the raw and aligned replicate factors so
#' the effect of alignment can be inspected. The alignment identifies a column
#' only when its singular value is separated from its neighbours': two adjacent
#' singular values (eigenvalues, for a symmetric model) count as separated when
#' their gap in the point estimate is at least 5 bootstrap standard deviations of
#' that gap (\code{sv_separation$threshold}; the rotation the alignment applies to
#' the pair is then under 4 degrees at the median and under 10 at the 90th
#' percentile, against 9 and 25 when the two are equal). The \code{U} and \code{V}
#' columns that are not separated from a neighbour take the analytic posterior
#' standard deviations of the fit (\code{fit$U_sd}, \code{fit$V_sd}) for the
#' column-wise standard errors (\code{se_U}, \code{se_V}, and their unaligned
#' \code{_raw} versions) and Wald intervals in \code{confint()}. What is
#' reported for every fit with a multiplicative term, separated or not, is the
#' uncertainty of the subspaces the factors span, which a rotation of the columns
#' does not change: the principal angles, in degrees, between each replicate's
#' row-factor (and column-factor) space and the point estimate's
#' (\code{subspace}). A symmetric model has one effect per actor (\code{a}),
#' the variances \code{va} and \code{ve}, the positions \code{U} and the
#' eigenvalues \code{L} of the multiplicative term: its bootstrap holds and
#' reports exactly these (no \code{b}, \code{V}, \code{cab}, \code{vb} or
#' \code{rho}). The eigenvalues take the standard error and interval of the
#' fit (\code{fit$L_sd}, \code{fit$L_ci}; \code{se_L}, \code{ci_L_lo},
#' \code{ci_L_hi}, rows \code{L_d1}, ... of \code{confint()}): a refit to a
#' network drawn from the fit shrinks them a second time, so the replicates
#' (\code{L_coefs}) are not centred on them.
#'
#' \strong{The parametric bootstrap} is a full parametric bootstrap of the AME
#' model: each replicate draws fresh additive random effects \code{a}, \code{b}
#' from their fitted dispersion (\code{va}, \code{vb}, \code{cab}) and fresh
#' residuals, holding \code{mu}, \code{beta} and the multiplicative term fixed.
#' Regenerating the additive effects (rather than holding the fitted \code{a},
#' \code{b} fixed) is what gives the intercept and node-covariate standard
#' errors their actor-level sampling-variability component. The effects of a
#' replicate are therefore those of its own draw, so the standard errors and
#' intervals of the actor effects (\code{se_a}, \code{se_b}, rows \code{a_},
#' \code{b_} of \code{confint()}) are those of the fit (\code{fit$a_sd},
#' \code{fit$b_sd}), named in \code{se_source}.
#'
#' \strong{Assumptions.} The block bootstrap treats the time slices as
#' exchangeable replicates of the static-effects model --- appropriate for that
#' model, but not for strongly trended or serially dependent series (use the
#' dynamic \code{\link{lame}} there). The block bootstrap needs at least ten
#' resampling blocks: on a panel that supplies fewer it is refused, and
#' \code{parametric} (the default) is the scheme to use. The MCMC
#' \code{\link{ame}} / \code{\link{lame}} path gives posterior summaries when
#' that is the target.
#'
#' @param object an \code{ame_als} object from \code{\link{ame_als}}
#'   or \code{\link{lame_als}}.
#' @param R integer number of bootstrap replicates (default 200); at least 40, as
#'   the ends of a 95\% interval from B replicates are the smallest and largest
#'   replicate unless B is at least 39 (a level that the valid replicates
#'   cannot support is refused by \code{confint()} and \code{tidy()}).
#'   A block bootstrap reads the ends of its interval from the tails of the
#'   replicates, so use 200 or more. The replicates run on forked workers on
#'   Unix, as many as the cores left free up to 8 and up to \code{OMP_NUM_THREADS}
#'   when that is a positive whole number (up to \code{k} with
#'   \code{options(lame.cores = k)}); the results do not depend on their number, and each
#'   worker holds the working memory of one fit.
#' @param type \code{"parametric"} (default) or \code{"block"}; see Description.
#' @param block_length block length for the block bootstrap: \code{1} (default)
#'   resamples time slices independently; an integer \code{> 1} draws contiguous
#'   blocks of that many slices (a moving-block bootstrap), appropriate when the
#'   series has short-run temporal dependence. Capped at \code{T}; ignored for
#'   the parametric bootstrap.
#' @param seed optional integer random seed.
#' @param verbose logical; print progress (default \code{TRUE}).
#' @param max_iter positive integer iteration budget for each refit (default
#'   200). A replicate that does not converge is retried on the same data
#'   with four times this budget. A normal-family refit that still fails also
#'   tries a fresh spectral start and, with a multiplicative term, seven
#'   starts from the fixed internal seed 6886, keeping the converged refit with
#'   the lowest objective. A replicate that still has not
#'   converged is dropped, and more than 5 percent dropped is an error.
#' @param tol positive convergence tolerance for each refit (default
#'   \code{1e-4}). A replicate within that of its limit is far inside the Monte
#'   Carlo error of the bootstrap, and a replicate whose latent factors are
#'   weakly determined comes to rest there, so a tighter value drops more
#'   replicates without changing an interval.
#' @param ... must be empty: an extra argument is refused.

#'
#' @return An object of class \code{"boot_ame"} with components including
#'   \code{coefs} (replicate intercept + regression coefficients), \code{se},
#'   \code{ci_lo}, \code{ci_hi}, \code{point_est}, \code{param_names};
#'   \code{vc_*} for the variance components; \code{a_coefs}, \code{b_coefs},
#'   \code{se_a}, \code{se_b}; \code{U_aligned}, \code{V_aligned},
#'   \code{U_raw}, \code{V_raw}, \code{se_U}, \code{se_V} (when \code{R > 0}
#'   and the factors are static; the analytic ones of the fit for the columns
#'   whose singular values are not separated; a symmetric fit has no
#'   \code{b} or \code{V} components and holds the eigenvalues in
#'   \code{L_coefs}, \code{point_L}, \code{se_L}, \code{ci_L_lo},
#'   \code{ci_L_hi}), \code{sv_separation} (the singular values of the point
#'   estimate, the gaps and their z-scores in bootstrap standard deviations, the
#'   threshold, and which columns are \code{resolved}) and \code{subspace} (the
#'   principal angles, in degrees, of the replicate factor spaces to the point
#'   estimate's, and their \code{largest} angle by side);
#'   \code{n_valid}, \code{n_total}, \code{n_failed}, \code{fail_reason}
#'   (per replicate: \code{""}, \code{"nonconverged"},
#'   \code{"error"} or \code{"nonfinite"}), \code{max_fail_share},
#'   \code{boot_refit_start} (the start each replicate kept),
#'   \code{optimum_check}, \code{n_other_start} (replicates that kept a start
#'   other than the warm one), \code{coef_uncentred} and \code{vc_uncentred}
#'   (the coefficients and variance components whose replicates are not
#'   centred on the estimate, when there are any), \code{withheld} (a data
#'   frame of the parameters the scheme gives no replicate standard error, their
#'   \code{kind} --- \code{"coefficient"} or \code{"vc"} or \code{"effects"} ---
#'   and the \code{reason}; \code{NULL} when the replicates cover every
#'   parameter), \code{se_source} (the parameters whose standard error and
#'   interval are the analytic ones of the fit, with the reason; \code{NULL}
#'   when there are none), \code{analytic} (those analytic errors), \code{n_blocks} (the number of resampling blocks of a block
#'   bootstrap, \code{NA} otherwise), \code{type}, \code{family}.
#'
#' @references
#' Minhas, S. and Hoff, P. D. (2025). Decomposing Network Dynamics: Social
#' Influence Regression. \emph{Political Analysis}. The block and parametric
#' bootstrap follow the inference scheme of \code{sir::boot_sir()} developed
#' for the SIR estimator.
#'
#' Hesterberg, T. C. (2015). What teachers should know about the bootstrap:
#' resampling in the undergraduate statistics curriculum. \emph{The American
#' Statistician} 69(4), 371--386.
#'
#' @seealso \code{\link{ame_als}} and \code{\link{lame_als}}, both of
#'   which accept \code{bootstrap = N}, \code{bootstrap_type},
#'   \code{bootstrap_block_length}, \code{bootstrap_seed} to do this
#'   work in a single call when you are about to fit the model
#'   anyway. \code{ame_als_bootstrap()} is the post-hoc path
#'   (bootstrap an \emph{already-fit} object without refitting from
#'   scratch). \code{\link{ame_als_refit}} for warm-start refits;
#'   \code{\link{confint.boot_ame}} for the bootstrap CI extractor.
#'
#' @examples
#' \donttest{
#' # twelve periods supply the ten resampling blocks the block scheme needs
#' set.seed(1)
#' u <- rnorm(15); v <- rnorm(15)
#' Y <- replicate(12, { m <- outer(u, v) + matrix(rnorm(225), 15, 15); diag(m) <- NA; m },
#'                simplify = FALSE)
#' fit <- lame_als(Y, R = 1, family = "normal", verbose = FALSE)
#' # post-hoc bootstrap of an existing fit:
#' bt <- ame_als_bootstrap(fit, R = 40, type = "block",
#'                             seed = 1, verbose = FALSE)
#' # the same in one call (`bootstrap` takes 40 replicates or more):
#' # fit_b <- lame_als(Y, R = 1, family = "normal", verbose = FALSE,
#' #                   bootstrap = 200, bootstrap_type = "block",
#' #                   bootstrap_seed = 1)
#' print(bt)
#' }
#'
#' @author Cassy Dorff, Shahryar Minhas, Tosin Salau
#' @export
ame_als_bootstrap <- function(
	object,
	R = 200,
	type = c("parametric", "block"),
	block_length = 1,
	seed = NULL,
	verbose = TRUE,
	max_iter = 200L,
	tol = 1e-4,
	...
) {
	.lame_refuse_dots(as.list(match.call(expand.dots = FALSE)$...), "ame_als_bootstrap")
	# the user's call, which update() of the bootstrap reruns, and the fit it was run on
	user_call <- match.call()
	.chk_fit_object(object, what = "a fast fit ({.fn ame_als}, or {.fn ame} or {.fn lame} with {.code method = \"als\"})")
	fit_mark <- if (inherits(object, "ame_als")) .ae_boot_fit_mark(object)
	# argument checks (R/check_args.R)
	type <- .chk_choice(type)
	.chk_count(block_length, min = 1)
	.chk_seed(seed, null_ok = TRUE)
	.chk_flag(verbose)
	.chk_count(max_iter, min = 1)
	.chk_number(tol, lower = 0, lower_open = TRUE)
	# a bootstrap keeps the orientation of its fit: a two-mode fit transposed to the user's orientation is
	# bootstrapped in its canonical orientation and the replicates transposed back (R/ame_als_orientation.R)
	hold_old <- .ae_orient$hold
	.ae_orient$hold <- TRUE
	on.exit(.ae_orient$hold <- hold_old, add = TRUE)
	if (inherits(object, "ame_als") && !is.null(object$orientation)) {
		bt <- ame_als_bootstrap(
			.ae_orient_canonical(object),
			R = R,
			type = type,
			block_length = block_length,
			seed = seed,
			verbose = verbose,
			max_iter = max_iter,
			tol = tol
		)
		bt <- .ae_orient_back(bt, object)
		bt$call <- user_call
		bt$fit_mark <- fit_mark
		return(bt)
	}
	# the fit's analytic errors, for the quantities the replicates give none
	analytic <- if (inherits(object, "ame_als")) .ae_boot_analytic(object)
	object <- .ae_product_restore(object)
	# the replicates are drawn from the fitted state and summarised against the reported values
	reported <- .ae_report_view(object)

	R <- .ae_boot_check_args(object, R, max_iter, tol)
	# as many valid replicates as the ends of a 95% interval need, from at least .ae_boot_min_requested
	min_valid <- .ae_boot_level_need(0.95)
	type <- .chk_choice(type)
	if (length(block_length) != 1L || !is.finite(block_length) ||
			block_length < 1) {
		.lame_abort("{.arg block_length} must be a single positive integer.")
	}
	block_length <- as.integer(block_length)
	# seed without disturbing the global RNG stream, as in ame_als()
	if (!is.null(seed)) {
		if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
			old_seed <- get(".Random.seed", envir = globalenv())
			on.exit(
				assign(".Random.seed", old_seed, envir = globalenv()),
				add = TRUE
			)
		} else {
			on.exit(
				if (exists(
					".Random.seed",
					envir = globalenv(),
					inherits = FALSE
				))
					rm(".Random.seed", envir = globalenv()),
				add = TRUE
			)
		}
		set.seed(seed)
	}
	# block_length capped at T, the length the moving-block resampler uses
	blk <- min(block_length, object$n_time)

	Tt <- object$n_time
	Rlat <- object$R
	nr <- object$dims$n_row
	nc <- object$dims$n_col
	family <- object$family
	rho_hat <- as.numeric(object$VC["rho"])
	if (!is.finite(rho_hat)) rho_hat <- 0
	s2_hat <- object$s2

	# object$s2 is already df-corrected in .ae_assemble(), so simulating with it centres the refits
	# on the point estimate
	s2_sim <- s2_hat

	# fitted additive contribution, swapped per replicate for a fresh draw
	ab_orig <- outer(as.numeric(object$a), as.numeric(object$b), "+")

	# the block scheme needs at least ten blocks (a single time slice has none): fewer is refused before
	# any replicate is drawn
	n_blocks <- if (identical(type, "block")) .ae_check_boot_blocks(Tt, blk, "type", "block_length") else NA_integer_

	if (identical(type, "parametric") && .ae_rho_required(object)) {
		.lame_abort(
			c(
				"Dyadic dependence is not estimated from the available reciprocal pairs.",
				"i" = "Use {.fn ame} or {.fn lame} (MCMC) to integrate uncertainty in dyadic dependence."
			),
			class = "lame_als_prediction"
		)
	}

	# headline parameters: intercept and regression coefficients
	# a fit with coefficient paths: every coefficient in every period (.ae_coef_cells)
	point_coef <- .ae_coef_flat(reported)
	param_names <- names(point_coef)
	n_par <- length(point_coef)

	boot_coefs <- matrix(NA_real_, R, n_par)
	colnames(boot_coefs) <- param_names
	vc_coefs <- matrix(NA_real_, R, 5)
	colnames(vc_coefs) <- names(object$VC)
	a_coefs <- matrix(NA_real_, R, nr)
	b_coefs <- matrix(NA_real_, R, nc)
	boot_converged <- logical(R) # did the warm-start refit converge
	# the replicates need no marginal likelihood (see .ae_mf_refit) and no uncertainty terms of their
	# standard errors (.ae_mf_finish): no summary reads them
	op_evidence <- options(lame.refit_evidence = FALSE, lame.eb_scale_uncertainty = FALSE)
	on.exit(options(op_evidence), add = TRUE)
	boot_refit_iterations <- integer(R)
	boot_refit_attempts <- integer(R)
	boot_refit_start <- rep("warm", R)
	fail_reason <- character(R) # why a replicate was dropped ("" = kept)
	# replicates that may be dropped: 5 percent of those asked for. Where that leaves fewer valid ones
	# than a 95% interval needs (R = 40 with two dropped), replicates are added until it has them
	max_fail <- floor(.ae_boot_max_fail * R + 1e-9)
	first_failed <- NULL
	uv_track <- Rlat > 0 && is.matrix(object$U) && is.matrix(object[["V"]])
	U_raw <- V_raw <- U_aln <- V_aln <- L_coefs <- uv_ok <- sv_boot <- NULL
	if (uv_track) {
		U_raw <- matrix(NA_real_, R, nr * Rlat)
		U_aln <- matrix(NA_real_, R, nr * Rlat)
		V_raw <- matrix(NA_real_, R, nc * Rlat)
		V_aln <- matrix(NA_real_, R, nc * Rlat)
		sv_boot <- matrix(NA_real_, R, Rlat) # singular values of each replicate's product
		uv_ok <- logical(R) # finite U and V
		if (object$symmetric) L_coefs <- matrix(NA_real_, R, Rlat)
	}

	if (verbose) .ae_boot_header(type, R, family, nr, nc, Tt, Rlat)

	# the resample of one replicate: time slices of a block resample, or outcomes simulated from the fit
	draw_one <- function() .ae_boot_draw(object, type, blk, Tt, nr, nc, ab_orig, rho_hat, s2_sim)

	# refit from the warm start (and the original fit's start, see .ae_boot_refit), keeping what the
	# summaries read; per-replicate warnings are suppressed as the original fit raised them
	refit_one <- function(dr) .ae_boot_refit_one(dr, object, reported, max_iter, tol, uv_track)

	# store replicate b, and stop once the dropped share exceeds the cap, since later replicates cannot
	# bring it back
	keep_one <- function(b, rec) {
		boot_refit_attempts[b] <<- rec$attempts
		boot_refit_iterations[b] <<- rec$iterations
		if (rec$has_fit) boot_refit_start[b] <<- rec$start
		if (!is.null(rec$coef)) {
			boot_coefs[b, ] <<- rec$coef
			vc_coefs[b, ] <<- rec$vc
			a_coefs[b, ] <<- rec$a
			b_coefs[b, ] <<- rec$b
			boot_converged[b] <<- rec$converged
			if (!is.null(rec$uv)) {
				U_raw[b, ] <<- rec$uv$U_raw
				V_raw[b, ] <<- rec$uv$V_raw
				U_aln[b, ] <<- rec$uv$U_aln
				V_aln[b, ] <<- rec$uv$V_aln
				sv_boot[b, ] <<- rec$uv$sv
				if (!is.null(rec$uv$L)) L_coefs[b, ] <<- rec$uv$L
				uv_ok[b] <<- TRUE
			}
		}
		if (nzchar(rec$reason)) {
			fail_reason[b] <<- rec$reason
			if (is.null(first_failed)) first_failed <<- list(
				replicate = b,
				fit = rec$last_fit,
				error = rec$error
			)
			if (sum(nzchar(fail_reason)) > max_fail) {
				.ae_boot_abort_failed(
					fail_reason,
					R,
					max_fail,
					first_failed,
					max_iter,
					b
				)
			}
		}
		invisible(NULL)
	}

	.ae_boot_run_replicates(R, verbose, draw_one, refit_one, keep_one)

	# the replicates a 95% interval needs, where dropped ones left fewer: one more each, drawn after
	# the others, until it has them or the dropped share exceeds the cap (keep_one() stops it there)
	grow <- function(x) if (is.matrix(x)) rbind(x, matrix(NA, 1L, ncol(x))) else if (is.null(x)) x else c(x, x[NA_integer_][1L])
	while (sum(stats::complete.cases(boot_coefs)) < min_valid) {
		R <- R + 1L
		boot_coefs <- grow(boot_coefs); vc_coefs <- grow(vc_coefs); a_coefs <- grow(a_coefs); b_coefs <- grow(b_coefs)
		boot_converged <- c(boot_converged, FALSE)
		boot_refit_iterations <- c(boot_refit_iterations, 0L)
		boot_refit_attempts <- c(boot_refit_attempts, 0L)
		boot_refit_start <- c(boot_refit_start, "warm")
		fail_reason <- c(fail_reason, "")
		if (uv_track) {
			U_raw <- grow(U_raw); V_raw <- grow(V_raw); U_aln <- grow(U_aln); V_aln <- grow(V_aln)
			sv_boot <- grow(sv_boot); uv_ok <- c(uv_ok, FALSE)
			if (!is.null(L_coefs)) L_coefs <- grow(L_coefs)
		}
		keep_one(R, refit_one(draw_one()))
	}
	valid <- stats::complete.cases(boot_coefs)
	n_valid <- sum(valid)
	n_nonconverged <- sum(valid & !boot_converged)
	n_failed <- R - n_valid
	if (n_failed > 0L && verbose) {
		cli::cli_alert_info("{n_failed} of {R} replicate{?s} could not be refit and {?was/were} dropped ({.val {sum(fail_reason == 'nonconverged')}} not converged, {.val {sum(fail_reason %in% c('error', 'nonfinite'))}} refit error or non-finite).")
	}

	col_sd <- function(M, v) apply(M[v, , drop = FALSE], 2, stats::sd, na.rm = TRUE)
	col_q <- function(M, v, pr) apply(M[v, , drop = FALSE], 2, .ae_boot_quantile, pr = pr)

	# end points of the 95% interval and the variance intervals (.ae_boot_intervals())
	iv <- .ae_boot_intervals(boot_coefs, vc_coefs, valid, type, n_blocks, object, col_q)
	n_blocks_used <- iv$n_blocks_used; pr95 <- iv$pr95
	ci_lo_vec <- iv$ci_lo_vec; ci_hi_vec <- iv$ci_hi_vec; vc_ci <- iv$vc_ci
	out <- list(
		coefs = boot_coefs,
		se = col_sd(boot_coefs, valid),
		ci_lo = ci_lo_vec,
		ci_hi = ci_hi_vec,
		point_est = point_coef,
		param_names = param_names,
		vc_coefs = vc_coefs,
		vc_se = col_sd(vc_coefs, valid),
		vc_ci_lo = vc_ci[1L, ],
		vc_ci_hi = vc_ci[2L, ],
		vc_point_est = object$VC,
		a_coefs = a_coefs,
		b_coefs = b_coefs,
		se_a = .ae_boot_col_sd(a_coefs, valid),
		se_b = .ae_boot_col_sd(b_coefs, valid),
		point_a = reported$a,
		point_b = reported$b,
		n_valid = n_valid,
		n_total = R,
		n_nonconverged = n_nonconverged,
		n_failed = n_failed,
		fail_reason = fail_reason,
		max_fail_share = .ae_boot_max_fail,
		boot_converged = boot_converged,
		boot_refit_attempts = boot_refit_attempts,
		boot_refit_start = boot_refit_start,
		boot_refit_iterations = boot_refit_iterations,
		refit_tol = tol,
		optimum_check = .ae_boot_optimum_check,
		n_other_start = sum(valid & boot_refit_start != "warm"),
		uv_summary = uv_track,
		type = type,
		block_length = if (type == "block") blk else NA_integer_,
		n_blocks = n_blocks_used,
		family = family,
		mode = object$mode,
		symmetric = object$symmetric,
		R = Rlat,
		# actor names in dims, so confint() labels intervals with them
		dims = c(
			object$dims,
			list(
				row_names = names(object$a) %||% object$row_names,
				col_names = names(object$b) %||% object$col_names
			)
		),
		n_time = Tt,
		call = user_call,
		fit_mark = fit_mark
	)

	if (uv_track) {
		out <- .ae_boot_uv_summary(out, valid & uv_ok, U_raw, V_raw, U_aln, V_aln, sv_boot, L_coefs, reported, object,
			nr, nc, pr95, col_sd, col_q)
	}

	if (isTRUE(object$symmetric)) out <- .ae_boot_symmetric(out, reported)
	out <- .ae_boot_drop_vc(out, .lame_vc_absent(object))
	out <- .ae_boot_apply_withheld(out, .ae_boot_withheld(object, type))
	# the columns without product that the report of a fit of a build before 1.4.5 dropped leave the bootstrap report too
	empty <- object$eb$retirement$empty_columns
	if (length(empty) && !is.null(out$se_U)) out <- .ae_boot_drop_empty(out, object, empty, nr, nc)
	class(out) <- "boot_ame"

	# a coefficient or variance component outside the 95% interval of its replicates (named in
	# coef_uncentred, vc_uncentred) and every quantity the scheme withholds take the analytic error
	out <- .ae_boot_check_centred(out)
	out$analytic <- analytic
	.ae_boot_fill(out)
}

# the R replicates of a bootstrap: each resample drawn (draw_one()), refit (refit_one()) and stored
# (keep_one()) in replicate order, on forked workers where cores are free. the resamples are drawn here in
# replicate order and a worker redraws each of its replicates from the generator state its draw started at,
# so the replicates do not depend on the workers
.ae_boot_run_replicates <- function(R, verbose, draw_one, refit_one, keep_one) {
	workers <- .ame_core_workers(R)
	if (workers <= 1L) {
		for (b in seq_len(R)) {
			if (verbose && b %% 25 == 0) cli::cli_inform("Bootstrap {.val {b}}/{.val {R}}")
			keep_one(b, refit_one(draw_one()))
		}
	} else {
		# the resamples are drawn here in replicate order; a worker redraws each of its replicates from
		# the generator state its draw started at, so the replicates do not depend on the workers
		states <- vector("list", R)
		drawn <- vector("list", R)
		for (b in seq_len(R)) {
			if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
				states[[b]] <- get(".Random.seed", envir = globalenv())
				draw_one()
			} else {
				drawn[[b]] <- draw_one()
			}
		}
		after <- get(".Random.seed", envir = globalenv())
		one <- function(b) {
			if (is.null(states[[b]])) return(refit_one(drawn[[b]]))
			assign(".Random.seed", states[[b]], envir = globalenv())
			refit_one(draw_one())
		}
		recs <- .ae_fork_map(R, one, workers)
		for (b in seq_len(R)) {
			if (verbose && b %% 25 == 0) cli::cli_inform("Bootstrap {.val {b}}/{.val {R}}")
			rec <- .ae_fork_take(recs[[b]], one, b)
			# the generator as it stood after the draw of replicate b, for a bootstrap that stops at b
			assign(".Random.seed", if (b < R) states[[b + 1L]] else after, envir = globalenv())
			keep_one(b, rec)
		}
	}
	invisible(NULL)
}

# the opening lines of a verbose bootstrap
.ae_boot_header <- function(type, R, family, nr, nc, Tt, Rlat) {
	cli::cli_h3("Bootstrap for fast AME fit")
	cli::cli_text("Type: {.field {type}} | Replicates: {.val {R}} | Family: {.field {family}}")
	shown <- .ae_orient_dims(nr, nc)
	cli::cli_text("Network: {shown[1]} x {shown[2]}, {Tt} time slice{?s}, R = {Rlat}")
}

# the 95% intervals of a bootstrap from the valid replicates `valid`: percentile end points of the
# coefficients (expanded levels for a block resample, .ae_level_probs()), and of the variance components,
# where va and vb of a parametric bootstrap take the wider of the percentile interval and the one with their
# shift removed (.ae_vc_interval), rho and cab likewise (.ae_shift_interval). returns list(n_blocks_used,
# pr95, ci_lo_vec, ci_hi_vec, vc_ci)
.ae_boot_intervals <- function(boot_coefs, vc_coefs, valid, type, n_blocks, object, col_q) {
	# end points of the 95% interval: expanded percentile levels for a block resample
	n_blocks_used <- if (identical(type, "block")) n_blocks else NA_integer_
	pr95 <- .ae_level_probs(0.95, type, n_blocks_used)
	ci_lo_vec <- col_q(boot_coefs, valid, pr95[1])
	ci_hi_vec <- col_q(boot_coefs, valid, pr95[2])

	# variance intervals: va and vb of a parametric bootstrap take the wider of the percentile interval and
	# the one with their shift removed (.ae_vc_interval), rho and cab likewise (.ae_shift_interval)
	vc_ci <- col_q(vc_coefs, valid, pr95)
	if (identical(type, "parametric")) {
		for (v in intersect(c("va", "vb"), colnames(vc_coefs))) {
			vc_ci[, v] <- .ae_vc_interval(vc_coefs[valid, v], as.numeric(object$VC[v]), pr95)
		}
		for (v in intersect(c("rho", "cab"), colnames(vc_coefs))) {
			vc_ci[, v] <- .ae_shift_interval(vc_coefs[valid, v], as.numeric(object$VC[v]), pr95, z = identical(v, "rho"))
		}
	}
	list(n_blocks_used = n_blocks_used, pr95 = pr95, ci_lo_vec = ci_lo_vec, ci_hi_vec = ci_hi_vec, vc_ci = vc_ci)
}

# the checks of ame_als_bootstrap() on the fit `object` and the controls: a converged static fit of an
# estimator with a bootstrap, a replicate count `R` the intervals can use, and max_iter and tol of a refit.
# returns R as an integer
.ae_boot_check_args <- function(object, R, max_iter, tol) {
	if (!inherits(object, "ame_als")) {
		.lame_abort("{.arg object} must be an {.cls ame_als} object from {.fn ame_als} or {.fn lame_als}.")
	}
	if (length(max_iter) != 1L || !is.finite(max_iter) || max_iter < 1 ||
			max_iter > .Machine$integer.max %/% 4L || max_iter != as.integer(max_iter) || length(tol) != 1L ||
			!is.finite(tol) || tol <= 0) {
		.lame_abort("Supply a positive integer {.arg max_iter} and positive finite {.arg tol}.")
	}
	if (length(R) != 1L || !is.numeric(R) || !is.finite(R) || R != round(R) || R < 1) {
		.lame_abort("{.arg R} must be a single positive whole number of replicates.", class = "lame_bad_argument")
	}
	R <- as.integer(R)
	# estimators without a bootstrap are refused before the replicate count is checked; a dynamic
	# empirical-Bayes fit carries its own standard errors
	.ae_fit_estimator(object)
	if (.ae_is_dynamic_als(object)) {
		se_kind <- if (identical(object$family, "normal")) "the exact Gaussian standard errors given the hyperparameters" else "Laplace standard errors"
		.lame_abort(
			c(
				"A bootstrap is not offered for the dynamic empirical-Bayes estimator.",
				"i" = "It carries {se_kind}: {.code vcov(fit)}, {.code confint(fit)}, {.code summary(fit)} and {.code fit$eb$se}.",
				"i" = "For posterior summaries use {.fn lame} with {.code method = \"mcmc\"}, optionally warm-started with {.code start_vals = als_start_vals(fit)}."
			),
			class = c("lame_dynamic_eb_unsupported", "lame_als_eb")
		)
	}
	.ae_check_bootstrap_n(R, "R")
	if (!isTRUE(object$converged)) {
		.lame_abort(
			c(
				"Bootstrap intervals require a converged original fit.",
				"i" = "Refit with a larger iteration budget and inspect the convergence diagnostics."
			),
			class = "lame_als_bootstrap_convergence"
		)
	}
	R
}

# the resample of one bootstrap replicate of `object`: the time slices of a block resample (blocks of `blk`
# slices), or outcomes simulated from the fit with fresh additive effects in place of `ab_orig`, the noise
# at variance `s2_sim` and the dyadic correlation `rho_hat`. returns list(Y, X)
.ae_boot_draw <- function(object, type, blk, Tt, nr, nc, ab_orig, rho_hat, s2_sim) {
	Y_b <- NULL; X_b <- object[["X"]]

	if (type == "block") {
		if (blk <= 1L) {
			t_idx <- sample.int(Tt, Tt, replace = TRUE)
		} else {
			# moving-block resample: contiguous blocks of `blk` slices, wrapped circularly so every
			# slice has equal inclusion probability
			n_blk <- ceiling(Tt / blk)
			starts <- sample.int(Tt, n_blk, replace = TRUE)
			t_idx <- unlist(lapply(
				starts,
				function(s) ((s - 1L + seq_len(blk) - 1L) %% Tt) + 1L
			))[seq_len(Tt)]
		}
		Y_b <- object$Y[, , t_idx, drop = FALSE]
		X_b <- object[["X"]][, , , t_idx, drop = FALSE]
	} else {
		# parametric, response scale: simulate outcomes from the fitted model with fresh additive
		# effects; mu, beta and the multiplicative term stay fixed
		Y_b <- array(NA_real_, dim = c(nr, nc, Tt))
		ab_new <- .ae_boot_draw_ab(object)
		for (t in seq_len(Tt)) {
			ez <- object$EZ[[t]] - ab_orig + ab_new
			ez[!is.finite(ez)] <- 0 # the unipartite diagonal of EZ is NA
			yt <- .ae_boot_draw_response(object, ez, rho_hat, s2_sim)
			yt <- as.matrix(yt)
			storage.mode(yt) <- "double"
			# symmetric model: mirror the upper triangle so each tie has one draw and the right variance
			if (object$symmetric) {
				yt[lower.tri(yt)] <- 0
				yt <- yt + t(yt)
			}
			# keep the observed-cell pattern of the data, so a replicate carries no more information than
			# the original fit had
			yt[is.na(object$Y[, , t])] <- NA_real_
			Y_b[, , t] <- yt
		}
	}
	list(Y = Y_b, X = X_b)
}

# the refit of one bootstrap replicate `dr` (.ae_boot_refit()), reduced to what the summaries read: its
# coefficients, variance components, effects and, when `uv_track`, its factors Procrustes-aligned to the
# reported ones; `reason` names why a replicate is dropped ("" when kept)
.ae_boot_refit_one <- function(dr, object, reported, max_iter, tol, uv_track) {
	res <- tryCatch(
		.ae_boot_refit(object, dr$Y, dr$X, max_iter, tol),
		error = .lame_halt_through(function(e) list(
			fit = NULL,
			attempts = 0L,
			iterations = max_iter,
			start = NA_character_,
			error = e,
			last_fit = NULL
		))
	)
	out <- list(attempts = res$attempts, iterations = res$iterations, has_fit = FALSE, reason = "")
	fit_b <- res$fit
	if (is.null(fit_b)) {
		out$reason <- if (!is.null(res$error)) "error" else "nonconverged"
	} else {
		out$has_fit <- TRUE
		out$start <- res$start
		cf <- .ae_coef_flat(fit_b)
		eff_b <- .ae_boot_effects(fit_b, object)
		if (all(is.finite(cf)) && eff_b$ok) {
			out$coef <- cf
			out$vc <- fit_b$VC
			out$a <- eff_b$a
			out$b <- eff_b$b
			out$converged <- isTRUE(fit_b$converged)
			if (uv_track && is.matrix(fit_b$U) && is.matrix(fit_b[["V"]]) &&
					all(is.finite(fit_b$U)) && all(is.finite(fit_b[["V"]]))) {
				# Procrustes-align the replicate U, V to the original fit
				src <- rbind(fit_b$U, fit_b[["V"]])
				tgt <- rbind(reported$U, reported[["V"]])
				Rrot <- .ae_procrustes(src, tgt)
				out$uv <- list(
					U_raw = c(fit_b$U),
					V_raw = c(fit_b[["V"]]),
					U_aln = c(fit_b$U %*% Rrot),
					V_aln = c(fit_b[["V"]] %*% Rrot),
					sv = .ae_boot_sv(fit_b),
					L = if (object$symmetric && !is.null(fit_b$L)) fit_b$L
				)
			}
		} else {
			out$reason <- "nonfinite"
		}
	}
	if (nzchar(out$reason)) {
		out$last_fit <- res$last_fit
		out$error <- res$error
	}
	out
}

# the factor summary of a bootstrap `out` over the replicates `vuv` with finite factors: the raw and aligned
# draws, the separation of the singular values and the subspace angles, and the column-wise standard errors
# (and the eigenvalue intervals of a symmetric fit) where the columns are separated. returns `out`
.ae_boot_uv_summary <- function(out, vuv, U_raw, V_raw, U_aln, V_aln, sv_boot, L_coefs, reported, object, nr, nc, pr95,
		col_sd, col_q) {
	out$n_valid_uv <- sum(vuv)
	if (out$n_valid_uv > 0) {
		out$U_raw <- U_raw; out$V_raw <- V_raw
		out$U_aligned <- U_aln; out$V_aligned <- V_aln
		out$point_U <- reported$U; out$point_V <- reported[["V"]]
		# columns whose singular values are not separated from a neighbour's have no column-wise standard error
		sep <- .ae_boot_separation(reported, sv_boot[vuv, , drop = FALSE])
		out$sv_separation <- sep
		out$subspace <- .ae_boot_subspace(
			reported,
			U_raw[vuv, , drop = FALSE],
			V_raw[vuv, , drop = FALSE]
		)
		na_cols <- function(se, n) {
			for (k in which(!sep$resolved)) se[(k - 1L) * n + seq_len(n)] <- NA_real_
			se
		}
		out$se_U <- na_cols(col_sd(U_aln, vuv), nr)
		out$se_V <- na_cols(col_sd(V_aln, vuv), nc)
		out$se_U_raw <- na_cols(col_sd(U_raw, vuv), nr)
		out$se_V_raw <- na_cols(col_sd(V_raw, vuv), nc)
		if (object$symmetric && !is.null(L_coefs)) {
			out$L_coefs <- L_coefs
			out$se_L <- col_sd(L_coefs, vuv)
			out$ci_L_lo <- col_q(L_coefs, vuv, pr95[1])
			out$ci_L_hi <- col_q(L_coefs, vuv, pr95[2])
			out$point_L <- reported$L
		}
	}
	out
}

# the factor columns `empty` that the report of a fit of a build before 1.4.5 dropped leave a bootstrap `out` too:
# their standard errors, positions, replicate draws, eigenvalues and separation flags. returns `out`
.ae_boot_drop_empty <- function(out, object, empty, nr, nc) {
	Rf <- object$eb$retirement$fitted_rank
	keep <- setdiff(seq_len(Rf), empty)
	cols <- function(x, n) if (is.null(x) || length(x) != n * Rf) x else as.vector(
		matrix(x, n, Rf)[, keep, drop = FALSE]
	)
	out$se_U <- cols(out$se_U, nr); out$se_U_raw <- cols(out$se_U_raw, nr)
	out$se_V <- cols(out$se_V, nc); out$se_V_raw <- cols(out$se_V_raw, nc)
	for (k in c("point_U", "point_V")) if (is.matrix(out[[k]])) out[[k]] <- out[[k]][, keep, drop = FALSE]
	# so do the replicate positions (one row per replicate) and the separation flags of the columns,
	# which confint() reads beside the reported positions
	draws <- function(x, n) if (!is.matrix(x) || ncol(x) != n * Rf) x else x[, as.vector(outer(seq_len(n), (keep - 1L) * n, "+")), drop = FALSE]
	out$U_aligned <- draws(out$U_aligned, nr); out$U_raw <- draws(out$U_raw, nr)
	out$V_aligned <- draws(out$V_aligned, nc); out$V_raw <- draws(out$V_raw, nc)
	# and the eigenvalues of a symmetric fit
	for (k in c("se_L", "ci_L_lo", "ci_L_hi", "point_L")) out[[k]] <- cols(out[[k]], 1L)
	out$L_coefs <- draws(out$L_coefs, 1L)
	if (length(out$sv_separation$resolved) == Rf) out$sv_separation$resolved <- out$sv_separation$resolved[keep]
	out
}

# S3 methods for boot_ame objects

#' Print bootstrap results for a fast AME fit
#'
#' @param x a \code{boot_ame} object.
#' @param digits number of digits to display.
#' @param ... must be empty: an extra argument is refused.
#' @return \code{x}, invisibly.
#' @method print boot_ame
#' @export
print.boot_ame <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
	# argument checks (R/check_args.R)
	.chk_digits(digits)
	.lame_refuse_dots(list(...), "print")
	.lame_cli_stdout({
		drop_note <- if (isTRUE(x$n_failed > 0)) {
			paste0(" (", x$n_failed, " dropped: not converged or refit error)")
		} else {
			""
		}
		cli::cli_text("")
		cli::cli_text("{.strong Bootstrap results: fast AME estimator}")
		cli::cli_text("Type: {.field {x$type}} | Family: {.field {x$family}} | Replicates: {.val {x$n_valid}}/{.val {x$n_total}} valid{drop_note}")
		tab <- cbind(
			Estimate = x$point_est,
			`Boot SE` = x$se,
			`2.5%` = x$ci_lo,
			`97.5%` = x$ci_hi
		)
		rownames(tab) <- x$param_names
		cli::cli_text("")
		cli::cli_verbatim(utils::capture.output(print(round(tab, digits))))
		cli::cli_text("")
		cli::cli_text(cli::col_grey(if (isTRUE(x$symmetric)) {
			"beta, a, the eigenvalues L and the variance components aggregate directly; U is Procrustes-aligned."
		} else "beta, a, b and variance components aggregate directly; U/V are Procrustes-aligned."))
		.ae_print_block_levels(x)
		.ae_print_withheld(x)
	})
	invisible(x)
}

# levels the end points of a block interval are read at
.ae_print_block_levels <- function(x) {
	if (identical(x$type, "block") && is.finite(x$n_blocks %||% NA_real_)) {
		pr <- 100 * .ae_boot_probs(x, 0.95)
		cli::cli_text(
			cli::col_grey("Block resample of {x$n_blocks} blocks: the interval ends are the {signif(pr[1], 2)}% and {signif(pr[2], 3)}% quantiles of the replicates.")
		)
	}
	invisible(NULL)
}

# one line per reason on the parameters without a standard error or interval
.ae_print_withheld <- function(x) {
	lines <- .ae_boot_withheld_lines(x)
	for (l in lines) cli::cli_text("{l}")
	if (length(lines) && identical(x$type, "block")) {
		cli::cli_text("{.code type = \"parametric\"} gives intervals for them.")
	}
	invisible(NULL)
}

#' Summarize bootstrap results for a fast AME fit
#'
#' @param object a \code{boot_ame} object.
#' @param digits digits of the printed summary, kept in the summary for its print method (whose own \code{digits} overrides it).
#' @param ... must be empty: an extra argument is refused.
#' @return An object of class \code{"summary.boot_ame"}, printed as a set of
#'   tables.
#' @method summary boot_ame
#' @export
summary.boot_ame <- function(object, digits = NULL, ...) {
	.lame_refuse_dots(list(...), "summary")
	# its 95% intervals need the replicates that level needs
	.ae_boot_check_level(object$n_valid, 0.95, arg = NULL)
	.lame_summary_digits(structure(list(boot = object), class = "summary.boot_ame"), digits)
}

#' @rdname summary.boot_ame
#' @param x a \code{summary.boot_ame} object.
#' @method print summary.boot_ame
#' @export
print.summary.boot_ame <- function(x, digits = attr(x, "digits") %||% 4, ...) {
	.lame_refuse_dots(list(...), "print")
	# argument checks (R/check_args.R)
	.chk_digits(digits)
	.lame_cli_stdout({
		object <- x$boot
		cli::cli_h1("Bootstrap results: fast AME estimator")
		cli::cli_text("Type: {.field {object$type}} | Family: {.field {object$family}} | Mode: {.field {object$mode}}")
		if (identical(object$type, "block") && isTRUE(object$block_length > 1L)) {
			cli::cli_text("Moving-block resample: block length {.val {object$block_length}}")
		}
		.ae_print_block_levels(object)
		cli::cli_text("Replicates: {.val {object$n_valid}} valid of {.val {object$n_total}} ({round(100 * object$n_valid / object$n_total, 1)}%); every one converged")
		if (isTRUE(object$n_failed > 0)) {
			cli::cli_text("Dropped (not in the intervals): {.val {object$n_failed}}, at most {.val {floor(object$max_fail_share * object$n_total)}} allowed")
		}
		if (!is.null(object$optimum_check)) {
			cli::cli_text("Optimum check of each replicate: {object$optimum_check}")
		}
		cli::cli_text("Network: {object$dims$n_row} x {object$dims$n_col}, {object$n_time} time slice{?s}, R = {object$R}")

		cli::cli_rule()
		cli::cli_text("{.strong Regression coefficients}")
		tab <- cbind(
			Estimate = object$point_est,
			`Boot SE` = object$se,
			`2.5%` = object$ci_lo,
			`97.5%` = object$ci_hi
		)
		rownames(tab) <- object$param_names
		covers0 <- object$ci_lo <= 0 & object$ci_hi >= 0
		tab <- cbind(round(tab, digits), sig = ifelse(is.na(covers0) | covers0, "", "*"))
		cli::cli_verbatim(utils::capture.output(print(noquote(tab))))
		cli::cli_text(cli::col_grey("* = 95% percentile CI excludes zero"))


		cli::cli_rule()
		cli::cli_text("{.strong Variance components}")
		vtab <- cbind(
			Estimate = object$vc_point_est,
			`Boot SE` = object$vc_se,
			`2.5%` = object$vc_ci_lo,
			`97.5%` = object$vc_ci_hi
		)
		# the components the model has and estimates (see .ae_vc_print)
		vtab <- .ae_vc_print(object, vtab)$table
		cli::cli_verbatim(utils::capture.output(print(round(vtab, digits))))
		if (!is.null(object$vc_uncentred) && nrow(object$vc_uncentred)) {
			un <- object$vc_uncentred
			items <- paste0(
				un$component,
				" (estimate ",
				signif(un$estimate, digits),
				", replicates ",
				signif(un$lo, digits),
				" to ",
				signif(un$hi, digits),
				")"
			)
			lead <- if (any(
				un$component %in% object$se_source$parameter
			)) "Analytic standard error and interval for" else "No interval for"
			cli::cli_text("{lead} {paste(items, collapse = '; ')}: the replicates are not centred on the estimate, which a percentile interval cannot describe.")
		}

		.ae_print_withheld(object)

		cli::cli_rule()
		cli::cli_text("{.strong Additive effects} (rotation-invariant, aggregated directly)")
		# an actor at the boundary in some replicates has an infinite SE; the mean is over the others,
		# with the count shown
		se_line <- function(se, lbl) {
			if (!any(is.finite(se))) {
				cli::cli_text("{lbl}: no standard error")
				return(invisible(NULL))
			}
			n_inf <- sum(is.infinite(se))
			txt <- sprintf(
				"%s: mean |SE| = %s",
				lbl,
				round(mean(se[is.finite(se)]), digits)
			)
			if (n_inf > 0L) {
				txt <- sprintf(
					"%s (%d actor%s at the boundary in some replicates: SE Inf, interval open on that side)",
					txt,
					n_inf,
					if (n_inf > 1L) "s" else ""
				)
			}
			cli::cli_text("{txt}")
		}
		# a bipartite network has row and column actors, not senders and receivers
		bip <- identical(object$mode, "bipartite")
		sym <- isTRUE(object$symmetric)
		# a symmetric model has one effect per actor
		se_line(object$se_a, if (bip) "Row a" else if (sym) "Actor a" else "Sender a")
		if (!sym) se_line(object$se_b, if (bip) "Column b" else "Receiver b")

		if (object$R > 0) {
			if (isFALSE(object$uv_summary)) {
				cli::cli_text("{.strong Multiplicative factors}: the latent product is withheld, so replicates carry no common point estimate to align to.")
			} else if (is.null(object$se_U)) {
				cli::cli_text("{.strong Multiplicative factors}: no replicate produced finite U/V.")
			} else if (object$symmetric) {
				cli::cli_text("{.strong Multiplicative factors} (symmetric eigenmodel; {object$n_valid_uv} replicate{?s})")
				cli::cli_text("Eigenvalues L  point: {paste(sprintf('%.3f', object$point_L), collapse = ', ')}")
				cli::cli_text("Eigenvalues L  SE: {paste(sprintf('%.3f', object$se_L), collapse = ', ')}")
				cli::cli_text("Eigenvalues L  95% interval: {paste(sprintf('(%.3f, %.3f)', object$ci_L_lo, object$ci_L_hi), collapse = ', ')}")
				cli::cli_text(
					cli::col_grey("L (eigenvalues) is the primary multiplicative-uncertainty summary; U columns are sign/eigenspace-identified only.")
				)
			} else {
				cli::cli_text("{.strong Multiplicative factors} (Procrustes-aligned; {object$n_valid_uv} replicate{?s})")
				if (any(object$sv_separation$resolved) && any(is.finite(object$se_U))) {
					cli::cli_text("U: mean SE = {round(mean(object$se_U, na.rm = TRUE), 4)} (raw, unaligned: {round(mean(object$se_U_raw, na.rm = TRUE), 4)})")
					cli::cli_text("V: mean SE = {round(mean(object$se_V, na.rm = TRUE), 4)} (raw, unaligned: {round(mean(object$se_V_raw, na.rm = TRUE), 4)})")
				}
			}
		}
		if (object$R > 0 && !isFALSE(object$uv_summary) && !is.null(object$sv_separation)) {
			sp <- object$sv_separation
			if (!all(sp$resolved)) {
				cols <- paste(which(!sp$resolved), collapse = ", ")
				gaps <- paste(sprintf("%.1f", sp$z), collapse = ", ")
				cli::cli_text("Factor column(s) {cols} not separated, so without a column-wise standard error (NA). Adjacent singular values are separated when their gap is at least {sp$threshold} bootstrap standard deviations of the gap; the gaps are {gaps}.")
			}
			la <- object$subspace$largest
			u_txt <- paste(sprintf("%.1f", la["U", c("median", "q95")]), collapse = ", ")
			v_txt <- if ("V" %in% rownames(la)) {
				paste0("; V ", paste(sprintf("%.1f", la["V", c("median", "q95")]), collapse = ", "))
			} else ""
			cli::cli_text("Subspace, largest principal angle to the point estimate (degrees; median, 95th percentile): U {u_txt}{v_txt}")
		}
	})
	invisible(x)
}

#' Confidence intervals from a fast AME bootstrap
#'
#' Bootstrap confidence intervals for the intercept and regression
#' coefficients of a fast AME fit.
#'
#' @param object a \code{boot_ame} object.
#' @param parm character vector of parameter names, or integer indices. If
#'   \code{NULL} (default), all coefficients are returned.
#' @param level confidence level (default 0.95).
#' @param ci_type interval type: \code{"percentile"} (default) uses the
#'   replicate quantiles directly (for a block bootstrap, those at the
#'   expanded percentile levels of \code{\link{ame_als_bootstrap}}) and
#'   matches the intervals reported by
#'   \code{summary()} and \code{tidy()} on the same fit; \code{"basic"}
#'   reflects the replicate quantiles about the point estimate
#'   (\eqn{2\hat\theta - q}), which corrects first-order bias and can be
#'   preferable for binary and Poisson fits on small samples.
#' @param which which uncertainty channel to return: \code{"all"} (default,
#'   intercept + regression coefficients + variance components + sender effects
#'   + receiver effects + multiplicative U/V), or a single channel:
#'   \code{"beta"}, \code{"vc"}, \code{"a"}, \code{"b"}, \code{"U"},
#'   \code{"V"}, \code{"L"}. A symmetric model has the channels
#'   \code{"beta"}, \code{"vc"}, \code{"a"}, \code{"U"} and \code{"L"} (its
#'   eigenvalues, rows \code{L_d1}, ...); a directed or two-mode one has no
#'   \code{"L"}. A channel the model does not have is refused (class
#'   \code{lame_bad_argument}).
#' @param ... must be empty: an extra argument is refused.
#' @return A matrix with one row per parameter and lower/upper bound columns.
#'   The rows of the \code{U} and \code{V} columns whose singular values are
#'   not separated from a neighbour's, of a coefficient or variance component
#'   whose replicates are not centred on it (\code{coef_uncentred},
#'   \code{vc_uncentred}), and of a parameter the bootstrap returns no
#'   interval for (\code{withheld}), are the analytic Wald intervals of the fit
#'   (\code{se_source}); see \code{\link{ame_als_bootstrap}}.
#' @method confint boot_ame
#' @export
confint.boot_ame <- function(
	object,
	parm = NULL,
	level = 0.95,
	ci_type = c("percentile", "basic"),
	which = c("all", "beta", "vc", "a", "b", "U", "V", "L"),
	...
) {
	# argument checks (R/check_args.R)
	.lame_refuse_dots(list(...), "confint")
	.chk_select(parm)
	.chk_prob(level, lower_open = TRUE, upper_open = TRUE)
	ci_type <- .chk_choice(ci_type)
	which <- .chk_choice(which)
	# a symmetric model has one effect per actor and the eigenvalues L, a directed or two-mode one no L
	sym <- isTRUE(object$symmetric)
	if (which %in% if (sym) c("b", "V") else "L") {
		.lame_abort(c(
			"{.code which = \"{which}\"}: a {if (sym) 'symmetric' else 'directed or two-mode'} model has no {.field {which}}.",
			"i" = "This bootstrap has the channels {.val {c('beta', 'vc', 'a', if (!sym) 'b', 'U', if (sym) 'L' else 'V')}}."
		), class = "lame_bad_argument")
	}
	if (length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1) {
		.lame_abort("{.arg level} must be a single number in (0, 1).")
	}
	# a level the valid replicates support
	.ae_boot_check_level(object$n_valid, level)
	a <- (1 - level) / 2
	pct <- paste0(format(100 * c(a, 1 - a), trim = TRUE), "%")
	# end-point probabilities: nominal, or the expanded ones of a block resample
	pr <- .ae_boot_probs(object, level)

	# interval matrix from a draws matrix and point estimates; columns that are NA in every
	# replicate (cab on a bipartite fit) give NA quantiles
	.boot_ci <- function(draws, point_est, names_, prefix = "") {
		if (is.null(draws) || nrow(draws) == 0L || ncol(draws) == 0L) {
			return(matrix(numeric(0), 0, 2, dimnames = list(NULL, pct)))
		}
		q <- t(apply(draws, 2, function(col) {
			# infinite replicate values are boundary estimates and stay in
			col <- col[!is.na(col)]
			if (length(col) == 0L) return(c(NA_real_, NA_real_))
			.ae_boot_quantile(col, pr)
		}))
		out <- if (ci_type == "percentile") {
			q
		} else {
			# basic bootstrap interval: 2 * theta_hat minus the upper/lower percentile
			cbind(2 * point_est - q[, 2], 2 * point_est - q[, 1])
		}
		rownames(out) <- if (nzchar(prefix)) paste0(prefix, names_) else names_
		colnames(out) <- pct
		out
	}

	parts <- list()
	if (which %in% c("all", "beta")) {
		parts$beta <- .boot_ci(
			object$coefs,
			object$point_est,
			object$param_names
		)
		# parameters without a bootstrap interval (see withheld)
		parts$beta[intersect(
			.ae_boot_withheld_names(object, "coefficient"),
			rownames(parts$beta)
		), ] <- NA_real_
		parts$beta[intersect(object$coef_uncentred$parameter, rownames(parts$beta)), ] <- NA_real_
		parts$beta <- .ae_boot_fill_ci(parts$beta, object, "coefficient", object$point_est, object$se, level)
	}
	if (which %in% c("all", "vc") && !is.null(object$vc_coefs)) {
		vc <- .boot_ci(
			object$vc_coefs,
			object$vc_point_est,
			colnames(object$vc_coefs)
		)
		# va, vb, rho and cab of a parametric bootstrap: the percentile interval or the one with their shift
		# removed, the wider at each end (.ae_vc_interval, .ae_shift_interval)
		if (ci_type == "percentile" && identical(object$type, "parametric")) {
			# a bootstrap of an earlier release's fit made with a removed estimator setting
			if (isFALSE(object$estimator_eb)) .ae_abort_removed_setting()
			for (v in intersect(c("va", "vb"), rownames(vc))) {
				vc[v, ] <- .ae_vc_interval(object$vc_coefs[, v], as.numeric(object$vc_point_est[v]), pr)
			}
			for (v in intersect(c("rho", "cab"), rownames(vc))) {
				vc[v, ] <- .ae_shift_interval(object$vc_coefs[, v], as.numeric(object$vc_point_est[v]), pr, z = identical(v, "rho"))
			}
		}
		# variance components are non-negative, but the basic interval can cross zero near the
		# boundary, so clip va, vb and ve at zero
		non_neg <- intersect(c("va", "vb", "ve"), rownames(vc))
		if (length(non_neg) > 0L) {
			vc[non_neg, 1] <- pmax(vc[non_neg, 1], 0, na.rm = TRUE)
			vc[non_neg, 2] <- pmax(vc[non_neg, 2], 0, na.rm = TRUE)
		}
		# no interval for components whose replicates are not centred on the estimate, or that the
		# bootstrap withholds
		vc[intersect(
			c(object$vc_uncentred$component, .ae_boot_withheld_names(object, "vc")),
			rownames(vc)
		), ] <- NA_real_
		parts$vc <- .ae_boot_fill_ci(
			vc,
			object,
			"vc",
			object$vc_point_est[rownames(vc)],
			object$vc_se[rownames(vc)],
			level
		)
	}
	# the interval rows of one block of effects: bootstrap percentiles (the factor columns not separated
	# from a neighbour blanked when n_unresolved, the block's actor count, is given), all NA when the block
	# is withheld, and the Wald interval filled in where the bootstrap gives none
	.effect_ci <- function(draws, point, names_, key, se, prefix = "", n_unresolved = NULL) {
		ci <- .boot_ci(draws, point, names_, prefix = prefix)
		if (!is.null(n_unresolved)) ci <- .na_unresolved(ci, n_unresolved)
		if (key %in% .ae_boot_withheld_names(object, "effects")) ci[] <- NA_real_
		.ae_boot_fill_ci(ci, object, "effects", as.vector(point), se, level)
	}
	# the rows of the row (a) or column (b) effects: named by the actors of the fit, else by the columns
	# of the draws, else a1, a2, ... (b1, b2, ...)
	.ab_ci <- function(coefs, point, actors, se, key) {
		nm <- if (!is.null(actors)) actors
		else colnames(coefs) %||% paste0(key, seq_len(ncol(coefs)))
		.effect_ci(coefs, point, nm, key, se, prefix = paste0(key, "_"))
	}
	if (which %in% c("all", "a") && !is.null(object$a_coefs)) {
		parts$a <- .ab_ci(object$a_coefs, object$point_a, object$dims$row_names, object$se_a, "a")
	}
	if (which %in% c("all", "b") && !is.null(object$b_coefs) &&
			nrow(object$b_coefs) > 0L && ncol(object$b_coefs) > 0L) {
		parts$b <- .ab_ci(object$b_coefs, object$point_b, object$dims$col_names, object$se_b, "b")
	}
	# U and V are stored flat: u_aligned is [r_boot, n_row * r_lat], each row c(point_u) of one
	# replicate (column-major)
	.uv_names <- function(actors, Rlat, label) {
		# column-major order matches c(matrix(...)): position i + (r - 1) * n
		as.vector(outer(
			actors,
			paste0("d", seq_len(Rlat)),
			FUN = function(a, d) paste0(label, "_", d, "_", a)
		))
	}
	# columns not separated from a neighbour get no column-wise interval (see sv_separation)
	.na_unresolved <- function(ci, n) {
		res <- object$sv_separation$resolved
		if (is.null(res)) return(ci)
		for (k in which(!res)) ci[(k - 1L) * n + seq_len(n), ] <- NA_real_
		ci
	}
	# the rows of U or V (`key`) from the flat draws `aligned` and the point matrix `point` (one row per
	# actor, named, else a1, a2, ...)
	.uv_ci <- function(aligned, point, se, key) {
		n <- nrow(point)
		Rlat <- ncol(point)
		actors <- if (!is.null(rownames(point))) rownames(point)
		else paste0("a", seq_len(n))
		.effect_ci(aligned, as.vector(point), .uv_names(actors, Rlat, key), key, se, n_unresolved = n)
	}
	if (which %in% c("all", "U") && !is.null(object$U_aligned) &&
			is.matrix(object$U_aligned) && nrow(object$U_aligned) > 0L) {
		parts$U <- .uv_ci(object$U_aligned, object$point_U, object$se_U, "U")
	}
	if (which %in% c("all", "V") && !is.null(object$V_aligned) &&
			is.matrix(object$V_aligned) && nrow(object$V_aligned) > 0L &&
			ncol(object$V_aligned) > 0L) {
		parts[["V"]] <- .uv_ci(object$V_aligned, object$point_V, object$se_V, "V")
	}
	# the eigenvalues of a symmetric fit, one row per dimension: the interval of the fit, which the
	# object holds at the 95% level (.ae_boot_withheld(), .ae_boot_fill())
	pl <- as.vector(object$point_L)
	if (which %in% c("all", "L") && length(pl)) {
		ci_L <- matrix(NA_real_, length(pl), 2L, dimnames = list(paste0("L_d", seq_along(pl)), pct))
		if (length(object$ci_L_lo) == length(pl) && length(object$ci_L_hi) == length(pl)) {
			sd_L <- if (length(object$se_L) == length(pl)) object$se_L else rep(NA_real_, length(pl))
			for (k in seq_along(pl)) {
				ci_L[k, ] <- .ae_eigen_interval_level(object$ci_L_lo[k], object$ci_L_hi[k], sd_L[k], level)
			}
		}
		parts$L <- ci_L
	}

	ci <- do.call(rbind, parts)
	if (is.null(ci) || nrow(ci) == 0L) {
		return(matrix(numeric(0), 0, 2, dimnames = list(NULL, pct)))
	}

	if (!is.null(parm)) {
		if (is.character(parm)) {
			bad <- setdiff(parm, rownames(ci))
			if (length(bad)) {
				.lame_abort(c(
					"Unknown parameter name{?s} in {.arg parm}: {.val {bad}}.",
					"i" = "Available: {.val {head(rownames(ci), 20)}}{cli::qty(max(0, nrow(ci) - 20))}{?/, ...}."
				), class = "lame_bad_argument")
			}
		} else if (is.numeric(parm) &&
				(any(parm < 1) || any(parm > nrow(ci)))) {
			.lame_abort("{.arg parm} index is out of range (1:{nrow(ci)}).")
		}
		ci <- ci[parm, , drop = FALSE]
	}
	ci
}

#' Bootstrap covariance of the regression coefficients
#'
#' Returns the sample covariance matrix of the bootstrap replicate
#' intercept + regression coefficients of a \code{boot_ame} object -- the
#' covariance underlying the reported standard errors and confidence intervals.
#'
#' @param object a \code{boot_ame} object.
#' @param ... must be empty: an extra argument is refused.
#' @return A covariance matrix over the intercept and regression coefficients;
#'   the rows and columns of a parameter the bootstrap returns no standard
#'   error for (\code{withheld}) are \code{NA}.
#' @method vcov boot_ame
#' @export
vcov.boot_ame <- function(object, ...) {
	.lame_refuse_dots(list(...), "vcov")
	valid <- stats::complete.cases(object$coefs)
	V <- stats::cov(object$coefs[valid, , drop = FALSE])
	dimnames(V) <- list(object$param_names, object$param_names)
	# parameters without a bootstrap standard error take the block of the analytic covariance
	w <- intersect(
		c(.ae_boot_withheld_names(object, "coefficient"), object$coef_uncentred$parameter),
		object$param_names
	)
	V[w, ] <- NA_real_
	V[, w] <- NA_real_
	Va <- object$analytic$coef_vcov
	if (length(w) && is.matrix(Va) && all(w %in% rownames(Va))) {
		V[w, ] <- 0
		V[, w] <- 0
		V[w, w] <- Va[w, w]
	}
	V
}

#' fitted/residuals are not defined for a bootstrap object
#'
#' A \code{boot_ame} stores replicate-level distributional summaries, not
#' per-cell predictions or residuals. These methods exist only to refuse the
#' call clearly (instead of falling through to \code{stats::fitted.default} /
#' \code{stats::residuals.default}, which would silently return \code{NULL}).
#' Apply \code{\link{fitted}} / \code{\link{residuals}} to the underlying
#' \code{ame_als} fit instead.
#'
#' @param object a \code{boot_ame} object.
#' @param ... must be empty: an extra argument is refused.
#' @return Never returns; raises an error of class \code{lame_boot_no_fitted}.
#' @name boot_ame-no-fitted
NULL

#' @rdname boot_ame-no-fitted
#' @method fitted boot_ame
#' @export
fitted.boot_ame <- function(object, ...) {
	.lame_refuse_dots(list(...), "fitted")
	.lame_abort(c(
		"{.fn fitted} is not defined for a {.cls boot_ame} object: it holds the replicates' summaries, not the point fit.",
		"i" = "Call {.fn fitted} on the fit you bootstrapped (the {.cls ame_als} or {.cls lame_als} object given to {.fn ame_als_bootstrap})."
	), class = "lame_boot_no_fitted")
}

#' @rdname boot_ame-no-fitted
#' @method residuals boot_ame
#' @export
residuals.boot_ame <- function(object, ...) {
	.lame_refuse_dots(list(...), "residuals")
	.lame_abort(c(
		"{.fn residuals} is not defined for a {.cls boot_ame} object: it holds the replicates' summaries, not the point fit.",
		"i" = "Call {.fn residuals} on the fit you bootstrapped (the {.cls ame_als} or {.cls lame_als} object given to {.fn ame_als_bootstrap})."
	), class = "lame_boot_no_fitted")
}

#' Point estimates from a fast AME bootstrap
#'
#' Returns the intercept and regression coefficient point estimates carried by
#' a \code{boot_ame} object (the estimates the bootstrap quantifies). For their
#' bootstrap standard errors and intervals see \code{\link{confint.boot_ame}}
#' and \code{\link{vcov.boot_ame}}.
#'
#' @param object a \code{boot_ame} object.
#' @param ... must be empty: an extra argument is refused.
#' @return A named numeric vector of coefficient point estimates.
#' @method coef boot_ame
#' @export
coef.boot_ame <- function(object, ...) {
	.lame_refuse_dots(list(...), "coef")
	cf <- object$point_est
	names(cf) <- object$param_names
	cf
}

#' Update an `ame_als` / `lame_als` fit
#'
#' S3 method for \code{\link[stats]{update}} that re-fits a fast fit with
#' modified arguments: \code{update(fit, ...)} is the evaluation of the call
#' \code{update(fit, ..., evaluate = FALSE)} returns, the stored
#' \code{object$call} with the overrides, as \code{\link{update.ame}} does on
#' the sampler side. \code{Y_new} and \code{X_new} (the names of
#' \code{\link{ame_als_refit}}) are the call's \code{Y} and \code{Xdyad};
#' \code{max_iter} and \code{tol} on a fit of \code{lame()} (method \code{"als"})
#' are its \code{als_max_iter} and \code{als_tol}; \code{ame()} has no
#' iteration budget, so on a fit of \code{ame()} they are refused (refit with
#' \code{ame_als()}, which takes them). With no argument,
#' \code{update(fit)} returns the same fit.
#' The call is evaluated in the frame \code{update()} is called from, so data
#' local to a function are found there; what that frame does not hold is taken
#' from the arguments the fit carries (\code{object$call_values}, the
#' arguments of its call as given), so a fit made inside a function, an
#' \code{lapply()} or \code{\link{lame_multi}} updates anywhere. A data
#' argument (\code{Y}, \code{Xdyad}, \code{Xrow}, \code{Xcol}) not given anew
#' whose name now holds other data is refitted on the data the fit carries.
#' \code{\link{ame_als_refit}} is the warm-started refit on new data.
#'
#' @param object A fitted \code{ame_als} / \code{lame_als} object.
#' @param ... Named arguments of the fitting call (see \code{\link{ame_als}}). An
#'   argument given as \code{NULL} is taken out of the call, so that its default
#'   applies (\code{seed = NULL} is passed on).
#' @param evaluate Logical: if \code{TRUE} (default), evaluate the
#'   updated call and return the new fit; if \code{FALSE}, return the
#'   unevaluated call.
#'
#' @return A new fitted \code{ame_als} object, or (when
#'   \code{evaluate = FALSE}) the modified call.
#'
#' @examples
#' \donttest{
#' # a network with two multiplicative dimensions
#' set.seed(1)
#' U <- matrix(rnorm(40), 20, 2); V <- matrix(rnorm(40), 20, 2)
#' Y <- U %*% t(V) + matrix(rnorm(400), 20, 20); diag(Y) <- NA
#' fit <- ame_als(Y, R = 1, family = "normal", verbose = FALSE)
#' # the same call with another iteration limit, and with a different R
#' fit_w <- update(fit, max_iter = 50)
#' fit_R2 <- update(fit, R = 2)
#' }
#'
#' @method update ame_als
#' @export
update.ame_als <- function(object, ..., evaluate = TRUE) {
	# argument checks (R/check_args.R)
	.chk_flag(evaluate)
	.ae_update(object, match.call(expand.dots = FALSE)$..., evaluate, parent.frame())
}

#' Rerun a bootstrap with changed arguments
#'
#' S3 method for \code{\link[stats]{update}} on a \code{boot_ame} object made
#' by \code{\link{ame_als_bootstrap}}: \code{update(boot, ...)} reruns the
#' stored call with the arguments given changed, e.g.
#' \code{update(boot, R = 400)} or \code{update(boot, type = "block")}. A
#' bootstrap made inside a fit (\code{ame(..., method = "als", bootstrap = N)})
#' has no call of its own: update the fit instead,
#' \code{update(fit, bootstrap = N)}.
#'
#' @param object A \code{boot_ame} object.
#' @param ... Named arguments of \code{\link{ame_als_bootstrap}}.
#' @param evaluate Logical: if \code{TRUE} (default), rerun the bootstrap; if
#'   \code{FALSE}, return the unevaluated call.
#' @return A new \code{boot_ame} object, or (when \code{evaluate = FALSE}) the
#'   modified call.
#' @method update boot_ame
#' @export
update.boot_ame <- function(object, ..., evaluate = TRUE) {
	# argument checks (R/check_args.R)
	.chk_flag(evaluate)
	exprs <- match.call(expand.dots = FALSE)$...
	nms <- names(exprs) %||% rep("", length(exprs))
	# the arguments of ame_als_bootstrap() other than the fit it is called on
	.lame_refuse_dots(stats::setNames(as.list(seq_along(exprs)), nms), "update",
		allowed = setdiff(names(formals(ame_als_bootstrap)), "object"))
	cl <- object$call
	if (!is.call(cl)) {
		.lame_abort(c(
			"This bootstrap was made inside its fit ({.code ame(..., method = \"als\", bootstrap = N)}), so it has no call of its own to rerun.",
			"i" = "Update the fit: {.code update(fit, bootstrap = N)}, with any other argument of the fit changed beside it."
		), class = c("lame_update_bootstrap", "lame_bad_argument"), call = NULL)
	}
	cl <- .lame_update_args(cl, exprs)
	# the function is taken from the package, so the call runs where lame is not attached
	cl[[1L]] <- quote(lame::ame_als_bootstrap)
	if (!isTRUE(evaluate)) return(cl)
	# the bootstrap does not carry its fit: the saved call reads it where update() is called
	fit_expr <- as.list(match.call(ame_als_bootstrap, cl))[["object"]]
	if (!.lame_names_resolve(fit_expr, parent.frame())) {
		lost <- .lame_expr_names(fit_expr)
		lost <- lost[!vapply(lost, exists, logical(1), envir = parent.frame(), inherits = TRUE)]
		fit_text <- paste(deparse(fit_expr), collapse = " ")
		.lame_abort(c(
			"The saved call reads the fit of this bootstrap as {.code {fit_text}}, and {.code {lost}} {?is/are} not there where {.fn update} is called.",
			"i" = "Run the bootstrap on the fit again: {.code ame_als_bootstrap(fit, ...)}."
		), class = c("lame_update_bootstrap", "lame_bad_argument"), call = NULL)
	}
	# the fit is read once, where update() is called; a fit other than the one this bootstrap was run
	# on (the name now holds another fit) is refused, as update() of a fit refuses other data
	fit_now <- eval(fit_expr, envir = parent.frame())
	mark <- object[["fit_mark", exact = TRUE]]
	if (inherits(fit_now, "ame_als") && !is.null(mark) && !identical(.ae_boot_fit_mark(fit_now), mark)) {
		fit_text <- paste(deparse(fit_expr), collapse = " ")
		.lame_abort(c(
			"{.code {fit_text}} now holds another fit than the one this bootstrap was run on.",
			"i" = "Run the bootstrap on the fit you mean: {.code ame_als_bootstrap(fit, ...)}."
		), class = c("lame_update_bootstrap", "lame_bad_argument"), call = NULL)
	}
	run_env <- new.env(parent = parent.frame())
	assign(".lame_boot_fit", fit_now, envir = run_env)
	run <- match.call(ame_als_bootstrap, cl)
	run[["object"]] <- as.name(".lame_boot_fit")
	out <- eval(run, envir = run_env)
	# the rerun keeps the call as written, so it can be updated again
	if (is.list(out)) out$call <- cl
	out
}

# what tells the fit a bootstrap was run on from any other fit: its data and its estimates
#' @noRd
.ae_boot_fit_mark <- function(object) {
	tryCatch(
		list(data = object[["data_print", exact = TRUE]], coef = stats::coef(object), VC = object$VC),
		error = .lame_halt_through(function(e) NULL)
	)
}

#' @rdname update.ame_als
#' @method update lame_als
#' @export
update.lame_als <- function(object, ..., evaluate = TRUE) {
	# argument checks (R/check_args.R)
	.chk_flag(evaluate)
	.ae_update(object, match.call(expand.dots = FALSE)$..., evaluate, parent.frame())
}

# the update of every fast class: `dots` are the values of the arguments, `exprs` the expressions the
# user wrote, and `env` the frame update() was called from, where the stored call is evaluated (data
# local to the caller's function are found there, and win over the package's datasets)
.ae_update <- function(object, exprs, evaluate, env) {
	if (!inherits(object, "ame_als")) {
		.lame_abort("{.arg object} must be an {.cls ame_als} object.")
	}
	if (is.null(object$call)) {
		.lame_abort(c(
			"No {.code call} stored on the fit object.",
			"i" = "{.fn update} needs the original call. Refit explicitly with the new arguments."
		))
	}
	nms <- names(exprs)
	if (length(exprs) && (is.null(nms) || any(nms == ""))) {
		.lame_abort("All arguments to {.fn update} of a fast fit must be named.")
	}
	# update() is the evaluation of the call it returns: the stored call with the overrides as the user
	# wrote them (Y_new and X_new, the names of ame_als_refit(), are the call's Y and Xdyad), so each
	# is evaluated once, by the refit
	to <- c(Y_new = "Y", X_new = "Xdyad")
	head <- .lame_call_fn(object$call)
	if (identical(head, "lame")) to <- c(to, max_iter = "als_max_iter", tol = "als_tol")
	if (identical(head, "ame") && any(c("max_iter", "tol") %in% nms)) {
		.lame_abort(c("{.fn ame} has no iteration budget, so {.fn update} of its fit does not take {.arg {intersect(c('max_iter', 'tol'), nms)}}.",
			"i" = "Refit with {.fn ame_als}, which takes {.arg max_iter} and {.arg tol}."), class = "lame_update_argument", call = NULL)
	}
	nms[nms %in% names(to)] <- to[nms[nms %in% names(to)]]
	names(exprs)[names(exprs) %in% names(to)] <- to[names(exprs)[names(exprs) %in% names(to)]]
	cl <- user_cl <- .lame_update_args(object$call, exprs)
	.lame_update_unknown(cl, nms)
	# the fitting functions are taken from the package, so the call runs where lame is not attached
	if (is.name(cl[[1L]]) && as.character(cl[[1L]]) %in% c("ame_als", "lame_als", "ame", "lame")) {
		cl[[1L]] <- call("::", as.name("lame"), cl[[1L]])
	}
	if (!isTRUE(evaluate)) return(cl)
	# what the session does not hold, or holds as other data, is taken from the arguments the fit
	# carries (fit$call_values)
	setup <- .fit_saved_values_env(object, cl, nms, env)
	out <- .lame_update_eval(setup$cl, setup$envir)
	# the refit keeps the call as the user wrote it, so it reads and updates as the fit did
	if (inherits(out, "ame_als") && is.call(out$call)) out$call <- .lame_update_user_call(user_cl, out$call)
	out
}
