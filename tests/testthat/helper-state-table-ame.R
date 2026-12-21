# the states, methods and refusals of the table of ame() sampler fits of one network (route `ame`);
# the mechanics are in helper-state-table.R

# data -------------------------------------------------------------------------------------------

# a one-mode network of n actors with a dyadic, a row and a column covariate
stt_ame_uni = function(n = 12, family = "normal", symmetric = FALSE, seed = 101, names = TRUE, level = 0.3) {
	set.seed(seed)
	a = rnorm(n, 0, 0.5); b = if (symmetric) a else rnorm(n, 0, 0.5)
	u = rnorm(n); v = if (symmetric) u else rnorm(n)
	xd = matrix(rnorm(n * n), n, n)
	e = matrix(rnorm(n * n), n, n)
	if (symmetric) { xd = (xd + t(xd)) / sqrt(2); e = (e + t(e)) / sqrt(2) }
	xr = rnorm(n); xc = if (symmetric) xr else rnorm(n)
	eta = 0.2 + 0.5 * xd + outer(0.3 * xr + a, 0.3 * xc + b, "+") + 0.7 * outer(u, v)
	z = eta + e
	y = switch(family,
		normal = z,
		binary = 1 * (z > level),
		ordinal = matrix(findInterval(z, quantile(z, c(0.3, 0.6, 0.85))), n, n),
		poisson = matrix(rpois(n * n, exp(0.4 * eta)), n, n)
	)
	if (symmetric) y[lower.tri(y)] = t(y)[lower.tri(y)]
	diag(y) = NA; diag(xd) = NA
	nm = sprintf("a%02d", seq_len(n))
	dimnames(y) = list(nm, nm)
	out = list(
		Y = y,
		Xdyad = array(xd, c(n, n, 1L), dimnames = list(nm, nm, "x1")),
		Xrow = matrix(xr, n, 1L, dimnames = list(nm, "r1")),
		Xcol = matrix(xc, n, 1L, dimnames = list(nm, "c1"))
	)
	if (!names) { dimnames(out$Y) = NULL; dimnames(out$Xdyad) = list(NULL, NULL, "x1"); rownames(out$Xrow) = NULL; rownames(out$Xcol) = NULL }
	out
}

# a two-mode network of nr row actors and nc column actors
stt_ame_bip = function(nr = 12, nc = 9, family = "normal", seed = 202) {
	set.seed(seed)
	a = rnorm(nr, 0, 0.5); b = rnorm(nc, 0, 0.5)
	u = rnorm(nr); v = rnorm(nc)
	xd = matrix(rnorm(nr * nc), nr, nc)
	xr = rnorm(nr); xc = rnorm(nc)
	eta = 0.2 + 0.5 * xd + outer(0.3 * xr + a, 0.3 * xc + b, "+") + 0.7 * outer(u, v)
	z = eta + matrix(rnorm(nr * nc), nr, nc)
	y = switch(family,
		normal = z,
		binary = 1 * (z > 0.3),
		ordinal = matrix(findInterval(z, quantile(z, c(0.3, 0.6, 0.85))), nr, nc),
		poisson = matrix(rpois(nr * nc, exp(0.4 * eta)), nr, nc)
	)
	rn = sprintf("r%02d", seq_len(nr)); cn = sprintf("c%02d", seq_len(nc))
	dimnames(y) = list(rn, cn)
	list(
		Y = y,
		Xdyad = array(xd, c(nr, nc, 1L), dimnames = list(rn, cn, "x1")),
		Xrow = matrix(xr, nr, 1L, dimnames = list(rn, "r1")),
		Xcol = matrix(xc, nc, 1L, dimnames = list(cn, "c1"))
	)
}

# the data sets of the states, made once
stt_ame_data = local({
	d = list(
		nrm = stt_ame_uni(),
		nrm_sym = stt_ame_uni(symmetric = TRUE, seed = 102),
		bin = stt_ame_uni(family = "binary", seed = 103),
		bin_sym = stt_ame_uni(family = "binary", symmetric = TRUE, seed = 104),
		ord = stt_ame_uni(family = "ordinal", seed = 105),
		ord_sym = stt_ame_uni(family = "ordinal", symmetric = TRUE, seed = 106),
		poi = stt_ame_uni(family = "poisson", seed = 107),
		poi_sym = stt_ame_uni(family = "poisson", symmetric = TRUE, seed = 108),
		bip_nrm = stt_ame_bip(),
		bip_bin = stt_ame_bip(family = "binary", seed = 203),
		bip_ord = stt_ame_bip(family = "ordinal", seed = 204),
		bip_poi = stt_ame_bip(family = "poisson", seed = 205),
		bip_sq = stt_ame_bip(nr = 10, nc = 10, family = "binary", seed = 206),
		nonames = stt_ame_uni(names = FALSE, seed = 109),
		sparse = stt_ame_uni(n = 16, family = "binary", seed = 110, level = 3.4)
	)
	# a two-mode network without names
	d$bip_nonames = list(Y = unname(d$bip_bin$Y))
	# an actor with no observed cell
	d$empty = d$nrm; d$empty$Y["a05", ] = NA; d$empty$Y[, "a05"] = NA
	# unnamed actors, the fifth with no observed cell (decision R13: it is named a05)
	d$nonames_empty = d$nonames; d$nonames_empty$Y[5, ] = NA; d$nonames_empty$Y[, 5] = NA
	# a two-mode row actor with no observed cell
	d$bip_empty = d$bip_bin; d$bip_empty$Y["r04", ] = NA
	# an actor observed only as receiver (empty row), and one observed only as sender (empty column)
	d$row_empty = d$bin; d$row_empty$Y["a03", ] = NA
	d$col_empty = d$bin; d$col_empty$Y[, "a07"] = NA
	# a two-mode ordinal network without covariates, a row actor with no observed cell and cells missing
	d$bip_ord_gap = d$bip_ord; d$bip_ord_gap$Y["r04", ] = NA
	set.seed(112); off = which(!is.na(d$bip_ord_gap$Y)); d$bip_ord_gap$Y[sample(off, 9)] = NA
	# cells missing at random
	d$mar = d$bin
	set.seed(111); off = which(!is.na(d$mar$Y)); d$mar$Y[sample(off, 14)] = NA
	# a missing dyadic covariate cell and a missing row covariate
	d$xna = d$nrm; d$xna$Xdyad["a02", "a09", 1] = NA; d$xna$Xrow["a04", 1] = NA
	# a binary network whose covariate separates it
	set.seed(3)
	n = 20; nm = sprintf("a%02d", seq_len(n))
	x1 = matrix(rnorm(n * n), n, n); x2 = matrix(rnorm(n * n), n, n)
	ys = 1 * (x1 > 0.5); diag(ys) = NA; dimnames(ys) = list(nm, nm)
	d$sep = list(Y = ys, Xdyad = array(c(x1, x2), c(n, n, 2), dimnames = list(nm, nm, c("x1", "x2"))))
	d
})

# the call of a state: ame() with the arguments as written and the short chain settings of the table,
# so that the fit records a call that update() and lame_resume() can evaluate again
stt_ame_fit = function(..., nscan = 200, burn = 50, odens = 5, chains = 1, seed = 11) {
	cl = match.call()
	cl[[1L]] = quote(ame)
	cl$nscan = nscan; cl$burn = burn; cl$odens = odens; cl$chains = chains; cl$seed = seed; cl$verbose = FALSE
	eval(cl, parent.frame())
}

# a fit with the package's default number of chains (the suite sets one, setup-chains.R)
stt_ame_fit_default = function(..., nscan = 200, burn = 50, odens = 5, seed = 11) {
	cl = match.call()
	cl[[1L]] = quote(ame)
	cl$nscan = nscan; cl$burn = burn; cl$odens = odens; cl$seed = seed; cl$verbose = FALSE
	withr::with_options(list(lame.chains = NULL), eval(cl, parent.frame()))
}

# objects the calls of the states refer to by name (starting values)
stt_ame_store = new.env()

# the data of a state with the actors the fit left out removed (the help of ame(): every element
# other than dropped_actors is the fit of the remaining actors)
stt_ame_kept = function(y, fit) {
	dr = fit$dropped_actors
	if (is.null(dr)) return(y)
	# an unnamed matrix of the data's size carries the default names (decision R13)
	bip = is.list(dr)
	if (is.null(rownames(y))) rownames(y) = sprintf("%s%0*d", if (bip) "row" else "a", nchar(nrow(y)), seq_len(nrow(y)))
	if (is.null(colnames(y))) colnames(y) = sprintf("%s%0*d", if (bip) "col" else "a", nchar(ncol(y)), seq_len(ncol(y)))
	if (is.list(dr)) {
		y[!rownames(y) %in% dr$row, !colnames(y) %in% dr$col, drop = FALSE]
	} else {
		y[!rownames(y) %in% dr, !colnames(y) %in% dr, drop = FALSE]
	}
}

# helpers of the guards
stt_ame_is = function(f, family, mode = "unipartite", symmetric = FALSE) {
	inherits(f, "ame") && identical(f$family, family) && identical(f$mode, mode) && identical(isTRUE(f$symmetric), symmetric)
}
stt_ame_one = function(f) is.null(f$chains) && is.null(f$n_chains)
stt_ame_two = function(f) identical(as.integer(f$n_chains), 2L) && isTRUE(f$is_combined) && length(unique(f$chain_indicator)) == 2L
stt_ame_has = function(f, terms) all(terms %in% colnames(f$BETA))

# conditions the fitting calls are documented to give (?ame, argument Y): the message naming an actor
# left out, and the one naming an actor observed on one side only
stt_ame_cond_dropped = "no observed cell|left out|dropped|Dropped"
stt_ame_cond_one_side = "observed only as"
# the Pareto-k and p_waic diagnostics of the loo package (?loo.ame: the standard loo object with
# Pareto-k diagnostics)
stt_ame_cond_loo = c("Pareto k diagnostic", "p_waic estimates greater than")

# states -----------------------------------------------------------------------------------------

stt_states_ame = function() {
	list(
		# families, modes and ranks
		stt_state("normal directed R2, two chains, all covariates",
			build = function() stt_ame_fit(stt_ame_data$nrm$Y, Xdyad = stt_ame_data$nrm$Xdyad, Xrow = stt_ame_data$nrm$Xrow, Xcol = stt_ame_data$nrm$Xcol, R = 2, chains = 2),
			in_state = function(f) stt_ame_is(f, "normal") && f$R == 2 && stt_ame_two(f) && stt_ame_has(f, c("intercept", "x1_dyad", "r1_row", "c1_col")),
			props = list(data = "nrm", family = "normal", R = 2)),
		stt_state("normal directed R0, one chain, no covariates",
			build = function() stt_ame_fit(stt_ame_data$nrm$Y, R = 0),
			in_state = function(f) stt_ame_is(f, "normal") && f$R == 0 && stt_ame_one(f) && identical(colnames(f$BETA), "intercept"),
			props = list(data = "nrm", family = "normal", R = 0)),
		stt_state("normal symmetric R1, node covariate",
			build = function() stt_ame_fit(stt_ame_data$nrm_sym$Y, Xrow = stt_ame_data$nrm_sym$Xrow, R = 1, symmetric = TRUE),
			in_state = function(f) stt_ame_is(f, "normal", symmetric = TRUE) && f$R == 1,
			props = list(data = "nrm_sym", family = "normal", R = 1, symmetric = TRUE)),
		stt_state("normal directed R3, dyadic covariate",
			build = function() stt_ame_fit(stt_ame_data$nrm$Y, Xdyad = stt_ame_data$nrm$Xdyad, R = 3),
			in_state = function(f) stt_ame_is(f, "normal") && f$R == 3,
			props = list(data = "nrm", family = "normal", R = 3)),
		stt_state("binary directed R1, dyadic covariate",
			build = function() stt_ame_fit(stt_ame_data$bin$Y, Xdyad = stt_ame_data$bin$Xdyad, R = 1, family = "binary"),
			in_state = function(f) stt_ame_is(f, "binary") && f$R == 1 && stt_ame_has(f, "x1_dyad"),
			props = list(data = "bin", family = "binary", R = 1)),
		stt_state("binary directed R2, two chains, node covariates only",
			build = function() stt_ame_fit(stt_ame_data$bin$Y, Xrow = stt_ame_data$bin$Xrow, Xcol = stt_ame_data$bin$Xcol, R = 2, family = "binary", chains = 2),
			in_state = function(f) stt_ame_is(f, "binary") && f$R == 2 && stt_ame_two(f) && stt_ame_has(f, c("r1_row", "c1_col")) && !any(grepl("dyad", colnames(f$BETA))),
			props = list(data = "bin", family = "binary", R = 2)),
		stt_state("binary symmetric R2, two chains, row covariate",
			build = function() stt_ame_fit(stt_ame_data$bin_sym$Y, Xrow = stt_ame_data$bin_sym$Xrow, R = 2, family = "binary", symmetric = TRUE, chains = 2),
			in_state = function(f) stt_ame_is(f, "binary", symmetric = TRUE) && f$R == 2 && stt_ame_two(f),
			props = list(data = "bin_sym", family = "binary", R = 2, symmetric = TRUE)),
		stt_state("ordinal directed R1, data-induced cutpoints",
			build = function() stt_ame_fit(stt_ame_data$ord$Y, Xdyad = stt_ame_data$ord$Xdyad, R = 1, family = "ordinal"),
			in_state = function(f) stt_ame_is(f, "ordinal") && f$R == 1 && identical(f$ordinal_cutpoints, "data_induced") && !"intercept" %in% colnames(f$BETA),
			props = list(data = "ord", family = "ordinal", R = 1)),
		stt_state("ordinal directed R0, explicit cutpoints",
			build = function() stt_ame_fit(stt_ame_data$ord$Y, Xdyad = stt_ame_data$ord$Xdyad, R = 0, family = "ordinal", ordinal_cutpoints = "explicit"),
			in_state = function(f) stt_ame_is(f, "ordinal") && f$R == 0 && identical(f$ordinal_cutpoints, "explicit"),
			props = list(data = "ord", family = "ordinal", R = 0)),
		stt_state("ordinal symmetric R1",
			build = function() stt_ame_fit(stt_ame_data$ord_sym$Y, R = 1, family = "ordinal", symmetric = TRUE),
			in_state = function(f) stt_ame_is(f, "ordinal", symmetric = TRUE) && f$R == 1,
			props = list(data = "ord_sym", family = "ordinal", R = 1, symmetric = TRUE)),
		stt_state("poisson directed R2, all covariates",
			build = function() stt_ame_fit(stt_ame_data$poi$Y, Xdyad = stt_ame_data$poi$Xdyad, Xrow = stt_ame_data$poi$Xrow, Xcol = stt_ame_data$poi$Xcol, R = 2, family = "poisson"),
			in_state = function(f) stt_ame_is(f, "poisson") && f$R == 2,
			props = list(data = "poi", family = "poisson", R = 2)),
		stt_state("poisson symmetric R0, two chains",
			build = function() stt_ame_fit(stt_ame_data$poi_sym$Y, R = 0, family = "poisson", symmetric = TRUE, chains = 2),
			in_state = function(f) stt_ame_is(f, "poisson", symmetric = TRUE) && f$R == 0 && stt_ame_two(f),
			props = list(data = "poi_sym", family = "poisson", R = 0, symmetric = TRUE)),
		stt_state("two-mode normal R_row 2 R_col 1, all covariates",
			build = function() stt_ame_fit(stt_ame_data$bip_nrm$Y, Xdyad = stt_ame_data$bip_nrm$Xdyad, Xrow = stt_ame_data$bip_nrm$Xrow, Xcol = stt_ame_data$bip_nrm$Xcol, R_row = 2, R_col = 1, mode = "bipartite"),
			in_state = function(f) stt_ame_is(f, "normal", "bipartite") && ncol(f$U) == 2 && ncol(f$V) == 1,
			props = list(data = "bip_nrm", family = "normal", R = 2, bip = TRUE)),
		stt_state("two-mode binary R1, two chains, dyadic covariate",
			build = function() stt_ame_fit(stt_ame_data$bip_bin$Y, Xdyad = stt_ame_data$bip_bin$Xdyad, R = 1, mode = "bipartite", family = "binary", chains = 2),
			in_state = function(f) stt_ame_is(f, "binary", "bipartite") && stt_ame_two(f),
			props = list(data = "bip_bin", family = "binary", R = 1, bip = TRUE)),
		stt_state("two-mode ordinal R1",
			build = function() stt_ame_fit(stt_ame_data$bip_ord$Y, R = 1, mode = "bipartite", family = "ordinal"),
			in_state = function(f) stt_ame_is(f, "ordinal", "bipartite"),
			props = list(data = "bip_ord", family = "ordinal", R = 1, bip = TRUE)),
		stt_state("two-mode poisson R0, column covariate",
			build = function() stt_ame_fit(stt_ame_data$bip_poi$Y, Xcol = stt_ame_data$bip_poi$Xcol, R = 0, mode = "bipartite", family = "poisson"),
			in_state = function(f) stt_ame_is(f, "poisson", "bipartite") && stt_ame_has(f, "c1_col"),
			props = list(data = "bip_poi", family = "poisson", R = 0, bip = TRUE)),
		stt_state("square two-mode binary R2",
			build = function() stt_ame_fit(stt_ame_data$bip_sq$Y, R = 2, mode = "bipartite", family = "binary"),
			in_state = function(f) stt_ame_is(f, "binary", "bipartite") && nrow(f$Y) == ncol(f$Y),
			props = list(data = "bip_sq", family = "binary", R = 2, bip = TRUE)),
		# chains returned unsettled
		stt_state("binary directed, one chain returned unsettled",
			build = function() ame(stt_ame_data$sep$Y, Xdyad = stt_ame_data$sep$Xdyad, family = "binary", dcor = TRUE, burn = 10, nscan = 400, odens = 1,
				seed = 5, verbose = FALSE, gof = FALSE, chains = 1, prior = list(binary_scale_move = FALSE, chain_extensions = 0)),
			in_state = function(f) stt_ame_one(f) && isFALSE(f$auto_extend$settled),
			props = list(data = "sep", family = "binary", R = 0),
			conditions = c("had not settled", "separates the ties", "has separated")),
		stt_state("binary directed, two chains returned unsettled",
			build = function() ame(stt_ame_data$sep$Y, Xdyad = stt_ame_data$sep$Xdyad, family = "binary", dcor = TRUE, burn = 10, nscan = 400, odens = 4,
				seed = 5, verbose = FALSE, chains = 2, prior = list(binary_scale_move = FALSE, chain_extensions = 0)),
			in_state = function(f) stt_ame_two(f) && isFALSE(f$auto_extend$settled),
			props = list(data = "sep", family = "binary", R = 0),
			conditions = c("had not settled", "separates the ties", "has separated", "too few effective draws to be compared")),
		# goodness of fit and stored draws
		stt_state("normal directed R1, gof = FALSE",
			build = function() stt_ame_fit(stt_ame_data$nrm$Y, Xcol = stt_ame_data$nrm$Xcol, R = 1, gof = FALSE),
			in_state = function(f) nrow(f$GOF) == 1L && stt_ame_has(f, "c1_col") && !any(grepl("row|dyad", colnames(f$BETA))),
			props = list(data = "nrm", family = "normal", R = 1)),
		stt_state("binary directed R1, custom gof statistic",
			build = function() stt_ame_fit(stt_ame_data$bin$Y, R = 1, family = "binary", custom_gof = function(Y) c(dens = mean(Y > 0, na.rm = TRUE))),
			in_state = function(f) "dens" %in% colnames(f$GOF),
			props = list(data = "bin", family = "binary", R = 1)),
		stt_state("normal directed R1, no effect or position draws stored",
			build = function() stt_ame_fit(stt_ame_data$nrm$Y, Xdyad = stt_ame_data$nrm$Xdyad, R = 1, posterior_opts = posterior_options()),
			in_state = function(f) is.null(f$U_samples) && is.null(f$a_samples),
			props = list(data = "nrm", family = "normal", R = 1)),
		stt_state("binary directed R2, effect draws only",
			build = function() stt_ame_fit(stt_ame_data$bin$Y, R = 2, family = "binary", posterior_opts = posterior_options(save_ab = TRUE, thin_ab = 1)),
			in_state = function(f) is.null(f$U_samples) && !is.null(f$a_samples),
			props = list(data = "bin", family = "binary", R = 2)),
		stt_state("poisson directed R1, thinned draws",
			build = function() stt_ame_fit(stt_ame_data$poi$Y, R = 1, family = "poisson", posterior_opts = posterior_options(save_UV = TRUE, save_ab = TRUE, thin_UV = 2, thin_ab = 4)),
			in_state = function(f) !is.null(f$U_samples) && dim(f$U_samples)[3] < nrow(f$BETA) && ncol(f$a_samples) < dim(f$U_samples)[3],
			props = list(data = "poi", family = "poisson", R = 1)),
		# pointwise log-likelihood
		stt_state("normal directed R1, log-likelihood, dcor = FALSE",
			build = function() stt_ame_fit(stt_ame_data$nrm$Y, Xdyad = stt_ame_data$nrm$Xdyad, R = 1, save_log_lik = TRUE, dcor = FALSE),
			in_state = function(f) !is.null(f[["log_lik"]]) && !isTRUE(f$dcor),
			props = list(data = "nrm", family = "normal", R = 1)),
		stt_state("binary symmetric R1, log-likelihood",
			build = function() stt_ame_fit(stt_ame_data$bin_sym$Y, R = 1, family = "binary", symmetric = TRUE, save_log_lik = TRUE),
			in_state = function(f) !is.null(f[["log_lik"]]),
			props = list(data = "bin_sym", family = "binary", R = 1, symmetric = TRUE)),
		stt_state("binary directed R1, log-likelihood with dyadic correlation",
			build = function() stt_ame_fit(stt_ame_data$bin$Y, R = 1, family = "binary", save_log_lik = TRUE),
			in_state = function(f) !is.null(f[["log_lik"]]) && isTRUE(f$dcor),
			props = list(data = "bin", family = "binary", R = 1)),
		stt_state("poisson two-mode R1, log-likelihood",
			build = function() stt_ame_fit(stt_ame_data$bip_poi$Y, R = 1, mode = "bipartite", family = "poisson", save_log_lik = TRUE),
			in_state = function(f) !is.null(f[["log_lik"]]),
			props = list(data = "bip_poi", family = "poisson", R = 1, bip = TRUE)),
		# model terms
		stt_state("normal directed R1, intercept = FALSE",
			build = function() stt_ame_fit(stt_ame_data$nrm$Y, Xdyad = stt_ame_data$nrm$Xdyad, R = 1, intercept = FALSE),
			in_state = function(f) !"intercept" %in% colnames(f$BETA),
			props = list(data = "nrm", family = "normal", R = 1)),
		stt_state("normal directed R1, no coefficients (no intercept, no covariates)",
			build = function() stt_ame_fit(stt_ame_data$nrm$Y, R = 1, intercept = FALSE),
			in_state = function(f) ncol(f$BETA) == 0L,
			props = list(data = "nrm", family = "normal", R = 1)),
		stt_state("binary directed R1, no additive effects, dcor = FALSE",
			build = function() stt_ame_fit(stt_ame_data$bin$Y, Xdyad = stt_ame_data$bin$Xdyad, R = 1, family = "binary", rvar = FALSE, cvar = FALSE, dcor = FALSE),
			in_state = function(f) isFALSE(f$rvar) && isFALSE(f$cvar) && isFALSE(f$dcor),
			props = list(data = "bin", family = "binary", R = 1)),
		stt_state("normal directed R1, effects prior supplied",
			build = function() stt_ame_fit(stt_ame_data$nrm$Y, R = 1, prior = list(Sab0 = diag(2), eta0 = 4)),
			in_state = function(f) isTRUE(f$prior_supplied),
			props = list(data = "nrm", family = "normal", R = 1)),
		# starting values
		stt_state("normal directed R1, started from a fast fit",
			build = function() {
				fa = ame_als(stt_ame_data$nrm$Y, Xdyad = stt_ame_data$nrm$Xdyad, R = 1, family = "normal", verbose = FALSE)
				stt_ame_store$als = als_start_vals(fa)
				stt_ame_fit(stt_ame_data$nrm$Y, Xdyad = stt_ame_data$nrm$Xdyad, R = 1, start_vals = stt_ame_store$als)
			},
			in_state = function(f) !is.null(f$call$start_vals),
			props = list(data = "nrm", family = "normal", R = 1)),
		stt_state("binary directed R1, started from another fit",
			build = function() {
				f0 = stt_ame_fit(stt_ame_data$bin$Y, Xdyad = stt_ame_data$bin$Xdyad, R = 1, family = "binary", gof = FALSE)
				stt_ame_store$fit = f0$start_vals
				stt_ame_fit(stt_ame_data$bin$Y, Xdyad = stt_ame_data$bin$Xdyad, R = 1, family = "binary", start_vals = stt_ame_store$fit, burn = 0)
			},
			in_state = function(f) !is.null(f$call$start_vals),
			props = list(data = "bin", family = "binary", R = 1)),
		# fits passed through the exported helpers
		stt_state("binary directed R1, compacted",
			build = function() compact_ame(stt_ame_fit(stt_ame_data$bin$Y, Xdyad = stt_ame_data$bin$Xdyad, R = 1, family = "binary")),
			in_state = function(f) !any(vapply(f, is.null, logical(1))) && !"L" %in% names(f),
			props = list(data = "bin", family = "binary", R = 1)),
		stt_state("poisson directed R1, compacted with sparse matrices",
			build = function() compact_ame(stt_ame_fit(stt_ame_data$poi$Y, R = 1, family = "poisson"), use_sparse_matrices = TRUE),
			in_state = function(f) !"L" %in% names(f),
			props = list(data = "poi", family = "poisson", R = 1),
			# compact_ame() (R/memory_utils.R): a message says that sparse storage was applied
			conditions = "Sparse storage applied"),
		stt_state("normal directed R1, two chains combined",
			build = function() {
				f1 = stt_ame_fit(stt_ame_data$nrm$Y, Xdyad = stt_ame_data$nrm$Xdyad, R = 1, seed = 1)
				f2 = stt_ame_fit(stt_ame_data$nrm$Y, Xdyad = stt_ame_data$nrm$Xdyad, R = 1, seed = 2)
				combine_ame_chains(list(f1, f2))
			},
			in_state = function(f) nrow(f$BETA) == 80L && length(unique(f$chain_indicator)) == 2L,
			props = list(data = "nrm", family = "normal", R = 1),
			# ?combine_ame_chains (argument diagnostics): the diagnostics are shown as messages
			conditions = c("MCMC convergence diagnostics", "Number of chains", "Samples per chain", "Diagnostics cover", "between-chain check",
				"effective draws per split chain", "R-hat", "\\.\\.\\. and [0-9]+ more", "^\\s*$")),
		stt_state("binary directed R1, ame_parallel",
			build = function() ame_parallel(stt_ame_data$bin$Y, n_chains = 2, cores = 1, Xdyad = stt_ame_data$bin$Xdyad, R = 1, family = "binary",
				nscan = 200, burn = 50, odens = 5, seed = 11, verbose = FALSE),
			in_state = function(f) stt_ame_two(f),
			props = list(data = "bin", family = "binary", R = 1)),
		stt_state("normal directed R1, periodic save",
			build = function() stt_ame_fit(stt_ame_data$nrm$Y, R = 1, periodic_save = TRUE, out_file = file.path(tempdir(), "stt_ame_periodic.rda")),
			in_state = function(f) file.exists(file.path(tempdir(), "stt_ame_periodic.rda")),
			props = list(data = "nrm", family = "normal", R = 1)),
		# data shapes
		stt_state("normal directed R1, unnamed actors, one with no observed cell",
			build = function() stt_ame_fit(stt_ame_data$nonames_empty$Y, Xdyad = stt_ame_data$nonames_empty$Xdyad, R = 1),
			in_state = function(f) identical(f$dropped_actors, "a05"),
			props = list(data = "nonames_empty", family = "normal", R = 1),
			conditions = stt_ame_cond_dropped),
		stt_state("binary directed R1, a logical network, family not given",
			build = function() stt_ame_fit(stt_ame_data$bin$Y > 0, Xdyad = stt_ame_data$bin$Xdyad, R = 1),
			in_state = function(f) identical(f$family, "binary"),
			props = list(data = "bin", family = "binary", R = 1),
			conditions = "logical network.*binary"),
		stt_state("normal directed R1, an actor with no observed cell",
			build = function() stt_ame_fit(stt_ame_data$empty$Y, Xdyad = stt_ame_data$empty$Xdyad, Xrow = stt_ame_data$empty$Xrow, R = 1),
			in_state = function(f) identical(f$dropped_actors, "a05") && !"a05" %in% rownames(f$Y),
			props = list(data = "empty", family = "normal", R = 1),
			conditions = stt_ame_cond_dropped),
		stt_state("two-mode binary R1, a row actor with no observed cell",
			build = function() stt_ame_fit(stt_ame_data$bip_empty$Y, Xdyad = stt_ame_data$bip_empty$Xdyad, R = 1, mode = "bipartite", family = "binary"),
			in_state = function(f) identical(f$dropped_actors$row, "r04") && !"r04" %in% rownames(f$Y),
			props = list(data = "bip_empty", family = "binary", R = 1, bip = TRUE),
			conditions = stt_ame_cond_dropped),
		stt_state("two-mode ordinal R1, a row actor with no observed cell and cells missing",
			build = function() stt_ame_fit(stt_ame_data$bip_ord_gap$Y, R = 1, mode = "bipartite", family = "ordinal"),
			in_state = function(f) identical(f$dropped_actors$row, "r04") && sum(is.na(f$Y)) == 9L && ncol(f$BETA) == 0L,
			props = list(data = "bip_ord_gap", family = "ordinal", R = 1, bip = TRUE),
			conditions = stt_ame_cond_dropped),
		stt_state("binary directed R1, an actor observed only as receiver",
			build = function() stt_ame_fit(stt_ame_data$row_empty$Y, Xdyad = stt_ame_data$row_empty$Xdyad, R = 1, family = "binary"),
			in_state = function(f) "a03" %in% rownames(f$Y) && all(is.na(f$Y["a03", ])) && any(!is.na(f$Y[, "a03"])),
			props = list(data = "row_empty", family = "binary", R = 1),
			conditions = stt_ame_cond_one_side),
		stt_state("binary directed R1, an actor observed only as sender",
			build = function() stt_ame_fit(stt_ame_data$col_empty$Y, R = 1, family = "binary"),
			in_state = function(f) "a07" %in% colnames(f$Y) && all(is.na(f$Y[, "a07"])) && any(!is.na(f$Y["a07", ])),
			props = list(data = "col_empty", family = "binary", R = 1),
			conditions = stt_ame_cond_one_side),
		stt_state("binary directed R1, cells missing at random",
			build = function() stt_ame_fit(stt_ame_data$mar$Y, Xdyad = stt_ame_data$mar$Xdyad, R = 1, family = "binary"),
			in_state = function(f) sum(is.na(f$Y)) == 12L + 14L,
			props = list(data = "mar", family = "binary", R = 1)),
		stt_state("normal directed R1, missing covariate cells",
			build = function() stt_ame_fit(stt_ame_data$xna$Y, Xdyad = stt_ame_data$xna$Xdyad, Xrow = stt_ame_data$xna$Xrow, R = 1),
			in_state = function(f) is.na(f$Y["a02", "a09"]) && all(is.na(f$Y["a04", ])),
			props = list(data = "xna", family = "normal", R = 1),
			conditions = "covariate|unobserved|observed only as"),
		# the default chain count on data without names: update() and lame_resume() find the data again
		stt_state("normal directed R1, two chains by default, no dimnames",
			build = function() stt_ame_fit_default(stt_ame_data$nonames$Y, Xdyad = stt_ame_data$nonames$Xdyad, Xrow = stt_ame_data$nonames$Xrow, R = 1),
			in_state = function(f) stt_ame_two(f) && is.null(f$data_print$Y$dimnames) && stt_ame_is(f, "normal"),
			props = list(data = "nonames", family = "normal", R = 1)),
		stt_state("binary two-mode R1, two chains by default, no dimnames",
			build = function() stt_ame_fit_default(stt_ame_data$bip_nonames$Y, R = 1, mode = "bipartite", family = "binary"),
			in_state = function(f) stt_ame_two(f) && is.null(f$data_print$Y$dimnames) && stt_ame_is(f, "binary", mode = "bipartite"),
			props = list(data = "bip_nonames", family = "binary", R = 1, bip = TRUE)),
		stt_state("normal directed R1, no dimnames",
			build = function() stt_ame_fit(stt_ame_data$nonames$Y, Xdyad = stt_ame_data$nonames$Xdyad, Xrow = stt_ame_data$nonames$Xrow, R = 1),
			in_state = function(f) is.null(dimnames(stt_ame_data$nonames$Y)) && stt_ame_is(f, "normal"),
			props = list(data = "nonames", family = "normal", R = 1)),
		stt_state("binary directed R1, netify input",
			build = function() stt_ame_fit(netify::new_netify(stt_ame_data$bin$Y), R = 1),
			in_state = function(f) stt_ame_is(f, "binary") && is.null(f$call$family),
			props = list(data = "bin", family = "binary", R = 1),
			conditions = "to_lame|displayed once per session"),
		stt_state("binary directed R1, sparse network",
			build = function() stt_ame_fit(stt_ame_data$sparse$Y, R = 1, family = "binary"),
			in_state = function(f) mean(f$Y, na.rm = TRUE) < 0.02,
			props = list(data = "sparse", family = "binary", R = 1),
			# ?ame (argument dcor): the warning on a directed binary network below 2 percent density
			conditions = "Network density is")
	)
}

# checks -----------------------------------------------------------------------------------------

# the network the user passed, without the actors the fit left out; a network without names carries
# the default names of ?ame (argument Y): a01, a02, ... (two-mode row01, ..., col01, ...), padded to the count
stt_ame_ref = function(fit, st) {
	y = stt_ame_data[[st$props$data]]$Y
	pad = function(p, n) sprintf("%s%0*d", p, nchar(n), seq_len(n))
	if (is.null(rownames(y))) rownames(y) = pad(if (isTRUE(st$props$bip)) "row" else "a", nrow(y))
	if (is.null(colnames(y))) colnames(y) = pad(if (isTRUE(st$props$bip)) "col" else "a", ncol(y))
	stt_ame_kept(y, fit)
}

# cells that hold no value in any output: the diagonal of a one-mode network
stt_ame_struct = function(y, st) {
	m = matrix(FALSE, nrow(y), ncol(y))
	if (!isTRUE(st$props$bip)) diag(m) = TRUE
	m
}

# an output with one value per cell: dimensions and dimnames of the data; missing on the diagonal of
# a one-mode network only (`na = "structural"`, and with `na = "newdata"` also where the new dyadic
# covariate is missing) or exactly where the fit holds no observation (`na = "data"`)
stt_ame_cells = function(v, fit, st, na = "structural") {
	y = stt_ame_ref(fit, st)
	want = if (na == "data") is.na(fit$Y) else stt_ame_struct(y, st)
	# with newdata, a cell whose new dyadic covariate is missing has no prediction either
	if (na == "newdata") want = want | stt_ame_kept(apply(is.na(stt_ame_newdata(fit, st)), 1:2, any), fit)
	stt_need(
		"a matrix with the dimensions of the data" = is.matrix(v) && identical(dim(v), dim(y)),
		"the dimnames of the data" = identical(dimnames(v), dimnames(y)),
		"missing exactly where expected" = identical(unname(is.na(v)), unname(want)),
		"finite where not missing" = all(is.finite(v[!is.na(v)]))
	)
}

# values on the response scale of the family
stt_ame_response_range = function(v, fit, st) {
	x = v[!is.na(v)]
	y = fit$Y[!is.na(fit$Y)]
	switch(fit$family,
		binary = stt_need("probabilities in [0, 1]" = all(x >= 0 & x <= 1)),
		poisson = stt_need("mean counts not negative" = all(x >= 0)),
		ordinal = stt_need("expected categories within the observed range" = all(x >= min(y) - 1e-8 & x <= max(y) + 1e-8)),
		character(0)
	)
}

# simulated values in the support of the family
stt_ame_support = function(x, fit) {
	x = x[!is.na(x)]
	y = fit$Y[!is.na(fit$Y)]
	switch(fit$family,
		binary = stt_need("values 0 or 1" = all(x %in% c(0, 1))),
		poisson = stt_need("counts" = all(x >= 0 & x == round(x))),
		ordinal = stt_need("observed categories" = all(x %in% sort(unique(y)))),
		normal = stt_need("finite" = all(is.finite(x)))
	)
}

# a list of simulated networks: count, shape, names, support, and complete (?simulate.ame, value Y:
# cells missing in the data are simulated as well, the diagonal of a one-mode network stays NA)
# with newdata, a cell whose new covariate is missing has no replicate either, as in predict(newdata)
stt_ame_sims = function(ys, fit, st, nsim, newdata = NULL) {
	y = stt_ame_ref(fit, st)
	want = stt_ame_struct(y, st)
	if (!is.null(newdata)) {
		full = stt_ame_data[[st$props$data]]$Y
		miss = matrix(FALSE, nrow(full), ncol(full), dimnames = dimnames(full))
		if (!is.null(newdata$Xdyad)) miss = miss | apply(is.na(newdata$Xdyad), 1:2, any)
		if (!is.null(newdata$Xrow)) miss[apply(is.na(newdata$Xrow), 1, any), ] = TRUE
		if (!is.null(newdata$Xcol)) miss[, apply(is.na(newdata$Xcol), 1, any)] = TRUE
		want = want | unname(stt_ame_kept(miss, fit))
	}
	c(
		stt_need("one network per simulation" = is.list(ys) && length(ys) == nsim),
		unlist(lapply(ys[1L], function(m) c(
			stt_need(
				"a network with the dimensions of the data" = identical(dim(m), dim(y)),
				"the dimnames of the data" = identical(dimnames(m), dimnames(y)),
				"complete: missing on the diagonal of a one-mode network only (and where a new covariate is missing)" = identical(unname(is.na(m)), unname(want))
			),
			stt_ame_support(m, fit)
		)))
	)
}

# nobs (?nobs.ame): observed cells off the diagonal of a one-mode network whose covariates are
# observed, an undirected dyad once
stt_ame_nobs = function(fit, st) {
	full = stt_ame_data[[st$props$data]]
	y = full$Y
	sym = isTRUE(st$props$symmetric) || isTRUE(fit[["symmetric"]])
	miss = matrix(FALSE, nrow(y), ncol(y), dimnames = dimnames(y))
	cv = stt_ame_covariates(st)
	if (!is.null(cv$Xdyad)) miss = miss | apply(is.na(cv$Xdyad), 1:2, any)
	if (!is.null(cv$Xrow)) { r = apply(is.na(as.matrix(cv$Xrow)), 1, any); miss[r, ] = TRUE; if (sym) miss[, r] = TRUE }
	if (!is.null(cv$Xcol)) miss[, apply(is.na(as.matrix(cv$Xcol)), 1, any)] = TRUE
	if (is.null(rownames(y))) dimnames(miss) = dimnames(stt_ame_ref(list(), st)) else dimnames(miss) = dimnames(y)
	if (is.null(rownames(y))) dimnames(y) = dimnames(miss)
	o = !is.na(stt_ame_kept(y, fit)) & !stt_ame_kept(miss, fit)
	o = o & !stt_ame_struct(o, st)
	if (sym) sum((o | t(o))[upper.tri(o)]) else sum(o)
}

# predict(newdata = the fitting covariates, "response") against the fitted values, on the cells with a
# prediction: equal, except for a data-induced ordinal fit, whose predictions are simulated
# (?predict.ame) by the rule of its YPM: one replicate at each of S draws against the YPM's ten, so the
# two differ by simulation error of sd about sigma = sd(categories) * sqrt(1 / S + 1 / (10 S)) per cell; the mean absolute gap
# stays under 2 * sqrt(2 / pi) * sigma and the mean signed gap under 4 * sigma / sqrt(cells), which
# a shift of 0.1 category fails
stt_ame_newdata_same = function(a, b, fit) {
	k = !is.na(a) & !is.na(b)
	d = as.vector(a[k] - b[k])
	if (!length(d)) return(FALSE)
	if (!identical(fit$family, "ordinal") || identical(fit$ordinal_cutpoints, "explicit")) return(isTRUE(max(abs(d)) < 1e-8))
	sigma = stats::sd(fit$Y[!is.na(fit$Y)]) * sqrt(1 / nrow(fit$BETA) + 1 / (10 * nrow(fit$BETA)))
	mean(abs(d)) < 2 * sqrt(2 / pi) * sigma && abs(mean(d)) < 4 * sigma / sqrt(length(d))
}

stt_ame_coefs = function(fit) colnames(fit$BETA)
stt_ame_vc_names = function(fit) intersect(c("va", "cab", "vb", "rho", "ve"), colnames(fit$VC))
stt_ame_actor_rows = function(fit) rownames(fit$Y)
stt_ame_actor_cols = function(fit) colnames(fit$Y)
stt_ame_dyad = function(st) !is.null(st$fit$X) && any(grepl("_dyad$", colnames(st$fit$BETA)))
stt_ame_newdata = function(fit, st) {
	x = stt_ame_data[[st$props$data]]$Xdyad
	keep = sub("_dyad$", "", grep("_dyad$", colnames(fit$BETA), value = TRUE))
	x[, , keep, drop = FALSE]
}
stt_ame_rank = function(st) isTRUE(st$props$R > 0)
# the covariates the call of the state passed, by argument name
stt_ame_covariates = function(st) {
	nm = intersect(c("Xdyad", "Xrow", "Xcol"), names(st$fit$call))
	stt_ame_data[[st$props$data]][nm]
}
# a fit without the draws simulate(type = "posterior") replicates from
stt_ame_no_joint = function(fit) is.null(fit$a_samples) || (isTRUE(fit$R > 0) && is.null(fit$U_samples))
stt_ame_has_ll = function(st) !is.null(st$fit[["log_lik"]])
stt_ame_text = function(expr) paste(utils::capture.output(expr), collapse = "\n")

# methods ----------------------------------------------------------------------------------------

stt_methods_ame = function() {
	list(
		stt_method("$ exact", function(fit, st) stt_exact_dollar(fit), stt_exact_dollar_check),
		stt_method("$ exact of the summary", function(fit, st) stt_exact_dollar(stt_summary_or_null(fit)), stt_exact_dollar_check),
		stt_method("print",
			function(fit, st) stt_ame_text(print(fit)),
			function(v, fit, st) stt_need("prints" = nchar(v) > 0)),
		stt_method("summary printed",
			function(fit, st) { s = summary(fit); list(s = s, text = stt_ame_text(print(s))) },
			function(v, fit, st) {
				s = v$s; cf = coef(fit)
				c(stt_need(
					"class summary.ame" = inherits(s, "summary.ame"),
					"one row per coefficient, in the order of coef()" = identical(rownames(s$beta), names(cf)),
					"estimates are coef()" = stt_gap(s$beta[, "Estimate"], cf) < 1e-10,
					"standard errors are the square roots of the vcov() diagonal" = stt_gap(s$beta[, "StdError"], sqrt(diag(vcov(fit)))) < 1e-10,
					"intervals are confint()" = stt_gap(s$beta[, c("CI_lower", "CI_upper")], confint(fit)) < 1e-10,
					"the printed table shows the estimates" = all(vapply(cf, function(b) grepl(format(round(b, 3), nsmall = 0), v$text, fixed = TRUE), logical(1))),
					"variance rows finite or NA, sd not negative" = all(is.na(s$variance[, "StdError"]) | s$variance[, "StdError"] >= 0)
				))
			}),
		stt_method("coef",
			function(fit, st) coef(fit),
			function(v, fit, st) {
				held = names(v) %in% lame:::.lame_coef_withheld(fit, names(v))
				stt_need(
					"named vector in the order of BETA" = is.numeric(v) && identical(names(v), stt_ame_coefs(fit)),
					"finite, NA only where the fit withholds" = all(is.finite(v[!held])) && all(is.na(v[held])),
					"posterior means" = stt_gap(v[!held], colMeans(fit$BETA)[!held]) < 1e-12,
					"coef equals the summary estimates, NA included" = stt_coef_is_summary(v, fit))
			}),
		stt_method("vcov",
			function(fit, st) vcov(fit),
			function(v, fit, st) stt_need(
				"square, names of coef()" = identical(rownames(v), names(coef(fit))) && identical(colnames(v), names(coef(fit))),
				"symmetric" = isSymmetric(unname(v)),
				"diagonal the squared posterior sds" = stt_gap(diag(v), apply(fit$BETA, 2, stats::sd)^2) < 1e-10,
				"finite, diagonal not negative" = all(is.finite(v)) && all(diag(v) >= 0))),
		stt_method("confint",
			function(fit, st) confint(fit),
			function(v, fit, st) stt_need(
				"one row per coefficient, names of coef()" = identical(rownames(v), names(coef(fit))),
				"columns 2.5% and 97.5%" = identical(colnames(v), c("2.5%", "97.5%")),
				"ordered ends" = all(v[, 1] <= v[, 2]),
				"finite" = all(is.finite(v)))),
		stt_method("confint parm variance, level 0.9",
			function(fit, st) confint(fit, parm = c(stt_ame_coefs(fit)[1], stt_ame_vc_names(fit)), level = 0.9),
			function(v, fit, st) {
				want = c(stt_ame_coefs(fit)[1], stt_ame_vc_names(fit))
				stt_need(
					"the rows asked for" = identical(rownames(v), want),
					"columns 5% and 95%" = identical(colnames(v), c("5%", "95%")),
					"ordered ends" = all(is.na(v[, 1]) | v[, 1] <= v[, 2]),
					"the variance quantiles" = stt_gap(v[-1, , drop = FALSE], t(apply(fit$VC[, want[-1], drop = FALSE], 2, stats::quantile, c(0.05, 0.95)))) < 1e-10)
			}),
		stt_method("confint parm index",
			function(fit, st) tryCatch(confint(fit, parm = 1), lame_confint_parm = function(e) e),
			function(v, fit, st) stt_need("the first coefficient, or a refusal naming the positions when there is none (confint.ame help)" =
				if (ncol(fit$BETA) == 0L) inherits(v, "lame_confint_parm") else identical(rownames(v), stt_ame_coefs(fit)[1]) && stt_gap(v, confint(fit)[1, , drop = FALSE]) < 1e-12)),
		stt_method("as_draws coefficients only",
			function(fit, st) tryCatch(as_draws(fit, include = "beta"), lame_as_draws_empty = function(e) e),
			function(v, fit, st) stt_need("the coefficient draws, or a refusal when the fit has none (as_draws help)" =
				if (ncol(fit$BETA) == 0L) inherits(v, "lame_as_draws_empty") else inherits(v, "draws") || is.array(v))),
		stt_method("fitted",
			function(fit, st) fitted(fit),
			function(v, fit, st) c(stt_ame_cells(v, fit, st), stt_ame_response_range(v, fit, st))),
		stt_method("residuals",
			function(fit, st) residuals(fit),
			function(v, fit, st) c(stt_ame_cells(v, fit, st, na = "data"),
				stt_need("the data minus fitted()" = stt_gap(v[!is.na(v)], (fit$Y - fitted(fit))[!is.na(v)]) < 1e-10))),
		stt_method("residuals pearson",
			function(fit, st) residuals(fit, type = "pearson"),
			function(v, fit, st) {
				mu = fitted(fit); ve = if ("ve" %in% colnames(fit$VC)) mean(fit$VC[, "ve"]) else 1
				sdv = switch(fit$family, normal = sqrt(ve) + 0 * mu, binary = sqrt(mu * (1 - mu)), poisson = sqrt(mu + mu^2 * (exp(ve) - 1)), NULL)
				obs = !is.na(v)
				c(stt_need(
					"a matrix with the dimensions of the data" = identical(dim(v), dim(stt_ame_ref(fit, st))),
					"the dimnames of the data" = identical(dimnames(v), dimnames(stt_ame_ref(fit, st))),
					"missing where the data are missing" = all(is.na(v[is.na(fit$Y)])),
					"finite where not missing" = all(is.finite(v[obs]))),
				if (!is.null(sdv)) stt_need("response residuals over the family sd" = stt_gap(v[obs], ((fit$Y - mu) / sdv)[obs]) < 1e-8,
					"missing only where the data are missing or the variance is zero" = all(is.na(fit$Y[!obs]) | sdv[!obs] == 0)))
			}),
		stt_method("predict response",
			function(fit, st) predict(fit, type = "response"),
			function(v, fit, st) c(stt_ame_cells(v, fit, st), stt_need("equals fitted()" = stt_gap(v, fitted(fit)) < 1e-12))),
		stt_method("predict link",
			function(fit, st) predict(fit, type = "link"),
			function(v, fit, st) c(stt_ame_cells(v, fit, st),
				if (fit$family == "normal") stt_need("equals fitted() under the identity link" = stt_gap(v, fitted(fit)) < 1e-8),
				if (fit$family == "poisson") stt_need("fitted() is exp(link + mean ve / 2)" = stt_gap(exp(v + mean(fit$VC[, "ve"]) / 2), fitted(fit)) < 1e-8))),
		stt_method("predict newdata link",
			function(fit, st) predict(fit, newdata = stt_ame_newdata(fit, st), type = "link"),
			function(v, fit, st) c(stt_ame_cells(v, fit, st, na = "newdata"), stt_need("the fitted design gives the fitted predictor" = stt_gap(v[!is.na(v)], predict(fit, type = "link")[!is.na(v)]) < 1e-8)),
			applies = function(st) stt_ame_dyad(st)),
		# decision R14: unnamed rows and columns are read on the actors of the data as given at fit time
		stt_method("predict newdata without actor names",
			function(fit, st) { x = stt_ame_newdata(fit, st); list(a = predict(fit, newdata = unname(x), type = "link"), b = predict(fit, newdata = x, type = "link")) },
			function(v, fit, st) stt_need("read on the data's actors as given" = isTRUE(all.equal(v$a, v$b))),
			applies = function(st) stt_ame_dyad(st) && !is.null(dimnames(stt_ame_data[[st$props$data]]$Xdyad)[[1L]])),
		stt_method("simulate newdata without actor names",
			function(fit, st) {
				x = stt_ame_newdata(fit, st)
				run = function(nd) tryCatch(simulate(fit, nsim = 1L, seed = 3L, newdata = list(Xdyad = nd))$Y, error = function(e) conditionMessage(e))
				list(a = run(unname(x)), b = run(x))
			},
			function(v, fit, st) stt_need("the same replicates as named newdata" = isTRUE(all.equal(v$a, v$b))),
			applies = function(st) stt_ame_dyad(st) && !is.null(dimnames(stt_ame_data[[st$props$data]]$Xdyad)[[1L]])),
		stt_method("predict newdata response",
			function(fit, st) predict(fit, newdata = stt_ame_newdata(fit, st), type = "response"),
			function(v, fit, st) c(stt_ame_cells(v, fit, st, na = "newdata"), stt_ame_response_range(v, fit, st),
				stt_need("the fitted design gives the fitted values" = stt_ame_newdata_same(v, predict(fit, type = "response"), fit))),
			applies = function(st) stt_ame_dyad(st)),
		stt_method("predict distribution",
			function(fit, st) predict(fit, type = "distribution", n_samples = 5),
			function(v, fit, st) {
				y = stt_ame_ref(fit, st)
				c(stt_need(
					"an array of one network per sample" = identical(dim(v), c(dim(y), 5L)),
					"the dimnames of the data" = identical(dimnames(v)[1:2], dimnames(y)),
					"missing on the diagonal only" = identical(unname(is.na(v[, , 1])), unname(stt_ame_struct(y, st)))),
					stt_ame_support(v, fit))
			}),
		stt_method("predict distribution without parameter uncertainty",
			function(fit, st) predict(fit, type = "distribution", n_samples = 5, include_uncertainty = FALSE),
			function(v, fit, st) {
				y = stt_ame_ref(fit, st)
				c(stt_need(
					"an array of one network per sample" = identical(dim(v), c(dim(y), 5L)),
					"the dimnames of the data" = identical(dimnames(v)[1:2], dimnames(y))),
					stt_ame_support(v, fit))
			}),
		stt_method("simulate seeded twice",
			function(fit, st) list(a = simulate(fit, nsim = 2, seed = 7), b = simulate(fit, nsim = 2, seed = 7)),
			function(v, fit, st) c(stt_need("class ame.sim" = inherits(v$a, "ame.sim"), "one seed gives identical networks" = identical(v$a$Y, v$b$Y)),
				stt_ame_sims(v$a$Y, fit, st, 2L))),
		stt_method("simulate approximate",
			function(fit, st) simulate(fit, nsim = 2, seed = 7, type = "approximate", return_latent = TRUE),
			function(v, fit, st) c(stt_ame_sims(v$Y, fit, st, 2L), stt_need("one latent network per simulation" = length(v$Z) == 2L && identical(dim(v$Z[[1]]), dim(stt_ame_ref(fit, st)))))),
		stt_method("simulate newdata",
			function(fit, st) simulate(fit, nsim = 2, seed = 7, newdata = stt_ame_covariates(st)),
			function(v, fit, st) stt_ame_sims(v$Y, fit, st, 2L, newdata = stt_ame_covariates(st)),
			applies = function(st) length(stt_ame_covariates(st)) > 0L),
		stt_method("simulate newdata Xdyad only",
			function(fit, st) simulate(fit, nsim = 2, seed = 7, newdata = list(Xdyad = stt_ame_newdata(fit, st))),
			function(v, fit, st) stt_ame_sims(v$Y, fit, st, 2L, newdata = list(Xdyad = stt_ame_newdata(fit, st))),
			applies = function(st) stt_ame_dyad(st) && length(stt_ame_covariates(st)) > 1L),
		stt_method("print and summary of a simulation",
			function(fit, st) { s = simulate(fit, nsim = 2, seed = 7); paste(stt_ame_text(print(s)), stt_ame_text(print(summary(s)))) },
			function(v, fit, st) stt_need("prints" = nchar(v) > 0)),
		stt_method("logLik",
			function(fit, st) logLik(fit)),
		stt_method("formula",
			function(fit, st) formula(fit)),
		stt_method("nobs",
			function(fit, st) nobs(fit),
			function(v, fit, st) stt_need("the observed dyads the likelihood uses" = length(v) == 1L && v == stt_ame_nobs(fit, st))),
		stt_method("plot",
			function(fit, st) stt_pages(function() plot(fit)), stt_draws),
		stt_method("autoplot beta",
			function(fit, st) stt_render(ggplot2::autoplot(fit, which = "beta"))),
		stt_method("autoplot ab",
			function(fit, st) stt_render(ggplot2::autoplot(fit, which = "ab"))),
		stt_method("autoplot uv",
			function(fit, st) stt_render(ggplot2::autoplot(fit, which = "uv"))),
		# plot(which =) of every panel, as the panel's own function; another argument refused with its class (R52)
		stt_method("plot, which = every panel",
			function(fit, st) stt_plot_panels(fit, list(trace = function(f) trace_plot(f), density = function(f) trace_plot(f),
				gof = function(f) gof_plot(f), effects = function(f) c(if (lame:::.fit_has_additive(f)) stt_effect_figures(f),
					if (lame:::.fit_has_positions(f)) list(uv_plot(f)))),
				lacks = c(effects = !lame:::.fit_has_additive(fit) && !lame:::.fit_has_positions(fit))),
			function(v, fit, st) stt_need("each panel as its own function" = !length(v))),
		stt_method("plot, another argument",
			function(fit, st) stt_plot_other_argument(fit),
			function(v, fit, st) stt_need("refused with class lame_plot_argument" = "lame_plot_argument" %in% v)),
		stt_method("tidy",
			function(fit, st) tidy(fit),
			function(v, fit, st) stt_need(
				"terms of coef()" = identical(as.character(v$term), as.character(names(coef(fit)))),
				"estimates of coef()" = stt_gap(v$estimate, coef(fit)) < 1e-10,
				"standard errors of vcov()" = stt_gap(v$std.error, sqrt(diag(vcov(fit)))) < 1e-10,
				"intervals of confint()" = stt_gap(cbind(v$conf.low, v$conf.high), confint(fit)) < 1e-10)),
		stt_method("tidy conf.level 0.9",
			function(fit, st) generics::tidy(fit, conf.level = 0.9),
			function(v, fit, st) stt_need("intervals of confint(level = 0.9)" = stt_gap(cbind(v$conf.low, v$conf.high), confint(fit, level = 0.9)) < 1e-10)),
		stt_method("tidy conf.int FALSE",
			function(fit, st) tidy(fit, conf.int = FALSE),
			function(v, fit, st) stt_need("no interval columns" = !any(c("conf.low", "conf.high") %in% names(v)), "terms of coef()" = identical(as.character(v$term), as.character(names(coef(fit)))))),
		stt_method("glance",
			function(fit, st) glance(fit),
			function(v, fit, st) stt_need(
				"one row" = nrow(v) == 1L,
				"nobs of nobs()" = v$nobs == nobs(fit),
				"stored draws" = v$n_stored == nrow(fit$BETA),
				"family" = identical(v$family, fit$family))),
		stt_method("as_draws",
			function(fit, st) as_draws(fit),
			function(v, fit, st) stt_need(
				"a draws object" = inherits(v, "draws"),
				"every stored draw" = posterior::ndraws(v) == nrow(fit$BETA),
				"the coefficients" = all(names(coef(fit)) %in% posterior::variables(v)))),
		stt_method("posterior::as_draws",
			function(fit, st) posterior::as_draws(fit),
			function(v, fit, st) stt_need("a draws object" = inherits(v, "draws"), "every stored draw" = posterior::ndraws(v) == nrow(fit$BETA))),
		stt_method("loo",
			function(fit, st) loo(fit),
			function(v, fit, st) stt_need("a loo object" = inherits(v, "loo"), "one point per scored cell" = nrow(v$pointwise) == ncol(read_log_lik(fit))),
			conditions = stt_ame_cond_loo),
		stt_method("waic",
			function(fit, st) waic(fit),
			function(v, fit, st) stt_need("a waic object" = inherits(v, "waic")),
			conditions = stt_ame_cond_loo),
		stt_method("loo::loo",
			function(fit, st) loo::loo(fit),
			function(v, fit, st) stt_need("a loo object" = inherits(v, "loo")),
			conditions = stt_ame_cond_loo),
		stt_method("read_log_lik",
			function(fit, st) read_log_lik(fit),
			function(v, fit, st) stt_need("one row per stored draw" = is.matrix(v) && nrow(v) == nrow(fit$BETA), "finite" = all(is.finite(v)))),
		stt_method("latent_positions align",
			function(fit, st) tryCatch(latent_positions(fit, align = TRUE), lame_latent_align = function(e) e),
			function(v, fit, st) stt_need("refused: an ame() fit has one network (latent_positions help)" = inherits(v, "lame_latent_align"))),
		stt_method("latent_positions",
			function(fit, st) latent_positions(fit),
			function(v, fit, st) {
				# R = 0: the zero-row table of ?latent_positions
				if (!isTRUE(st$props$R > 0)) return(stt_need("a data frame with no row" = is.data.frame(v) && nrow(v) == 0L &&
					all(c("actor", "dimension", "time", "value", "posterior_sd", "type") %in% names(v))))
				c(stt_need(
					"a data frame" = is.data.frame(v),
					"every row actor in U" = setequal(v$actor[v$type == "U"], stt_ame_actor_rows(fit)),
					"every column actor in V (one-mode directed and two-mode)" = isTRUE(fit$symmetric) || setequal(v$actor[v$type == "V"], stt_ame_actor_cols(fit)),
					"finite values" = all(is.finite(v$value)),
					"posterior sd not negative or NA" = all(is.na(v$posterior_sd) | v$posterior_sd >= 0),
					"posterior sd where draws are stored" = is.null(fit$U_samples) || all(is.finite(v$posterior_sd))))
			},
			# ?latent_positions (value): the tied-dimensions message, the empty table of an R = 0 fit, and
			# the posterior_sd NA message of a fit without position draws
			conditions = c("nearly equal strength", "no latent positions \\(`R = 0`\\); returning an empty table", "`posterior_sd` is \"NA\" because U/V draws were not saved")),
		stt_method("latent_similarity row",
			function(fit, st) latent_similarity(fit, "row"),
			function(v, fit, st) stt_need(
				"square, named by the row actors" = identical(dimnames(v), list(stt_ame_actor_rows(fit), stt_ame_actor_rows(fit))),
				"symmetric" = isSymmetric(unname(unclass(v)[seq_len(nrow(v)), seq_len(ncol(v))])),
				"finite" = all(is.finite(v)))),
		stt_method("latent_similarity col",
			function(fit, st) latent_similarity(fit, "col"),
			function(v, fit, st) stt_need("square, named by the column actors" = identical(dimnames(v), list(stt_ame_actor_cols(fit), stt_ame_actor_cols(fit))), "finite" = all(is.finite(v)))),
		stt_method("procrustes_align",
			function(fit, st) procrustes_align(fit),
			function(v, fit, st) stt_need("U unchanged for a single network" = stt_gap(v$U, fit$U) < 1e-12),
			conditions = "No alignment needed|static"),
		stt_method("procrustes_align return_fit per_draw",
			function(fit, st) tryCatch(procrustes_align(fit, return_fit = TRUE, per_draw = TRUE), lame_procrustes_per_draw = function(e) e),
			# one network's positions do not move: per_draw is refused (procrustes_align help)
			function(v, fit, st) stt_need("refused: positions that do not move (class lame_procrustes_per_draw)" = inherits(v, "lame_procrustes_per_draw"))),
		stt_method("prior_summary",
			function(fit, st) stt_ame_text(print(prior_summary(fit))),
			function(v, fit, st) stt_need("prints" = nchar(v) > 0)),
		stt_method("update not evaluated",
			function(fit, st) update(fit, nscan = 100, evaluate = FALSE),
			function(v, fit, st) stt_need("a call to ame" = is.call(v) && identical(v$nscan, 100))),
		stt_method("update, the name of Y now holds other data",
			function(fit, st) stt_update_other_data(fit, nscan = 100, burn = 20),
			function(v, fit, st) stt_need("refused, or refitted on the stored data (update.ame help)" = stt_update_other_data_ok(v, fit)),
			conditions = c(stt_ame_cond_dropped, stt_ame_cond_one_side, "separates the ties", "has separated", "had not settled", "treated as unobserved", "Network density is")),
		stt_method("update",
			function(fit, st) update(fit, nscan = 100, burn = 20),
			function(v, fit, st) stt_need("an ame fit" = inherits(v, "ame"), "same coefficients" = identical(colnames(v$BETA), colnames(fit$BETA)), "same actors" = identical(dimnames(v$Y), dimnames(fit$Y))),
			conditions = c(stt_ame_cond_dropped, stt_ame_cond_one_side, "separates the ties", "has separated", "had not settled", "treated as unobserved", "Network density is")),
		# a fit made inside a function, from the arguments it carries (R49): update() and lame_resume() are not refused
		stt_method("update, fit made inside a function",
			function(fit, st) stt_in_function_update(fit),
			function(v, fit, st) stt_in_function_same(v, fit),
			conditions = c(stt_ame_cond_dropped, stt_ame_cond_one_side, "separates the ties", "has separated", "had not settled", "treated as unobserved", "Network density is")),
		stt_method("lame_resume, fit made inside a function",
			function(fit, st) stt_in_function_resume(fit, nscan_more = 50),
			function(v, fit, st) stt_need("an ame fit with the fit's coefficients" = inherits(v$value, "ame") && identical(colnames(v$value$BETA), colnames(fit$BETA))),
			conditions = c(stt_ame_cond_dropped, stt_ame_cond_one_side, "separates the ties", "has separated", "had not settled", "treated as unobserved", "Network density is")),
		stt_method("lame_resume",
			function(fit, st) lame_resume(fit, nscan_more = 50),
			function(v, fit, st) stt_need("an ame fit" = inherits(v, "ame"), "same coefficients" = identical(colnames(v$BETA), colnames(fit$BETA)), "same actors" = identical(dimnames(v$Y), dimnames(fit$Y))),
			conditions = c(stt_ame_cond_dropped, stt_ame_cond_one_side, "separates the ties", "has separated", "had not settled", "treated as unobserved", "Network density is")),
		stt_method("trace_plot",
			function(fit, st) stt_render(trace_plot(fit))),
		stt_method("trace_plot beta",
			function(fit, st) stt_render(trace_plot(fit, params = "beta"))),
		stt_method("trace_plot variance",
			function(fit, st) stt_render(trace_plot(fit, params = "variance"))),
		stt_method("trace_plot include",
			function(fit, st) stt_render(trace_plot(fit, include = stt_ame_coefs(fit)[1])),
			applies = function(st) ncol(st$fit$BETA) > 0L),
		stt_method("gof",
			function(fit, st) gof(fit, verbose = FALSE),
			function(v, fit, st) stt_need(
				"observed row and one row per simulation" = is.matrix(v) && nrow(v) == 101L,
				"the standard statistics of the stored table" = all(colnames(v) %in% colnames(fit$GOF)),
				"the observed statistics of the fit" = stt_gap(v[1, ], fit$GOF[1, colnames(v)]) < 1e-10,
				"finite" = all(is.finite(v[1, ])))),
		stt_method("gof custom",
			function(fit, st) gof(fit, custom_gof = function(Y) c(dens = mean(Y > 0, na.rm = TRUE)), nsim = 20, verbose = FALSE),
			function(v, fit, st) stt_need("a column for the statistic" = "dens" %in% colnames(v), "observed row and one row per simulation" = nrow(v) == 21L)),
		stt_method("gof_plot",
			function(fit, st) stt_render(gof_plot(fit))),
		stt_method("gof_plot longitudinal",
			function(fit, st) stt_render(gof_plot(fit, type = "longitudinal"))),
		stt_method("gof_plot statistics",
			function(fit, st) stt_render(gof_plot(fit, statistics = if (isTRUE(st$props$bip)) c("sd.row", "sd.col") else c("sd.row", "dyad.dep")))),
		stt_method("ab_plot",
			function(fit, st) stt_render(ab_plot(fit))),
		stt_method("ab_plot receiver",
			function(fit, st) stt_render(ab_plot(fit, effect = "receiver"))),
		stt_method("ab_plot both",
			function(fit, st) stt_render(ab_plot(fit, effect = "both", sorted = FALSE))),
		stt_method("uv_plot",
			function(fit, st) stt_render(uv_plot(fit))),
		stt_method("uv_plot biplot",
			function(fit, st) stt_render(uv_plot(fit, layout = "biplot"))),
		stt_method("uv_plot heatmap",
			function(fit, st) stt_render(uv_plot(fit, layout = "heatmap"))),
		stt_method("uv_plot row nodes",
			function(fit, st) stt_render(uv_plot(fit, nodes = "row")),
			applies = function(st) !isTRUE(st$props$symmetric)),
		stt_method("uv_plot col nodes heatmap",
			function(fit, st) stt_render(uv_plot(fit, nodes = "col", layout = "heatmap"))),
		stt_method("uv_plot three dimensions",
			function(fit, st) stt_render(uv_plot(fit, dims = 1:3)),
			applies = function(st) isTRUE(st$props$R >= 3)),
		stt_method("compute_mcmc_diagnostics",
			function(fit, st) compute_mcmc_diagnostics(fit),
			function(v, fit, st) stt_need("R-hat of the coefficients" = all(names(coef(fit)) %in% names(v$rhat)))),
		stt_method("reconstruct_EZ",
			function(fit, st) reconstruct_EZ(fit),
			function(v, fit, st) c(stt_ame_cells(v, fit, st), stt_need("predict(type = 'link')" = stt_gap(v, predict(fit, type = "link")) < 1e-12))),
		stt_method("reconstruct_UVPM",
			function(fit, st) reconstruct_UVPM(fit),
			function(v, fit, st) {
				y = stt_ame_ref(fit, st)
				stt_need("a matrix with the dimensions of the data" = identical(dim(v), dim(y)), "the dimnames of the data" = identical(dimnames(v), dimnames(y)), "zero without a latent term" = fit$R > 0 || isTRUE(st$props$bip) || all(v[!is.na(v)] == 0))
			}),
		stt_method("evaluate_heldout",
			function(fit, st) evaluate_heldout(fit$Y, fitted(fit), !is.na(fit$Y), family = fit$family, fit = fit),
			function(v, fit, st) stt_need("one row" = is.data.frame(v) && nrow(v) == 1L, "every observed cell" = v$n_eval == sum(!is.na(fit$Y)), "finite scores" = all(is.finite(unlist(v)))),
			applies = function(st) st$props$family != "ordinal"),
		stt_method("compact_ame",
			function(fit, st) compact_ame(fit),
			function(v, fit, st) stt_need("an ame fit" = inherits(v, "ame"), "same coefficients and fitted values" = identical(coef(v), coef(fit)) && identical(fitted(v), fitted(fit)))),
		stt_method("compact_ame sparse",
			function(fit, st) compact_ame(fit, use_sparse_matrices = TRUE),
			function(v, fit, st) stt_need("an ame fit" = inherits(v, "ame"), "same coefficients" = identical(coef(v), coef(fit))),
			# compact_ame() (R/memory_utils.R)
			conditions = "Sparse storage applied"),
		stt_method("save and read",
			function(fit, st) {
				path = tempfile(fileext = ".rds"); on.exit(unlink(path))
				saveRDS(fit, path); g = readRDS(path)
				list(print = identical(stt_ame_text(print(g)), stt_ame_text(print(fit))),
					predict = identical(predict(g, type = "link"), predict(fit, type = "link")),
					simulate = if (stt_ame_no_joint(fit)) identical(simulate(g, nsim = 1, seed = 3, type = "approximate")$Y, simulate(fit, nsim = 1, seed = 3, type = "approximate")$Y)
						else identical(simulate(g, nsim = 1, seed = 3)$Y, simulate(fit, nsim = 1, seed = 3)$Y))
			},
			function(v, fit, st) stt_need("identical print" = v$print, "identical prediction" = v$predict, "identical seeded simulation" = v$simulate))
	)
}

# refusals ---------------------------------------------------------------------------------------

# a refusal pattern holds the words the user should read: where the present message does not name what
# to call instead, the pattern asks for it and the cell fails as REFUSAL (see RESULTS.md)
stt_refusals_ame = function() {
	sts = stt_states_ame()
	out = list()
	add = function(state, methods, pattern, reason) for (m in methods) out[[length(out) + 1L]] <<- stt_refusal(state, m, pattern, reason)
	no_joint = c("normal directed R1, no effect or position draws stored", "binary directed R2, effect draws only")
	no_coef = c("normal directed R1, no coefficients (no intercept, no covariates)", "ordinal symmetric R1", "two-mode ordinal R1", "two-mode ordinal R1, a row actor with no observed cell and cells missing")
	no_gof = c("normal directed R1, gof = FALSE", "binary directed, one chain returned unsettled")
	for (st in sts) {
		s = st$name; p = st$props
		add(s, "logLik", "point log-likelihood is not stored", "?logLik.ame: never returns; a posterior sample has no maximum-likelihood point")
		add(s, "formula", "do not use a formula interface", "?formula.ame: never returns; ame() has no formula")
		if (!grepl("log-likelihood", s)) {
			add(s, c("loo", "waic", "loo::loo", "read_log_lik"), "No log-likelihood stored.*save_log_lik = TRUE",
				"?loo.ame: needs fit$log_lik, stored with save_log_lik = TRUE")
		}
		if (grepl("log-likelihood with dyadic correlation", s)) {
			add(s, c("loo", "waic", "loo::loo"), "LOO and WAIC require observed-data likelihood factors",
				"?loo.ame: directed cell marginals do not factorize under an estimated dyadic correlation")
		}
		if (!grepl("two chains|ame_parallel|combined", s)) {
			add(s, "compute_mcmc_diagnostics", "fit of one chain.*chains = 2",
				"?compute_mcmc_diagnostics: between-chain diagnostics need two chains or more")
		}
		if (isTRUE(p$R == 0)) {
			add(s, c("uv_plot", "uv_plot biplot", "uv_plot heatmap", "uv_plot row nodes", "uv_plot col nodes heatmap", "autoplot uv",
				"latent_similarity row", "latent_similarity col"), "no latent positions.*[Rr]efit with",
				"R = 0: no latent positions (help: a fit with R > 0)")
			add(s, c("procrustes_align", "procrustes_align return_fit per_draw"), "No latent positions found.*R > 0",
				"R = 0: no latent positions")
		}
		if (isTRUE(p$symmetric)) {
			add(s, c("ab_plot receiver", "ab_plot both"), "single set of actor effects.*sender",
				"?ab_plot: symmetric fits store a single set of actor effects, only sender applies")
		}
		if (s %in% no_joint) {
			add(s, c("simulate seeded twice", "simulate newdata", "simulate newdata Xdyad only", "print and summary of a simulation"),
				"aligned saved draws.*Refit with `posterior_options", "?simulate.ame: missing joint storage is an error that names type = \"approximate\"")
			add(s, c("gof", "gof custom"), "`gof\\(\\)`.*Refit with", "?gof: needs a fit run with posterior sampling enabled")
			add(s, "predict distribution", "requires aligned saved additive and latent draws.*Refit with",
				"?predict.ame: include_uncertainty needs posterior_options(save_ab = TRUE, save_UV = TRUE)")
		}
		if (identical(s, "binary directed R1, no additive effects, dcor = FALSE")) {
			add(s, "trace_plot variance", "estimates no variance component to trace",
				"?trace_plot: a binary fit without effects and dyadic correlation estimates no variance component")
			add(s, c("ab_plot", "ab_plot receiver", "ab_plot both", "autoplot ab"), "no (sender|receiver) effects to plot.*Refit with `(rvar|cvar) = TRUE`",
				"?ab_plot: a margin fitted with rvar or cvar = FALSE is zero (class lame_ab_no_effect)")
		}
		if (s %in% no_coef) {
			add(s, "autoplot beta", "no regression coefficients to plot", "no coefficient: ordinal without intercept and covariates")
			add(s, c("trace_plot beta"), "no regression coefficients", "no coefficient: ordinal without intercept and covariates")
		}
		if (s %in% no_gof) {
			add(s, c("gof_plot", "gof_plot statistics"), "gof = TRUE|gof\\(\\)", "?ame gof: set gof = FALSE and use gof() after fitting")
		}
		# one network: its GOF draws have no periods (?gof_plot type)
		add(s, "gof_plot longitudinal", "not indexed by period|gof = TRUE|gof\\(\\)", "?gof_plot type: an ame() fit has no periods")
	}
	do.call(rbind, out)
}
