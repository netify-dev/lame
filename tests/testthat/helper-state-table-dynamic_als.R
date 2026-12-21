# the states, methods and refusals of the route dynamic_als: fast fits with moving terms,
# lame(..., method = "als") with dynamic_ab, dynamic_uv or dynamic_beta (classes lame_dynamic_als,
# lame_als, ame_als)

# data

# a small panel: drifting effects, one latent dimension of strength `strength`, one dyadic covariate;
# periods are named y1, y2, ... and actors a01, a02, ... (columns c01, ... in a two-mode panel)
sdy_panel = function(n = 12, Tt = 3, family = "normal", seed = 1, mode = "unipartite", strength = 0.8,
	symmetric = FALSE, nc = if (mode == "bipartite") n - 3 else n) {
	set.seed(seed)
	rn = sprintf("a%02d", seq_len(n)); cn = if (mode == "bipartite") sprintf("c%02d", seq_len(nc)) else rn
	al = rnorm(n, 0, 0.5); be = rnorm(nc, 0, 0.5); u = rnorm(n); v = if (symmetric) u else rnorm(nc)
	Y = X = list()
	for (t in seq_len(Tt)) {
		al = al + rnorm(n, 0, 0.2); be = if (symmetric) al else be + rnorm(nc, 0, 0.2)
		x = matrix(rnorm(n * nc), n, nc)
		e = matrix(rnorm(n * nc), n, nc)
		if (symmetric) { x = (x + t(x)) / sqrt(2); e = (e + t(e)) / sqrt(2) }
		eta = 0.2 + outer(al, be, "+") + 0.5 * x + strength * outer(u, v)
		y = switch(family, normal = eta + e, binary = 1 * (eta + e > 0), poisson = matrix(rpois(n * nc, exp(0.4 * eta)), n, nc))
		if (symmetric && family == "poisson") y[lower.tri(y)] = t(y)[lower.tri(y)]
		if (mode == "unipartite") diag(y) = NA
		dimnames(y) = list(rn, cn)
		Y[[t]] = y
		X[[t]] = array(x, c(n, nc, 1), list(rn, cn, "x"))
	}
	names(Y) = names(X) = paste0("y", seq_len(Tt))
	list(Y = Y, X = X)
}

# a panel of AR(1) effects only, strong enough for the persistence to be an estimate
sdy_ar_panel = function(n, Tt, rho, sd_a, seed, family = "normal") {
	set.seed(seed)
	a = matrix(0, n, Tt); b = matrix(0, n, Tt)
	a[, 1] = rnorm(n, 0, sd_a); b[, 1] = rnorm(n, 0, sd_a)
	for (t in 2:Tt) {
		a[, t] = rho * a[, t - 1] + rnorm(n, 0, sd_a * sqrt(1 - rho^2))
		b[, t] = rho * b[, t - 1] + rnorm(n, 0, sd_a * sqrt(1 - rho^2))
	}
	rn = sprintf("a%02d", seq_len(n))
	Y = lapply(seq_len(Tt), function(t) {
		z = outer(a[, t], b[, t], "+") + matrix(rnorm(n * n), n, n)
		y = if (family == "binary") 1 * (z > 0) else z
		diag(y) = NA
		dimnames(y) = list(rn, rn)
		y
	})
	names(Y) = paste0("y", seq_len(Tt))
	list(Y = Y)
}

# a binary panel whose static factors are strong enough that the static intercept is fitted as a path
sdy_icpt_panel = function(n = 16, Tt = 3, strength = 1.4, seed = 31) {
	set.seed(seed)
	rn = sprintf("a%02d", seq_len(n))
	U = matrix(rnorm(n, 0, strength), n, 1); V = matrix(rnorm(n, 0, strength), n, 1)
	al = rnorm(n, 0, 0.5); be = rnorm(n, 0, 0.5)
	Y = X = vector("list", Tt)
	for (t in seq_len(Tt)) {
		al = al + rnorm(n, 0, 0.1); be = be + rnorm(n, 0, 0.1)
		x = matrix(rnorm(n * n), n, n)
		eta = 0.3 + outer(al, be, "+") + 0.6 * x + U %*% t(V)
		y = 1 * (eta + matrix(rnorm(n * n), n, n) > 0)
		diag(y) = NA
		dimnames(y) = list(rn, rn)
		Y[[t]] = y
		X[[t]] = array(x, c(n, n, 1), dimnames = list(rn, rn, "x"))
	}
	names(Y) = names(X) = paste0("y", seq_len(Tt))
	list(Y = Y, X = X)
}

# node covariates, one column `w`, period-specific
sdy_node = function(d, seed = 2, name = "w") {
	set.seed(seed)
	out = lapply(d$Y, function(y) matrix(rnorm(nrow(y)), nrow(y), 1, dimnames = list(rownames(y), name)))
	names(out) = names(d$Y)
	out
}

# a panel with actors that enter and leave: a12 absent in y1, a11 present in y2 only
sdy_changing = function(d) {
	cut = function(y, x, drop) list(y = y[!rownames(y) %in% drop, !colnames(y) %in% drop], x = x[!rownames(y) %in% drop, !colnames(y) %in% drop, , drop = FALSE])
	a = cut(d$Y$y1, d$X$y1, c("a11", "a12")); b = cut(d$Y$y3, d$X$y3, "a11")
	d$Y$y1 = a$y; d$X$y1 = a$x; d$Y$y3 = b$y; d$X$y3 = b$x
	d
}

# the data the user passed, on the actor set the fit documents (sorted union of the names, less the
# actors left out); cells unobserved by a missing covariate are added as unobserved
sdy_ref = function(Y, mode = "unipartite", drop = character(0), na_cells = NULL) {
	if (is.array(Y) && length(dim(Y)) == 3L) {
		tn = dimnames(Y)[[3L]]
		Y = lapply(seq_len(dim(Y)[3L]), function(t) Y[, , t])
		names(Y) = tn
	}
	named = !is.null(rownames(Y[[1L]]))
	if (!named) {
		a = simplify2array(Y)
		return(list(y = a, rows = NULL, cols = NULL, times = names(Y), named = FALSE))
	}
	rows = sort(setdiff(unique(unlist(lapply(Y, rownames))), drop))
	cols = sort(setdiff(unique(unlist(lapply(Y, colnames))), drop))
	if (mode == "unipartite") rows = cols = sort(union(rows, cols))
	tn = names(Y)
	a = array(NA_real_, c(length(rows), length(cols), length(Y)), list(rows, cols, tn))
	for (t in seq_along(Y)) {
		y = Y[[t]]
		r = intersect(rownames(y), rows); cc = intersect(colnames(y), cols)
		a[r, cc, t] = y[r, cc]
	}
	if (!is.null(na_cells)) for (k in seq_len(nrow(na_cells))) a[na_cells[k, 1], na_cells[k, 2], na_cells[k, 3]] = NA
	list(y = a, rows = rows, cols = cols, times = tn, named = TRUE)
}

# a state of a fit made by lame(..., method = "als"): the call is evaluated with symbols, as a user
# writes it, in an environment that holds the data (Y, Xd, Xr, Xc)
sdy_state = function(name, data, args, in_state, conditions = character(0), ref_drop = character(0),
	na_cells = NULL, Y = data$Y) {
	mode = if (identical(args$mode, "bipartite")) "bipartite" else "unipartite"
	ref = sdy_ref(Y, mode, ref_drop, na_cells)
	build = function() {
		env = new.env(parent = globalenv())
		env$Y = Y; env$Xd = data$X; env$Xr = data$Xr; env$Xc = data$Xc
		cl = bquote(lame(Y, ..(c(
			if (!is.null(data$X)) list(Xdyad = quote(Xd)),
			if (!is.null(data$Xr)) list(Xrow = quote(Xr)),
			if (!is.null(data$Xc)) list(Xcol = quote(Xc)),
			args, list(method = "als", verbose = FALSE)
		))), splice = TRUE)
		eval(cl, env)
	}
	props = list(
		kind = "dynamic", family = args$family, mode = mode, symmetric = isTRUE(args$symmetric),
		R = if (is.null(args$R)) 0L else args$R, args = args, data = data, Y = Y, ref = ref,
		p_dyad = if (is.null(data$X)) 0L else dim(data$X[[1L]])[3L]
	)
	stt_state(name, build, in_state, props, conditions)
}

# conditions the fitting calls are documented to give (?lame)
sdy_cond = list(
	# argument method: a binary panel outside 0.20 to 0.80 is fitted with a warning
	density = "Binary network with density",
	# section Dynamic fast fits: a fit that did not meet its convergence criterion warns (lame_als_unsettled)
	unsettled = "did not converge",
	# argument Y: an actor with no observed cell is left out with a message, and one observed on one side
	# only is named by a message
	dropped = "no observed cell in any period left out",
	one_side = "observed only as (receiver|sender) in every period",
	# section Missing covariates: a message gives the number of cells
	cov_na = "had a missing covariate and is treated as unobserved",
	# argument time_index: evenly spaced times are fitted with the persistence per period (a message);
	# unequal gaps are refused (lame_als_model_argument)
	time_index = "so their persistence is per period",
	# argument dynamic_uv: two-mode R_row and R_col may differ and the interaction has rank min(R_row, R_col);
	# a message at the fit says so
	ranks = "has rank at most",
	# messages that say what a plot or table shows, the same on every route: ?uv_plot (time_point),
	# ?ab_plot (show_actors), ?latent_positions (value of an R = 0 fit)
	uv_period = "Detected dynamic UV effects|Using last time point|Using time-averaged positions",
	ab_shown = "Showing 10 actors with largest|Showing top 5 and bottom 5 actors",
	lp_empty = "no latent positions .*returning an empty table",
	# a sampler started from the fast fit on a sparse binary panel (?als_start_vals; ?lame, dcor)
	sparse = "va and vb are not estimated|mutual dyads (per period|in total)|rests largely on its prior",
	# section Dynamic fast fits / argument R: a rank the data do not support is retired with a message
	retired = "was requested; the fit kept",
	# argument Y: a period without an observed cell is named by a message
	empty_period = "no observed entries"
)

sdy_moving_uv = function(f) isTRUE(f$dynamic_uv) && length(dim(f$U)) == 3L
sdy_weak = function(f) !is.null(f$eb$product_weak)

stt_states_dynamic_als = function() {
	d = sdy_panel(); db = sdy_panel(family = "binary"); dp = sdy_panel(family = "poisson")
	dbi = sdy_panel(mode = "bipartite"); dbib = sdy_panel(mode = "bipartite", family = "binary")
	dpb = sdy_panel(mode = "bipartite", family = "poisson")
	ds = sdy_panel(symmetric = TRUE); dsb = sdy_panel(symmetric = TRUE, family = "binary")
	dsp = sdy_panel(symmetric = TRUE, family = "poisson")
	dn = d; dn$Xr = dn$Xc = sdy_node(d)
	only = function(f, ab = FALSE, uv = FALSE) isTRUE(f$dynamic_ab) == ab && isTRUE(f$dynamic_uv) == uv
	beta_on = function(f, nm) isTRUE(f$beta_dynamic_mask[[nm]])
	# one actor with no observed cell; one whose row is empty; one whose column is empty
	d_nocell = d; for (t in 1:3) { d_nocell$Y[[t]]["a05", ] = NA; d_nocell$Y[[t]][, "a05"] = NA }
	d_row = d; for (t in 1:3) d_row$Y[[t]]["a05", ] = NA
	d_col = d; for (t in 1:3) d_col$Y[[t]][, "a05"] = NA
	d_empty = db; d_empty$Y$y2[] = 0; diag(d_empty$Y$y2) = NA
	# periods without an observed cell (round 7, R34)
	d_e2 = sdy_panel(Tt = 4); d_e2$Y$y1[] = NA; d_e2$Y$y3[] = NA
	d_e1b = sdy_panel(Tt = 4, mode = "bipartite", family = "binary"); d_e1b$Y$y1[] = NA
	d_elp = sdy_panel(Tt = 4, family = "poisson"); d_elp$Y$y4[] = NA
	d_mar = d; set.seed(3); for (t in 1:3) d_mar$Y[[t]][matrix(runif(144) < 0.1, 12)] = NA
	d_xna = d; d_xna$X$y2[3, 4, 1] = NA
	d_sparse = db; set.seed(4); d_sparse$Y = lapply(db$Y, function(y) { y[] = 1 * (runif(length(y)) < 0.08); diag(y) = NA; y })
	d_one = d; for (t in c("y1", "y2")) { d_one$Y[[t]] = d$Y[[t]][-1, -1]; d_one$X[[t]] = d$X[[t]][-1, -1, , drop = FALSE] }
	d_sq = d; d_sq$Y = lapply(d$Y, function(y) { y[is.na(y)] = 0.1; colnames(y) = sprintf("c%02d", 1:12); y })
	d_sq$X = lapply(d$X, function(x) { dimnames(x)[[2]] = sprintf("c%02d", 1:12); x })
	d_noname = list(Y = lapply(unname(d$Y), unname))
	d_arr = list(Y = simplify2array(d$Y))
	d_ab_est = sdy_ar_panel(16, 8, 0.9, 3, 11, "binary")
	list(
		# normal, directed
		sdy_state("normal directed, moving effects", d, list(family = "normal", dynamic_ab = TRUE),
			function(f) only(f, ab = TRUE) && f$R == 0L && beta_on(f, "intercept") && !isTRUE(f$eb$ab_dynamics$estimated)),
		sdy_state("normal directed, moving effects, static factors with a weak product", d, list(family = "normal", dynamic_ab = TRUE, R = 1),
			function(f) only(f, ab = TRUE) && f$R == 1L && is.matrix(f$U) && sdy_weak(f)),
		sdy_state("normal directed, moving positions, weak product, working persistence", d, list(family = "normal", dynamic_uv = TRUE, R = 1),
			function(f) only(f, uv = TRUE) && sdy_moving_uv(f) && sdy_weak(f) && !isTRUE(f$eb$uv_dynamics$estimated) && !is.null(f$rho_uv)),
		sdy_state("normal directed, moving positions, product reported, estimated persistence", sdy_panel(n = 14, Tt = 4, strength = 2.5),
			list(family = "normal", dynamic_uv = TRUE, R = 1),
			function(f) only(f, uv = TRUE) && !sdy_weak(f) && isTRUE(f$eb$uv_dynamics$estimated) && !is.null(f$rho_uv)),
		sdy_state("normal directed, moving positions of the t kind", d, list(family = "normal", dynamic_uv = TRUE, dynamic_uv_kind = "t", R = 1),
			function(f) only(f, uv = TRUE) && identical(f$dynamic_uv_kind, "t") && is.matrix(f$lambda_u)),
		sdy_state("normal directed, moving positions of rank 2", sdy_panel(n = 14, strength = 1.5), list(family = "normal", dynamic_uv = TRUE, R = 2),
			function(f) only(f, uv = TRUE) && f$R == 2L && dim(f$U)[2] == 2L),
		sdy_state("normal directed, moving intercept", d, list(family = "normal", dynamic_beta = "intercept"),
			function(f) only(f) && beta_on(f, "intercept") && !beta_on(f, "x_dyad")),
		sdy_state("normal directed, one selected coefficient", d, list(family = "normal", dynamic_beta = "x_dyad"),
			function(f) only(f) && beta_on(f, "x_dyad")),
		sdy_state("normal directed, dyadic block of kind rw1", d, list(family = "normal", dynamic_beta = "dyad", dynamic_beta_kind = "rw1"),
			function(f) only(f) && beta_on(f, "x_dyad") && is.array(f$BETA) && length(dim(f$BETA)) == 3L),
		sdy_state("normal directed, dyadic block of kind rw2", d, list(family = "normal", dynamic_beta = "dyad", dynamic_beta_kind = "rw2"),
			function(f) only(f) && beta_on(f, "x_dyad")),
		sdy_state("normal directed, row block with node covariates", dn, list(family = "normal", dynamic_beta = "row"),
			function(f) only(f) && beta_on(f, "w_row") && !beta_on(f, "x_dyad")),
		sdy_state("normal directed, column block with node covariates", dn, list(family = "normal", dynamic_beta = "col"),
			function(f) only(f) && beta_on(f, "w_col")),
		sdy_state("normal directed, moving effects, positions and coefficients", d,
			list(family = "normal", dynamic_ab = TRUE, dynamic_uv = TRUE, dynamic_beta = "dyad", R = 1),
			function(f) only(f, ab = TRUE, uv = TRUE) && beta_on(f, "x_dyad")),
		# binary, directed
		sdy_state("binary directed, moving effects, working persistence", db, list(family = "binary", dynamic_ab = TRUE),
			function(f) only(f, ab = TRUE) && !isTRUE(f$eb$ab_dynamics$estimated) && !is.null(f$rho_ab)),
		sdy_state("binary directed, moving effects, estimated persistence", d_ab_est, list(family = "binary", dynamic_ab = TRUE),
			function(f) only(f, ab = TRUE) && isTRUE(f$eb$ab_dynamics$estimated) && !is.null(f$rho_ab)),
		sdy_state("binary directed, moving effects with a static factor", db, list(family = "binary", dynamic_ab = TRUE, R = 1),
			function(f) only(f, ab = TRUE) && f$R == 1L && is.matrix(f$U)),
		sdy_state("binary directed, moving positions, weak product", db, list(family = "binary", dynamic_uv = TRUE, R = 1),
			function(f) only(f, uv = TRUE) && sdy_weak(f)),
		sdy_state("binary directed, moving positions, product reported, estimated persistence", sdy_panel(family = "binary", strength = 4),
			list(family = "binary", dynamic_uv = TRUE, R = 1),
			function(f) only(f, uv = TRUE) && !sdy_weak(f) && isTRUE(f$eb$uv_dynamics$estimated) && !is.null(f$rho_uv)),
		sdy_state("binary directed, moving positions of the t kind", db, list(family = "binary", dynamic_uv = TRUE, dynamic_uv_kind = "t", R = 1),
			function(f) only(f, uv = TRUE) && identical(f$dynamic_uv_kind, "t")),
		sdy_state("binary directed, static factors, withheld intercept fitted as a path", sdy_icpt_panel(),
			list(family = "binary", dynamic_beta = "dyad", R = 1),
			function(f) is.list(f$eb$intercept_path) && is.null(f$eb$intercept_withheld) && beta_on(f, "intercept")),
		sdy_state("binary directed, extreme density", d_sparse, list(family = "binary", dynamic_ab = TRUE),
			function(f) only(f, ab = TRUE), conditions = sdy_cond$density),
		sdy_state("binary directed, no dyadic correlation", db, list(family = "binary", dynamic_ab = TRUE, dcor = FALSE),
			function(f) only(f, ab = TRUE) && is.null(f$eb$pair)),
		sdy_state("normal directed, periods 1 and 3 with no observed cell, moving positions", d_e2, list(dynamic_uv = TRUE, R = 1),
			function(f) only(f, uv = TRUE), conditions = sdy_cond$empty_period),
		sdy_state("binary two-mode, first period with no observed cell, moving effects", d_e1b,
			list(family = "binary", mode = "bipartite", dynamic_ab = TRUE), function(f) only(f, ab = TRUE),
			conditions = sdy_cond$empty_period),
		sdy_state("poisson directed, last period with no observed cell, moving effects", d_elp, list(family = "poisson", dynamic_ab = TRUE),
			function(f) only(f, ab = TRUE), conditions = sdy_cond$empty_period),
		sdy_state("binary directed, a period with no tie", d_empty, list(family = "binary", dynamic_ab = TRUE),
			function(f) only(f, ab = TRUE) && all(f$Y[, , 2] == 0, na.rm = TRUE)),
		# poisson, directed
		sdy_state("poisson directed, moving effects", dp, list(family = "poisson", dynamic_ab = TRUE),
			function(f) only(f, ab = TRUE) && identical(f$family, "poisson")),
		sdy_state("poisson directed, moving positions", sdy_panel(family = "poisson", strength = 1.5), list(family = "poisson", dynamic_uv = TRUE, R = 1),
			function(f) only(f, uv = TRUE)),
		sdy_state("poisson directed, moving dyadic coefficients", dp, list(family = "poisson", dynamic_beta = "dyad"),
			function(f) only(f) && beta_on(f, "x_dyad")),
		# two-mode
		sdy_state("normal two-mode, moving effects", dbi, list(family = "normal", dynamic_ab = TRUE, mode = "bipartite"),
			function(f) only(f, ab = TRUE) && identical(f$mode, "bipartite")),
		sdy_state("normal two-mode, moving positions", dbi, list(family = "normal", dynamic_uv = TRUE, R = 1, mode = "bipartite"),
			function(f) only(f, uv = TRUE) && identical(f$mode, "bipartite") && is.matrix(f$G)),
		sdy_state("normal two-mode, moving positions, row rank 1 and column rank 2", dbi,
			list(family = "normal", dynamic_uv = TRUE, R_row = 1, R_col = 2, mode = "bipartite"),
			function(f) only(f, uv = TRUE) && dim(f$U)[2] == 1L && dim(f$V)[2] == 1L && f$R_col == 1L, conditions = sdy_cond$ranks),
		sdy_state("normal two-mode, moving dyadic coefficients", dbi, list(family = "normal", dynamic_beta = "dyad", mode = "bipartite"),
			function(f) only(f) && beta_on(f, "x_dyad") && identical(f$mode, "bipartite")),
		sdy_state("binary two-mode, moving effects with a static factor", dbib, list(family = "binary", dynamic_ab = TRUE, R = 1, mode = "bipartite"),
			function(f) only(f, ab = TRUE) && f$R == 1L && identical(f$mode, "bipartite")),
		sdy_state("poisson two-mode, moving effects", dpb, list(family = "poisson", dynamic_ab = TRUE, mode = "bipartite"),
			function(f) only(f, ab = TRUE) && identical(f$mode, "bipartite")),
		sdy_state("normal square two-mode, moving effects", d_sq, list(family = "normal", dynamic_ab = TRUE, mode = "bipartite"),
			function(f) only(f, ab = TRUE) && identical(f$mode, "bipartite") && f$dims$n_row == f$dims$n_col),
		# undirected
		sdy_state("normal undirected, moving effects", ds, list(family = "normal", dynamic_ab = TRUE, symmetric = TRUE),
			function(f) only(f, ab = TRUE) && isTRUE(f$symmetric)),
		sdy_state("normal undirected, moving positions", ds, list(family = "normal", dynamic_uv = TRUE, R = 1, symmetric = TRUE),
			function(f) only(f, uv = TRUE) && isTRUE(f$symmetric)),
		sdy_state("normal undirected, moving positions of the t kind", ds, list(family = "normal", dynamic_uv = TRUE, dynamic_uv_kind = "t", R = 1, symmetric = TRUE),
			function(f) only(f, uv = TRUE) && isTRUE(f$symmetric) && identical(f$dynamic_uv_kind, "t")),
		sdy_state("binary undirected, moving effects", dsb, list(family = "binary", dynamic_ab = TRUE, symmetric = TRUE),
			function(f) only(f, ab = TRUE) && isTRUE(f$symmetric)),
		sdy_state("poisson undirected, moving dyadic coefficients", dsp, list(family = "poisson", dynamic_beta = "dyad", symmetric = TRUE),
			function(f) only(f) && isTRUE(f$symmetric) && beta_on(f, "x_dyad")),
		# data shapes (normal directed, moving effects unless named)
		# a two-mode panel whose last three row actors leave after the first period: every output is cut to
		# each period's actors
		sdy_state("two-mode, row actors leave", (function(p) { for (t in 2:3) { p$Y[[t]] = p$Y[[t]][1:9, , drop = FALSE]; p$X[[t]] = p$X[[t]][1:9, , , drop = FALSE] }; p })(dbib),
			list(family = "binary", dynamic_ab = TRUE, mode = "bipartite"),
			function(f) isTRUE(f$changing_composition) && identical(dim(stats::fitted(f)[[2]]), c(9L, 9L))),
		sdy_state("actors enter and leave", sdy_changing(d), list(family = "normal", dynamic_ab = TRUE),
			function(f) only(f, ab = TRUE) && isTRUE(f$changing_composition)),
		sdy_state("actors enter and leave, moving positions", sdy_changing(d), list(family = "normal", dynamic_uv = TRUE, R = 1),
			function(f) only(f, uv = TRUE) && isTRUE(f$changing_composition)),
		sdy_state("an actor present in one period only", d_one, list(family = "normal", dynamic_ab = TRUE),
			function(f) isTRUE(f$changing_composition) && sum(f$actor_presence["a01", ]) == 1),
		sdy_state("an actor with no observed cell", d_nocell, list(family = "normal", dynamic_ab = TRUE),
			function(f) identical(f$dropped_actors, "a05") && !"a05" %in% f$row_names, conditions = sdy_cond$dropped, ref_drop = "a05"),
		sdy_state("an actor with no observed cell, moving positions", d_nocell, list(family = "normal", dynamic_uv = TRUE, R = 1),
			function(f) identical(f$dropped_actors, "a05") && sdy_moving_uv(f), conditions = sdy_cond$dropped, ref_drop = "a05"),
		sdy_state("an actor whose row is empty", d_row, list(family = "normal", dynamic_ab = TRUE),
			function(f) "a05" %in% f$row_names && all(is.na(f$Y["a05", , ])), conditions = sdy_cond$one_side),
		sdy_state("an actor whose column is empty", d_col, list(family = "normal", dynamic_ab = TRUE),
			function(f) "a05" %in% f$col_names && all(is.na(f$Y[, "a05", ])), conditions = sdy_cond$one_side),
		sdy_state("cells missing at random", d_mar, list(family = "normal", dynamic_ab = TRUE),
			function(f) sum(is.na(f$Y)) > 3 * 12),
		sdy_state("a missing covariate cell", d_xna, list(family = "normal", dynamic_ab = TRUE),
			function(f) is.na(f$Y["a03", "a04", 2]), conditions = sdy_cond$cov_na, na_cells = rbind(c("a03", "a04", "y2"))),
		sdy_state("no dimnames", d_noname, list(family = "normal", dynamic_ab = TRUE),
			function(f) only(f, ab = TRUE) && length(f$row_names) == 12L),
		sdy_state("Y given as an array", d_arr, list(family = "normal", dynamic_ab = TRUE),
			function(f) only(f, ab = TRUE)),
		sdy_state("no covariates", list(Y = d$Y), list(family = "normal", dynamic_ab = TRUE),
			function(f) only(f, ab = TRUE) && identical(rownames(f$coef_path), "intercept")),
		sdy_state("node covariates only", list(Y = d$Y, Xr = dn$Xr, Xc = dn$Xc), list(family = "normal", dynamic_ab = TRUE),
			function(f) only(f, ab = TRUE) && sdy_pd(f) == 0L && all(c("w_row", "w_col") %in% names(f$coefficients))),
		sdy_state("two periods", sdy_panel(Tt = 2), list(family = "normal", dynamic_ab = TRUE),
			function(f) f$n_time == 2L),
		sdy_state("sender effects switched off", d, list(family = "normal", dynamic_ab = TRUE, rvar = FALSE),
			function(f) only(f, ab = TRUE) && isFALSE(f$eb$effects[[1]])),
		sdy_state("every margin of effects switched off", d, list(family = "normal", dynamic_ab = TRUE, rvar = FALSE, cvar = FALSE),
			function(f) only(f) && beta_on(f, "intercept")),
		sdy_state("time_index given", d, list(family = "normal", dynamic_ab = TRUE, time_index = c(2, 4, 6)),
			function(f) only(f, ab = TRUE), conditions = sdy_cond$time_index),
		sdy_state("stability restarts attached", d, list(family = "normal", dynamic_ab = TRUE, als_stability = "quick"),
			function(f) !is.null(f$stability)),
		# fits returned with a warning
		sdy_state("not converged, moving effects", d, list(family = "normal", dynamic_ab = TRUE, als_max_iter = 2),
			function(f) !isTRUE(f$converged) && is.list(f$eb$unsettled), conditions = sdy_cond$unsettled),
		sdy_state("not converged, moving positions", d, list(family = "normal", dynamic_uv = TRUE, R = 1, als_max_iter = 3),
			function(f) !isTRUE(f$converged) && is.list(f$eb$unsettled) && sdy_moving_uv(f), conditions = sdy_cond$unsettled),
		# states the brief names whose guard no panel found here has made TRUE (reported in RESULTS.md)
		# no fit withholds its product any more (fit$eb$product_withheld is never set; a weak product is
		# reported as fit$eb$product_weak, the states above), so there is no "product withheld" state.
		# a rank retires when the position-scale search ends at its lower edge, which the default
		# inverse-gamma prior of the scale keeps it from: a prior with almost no scale reaches it
		sdy_state("retired to a lower rank", sdy_panel(strength = 0, seed = 3),
			list(family = "normal", dynamic_uv = TRUE, R = 2, prior = list(sigma_uv_scale = 1e-8, sigma_uv_shape = 0.5)),
			function(f) is.list(f$eb$retirement) && f$R < f$R_requested, conditions = sdy_cond$retired)
	)
}

# checks

sdy_off = function(m) row(m) != col(m)
sdy_tol = 1e-8
# expected names of a fit's actors and periods: the data's when named, the fit's own otherwise
sdy_rows = function(st, fit) if (isTRUE(st$props$ref$named)) st$props$ref$rows else fit$row_names
sdy_cols = function(st, fit) if (isTRUE(st$props$ref$named)) st$props$ref$cols else fit$col_names
sdy_times = function(st, fit) if (!is.null(st$props$ref$times)) st$props$ref$times else fit$time_names
sdy_square = function(st) st$props$mode == "unipartite"
# the observed cells of the data (the reference array)
sdy_obs = function(st) !is.na(st$props$ref$y)

# a list of one matrix per period with the periods, names and missing pattern of the data;
# na = "diag" (predictions: NA on the diagonal of a one-mode network only) or "data"
sdy_cells = function(v, fit, st, na = c("diag", "data"), range = NULL) {
	na = match.arg(na)
	rows = sdy_rows(st, fit); cols = sdy_cols(st, fit); tn = sdy_times(st, fit)
	nr = length(fit$row_names); nc = length(fit$col_names)
	# a panel whose actors enter and leave is reported on each period's own actors
	pr = fit$row_presence %||% fit$actor_presence; pc = fit$col_presence %||% fit$actor_presence
	cut = isTRUE(fit$changing_composition) && is.matrix(pr) && is.matrix(pc)
	one = function(m, t) {
		ri = if (cut) rows %in% rownames(pr)[pr[, t]] else rep(TRUE, nr)
		ci = if (cut) cols %in% rownames(pc)[pc[, t]] else rep(TRUE, nc)
		if (!is.matrix(m) || !identical(dim(m), c(sum(ri), sum(ci)))) return(FALSE)
		if (!identical(dimnames(m), list(rows[ri], cols[ci]))) return(FALSE)
		want = if (na == "diag") { w = matrix(FALSE, nr, nc); if (sdy_square(st)) diag(w) = TRUE; w } else !sdy_obs(st)[, , t]
		identical(unname(is.na(m)), unname(want[ri, ci, drop = FALSE]))
	}
	rng = function(m) {
		x = m[!is.na(m)]
		if (is.null(range)) return(all(is.finite(x)))
		switch(range, prob = all(x >= 0 & x <= 1), count = all(is.finite(x) & x >= 0), all(is.finite(x)))
	}
	stt_need(
		"a list over the periods, named by them" = is.list(v) && identical(names(v), tn),
		"each period has the shape, dimnames and missing pattern of the data" = all(vapply(seq_along(v), function(t) one(v[[t]], t), TRUE)),
		"values in range" = all(vapply(v, rng, TRUE))
	)
}
# actors of period t, in the fit's order: the data's own when its periods are named lists
sdy_period_names = function(st, fit, t) {
	y = st$props$Y
	yt = if (is.list(y)) y[[t]] else y[, , t]
	rows = sdy_rows(st, fit); cols = sdy_cols(st, fit)
	if (!is.null(rownames(yt))) rows = rows[rows %in% rownames(yt)]
	if (!is.null(colnames(yt))) cols = cols[cols %in% colnames(yt)]
	list(rows, cols)
}
# a replicate of period t: the period's actors, finite cells, NA only on a one-mode diagonal
sdy_period_cells = function(m, st, fit, t) {
	dn = sdy_period_names(st, fit, t)
	if (!is.matrix(m) || !identical(dimnames(m), dn)) return(FALSE)
	want = matrix(FALSE, nrow(m), ncol(m)); if (sdy_square(st)) diag(want) = TRUE
	identical(unname(is.na(m)), want)
}
# observed cells off a one-mode diagonal (a cell with a missing covariate is missing in the reference),
# an undirected pair once
sdy_nobs = function(st, fit) {
	o = sdy_obs(st)
	sum(vapply(seq_len(dim(o)[3]), function(t) {
		ok = o[, , t]
		if (sdy_square(st)) diag(ok) = FALSE
		if (isTRUE(fit$symmetric)) ok = (ok | t(ok)) & upper.tri(ok)
		sum(ok)
	}, 0L))
}
sdy_range = function(fit) switch(fit$family, binary = "prob", poisson = "count", "finite")
sdy_minus = function(st, fv) lapply(seq_along(fv), function(t) {
	y = st$props$ref$y[, , t]; f = fv[[t]]
	# an output on a period's own actors takes the data of those actors
	if (!identical(dim(f), dim(y)) && !is.null(rownames(f))) y = y[rownames(f), colnames(f), drop = FALSE]
	y - f
})
# each period of a panel whose actors enter and leave on its own actors, as the fit reports it
sdy_cut = function(x, fit) lame:::.ae_period_cut(x, fit)

# names of the coefficients, in order
sdy_coef_names = function(fit) names(fit$coefficients)
# what vcov(), confint() and tidy() report: every coefficient in every period (name[period], periods
# outer) when coef() is a coefficient by period matrix, as on the sampler, else the coefficients; with
# their estimates and the standard errors of the summary tables
sdy_report_est = function(fit) {
	cf = coef(fit)
	if (!is.matrix(cf)) return(fit$coefficients)
	stats::setNames(as.vector(cf), as.vector(outer(rownames(cf), colnames(cf), function(a, b) paste0(a, "[", b, "]"))))
}
sdy_report_names = function(fit) names(sdy_report_est(fit))
sdy_report_se = function(fit) {
	cf = coef(fit)
	if (!is.matrix(cf)) return(fit$eb$se)
	stats::setNames(as.vector(fit$eb$se_path[rownames(cf), colnames(cf), drop = FALSE]), sdy_report_names(fit))
}
# the numbers printed in a text
sdy_numbers = function(txt) as.numeric(unlist(regmatches(txt, gregexpr("-?[0-9]+\\.?[0-9]*(e[-+]?[0-9]+)?", txt))))
# every finite value, rounded to `digits`, is printed
sdy_shows = function(txt, values, digits = 4) {
	x = round(as.numeric(values[is.finite(values)]), digits)
	nums = sdy_numbers(txt)
	all(vapply(x, function(z) any(abs(nums - z) < 0.6 * 10^-digits), TRUE))
}

# the predictor from its reported parts: intercept and dyadic covariates times their coefficients in
# each period, plus the sender and receiver effects of the period, plus the latent product of the
# period; exact (by .lde_as_fit()) for fits whose coefficients are all dyadic or the intercept
sdy_parts = function(fit) {
	lapply(seq_len(fit$n_time), function(t) {
		cp = stats::setNames(fit$coef_path[, t], rownames(fit$coef_path))
		xb = matrix(cp[["intercept"]], fit$dims$n_row, fit$dims$n_col)
		for (k in seq_len(sdy_pd(fit))) xb = xb + cp[[k + 1L]] * fit$X[, , k, t]
		o = if (length(dim(fit$UVPM)) == 3L) fit$UVPM[, , t] else if (is.matrix(fit$UVPM)) fit$UVPM else 0
		xb + outer(fit$a_dynamic[, t], fit$b_dynamic[, t], "+") + o
	})
}
sdy_parts_exact = function(fit) !is.null(fit$coef_path) && "intercept" %in% rownames(fit$coef_path) &&
	nrow(fit$coef_path) == 1L + sdy_pd(fit) && all(is.finite(fit$coef_path))
# number of dyadic covariates of a fit
sdy_pd = function(fit) if (is.null(fit$X) || length(dim(fit$X)) < 3L) 0L else dim(fit$X)[3]

# the latent product of each period from positions (for alignment checks)
sdy_product = function(U, V, G = NULL, L = NULL, symmetric = FALSE) {
	Tt = if (length(dim(U)) == 3L) dim(U)[3] else 1L
	lapply(seq_len(Tt), function(t) {
		u = if (length(dim(U)) == 3L) matrix(U[, , t], dim(U)[1]) else U
		v = if (length(dim(V)) == 3L) matrix(V[, , t], dim(V)[1]) else V
		if (!is.null(G)) u %*% G %*% t(v) else if (symmetric && !is.null(L)) u %*% diag(L, length(L)) %*% t(u) else u %*% t(v)
	})
}

# methods

stt_methods_dynamic_als = function() {
	dyn = function(st) identical(st$props$kind, "dynamic")
	lat = function(st) dyn(st) && st$props$R > 0 || !is.null(st$props$args$R_row)
	mov_uv = function(st) dyn(st) && isTRUE(st$props$args$dynamic_uv)
	mov_ab = function(st) dyn(st) && isTRUE(st$props$args$dynamic_ab)
	cov = function(st) dyn(st) && st$props$p_dyad > 0
	vc_names = function(fit) rownames(stats::vcov(fit))
	list(
		# S3 methods of lame_dynamic_als, lame_als and ame_als
		stt_method("$ exact", function(fit, st) list(f = stt_exact_dollar(fit), s = stt_exact_dollar(stt_summary_or_null(fit))),
			check = function(v, fit, st) c(stt_exact_dollar_check(v$f, fit, st), stt_exact_dollar_check(v$s, fit, st))),
		stt_method("print", function(fit, st) utils::capture.output(print(fit)), applies = dyn,
			check = function(v, fit, st) stt_need(
				"prints" = length(v) > 3,
				"shows the coefficients coef() returns" = sdy_shows(v, coef(fit)))),
		stt_method("summary printed", function(fit, st) { s = summary(fit); list(s = s, txt = utils::capture.output(print(s))) }, applies = dyn,
			check = function(v, fit, st) {
				tab = v$s$coefficients; V = stats::vcov(fit)
				# a fit with coefficient paths: vcov() and confint() are those of the path table
				ptab = if (is.matrix(coef(fit))) v$s$coef_path else tab
				stt_need(
					"one row per coefficient, in the order of coef()" = identical(rownames(tab), sdy_coef_names(fit)),
					"estimates are the coefficients" = stt_gap(tab[, 1], fit$coefficients) < sdy_tol,
					"standard errors are those of vcov()" = stt_gap(ptab[rownames(V), "Std.Error"], sqrt(diag(V))) < 1e-10,
					"intervals ordered" = all(tab[, "CI 2.5%"] <= tab[, "CI 97.5%"], na.rm = TRUE),
					"intervals are those of confint()" = stt_gap(unname(ptab[rownames(V), c("CI 2.5%", "CI 97.5%")]), unname(stats::confint(fit)[rownames(V), ])) < 1e-10,
					"coefficient paths have finite errors" = is.null(v$s$coef_path) || all(is.finite(v$s$coef_path[, "Std.Error"]) & v$s$coef_path[, "Std.Error"] >= 0),
					"variance table errors finite and not negative" = is.null(v$s$vc_table) || all(v$s$vc_table[, "Std.Error"] >= 0, na.rm = TRUE),
					"shows the numbers coef() returns" = sdy_shows(v$txt, coef(fit)))
			}),
		stt_method("coef", function(fit, st) coef(fit), applies = dyn,
			check = function(v, fit, st) if (isTRUE(fit$dynamic_beta)) stt_need(
				"coefficient by period, named" = is.matrix(v) && identical(rownames(v), sdy_coef_names(fit)) && identical(colnames(v), sdy_times(st, fit)),
				"finite" = all(is.finite(v))) else stt_need(
				"named as the coefficients" = identical(names(v), sdy_coef_names(fit)),
				"finite" = all(is.finite(v)))),
		stt_method("vcov", function(fit, st) stats::vcov(fit), applies = dyn,
			check = function(v, fit, st) stt_need(
				"one row and column per coefficient (and period), in order" = identical(rownames(v), sdy_report_names(fit)) && identical(colnames(v), rownames(v)),
				"symmetric" = max(abs(v - t(v))) <= 1e-10 * max(1, abs(v)),
				"variances finite and not negative" = all(is.finite(diag(v)) & diag(v) >= 0),
				"diagonal is the square of the reported errors" = stt_gap(diag(v), sdy_report_se(fit)[rownames(v)]^2) < 1e-10)),
		stt_method("confint", function(fit, st) stats::confint(fit), applies = dyn,
			check = function(v, fit, st) {
				se = sqrt(diag(stats::vcov(fit)))
				stt_need(
					"one row per coefficient (and period), in order" = identical(rownames(v), sdy_report_names(fit)),
					"two ordered ends" = ncol(v) == 2L && all(v[, 1] <= v[, 2]),
					"Wald interval about the coefficient" = stt_gap((v[, 1] + v[, 2]) / 2, sdy_report_est(fit)[rownames(v)]) < 1e-8 &&
						stt_gap((v[, 2] - v[, 1]) / 2, stats::qnorm(0.975) * se[rownames(v)]) < 1e-8)
			}),
		stt_method("confint parm and level", function(fit, st) stats::confint(fit, parm = 2, level = 0.9),
			applies = function(st) dyn(st) && (st$props$p_dyad > 0 || !is.null(st$props$data$Xr)),
			check = function(v, fit, st) {
				full = stats::confint(fit)
				stt_need(
					"the coefficient asked for" = identical(rownames(v), rownames(full)[2]),
					"narrower than the 95% interval" = v[1, 1] >= full[2, 1] && v[1, 2] <= full[2, 2])
			}),
		stt_method("fitted", function(fit, st) stats::fitted(fit), applies = dyn,
			check = function(v, fit, st) sdy_cells(v, fit, st, "diag", sdy_range(fit))),
		# plug_in as on the static route (?fitted.ame_als): a count's default is the plug-in mean, and
		# plug_in = FALSE integrates the predictor's variance, exp(m + (v + ve) / 2)
		stt_method("fitted plug_in FALSE", function(fit, st) stats::fitted(fit, plug_in = FALSE), applies = dyn,
			check = function(v, fit, st) {
				plug = stats::fitted(fit, plug_in = TRUE)
				up = function(a, b) all(unlist(a) >= unlist(b) - 1e-10, na.rm = TRUE) && any(unlist(a) > unlist(b) + 1e-10, na.rm = TRUE)
				c(sdy_cells(v, fit, st, "diag", sdy_range(fit)),
					stt_need("a count fit's default is the plug-in mean" = !identical(fit$family, "poisson") || stt_gap(stats::fitted(fit), plug) < 1e-12,
						"a count fit's predictive mean lies above its plug-in mean" = !identical(fit$family, "poisson") || up(v, plug),
						"predict(plug_in = FALSE) gives it" = stt_gap(stats::predict(fit, plug_in = FALSE), v) < 1e-10))
			}),
		# replicates average the fitted values (five standard errors): a binary replicate is drawn with the
		# fitted (predictive) probabilities, the others at the estimates, which their fitted values are
		stt_method("simulate averages fitted()", function(fit, st) stats::simulate(fit, nsim = 100, seed = 2), applies = dyn,
			check = function(v, fit, st) {
				f = stats::fitted(fit)
				per = vapply(v$Y, function(r) mean(unlist(lapply(seq_along(r), function(t) r[[t]] - f[[t]][rownames(r[[t]]), colnames(r[[t]])])), na.rm = TRUE), 0)
				stt_need("mean replicate minus fitted within five standard errors of zero" = abs(mean(per)) <= 5 * stats::sd(per) / sqrt(length(per)) + 1e-8)
			}),
		stt_method("fitted plug_in", function(fit, st) stats::fitted(fit, plug_in = TRUE), applies = dyn,
			check = function(v, fit, st) {
				ez = fit$EZ
				want = switch(fit$family, normal = ez, binary = lapply(ez, stats::pnorm),
					poisson = lapply(ez, function(e) exp(e + fit$VC[["ve"]] / 2)))
				c(sdy_cells(v, fit, st, "diag", sdy_range(fit)),
					stt_need("the link applied to the fitted predictor" = stt_gap(v, sdy_cut(want, fit)) < 1e-8))
			}),
		stt_method("residuals", function(fit, st) stats::residuals(fit), applies = dyn,
			check = function(v, fit, st) c(sdy_cells(v, fit, st, "data"),
				stt_need("the data minus fitted()" = stt_gap(v, sdy_minus(st, stats::fitted(fit))) < 1e-8))),
		stt_method("residuals plug_in", function(fit, st) stats::residuals(fit, plug_in = TRUE), applies = dyn,
			check = function(v, fit, st) c(sdy_cells(v, fit, st, "data"),
				stt_need("the data minus fitted(plug_in = TRUE)" = stt_gap(v, sdy_minus(st, stats::fitted(fit, plug_in = TRUE))) < 1e-8))),
		stt_method("residuals working", function(fit, st) stats::residuals(fit, type = "working"), applies = dyn,
			check = function(v, fit, st) c(sdy_cells(v, fit, st, "data"),
				stt_need("equal to the response residuals for a normal fit" = !identical(fit$family, "normal") ||
					stt_gap(v, stats::residuals(fit)) < 1e-8))),
		stt_method("predict response", function(fit, st) stats::predict(fit), applies = dyn,
			check = function(v, fit, st) c(sdy_cells(v, fit, st, "diag", sdy_range(fit)),
				stt_need("equal to fitted()" = stt_gap(v, stats::fitted(fit)) < 1e-10))),
		stt_method("predict link", function(fit, st) stats::predict(fit, type = "link"), applies = dyn,
			check = function(v, fit, st) c(sdy_cells(v, fit, st, "diag"),
				stt_need("equal to the stored linear predictor" = stt_gap(v, sdy_cut(fit$EZ, fit)) < 1e-10,
					"equal to the sum of its reported parts" = !sdy_parts_exact(fit) || stt_gap(lapply(seq_along(v), function(t) v[[t]][sdy_off(v[[t]]) | !sdy_square(st)]),
						lapply(sdy_cut(sdy_parts(fit), fit), function(m) m[sdy_off(m) | !sdy_square(st)])) < 1e-8))),
		stt_method("predict plug_in", function(fit, st) stats::predict(fit, plug_in = TRUE), applies = dyn,
			check = function(v, fit, st) stt_need("equal to fitted(plug_in = TRUE)" = stt_gap(v, stats::fitted(fit, plug_in = TRUE)) < 1e-10)),
		stt_method("predict newdata", function(fit, st) stats::predict(fit, newdata = fit$X), applies = cov,
			check = function(v, fit, st) c(sdy_cells(v, fit, st, "diag", sdy_range(fit)),
				stt_need("the fitted design gives predict()" = stt_gap(v, stats::predict(fit)) < 1e-8))),
		# newdata with the actors in another order is placed by name (s34fd21f8)
		stt_method("predict newdata, actors in another order", function(fit, st) {
			X = fit$X
			stats::predict(fit, newdata = X[rev(seq_len(dim(X)[1])), rev(seq_len(dim(X)[2])), , , drop = FALSE], type = "link")
		}, applies = cov,
			check = function(v, fit, st) stt_need("the predictor of predict()" = stt_gap(v, stats::predict(fit, type = "link")) < 1e-8)),
		# the data's covariates as given, without actor names: placed on the data's actor grid (R14)
		stt_method("predict newdata, the data's covariates unnamed", function(fit, st) {
			X = lapply(st$props$data$X, function(x) { dn = dimnames(x); dn[1:2] = list(NULL); dimnames(x) = dn; x })
			stats::predict(fit, newdata = X, type = "link")
		}, applies = function(st) cov(st) && !anyNA(unlist(st$props$data$X)),
			check = function(v, fit, st) stt_need("the predictor of predict()" = stt_gap(v, stats::predict(fit, type = "link")) < 1e-8)),
		# a list named by the fit's periods, in another order: placed by period name (R14)
		stt_method("predict newdata, periods in another order", function(fit, st) stats::predict(fit, newdata = rev(st$props$data$X), type = "link"),
			applies = function(st) cov(st) && length(unique(names(st$props$data$X))) > 1 && !anyNA(unlist(st$props$data$X)),
			check = function(v, fit, st) stt_need("the predictor of predict()" = stt_gap(v, stats::predict(fit, type = "link")) < 1e-8)),
		# a warm refit on the data given as a list of periods is the refit on the fit's own data (R12)
		stt_method("update Y_new, the data as a list of periods", function(fit, st) list(v = stats::update(fit, Y_new = st$props$Y),
			r = (function() {
				# the user's frame: the names of the saved call (as in "update cold")
				Y = st$props$Y; Xd = st$props$data$X; Xr = st$props$data$Xr; Xc = st$props$data$Xc
				eval(stats::update(fit, Y_new = st$props$Y, evaluate = FALSE))
			})()),
			applies = function(st) dyn(st) && is.list(st$props$Y), conditions = unlist(sdy_cond),
			check = function(v, fit, st) stt_need("the evaluation of the call update() returns" = stt_gap(v$v$EZ, v$r$EZ) < 1e-10)),
		stt_method("predict newdata link", function(fit, st) stats::predict(fit, newdata = fit$X + 1, type = "link"), applies = cov,
			check = function(v, fit, st) {
				base = stats::predict(fit, type = "link")
				k = rownames(fit$coef_path)[2]
				stt_need("a unit shift of the covariate adds its coefficient of the period" = stt_gap(
					lapply(seq_along(v), function(t) (v[[t]] - base[[t]])[sdy_off(v[[t]]) | !sdy_square(st)]),
					lapply(seq_along(v), function(t) rep(fit$coef_path[k, t], sum(sdy_off(v[[t]]) | !sdy_square(st))))) < 1e-8)
			}),
		stt_method("predict horizon", function(fit, st) stats::predict(fit, h = 1), applies = dyn),
		stt_method("simulate", function(fit, st) list(a = stats::simulate(fit, nsim = 2, seed = 1), b = stats::simulate(fit, nsim = 2, seed = 1)), applies = dyn,
			check = function(v, fit, st) {
				sup = function(m) { x = m[!is.na(m)]; switch(fit$family, binary = all(x %in% c(0, 1)), poisson = all(x >= 0 & x == round(x)), all(is.finite(x))) }
				# replicates are complete networks on the actors of each period (D-a, the lame table's rule):
				# cells missing in the data are simulated too, NA only on a one-mode diagonal
				one = function(r) is.list(r) && identical(names(r), sdy_times(st, fit)) &&
					all(vapply(seq_along(r), function(t) sdy_period_cells(r[[t]], st, fit, t), TRUE)) && all(vapply(r, sup, TRUE))
				stt_need(
					"of class ame.sim" = inherits(v$a, "ame.sim"),
					"one seed twice gives identical networks" = identical(v$a$Y, v$b$Y),
					"nsim replicates" = length(v$a$Y) == 2L,
					"each replicate is a complete network with the periods, shape, names and support of the data" = all(vapply(v$a$Y, one, TRUE)))
			}),
		stt_method("simulate posterior", function(fit, st) list(p = stats::simulate(fit, nsim = 2, seed = 1, posterior = TRUE), e = stats::simulate(fit, nsim = 2, seed = 1)), applies = dyn,
			check = function(v, fit, st) stt_need(
				"says the replicates are at the estimates" = identical(v$p$method, "point estimate"),
				"the replicates at the estimates, the noise of posterior = FALSE" = identical(v$p$Y, v$e$Y))),
		stt_method("tidy", function(fit, st) tidy(fit), applies = dyn,
			check = function(v, fit, st) {
				V = stats::vcov(fit); ci = stats::confint(fit)
				# a fit with coefficient paths: one row per coefficient and period, as on the sampler
				key = if ("period" %in% names(v)) paste0(v$term, "[", v$period, "]") else v$term
				stt_need(
					"one row per coefficient (and period), in order" = identical(key, sdy_report_names(fit)),
					"estimates are the coefficients" = stt_gap(v$estimate, sdy_report_est(fit)) < sdy_tol,
					"errors are those of vcov()" = stt_gap(v$std.error, sqrt(diag(V))[key]) < 1e-10,
					"intervals are those of confint()" = stt_gap(cbind(v$conf.low, v$conf.high), ci[key, ]) < 1e-8)
			}),
		stt_method("tidy conf.level", function(fit, st) tidy(fit, conf.level = 0.9), applies = dyn,
			check = function(v, fit, st) stt_need("intervals are those of confint(level = 0.9)" =
				stt_gap(cbind(v$conf.low, v$conf.high), stats::confint(fit, level = 0.9)[if ("period" %in% names(v)) paste0(v$term, "[", v$period, "]") else v$term, ]) < 1e-8)),
		stt_method("glance", function(fit, st) glance(fit), applies = dyn,
			check = function(v, fit, st) stt_need(
				"one row" = nrow(v) == 1L,
				"nobs is nobs()" = identical(v$nobs, as.integer(stats::nobs(fit))),
				"periods of the data" = identical(v$n_periods, length(sdy_times(st, fit))),
				"rank and family of the fit" = identical(v$R, as.integer(fit$R)) && identical(v$family, fit$family))),
		stt_method("autoplot", function(fit, st) stt_render(ggplot2::autoplot(fit)), applies = dyn),
		# uv_plot() and ab_plot() of the fit (?autoplot.ame_als), with their messages
		stt_method("autoplot uv", function(fit, st) stt_render(ggplot2::autoplot(fit, which = "uv")), applies = dyn, conditions = sdy_cond$uv_period),
		stt_method("autoplot ab", function(fit, st) stt_render(ggplot2::autoplot(fit, which = "ab")), applies = dyn, conditions = sdy_cond$ab_shown),
		stt_method("plot", function(fit, st) stt_pages(function() plot(fit)), stt_draws, applies = dyn),
		# plot(which =) of every panel, as the panel's own function; another argument refused with its class (R52)
		stt_method("plot, which = every panel", function(fit, st) stt_plot_panels(fit, list(convergence = function(f) plot(f), gof = function(f) gof_plot(f),
				effects = function(f) stt_effect_figures(f), positions = function(f) uv_plot(f)),
				lacks = c(convergence = !length(fit$dev_history), effects = !lame:::.fit_has_additive(fit), positions = !lame:::.fit_has_positions(fit))), applies = dyn,
			conditions = c(sdy_cond$uv_period, sdy_cond$ab_shown),
			check = function(v, fit, st) stt_need("each panel as its own function" = !length(v))),
		stt_method("plot, another argument", function(fit, st) stt_plot_other_argument(fit), applies = dyn,
			check = function(v, fit, st) stt_need("refused with class lame_plot_argument" = "lame_plot_argument" %in% v)),
		# a fit made inside a function, from the arguments it carries (R49): update() is not refused
		stt_method("update, fit made inside a function", function(fit, st) stt_in_function_update(fit), applies = dyn, conditions = unlist(sdy_cond),
			check = function(v, fit, st) stt_in_function_same(v, fit)),
		stt_method("nobs", function(fit, st) stats::nobs(fit), applies = dyn,
			check = function(v, fit, st) stt_need("the cells the likelihood uses: observed, off a one-mode diagonal, an undirected pair once" =
				identical(as.integer(v), sdy_nobs(st, fit)))),
		stt_method("logLik", function(fit, st) stats::logLik(fit), applies = dyn),
		stt_method("loo", function(fit, st) loo(fit), applies = dyn),
		stt_method("waic", function(fit, st) waic(fit), applies = dyn),
		stt_method("as_draws", function(fit, st) as_draws(fit), applies = dyn),
		stt_method("prior_summary", function(fit, st) utils::capture.output(prior_summary(fit)), applies = dyn,
			check = function(v, fit, st) stt_need("prints" = length(v) > 0)),
		stt_method("update", function(fit, st) stats::update(fit), applies = dyn, conditions = unlist(sdy_cond),
			check = function(v, fit, st) stt_need(
				"a dynamic fit of the same class" = identical(class(v), class(fit)),
				"the same coefficients and periods" = identical(dimnames(coef(v)), dimnames(coef(fit))) && identical(names(coef(v)), names(coef(fit))),
				"fitted to the same periods and actors" = identical(lapply(v$EZ, dimnames), lapply(fit$EZ, dimnames)))),
		stt_method("update cold", function(fit, st) {
			# a user's call evaluated where the data are local to a function
			Y = st$props$Y; Xd = st$props$data$X; Xr = st$props$data$Xr; Xc = st$props$data$Xc
			stats::update(fit, seed = 7)
		}, applies = dyn,
			check = function(v, fit, st) stt_need("a dynamic fit of the same class" = identical(class(v), class(fit)),
				"fitted to the same periods and actors" = identical(lapply(v$EZ, dimnames), lapply(fit$EZ, dimnames))),
			conditions = unlist(sdy_cond)),
		# the saved call names Y, which now holds other data: the refit is on the data the fit carries (R49, ?update.ame_als)
		stt_method("update, the data name holds other data", function(fit, st) {
			Y = if (is.list(st$props$Y)) lapply(st$props$Y, function(y) y + 1) else st$props$Y + 1
			Xd = st$props$data$X; Xr = st$props$data$Xr; Xc = st$props$data$Xc
			stats::update(fit, seed = 7)
		}, applies = dyn, conditions = unlist(sdy_cond),
			check = function(v, fit, st) stt_need("a dynamic fit of the same class" = identical(class(v), class(fit)),
				"fitted to the same periods and actors" = identical(lapply(v$EZ, dimnames), lapply(fit$EZ, dimnames)))),
		stt_method("latent_positions", function(fit, st) latent_positions(fit), applies = dyn, conditions = sdy_cond$lp_empty,
			check = function(v, fit, st) {
				cols = c("actor", "dimension", "time", "value", "posterior_sd", "type")
				if (fit$R == 0L && is.null(fit$U)) return(stt_need("a zero-row table with the columns" = nrow(v) == 0L && all(cols %in% names(v))))
				u = v[v$type == "U", ]
				stt_need(
					"the columns" = all(cols %in% names(v)),
					"one row per actor, dimension and period" = nrow(u) == length(fit$row_names) * dim(fit$U)[2] * (if (sdy_moving_uv(fit)) fit$n_time else 1L),
					"actors of the fit" = setequal(unique(u$actor), fit$row_names),
					"periods of the data" = !sdy_moving_uv(fit) || setequal(unique(u$time), sdy_times(st, fit)),
					"sds finite and not negative" = all(is.finite(v$posterior_sd) & v$posterior_sd >= 0))
			}),
		# moving positions are aligned when fitted: align is refused, as on a sampler fit (s3ada80cd)
		stt_method("latent_positions align", function(fit, st) tryCatch(latent_positions(fit, align = TRUE), lame_latent_align = function(e) e), applies = mov_uv,
			check = function(v, fit, st) stt_need("refused: moving positions are aligned when fitted (latent_positions help)" = inherits(v, "lame_latent_align"))),
		stt_method("ab_plot", function(fit, st) stt_render(ab_plot(fit)), applies = dyn),
		stt_method("ab_plot both", function(fit, st) stt_render(ab_plot(fit, effect = "both")), applies = function(st) dyn(st) && !st$props$symmetric),
		stt_method("ab_plot trajectory", function(fit, st) stt_render(ab_plot(fit, plot_type = "trajectory")), applies = mov_ab),
		stt_method("ab_plot faceted", function(fit, st) stt_render(ab_plot(fit, plot_type = "faceted")), applies = mov_ab),
		stt_method("ab_plot ribbon", function(fit, st) stt_render(ab_plot(fit, plot_type = "ribbon")), applies = mov_ab, conditions = sdy_cond$ab_shown),
		stt_method("ab_plot time_point", function(fit, st) stt_render(ab_plot(fit, time_point = 1)), applies = mov_ab),
		stt_method("ab_plot.ame_als", function(fit, st) stt_render(ab_plot.ame_als(fit)), applies = dyn),
		# exported functions that take a fit
		stt_method("als_start_vals", function(fit, st) als_start_vals(fit), applies = dyn,
			check = function(v, fit, st) stt_need(
				"a list" = is.list(v),
				"the persistence of moving effects at the record's value" = !isTRUE(fit$dynamic_ab) || identical(v$rho_ab, fit$eb$ab_dynamics$persistence),
				"the persistence of moving positions at the record's value" = !sdy_moving_uv(fit) || identical(v$rho_uv, fit$eb$uv_dynamics$persistence))),
		stt_method("als_start_vals sampler", function(fit, st) {
			sv = als_start_vals(fit)
			a = st$props$args; a$als_max_iter = NULL; a$als_stability = NULL
			# ?als_start_vals: the sampler takes the values at the fit's rank, R = fit$R (a retired rank is gone)
			if (!is.null(a$R)) a$R = as.integer(fit$R)
			Y = st$props$Y; d = st$props$data
			do.call(lame, c(list(Y, Xdyad = d$X, Xrow = d$Xr, Xcol = d$Xc, start_vals = sv, nscan = 20, burn = 0, odens = 1,
				chains = 1, gof = FALSE, verbose = FALSE, plot = FALSE), a))
		}, applies = dyn,
			check = function(v, fit, st) stt_need("a sampler fit" = inherits(v, "lame")),
			conditions = c(sdy_cond$dropped, sdy_cond$one_side, sdy_cond$cov_na, sdy_cond$sparse)),
		stt_method("gof", function(fit, st) gof(fit, nsim = 10, verbose = FALSE), applies = dyn,
			check = function(v, fit, st) stt_need(
				"observed row and nsim replicates" = is.matrix(v) && nrow(v) == 11L,
				"replicates of simulate(posterior = TRUE)" = identical(attr(v, "replication_method"), stats::simulate(fit, seed = 1, posterior = TRUE)$method))),
		stt_method("gof_plot", function(fit, st) stt_render(gof_plot(fit, nsim = 20, seed = 1)), applies = dyn),
		# replicates of simulate(posterior = TRUE) (?gof_temporal); a trend needs three periods
		stt_method("gof_temporal", function(fit, st) gof_temporal(fit, n_rep = 20, seed = 1), applies = dyn,
			check = function(v, fit, st) stt_need(
				"the statistic chosen" = is.character(v$stat) && length(v$stat) == 1L,
				"one slope per replicate" = length(v$slope_rep) == 20L && all(is.finite(v$slope_rep)),
				"a two-sided predictive value in [0, 1]" = is.finite(v$p_pp) && v$p_pp >= 0 && v$p_pp <= 1)),
		stt_method("uv_plot", function(fit, st) stt_render(uv_plot(fit)), applies = dyn, conditions = sdy_cond$uv_period),
		stt_method("uv_plot biplot", function(fit, st) stt_render(uv_plot(fit, layout = "biplot")), applies = lat, conditions = sdy_cond$uv_period),
		stt_method("uv_plot heatmap", function(fit, st) stt_render(uv_plot(fit, layout = "heatmap")), applies = lat),
		stt_method("uv_plot heatmap rows", function(fit, st) stt_render(uv_plot(fit, layout = "heatmap", nodes = "row")), applies = lat),
		stt_method("uv_plot time_point", function(fit, st) stt_render(uv_plot(fit, time_point = 1)), applies = mov_uv),
		stt_method("uv_plot average", function(fit, st) stt_render(uv_plot(fit, time_point = "average")), applies = mov_uv, conditions = sdy_cond$uv_period),
		stt_method("uv_plot trajectory", function(fit, st) stt_render(uv_plot(fit, plot_type = "trajectory")), applies = mov_uv),
		stt_method("uv_plot faceted", function(fit, st) stt_render(uv_plot(fit, plot_type = "faceted")), applies = mov_uv),
		stt_method("procrustes_align", function(fit, st) procrustes_align(fit), applies = dyn,
			# ?procrustes_align: static positions are returned unchanged with an informational message
			conditions = "static \\(single time point\\)\\. No alignment needed",
			check = function(v, fit, st) {
				G = if (identical(fit$mode, "bipartite")) fit$G
				stt_need(
					"positions of the fit's shape" = identical(dim(v$U), dim(fit$U)),
					"every period's product unchanged" = stt_gap(sdy_product(v$U, if (is.null(v$V)) v$U else v$V, G, fit$L, isTRUE(fit$symmetric)),
						sdy_product(fit$U, fit$V, G, fit$L, isTRUE(fit$symmetric))) < 1e-8)
			}),
		stt_method("procrustes_align return_fit", function(fit, st) procrustes_align(fit, return_fit = TRUE), applies = lat,
			conditions = "static \\(single time point\\)\\. No alignment needed",
			check = function(v, fit, st) stt_need(
				"a fit of the same class" = identical(class(v), class(fit)),
				"the same predictions" = stt_gap(stats::predict(v), stats::predict(fit)) < 1e-10)),
		stt_method("latent_similarity", function(fit, st) latent_similarity(fit, nodes = "row"), applies = lat,
			check = function(v, fit, st) stt_need(
				"symmetric with the row actors as names" = is.matrix(v) && isSymmetric(unname(v)) && identical(rownames(v), fit$row_names),
				"cosines" = all(abs(v) <= 1 + 1e-8, na.rm = TRUE))),
		stt_method("latent_similarity columns", function(fit, st) latent_similarity(fit, nodes = "col"), applies = function(st) lat(st) && !st$props$symmetric,
			check = function(v, fit, st) stt_need("symmetric with the column actors as names" = is.matrix(v) && identical(rownames(v), fit$col_names))),
		stt_method("latent_similarity time_point", function(fit, st) latent_similarity(fit, nodes = "row", time_point = 1), applies = mov_uv,
			check = function(v, fit, st) stt_need("a matrix" = is.matrix(v))),
		stt_method("trace_plot", function(fit, st) stt_render(trace_plot(fit)), applies = dyn),
		stt_method("lfo", function(fit, st) lfo(fit), applies = dyn),
		stt_method("forecast_pit", function(fit, st) forecast_pit(fit, y_future = st$props$ref$y[, , 1]), applies = dyn),
		stt_method("detect_change_point", function(fit, st) detect_change_point(fit, n_prior_sims = 50, seed = 1), applies = dyn),
		stt_method("evaluate_heldout", function(fit, st) {
			obs = sdy_cut(lapply(seq_len(dim(st$props$ref$y)[3]), function(t) st$props$ref$y[, , t]), fit)
			evaluate_heldout(obs, stats::fitted(fit), mask = lapply(obs, function(y) !is.na(y)), family = fit$family, fit = fit)
		}, applies = dyn,
			check = function(v, fit, st) stt_need(
				"one row" = is.data.frame(v) && nrow(v) == 1L,
				"scores finite" = all(vapply(v, function(x) !is.numeric(x) || all(is.finite(x)), TRUE)))),
		stt_method("reconstruct_EZ", function(fit, st) reconstruct_EZ(fit), applies = dyn,
			check = function(v, fit, st) stt_need("the stored linear predictor" = identical(v, fit$EZ))),
		stt_method("reconstruct_UVPM", function(fit, st) reconstruct_UVPM(fit), applies = dyn,
			check = function(v, fit, st) stt_need("the stored product" = identical(v, fit$UVPM))),
		stt_method("compact_ame", function(fit, st) compact_ame(fit), applies = dyn,
			check = function(v, fit, st) stt_need(
				"a fit of the same class" = identical(class(v), class(fit)),
				"the same predictions" = stt_gap(stats::predict(v), stats::predict(fit)) < 1e-10)),
		stt_method("ame_als_bootstrap", function(fit, st) ame_als_bootstrap(fit, R = 40, seed = 1, verbose = FALSE), applies = dyn),
		stt_method("ame_als_refit", function(fit, st) ame_als_refit(fit), applies = dyn, conditions = unlist(sdy_cond),
			check = function(v, fit, st) stt_need("a dynamic fit of the same class" = identical(class(v), class(fit)))),
		stt_method("snap_index_summary", function(fit, st) snap_index_summary(fit), applies = dyn),
		stt_method("snap_rank_summary", function(fit, st) snap_rank_summary(fit), applies = dyn),
		stt_method("snap_index_draws", function(fit, st) snap_index_draws(fit), applies = dyn),
		stt_method("snap_category_summary", function(fit, st) snap_category_summary(fit, groups = list(g = fit$row_names[1:2])), applies = dyn),
		stt_method("read_log_lik", function(fit, st) read_log_lik(fit), applies = dyn),
		stt_method("compute_mcmc_diagnostics", function(fit, st) compute_mcmc_diagnostics(list(fit, fit)), applies = dyn),
		stt_method("combine_ame_chains", function(fit, st) combine_ame_chains(list(fit, fit)), applies = dyn),
		stt_method("lame_resume", function(fit, st) lame_resume(fit, nscan_more = 10), applies = dyn),
		# saved and read back
		stt_method("round trip", function(fit, st) {
			path = tempfile(fileext = ".rds")
			on.exit(unlink(path))
			saveRDS(fit, path)
			back = readRDS(path)
			out = function(f) list(print = utils::capture.output(print(f)),
				pred = if (inherits(f, "lame_dynamic_als")) stats::predict(f),
				sim = if (inherits(f, "lame_dynamic_als")) stats::simulate(f, seed = 3)$Y)
			list(a = out(fit), b = out(back))
		}, check = function(v, fit, st) stt_need("print, a prediction and a seeded simulation unchanged" = identical(v$a, v$b)))
	)
}

# refusals: calls with no meaning for a fit without draws, chains, snap output or latent positions;
# the message must name what cannot be done and what to call instead
stt_refusals_dynamic_als = function() {
	sts = stt_states_dynamic_als()
	dyn = vapply(sts, function(s) identical(s$props$kind, "dynamic"), TRUE)
	lat = vapply(sts, function(s) isTRUE(s$props$R > 0) || !is.null(s$props$args$R_row), TRUE)
	names_ = vapply(sts, `[[`, "", "name")
	dyn_states = names_[dyn]
	no_lat = names_[dyn & !lat]
	every = function(method, pattern, reason, which = dyn_states) stt_refusal(which, rep(method, length(which)), rep(pattern, length(which)), rep(reason, length(which)))
	mcmc = "method = \"mcmc\""
	fast = function(method, instead, fn = method) every(method,
		paste0(fn, "\\(\\)` works on the posterior draws of a sampler fit; this is a fast fit, which has none.*", instead),
		paste0(fn, "() reads posterior draws, which a fast fit does not have"))
	rbind(
		every("predict horizon", "does not support h-step forecasting.*method = \"mcmc\"", "the route has no forecasts (?lame, argument method)"),
		every("logLik", "log-likelihood is not defined.*", "no likelihood of the fast estimator (?logLik.ame_als)"),
		every("loo", "not available for <ame_als> fits.*method = \"mcmc\"", "no draws of the log-likelihood"),
		every("waic", "not available for <ame_als> fits.*method = \"mcmc\"", "no draws of the log-likelihood"),
		every("as_draws", "requires a draws-like object.*(vcov|confint|summary)", "no draws, and no bootstrap for a dynamic fit"),
		every("ame_als_bootstrap", "bootstrap is not offered for the dynamic.*method = ", "no bootstrap for a dynamic fit (?lame, argument bootstrap)"),
		stt_refusal("two periods", "gof_temporal", "needs at least 3; this fit has 2", "a trend over periods needs three (?gof_temporal)"),
		# sampler-only functions refuse a fast fit through one message (R/fast_fit_refusal.R) that names
		# what answers the question on a fast fit; documented in each page's section Fast fits
		fast("trace_plot", "plot\\(\\).*summary\\(\\)"),
		fast("lfo", "evaluate_heldout\\(\\)"),
		fast("forecast_pit", "makes no forecasts.*method = \"mcmc\""),
		fast("detect_change_point", "coef\\(\\)"),
		# the sampler has no t kind for undirected fits (?lame, dynamic_uv_kind)
		stt_refusal("normal undirected, moving positions of the t kind", "als_start_vals sampler", "not available for symmetric fits on the MCMC path.*ar1",
			"the model the start values are for has no sampler"),
		fast("snap_index_summary", "latent_positions\\(\\)"),
		fast("snap_rank_summary", "latent_positions\\(\\)"),
		fast("snap_index_draws", "latent_positions\\(\\)"),
		fast("snap_category_summary", "latent_positions\\(\\)"),
		fast("read_log_lik", "method = \"mcmc\".*save_log_lik"),
		fast("compute_mcmc_diagnostics", "summary\\(\\)"),
		fast("combine_ame_chains", "summary\\(\\)"),
		fast("lame_resume", "update\\(\\)"),
		every("uv_plot", "no latent positions to plot.*R", "no latent term (R = 0)", no_lat),
		every("autoplot uv", "no latent positions to plot.*R", "no latent term (R = 0), as uv_plot()", no_lat),
		every("procrustes_align", "No latent positions found.*R > 0", "no latent term (R = 0)", no_lat)
	)
}

# the S3 methods NAMESPACE registers for the classes of the route, as generic names
stt_registry_dynamic_als = function(namespace_file) {
	ns = readLines(namespace_file)
	s3 = regmatches(ns, regexec("^S3method\\(([^,]+),([^)]+)\\)", ns))
	s3 = do.call(rbind, lapply(s3[lengths(s3) == 3L], function(m) m[2:3]))
	classes = c("lame_dynamic_als", "lame_als", "ame_als", "summary.lame_dynamic_als")
	gen = sub("^.*::", "", s3[s3[, 2] %in% classes, 1])
	sort(unique(paste(gen, s3[s3[, 2] %in% classes, 2])))
}
