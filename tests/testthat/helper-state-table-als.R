# the state-by-method table of the static fast fits (route als): ame_als(), lame_als(), ame() and
# lame() with method = "als" and no moving term, and the bootstrap objects (class boot_ame) they make.
# the mechanics are in helper-state-table.R; this file gives the states, the methods and the refusals

# data --------------------------------------------------------------------------------------------

# a small network of `family`: a dyadic covariate, sender and receiver effects, a product of strength
# `s` and, with `xnode`, a row and a column covariate; `t` periods give named lists, `bip` a two-mode
# network of n x nc (square when nc == n)
stt_als_net = function(n = 12, family = "normal", seed = 1, sym = FALSE, bip = FALSE, nc = n, s = 1,
	mu = NULL, t = 1, xdyad = TRUE, xnode = FALSE, r = 1) {
	set.seed(seed)
	if (!bip) nc = n
	rn = if (bip) sprintf("r%02d", seq_len(n)) else sprintf("a%02d", seq_len(n))
	cn = if (bip) sprintf("c%02d", seq_len(nc)) else rn
	u = matrix(rnorm(n * r), n); v = if (sym) u else matrix(rnorm(nc * r), nc)
	a = rnorm(n, 0, 0.5); b = if (sym) a else rnorm(nc, 0, 0.5)
	xr = rnorm(n); xc = if (sym) xr else rnorm(nc)
	if (is.null(mu)) mu = switch(family, binary = -0.3, poisson = 0.3, 0)
	one = function() {
		x = matrix(rnorm(n * nc), n, nc)
		e = matrix(rnorm(n * nc), n, nc)
		if (sym) { x = (x + t(x)) / sqrt(2); e = (e + t(e)) / sqrt(2) }
		eta = mu + outer(a, b, "+") + s * tcrossprod(u, v)
		if (xdyad) eta = eta + 0.5 * x
		if (xnode) eta = eta + outer(0.4 * xr, 0.4 * xc, "+")
		y = switch(family,
			normal = eta + e,
			binary = 1 * (eta + e > 0),
			poisson = matrix(rpois(n * nc, exp(0.5 * eta + 0.3 * e)), n, nc))
		if (sym) y[lower.tri(y)] = t(y)[lower.tri(y)]
		if (!bip) diag(y) = diag(x) = NA
		dimnames(y) = dimnames(x) = list(rn, cn)
		list(y = y, x = x)
	}
	nets = lapply(seq_len(t), function(k) one())
	xrm = matrix(xr, n, 1, dimnames = list(rn, "xr"))
	xcm = matrix(xc, nc, 1, dimnames = list(cn, "xc"))
	if (t == 1L) {
		d = list(Y = nets[[1]]$y, X = if (xdyad) nets[[1]]$x)
		if (xnode) { d$Xrow = xrm; d$Xcol = xcm }
	} else {
		tn = paste0("t", seq_len(t))
		d = list(Y = setNames(lapply(nets, `[[`, "y"), tn), X = if (xdyad) setNames(lapply(nets, `[[`, "x"), tn))
		if (xnode) { d$Xrow = setNames(rep(list(xrm), t), tn); d$Xcol = setNames(rep(list(xcm), t), tn) }
	}
	d
}

# the cells of actor `actor` left unobserved: as sender and receiver, as sender only or as receiver
# only, in every period or in the periods `periods`
stt_als_blank = function(d, actor, side = c("both", "row", "col"), periods = NULL) {
	side = match.arg(side)
	cut = function(y) {
		if (side %in% c("both", "row") && actor %in% rownames(y)) y[actor, ] = NA
		if (side %in% c("both", "col") && actor %in% colnames(y)) y[, actor] = NA
		y
	}
	if (is.list(d$Y)) {
		k = if (is.null(periods)) seq_along(d$Y) else periods
		d$Y[k] = lapply(d$Y[k], cut)
	} else d$Y = cut(d$Y)
	d
}

# actors removed from the matrices of some periods (a panel whose actors enter and leave)
stt_als_remove = function(d, actor, periods) {
	for (k in periods) {
		keep_r = setdiff(rownames(d$Y[[k]]), actor); keep_c = setdiff(colnames(d$Y[[k]]), actor)
		d$Y[[k]] = d$Y[[k]][keep_r, keep_c, drop = FALSE]
		if (!is.null(d$X)) d$X[[k]] = d$X[[k]][keep_r, keep_c, drop = FALSE]
		if (!is.null(d$Xrow)) d$Xrow[[k]] = d$Xrow[[k]][keep_r, , drop = FALSE]
		if (!is.null(d$Xcol)) d$Xcol[[k]] = d$Xcol[[k]][keep_c, , drop = FALSE]
	}
	d
}

# states ------------------------------------------------------------------------------------------

# a state whose fit is the call `expr`, evaluated where `d` is the data (the call a user makes);
# `env` is kept so that update() re-evaluates the stored call where the data are
stt_als_state = function(name, d, expr, in_state = function(fit) TRUE, props = list(), conditions = character(0)) {
	expr = substitute(expr)
	env = new.env(parent = globalenv())
	env$d = d
	props$d = d
	props$env = env
	if (is.null(props$cls)) props$cls = "fit"
	stt_state(name, build = function() eval(expr, env), in_state = in_state, props = props, conditions = conditions)
}

# fit guards: a fit whose columns without product were dropped is the fit of the rank that is left, below the
# rank requested, with the steps down in its record and no entry of a report with columns left out
stt_als_dropped = function(f) {
	ret = f$eb$retirement
	!is.null(ret) && identical(as.integer(ret$effective_rank), as.integer(f$R)) && f$R < ret$requested_rank &&
		identical(as.integer(f$R_requested), as.integer(ret$requested_rank)) &&
		any(vapply(ret$steps, function(st) identical(st$reason, "no product") && is.null(st$refit), TRUE)) &&
		is.null(ret$fitted_rank) && is.null(ret$empty_columns) && is.null(ret$dropped) &&
		identical(stt_als_rank_of(f), as.integer(f$R))
}
stt_als_rank_of = function(f) if (is.null(f$U)) 0L else ncol(as.matrix(f$U))
stt_als_dropped_some = function(f) stt_als_dropped(f) && f$R > 0
stt_als_dropped_all = function(f) stt_als_dropped(f) && identical(as.integer(f$R), 0L)
stt_als_has_boot = function(f) inherits(f$bootstrap, "boot_ame") && isTRUE(f$meta$uncertainty_available)
stt_als_kind = function(f, family, R = NULL, sym = NULL, bip = NULL, panel = FALSE) {
	inherits(f, "ame_als") && !inherits(f, "lame_dynamic_als") && identical(f$family, family) &&
		(is.null(R) || identical(as.integer(f$R), as.integer(R))) &&
		(is.null(sym) || identical(isTRUE(f$symmetric), sym)) &&
		(is.null(bip) || identical(identical(f$mode, "bipartite"), bip)) &&
		identical(isTRUE(f$longitudinal), panel) && is.null(f$eb$retirement) && is.null(f$eb$unsettled)
}

# warnings and messages the fitting calls are documented to give
stt_als_cond = list(
	retired = "was requested; the fit kept [0-9]+ multiplicative dimension",
	# ?lame, argument R_row: a static fast fit estimates U G V' at its rank, min(R_row, R_col)
	rank_pair = "R_row. = [0-9]+ and .R_col. = [0-9]+: the product .*has rank at most",
	density = "Binary network with density",
	dropped = "no observed cell|left out",
	one_sided = "observed only as (sender|receiver)",
	unsettled = "did not settle|not settle|unsettled|last iterate",
	# ame_als.Rd and lame_als.Rd, argument Y
	covna = "had a missing covariate and (is|are) treated as unobserved",
	degenerate = "has a single distinct observed .* value",
	# ?lame_als, argument Y: a period without an observed cell is named by a message
	empty_period = "no observed entries",
	one_period = "defined in fewer than two observed periods"
)

stt_states_als = function() {
	nd = stt_als_net
	d_nrm = nd(12, "normal", seed = 11)
	d_nrm_node = nd(12, "normal", seed = 12, xnode = TRUE)
	d_bin = nd(12, "binary", seed = 15, s = 1.5)
	d_poi = nd(12, "poisson", seed = 14, s = 1.5)
	d_sym = nd(14, "binary", seed = 41, s = 1.5, sym = TRUE, r = 2)
	d_bip = nd(12, "normal", seed = 16, bip = TRUE, nc = 9)
	d_sq = nd(10, "normal", seed = 17, bip = TRUE, nc = 10)
	# a binary directed network that drops every factor column at R = 3 (as test_als_predict_retired.R)
	d_drop_all = (function() {
		set.seed(701); n = 15
		u = rnorm(n); v = rnorm(n); a = rnorm(n, 0, .5); b = rnorm(n, 0, .5)
		x = matrix(rnorm(n * n), n, n); e = matrix(rnorm(n * n), n, n)
		y = 1 * (-0.5 + 0.5 * x + outer(a, b, "+") + 0.4 * outer(u, v) + e > 0)
		diag(y) = diag(x) = NA
		rn = sprintf("r%02d", 1:n); dimnames(y) = dimnames(x) = list(rn, rn)
		list(Y = y, X = x)
	})()
	# a binary symmetric network that drops one of three factor columns (as the toy route)
	d_drop_some = (function() {
		set.seed(702); n = 15
		u = rnorm(n); a = rnorm(n, 0, .5)
		x = matrix(rnorm(n * n), n, n); x = (x + t(x)) / sqrt(2)
		e = matrix(rnorm(n * n), n, n); e = (e + t(e)) / sqrt(2)
		y = 1 * (-0.5 + 0.5 * x + outer(a, a, "+") + 0.4 * outer(u, u) + e > 0)
		y[lower.tri(y)] = t(y)[lower.tri(y)]
		diag(y) = diag(x) = NA
		rn = sprintf("r%02d", 1:n); dimnames(y) = dimnames(x) = list(rn, rn)
		list(Y = y, X = x)
	})()
	# two-mode counts that drop some and all factor columns: a weak rank-1 product (rank 3 asked, rank 1 kept)
	# and no product, on a panel whose fits of ranks 3, 2 and 1 all hold none
	d_cnt = function(seed, product = 0.5) {
		set.seed(seed); nr = 30; nc = 20
		if (product != 0) { u = rnorm(nr); v = rnorm(nc) } else { u = rep(0, nr); v = rep(0, nc) }
		a = rnorm(nr, 0, 0.6); b = rnorm(nc, 0, 0.6)
		x = matrix(rnorm(nr * nc), nr, nc)
		eta = -0.3 + 0.5 * x + outer(a, b, "+") + product * outer(u, v)
		y = matrix(rpois(nr * nc, exp(0.4 * eta)), nr, nc)
		dimnames(y) = dimnames(x) = list(sprintf("r%02d", 1:nr), sprintf("c%02d", 1:nc))
		list(Y = y, X = x)
	}
	d_cnt_some = d_cnt(903)
	d_cnt_all = d_cnt(902, product = 0)
	# shapes of the data
	d_empty = stt_als_blank(nd(12, "normal", seed = 21), "a05")
	d_row_empty = stt_als_blank(nd(12, "binary", seed = 15, s = 1.5), "a05", "row")
	d_col_empty = stt_als_blank(nd(12, "poisson", seed = 23), "a05", "col")
	d_mar = (function() { d = nd(12, "normal", seed = 24); set.seed(1); k = sample(which(!is.na(d$Y)), 14); d$Y[k] = NA; d })()
	d_xna = (function() { d = nd(12, "binary", seed = 15, s = 1.5); d$X[2, 3] = NA; d })()
	d_nonames = (function() { d = nd(12, "normal", seed = 26); dimnames(d$Y) = NULL; dimnames(d$X) = NULL; d })()
	d_nocov = nd(12, "binary", seed = 15, s = 1.5, xdyad = FALSE)
	d_nodeonly = nd(12, "poisson", seed = 15, s = 1.5, xdyad = FALSE, xnode = TRUE)
	d_sparse = nd(12, "binary", seed = 15, s = 1.5, mu = -2.4)
	# panels
	p_nrm = nd(12, "normal", seed = 31, t = 3)
	p_bin = nd(12, "binary", seed = 13, t = 3, xnode = TRUE, s = 1.5)
	p_poi = nd(12, "poisson", seed = 33, t = 3, sym = TRUE)
	p_bip = nd(12, "binary", seed = 34, t = 3, bip = TRUE, nc = 8)
	p_arr = (function() {
		d = nd(12, "normal", seed = 35, t = 3)
		list(Y = simplify2array(d$Y), X = d$X)
	})()
	p_arr$Y = array(p_arr$Y, dim(p_arr$Y), dimnames = list(rownames(p_arr$Y), colnames(p_arr$Y), c("t1", "t2", "t3")))
	# a panel whose actors enter and leave: a12 absent from t1, a11 present in t2 only
	p_comp = stt_als_remove(stt_als_remove(nd(12, "normal", seed = 36, t = 3), "a12", 1), "a11", c(1, 3))
	p_absent = stt_als_blank(nd(12, "binary", seed = 13, s = 1.5, t = 3), "a04", periods = 2)
	p_notie = (function() { d = nd(12, "binary", seed = 13, s = 1.5, t = 3); d$Y$t2[!is.na(d$Y$t2)] = 0; d })()
	p_block = nd(10, "normal", seed = 39, t = 10)
	# panels with periods without an observed cell (round 7, R34)
	p_emp_bin = nd(12, "binary", seed = 13, t = 4, s = 1.5); p_emp_bin$Y$t1[] = NA; p_emp_bin$Y$t3[] = NA
	p_emp_bip = nd(12, "normal", seed = 16, t = 4, bip = TRUE, nc = 9); p_emp_bip$Y$t4[] = NA
	p_emp_poi = nd(12, "poisson", seed = 14, t = 4, s = 1.5); for (t in c("t1", "t2", "t4")) p_emp_poi$Y[[t]][] = NA
	# unnamed data with an actor that has no observed cell: the fit keys actors by position (round 4)
	d_empty_nonames = (function() { d = d_empty; dimnames(d$Y) = NULL; dimnames(d$X) = NULL; d })()
	# actors named by numbers, the fifth ("2") with no observed cell: unnamed newdata is placed by
	# position on the data's grid, never by reading a name as a number (R14)
	d_num = (function() {
		d = d_empty; nm = c("7", "20", "31", "9", "2", "40", "41", "42", "51", "52", "53", "70")
		dimnames(d$Y) = list(nm, nm); dn = dimnames(d$X); dn[1:2] = list(nm, nm); dimnames(d$X) = dn
		d
	})()
	# a panel with a missing covariate cell: a refit on the data leaves that cell out as the fit did
	p_xna = (function() { d = nd(12, "normal", seed = 41, t = 3); x = d$X[[2]]; x[26] = NA; d$X[[2]] = x; d })()
	# a two-mode panel whose last four row actors leave after the first of three periods (cut to each period's actors)
	p_bipleave = (function() {
		d = nd(14, "binary", seed = 43, t = 3, bip = TRUE, nc = 12)
		for (k in names(d$Y)[2:3]) {
			d$Y[[k]] = d$Y[[k]][1:10, , drop = FALSE]
			x = d$X[[k]]; d$X[[k]] = if (length(dim(x)) == 3L) x[1:10, , , drop = FALSE] else x[1:10, , drop = FALSE]
		}
		d
	})()
	# a panel of one period
	p_one = (function() { d = nd(12, "poisson", seed = 37); list(Y = list(t1 = d$Y), X = list(t1 = d$X)) })()
	# a two-mode panel with a product of rank two
	p_pair = nd(12, "normal", seed = 35, t = 2, bip = TRUE, nc = 8, r = 2)

	c_ret = stt_als_cond$retired
	list(
		# families, directions, modes and ranks
		stt_als_state("normal directed R0", d_nrm, ame_als(d$Y, Xdyad = d$X, R = 0, family = "normal", verbose = FALSE),
			function(f) stt_als_kind(f, "normal", 0, FALSE, FALSE), list(R0 = TRUE)),
		stt_als_state("normal directed R1", d_nrm, ame_als(d$Y, Xdyad = d$X, R = 1, family = "normal", verbose = FALSE),
			function(f) stt_als_kind(f, "normal", 1, FALSE, FALSE)),
		stt_als_state("normal directed R2 node covariates", d_nrm_node,
			ame_als(d$Y, Xdyad = d$X, Xrow = d$Xrow, Xcol = d$Xcol, R = 2, family = "normal", verbose = FALSE),
			function(f) stt_als_kind(f, "normal", 2, FALSE, FALSE) && any(grepl("xr", names(coef(f))))),
		stt_als_state("normal symmetric R1", nd(12, "normal", seed = 18, sym = TRUE),
			ame_als(d$Y, Xdyad = d$X, R = 1, family = "normal", symmetric = TRUE, verbose = FALSE),
			function(f) stt_als_kind(f, "normal", 1, TRUE, FALSE)),
		stt_als_state("binary probit directed R1", d_bin, ame_als(d$Y, Xdyad = d$X, R = 1, family = "binary", verbose = FALSE),
			function(f) stt_als_kind(f, "binary", 1, FALSE, FALSE) && identical(f$link, "probit")),
		stt_als_state("binary logit directed R1", d_bin, ame_als(d$Y, Xdyad = d$X, R = 1, family = "binary", link = "logit", verbose = FALSE),
			function(f) stt_als_kind(f, "binary", 1, FALSE, FALSE) && identical(f$link, "logit")),
		stt_als_state("binary probit directed R1 dcor FALSE", d_bin,
			ame_als(d$Y, Xdyad = d$X, R = 1, family = "binary", dcor = FALSE, verbose = FALSE),
			function(f) stt_als_kind(f, "binary", 1, FALSE, FALSE) && is.null(f$eb$pair)),
		stt_als_state("binary symmetric R2", d_sym, ame_als(d$Y, Xdyad = d$X, R = 2, family = "binary", symmetric = TRUE, verbose = FALSE),
			function(f) stt_als_kind(f, "binary", 2, TRUE, FALSE), conditions = c_ret),
		stt_als_state("poisson directed R1", d_poi, ame_als(d$Y, Xdyad = d$X, R = 1, family = "poisson", verbose = FALSE),
			function(f) stt_als_kind(f, "poisson", 1, FALSE, FALSE)),
		stt_als_state("poisson directed R2 multistart", d_poi,
			ame_als(d$Y, Xdyad = d$X, R = 2, family = "poisson", multistart = "cheap", verbose = FALSE),
			function(f) stt_als_kind(f, "poisson", 2, FALSE, FALSE) && !is.null(f$multistart_selected), conditions = c_ret),
		stt_als_state("normal two-mode R1", d_bip, ame_als(d$Y, Xdyad = d$X, R = 1, family = "normal", mode = "bipartite", verbose = FALSE),
			function(f) stt_als_kind(f, "normal", 1, FALSE, TRUE)),
		stt_als_state("binary two-mode R2", nd(14, "binary", seed = 41, s = 1.5, bip = TRUE, nc = 10, r = 2),
			ame_als(d$Y, Xdyad = d$X, R = 2, family = "binary", mode = "bipartite", verbose = FALSE),
			function(f) stt_als_kind(f, "binary", 2, FALSE, TRUE), conditions = c_ret),
		stt_als_state("poisson two-mode R0", nd(12, "poisson", seed = 20, bip = TRUE, nc = 9),
			ame_als(d$Y, Xdyad = d$X, R = 0, family = "poisson", mode = "bipartite", verbose = FALSE),
			function(f) stt_als_kind(f, "poisson", 0, FALSE, TRUE), list(R0 = TRUE)),
		stt_als_state("normal square two-mode R1", d_sq,
			ame_als(d$Y, Xdyad = d$X, R = 1, family = "normal", mode = "bipartite", verbose = FALSE),
			function(f) stt_als_kind(f, "normal", 1, FALSE, TRUE) && f$dims$n_row == f$dims$n_col),
		# factor columns without product dropped: fits of a lower rank than requested
		stt_als_state("binary symmetric, some factor columns dropped", d_drop_some,
			ame_als(d$Y, Xdyad = d$X, R = 3, family = "binary", symmetric = TRUE, verbose = FALSE),
			stt_als_dropped_some, conditions = c_ret),
		stt_als_state("binary directed, every factor column dropped", d_drop_all,
			ame_als(d$Y, Xdyad = d$X, R = 3, family = "binary", verbose = FALSE),
			stt_als_dropped_all, list(R0 = TRUE), conditions = c_ret),
		stt_als_state("poisson two-mode, some factor columns dropped", d_cnt_some,
			ame_als(d$Y, Xdyad = d$X, R = 3, family = "poisson", mode = "bipartite", verbose = FALSE),
			stt_als_dropped_some, conditions = c_ret),
		stt_als_state("poisson two-mode, every factor column dropped", d_cnt_all,
			ame_als(d$Y, Xdyad = d$X, R = 3, family = "poisson", mode = "bipartite", verbose = FALSE),
			stt_als_dropped_all, list(R0 = TRUE), conditions = c_ret),
		# bootstraps
		stt_als_state("normal directed R1, parametric bootstrap", d_nrm,
			ame_als(d$Y, Xdyad = d$X, R = 1, family = "normal", bootstrap = 40, bootstrap_seed = 1, verbose = FALSE),
			function(f) stt_als_has_boot(f) && identical(f$bootstrap$type, "parametric"), list(boot = TRUE)),
		stt_als_state("binary symmetric, some columns dropped, parametric bootstrap", d_drop_some,
			ame_als(d$Y, Xdyad = d$X, R = 3, family = "binary", symmetric = TRUE, bootstrap = 40, bootstrap_seed = 1, verbose = FALSE),
			function(f) stt_als_dropped_some(f) && stt_als_has_boot(f), list(boot = TRUE), conditions = c_ret),
		stt_als_state("binary directed, every column dropped, parametric bootstrap", d_drop_all,
			ame_als(d$Y, Xdyad = d$X, R = 3, family = "binary", bootstrap = 40, bootstrap_seed = 1, verbose = FALSE),
			function(f) stt_als_dropped_all(f) && stt_als_has_boot(f), list(boot = TRUE, R0 = TRUE), conditions = c_ret),
		stt_als_state("poisson two-mode, some columns dropped, parametric bootstrap", d_cnt_some,
			ame_als(d$Y, Xdyad = d$X, R = 3, family = "poisson", mode = "bipartite", bootstrap = 40, bootstrap_seed = 1, verbose = FALSE),
			function(f) stt_als_dropped_some(f) && stt_als_has_boot(f), list(boot = TRUE), conditions = c_ret),
		stt_als_state("normal panel R1 T10, block bootstrap", p_block,
			lame_als(d$Y, Xdyad = d$X, R = 1, family = "normal", bootstrap = 40, bootstrap_type = "block", bootstrap_seed = 1, verbose = FALSE),
			function(f) stt_als_has_boot(f) && identical(f$bootstrap$type, "block"), list(boot = TRUE)),
		stt_als_state("binary panel R1, periods 1 and 3 with no observed cell", p_emp_bin,
			lame_als(d$Y, Xdyad = d$X, R = 1, family = "binary", verbose = FALSE), function(f) inherits(f, "lame_als"),
			conditions = stt_als_cond$empty_period),
		stt_als_state("normal two-mode panel R1 by lame(method = als), last period with no observed cell", p_emp_bip,
			lame(d$Y, Xdyad = d$X, R = 1, family = "normal", mode = "bipartite", method = "als", verbose = FALSE),
			function(f) inherits(f, "lame_als"), conditions = stt_als_cond$empty_period),
		stt_als_state("poisson panel R1, every period but one with no observed cell", p_emp_poi,
			lame_als(d$Y, Xdyad = d$X, R = 1, family = "poisson", verbose = FALSE), function(f) inherits(f, "lame_als"),
			conditions = unlist(stt_als_cond[c("empty_period", "one_period")])),
		stt_als_state("boot_ame of normal directed R1 by ame_als_bootstrap()", d_nrm,
			ame_als_bootstrap(ame_als(d$Y, Xdyad = d$X, R = 1, family = "normal", verbose = FALSE), R = 40, seed = 2, verbose = FALSE),
			function(f) inherits(f, "boot_ame") && f$n_valid >= 10, list(cls = "boot", boot = TRUE)),
		stt_als_state("boot_ame of binary panel R1 by ame_als_bootstrap(), block", p_block,
			ame_als_bootstrap(lame_als(d$Y, Xdyad = d$X, R = 1, family = "normal", verbose = FALSE), R = 40, type = "block", seed = 2, verbose = FALSE),
			function(f) inherits(f, "boot_ame") && identical(f$type, "block"), list(cls = "boot", boot = TRUE)),
		# covariates and switches
		stt_als_state("binary directed R1 no covariates", d_nocov, ame_als(d$Y, R = 1, family = "binary", verbose = FALSE),
			function(f) stt_als_kind(f, "binary", 1, FALSE, FALSE) && identical(names(coef(f)), "intercept")),
		stt_als_state("poisson directed R1 node covariates only", d_nodeonly,
			ame_als(d$Y, Xrow = d$Xrow, Xcol = d$Xcol, R = 1, family = "poisson", verbose = FALSE),
			function(f) stt_als_kind(f, "poisson", 1, FALSE, FALSE) && length(coef(f)) == 3L && dim(f$X)[3] == 0L),
		stt_als_state("normal directed R1 qr solver and prior s20", d_nrm,
			ame_als(d$Y, Xdyad = d$X, R = 1, family = "normal", linear_solver = "qr", prior = list(s20 = 2), verbose = FALSE),
			function(f) stt_als_kind(f, "normal", 1, FALSE, FALSE) && identical(f$linear_solver, "qr")),
		# fits returned with a warning
		stt_als_state("normal directed R1 not settled (max_iter 2)", d_nrm,
			ame_als(d$Y, Xdyad = d$X, R = 1, family = "normal", max_iter = 2, verbose = FALSE),
			function(f) !is.null(f$eb$unsettled) || isFALSE(f$converged), conditions = stt_als_cond$unsettled),
		stt_als_state("binary directed R1 density below 0.2", d_sparse,
			ame_als(d$Y, Xdyad = d$X, R = 1, family = "binary", verbose = FALSE),
			function(f) mean(f$Y, na.rm = TRUE) < 0.2, list(R0 = TRUE), conditions = c(stt_als_cond$density, c_ret)),
		# shapes of the data
		stt_als_state("normal directed R1 actor with no observed cell", d_empty,
			ame_als(d$Y, Xdyad = d$X, R = 1, family = "normal", verbose = FALSE),
			function(f) identical(as.character(unlist(f$dropped_actors)), "a05"), conditions = stt_als_cond$dropped),
		stt_als_state("binary directed R1 actor with empty row", d_row_empty,
			ame_als(d$Y, Xdyad = d$X, R = 1, family = "binary", verbose = FALSE),
			function(f) is.null(f$dropped_actors) && "a05" %in% names(f$a), conditions = stt_als_cond$one_sided),
		stt_als_state("poisson directed R1 actor with empty column", d_col_empty,
			ame_als(d$Y, Xdyad = d$X, R = 1, family = "poisson", verbose = FALSE),
			function(f) is.null(f$dropped_actors) && "a05" %in% names(f$b), conditions = stt_als_cond$one_sided),
		stt_als_state("normal directed R1 cells missing at random", d_mar,
			ame_als(d$Y, Xdyad = d$X, R = 1, family = "normal", verbose = FALSE),
			function(f) sum(is.na(f$Y)) > 12),
		stt_als_state("binary directed R1 missing covariate cell", d_xna,
			ame_als(d$Y, Xdyad = d$X, R = 1, family = "binary", verbose = FALSE),
			function(f) is.na(f$Y["a02", "a03", 1]), conditions = stt_als_cond$covna),
		stt_als_state("normal directed R1 no dimnames", d_nonames,
			ame_als(d$Y, Xdyad = d$X, R = 1, family = "normal", verbose = FALSE),
			function(f) stt_als_kind(f, "normal", 1, FALSE, FALSE)),
		stt_als_state("normal directed R1 actor with no observed cell, no names", d_empty_nonames,
			ame_als(d$Y, Xdyad = d$X, R = 1, family = "normal", verbose = FALSE),
			function(f) identical(as.character(unlist(f$dropped_actors)), "a05") &&
				identical(rownames(f$Y), sprintf("a%02d", setdiff(1:12, 5))), conditions = stt_als_cond$dropped),
		stt_als_state("normal directed R1 actors named by numbers, one with no observed cell", d_num,
			ame_als(d$Y, Xdyad = d$X, R = 1, family = "normal", verbose = FALSE),
			function(f) identical(as.character(unlist(f$dropped_actors)), "2") && "20" %in% rownames(f$Y), conditions = stt_als_cond$dropped),
		stt_als_state("normal panel R1 missing covariate cell", p_xna, lame_als(d$Y, Xdyad = d$X, R = 1, family = "normal", verbose = FALSE),
			function(f) inherits(f, "lame_als") && identical(nrow(f$cov_na_cells), 1L), conditions = stt_als_cond$covna),
		stt_als_state("binary two-mode panel R1, row actors leave", p_bipleave,
			lame(d$Y, Xdyad = d$X, R = 1, family = "binary", mode = "bipartite", method = "als", verbose = FALSE),
			function(f) isTRUE(f$changing_composition) && identical(dim(fitted(f)[[2]]), c(10L, 12L))),
		# panels
		stt_als_state("poisson panel R1 one period", p_one, lame_als(d$Y, Xdyad = d$X, R = 1, family = "poisson", verbose = FALSE),
			function(f) inherits(f, "lame_als") && identical(as.integer(f$n_time), 1L), conditions = c_ret),
		# ?lame, argument R_row: the product U G V' has rank min(R_row, R_col), the rank of a static fast fit
		stt_als_state("normal two-mode panel, R_row 1 and R_col 2", p_pair,
			lame(d$Y, Xdyad = d$X, R_row = 1, R_col = 2, mode = "bipartite", method = "als", verbose = FALSE),
			function(f) inherits(f, "lame_als") && identical(as.integer(f$R), 1L) && identical(f$mode, "bipartite"),
			conditions = c(stt_als_cond$rank_pair, c_ret)),
		stt_als_state("normal panel R1 list", p_nrm, lame_als(d$Y, Xdyad = d$X, R = 1, family = "normal", verbose = FALSE),
			function(f) stt_als_kind(f, "normal", 1, FALSE, FALSE, panel = TRUE) && inherits(f, "lame_als")),
		stt_als_state("normal panel R1 array", p_arr, lame_als(d$Y, Xdyad = d$X, R = 1, family = "normal", verbose = FALSE),
			function(f) stt_als_kind(f, "normal", 1, FALSE, FALSE, panel = TRUE)),
		stt_als_state("binary panel R1 node covariates", p_bin,
			lame_als(d$Y, Xdyad = d$X, Xrow = d$Xrow, Xcol = d$Xcol, R = 1, family = "binary", verbose = FALSE),
			function(f) stt_als_kind(f, "binary", 1, FALSE, FALSE, panel = TRUE)),
		stt_als_state("poisson symmetric panel R0", p_poi,
			lame_als(d$Y, Xdyad = d$X, R = 0, family = "poisson", symmetric = TRUE, verbose = FALSE),
			function(f) stt_als_kind(f, "poisson", 0, TRUE, FALSE, panel = TRUE), list(R0 = TRUE)),
		stt_als_state("binary two-mode panel R1", p_bip,
			lame_als(d$Y, Xdyad = d$X, R = 1, family = "binary", mode = "bipartite", verbose = FALSE),
			function(f) stt_als_kind(f, "binary", 1, FALSE, TRUE, panel = TRUE)),
		stt_als_state("normal panel R1 actors enter and leave", p_comp,
			lame_als(d$Y, Xdyad = d$X, R = 1, family = "normal", verbose = FALSE),
			function(f) isTRUE(f$changing_composition)),
		stt_als_state("binary panel R1 actor absent from one period", p_absent,
			lame_als(d$Y, Xdyad = d$X, R = 1, family = "binary", verbose = FALSE),
			function(f) all(is.na(f$Y["a04", , 2])) && !all(is.na(f$Y["a04", , 1]))),
		stt_als_state("binary panel R1 period with no tie", p_notie,
			lame_als(d$Y, Xdyad = d$X, R = 1, family = "binary", verbose = FALSE),
			function(f) sum(f$Y[, , 2], na.rm = TRUE) == 0, list(R0 = TRUE), conditions = c(c_ret, stt_als_cond$degenerate)),
		# the dispatchers and the refit
		stt_als_state("binary directed R1 by ame(method = 'als')", d_bin,
			ame(d$Y, Xdyad = d$X, R = 1, family = "binary", method = "als", verbose = FALSE),
			function(f) stt_als_kind(f, "binary", 1, FALSE, FALSE)),
		stt_als_state("normal panel R1 by lame(method = 'als')", p_nrm,
			lame(d$Y, Xdyad = d$X, R = 1, family = "normal", method = "als", verbose = FALSE),
			function(f) stt_als_kind(f, "normal", 1, FALSE, FALSE, panel = TRUE)),
		stt_als_state("normal directed R1 by ame_als_refit()", d_nrm,
			ame_als_refit(ame_als(d$Y, Xdyad = d$X, R = 1, family = "normal", verbose = FALSE)),
			function(f) stt_als_kind(f, "normal", 1, FALSE, FALSE) && length(f$dev_history) < 2L, list(refit = TRUE))
	)
}

# checks ------------------------------------------------------------------------------------------

stt_als_fit = function(st) identical(st$props$cls, "fit")
stt_als_boot = function(st) isTRUE(st$props$boot)
stt_als_panel = function(st) isTRUE(st$fit$longitudinal)
stt_als_rank = function(st) if (stt_als_fit(st)) as.integer(st$fit$R) else 0L
stt_als_bip = function(st) identical(st$fit$mode, "bipartite")
stt_als_sym = function(st) isTRUE(st$fit$symmetric)
stt_als_xdyad = function(st) stt_als_fit(st) && !is.null(st$props$d$X)
# the bootstrap object of a state: the boot_ame itself, or the one attached to the fit
stt_als_bt = function(fit) if (inherits(fit, "boot_ame")) fit else fit$bootstrap
# one matrix per period
stt_als_list = function(v) if (is.list(v)) v else list(v)

# the data of a state as its fit should report them: one matrix per period over the actors the fit
# kept (the user's names, without the actors in fit$dropped_actors; the union over the periods,
# sorted, for a panel whose actors change; the fit's own names for data without dimnames), and the
# cells that the data observe (the outcome and every covariate given)
stt_als_cells = function(fit, st) {
	d = st$props$d
	Y = d$Y
	panel = is.list(Y) || length(dim(Y)) == 3L
	if (!is.list(Y) && length(dim(Y)) == 3L) {
		tn = dimnames(Y)[[3]]
		Y = lapply(seq_len(dim(Y)[3]), function(k) Y[, , k])
		X = if (is.list(d$X)) d$X else if (!is.null(d$X)) lapply(seq_len(dim(d$X)[3]), function(k) d$X[, , k])
		names(Y) = tn
	} else {
		tn = names(Y)
		if (!is.list(Y)) Y = list(Y)
		X = if (!is.null(d$X)) (if (is.list(d$X)) d$X else list(d$X))
	}
	Xr = if (!is.null(d$Xrow)) (if (is.list(d$Xrow)) d$Xrow else list(d$Xrow))
	Xc = if (!is.null(d$Xcol)) (if (is.list(d$Xcol)) d$Xcol else list(d$Xcol))
	if (is.null(rownames(Y[[1]]))) {
		# unnamed data: the fit names its actors a01, a02, ... (row01 ... and col01 ... on two modes)
		# before it leaves any out (R13); the cut below removes those it left out
		def = function(prefix, n) sprintf("%s%0*d", prefix, nchar(n), seq_len(n))
		two = identical(fit$mode, "bipartite")
		dn = list(def(if (two) "row" else "a", nrow(Y[[1]])), def(if (two) "col" else "a", ncol(Y[[1]])))
		for (k in seq_along(Y)) { dimnames(Y[[k]]) = dn; if (!is.null(X)) dimnames(X[[k]]) = dn }
	}
	# the actors of the data in their order; the union, sorted, when the periods differ
	same = function(f) all(vapply(Y, function(y) identical(f(y), f(Y[[1]])), logical(1)))
	rn = if (same(rownames)) rownames(Y[[1]]) else sort(unique(unlist(lapply(Y, rownames))))
	cn = if (same(colnames)) colnames(Y[[1]]) else sort(unique(unlist(lapply(Y, colnames))))
	dr = fit$dropped_actors
	rn = setdiff(rn, if (is.list(dr)) dr$row else dr)
	cn = setdiff(cn, if (is.list(dr)) dr$col else dr)
	y = obs = vector("list", length(Y))
	for (k in seq_along(Y)) {
		m = matrix(NA_real_, length(rn), length(cn), dimnames = list(rn, cn))
		r = intersect(rn, rownames(Y[[k]])); cc = intersect(cn, colnames(Y[[k]]))
		m[r, cc] = Y[[k]][r, cc]
		o = !is.na(m)
		if (!is.null(X)) { xm = matrix(NA_real_, length(rn), length(cn), dimnames = list(rn, cn)); xm[r, cc] = X[[k]][r, cc]; o = o & !is.na(xm) }
		if (!is.null(Xr)) o[rownames(Xr[[k]])[rowSums(is.na(Xr[[k]])) > 0], ] = FALSE
		if (!is.null(Xc)) o[, rownames(Xc[[k]])[rowSums(is.na(Xc[[k]])) > 0]] = FALSE
		y[[k]] = m; obs[[k]] = o
	}
	names(y) = names(obs) = tn
	list(y = y, obs = obs, panel = panel, periods = tn, uni = !identical(fit$mode, "bipartite"))
}

# one value per cell: the dimensions, names and missing pattern of the data; `kind` "mean" (a value
# at every observed cell, NA on the diagonal of a one-mode network), "residual" (NA exactly where the
# data are missing) and "sim" (a complete network: NA on the diagonal of a one-mode network only, and
# for a panel whose actors enter and leave each period on the actors of that period); `support` the
# values the family takes
stt_als_cell_need = function(v, fit, st, kind = "mean", support = NULL) {
	ex = stt_als_cells(fit, st)
	# a panel whose actors enter and leave is reported on each period's own actors (rows and columns)
	if (isTRUE(fit$changing_composition) && is.list(st$props$d$Y)) {
		for (k in seq_along(ex$y)) {
			r = rownames(ex$y[[k]]) %in% rownames(st$props$d$Y[[k]]); cc = colnames(ex$y[[k]]) %in% colnames(st$props$d$Y[[k]])
			ex$y[[k]] = ex$y[[k]][r, cc, drop = FALSE]
			ex$obs[[k]] = ex$obs[[k]][r, cc, drop = FALSE]
		}
	}
	if (ex$panel) {
		if (!is.list(v) || length(v) != length(ex$y)) return("one matrix per period")
	} else if (!is.matrix(v)) return("a matrix")
	vs = stt_als_list(v)
	bad = character(0)
	if (ex$panel && !identical(names(vs), ex$periods)) bad = c(bad, "named by the periods of the data")
	fam = if (inherits(fit, "boot_ame")) fit$family else fit$family
	for (k in seq_along(ex$y)) {
		m = vs[[k]]; o = ex$obs[[k]]
		if (!identical(dim(m), dim(ex$y[[k]]))) {
			bad = c(bad, sprintf("dimensions of the data (%s, data %s)", paste(dim(m), collapse = "x"), paste(dim(ex$y[[k]]), collapse = "x")))
			next
		}
		if (!identical(dimnames(m), dimnames(ex$y[[k]]))) bad = c(bad, "dimnames of the data")
		na = is.na(m)
		if (kind == "mean") {
			if (any(na & o)) bad = c(bad, "a value at every observed cell")
			if (ex$uni && nrow(m) == ncol(m) && !all(is.na(diag(m)))) bad = c(bad, "NA on the diagonal")
		} else if (kind == "sim") {
			off = if (ex$uni && nrow(m) == ncol(m)) diag(nrow(m)) == 1 else matrix(FALSE, nrow(m), ncol(m))
			if (!identical(unname(na), off)) bad = c(bad, "a complete network (NA on the one-mode diagonal only)")
		} else if (!identical(na, !o)) bad = c(bad, "NA exactly where the data are missing")
		x = m[!na]
		if (any(!is.finite(x))) bad = c(bad, "finite")
		if (identical(support, "prob") && any(x < 0 | x > 1)) bad = c(bad, "probabilities in [0, 1]")
		if (identical(support, "mean") && fam == "poisson" && any(x < 0)) bad = c(bad, "counts not negative")
		if (identical(support, "mean") && fam == "binary" && any(x < 0 | x > 1)) bad = c(bad, "probabilities in [0, 1]")
		if (identical(support, "data")) {
			if (fam == "binary" && any(!x %in% c(0, 1))) bad = c(bad, "values 0 and 1")
			if (fam == "poisson" && any(x < 0 | x != round(x))) bad = c(bad, "counts")
		}
	}
	unique(bad)
}

# the user's data as one matrix per period over the kept actors, NA where a covariate is missing
stt_als_y = function(fit, st) { ex = stt_als_cells(fit, st); Map(function(y, o) { y[!o] = NA; y }, ex$y, ex$obs) }
# a list of matrices with NA wherever the data do not observe the cell
stt_als_obs_only = function(v, fit, st) {
	ex = stt_als_cells(fit, st)
	Map(function(m, o, y) {
		# an output on a period's own actors takes the observed cells of those actors
		if (!identical(dim(m), dim(o)) && !is.null(rownames(m)) && !is.null(rownames(y))) {
			dimnames(o) = dimnames(y); o = o[rownames(m), colnames(m), drop = FALSE]
		}
		m[!o] = NA; m
	}, stt_als_list(v), ex$obs, ex$y)
}
# each period of a panel whose actors enter and leave on its own actors, as the fit reports it
stt_als_cut = function(x, fit) if (isTRUE(fit$longitudinal) && is.list(x)) lame:::.ae_period_cut(x, fit) else x
stt_als_eq = function(a, b, tol = 1e-10) stt_gap(stt_als_list(a), stt_als_list(b)) <= tol
stt_als_ez = function(fit) if (isTRUE(fit$longitudinal)) fit$EZ else fit$EZ[[1]]
# a list of per-period matrices without the diagonal of a one-mode network
stt_als_off = function(v, fit) lapply(stt_als_list(stt_als_cut(v, fit)), function(m) { if (!identical(fit$mode, "bipartite") && nrow(m) == ncol(m)) diag(m) = NA; m })

# coefficient table checks
stt_als_coef_need = function(v, fit) {
	cf = coef(fit)
	k = intersect(names(cf), rownames(v))
	stt_need(
		"named by the coefficients, in their order" = identical(rownames(v), names(cf)),
		"two ordered ends" = ncol(v) == 2L && all(v[, 1] <= v[, 2], na.rm = TRUE),
		"finite for every coefficient" = length(k) == length(cf) && all(is.finite(v[k, ]))
	)
}

# other data under the names of a state's data: its response shifted by one
stt_als_other = function(d) {
	d$Y = if (is.list(d$Y)) lapply(d$Y, function(y) y + 1) else d$Y + 1
	d
}

# covariates without actor names (covariate names kept)
stt_als_unname = function(X) {
	un = function(x) { dn = dimnames(x); if (!is.null(dn)) { dn[1:2] = list(NULL); dimnames(x) = if (all(vapply(dn, is.null, TRUE))) NULL else dn }; x }
	if (is.list(X)) lapply(X, un) else un(X)
}

# the user-level data of a state in the form the fitting call took it (for newdata and held-out use)
stt_als_newdata = function(st, shift = 0) {
	X = st$props$d$X
	if (is.list(X)) lapply(X, function(x) x + shift) else X + shift
}

# the short sampler run from als_start_vals(): ame() or lame() with the fit's data and model
stt_als_sampler = function(fit, st) {
	d = st$props$d
	sv = als_start_vals(fit)
	args = list(Y = d$Y, Xdyad = d$X, Xrow = d$Xrow, Xcol = d$Xcol, R = as.integer(fit$R), family = fit$family,
		mode = fit$mode, symmetric = isTRUE(fit$symmetric), start_vals = sv, burn = 10, nscan = 40, odens = 2,
		chains = 1, verbose = FALSE, gof = FALSE, plot = FALSE)
	args = args[!vapply(args, is.null, logical(1))]
	if (isTRUE(fit$longitudinal)) do.call(lame, args) else do.call(ame, args)
}

# methods -----------------------------------------------------------------------------------------

stt_methods_als = function() {
	m = stt_method
	is_fit = stt_als_fit
	list(
		# printing
		m("print", function(fit, st) print(fit),
			function(v, fit, st) stt_need("returns the fit invisibly" = identical(v, fit)), is_fit),
		m("print digits 2", function(fit, st) print(fit, digits = 2),
			function(v, fit, st) stt_need("returns the fit" = identical(v, fit)), is_fit),
		m("$ exact", function(fit, st) stt_exact_dollar(fit), stt_exact_dollar_check),
		m("$ exact of the summary", function(fit, st) stt_exact_dollar(stt_summary_or_null(fit)), stt_exact_dollar_check),
		m("summary printed", function(fit, st) { s = summary(fit); print(s); s },
			function(v, fit, st) {
				tab = v$coefficients
				se = sqrt(diag(vcov(fit)))
				stt_need(
					"class summary.ame_als" = inherits(v, "summary.ame_als"),
					"estimates are coef()" = identical(rownames(tab), names(coef(fit))) && stt_gap(tab[, "Estimate"], coef(fit)) == 0,
					"standard errors are those of vcov()" = stt_gap(tab[, "Std.Error"], se[rownames(tab)]) < 1e-10,
					"standard errors finite, not negative" = all(is.finite(tab[, "Std.Error"]) & tab[, "Std.Error"] >= 0)
				)
			}, is_fit),
		m("summary intervals are confint()", function(fit, st) list(s = summary(fit)$coefficients, ci = confint(fit)),
			function(v, fit, st) {
				ci = v$ci[rownames(v$s), , drop = FALSE]
				stt_need("the interval columns of summary() equal confint()" = stt_gap(v$s[, 3:4], ci) < 1e-12)
			}, is_fit),
		# coefficients
		m("coef", function(fit, st) coef(fit),
			function(v, fit, st) stt_need("named, finite" = !is.null(names(v)) && !anyNA(names(v)) && all(is.finite(v)),
				"names of vcov()" = identical(names(v), rownames(vcov(fit)))), is_fit),
		m("vcov", function(fit, st) vcov(fit),
			function(v, fit, st) stt_need(
				"names of coef()" = identical(dimnames(v), list(names(coef(fit)), names(coef(fit)))),
				"symmetric" = isSymmetric(unname(v), tol = 1e-10),
				"variances finite, not negative" = all(is.finite(diag(v)) & diag(v) >= 0)), is_fit),
		m("confint", function(fit, st) confint(fit),
			function(v, fit, st) {
				bad = stt_als_coef_need(v, fit)
				if (is.null(fit$bootstrap)) {
					se = sqrt(diag(vcov(fit)))
					bad = c(bad, stt_need("Wald interval of vcov()" = stt_gap(v, cbind(coef(fit) - qnorm(0.975) * se, coef(fit) + qnorm(0.975) * se)) < 1e-10))
				}
				bad
			}, is_fit),
		m("confint parm name", function(fit, st) { p = tail(names(coef(fit)), 1); list(one = confint(fit, parm = p), all = confint(fit), p = p) },
			function(v, fit, st) stt_need("one row, that of the full table" = identical(rownames(v$one), v$p) && stt_gap(v$one, v$all[v$p, , drop = FALSE]) == 0), is_fit),
		m("confint parm index", function(fit, st) list(one = confint(fit, parm = 1L), all = confint(fit)),
			function(v, fit, st) stt_need("first row of the full table" = nrow(v$one) == 1L && stt_gap(v$one, v$all[1, , drop = FALSE]) == 0), is_fit),
		m("confint level 0.9", function(fit, st) list(a = confint(fit, level = 0.9), b = confint(fit)),
			function(v, fit, st) stt_need("named by the coefficients" = identical(rownames(v$a), names(coef(fit))),
				"inside the 95% interval" = all(v$a[, 1] >= v$b[, 1] - 1e-12 & v$a[, 2] <= v$b[, 2] + 1e-12, na.rm = TRUE),
				"ordered" = all(v$a[, 1] <= v$a[, 2], na.rm = TRUE)), is_fit),
		# cell outputs
		m("predict response", function(fit, st) predict(fit, type = "response"),
			function(v, fit, st) c(stt_als_cell_need(v, fit, st, "mean", "mean"),
				stt_need("equals fitted()" = stt_als_eq(v, fitted(fit), 0))), is_fit),
		m("predict link", function(fit, st) predict(fit, type = "link"),
			function(v, fit, st) c(stt_als_cell_need(v, fit, st, "mean"),
				stt_need("equals the stored predictor fit$EZ" = stt_gap(stt_als_off(v, fit), stt_als_off(stt_als_ez(fit), fit)) < 1e-10)), is_fit),
		m("predict plug_in TRUE", function(fit, st) predict(fit, type = "response", plug_in = TRUE),
			function(v, fit, st) c(stt_als_cell_need(v, fit, st, "mean", "mean"),
				stt_need("the stored plug-in values fit$fitted" = stt_gap(stt_als_off(v, fit), stt_als_off(fit$fitted, fit)) < 1e-10)), is_fit),
		m("predict plug_in FALSE", function(fit, st) predict(fit, type = "response", plug_in = FALSE),
			function(v, fit, st) c(stt_als_cell_need(v, fit, st, "mean", "mean"),
				stt_need("equals fitted(plug_in = FALSE)" = stt_als_eq(v, fitted(fit, plug_in = FALSE), 0))), is_fit),
		m("predict newdata (the fitted design)", function(fit, st) predict(fit, newdata = stt_als_newdata(st)),
			function(v, fit, st) c(stt_als_cell_need(v, fit, st, "mean", "mean"),
				stt_need("equals predict() without newdata" = stt_gap(stt_als_obs_only(v, fit, st), stt_als_obs_only(predict(fit), fit, st)) < 1e-10)), stt_als_xdyad),
		# unnamed covariates on the data's actors are placed on the data's grid as given (R14)
		m("predict newdata unnamed (the data's actor grid)", function(fit, st) predict(fit, newdata = stt_als_unname(stt_als_newdata(st))),
			function(v, fit, st) c(stt_als_cell_need(v, fit, st, "mean", "mean"),
				stt_need("equals predict() without newdata" = stt_gap(stt_als_obs_only(v, fit, st), stt_als_obs_only(predict(fit), fit, st)) < 1e-10)), stt_als_xdyad),
		# a list named by the fit's periods is placed by period name (R14)
		m("predict newdata, periods in another order", function(fit, st) predict(fit, newdata = rev(stt_als_newdata(st))),
			function(v, fit, st) c(stt_als_cell_need(v, fit, st, "mean", "mean"),
				stt_need("equals predict() without newdata" = stt_gap(stt_als_obs_only(v, fit, st), stt_als_obs_only(predict(fit), fit, st)) < 1e-10)),
			function(st) stt_als_xdyad(st) && is.list(st$props$d$X) && length(unique(names(st$props$d$X))) > 1),
		m("predict newdata link (covariate + 1)", function(fit, st) predict(fit, newdata = stt_als_newdata(st, 1), type = "link"),
			function(v, fit, st) {
				bd =fit$beta[seq_len(dim(fit$X)[3])]
				# on the cells the data observe (a slice on the actors of its period gives no other)
				d0 = stt_als_obs_only(predict(fit, type = "link"), fit, st)
				d1 = Map(function(a, b) a - b - sum(bd), stt_als_obs_only(v, fit, st), d0)
				c(stt_als_cell_need(v, fit, st, "mean"),
					stt_need("moves the predictor by the dyadic coefficient" = all(abs(unlist(d1)) < 1e-8, na.rm = TRUE)))
			}, stt_als_xdyad),
		m("fitted", function(fit, st) fitted(fit),
			function(v, fit, st) stt_als_cell_need(v, fit, st, "mean", "mean"), is_fit),
		m("fitted plug_in TRUE", function(fit, st) fitted(fit, plug_in = TRUE),
			function(v, fit, st) c(stt_als_cell_need(v, fit, st, "mean", "mean"),
				stt_need("the stored fit$fitted" = stt_als_eq(v, if (isTRUE(fit$longitudinal)) stt_als_cut(fit$fitted, fit) else fit$fitted[[1]], 0))), is_fit),
		m("fitted plug_in FALSE", function(fit, st) fitted(fit, plug_in = FALSE),
			function(v, fit, st) stt_als_cell_need(v, fit, st, "mean", "mean"), is_fit),
		m("residuals", function(fit, st) residuals(fit),
			function(v, fit, st) c(stt_als_cell_need(v, fit, st, "residual"),
				stt_need("the data minus fitted()" = stt_gap(v, Map(`-`, stt_als_cut(stt_als_y(fit, st), fit), stt_als_list(fitted(fit)))) < 1e-10)), is_fit),
		m("residuals plug_in TRUE", function(fit, st) residuals(fit, plug_in = TRUE),
			function(v, fit, st) c(stt_als_cell_need(v, fit, st, "residual"),
				stt_need("the data minus fitted(plug_in = TRUE)" = stt_gap(v, Map(`-`, stt_als_cut(stt_als_y(fit, st), fit), stt_als_list(fitted(fit, plug_in = TRUE)))) < 1e-10)), is_fit),
		m("residuals working", function(fit, st) residuals(fit, type = "working"),
			function(v, fit, st) {
				# the working residual of a glm, (y - mu) / (dmu / deta), at the predictor of predict(type = "link")
				eta = stt_als_list(predict(fit, type = "link")); mu = stt_als_list(predict(fit, plug_in = TRUE))
				lk = if (is.null(fit$link)) "probit" else fit$link
				d = switch(fit$family, normal = lapply(eta, function(e) 1),
					binary = if (identical(lk, "logit")) lapply(mu, function(p) p * (1 - p)) else lapply(eta, dnorm),
					poisson = mu)
				w = Map(function(y, m, dd) (y - m) / dd, stt_als_cut(stt_als_y(fit, st), fit), mu, d)
				c(stt_als_cell_need(v, fit, st, "residual"),
					stt_need("(y - mu) / (dmu / deta) at predict(type = \"link\")" = stt_gap(v, w) < 1e-8),
					if (identical(fit$family, "normal")) stt_need("those of type response for a normal fit" = stt_gap(v, residuals(fit)) < 1e-10))
			}, is_fit),
		m("linear predictor is the sum of its parts", function(fit, st) {
				X = fit$X; tt = dim(fit$Y)[3]
				lapply(seq_len(tt), function(k) {
					xb = matrix(fit$mu, dim(fit$Y)[1], dim(fit$Y)[2])
					for (j in seq_len(dim(X)[3])) xb = xb + fit$beta[j] * X[, , j, k]
					uv = if (!is.null(fit$UVPM) && fit$R > 0) fit$UVPM else 0
					# node covariates enter as the prior means of the effects (fit$W_row, fit$W_col)
					wr = if (length(fit$W_row) && ncol(fit$W_row)) drop(fit$W_row %*% fit$beta[colnames(fit$W_row)]) else 0
					wc = if (length(fit$W_col) && ncol(fit$W_col)) drop(fit$W_col %*% fit$beta[colnames(fit$W_col)]) else 0
					xb + outer(fit$a + wr, fit$b + wc, "+") + uv
				})
			},
			function(v, fit, st) stt_need("mu + X beta + W gamma + a + b + UVPM equals fit$EZ" = stt_gap(stt_als_off(v, fit), stt_als_off(fit$EZ, fit)) < 1e-8), is_fit),
		m("simulate seed", function(fit, st) list(simulate(fit, nsim = 2, seed = 1), simulate(fit, nsim = 2, seed = 1)),
			function(v, fit, st) {
				s = v[[1]]
				bad = stt_need("the same seed gives the same networks" = identical(v[[1]], v[[2]]),
					"class ame.sim with nsim networks" = inherits(s, "ame.sim") && length(s$Y) == 2L,
					# as fitted() of a panel fit, of one period too
					"a panel replicate is a list of periods" = !isTRUE(fit$longitudinal) || all(vapply(s$Y, is.list, TRUE)))
				if (length(bad)) return(bad)
				unique(unlist(lapply(s$Y, function(y) stt_als_cell_need(y, fit, st, "sim", "data"))))
			}, is_fit),
		m("simulate posterior", function(fit, st) list(simulate(fit, nsim = 2, seed = 1, posterior = TRUE), simulate(fit, nsim = 2, seed = 1, posterior = TRUE)),
			function(v, fit, st) {
				s = v[[1]]
				bad = stt_need("the same seed gives the same networks" = identical(v[[1]], v[[2]]),
					"class ame.sim with nsim networks" = inherits(s, "ame.sim") && length(s$Y) == 2L,
					"method approximate posterior" = identical(s$method, "approximate posterior"))
				if (length(bad)) return(bad)
				unique(unlist(lapply(s$Y, function(y) stt_als_cell_need(y, fit, st, "sim", "data"))))
			}, is_fit),
		m("nobs", function(fit, st) nobs(fit),
			function(v, fit, st) {
				o = sum(unlist(stt_als_cells(fit, st)$obs))
				stt_need("the number of observed cells of the data" = length(v) == 1L && (v == o || (isTRUE(fit$symmetric) && v == o / 2)))
			}, is_fit),
		# broom and plots
		m("tidy", function(fit, st) tidy(fit),
			function(v, fit, st) {
				se = sqrt(diag(vcov(fit)))
				ci = confint(fit)
				stt_need("columns of the help page" = all(c("term", "estimate", "std.error", "statistic", "p.value", "conf.low", "conf.high", "se_source") %in% names(v)),
					"one row per coefficient, in order" = identical(as.character(v$term), names(coef(fit))),
					"estimates are coef()" = stt_gap(v$estimate, coef(fit)) == 0,
					"standard errors of vcov()" = stt_gap(v$std.error, se) < 1e-10,
					"intervals of confint()" = stt_gap(cbind(v$conf.low, v$conf.high), ci[names(coef(fit)), , drop = FALSE]) < 1e-10,
					"p-values in [0, 1]" = all(v$p.value >= 0 & v$p.value <= 1))
			}, is_fit),
		m("tidy conf.int FALSE", function(fit, st) tidy(fit, conf.int = FALSE),
			function(v, fit, st) stt_need("no interval columns" = !any(c("conf.low", "conf.high") %in% names(v)),
				"one row per coefficient" = identical(as.character(v$term), names(coef(fit)))), is_fit),
		m("tidy conf.level 0.9", function(fit, st) tidy(fit, conf.level = 0.9),
			function(v, fit, st) stt_need("intervals of confint(level = 0.9)" = stt_gap(cbind(v$conf.low, v$conf.high), confint(fit, level = 0.9)[names(coef(fit)), , drop = FALSE]) < 1e-10), is_fit),
		m("glance", function(fit, st) glance(fit),
			function(v, fit, st) stt_need("one row" = nrow(v) == 1L,
				"columns of the help page" = all(c("nobs", "n_actors", "n_periods", "family", "mode", "R", "converged", "iterations", "se_source") %in% names(v)),
				"nobs is nobs()" = isTRUE(v$nobs == nobs(fit)), "R is the fit's" = isTRUE(v$R == fit$R),
				"periods of the fit" = isTRUE(v$n_periods == dim(fit$Y)[3])), is_fit),
		m("autoplot beta", function(fit, st) stt_render(ggplot2::autoplot(fit)), applies = is_fit),
		m("autoplot uv", function(fit, st) stt_render(ggplot2::autoplot(fit, which = "uv")), applies = is_fit),
		m("autoplot ab", function(fit, st) stt_render(ggplot2::autoplot(fit, which = "ab")), applies = is_fit),
		m("plot", function(fit, st) { v = NULL; list(pages = stt_pages(function() v <<- plot(fit)), value = v) },
			function(v, fit, st) stt_need("returns the fit, or the gof figure of a fit with no history (help page)" =
				if (length(fit$dev_history)) identical(v$value, fit) else inherits(v$value, "gg"), "plot() draws a page itself" = v$pages >= 1L), is_fit),
		# plot(which =) of every panel, as the panel's own function; another argument refused with its class (R52)
		m("plot, which = every panel", function(fit, st) stt_plot_panels(fit, list(convergence = function(f) plot(f), gof = function(f) gof_plot(f),
				effects = function(f) stt_effect_figures(f), positions = function(f) uv_plot(f)),
				lacks = c(convergence = !length(fit$dev_history), effects = !lame:::.fit_has_additive(fit), positions = !lame:::.fit_has_positions(fit))),
			function(v, fit, st) stt_need("each panel as its own function" = !length(v)), is_fit),
		m("plot, another argument", function(fit, st) stt_plot_other_argument(fit),
			function(v, fit, st) stt_need("refused with class lame_plot_argument" = "lame_plot_argument" %in% v)),
		m("boot autoplot", function(fit, st) list(a = ggplot2::autoplot(stt_als_bt(fit)), p = plot(stt_als_bt(fit))),
			function(v, fit, st) stt_need("the same ggplot as plot()" = inherits(v$a, "ggplot") && identical(v$a$data, v$p$data)), stt_als_boot),
		m("boot plot", function(fit, st) stt_plot_other_argument(stt_als_bt(fit)),
			function(v, fit, st) stt_need("another argument refused, class lame_plot_argument" = "lame_plot_argument" %in% v), stt_als_boot),
		# a fit made inside a function, from the arguments it carries (R49): update() is not refused
		m("update, fit made inside a function", function(fit, st) stt_in_function_update(fit),
			function(v, fit, st) stt_in_function_same(v, fit), is_fit, conditions = unlist(stt_als_cond)),
		m("logLik", function(fit, st) logLik(fit), applies = is_fit),
		m("loo", function(fit, st) lame::loo(fit), applies = is_fit),
		m("waic", function(fit, st) lame::waic(fit), applies = is_fit),
		m("as_draws", function(fit, st) lame::as_draws(fit),
			function(v, fit, st) stt_need("a column per coefficient" = all(names(coef(fit)) %in% colnames(v))), is_fit),
		m("latent_positions", function(fit, st) latent_positions(fit), conditions = "no latent positions .*returning an empty table",
			function(v, fit, st) {
				R = as.integer(fit$R)
				cols = c("actor", "dimension", "time", "value", "posterior_sd", "type")
				if (R == 0L) return(stt_need("zero rows with the columns of the help page" = nrow(v) == 0L && all(cols %in% names(v))))
				U = fit$U; V = if (isTRUE(fit$symmetric)) NULL else fit$V
				n = nrow(U) * R + if (is.null(V)) 0 else nrow(V) * R
				u = v[v$type == "U", ]
				stt_need("columns of the help page" = all(cols %in% names(v)),
					"one row per actor and dimension" = nrow(v) == n,
					"actors of the fit" = setequal(u$actor, rownames(U)),
					"values of fit$U" = stt_gap(u$value[order(u$dimension, match(u$actor, rownames(U)))], as.vector(U)) < 1e-10,
					"posterior sds finite, not negative" = all(is.finite(v$posterior_sd) & v$posterior_sd >= 0))
			}, is_fit),
		m("latent_similarity row", function(fit, st) latent_similarity(fit, "row"),
			function(v, fit, st) stt_need("symmetric over the row actors" = isSymmetric(unname(v)) && identical(rownames(v), rownames(fit$U)),
				"in [-1, 1]" = all(abs(v) <= 1 + 1e-12)), is_fit),
		m("latent_similarity col", function(fit, st) latent_similarity(fit, "col"),
			function(v, fit, st) stt_need("symmetric over the column actors" = isSymmetric(unname(v)) &&
				identical(rownames(v), rownames(if (isTRUE(fit$symmetric)) fit$U else fit$V)),
				"in [-1, 1]" = all(abs(v) <= 1 + 1e-12)), is_fit),
		m("uv_plot circle", function(fit, st) stt_render(uv_plot(fit)), applies = is_fit),
		m("uv_plot biplot", function(fit, st) stt_render(uv_plot(fit, layout = "biplot")), applies = is_fit),
		m("uv_plot heatmap", function(fit, st) stt_render(uv_plot(fit, layout = "heatmap")), applies = is_fit),
		m("uv_plot heatmap row", function(fit, st) stt_render(uv_plot(fit, layout = "heatmap", nodes = "row")), applies = is_fit),
		m("uv_plot circle col", function(fit, st) stt_render(uv_plot(fit, nodes = "col")),
			applies = function(st) is_fit(st) && !stt_als_sym(st)),
		m("ab_plot", function(fit, st) stt_render(ab_plot(fit)), applies = is_fit),
		m("ab_plot.ame_als receiver", function(fit, st) stt_render(ab_plot.ame_als(fit, effect = "receiver")), applies = is_fit),
		m("ab_plot.ame_als both top_n", function(fit, st) stt_render(ab_plot.ame_als(fit, effect = "both", top_n = 3)), applies = is_fit),
		m("gof_plot", function(fit, st) stt_render(gof_plot(fit, nsim = 20, seed = 1)), applies = is_fit),
		m("gof", function(fit, st) gof(fit, nsim = 10, verbose = FALSE),
			function(v, fit, st) stt_need("nsim + 1 rows" = is.matrix(v) && nrow(v) == 11L,
				"finite" = all(is.finite(v)),
				"replicates from the approximate posterior" = identical(attr(v, "replication_method"), "approximate posterior")), is_fit),
		# a panel's replicates are simulate(posterior = TRUE) (?gof_temporal)
		stt_method("gof_temporal", function(fit, st) gof_temporal(fit, n_rep = 20, seed = 1), applies = function(st) is_fit(st) && stt_als_panel(st),
			check = function(v, fit, st) stt_need(
				"the statistic chosen" = is.character(v$stat) && length(v$stat) == 1L,
				# a statistic observed in fewer than two periods has no trend: not estimated, NA (?gof_temporal)
				"one slope per replicate" = length(v$slope_rep) == 20L && (all(is.finite(v$slope_rep)) || isTRUE(v$degenerate)),
				"a two-sided predictive value in [0, 1]" = (is.na(v$p_pp) && isTRUE(v$degenerate)) || (is.finite(v$p_pp) && v$p_pp >= 0 && v$p_pp <= 1)),
			# a statistic observed in one period only has no trend (?gof_temporal)
			conditions = stt_als_cond$one_period),
		m("reconstruct_EZ", function(fit, st) reconstruct_EZ(fit),
			function(v, fit, st) stt_need("the stored predictor" = stt_gap(stt_als_off(v, fit), stt_als_off(stt_als_ez(fit), fit)) < 1e-10), is_fit),
		m("reconstruct_UVPM", function(fit, st) reconstruct_UVPM(fit),
			function(v, fit, st) stt_need("the stored product" = stt_gap(v, fit$UVPM) < 1e-10), is_fit),
		m("prior_summary", function(fit, st) prior_summary(fit), function(v, fit, st) stt_need("returns the fit" = identical(v, fit)), is_fit),
		m("trace_plot", function(fit, st) stt_render(trace_plot(fit)), applies = is_fit),
		m("compute_mcmc_diagnostics", function(fit, st) compute_mcmc_diagnostics(fit), applies = is_fit),
		# static positions need no alignment: align is refused (s3ada80cd)
		m("latent_positions align", function(fit, st) tryCatch(latent_positions(fit, align = TRUE), lame_latent_align = function(e) e),
			function(v, fit, st) stt_need("refused (latent_positions help)" = inherits(v, "lame_latent_align")),
			function(st) stt_als_fit(st) && stt_als_rank(st) > 0),
		m("procrustes_align", function(fit, st) procrustes_align(fit),
			function(v, fit, st) stt_need("the positions of the fit" = stt_gap(if (is.list(v)) v$U else v, fit$U) < 1e-10), is_fit,
			conditions = "static .*No alignment needed"),
		m("evaluate_heldout", function(fit, st) {
				ex = stt_als_cells(fit, st)
				# a panel whose actors enter and leave is predicted on each period's own actors
				mk = Map(function(o, y) { dimnames(o) = dimnames(y); o }, ex$obs, ex$y)
				y = if (ex$panel) stt_als_cut(ex$y, fit) else ex$y[[1]]
				mk = if (ex$panel) stt_als_cut(mk, fit) else mk[[1]]
				evaluate_heldout(y, predict(fit, type = "response"), mk, family = fit$family, fit = fit)
			},
			function(v, fit, st) stt_need("one row" = is.data.frame(v) && nrow(v) == 1L,
				"n_eval the observed cells" = isTRUE(v$n_eval == sum(unlist(stt_als_cells(fit, st)$obs))),
				"scores finite" = all(vapply(v[setdiff(names(v), "n_eval")], function(z) all(is.finite(z)), logical(1)))), is_fit),
		# the fast route's own functions
		m("als_start_vals", function(fit, st) als_start_vals(fit),
			function(v, fit, st) stt_need("a list" = is.list(v) && length(v) > 0L), is_fit),
		m("als_start_vals into a short sampler", function(fit, st) stt_als_sampler(fit, st),
			function(v, fit, st) stt_need("a sampler fit" = inherits(v, c("ame", "lame"))), is_fit,
			# the sampler's documented messages on these data (ame.Rd: Y; lame.Rd: rho on panels with few mutual dyads;
			# als_start_vals.Rd: dimensions that vary across periods)
			conditions = c(unlist(stt_als_cond[c("dropped", "one_sided", "covna")]), "mutual dyads.*absence of mutual ties",
				"Network dimensions vary across time periods.*aligned by names")),
		m("ame_als_bootstrap", function(fit, st) ame_als_bootstrap(fit, R = 40, seed = 1, verbose = FALSE),
			function(v, fit, st) stt_need("class boot_ame" = inherits(v, "boot_ame"),
				"the coefficients of the fit" = identical(names(coef(v)), names(coef(fit))) && stt_gap(coef(v), coef(fit)) < 1e-12), is_fit),
		m("ame_als_refit", function(fit, st) ame_als_refit(fit),
			function(v, fit, st) stt_need("an ame_als fit" = inherits(v, "ame_als"),
				"same coefficients and rank" = identical(names(coef(v)), names(coef(fit))) && identical(v$R, fit$R)), is_fit),
		# R50: update() is the evaluation of the call it returns (a refit from the stored call, not warm)
		# ame() has no iteration budget: update() of its fit refuses max_iter with its class
		m("update max_iter", function(fit, st) if (identical(fit$call[[1L]], as.name("ame"))) {
				tryCatch({update(fit, max_iter = 30); "not refused"}, lame_update_argument = function(e) "lame_update_argument")
			} else list(v = update(fit, max_iter = 30), r = eval(update(fit, max_iter = 30, evaluate = FALSE), st$props$env)),
			function(v, fit, st) if (is.character(v)) stt_need("a fit of ame(): refused, class lame_update_argument" = identical(v, "lame_update_argument")) else
				stt_need("same class" = identical(class(v$v), class(fit)),
				"the evaluation of the call update() returns" = stt_gap(coef(v$v), coef(v$r)) < 1e-10), is_fit, conditions = unlist(stt_als_cond)),
		m("update cold R 0", function(fit, st) eval(quote(update(fit, R = 0)), list2env(list(fit = fit), parent = st$props$env)),
			# R_row and R_col of the saved call set the rank in place of R (?lame)
			function(v, fit, st) stt_need("same class, rank 0 (or that of the saved R_row and R_col)" = identical(class(v), class(fit)) &&
				identical(as.integer(v$R), if (is.null(fit$call$R_row)) 0L else as.integer(min(fit$call$R_row, fit$call$R_col))),
				"same coefficients" = identical(names(coef(v)), names(coef(fit))),
				"the data of the fit" = identical(dimnames(v$Y), dimnames(fit$Y)) && identical(is.na(v$Y), is.na(fit$Y))), is_fit,
			# a refit from the stored call says what the fitting call said about the data
			conditions = unlist(stt_als_cond[c("density", "dropped", "one_sided", "covna", "degenerate", "block", "rank_pair", "empty_period")])),
		# the saved call names d, which now holds other data: refused (R11, ?update.ame_als)
		# the saved call names d, which now holds other data: the refit is on the data the fit carries (R49, ?update.ame_als)
		m("update, the data name holds other data", function(fit, st) eval(quote(update(fit, R = 0)),
			list2env(list(fit = fit, d = stt_als_other(st$props$d)), parent = st$props$env)),
			function(v, fit, st) stt_need("the data of the fit" = identical(dimnames(v$Y), dimnames(fit$Y)) && identical(is.na(v$Y), is.na(fit$Y)) &&
				stt_gap(v$Y, fit$Y) < 1e-12), is_fit,
			conditions = unlist(stt_als_cond[c("density", "dropped", "one_sided", "covna", "degenerate", "block", "rank_pair", "empty_period")])),
		m("update evaluate FALSE", function(fit, st) update(fit, R = 0, evaluate = FALSE),
			function(v, fit, st) stt_need("the call with R = 0" = is.call(v) && identical(v$R, 0)), is_fit),
		m("round trip saveRDS", function(fit, st) {
				p = tempfile(fileext = ".rds")
				on.exit(unlink(p))
				saveRDS(fit, p); g = readRDS(p)
				list(a = utils::capture.output(print(fit)), b = utils::capture.output(print(g)),
					pa = predict(fit), pb = predict(g), sa = simulate(fit, seed = 3), sb = simulate(g, seed = 3))
			},
			function(v, fit, st) stt_need("same print" = identical(v$a, v$b), "same prediction" = identical(v$pa, v$pb),
				"same seeded simulation" = identical(v$sa, v$sb)), is_fit),
		# bootstrap objects (the boot_ame of a state, or the one attached to its fit)
		m("boot print", function(fit, st) print(stt_als_bt(fit)),
			function(v, fit, st) stt_need("returns the object" = identical(v, stt_als_bt(fit))), stt_als_boot),
		m("boot summary printed", function(fit, st) print(summary(stt_als_bt(fit))), applies = stt_als_boot),
		m("boot $ exact", function(fit, st) list(b = stt_exact_dollar(stt_als_bt(fit)), s = stt_exact_dollar(stt_summary_or_null(stt_als_bt(fit)))),
			function(v, fit, st) c(stt_exact_dollar_check(v$b, fit, st), stt_exact_dollar_check(v$s, fit, st)), stt_als_boot),
		m("boot coef", function(fit, st) coef(stt_als_bt(fit)),
			function(v, fit, st) {
				bt = stt_als_bt(fit)
				stt_need("named by param_names" = identical(names(v), bt$param_names), "finite" = all(is.finite(v)),
					"the coefficients of the fit" = inherits(fit, "boot_ame") || (identical(names(v), names(coef(fit))) && stt_gap(v, coef(fit)) < 1e-12))
			}, stt_als_boot),
		m("boot glance", function(fit, st) glance(stt_als_bt(fit)),
			function(v, fit, st) {
				bt = stt_als_bt(fit)
				stt_need("one row" = is.data.frame(v) && nrow(v) == 1L, "the replicates used" = identical(v$valid, bt$n_valid), "the type" = identical(v$type, bt$type))
			}, stt_als_boot),
		# a bootstrap made by ame_als_bootstrap() reruns from its call; one made inside a fit is updated through the fit (R137)
		m("boot update", function(fit, st) update(stt_als_bt(fit), evaluate = FALSE),
			function(v, fit, st) stt_need("a call to ame_als_bootstrap()" = is.call(v) && identical(v[[1L]], quote(lame::ame_als_bootstrap))), stt_als_boot),
		# confint() of a fit with a bootstrap passes which = to the bootstrap, and a variance name in parm
		# gives its bootstrap interval (R16)
		m("confint which vc", function(fit, st) list(v = confint(fit, which = "vc"), b = confint(fit$bootstrap, which = "vc")),
			function(v, fit, st) stt_need("the intervals of the bootstrap" = identical(v$v, v$b)),
			function(st) stt_als_fit(st) && stt_als_boot(st)),
		# one interval per variance row: the summary of a fit with a bootstrap shows the bootstrap's (R145)
		m("summary vc is confint vc", function(fit, st) list(s = summary(fit)$VC_table, ci = confint(fit, which = "vc")),
			function(v, fit, st) {
				if (is.null(v$s)) return(stt_need("no interval shown" = TRUE))
				r = intersect(rownames(v$s), rownames(v$ci)[is.finite(v$ci[, 1]) & is.finite(v$ci[, 2])])
				stt_need("the rows the summary says it took" = identical(attr(v$s, "boot_rows"), r),
					"the same intervals" = !length(r) || stt_gap(unname(v$s[r, 3:4, drop = FALSE]), unname(v$ci[r, , drop = FALSE])) < 1e-12)
			}, function(st) stt_als_fit(st) && stt_als_boot(st)),
		m("confint parm va", function(fit, st) list(v = confint(fit, parm = "va"), all = confint(fit$bootstrap, which = "all")),
			function(v, fit, st) stt_need("the va row of the bootstrap" = nrow(v$v) == 1 && stt_gap(unname(v$v), unname(v$all["va", , drop = FALSE])) < 1e-12),
			function(st) stt_als_fit(st) && stt_als_boot(st) && "va" %in% names(st$fit$VC)),
		m("confint parm va, no bootstrap", function(fit, st) confint(fit, parm = "va"),
			function(v, fit, st) stt_need("refused" = FALSE), function(st) stt_als_fit(st) && !stt_als_boot(st)),
		# a warm refit on the data given as a list of periods is the refit on the fit's own data (R12)
		m("update Y_new, the data as given", function(fit, st) list(v = update(fit, Y_new = st$props$d$Y), r = eval(update(fit, Y_new = st$props$d$Y, evaluate = FALSE), list2env(list(st = st), parent = st$props$env))),
			function(v, fit, st) stt_need("the evaluation of the call update() returns" = stt_gap(coef(v$v), coef(v$r)) < 1e-10),
			function(st) stt_als_fit(st) && !isTRUE(st$props$boot) && !is.null(st$props$d$Y), conditions = unlist(stt_als_cond)),
		m("boot vcov", function(fit, st) vcov(stt_als_bt(fit)),
			function(v, fit, st) {
				bt = stt_als_bt(fit)
				stt_need("names of coef()" = identical(dimnames(v), list(bt$param_names, bt$param_names)),
					"symmetric" = isSymmetric(unname(v), tol = 1e-10),
					"variances finite, not negative" = all(is.finite(diag(v)) & diag(v) >= 0),
					"squares of the reported standard errors" = stt_gap(sqrt(diag(v)), tidy(bt)$std.error) < 1e-10)
			}, stt_als_boot),
		m("boot confint", function(fit, st) confint(stt_als_bt(fit)),
			function(v, fit, st) {
				bt = stt_als_bt(fit)
				stt_need("rows of every channel" = nrow(v) >= length(bt$param_names), "ordered" = all(v[, 1] <= v[, 2], na.rm = TRUE),
					"coefficient rows first" = identical(rownames(v)[seq_along(bt$param_names)], bt$param_names))
			}, stt_als_boot),
		m("boot confint beta", function(fit, st) confint(stt_als_bt(fit), which = "beta"),
			function(v, fit, st) {
				bt = stt_als_bt(fit)
				ti = tidy(bt)
				stt_need("one row per coefficient" = identical(rownames(v), bt$param_names), "ordered, finite" = all(is.finite(v)) && all(v[, 1] <= v[, 2]),
					"the intervals of tidy()" = stt_gap(v, cbind(ti$conf.low, ti$conf.high)) < 1e-10)
			}, stt_als_boot),
		m("boot confint vc", function(fit, st) confint(stt_als_bt(fit), which = "vc"),
			function(v, fit, st) stt_need("ordered" = all(v[, 1] <= v[, 2], na.rm = TRUE), "rows" = nrow(v) > 0L,
				"no negative variance" = all(v[intersect(c("va", "vb", "ve"), rownames(v)), ] >= 0, na.rm = TRUE)), stt_als_boot),
		m("boot confint a", function(fit, st) confint(stt_als_bt(fit), which = "a"),
			function(v, fit, st) stt_need("one row per row actor" = nrow(v) == length(stt_als_bt(fit)$point_a),
				"ordered, finite" = all(is.finite(v)) && all(v[, 1] <= v[, 2])), stt_als_boot),
		m("boot confint b", function(fit, st) confint(stt_als_bt(fit), which = "b"),
			function(v, fit, st) stt_need("ordered, finite" = all(is.finite(v)) && all(v[, 1] <= v[, 2])), stt_als_boot),
		m("boot confint U", function(fit, st) confint(stt_als_bt(fit), which = "U"),
			function(v, fit, st) {
				bt = stt_als_bt(fit)
				n = if (is.null(bt$point_U)) 0L else length(bt$point_U)
				stt_need("one row per actor and kept dimension" = nrow(v) == n, "ordered, finite" = all(is.finite(v)) && all(v[, 1] <= v[, 2]))
			}, stt_als_boot),
		m("boot confint V", function(fit, st) confint(stt_als_bt(fit), which = "V"),
			function(v, fit, st) {
				bt = stt_als_bt(fit)
				n = if (is.null(bt$point_V)) 0L else length(bt$point_V)
				stt_need("one row per actor and kept dimension" = nrow(v) == n, "ordered, finite" = all(is.finite(v)) && all(v[, 1] <= v[, 2]))
			}, stt_als_boot),
		# the eigenvalues of a symmetric model, the channel it has in place of b and V
		m("eigenvalue sd and interval", function(fit, st) list(L = fit[["L"]], sd = fit[["L_sd"]], ci = fit[["L_ci"]]),
			function(v, fit, st) stt_need("one sd per reported eigenvalue" = is.null(v$sd) || length(v$sd) == length(v$L),
				"one interval row per reported eigenvalue" = is.null(v$ci) || NROW(v$ci) == length(v$L)),
			stt_als_sym),
		m("boot confint L", function(fit, st) confint(stt_als_bt(fit), which = "L"),
			function(v, fit, st) {
				bt = stt_als_bt(fit)
				stt_need("one row per kept eigenvalue" = nrow(v) == length(bt$point_L) && nrow(v) > 0L,
					"ordered, finite" = all(is.finite(v)) && all(v[, 1] <= v[, 2]),
					"the rows of confint()" = stt_gap(v, confint(bt)[rownames(v), , drop = FALSE]) == 0)
			}, function(st) stt_als_boot(st) && stt_als_sym(st)),
		m("boot confint basic level 0.9 parm", function(fit, st) confint(stt_als_bt(fit), parm = 1L, level = 0.9, ci_type = "basic"),
			function(v, fit, st) stt_need("one ordered row" = nrow(v) == 1L && all(v[, 1] <= v[, 2])), stt_als_boot),
		m("boot fitted", function(fit, st) fitted(stt_als_bt(fit)), applies = stt_als_boot),
		m("boot residuals", function(fit, st) residuals(stt_als_bt(fit)), applies = stt_als_boot),
		m("boot predict", function(fit, st) predict(stt_als_bt(fit)), applies = stt_als_boot),
		m("boot simulate", function(fit, st) simulate(stt_als_bt(fit)), applies = stt_als_boot),
		m("boot nobs", function(fit, st) nobs(stt_als_bt(fit)), applies = stt_als_boot),
		m("boot logLik", function(fit, st) logLik(stt_als_bt(fit)), applies = stt_als_boot),
		m("boot loo", function(fit, st) loo(stt_als_bt(fit)), applies = stt_als_boot),
		m("boot waic", function(fit, st) waic(stt_als_bt(fit)), applies = stt_als_boot),
		m("boot latent_positions", function(fit, st) latent_positions(stt_als_bt(fit)), applies = stt_als_boot),
		m("boot as_draws", function(fit, st) as_draws(stt_als_bt(fit)),
			function(v, fit, st) {
				bt = stt_als_bt(fit)
				stt_need("one row per replicate, one column per coefficient" = identical(dim(v), dim(bt$coefs)),
					"columns named as the coefficients" = identical(colnames(bt$coefs), dimnames(v)[[2]]))
			}, stt_als_boot),
		m("boot tidy", function(fit, st) tidy(stt_als_bt(fit)),
			function(v, fit, st) {
				bt = stt_als_bt(fit)
				stt_need("columns of the help page" = all(c("term", "estimate", "std.error", "statistic", "p.value", "conf.low", "conf.high", "se_source") %in% names(v)),
					"one row per coefficient" = identical(as.character(v$term), bt$param_names),
					"estimates are coef()" = stt_gap(v$estimate, coef(bt)) == 0,
					"standard errors finite" = all(is.finite(v$std.error) & v$std.error >= 0))
			}, stt_als_boot),
		m("bootstrap fit summary standard errors", function(fit, st) summary(fit)$coefficients,
			function(v, fit, st) stt_need("the bootstrap's" = stt_gap(v[, "Std.Error"], tidy(fit$bootstrap)$std.error[match(rownames(v), fit$bootstrap$param_names)]) < 1e-10),
			function(st) stt_als_boot(st) && stt_als_fit(st))
	)
}

# refusals ----------------------------------------------------------------------------------------

stt_refusals_als = function() {
	st = stt_states_als()
	nm = vapply(st, `[[`, "", "name")
	fits = nm[vapply(st, function(s) identical(s$props$cls, "fit"), logical(1))]
	boots = nm[vapply(st, function(s) isTRUE(s$props$boot), logical(1))]
	r0 = nm[vapply(st, function(s) isTRUE(s$props$R0), logical(1))]
	no_boot = setdiff(fits, boots)
	refit = nm[vapply(st, function(s) isTRUE(s$props$refit), logical(1))]
	# the words of the one refusal of a sampler-only function (fast_fit_refusal.R), with what to call instead
	draws = "works on the posterior draws of a sampler fit; this is a fast fit, which has none.*(confint|vcov|simulate|summary|method = \"mcmc\")"
	rows = list(
		stt_refusal(no_boot, "confint parm va, no bootstrap", "Unknown parameter name in .parm.*(which = \"vc\"|Available)",
			"a variance component has an interval from a bootstrap only; the refusal names confint(fit, which = \"vc\") (R16)"),
		stt_refusal(fits, "logLik", "log-likelihood is not defined.*log_marginal|log-likelihood is not defined", "an empirical-Bayes fit has no maximised likelihood"),
		stt_refusal(fits, "loo", "not available for .*ame_als.*method = \"mcmc\"", "no per-iteration log-likelihood"),
		stt_refusal(fits, "waic", "not available for .*ame_als.*method = \"mcmc\"", "no per-iteration log-likelihood"),
		# a trend over periods needs three (?gof_temporal)
		stt_refusal(c("poisson panel R1 one period", "normal two-mode panel, R_row 1 and R_col 2"), "gof_temporal", "needs at least 3; this fit has [12]", "a trend over periods needs three (?gof_temporal)"),
		stt_refusal(no_boot, "as_draws", "bootstrap = N", "a fast fit without a bootstrap has no draws"),
		# sampler-only functions refuse a fast fit with one wording that names what to call instead
		stt_refusal(fits, "trace_plot", draws, "a fast fit has no chain"),
		stt_refusal(fits, "compute_mcmc_diagnostics", draws, "a fast fit has no chains"),
		# a symmetric fit has one set of actor effects: the receiver panel is refused, as on the sampler route (R358)
		stt_refusal(c("normal symmetric R1", "binary symmetric R2", "binary symmetric, some factor columns dropped",
			"binary symmetric, some columns dropped, parametric bootstrap", "poisson symmetric panel R0"),
			"ab_plot.ame_als receiver", "has no receiver \\(b\\) effects", "a symmetric fit has one effect per actor (?ab_plot)"),
		stt_refusal(c("normal symmetric R1", "binary symmetric R2", "binary symmetric, some factor columns dropped",
			"binary symmetric, some columns dropped, parametric bootstrap", "poisson symmetric panel R0"),
			"ab_plot.ame_als both top_n", "has no receiver \\(b\\) effects", "a symmetric fit has one effect per actor (?ab_plot)"),
		# a symmetric model has one effect per actor and no V (R10 F1)
		stt_refusal("binary symmetric, some columns dropped, parametric bootstrap", "boot confint b", "a symmetric model has no",
			"a symmetric model has one effect per actor (a); its bootstrap reports a, va, ve, U and L"),
		stt_refusal("binary symmetric, some columns dropped, parametric bootstrap", "boot confint V", "a symmetric model has no",
			"a symmetric model has one effect per actor (a); its bootstrap reports a, va, ve, U and L"),
		stt_refusal(intersect(boots, fits), "boot update", "made inside its fit.*Update the fit", "a bootstrap made inside a fit has no call of its own (update.boot_ame.Rd)"),
		stt_refusal(boots, "boot fitted", "not defined for a .*boot_ame.*bootstrapped", "a bootstrap has no cells"),
		stt_refusal(boots, "boot residuals", "not defined for a .*boot_ame.*bootstrapped", "a bootstrap has no cells"),
		stt_refusal(boots, "boot predict", "not defined for a .*boot_ame.*bootstrapped", "a bootstrap holds the replicates, not the fit"),
		stt_refusal(boots, "boot simulate", "not defined for a .*boot_ame.*bootstrapped", "a bootstrap holds the replicates, not the fit"),
		stt_refusal(boots, "boot nobs", "not defined for a .*boot_ame.*bootstrapped", "a bootstrap holds the replicates, not the fit"),
		stt_refusal(boots, "boot logLik", "not defined for a .*boot_ame.*bootstrapped", "a bootstrap holds the replicates, not the fit"),
		stt_refusal(boots, "boot loo", "not defined for a .*boot_ame.*bootstrapped", "a bootstrap holds the replicates, not the fit"),
		stt_refusal(boots, "boot waic", "not defined for a .*boot_ame.*bootstrapped", "a bootstrap holds the replicates, not the fit"),
		stt_refusal(boots, "boot latent_positions", "not defined for a .*boot_ame.*bootstrapped", "a bootstrap holds the replicates, not the fit"),
		stt_refusal("normal directed R1 not settled (max_iter 2)", "ame_als_bootstrap", "require a converged original fit.*Refit with a larger iteration budget",
			"a bootstrap needs a settled fit (ame_als.Rd, retirement reason bootstrap)")
	)
	for (s in r0) rows = c(rows, list(
		stt_refusal(s, "latent_similarity row", "R > 0|no multiplicative|R = 0", "no latent term"),
		stt_refusal(s, "latent_similarity col", "R > 0|no multiplicative|R = 0", "no latent term"),
		stt_refusal(s, "uv_plot circle", "R > 0|no multiplicative|R = 0|latent", "no latent term"),
		stt_refusal(s, "uv_plot biplot", "R > 0|no multiplicative|R = 0|latent", "no latent term"),
		stt_refusal(s, "uv_plot heatmap", "R > 0|no multiplicative|R = 0|latent", "no latent term"),
		stt_refusal(s, "uv_plot heatmap row", "R > 0|no multiplicative|R = 0|latent", "no latent term"),
		stt_refusal(s, "uv_plot circle col", "R > 0|no multiplicative|R = 0|latent", "no latent term"),
		stt_refusal(s, "procrustes_align", "No latent positions found.*R > 0", "no latent term"),
		stt_refusal(s, "autoplot uv", "R > 0|no multiplicative|R = 0|latent", "no latent term (?uv_plot)")
	))
	do.call(rbind, rows)
}
