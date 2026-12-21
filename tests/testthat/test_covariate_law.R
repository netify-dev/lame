# the zero of a covariate with a constant coefficient enters nothing. With an intercept in the model (or
# the ranks of an ordinal response) a covariate moved by a constant is the same model, and its fit moves
# the intercept and nothing else. Prior scales read off the design as given broke that: the mean square of
# a covariate far from zero is its squared mean, so the prior of its coefficient narrowed with it. With a
# true slope of 0.5 and a covariate of unit spread,
# - ordinal fits of ame() and lame() gave a slope of 0.03 to 0.12 with the covariate moved by 30 and of 0
#   with it moved by 1000 (one-mode, symmetric and two-mode);
# - two-mode sampler fits gave 0.02 to 0.04 at 1000, and fits with moving effects 0.03 (normal) and 0.003
#   (binary);
# - the binary dynamic fast fit with moving effects gave 0.002.
# The samplers and the dynamic fast route now work on covariates measured from their mean over the
# observed cells and report the intercept for the covariates as given (R/design_centre.R). The law is
# checked mechanically: with the same seed, the chain of x + c is the chain of x with the intercept moved.
#
# Nor does its unit. A covariate given in other units (k x) is the same model with its slope over k, and
# the fit must be that fit: the same chain, the same fast fit, the same predictions and intervals. On
# 1.4.4 `ame()` stopped in a singular solve when a covariate had a standard deviation near 1e8 or two
# covariates differed in scale by as much, the static fast route refused a year beside another covariate
# as "exactly rank-deficient", both fast routes refused any covariate with a standard deviation above
# 1e4, and a nodal covariate that barely moved around a far level cost the fit its intercept. Every
# route now works on covariates in units of their standard deviation over the observed cells (their
# root mean square where the model has no level) and reports the coefficients for the covariates as
# given; the design is tested for rank in those units.

# how the covariates of a moved fit are given: `shift` + `unit` times the covariate (dyadic, row, column)
cl_shift = list(shift = c(d = 1000, r = -40, c = 7), unit = c(d = 1, r = 1, c = 1))
cl_units = list(shift = c(d = 0, r = 0, c = 0), unit = c(d = 1e3, r = 0.01, c = 10))
cl_far = list(shift = c(d = 1e12, r = -40, c = 7), unit = c(d = 1e8, r = 1e-6, c = 1e4))
cl_fit = function(fn, cfg, family = "normal", moved = FALSE, fast = FALSE, by = cl_shift) {
	sp = ll_spec[[cfg]]
	mode = if (isTRUE(sp$symmetric)) "sym" else if (identical(sp$mode, "bipartite")) "bip" else "dir"
	P = ll_panel(0, mode, if (family %in% c("binary", "ordinal")) "normal" else family)
	if (family == "binary") P$Y = lapply(P$Y, function(y) 1 * (y > 1.2))
	if (family == "ordinal") P$Y = lapply(P$Y, function(y) { z = y; z[] = findInterval(y, c(0.3, 1.2, 2.2)); z[is.na(y)] = NA; z })
	if (moved) {
		P$Xd = lapply(P$Xd, function(x) by$shift[["d"]] + by$unit[["d"]] * x)
		P$Xr = lapply(P$Xr, function(x) by$shift[["r"]] + by$unit[["r"]] * x)
		P$Xc = lapply(P$Xc, function(x) by$shift[["c"]] + by$unit[["c"]] * x)
	}
	X = sp$X; sp$X = NULL; if (is.null(X)) X = "d"
	args = c(list(P$Y, family = family, seed = 2, verbose = FALSE), sp)
	args = c(args, if (fast) list(method = "als") else list(burn = 10, nscan = 30, odens = 1, chains = 1, gof = FALSE, plot = FALSE))
	if (is.null(args$R)) args$R = 0
	if (grepl("d", X)) args$Xdyad = P$Xd
	if (grepl("r", X)) args$Xrow = P$Xr
	if (grepl("c", X) && mode != "sym") args$Xcol = P$Xc
	if (fn == "ame") {
		args[[1]] = P$Y[[1]]
		for (k in c("Xdyad", "Xrow", "Xcol")) if (!is.null(args[[k]])) args[[k]] = args[[k]][[1]]
	} else if (!fast) args$prior = list(chain_extensions = 0)
	fit = suppressWarnings(suppressMessages(do.call(fn, args)))
	attr(fit, "cl_sym") = mode == "sym"
	attr(fit, "cl_by") = if (moved) by else list(shift = c(d = 0, r = 0, c = 0), unit = c(d = 1, r = 1, c = 1))
	fit
}
# the constant each coefficient name was moved by (a nodal covariate of a symmetric fit enters twice),
# and the unit it is in
cl_by = function(nm, sym, by = cl_shift) {
	v = setNames(numeric(length(nm)), nm)
	v[grepl("^x(_dyad|\\.dyad)?$", nm)] = by$shift[["d"]]
	v[grepl("xr", nm)] = by$shift[["r"]] * (if (sym) 2 else 1)
	v[grepl("xc", nm)] = by$shift[["c"]]
	v
}
cl_unit = function(nm, by) {
	v = setNames(rep(1, length(nm)), nm)
	v[grepl("^x(_dyad|\\.dyad)?$", nm)] = by$unit[["d"]]
	v[grepl("xr", nm)] = by$unit[["r"]]
	v[grepl("xc", nm)] = by$unit[["c"]]
	v
}
# the largest distance of the fit of the moved covariates (f1) from the fit of the covariates as they were
# (f0): `beta` with the coefficients of f1 written for the covariates of f0 (slopes times the unit, the
# intercept plus the shifts times the slopes), `same` over what the zero and the unit of a covariate
# leave alone, and `stayed`, the share of the intercept draws that did not move (0 when the intercept is
# reported for the covariates as given and they were moved)
cl_gap = function(f0, f1) {
	sym = isTRUE(attr(f0, "cl_sym")); by = attr(f1, "cl_by")
	num = function(v) as.numeric(unlist(v))
	rel = function(u, v) {
		u = num(u); v = num(v)
		if (length(u) != length(v) || any(is.finite(u) != is.finite(v))) return(Inf)
		ok = is.finite(u); if (!any(ok)) return(0)
		max(abs(u[ok] - v[ok]) / (1 + abs(u[ok])))
	}
	# `int`: the first coefficient is an intercept
	back = function(B, int) {
		if (length(dim(B)) == 3L) {
			sh = cl_by(dimnames(B)[[2]], sym, by); k = cl_unit(dimnames(B)[[2]], by)
			for (t in seq_len(dim(B)[3])) {
				if (int) B[, 1, t] = B[, 1, t] + B[, , t] %*% sh
				B[, , t] = sweep(matrix(B[, , t], dim(B)[1]), 2, k, `*`)
			}
		} else if (is.matrix(B) && !is.null(colnames(B))) {
			if (int) B[, 1] = B[, 1] + B %*% cl_by(colnames(B), sym, by)
			B = sweep(B, 2, cl_unit(colnames(B), by), `*`)
		} else if (!is.null(names(B))) {
			if (int) B[1] = B[1] + sum(cl_by(names(B), sym, by) * B)
			B = B * cl_unit(names(B), by)
		}
		B
	}
	out = c(beta = 0, same = 0, stayed = NA)
	for (nm in intersect(c("BETA", "coefficients"), names(f0))) {
		B0 = f0[[nm]]; B1 = f1[[nm]]
		first = if (length(dim(B0)) >= 2L) dimnames(B0)[[2]][1] else names(B0)[1]
		int = identical(first, "intercept")
		out["beta"] = max(out["beta"], rel(B0, back(B1, int)))
		if (!int) next
		i0 = if (length(dim(B0)) == 3L) B0[, 1, ] else if (is.matrix(B0)) B0[, 1] else B0[1]
		i1 = if (length(dim(B1)) == 3L) B1[, 1, ] else if (is.matrix(B1)) B1[, 1] else B1[1]
		out["stayed"] = mean(abs(num(i1) - num(i0)) < 1)
	}
	if (is.matrix(f0$coef_path) && identical(rownames(f0$coef_path)[1], "intercept")) {
		b = f1$coef_path; b[1, ] = b[1, ] + colSums(cl_by(rownames(b), sym, by) * b)
		out["beta"] = max(out["beta"], rel(f0$coef_path, b * cl_unit(rownames(b), by)))
	}
	same = c("VC", "APM", "BPM", "UVPM", "ULUPM", "U", "V", "L", "YPM", "RHO_BETA", "SIGMA_BETA", "a_dynamic", "b_dynamic",
		"rho_ab", "sigma_ab", "rho_uv", "sigma_uv", if (!identical(f0$family, "ordinal")) "EZ")
	for (nm in intersect(same, names(f0))) if (is.numeric(num(f0[[nm]]))) out["same"] = max(out["same"], rel(f0[[nm]], f1[[nm]]))
	out
}

test_that("the helpers put a design in its unit and write the coefficients for the covariates as given", {
	set.seed(3); n = 6
	X = array(rnorm(n * n * 3, 50, 4), c(n, n, 3), dimnames = list(NULL, NULL, c("intercept", "u", "v"))); X[, , 1] = 1
	Y = matrix(rnorm(n * n), n, n); diag(Y) = NA; Y[2, 3] = NA
	seen = lame:::.lame_design_seen(Y, one_mode = TRUE)
	expect_false(any(diag(seen[, , 1]))); expect_false(seen[2, 3, 1])
	cen = lame:::.lame_design_centre(X, seen, c(FALSE, TRUE, TRUE))
	expect_equal(cen$center, c(0, mean(X[, , 2][seen[, , 1]]), mean(X[, , 3][seen[, , 1]])))
	expect_equal(cen$scale, c(1, sd(X[, , 2][seen[, , 1]]), sd(X[, , 3][seen[, , 1]])))
	expect_equal(cen$x[, , 1], X[, , 1]); expect_equal(mean(cen$x[, , 2][seen[, , 1]]), 0, tolerance = 1e-12)
	expect_equal(sd(cen$x[, , 3][seen[, , 1]]), 1, tolerance = 1e-12)
	# a slice that keeps its zero is in units of its root mean square; one left out stays as given
	kept = lame:::.lame_design_centre(X, seen, cols = c(FALSE, FALSE, FALSE), scaled = c(FALSE, TRUE, FALSE))
	expect_equal(kept$center, c(0, 0, 0)); expect_equal(kept$scale[2], sqrt(mean(X[, , 2][seen[, , 1]]^2)), tolerance = 1e-3)
	expect_equal(kept$x[, , 3], X[, , 3])
	# a list of periods and a four-way array are measured alike
	both = lame:::.lame_design_centre(list(X, X + 2), array(seen, c(n, n, 2)), c(FALSE, TRUE, FALSE))
	expect_equal(both$center[2], cen$center[2] + 1); expect_equal(both$x[[2]][, , 3], X[, , 3] + 2)
	# the row and the column slice of one nodal covariate share a centre and a unit
	tied = lame:::.lame_design_centre(X, seen, c(FALSE, TRUE, TRUE), tie = cbind(2, 3))
	expect_equal(tied$center[2], tied$center[3]); expect_equal(tied$scale[2], tied$scale[3])
	# the predictor is the same under both writings, in both directions
	b = c(0.3, -1.2, 0.7)
	bg = lame:::.lame_coef_as_given(b, cen)
	expect_equal(bg[1] + sum(bg[-1] * c(X[1, 2, 2], X[1, 2, 3])), b[1] + sum(b[-1] * c(cen$x[1, 2, 2], cen$x[1, 2, 3])))
	expect_equal(lame:::.lame_coef_as_given(bg, cen, inverse = TRUE), b)
	expect_equal(lame:::.lame_coef_as_given(rbind(b, 2 * b), cen)[2, ], 2 * bg, ignore_attr = TRUE)
	expect_equal(lame:::.lame_coef_as_given(rbind(bg, 2 * bg), cen, inverse = TRUE)[2, ], 2 * b, ignore_attr = TRUE)
	# start values: written for the covariates as given, or for the unit a fit's start_vals name
	expect_equal(lame:::.lame_start_beta_unit(list(beta = bg), cen)$beta, b)
	same = lame:::.lame_start_beta_unit(list(beta = b, design_center = cen$center, design_scale = cen$scale), cen)
	expect_identical(same$beta, b); expect_null(same$design_center); expect_null(same$design_scale)
	other = lame:::.lame_unit(3L, cen$center + c(0, 1, 0), cen$scale * c(1, 2, 1))
	moved = lame:::.lame_start_beta_unit(list(beta = b, design_center = cen$center, design_scale = cen$scale), other)
	expect_equal(lame:::.lame_coef_as_given(moved$beta, other), bg)
})

test_that("lame(): the chain of covariates moved by constants is the chain of the covariates, intercept moved", {
	skip_on_cran()
	runs = c(
		lapply(c("base", "sym", "bip", "cov", "covsym", "covbip", "r2", "r1bip", "dabcov", "dabbip", "dbint", "duv"), function(k) c(k, "normal")),
		lapply(c("base", "sym", "bip", "cov", "covsym", "covbip", "r2", "r1bip", "dabcov", "dabbip", "dbint", "duv"), function(k) c(k, "binary")),
		lapply(c("base", "sym", "bip", "cov", "dabcov", "duv"), function(k) c(k, "ordinal")),
		lapply(c("base", "bip", "cov", "dabcov"), function(k) c(k, "poisson"))
	)
	for (r in runs) {
		g = cl_gap(cl_fit("lame", r[1], r[2]), cl_fit("lame", r[1], r[2], moved = TRUE))
		tol = if (r[2] == "poisson") 1e-3 else 1e-6
		expect_lt(g[["beta"]], tol, label = paste("coefficients,", r[1], r[2]))
		expect_lt(g[["same"]], tol, label = paste("the rest of the fit,", r[1], r[2]))
		# an intercept there is has moved in every draw
		if (r[2] != "ordinal") expect_equal(g[["stayed"]], 0, label = paste("intercept draws left in place,", r[1], r[2]))
	}
})

test_that("ame(): the chain of covariates moved by constants is the chain of the covariates, intercept moved", {
	skip_on_cran()
	for (cfg in c("base", "sym", "bip", "cov", "covsym", "covbip", "r2")) for (fam in c("normal", "binary", "ordinal")) {
		g = cl_gap(cl_fit("ame", cfg, fam), cl_fit("ame", cfg, fam, moved = TRUE))
		expect_lt(g[["beta"]], 1e-6, label = paste("coefficients,", cfg, fam))
		expect_lt(g[["same"]], 1e-6, label = paste("the rest of the fit,", cfg, fam))
		if (fam != "ordinal") expect_equal(g[["stayed"]], 0, label = paste("intercept draws left in place,", cfg, fam))
	}
})

test_that("the fast routes: covariates moved by constants move the intercept and nothing else", {
	skip_on_cran()
	for (cfg in c("cov", "covbip", "dabcov", "dabbip", "duv")) for (fam in c("normal", "binary")) {
		f0 = cl_fit("lame", cfg, fam, fast = TRUE); f1 = cl_fit("lame", cfg, fam, moved = TRUE, fast = TRUE)
		g = cl_gap(f0, f1)
		expect_lt(g[["beta"]], 1e-4, label = paste("coefficients,", cfg, fam))
		expect_lt(g[["same"]], 1e-4, label = paste("the rest of the fit,", cfg, fam))
		# the standard errors of the slopes, and of a moving intercept's path, are those of the same fit
		if (is.matrix(f0$eb$se_path)) expect_equal(f1$eb$se_path[-1, , drop = FALSE], f0$eb$se_path[-1, , drop = FALSE], tolerance = 1e-4)
		expect_equal(unname(predict(f1)), unname(predict(f0)), tolerance = 1e-4)
	}
})

test_that("a covariate far from zero keeps its coefficient, and the fit is written for the covariate as given", {
	skip_on_cran()
	set.seed(11); n = 16; m = 12
	mk = function(nr, nc, one_mode) {
		x = matrix(rnorm(nr * nc), nr, nc) + 2000
		y = 3 + 0.5 * (x - 2000) + matrix(rnorm(nr * nc), nr, nc)
		if (one_mode) diag(y) = NA
		list(y = y, x = x)
	}
	for (one_mode in c(TRUE, FALSE)) {
		d = mk(n, if (one_mode) n else m, one_mode)
		ref = coef(lm(as.vector(d$y) ~ as.vector(d$x)))
		for (fn in c("ame", "lame")) {
			args = list(if (fn == "lame") list(d$y, d$y + 0) else d$y, Xdyad = if (fn == "lame") list(d$x, d$x) else d$x,
				family = "normal", rvar = FALSE, cvar = FALSE, dcor = FALSE, R = 0, burn = 200, nscan = 1500, odens = 3, seed = 5,
				verbose = FALSE, gof = FALSE, plot = FALSE, chains = 1)
			if (!one_mode) args$mode = "bipartite"
			fit = suppressWarnings(suppressMessages(do.call(fn, args)))
			b = colMeans(fit$BETA)
			# the slope of the regression, and its intercept for a covariate near 2000
			expect_equal(unname(b[2]), unname(ref[2]), tolerance = 0.08, label = paste(fn, one_mode, "slope"))
			expect_lt(abs(b[1] + 2000 * b[2] - (ref[1] + 2000 * ref[2])), 0.3, label = paste(fn, one_mode, "level at the covariate's values"))
			# the stored design is the one given, and with the stored draws it gives the fitted predictor
			X = if (fn == "lame") fit$Xlist[[1]] else fit$X
			k = which(dimnames(X)[[3]] != "intercept")
			seen = is.finite(d$y)
			expect_equal(unname(X[, , k][seen]), d$x[seen], label = paste(fn, one_mode, "stored design"))
			ez = if (fn == "lame") fit$EZ[[1]] else fit$EZ
			if (!is.null(ez)) expect_equal(unname(ez[seen]), unname(b[1] + b[2] * d$x[seen]), tolerance = 1e-6, label = paste(fn, one_mode, "predictor"))
			# the state of the chain says which centre its intercept is written for
			expect_equal(fit$start_vals$design_center[2], mean(d$x[seen]), tolerance = 1e-10)
		}
	}
})

test_that("a moving coefficient on a covariate far from zero says so", {
	skip_on_cran()
	P = ll_panel(0, "dir", "normal")
	far = lapply(P$Xd, function(x) x + 500); near = lapply(P$Xd, function(x) x - 3)
	run = function(X, ...) lame(P$Y, Xdyad = X, family = "normal", R = 0, burn = 5, nscan = 10, odens = 1, seed = 1, verbose = FALSE,
		gof = FALSE, plot = FALSE, chains = 1, prior = list(chain_extensions = 0), ...)
	expect_message(suppressWarnings(run(far, dynamic_beta = TRUE)), class = "lame_covariate_zero")
	expect_message(suppressWarnings(lame(P$Y, Xdyad = far, family = "normal", R = 0, dynamic_beta = TRUE, method = "als", verbose = FALSE)), class = "lame_covariate_zero")
	said = function(expr) {
		hit = FALSE
		withCallingHandlers(suppressWarnings(expr), message = function(m) { if (inherits(m, "lame_covariate_zero")) hit <<- TRUE; invokeRestart("muffleMessage") })
		hit
	}
	# not when the covariate is near zero, and not when its coefficient is constant (that fit does not
	# depend on the covariate's zero)
	expect_false(said(run(near, dynamic_beta = TRUE)))
	expect_false(said(run(far)))
	expect_false(said(run(far, dynamic_ab = TRUE)))
})

test_that("the chain of covariates given in other units is the chain of the covariates, slopes over the unit", {
	skip_on_cran()
	runs = list(
		c("lame", "cov", "normal"), c("lame", "covsym", "normal"), c("lame", "covbip", "normal"), c("lame", "r2", "normal"),
		c("lame", "dabcov", "normal"), c("lame", "duv", "normal"), c("lame", "cov", "binary"), c("lame", "covbip", "binary"),
		c("lame", "dabbip", "binary"), c("lame", "cov", "ordinal"), c("lame", "covbip", "ordinal"), c("lame", "cov", "poisson"),
		c("ame", "cov", "normal"), c("ame", "covsym", "normal"), c("ame", "covbip", "normal"), c("ame", "r2", "normal"),
		c("ame", "cov", "binary"), c("ame", "covsym", "binary"), c("ame", "covbip", "ordinal"), c("ame", "cov", "ordinal")
	)
	for (r in runs) {
		f0 = cl_fit(r[1], r[2], r[3])
		for (how in c("units", "far")) {
			g = cl_gap(f0, cl_fit(r[1], r[2], r[3], moved = TRUE, by = if (how == "units") cl_units else cl_far))
			tol = if (r[3] == "poisson") 1e-3 else 1e-6
			expect_lt(g[["beta"]], tol, label = paste("coefficients,", how, paste(r, collapse = " ")))
			expect_lt(g[["same"]], tol, label = paste("the rest of the fit,", how, paste(r, collapse = " ")))
		}
	}
})

test_that("the fast routes: covariates given in other units give the same fit, slopes over the unit", {
	skip_on_cran()
	for (cfg in c("cov", "covsym", "covbip", "dabcov", "duv")) for (fam in c("normal", "binary")) {
		f0 = cl_fit("lame", cfg, fam, fast = TRUE)
		for (how in c("units", "far")) {
			f1 = cl_fit("lame", cfg, fam, moved = TRUE, fast = TRUE, by = if (how == "units") cl_units else cl_far)
			g = cl_gap(f0, f1)
			expect_lt(g[["beta"]], 1e-4, label = paste("coefficients,", how, cfg, fam))
			expect_lt(g[["same"]], 1e-4, label = paste("the rest of the fit,", how, cfg, fam))
			expect_equal(unname(predict(f1)), unname(predict(f0)), tolerance = 1e-4, label = paste("predictions,", how, cfg, fam))
			# the standard errors of the slopes are those of the same fit, in the covariate's unit
			if (is.numeric(f0$eb$se) && !is.null(names(f0$eb$se))) {
				k = cl_unit(names(f1$eb$se), attr(f1, "cl_by")); slope = names(f0$eb$se) != "intercept"
				expect_equal(unname(f1$eb$se * k)[slope], unname(f0$eb$se)[slope], tolerance = 1e-3, label = paste("standard errors,", how, cfg, fam))
			}
		}
	}
})

test_that("a moving coefficient keeps the zero of its covariate, not its unit", {
	skip_on_cran()
	# slopes by actor: on 1.4.4 their prior was per unit of the covariate as given, so a covariate in small
	# units (0.001 x) lost the differences between actors (their standard deviation fell from 0.18 to 0.0001)
	P = ll_panel(0, "dir", "normal", tt = 4)
	by_actor = function(k) suppressWarnings(suppressMessages(lame(P$Y, Xdyad = lapply(P$Xd, function(x) k * x), family = "normal", R = 0,
		dynamic_beta_per_actor = "row", per_actor_covariate_idx = 1L, burn = 10, nscan = 30, odens = 1, chains = 1, seed = 2,
		verbose = FALSE, gof = FALSE, plot = FALSE, prior = list(chain_extensions = 0))))
	a0 = by_actor(1)
	for (k in c(1e3, 1e-3, 1e8)) {
		a1 = by_actor(k)
		expect_equal(unname(a1$BETA[, 2] * k), unname(a0$BETA[, 2]), tolerance = 1e-6, label = paste("common slope,", k))
		expect_equal(unname(a1$THETA_ACTOR * k), unname(a0$THETA_ACTOR), tolerance = 1e-6, label = paste("slopes by actor,", k))
		expect_equal(a1$SIGMA_ACTOR * k, a0$SIGMA_ACTOR, tolerance = 1e-6, label = paste("their innovation scale,", k))
		expect_equal(a1$RHO_ACTOR, a0$RHO_ACTOR, tolerance = 1e-6, label = paste("their persistence,", k))
		expect_equal(unname(unlist(a1$YPM)), unname(unlist(a0$YPM)), tolerance = 1e-6, label = paste("fitted values,", k))
		set.seed(11); p0 = predict(a0, h = 2, newdata = unname(P$Xd[1:2]))
		set.seed(11); p1 = predict(a1, h = 2, newdata = lapply(unname(P$Xd[1:2]), function(x) k * x))
		expect_equal(unname(unlist(p1)), unname(unlist(p0)), tolerance = 1e-6, label = paste("forecasts,", k))
	}
	huge = list(shift = c(d = 0, r = 0, c = 0), unit = c(d = 1e8, r = 1e-6, c = 1e4))
	for (fast in c(FALSE, TRUE)) for (cfg in c("dbar1", "dbrw1")) {
		g = cl_gap(cl_fit("lame", cfg, "normal", fast = fast), cl_fit("lame", cfg, "normal", moved = TRUE, fast = fast, by = huge))
		expect_lt(g[["beta"]], if (fast) 1e-4 else 1e-6, label = paste("coefficients,", cfg, fast))
		expect_lt(g[["same"]], if (fast) 1e-4 else 1e-6, label = paste("the rest of the fit,", cfg, fast))
	}
})

test_that("covariates in dollars and in years are fitted on every route, at the slope of the regression", {
	skip_on_cran()
	set.seed(21); n = 18
	z = matrix(rnorm(n * n), n, n); w = matrix(rnorm(n * n), n, n)
	y = 1 + 0.5 * z - 0.3 * w + matrix(rnorm(n * n), n, n); diag(y) = NA
	off = is.finite(y)
	slopes_of = function(x1, x2) unname(coef(lm(y[off] ~ x1[off] + x2[off]))[-1])
	X2 = function(x1, x2) array(c(x1, x2), c(n, n, 2), dimnames = list(NULL, NULL, c("u", "v")))
	cases = list(
		dollars = list(1e12 + 3e11 * z, w), small = list(z, 1e-8 * w), year = list(2015 + round(z), w), tight = list(3000 + 0.5 * z, 1e6 * w)
	)
	for (nm in names(cases)) {
		x1 = cases[[nm]][[1]]; x2 = cases[[nm]][[2]]
		ref = slopes_of(x1, x2)
		f = suppressWarnings(suppressMessages(ame(y, Xdyad = X2(x1, x2), family = "normal", rvar = FALSE, cvar = FALSE, dcor = FALSE, R = 0,
			burn = 200, nscan = 1200, odens = 3, seed = 5, verbose = FALSE, gof = FALSE, plot = FALSE, chains = 1)))
		expect_equal(unname(colMeans(f$BETA)[-1] / ref), c(1, 1), tolerance = 0.25, label = paste("ame,", nm))
		for (fn in c("ame_als", "lame")) {
			ff = if (fn == "ame_als") {
				suppressWarnings(suppressMessages(ame_als(y, Xdyad = X2(x1, x2), family = "normal", R = 0, verbose = FALSE)))
			} else suppressWarnings(suppressMessages(lame(list(y, y + 0), Xdyad = list(X2(x1, x2), X2(x1, x2)), family = "normal", R = 0,
				dynamic_ab = TRUE, method = "als", verbose = FALSE)))
			b = coef(ff); b = if (is.matrix(b)) b[grepl("dyad", rownames(b)), 1] else b[grepl("dyad", names(b))]
			expect_equal(unname(b / ref), c(1, 1), tolerance = 0.3, label = paste(fn, nm))
		}
	}
})

test_that("what a fast fit is asked afterwards does not depend on the unit of its covariates", {
	skip_on_cran()
	P = ll_panel(0, "dir", "normal"); yb = lapply(P$Y, function(y) 1 * (y > 1.2)); k = 1e8
	Xk = lapply(P$Xd, function(x) k * x)
	f0 = suppressMessages(lame(yb, Xdyad = P$Xd, family = "binary", R = 0, method = "als", verbose = FALSE))
	f1 = suppressMessages(lame(yb, Xdyad = Xk, family = "binary", R = 0, method = "als", verbose = FALSE))
	num = function(v) as.numeric(unlist(v))
	# fitted probabilities integrate over the coefficients: the same whatever the unit
	expect_equal(num(fitted(f1)), num(fitted(f0)), tolerance = 1e-5)
	expect_equal(num(predict(f1, type = "link")), num(predict(f0, type = "link")), tolerance = 1e-5)
	nd = function(X, k) lapply(X, function(x) { x[, , 1] = x[, , 1] + k * 0.25 * (row(x[, , 1]) %% 3); x })
	expect_equal(num(predict(f1, newdata = nd(Xk, k))), num(predict(f0, newdata = nd(P$Xd, 1))), tolerance = 1e-5)
	expect_equal(unname(vcov(f1) * outer(c(1, k), c(1, k))), unname(vcov(f0)), tolerance = 1e-4)
	expect_equal(unname(confint(f1) * c(1, k)), unname(confint(f0)), tolerance = 1e-4)
	set.seed(4); s0 = simulate(f0, nsim = 2); set.seed(4); s1 = simulate(f1, nsim = 2)
	expect_equal(s1, s0, ignore_attr = TRUE)
	# a refit starts from the fit and returns it, in the units given
	r0 = ame_als_refit(f0); r1 = ame_als_refit(f1)
	expect_equal(unname(coef(r1) * c(1, k)), unname(coef(r0)), tolerance = 1e-5)
	expect_equal(unname(coef(r1)), unname(coef(f1)), tolerance = 1e-4)
	expect_equal(unname(r1$eb$se * c(1, k)), unname(r0$eb$se), tolerance = 1e-4)
	expect_identical(r1$X, f1$X)
	# and a sampler started from the fast fit is the same chain
	run = function(f, X) suppressWarnings(suppressMessages(lame(yb, Xdyad = X, family = "binary", R = 0, burn = 5, nscan = 20, odens = 1, chains = 1,
		seed = 3, verbose = FALSE, gof = FALSE, plot = FALSE, start_vals = als_start_vals(f), prior = list(chain_extensions = 0))))
	w0 = run(f0, P$Xd); w1 = run(f1, Xk)
	expect_equal(unname(w1$BETA[, 2] * k), unname(w0$BETA[, 2]), tolerance = 1e-5)
	expect_equal(unname(w1$BETA[, 1]), unname(w0$BETA[, 1]), tolerance = 1e-5)
})

test_that("the design is tested for rank in the units the fit works in, and refused in the units given", {
	P = ll_panel(0, "dir", "normal"); x = P$Xd[[1]]; y = P$Y[[1]]
	short = list(family = "normal", R = 0, burn = 5, nscan = 20, odens = 1, chains = 1, seed = 2, verbose = FALSE, gof = FALSE, plot = FALSE)
	# a nodal covariate that barely moves around a far level is a covariate, beside the intercept
	near = lapply(P$Xr, function(z) -40 + 1e-6 * z)
	said = character()
	f = withCallingHandlers(
		suppressWarnings(do.call(lame, c(list(P$Y, Xdyad = P$Xd, Xrow = near, prior = list(chain_extensions = 0)), short))),
		message = function(m) { said <<- c(said, class(m)[1]); invokeRestart("muffleMessage") }
	)
	expect_identical(colnames(f$BETA)[1], "intercept")
	expect_false("lame_intercept_collinear" %in% said)
	expect_no_error(suppressMessages(lame(P$Y, Xdyad = P$Xd, Xrow = near, family = "normal", R = 0, method = "als", verbose = FALSE)))
	expect_no_error(suppressWarnings(suppressMessages(do.call(ame, c(list(y, Xdyad = x, Xrow = near[[1]]), short)))))
	# an exact combination is refused on every route with the relation among the columns as given
	u = 1000 + 50 * x[, , 1]
	two = function(v) array(c(u, v), c(dim(x)[1:2], 2), dimnames = list(NULL, NULL, c("u", "v")))
	x2 = two(2 * u - 850); x3 = two(2 * u)
	refused = function(expr, relation) {
		e = tryCatch(suppressWarnings(suppressMessages(expr)), error = function(e) e)
		expect_s3_class(e, "lame_design_rank")
		expect_match(conditionMessage(e), relation, fixed = TRUE)
	}
	refused(do.call(ame, c(list(y, Xdyad = x2), short)), "v_dyad = -850 intercept + 2 u_dyad")
	refused(ame_als(y, Xdyad = x2, family = "normal", R = 0, verbose = FALSE), "v_dyad = -850 intercept + 2 u_dyad")
	refused(do.call(lame, c(list(P$Y, Xdyad = list(x3, x3, x3)), short)), "= 2 u")
	refused(lame(P$Y, Xdyad = list(x3, x3, x3), family = "normal", R = 0, dynamic_ab = TRUE, method = "als", verbose = FALSE), "= 2 u")
	# dummies that add up to one still take the place of the intercept of a panel fit
	n = nrow(y); D = cbind(a = 1 * (seq_len(n) %% 2 == 1), b = 1 * (seq_len(n) %% 2 == 0)); rownames(D) = rownames(y)
	fd = suppressWarnings(suppressMessages(do.call(lame, c(list(P$Y, Xrow = replicate(length(P$Y), D, simplify = FALSE)), short))))
	expect_false("intercept" %in% colnames(fd$BETA))
})

test_that("the symmetry of a covariate is judged against its size", {
	P = ll_panel(0, "sym", "normal"); x = P$Xd[[1]]; y = P$Y[[1]]
	run = function(X) suppressWarnings(suppressMessages(ame(y, Xdyad = X, symmetric = TRUE, family = "normal", R = 0, burn = 5, nscan = 20, odens = 1,
		chains = 1, seed = 2, verbose = FALSE, gof = FALSE, plot = FALSE)))
	# rounding in the last digit of a covariate in the billions is not an asymmetry
	big = 1e12 * x; big[1, 2, 1] = big[1, 2, 1] * (1 + 4e-16)
	expect_no_error(run(big))
	# half a unit of a covariate measured in 1e-10 is one
	tiny = 1e-10 * x; tiny[1, 2, 1] = tiny[1, 2, 1] + 5e-11
	expect_error(run(tiny), "not symmetric")
})

test_that("a prior variance given for a two-mode coefficient is per unit of the covariate as given", {
	skip_on_cran()
	P = ll_panel(0, "bip", "normal"); k = 1e3
	p = dim(P$Xd[[1]])[3] + 1
	for (fn in c("ame", "lame")) {
		Y = if (fn == "ame") P$Y[[1]] else P$Y
		X0 = if (fn == "ame") P$Xd[[1]] else P$Xd
		X1 = if (fn == "ame") 5 + k * P$Xd[[1]] else lapply(P$Xd, function(x) 5 + k * x)
		run = function(X, g) suppressWarnings(suppressMessages(do.call(fn, list(Y, Xdyad = X, mode = "bipartite", family = "normal", R = 0, g = g,
			burn = 10, nscan = 30, odens = 1, chains = 1, seed = 2, verbose = FALSE, gof = FALSE, plot = FALSE))))
		f0 = run(X0, c(50, rep(4, p - 1))); f1 = run(X1, c(50, rep(4 / k^2, p - 1))); f2 = run(X1, c(50, rep(4, p - 1)))
		expect_equal(unname(f1$BETA[, -1] * k), unname(f0$BETA[, -1]), tolerance = 1e-8, label = paste(fn, "slopes"))
		expect_equal(unname(unlist(f1$YPM)), unname(unlist(f0$YPM)), tolerance = 1e-8, label = paste(fn, "fitted"))
		# the same number for a covariate in other units is another prior
		expect_gt(max(abs(f2$BETA[, -1] * k - f0$BETA[, -1])), 1e-6, label = paste(fn, "another prior"))
		# and the fit returns the prior as it was given
		expect_equal(unname(f1$g), c(50, rep(4 / k^2, p - 1)), label = paste(fn, "stored g"))
	}
})
