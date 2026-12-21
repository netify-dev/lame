# the data forms every route takes (R/entry_data.R) and the entry rules of round 7: covariates per
# period or given once, Matrix and data-frame networks, empty selections, one-sided two-mode ranks,
# actor names, all-NA covariates and the family against the values of Y

entry_panel = function(bip = FALSE, TT = 3, seed = 3) {
	set.seed(seed)
	nr = 8
	nc = if (bip) 6 else 8
	rn = if (bip) paste0("r", 1:nr) else paste0("a", 1:nr)
	cn = if (bip) paste0("c", 1:nc) else rn
	setNames(lapply(1:TT, function(t) {
		m = matrix(rbinom(nr * nc, 1, 0.35), nr, nc, dimnames = list(rn, cn))
		if (!bip) diag(m) = NA
		m
	}), paste0("p", 1:TT))
}

entry_routes = list(
	lame = function(Y, ...) lame(Y, family = "binary", R = 1, nscan = 10, burn = 2, odens = 1, verbose = FALSE, gof = FALSE, chains = 1, ...),
	lamefast = function(Y, ...) lame(Y, family = "binary", R = 1, method = "als", verbose = FALSE, ...),
	lamefastdyn = function(Y, ...) lame(Y, family = "binary", R = 1, method = "als", dynamic_ab = TRUE, verbose = FALSE, ...),
	lame_als = function(Y, ...) lame_als(Y, family = "binary", R = 1, verbose = FALSE, ...)
)

entry_quiet = function(expr) suppressWarnings(suppressMessages(expr))

test_that("a covariate per period or given once fits on every panel route and mode", {
	skip_on_cran()
	for (bip in c(FALSE, TRUE)) {
		mode = if (bip) "bipartite" else "unipartite"
		Y = entry_panel(bip)
		rn = rownames(Y[[1]])
		cn = colnames(Y[[1]])
		x2 = matrix(rnorm(length(rn) * length(cn)), length(rn), length(cn), dimnames = list(rn, cn))
		z = setNames(rnorm(length(rn)), rn)
		per = function(v) setNames(lapply(names(Y), function(t) v), names(Y))
		forms = list(
			list(Xdyad = per(x2)), list(Xdyad = unname(per(as.data.frame(x2)))), list(Xdyad = per(list(d1 = x2, d2 = x2^2))),
			list(Xdyad = array(x2, c(dim(x2), 1, 3), dimnames = list(rn, cn, "d", names(Y)))),
			list(Xdyad = x2), list(Xdyad = as.data.frame(x2)), list(Xdyad = array(c(x2, x2^2), c(dim(x2), 2))),
			list(Xrow = per(z)), list(Xrow = unname(per(unname(z)))), list(Xrow = per(data.frame(z = z, row.names = rn))),
			list(Xrow = z), list(Xrow = cbind(z = z, w = rnorm(length(z)))), list(Xrow = data.frame(z = z, row.names = rn))
		)
		for (r in names(entry_routes)) for (f in forms) {
			fit = entry_quiet(do.call(entry_routes[[r]], c(list(Y, mode = mode), f)))
			expect_true(is.list(fit), info = paste(r, mode, names(f)))
		}
	}
})

test_that("a covariate given once says so once, and a period-named 3-d array is refused", {
	Y = entry_panel()
	x2 = matrix(rnorm(64), 8, 8, dimnames = dimnames(Y[[1]]))
	expect_message(
		suppressWarnings(entry_routes$lamefast(Y, Xdyad = x2)),
		"given once",
		class = "lame_covariate_recycled"
	)
	x3 = array(rnorm(192), c(8, 8, 3), dimnames = c(dimnames(Y[[1]]), list(names(Y))))
	for (r in names(entry_routes)) {
		expect_error(entry_routes[[r]](Y, Xdyad = x3), "periods", class = "lame_bad_argument")
	}
	expect_error(entry_routes$lame(Y, Xdyad = list(x2, x2)), "one entry per period", class = "lame_bad_argument")
})

test_that("predict() and simulate() take a covariate given once, as the fit did", {
	skip_on_cran()
	Y = entry_panel()
	x2 = matrix(rnorm(64), 8, 8, dimnames = dimnames(Y[[1]]))
	fit = entry_quiet(entry_routes$lame(Y, Xdyad = x2))
	p1 = predict(fit, newdata = x2)
	p2 = predict(fit, newdata = setNames(rep(list(array(x2, c(8, 8, 1), dimnames = c(dimnames(x2), list(NULL)))), 3), names(Y)))
	expect_equal(p1, p2)
	s = simulate(fit, nsim = 2, newdata = list(Xdyad = x2), seed = 1)
	expect_true(is.list(s))
})

test_that("Matrix-package and data-frame networks are read as matrices on every route", {
	skip_if_not_installed("Matrix")
	skip_on_cran()
	Y = entry_panel()
	y1 = Y[[1]]
	y1[is.na(y1)] = 0
	sp = Matrix::Matrix(y1, sparse = TRUE)
	f1 = entry_quiet(ame(sp, family = "binary", R = 1, nscan = 10, burn = 2, odens = 1, verbose = FALSE, gof = FALSE))
	f2 = entry_quiet(ame(y1, family = "binary", R = 1, nscan = 10, burn = 2, odens = 1, verbose = FALSE, gof = FALSE))
	expect_equal(f1$BETA, f2$BETA)
	expect_true(is.list(entry_quiet(ame_als(as.data.frame(y1), family = "binary", R = 1, verbose = FALSE))))
	expect_true(is.list(entry_quiet(ame_als(y1, Xdyad = Matrix::Matrix(y1 + 0.5), family = "binary", R = 1, verbose = FALSE))))
	for (r in names(entry_routes)) {
		expect_true(is.list(entry_quiet(entry_routes[[r]](lapply(Y, function(m) { m[is.na(m)] = 0; Matrix::Matrix(m, sparse = TRUE) })))), info = r)
	}
})

test_that("empty selections select nothing, plot() takes panel names, and a 1 x 1 array is a number", {
	skip_on_cran()
	Y = entry_panel()
	fit = entry_quiet(entry_routes$lame(Y))
	pdf(NULL)
	on.exit(grDevices::dev.off(), add = TRUE)
	expect_no_error(uv_plot(fit, show.usernames = character(0)))
	expect_no_error(uv_plot(fit, highlight = character(0)))
	expect_no_error(uv_plot(fit, node.size = c(x = "magnitude")))
	expect_no_error(trace_plot(fit, exclude = character(0)))
	ci = confint(fit, parm = character(0))
	expect_equal(nrow(ci), 0L)
	expect_equal(confint(fit, parm = factor(rownames(confint(fit))[1])), confint(fit, parm = rownames(confint(fit))[1]))
	for (w in c("trace", "density", "effects")) expect_no_error(plot(fit, which = w))
	expect_error(plot(fit, which = "nonsense"), class = "lame_bad_argument")
	f1 = entry_quiet(lame(Y, family = "binary", R = array(1), nscan = matrix(10), burn = 2, odens = 1, verbose = FALSE, gof = FALSE, chains = 1))
	expect_equal(f1$R, 1)
})

test_that("a one-sided two-mode rank pair gives rank 0 on lame() as on ame()", {
	skip_on_cran()
	Y = entry_panel(bip = TRUE)
	expect_message(
		fit <- entry_routes$lame(Y, mode = "bipartite", R_row = 2, R_col = 0),
		class = "lame_rank_pair_dropped"
	)
	expect_equal(c(fit$R, fit$R_row, fit$R_col), c(0, 0, 0))
	# the object of R = 0, as 1.4.5 stores it (placeholder positions)
	fit0 = entry_quiet(lame(Y, family = "binary", R = 0, nscan = 10, burn = 2, odens = 1, verbose = FALSE, gof = FALSE, chains = 1, mode = "bipartite"))
	for (k in c("U", "V", "G", "BETA", "YPM")) expect_identical(fit[[k, exact = TRUE]], fit0[[k, exact = TRUE]], info = k)
	expect_error(uv_plot(fit), "R = 0")
	expect_false(any(grepl("Multiplicative", capture.output(print(fit)))))
	msgs = character()
	expect_error(
		withCallingHandlers(
			entry_routes$lame(Y, mode = "bipartite", R_row = 2, R_col = 0, dynamic_uv = TRUE),
			message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") }
		),
		class = "lame_bad_argument"
	)
	expect_false(any(grepl("Only one of", msgs)))
})

test_that("duplicated or missing actor names are refused on every route with one class", {
	set.seed(1)
	mk = function(nm) { m = matrix(rbinom(64, 1, 0.35), 8, 8, dimnames = list(nm, nm)); diag(m) = NA; m }
	for (nm in list(c("a", "a", letters[3:8]), c(NA, letters[2:8]), c("", letters[2:8]))) {
		y = mk(nm)
		expect_error(ame(y, family = "binary", nscan = 10, burn = 2, odens = 1, verbose = FALSE), class = "lame_bad_actor_names")
		expect_error(ame_als(y, family = "binary"), class = "lame_bad_actor_names")
		for (r in names(entry_routes)) expect_error(entry_routes[[r]](list(y, y)), class = "lame_bad_actor_names")
	}
})

test_that("lame_multi() fits panels without covariates", {
	skip_on_cran()
	Y = entry_panel()
	fit = entry_quiet(lame_multi(list(Y, Y), R = 0, family = "binary", burn = 2, nscan = 10, odens = 1, verbose = FALSE, chains = 1))
	expect_true(is.list(fit))
})

test_that("an all-NA covariate is refused in words that name it", {
	Y = entry_panel()
	na_row = setNames(rep(NA_real_, 8), rownames(Y[[1]]))
	expect_error(ame(Y[[1]], Xrow = na_row, family = "binary", nscan = 10, burn = 2, odens = 1, verbose = FALSE), "Xrow", class = "lame_bad_argument")
	for (r in names(entry_routes)) {
		expect_error(entry_routes[[r]](Y, Xrow = na_row), "Xrow", class = "lame_bad_argument")
		expect_error(entry_routes[[r]](Y, Xcol = lapply(Y, function(y) cbind(z = na_row))), "Xcol", class = "lame_bad_argument")
	}
})

test_that("the family meets the values of Y by one rule on every route and mode", {
	skip_on_cran()
	for (bip in c(FALSE, TRUE)) {
		mode = if (bip) "bipartite" else "unipartite"
		set.seed(4)
		dn = dimnames(entry_panel(bip)[[1]])
		Yc = lapply(1:3, function(t) { m = matrix(rnorm(length(dn[[1]]) * length(dn[[2]])), length(dn[[1]]), dimnames = dn); if (!bip) diag(m) = NA; m })
		one = list(
			ame = function(Y, fam) ame(Y[[1]], family = fam, R = 1, mode = mode, nscan = 10, burn = 2, odens = 1, verbose = FALSE, gof = FALSE),
			ame_als = function(Y, fam) ame_als(Y[[1]], family = fam, R = 1, mode = mode, verbose = FALSE),
			lame = function(Y, fam) lame(Y, family = fam, R = 1, mode = mode, nscan = 10, burn = 2, odens = 1, verbose = FALSE, gof = FALSE, chains = 1),
			lamefast = function(Y, fam) lame(Y, family = fam, R = 1, mode = mode, method = "als", verbose = FALSE),
			lame_als = function(Y, fam) lame_als(Y, family = fam, R = 1, mode = mode, verbose = FALSE)
		)
		for (r in names(one)) {
			# binary: thresholded at zero with one warning class
			n_warn = 0
			fit = withCallingHandlers(
				suppressMessages(one[[r]](Yc, "binary")),
				warning = function(w) {
					if (inherits(w, "lame_binary_thresholded")) n_warn <<- n_warn + 1
					expect_false(grepl("NaN", conditionMessage(w)))
					invokeRestart("muffleWarning")
				}
			)
			expect_equal(n_warn, 1, info = paste(r, mode))
			# poisson: fractional or negative values are refused with one class
			expect_error(suppressMessages(one[[r]](Yc, "poisson")), class = "lame_poisson_counts")
		}
		# ordinal on the samplers fits without a NaN warning
		for (r in c("ame", "lame")) {
			withCallingHandlers(suppressMessages(one[[r]](Yc, "ordinal")), warning = function(w) {
				expect_false(grepl("NaN", conditionMessage(w)), info = paste(r, mode))
				invokeRestart("muffleWarning")
			})
		}
	}
})

test_that("a constant network is refused with one class on every route, family and mode", {
	n = 10; nm = letters[1:n]
	mk = function(v, bip) {
		z = lapply(1:3, function(t) {
			m = matrix(v, n, n, dimnames = list(nm, nm))
			if (bip) { m = m[1:6, ]; rownames(m) = LETTERS[1:6] }
			m
		})
		names(z) = paste0("t", 1:3); z
	}
	cells = list(c("binary", 0), c("binary", 1), c("poisson", 0), c("poisson", 3), c("normal", 0), c("normal", 2.5))
	for (ce in cells) for (bip in c(FALSE, TRUE)) {
		fam = ce[1]; v = as.numeric(ce[2]); Y = mk(v, bip); md = if (bip) "bipartite" else "unipartite"
		routes = list(
			ame = function() ame(Y[[1]], family = fam, R = 1, mode = md, nscan = 10, burn = 2, odens = 1, verbose = FALSE, gof = FALSE),
			ame_als = function() ame_als(Y[[1]], family = fam, R = 1, mode = md, verbose = FALSE),
			amefast = function() ame(Y[[1]], family = fam, R = 1, mode = md, method = "als", verbose = FALSE),
			lame = function() lame(Y, family = fam, R = 1, mode = md, nscan = 10, burn = 2, odens = 1, verbose = FALSE, gof = FALSE),
			lame_als = function() lame_als(Y, family = fam, R = 1, mode = md, verbose = FALSE),
			lamefast = function() lame(Y, family = fam, R = 1, mode = md, method = "als", verbose = FALSE),
			lamefast_ab = function() lame(Y, family = fam, R = 1, mode = md, method = "als", dynamic_ab = TRUE, verbose = FALSE),
			lamefast_uv = function() lame(Y, family = fam, R = 1, mode = md, method = "als", dynamic_uv = TRUE, verbose = FALSE),
			lamefast_both = function() lame(Y, family = fam, R = 1, mode = md, method = "als", dynamic_ab = TRUE, dynamic_uv = TRUE, verbose = FALSE)
		)
		for (r in names(routes)) {
			expect_error(suppressWarnings(suppressMessages(routes[[r]]())), class = "lame_constant_network", info = paste(fam, v, md, r))
		}
	}
})

# R42 to R44: a covariate is matched to the network by actor name and to its periods by period name,
# on every route, mode, covariate kind and form; newdata of predict() and simulate() the same way
align_data = function(bip, TT = 2, seed = 11) {
	set.seed(seed)
	nr = 7
	nc = if (bip) 5 else 7
	rn = if (bip) paste0("r", 1:nr) else paste0("a", 1:nr)
	cn = if (bip) paste0("c", 1:nc) else rn
	Y = setNames(lapply(1:TT, function(t) {
		m = matrix(rnorm(nr * nc), nr, nc, dimnames = list(rn, cn))
		if (!bip) diag(m) = NA
		m
	}), paste0("p", 1:TT))
	list(Y = Y, rn = rn, cn = cn, dyad = matrix(rnorm(nr * nc), nr, nc, dimnames = list(rn, cn)),
		row = setNames(rnorm(nr), rn), col = setNames(rnorm(nc), cn))
}

align_routes = list(
	ame = function(Y, ...) ame(Y[[1]], R = 0, nscan = 20, burn = 5, odens = 1, verbose = FALSE, gof = FALSE, seed = 1, ...),
	ame_als = function(Y, ...) ame_als(Y[[1]], R = 0, ...),
	lame = function(Y, ...) lame(Y, R = 0, nscan = 20, burn = 5, odens = 1, verbose = FALSE, gof = FALSE, chains = 1, seed = 1, ...),
	lamefast = function(Y, ...) lame(Y, R = 0, method = "als", verbose = FALSE, ...),
	lamefastdyn = function(Y, ...) lame(Y, R = 0, method = "als", dynamic_ab = TRUE, verbose = FALSE, ...),
	lame_als = function(Y, ...) lame_als(Y, R = 0, verbose = FALSE, ...)
)

# the covariate with its actors reversed, with an actor the network lacks, and without its first actor
align_change = function(x, how) {
	if (how == "same") return(x)
	if (is.null(dim(x))) {
		return(switch(how, perm = rev(x), super = c(x, zz = 0.5), lack = x[-1]))
	}
	switch(how,
		perm = x[rev(seq_len(nrow(x))), rev(seq_len(ncol(x))), drop = FALSE],
		super = {
			y = rbind(cbind(x, zz = 0.5), zz = 0.5)
			y
		},
		lack = x[-1, -1, drop = FALSE])
}

align_forms = list(
	dyad = list(
		matrix = function(x) x,
		array = function(x) array(x, c(dim(x), 1), dimnames = c(dimnames(x), list("d"))),
		list = function(x) list(d = x),
		frame = function(x) as.data.frame(x)
	),
	row = list(
		vector = function(x) x,
		matrix = function(x) cbind(w = x),
		frame = function(x) data.frame(w = x, row.names = names(x))
	)
)
align_forms$col = align_forms$row

align_coef = function(f) {
	b = coef(f)
	# a coefficient path (one column per period)
	if (is.matrix(b)) b = setNames(as.vector(b), outer(rownames(b), colnames(b), paste))
	b = unlist(b)
	b[order(names(b))]
}

align_same = function(a, b) is.numeric(a) && is.numeric(b) && length(a) == length(b) &&
	identical(is.na(a), is.na(b)) && max(c(0, abs(a - b)), na.rm = TRUE) < 1e-10

align_arg = function(kind) switch(kind, dyad = "Xdyad", row = "Xrow", col = "Xcol")

# the cells of one route and mode: the problems found and the number of cells
align_grid = function(r, bip) {
	bad = character(0)
	cells = 0L
	D = align_data(bip)
	mode = if (bip) "bipartite" else "unipartite"
	panel = !r %in% c("ame", "ame_als")
	fit = function(cov) entry_quiet(do.call(align_routes[[r]], c(list(D$Y, mode = mode), cov)))
	for (kind in names(align_forms)) {
		x = D[[kind]]
		for (fm in names(align_forms[[kind]])) {
			form = align_forms[[kind]][[fm]]
			label = paste(r, mode, kind, fm)
			once = function(how) setNames(list(form(align_change(x, how))), align_arg(kind))
			per = function(how, reverse = FALSE) {
				l = setNames(lapply(seq_along(D$Y), function(t) form(align_change(x + t, how))), names(D$Y))
				setNames(list(if (reverse) rev(l) else l), align_arg(kind))
			}
			# on a panel a list is one entry per period, so a list of covariates is not given once
			variants = list()
			if (!(panel && fm == "list")) variants$once = once
			if (panel) variants$per = per
			for (v in names(variants)) {
				ref = tryCatch(align_coef(fit(variants[[v]]("same"))), error = function(e) conditionMessage(e))
				if (!is.numeric(ref)) {
					bad = c(bad, paste(label, v, "same:", ref))
					next
				}
				# a per-period list: actors permuted and periods reversed at once
				alt = if (v == "per") list(perm_reversed = per("perm", reverse = TRUE), super = per("super")) else
					list(perm = once("perm"), super = once("super"))
				for (a in names(alt)) {
					cells = cells + 1L
					got = tryCatch(align_coef(fit(alt[[a]])), error = function(e) conditionMessage(e))
					ok = is.numeric(got) && identical(names(got), names(ref)) && max(abs(got - ref)) < 1e-10
					if (!ok) bad = c(bad, paste(label, v, a, if (is.character(got)) got))
				}
				cells = cells + 1L
				err = tryCatch({fit(variants[[v]]("lack")); NULL}, error = function(e) e)
				if (!inherits(err, "lame_covariate_actors")) bad = c(bad, paste(label, v, "lack not refused"))
			}
		}
	}
	list(bad = bad, cells = cells)
}

test_that("covariates are matched by actor name and period name on every route, mode, kind and form", {
	skip_on_cran()
	res = lapply(names(align_routes), function(r) lapply(c(FALSE, TRUE), function(bip) align_grid(r, bip)))
	res = unlist(res, recursive = FALSE)
	expect_identical(unlist(lapply(res, `[[`, "bad")), character(0))
	expect_gt(sum(vapply(res, `[[`, 0L, "cells")), 500L)
})

test_that("named per-period lists are matched by period name and period names are unique", {
	D = align_data(FALSE)
	x = D$dyad
	for (r in c("lame", "lamefast", "lamefastdyn", "lame_als")) {
		expect_error(entry_quiet(align_routes[[r]](D$Y, Xdyad = list(p1 = x, q2 = x))), class = "lame_covariate_periods")
		expect_error(entry_quiet(align_routes[[r]](D$Y, Xdyad = list(x, x, x))), class = "lame_covariate_periods")
		Yd = D$Y
		names(Yd) = c("p1", "p1")
		expect_error(entry_quiet(align_routes[[r]](Yd)), class = "lame_bad_period_names")
	}
	expect_error(entry_quiet(align_routes$ame(D$Y, Xdyad = x[c(1:6, 6), ])), class = "lame_covariate_actors")
})

test_that("newdata of predict() and simulate() is read by actor name and period name on every fit class", {
	skip_on_cran()
	bad = character(0)
	for (bip in c(FALSE, TRUE)) {
		D = align_data(bip)
		mode = if (bip) "bipartite" else "unipartite"
		for (r in c("ame", "ame_als", "lame", "lamefastdyn", "lame_als")) {
			panel = !r %in% c("ame", "ame_als")
			f = entry_quiet(do.call(align_routes[[r]], list(D$Y, mode = mode, Xdyad = align_forms$dyad$array(D$dyad))))
			p = function(nd) tryCatch(unlist(entry_quiet(predict(f, newdata = nd))), error = function(e) conditionMessage(e))
			for (fm in names(align_forms$dyad)) {
				# on a panel fit a list is one entry per period
				if (panel && fm == "list") next
				form = align_forms$dyad[[fm]]
				label = paste(r, mode, fm)
				ref = p(form(D$dyad))
				if (!is.numeric(ref)) {
					bad = c(bad, paste(label, "same:", ref))
					next
				}
				for (a in c("perm", "super")) {
					got = p(form(align_change(D$dyad, a)))
					if (!align_same(got, ref)) bad = c(bad, paste(label, a))
				}
				if (panel) {
					l = setNames(lapply(seq_along(D$Y), function(t) form(D$dyad)), names(D$Y))
					l2 = rev(setNames(lapply(seq_along(D$Y), function(t) form(align_change(D$dyad, "perm"))), names(D$Y)))
					got = p(l2)
					ref2 = p(l)
					if (!align_same(got, ref2) || !align_same(ref2, ref)) bad = c(bad, paste(label, "per-period reversed"))
				}
				if (!is.character(p(form(align_change(D$dyad, "lack"))))) bad = c(bad, paste(label, "lack not refused"))
			}
		}
		# simulate() with a node covariate permuted
		for (r in c("ame", "lame")) {
			f = entry_quiet(do.call(align_routes[[r]], list(D$Y, mode = mode, Xrow = D$row)))
			s = function(x) unlist(entry_quiet(simulate(f, nsim = 2, seed = 1, newdata = list(Xrow = x))))
			if (!identical(s(D$row), s(rev(D$row)))) bad = c(bad, paste(r, mode, "simulate perm"))
		}
	}
	expect_identical(bad, character(0))
})

test_that("Inf, NaN and 64-bit integers are refused at entry with one class on every route", {
	skip_on_cran()
	D = align_data(FALSE)
	Yi = D$Y
	Yi$p1[1, 2] = Inf
	Yn = D$Y
	Yn$p1[2, 1] = NaN
	for (r in names(align_routes)) {
		expect_error(entry_quiet(align_routes[[r]](Yi)), class = "lame_nonfinite_data", info = r)
		expect_error(entry_quiet(align_routes[[r]](Yn)), class = "lame_nonfinite_data", info = r)
		x = D$dyad
		x[3, 4] = -Inf
		expect_error(entry_quiet(align_routes[[r]](D$Y, Xdyad = x)), class = "lame_nonfinite_data", info = r)
		Yh = D$Y
		Yh$p1[1, 2] = 1e300
		expect_error(entry_quiet(align_routes[[r]](Yh)), class = "lame_nonfinite_data", info = r)
	}
	expect_error(entry_quiet(lame_parallel(Yi, R = 0, n_chains = 2, cores = 1, nscan = 10, burn = 2, odens = 1, verbose = FALSE, gof = FALSE)),
		class = "lame_nonfinite_data")
	# an integer64 object (bit64), read by its class
	y64 = structure(D$Y$p1, class = "integer64")
	expect_error(ame(y64, R = 0), class = "lame_integer64")
	expect_error(lame(list(y64, y64), R = 0), "as.numeric", class = "lame_integer64")
})

test_that("lame_multi() enters through the reader of lame()", {
	skip_on_cran()
	D = align_data(FALSE, TT = 3)
	expect_error(lame_multi(list(D$Y, D$Y), R = 0, method = "als"), class = "lame_multi_method")
	# a binary response with counts is thresholded with one warning for the call
	Yb = lapply(D$Y, function(m) 2 * (m > 0))
	w = 0
	withCallingHandlers(
		suppressMessages(lame_multi(list(Yb, Yb), family = "binary", R = 0, nscan = 10, burn = 2, odens = 1, verbose = FALSE, gof = FALSE)),
		warning = function(x) {
			if (inherits(x, "lame_binary_thresholded")) w <<- w + 1
			invokeRestart("muffleWarning")
		}
	)
	expect_equal(w, 1)
})

test_that("the parallel wrappers name a covariate as ame() and lame() do", {
	skip_on_cran()
	D = align_data(FALSE)
	xd = D$dyad
	a = entry_quiet(ame(D$Y$p1, Xdyad = xd, R = 0, nscan = 10, burn = 2, odens = 1, verbose = FALSE, gof = FALSE))
	b = entry_quiet(ame_parallel(D$Y$p1, Xdyad = xd, R = 0, n_chains = 2, cores = 1, nscan = 10, burn = 2, odens = 1, verbose = FALSE, gof = FALSE))
	expect_identical(colnames(b$BETA), colnames(a$BETA))
	expect_true("xd_dyad" %in% colnames(b$BETA))
})

test_that("empty selections of any type, factors as labels, and confint of no parameters", {
	skip_on_cran()
	grDevices::pdf(NULL)
	on.exit(grDevices::dev.off())
	D = align_data(FALSE, TT = 3)
	f = entry_quiet(lame(D$Y, R = 1, nscan = 20, burn = 5, odens = 1, verbose = FALSE, gof = FALSE, chains = 1))
	expect_s3_class(trace_plot(f, exclude = integer(0)), "ggplot")
	expect_s3_class(ab_plot(f, show_actors = integer(0)), "ggplot")
	expect_s3_class(uv_plot(f, highlight = integer(0)), "ggplot")
	expect_s3_class(uv_plot(f, show.usernames = integer(0)), "ggplot")
	expect_s3_class(uv_plot(f, highlight = factor(c("a1", "a2"))), "ggplot")
	m = entry_quiet(lame_multi(list(D$Y, D$Y), R = 0, nscan = 10, burn = 2, odens = 1, verbose = FALSE, gof = FALSE))
	for (pp in list(character(0), integer(0))) {
		ci = confint(m, parm = pp)
		expect_equal(dim(ci), c(0L, 2L))
	}
})

test_that("a forecast's covariate given once is used for each forecast period", {
	set.seed(3)
	n = 8; nm = paste0("a", 1:n)
	X = setNames(lapply(1:4, function(t) matrix(rnorm(n * n), n, n, dimnames = list(nm, nm))), paste0("t", 1:4))
	Y = lapply(X, function(x) { m = 0.5 * x + matrix(rnorm(n * n), n, n, dimnames = list(nm, nm)); diag(m) = NA; m })
	f = entry_quiet(lame(Y, Xdyad = X, R = 0, family = "normal", burn = 20, nscan = 100, odens = 2, verbose = FALSE, gof = FALSE, chains = 1))
	once = entry_quiet(predict(f, h = 2, newdata = X[[1]], seed = 1))
	each = entry_quiet(predict(f, h = 2, newdata = list(X[[1]], X[[1]]), seed = 1))
	expect_length(once, 2L)
	expect_equal(once, each)
	# forecast_pit() reads the same forms, and a refusal names the argument that was given
	set.seed(1); pit_once = entry_quiet(forecast_pit(f, y_future = list(Y[[1]]), newdata = X[[1]]))
	set.seed(1); pit_each = entry_quiet(forecast_pit(f, y_future = list(Y[[1]]), newdata = list(X[[1]])))
	expect_equal(pit_once$pit, pit_each$pit)
	e = tryCatch(entry_quiet(forecast_pit(f, y_future = list(Y[[1]]), newdata = list("a"))), error = function(e) e)
	expect_s3_class(e, "lame_newdata_form")
	expect_match(conditionMessage(e), "newdata")
})
