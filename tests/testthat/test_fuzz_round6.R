# regressions of the break-it harness, round 6: plural marks, newdata of dropped covariates,
# logical networks on the fast routes, binary replicates, plots, designed refusals

quiet = function(expr) suppressWarnings(suppressMessages(expr))

test_that("every cli message with a plural mark renders with a quantity", {
	# each string literal is formatted on its own, so a {?} mark needs a value in the same string;
	# values are replaced by a number and the string rendered
	ns = asNamespace("lame")
	strs = character(0)
	walk = function(e) {
		if (is.character(e)) {
			strs <<- c(strs, e[!is.na(e) & grepl("{?", e, fixed = TRUE)])
		} else if (is.call(e) || is.pairlist(e) || is.expression(e)) {
			el = as.list(e)
			for (k in seq_along(el)) {
				if (identical(el[[k]], quote(expr = ))) next
				walk(el[[k]])
			}
		}
	}
	for (nm in ls(ns, all.names = TRUE)) {
		f = get(nm, envir = ns)
		if (is.function(f) && !is.primitive(f)) {
			walk(body(f))
			walk(formals(f))
		}
	}
	strs = unique(strs)
	expect_gt(length(strs), 50L)
	render = function(x) {
		y = gsub("(?<!\\{)\\{(?![?.{])[^{}]*\\}", "{2}", x, perl = TRUE)
		tryCatch({
			cli::format_inline(y)
			""
		}, error = function(e) conditionMessage(e))
	}
	res = vapply(strs, render, "")
	expect_equal(unname(strs[grepl("pluralize", res)]), character(0))
})

# an ordinal network with a constant dyadic covariate
ord_data = function(n = 8, sym = FALSE) {
	set.seed(1)
	Y = matrix(sample(1:3, n * n, TRUE), n, n)
	if (sym) Y[lower.tri(Y)] = t(Y)[lower.tri(Y)]
	diag(Y) = NA
	dimnames(Y) = list(sprintf("a%02d", 1:n), sprintf("a%02d", 1:n))
	Xd = array(1, c(n, n, 1), dimnames = list(rownames(Y), colnames(Y), "x1"))
	Xr = matrix(rnorm(n), n, 1, dimnames = list(rownames(Y), "r1"))
	list(Y = Y, Xd = Xd, Xr = Xr)
}

test_that("a symmetric ordinal fit leaves out a constant dyadic covariate with one message", {
	skip_on_cran()
	d = ord_data(sym = TRUE)
	n_msg = 0L
	fit = withCallingHandlers(
		ame(d$Y, Xdyad = d$Xd, R = 0, family = "ordinal", symmetric = TRUE, nscan = 100, burn = 20, odens = 5, verbose = FALSE, chains = 1),
		lame_ordinal_constant_covariate = function(m) n_msg <<- n_msg + 1L,
		message = function(m) invokeRestart("muffleMessage"),
		warning = function(w) invokeRestart("muffleWarning")
	)
	expect_equal(n_msg, 1L)
	expect_false("x1_dyad" %in% colnames(fit$BETA))
	expect_equal(fit$dropped_covariates$names, "x1_dyad")
})

test_that("newdata in the form of the data is read when the fit left a covariate out", {
	skip_on_cran()
	d = ord_data()
	fit = quiet(ame(d$Y, Xdyad = d$Xd, Xrow = d$Xr, R = 0, family = "ordinal", nscan = 100, burn = 20, odens = 5, verbose = FALSE, chains = 1))
	b = predict(fit, type = "link")
	# named, unnamed and matrix newdata
	expect_equal(predict(fit, newdata = d$Xd, type = "link"), b)
	xu = d$Xd
	dimnames(xu)[[3]] = NULL
	expect_equal(predict(fit, newdata = xu, type = "link"), b)
	expect_equal(predict(fit, newdata = d$Xd[, , 1], type = "link"), b)
	# a panel fit without any coefficient left
	Yl = list(t1 = d$Y, t2 = d$Y, t3 = d$Y)
	Xl = list(t1 = d$Xd, t2 = d$Xd, t3 = d$Xd)
	fl = quiet(lame(Yl, Xdyad = Xl, R = 0, family = "ordinal", nscan = 100, burn = 20, odens = 5, verbose = FALSE, chains = 1))
	expect_equal(ncol(fl$BETA), 0L)
	expect_equal(predict(fl, newdata = Xl, type = "link"), predict(fl, type = "link"))
	# a forecast takes its newdata in the same form
	expect_no_error(predict(fl, h = 1, newdata = list(d$Xd), type = "link"))
})

test_that("a logical network without family is a binary fit on the fast routes, as its 0/1 numbers", {
	set.seed(2)
	n = 10
	Yl = matrix(runif(n * n) < .4, n, n)
	diag(Yl) = NA
	fl = quiet(ame_als(Yl, R = 0, verbose = FALSE))
	fn = quiet(ame_als(1 * Yl, R = 0, family = "binary", verbose = FALSE))
	fi = quiet(ame_als(matrix(as.integer(Yl), n, n), R = 0, family = "binary", verbose = FALSE))
	expect_equal(fl$family, "binary")
	expect_equal(fitted(fl), fitted(fn))
	expect_equal(fitted(fi), fitted(fn))
	expect_true(all(fitted(fl) >= 0 & fitted(fl) <= 1, na.rm = TRUE))
	expect_true(all(predict(fl, type = "response") >= 0 & predict(fl, type = "response") <= 1, na.rm = TRUE))
	expect_equal(fl$call$family, "binary")
	pl = list(Yl, Yl)
	gl = quiet(lame_als(pl, R = 0, verbose = FALSE))
	gn = quiet(lame_als(lapply(pl, function(y) 1 * y), R = 0, family = "binary", verbose = FALSE))
	expect_equal(gl$family, "binary")
	expect_equal(fitted(gl), fitted(gn))
})

test_that("binary replicates of a moving fast fit agree with its fitted values", {
	skip_on_cran()
	set.seed(3)
	n = 6
	Y = lapply(1:3, function(t) {
		y = matrix(rbinom(n * n, 1, .7), n, n)
		diag(y) = NA
		dimnames(y) = list(letters[1:n], letters[1:n])
		y
	})
	fit = quiet(lame(Y, R = 0, family = "binary", dynamic_ab = TRUE, method = "als", verbose = FALSE))
	f = fitted(fit)
	sim = simulate(fit, nsim = 400, seed = 3)
	m = Reduce(`+`, lapply(sim$Y, function(s) unlist(s))) / length(sim$Y)
	ff = unlist(f)
	ok = !is.na(ff) & !is.na(m)
	se = sqrt(sum(ff[ok] * (1 - ff[ok]))) / sum(ok) / sqrt(length(sim$Y))
	expect_lt(abs(mean(m[ok]) - mean(ff[ok])), 4 * se)
})

test_that("coefficient plots leave out terms without an interval, without a warning", {
	td = data.frame(term = c("intercept", "x1_dyad"), estimate = c(NA, .5), conf.low = c(NA, .1), conf.high = c(NA, .9))
	drawn = lame:::.coef_plot_rows(td)
	expect_equal(as.character(drawn$td$term), "x1_dyad")
	expect_match(drawn$caption, "intercept")
	td$estimate = NA
	expect_error(lame:::.coef_plot_rows(td), class = "lame_no_coefficients")
})

test_that("uv_plot leaves out the ties of an actor without a position, without a warning", {
	skip_on_cran()
	set.seed(7)
	nm = letters[1:7]
	Y = lapply(1:3, function(t) {
		keep = if (t == 1) nm[1:6] else if (t == 2) nm[2:7] else nm
		y = matrix(rbinom(length(keep)^2, 1, .4), length(keep), length(keep), dimnames = list(keep, keep))
		diag(y) = NA
		y
	})
	fit = quiet(lame(Y, R = 2, family = "binary", dynamic_uv = TRUE, nscan = 60, burn = 20, odens = 5, verbose = FALSE, chains = 1))
	# an actor with no position in two periods, as under changing composition
	fit$U[1, , 1:2] = NA
	p = quiet(uv_plot(fit, layout = "circle", nodes = "both", plot_type = "snapshot", time_point = "average", show.edges = TRUE))
	grDevices::pdf(NULL)
	on.exit(grDevices::dev.off(), add = TRUE)
	expect_no_warning(ggplot2::ggplotGrob(p))
	# its points in the panels of the periods it is absent from
	p2 = quiet(uv_plot(fit, layout = "biplot", nodes = "row", plot_type = "faceted", time_point = "average"))
	expect_no_warning(ggplot2::ggplotGrob(p2))
})

test_that("print(compact = ) changes the print of a fit with two moving parts", {
	skip_on_cran()
	set.seed(4)
	n = 6
	Y = lapply(1:3, function(t) {
		y = matrix(rnorm(n * n), n, n)
		diag(y) = NA
		dimnames(y) = list(letters[1:n], letters[1:n])
		y
	})
	fit = quiet(lame(Y, R = 1, dynamic_uv = TRUE, dynamic_ab = TRUE, nscan = 60, burn = 20, odens = 5, verbose = FALSE, chains = 1))
	a = utils::capture.output(print(fit, compact = TRUE))
	b = utils::capture.output(print(fit, compact = FALSE))
	expect_false(identical(a, b))
})

test_that("fitted() and residuals() of a bootstrap say to call them on the bootstrapped fit", {
	skip_on_cran()
	set.seed(5)
	n = 8
	Y = matrix(rnorm(n * n), n, n)
	diag(Y) = NA
	fit = quiet(ame_als(Y, R = 0, verbose = FALSE))
	b = quiet(ame_als_bootstrap(fit, R = 40, seed = 1, verbose = FALSE))
	expect_error(fitted(b), class = "lame_boot_no_fitted")
	expect_error(residuals(b), class = "lame_boot_no_fitted")
})

test_that("designed refusals carry their own class", {
	skip_on_cran()
	set.seed(6)
	n = 6
	Y = matrix(NA_real_, n, n)
	Y[1, 2] = 1
	Y[2, 1] = 0
	expect_error(quiet(ame(Y, R = 0, family = "binary", nscan = 20, burn = 5, odens = 5, verbose = FALSE)), class = "lame_too_few_actors")
	Ys = lapply(1:3, function(t) {
		y = matrix(rnorm(n * n), n, n)
		y = (y + t(y)) / 2
		diag(y) = NA
		y
	})
	expect_error(
		quiet(lame(Ys, R = 1, symmetric = TRUE, dynamic_uv = TRUE, dynamic_uv_kind = "t", nscan = 20, burn = 5, odens = 5, verbose = FALSE)),
		class = "lame_dynamic_uv_kind_unsupported"
	)
	Yb = lapply(1:3, function(t) matrix(rnorm(n * 4), n, 4, dimnames = list(letters[1:n], LETTERS[1:4])))
	expect_error(
		quiet(lame(Yb, R = 1, mode = "bipartite", dynamic_uv = TRUE, dynamic_uv_kind = "t", nscan = 20, burn = 5, odens = 5, verbose = FALSE)),
		class = "lame_dynamic_uv_kind_unsupported"
	)
})

test_that("unnamed covariates take the sampler's names on every route", {
	skip_on_cran()
	set.seed(8)
	n = 6
	an = letters[1:n]
	Y = matrix(rnorm(n * n), n, n, dimnames = list(an, an))
	diag(Y) = NA
	Xd = array(rnorm(n * n * 2), c(n, n, 2))
	Xr = matrix(rnorm(n), n, 1)
	Xc = matrix(rnorm(n), n, 1)
	want = c("intercept", "Xdyad1_dyad", "Xdyad2_dyad", "Xrow1_row", "Xcol1_col")
	L = function(x) list(t1 = x, t2 = x)
	mc = function(f, ...) quiet(f(..., nscan = 20, burn = 5, odens = 5, verbose = FALSE, chains = 1))
	fits = list(
		ame = mc(ame, Y, Xdyad = Xd, Xrow = Xr, Xcol = Xc),
		lame = mc(lame, L(Y), Xdyad = L(Xd), Xrow = L(Xr), Xcol = L(Xc)),
		ame_als = quiet(ame_als(Y, Xdyad = Xd, Xrow = Xr, Xcol = Xc, verbose = FALSE)),
		lame_als = quiet(lame_als(L(Y), Xdyad = L(Xd), Xrow = L(Xr), Xcol = L(Xc), verbose = FALSE)),
		moving = quiet(lame(L(Y), Xdyad = L(Xd), Xrow = L(Xr), Xcol = L(Xc), dynamic_ab = TRUE, method = "als", verbose = FALSE))
	)
	for (r in names(fits)) {
		cf = coef(fits[[r]])
		expect_setequal(if (is.matrix(cf)) rownames(cf) else names(cf), want)
	}
	# unnamed newdata of the data's form, on the fast route too
	expect_no_error(predict(fits$ame_als, newdata = Xd))
})

test_that("coef() withholds the coefficients summary() and confint() withhold, NA included", {
	skip_on_cran()
	set.seed(9)
	n = 12
	Y = lapply(1:3, function(t) {
		y = matrix(rbinom(n * n, 1, .05), n, n, dimnames = list(sprintf("a%02d", 1:n), sprintf("a%02d", 1:n)))
		diag(y) = NA
		y
	})
	fit = quiet(lame(Y, R = 1, family = "binary", nscan = 100, burn = 20, odens = 5, verbose = FALSE, chains = 2))
	cf = coef(fit)
	est = summary(fit)$coefficients[names(cf), 1]
	expect_identical(unname(is.na(cf)), unname(is.na(est)))
	expect_true(is.na(cf[["intercept"]]))
	expect_true(all(is.na(confint(fit)["intercept", ])))
	expect_equal(unname(cf[!is.na(cf)]), unname(est[!is.na(est)]))
})

# fuzz case 24507 (round 30): a constant dyadic covariate left out of a data-induced ordinal fit took
# its slice out of the design but not out of the design's cross products, and a symmetric fit with a
# moving node coefficient stopped with "non-conformable arguments"
test_that("a constant covariate left out of an ordinal fit leaves the fit of the others unchanged", {
	set.seed(5); n = 11; Tt = 4
	x = rnorm(n)
	Y = array(NA, c(n, n, Tt))
	for (t in 1:Tt) {
		m = outer(x, x, "+") * 0.5 + matrix(rnorm(n * n), n, n); m = (m + t(m)) / 2
		y = matrix(cut(m, c(-Inf, -0.5, 0.5, Inf), labels = FALSE) - 1, n, n); diag(y) = NA
		Y[, , t] = y
	}
	Xr = lapply(1:Tt, function(t) cbind(x + rnorm(n, sd = 0.05)))
	Xd = lapply(1:Tt, function(t) matrix(1, n, n))
	arg = list(family = "ordinal", symmetric = TRUE, R = 0, nscan = 60, burn = 20, odens = 2, verbose = FALSE,
		plot = FALSE, seed = 3, gof = FALSE)
	run = function(...) suppressMessages(do.call(lame, c(list(Y, ...), arg)))
	for (db in list(FALSE, TRUE)) {
		with_const = run(Xrow = Xr, Xdyad = Xd, dynamic_beta = db)
		expect_identical(unname(with_const$BETA), unname(run(Xrow = Xr, dynamic_beta = db)$BETA))
		expect_true(length(unlist(with_const$dropped_covariates)) > 0)
	}
	# the directed fit too
	Yd = Y; Yd[2, 3, ] = (Yd[2, 3, ] + 1) %% 3
	argd = modifyList(arg, list(symmetric = FALSE))
	rund = function(...) suppressMessages(do.call(lame, c(list(Yd, ...), argd)))
	expect_identical(unname(rund(Xrow = Xr, Xdyad = Xd, dynamic_beta = TRUE)$BETA), unname(rund(Xrow = Xr, dynamic_beta = TRUE)$BETA))
})
