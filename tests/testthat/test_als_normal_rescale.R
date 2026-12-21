library(lame)
skip_on_cran()

# a normal response outside the conditioned range is fitted in units of its standard deviation and every
# quantity of the fit is returned in the response's units: against the fit of y, the fit of 1e9 y has each
# numeric leaf at the power of 1e9 (or the log shift) that the fit of 10 y, inside the range, shows

leaf_list = function(f) { paths = list(); walk = function(x, p) { if (is.environment(x) || is.function(x)) return(invisible())
	if (is.list(x) && !is.data.frame(x)) { for (k in seq_along(x)) walk(x[[k]], paste0(p, "$", if (is.null(names(x)) || names(x)[k] == "") k else names(x)[k])) }
	else if (is.numeric(x) && !is.integer(x)) paths[[p]] <<- as.numeric(unclass(x)) }
	walk(unclass(f), ""); paths }
rescale_net = function(nr, nc, sym = FALSE, seed = 5) {
	set.seed(seed); x = matrix(rnorm(nr * nc), nr)
	Y = 0.5 + 0.7 * x + outer(rnorm(nr), rnorm(nc), "+") + tcrossprod(matrix(rnorm(2 * nr), nr), matrix(rnorm(2 * nc), nc)) * 0.5 + matrix(rnorm(nr * nc), nr)
	if (sym) { Y = (Y + t(Y)) / 2; x = (x + t(x)) / 2 }
	if (nr == nc) diag(Y) = NA
	rn = sprintf("a%02d", 1:nr); cn = if (nr == nc) rn else sprintf("b%02d", 1:nc); dimnames(Y) = dimnames(x) = list(rn, cn); list(Y = Y, x = x)
}
# every leaf of the fits of 1e9 y and 1e-9 y (both rescaled) at the power of 1e18 (or the log shift) of its unit,
# read from the fits of y and 10 y inside the range; and every leaf of the fit of 1e9 y against that of y to 2e-3,
# apart from the convergence traces and the uncertainty of the factor scale, whose two refits are not equivariant
traces = "^\\$(dev_history|irls_diagnostics\\$|eb\\$variational\\$(residual|gain|step|tolerance))"
scale_refits = "^\\$(eb\\$variational\\$scale\\$sd_log|UVPM_sd|ULUPM_sd|U_sd|V_sd|L_sd|L_ci)$"
check_units = function(fit) {
	f1 = suppressWarnings(fit(1)); f10 = suppressWarnings(fit(10)); fb = suppressWarnings(fit(1e9)); fs = suppressWarnings(fit(1e-9))
	expect_null(f1$meta$response_scale); expect_gt(fb$meta$response_scale, 1e8); expect_lt(fs$meta$response_scale, 1e-6)
	L1 = leaf_list(f1); L10 = leaf_list(f10); Lb = leaf_list(fb); Ls = leaf_list(fs)
	expect_setequal(setdiff(names(Lb), "$meta$response_scale"), names(L1))
	bad = loose = character()
	for (p in intersect(names(L1), names(Lb))) {
		a = L1[[p]]; b10 = L10[[p]]; b = Lb[[p]]; sm = Ls[[p]]
		if (length(a) != length(b) || length(a) != length(b10) || !identical(is.finite(a), is.finite(b))) { bad = c(bad, p); next }
		ok = is.finite(a) & is.finite(b10) & is.finite(b) & is.finite(sm) & a != 0
		if (!any(ok) || grepl(traces, p)) next
		# the power of 10 of each element (half powers for the factors), or the shift per log 10
		e = round(2 * log(abs(b10[ok] / a[ok])) / log(10)) / 2
		# a shift is a whole number of cells, effects or factor entries per log of the scale
		sc = round((b10[ok] - a[ok]) / log(10))
		ref = sm[ok] * 1e18^e
		exact = all(abs(b[ok] - ref) <= 1e-8 * max(abs(ref))) || all(abs((b[ok] - sm[ok]) - sc * log(1e18)) <= 1e-6 * pmax(1, abs(sc * log(1e18))))
		if (grepl(scale_refits, p)) next
		if (!exact) bad = c(bad, p)
		ref1 = a[ok] * 1e9^e
		if (!(all(abs(b[ok] - ref1) <= 2e-3 * max(abs(ref1))) || all(abs((b[ok] - a[ok]) / log(1e9) - sc) <= 1e-3 * pmax(1, abs(sc))))) loose = c(loose, p)
	}
	expect_identical(bad, character())
	expect_identical(loose, character())
}

test_that("a directed normal fit at R = 0 and R = 2 is returned in the response's units", {
	d = rescale_net(20, 20)
	for (R in c(0L, 2L)) check_units(function(c) ame_als(c * d$Y, Xdyad = d$x, R = R, family = "normal", verbose = FALSE))
})

test_that("bipartite, undirected and panel normal fits are returned in the response's units", {
	d2 = rescale_net(20, 14); d3 = rescale_net(20, 20, sym = TRUE); dp = lapply(1:3, function(t) rescale_net(20, 20, seed = t))
	# the two-mode fits of 1e9 y and 1e-9 y stop one iteration apart at the default tolerance (their data differ
	# in the last bit), so the exact comparison is made at fits run to their fixed point
	check_units(function(c) ame_als(c * d2$Y, Xdyad = d2$x, R = 2, family = "normal", mode = "bipartite", verbose = FALSE, tol = 1e-12, max_iter = 2000))
	check_units(function(c) ame_als(c * d3$Y, Xdyad = d3$x, R = 1, family = "normal", symmetric = TRUE, verbose = FALSE))
	check_units(function(c) lame_als(lapply(dp, function(d) c * d$Y), Xdyad = lapply(dp, `[[`, "x"), R = 2, family = "normal", verbose = FALSE))
})

test_that("fits of 1e-9 y and 1e9 y agree after scaling back, and with y to the stop rule", {
	d = rescale_net(20, 20)
	for (R in c(0L, 2L)) {
		f = lapply(c(1e-9, 1, 1e9), function(c) ame_als(c * d$Y, Xdyad = d$x, R = R, family = "normal", verbose = FALSE, tol = 1e-12, max_iter = 2000))
		cs = c(1e-9, 1, 1e9); v = c("va", "cab", "vb", "ve")
		co = lapply(1:3, function(i) coef(f[[i]]) / cs[i]); se = lapply(1:3, function(i) sqrt(diag(vcov(f[[i]]))) / cs[i])
		vc = lapply(1:3, function(i) f[[i]]$VC[v] / cs[i]^2)
		expect_equal(co[[1]], co[[3]], tolerance = 1e-8); expect_equal(se[[1]], se[[3]], tolerance = 1e-8); expect_equal(vc[[1]], vc[[3]], tolerance = 1e-8)
		expect_equal(co[[2]], co[[3]], tolerance = 1e-8); expect_equal(vc[[2]], vc[[3]], tolerance = 1e-8)
		# the standard errors of a fit with factors carry two refits of the factor scale, equivariant to 1e-3
		expect_equal(se[[2]], se[[3]], tolerance = if (R == 0L) 1e-8 else 1e-3)
		expect_equal(f[[1]]$VC[["rho"]], f[[3]]$VC[["rho"]], tolerance = 1e-8)
	}
})
