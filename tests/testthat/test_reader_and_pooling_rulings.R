skip_on_cran()

# R55: a one-mode network or dyadic covariate whose columns are in another order than its rows is the
# same data; row and column names that are different actor sets are refused in a one-mode call
r55_data = function() {
	set.seed(55)
	rn = sprintf("a%02d", 1:8)
	xd = array(rnorm(8 * 8 * 2), c(8, 8, 2), dimnames = list(rn, rn, c("xa", "xb")))
	xc = matrix(rnorm(8), 8, 1, dimnames = list(rn, "xc"))
	y = 0.9 * xd[, , 1] + matrix(rnorm(64), 8, 8, dimnames = list(rn, rn))
	diag(y) = NA
	list(y = y, xd = xd, xc = xc, px = c(3, 1, 8, 2, 7, 4, 6, 5))
}
r55_same = function(a, b) {
	expect_identical(coef(a), coef(b))
	expect_identical(fitted(a), fitted(b))
}
r55_q = function(e) suppressWarnings(suppressMessages(e))
r55_sm = list(R = 1, nscan = 40, burn = 10, odens = 1, verbose = FALSE, chains = 1, seed = 1, gof = FALSE)

test_that("one-mode columns in another order than rows give the fit of the ordered data (R55)", {
	d = r55_data()
	f0 = r55_q(do.call(ame, c(list(d$y, Xdyad = d$xd, Xcol = d$xc), r55_sm)))
	r55_same(f0, r55_q(do.call(ame, c(list(d$y[, d$px], Xdyad = d$xd, Xcol = d$xc), r55_sm))))
	r55_same(f0, r55_q(do.call(ame, c(list(d$y, Xdyad = d$xd[, d$px, ], Xcol = d$xc), r55_sm))))
	yl = list(t1 = d$y, t2 = d$y)
	xl = list(t1 = d$xd, t2 = d$xd)
	yp = lapply(yl, function(z) z[, d$px])
	r55_same(r55_q(do.call(lame, c(list(yl, Xdyad = xl), r55_sm))), r55_q(do.call(lame, c(list(yp, Xdyad = xl), r55_sm))))
	r55_same(r55_q(ame_als(d$y, Xdyad = d$xd, R = 1, verbose = FALSE)), r55_q(ame_als(d$y[, d$px], Xdyad = d$xd, R = 1, verbose = FALSE)))
	r55_same(r55_q(lame_als(yl, Xdyad = xl, R = 1, verbose = FALSE)), r55_q(lame_als(yp, Xdyad = xl, R = 1, verbose = FALSE)))
	r55_same(
		r55_q(lame(yl, Xdyad = xl, R = 1, method = "als", dynamic_uv = TRUE, verbose = FALSE)),
		r55_q(lame(yp, Xdyad = xl, R = 1, method = "als", dynamic_uv = TRUE, verbose = FALSE))
	)
})

test_that("one-mode row and column names of different actor sets are refused with one class (R55)", {
	d = r55_data()
	yd = d$y
	colnames(yd) = sprintf("b%02d", 1:8)
	expect_error(r55_q(do.call(ame, c(list(yd), r55_sm))), class = "lame_one_mode_actor_sets")
	expect_error(r55_q(ame_als(yd, verbose = FALSE)), class = "lame_one_mode_actor_sets")
	expect_error(r55_q(lame_als(list(t1 = yd, t2 = yd), verbose = FALSE)), class = "lame_one_mode_actor_sets")
	expect_error(r55_q(do.call(lame, c(list(list(t1 = yd, t2 = yd)), r55_sm))), "bipartite", class = "lame_one_mode_actor_sets")
	expect_s3_class(r55_q(do.call(ame, c(list(yd, mode = "bipartite"), r55_sm))), "ame")
})

# R56: an empty entry in a per-period covariate list is refused at entry on every route and mode
test_that("an empty covariate period is refused with class lame_covariate_periods (R56)", {
	set.seed(56)
	q = function(e) suppressWarnings(suppressMessages(e))
	sm = list(R = 0, nscan = 40, burn = 10, odens = 1, verbose = FALSE, chains = 1, seed = 1, gof = FALSE)
	rn = sprintf("a%02d", 1:6)
	y = matrix(rnorm(36), 6, 6, dimnames = list(rn, rn))
	diag(y) = NA
	yl = list(t1 = y, t2 = y)
	xr = list(t1 = matrix(rnorm(6), 6, 1, dimnames = list(rn, "w")), t2 = NULL)
	xd = list(t1 = array(rnorm(36), c(6, 6, 1), dimnames = list(rn, rn, "d")), t2 = NULL)
	expect_error(q(do.call(lame, c(list(yl, Xrow = xr), sm))), "matrix of", class = "lame_covariate_periods")
	expect_error(q(do.call(lame, c(list(yl, Xdyad = xd), sm))), class = "lame_covariate_periods")
	expect_error(q(lame_als(yl, Xcol = xr, verbose = FALSE)), class = "lame_covariate_periods")
	expect_error(q(lame(yl, Xrow = xr, method = "als", verbose = FALSE)), class = "lame_covariate_periods")
	cn = sprintf("b%02d", 1:5)
	yb = matrix(rnorm(30), 6, 5, dimnames = list(rn, cn))
	ybl = list(t1 = yb, t2 = yb)
	xc = list(t1 = matrix(rnorm(5), 5, 1, dimnames = list(cn, "v")), t2 = NULL)
	expect_error(q(do.call(lame, c(list(ybl, Xcol = xc, mode = "bipartite"), sm))), class = "lame_covariate_periods")
	expect_error(q(lame_als(ybl, Xcol = xc, mode = "bipartite", verbose = FALSE)), class = "lame_covariate_periods")
})

# R57: list_to_array() and list_to_array_bipartite() follow the reader's rules on a direct call
test_that("list_to_array and list_to_array_bipartite read slices with the reader's rules (R57)", {
	rn = c("a", "b", "c")
	y = matrix(1:9 + 0, 3, 3)
	out = list_to_array(rn, list(t1 = y), NULL, NULL, NULL)
	expect_identical(unname(out$Y[, , 1]), y)
	expect_error(list_to_array(c(rn, "d"), list(t1 = y), NULL, NULL, NULL), class = "lame_bad_actor_names")
	yn = y
	dimnames(yn) = list(c("a", "b", "z"), c("a", "b", "z"))
	expect_error(list_to_array(rn, list(t1 = yn), NULL, NULL, NULL), class = "lame_bad_actor_names")
	dimnames(y) = list(rn, rn)
	# a covariate's actors outside the set are dropped (R42)
	xr = matrix(1:4 + 0, 4, 1, dimnames = list(c("c", "a", "b", "z"), "w"))
	out = list_to_array(rn, list(t1 = y), NULL, list(t1 = xr), NULL)
	expect_identical(out$Xrow[, 1, 1], c(a = 2, b = 3, c = 1))
	# columns matched by name
	yp = y[, c(3, 1, 2)]
	expect_identical(list_to_array(rn, list(t1 = yp), NULL, NULL, NULL)$Y, list_to_array(rn, list(t1 = y), NULL, NULL, NULL)$Y)
	# data frames through the reader
	out = list_to_array(rn, list(t1 = y), NULL, list(t1 = data.frame(w = c(5, 6, 7))), NULL)
	expect_identical(unname(out$Xrow[, 1, 1]), c(5, 6, 7))
	expect_error(
		list_to_array(rn, list(t1 = y), NULL, list(t1 = data.frame(w = c("x", "y", "z"))), NULL),
		"non-numeric",
		class = "lame_bad_argument"
	)
	expect_error(list_to_array(rn, list(t1 = y, t2 = y), NULL, list(t1 = xr, t2 = NULL), NULL), class = "lame_covariate_periods")
	# two-mode: an unnamed slice by position, columns by name, covariate names from period 1
	cn = c("p", "q")
	yb = matrix(1:6 + 0, 3, 2, dimnames = list(rn, cn))
	xd1 = array(1:6 + 0, c(3, 2, 1), dimnames = list(rn, cn, "d1"))
	xd2 = array(7:12 + 0, c(3, 2, 1), dimnames = list(rn, rev(cn), "other"))
	expect_warning(
		out <- lame:::list_to_array_bipartite(rn, cn, list(t1 = yb, t2 = yb[, 2:1]), list(xd1, xd2)),
		class = "lame_covariate_renamed"
	)
	expect_identical(out$Y[, , 2], out$Y[, , 1])
	expect_identical(unname(lame:::list_to_array_bipartite(rn, cn, list(t1 = unname(yb)))$Y[, , 1]), unname(yb))
	expect_identical(dimnames(out$Xdyad[[2]])[[3]], dimnames(out$Xdyad[[1]])[[3]])
	expect_identical(out$Xdyad[[2]][, "p", 1], c(a = 10, b = 11, c = 12))
	expect_error(lame:::list_to_array_bipartite(rn, cn, list(t1 = yb), list(NULL)), class = "lame_covariate_periods")
})

# R58: the chain auto-extension monitors only quantities the fit estimates
test_that("the chain policy leaves out what the fit reports as not estimated (R58)", {
	set.seed(58)
	y = matrix(rbinom(64, 1, 0.4), 8, 8, dimnames = list(sprintf("a%02d", 1:8), sprintf("a%02d", 1:8)))
	diag(y) = NA
	fit = suppressWarnings(suppressMessages(ame(y, family = "binary", R = 0, nscan = 40, burn = 10, odens = 1,
		verbose = FALSE, chains = 1, seed = 1, gof = FALSE)))
	s = lame:::.lame_chain_series(fit)
	expect_false(any(lame:::.lame_vc_absent(fit) %in% names(s)))
	expect_false("ve" %in% names(s))
	expect_false("cab" %in% names(s))
})

# R59: combine_ame_chains reads every field by its exact name
test_that("combine_ame_chains does not read a field under a longer name (R59)", {
	set.seed(59)
	y = matrix(rnorm(36), 6, 6, dimnames = list(sprintf("a%02d", 1:6), sprintf("a%02d", 1:6)))
	diag(y) = NA
	fits = lapply(1:2, function(s) {
		f = suppressWarnings(suppressMessages(ame(y, R = 0, nscan = 40, burn = 10, odens = 1, verbose = FALSE,
			chains = 1, seed = s, gof = FALSE)))
		f$UVPM = NULL
		f$UVPM_sd = matrix(1, 6, 6)
		f
	})
	pooled = suppressWarnings(suppressMessages(combine_ame_chains(fits)))
	expect_null(pooled[["UVPM"]])
})
