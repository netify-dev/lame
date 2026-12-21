# round 17 (R165): the help states the fixed priors of bipartite and symmetric static positions, the flat prior of the
# free explicit cutpoints and the centred form in which a fit of positive rank is reported

test_that("R165: the help states the position priors, the cutpoint prior and the centred form", {
	skip_on_cran()
	rd = tryCatch(tools::Rd_db("lame"), error = function(e) NULL)
	skip_if(!length(rd), "the help of the installed package is not available")
	txt = function(fn) gsub("\\s+", " ", paste(as.character(rd[[paste0(fn, ".Rd")]]), collapse = ""))
	a = txt("ame")
	expect_match(a, "are independent N\\(0, w\\)")
	expect_match(a, "Gamma\\(1, rate 1/2\\)")
	expect_match(a, "centred over the actors")
	for (fn in c("ame", "lame")) expect_match(txt(fn), "flat prior on their ordered values", info = fn)
})

test_that("R165: the prior variance of a weight is the response variance of a normal fit and 1 otherwise", {
	set.seed(1)
	Y = matrix(rnorm(64, 0, 3), 8); diag(Y) = NA
	wv = get(".lame_weight_prior_var", asNamespace("lame"))
	expect_equal(wv(Y, "normal"), var(Y[is.finite(Y)]))
	for (fam in c("binary", "ordinal", "poisson")) expect_identical(wv(Y, fam), 1)
})

test_that("R165: a fit of positive rank with both margins is reported with a centred product", {
	skip_on_cran()
	set.seed(4)
	n = 15
	Y = matrix(rnorm(n * n), n) + outer(rnorm(n), rnorm(n)); diag(Y) = NA
	dimnames(Y) = list(paste0("a", 1:n), paste0("a", 1:n))
	Yb = matrix(rnorm(150), 15, dimnames = list(paste0("a", 1:15), paste0("b", 1:10)))
	fit = function(Y, ...) suppressWarnings(ame(Y, R = 1, nscan = 300, burn = 100, odens = 5, verbose = FALSE, gof = FALSE, seed = 2, ...))
	off = function(P) max(abs(rowMeans(P)), abs(colMeans(P)))
	expect_lt(off(fit(Y)$UVPM), 1e-10)
	expect_lt(off(fit((Y + t(Y)) / 2, symmetric = TRUE)$ULUPM), 1e-10)
	expect_lt(off(fit(Yb, mode = "bipartite")$UVPM), 1e-10)
	# a margin switched off: the mean of the product stays with it, reported as UV_MEAN
	f0 = fit(Y, rvar = FALSE)
	expect_gt(off(f0$UVPM), 1e-3)
	expect_false(is.null(f0$UV_MEAN))
})
