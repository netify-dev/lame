skip_on_cran()

# a covariate name is one covariate past the entry door (.lame_cov_unique, R/support_stack.R): designs,
# coefficients, their units and new data are matched by name. Two covariates given one name are the same two
# covariates under names of their own, on every route, and the call says so

cn_data = function(seed = 14, n = 13) {
	set.seed(seed); ids = sprintf("a%02d", seq_len(n))
	x1 = matrix(rnorm(n * n), n); x2 = matrix(rnorm(n * n, 3, 2), n); z1 = rnorm(n); z2 = rnorm(n, 10, 3)
	y = 0.2 + x1 - x2 + outer(0.5 * z1 + 0.2 * z2 + rnorm(n, 0, .3), rnorm(n, 0, .3), "+") + matrix(rnorm(n * n), n)
	diag(y) = NA; dimnames(y) = list(ids, ids)
	X = array(c(x1, x2), c(n, n, 2), dimnames = list(ids, ids, c("x1", "x2")))
	Z = cbind(z1 = z1, z2 = z2); rownames(Z) = ids
	list(y = y, X = X, Z = Z)
}
cn_named = function(a, k, to) { dimnames(a)[[k]] = to; a }
cn_fit = function(route, d, X, Z) {
	Y2 = list(p1 = d$y, p2 = d$y); X2 = list(p1 = X, p2 = X); Z2 = list(p1 = Z, p2 = Z)
	switch(route,
		ame_als = ame_als(d$y, Xdyad = X, Xrow = Z, verbose = FALSE),
		ame = ame(d$y, Xdyad = X, Xrow = Z, nscan = 200, burn = 50, odens = 5, verbose = FALSE, seed = 1),
		lame_als = lame_als(Y2, Xdyad = X2, Xrow = Z2, verbose = FALSE),
		lame = lame(Y2, Xdyad = X2, Xrow = Z2, nscan = 200, burn = 50, odens = 5, verbose = FALSE, seed = 1))
}
cn_quiet = function(e) suppressWarnings(suppressMessages(e))
# every message but the one under test
cn_quiet_but = function(e) suppressWarnings(withCallingHandlers(e, message = function(m) {
	if (!inherits(m, "lame_covariate_names_unique")) invokeRestart("muffleMessage")
}))

test_that("the rule that makes repeated covariate names unique", {
	u = lame:::.lame_cov_names_unique
	expect_identical(u(c("x", "y"), "dyad"), c("x", "y"))
	expect_identical(as.vector(u(c("x", "x"), "dyad")), c("x", "x.1"))
	expect_identical(attr(u(c("x", "x"), "dyad"), "repeated"), "x")
	# a name that is taken is passed over, names given once are left as they are
	expect_identical(as.vector(u(c("x", "x", "x.1", "w_dyad"), "dyad")), c("x", "x.2", "x.1", "w_dyad"))
	# "x", "x_dyad" and "x.dyad" are one name in a design
	expect_identical(as.vector(u(c("x", "x_dyad", "x.dyad"), "dyad")), c("x", "x.1", "x.2"))
	expect_identical(as.vector(u(c("z", "z_row"), "row")), c("z", "z.1"))
	expect_identical(u(c("z", "z_row"), "col"), c("z", "z_row"))
	# unnamed and missing names are not names
	expect_identical(u(c("", "", NA), "dyad"), c("", "", NA))
	expect_null(u(NULL, "dyad"))
})

test_that("two covariates given one name are fitted as the two covariates they are, on every route", {
	d = cn_data()
	for (route in c("ame_als", "lame_als", "ame", "lame")) {
		ref = cn_quiet(cn_fit(route, d, d$X, d$Z))
		expect_no_message(cn_quiet_but(cn_fit(route, d, d$X, d$Z)))
		# dyadic covariates
		expect_message(fd <- cn_quiet_but(cn_fit(route, d, cn_named(d$X, 3L, c("x", "x")), d$Z)), class = "lame_covariate_names_unique")
		expect_equal(unname(coef(fd)), unname(coef(ref)), tolerance = 1e-8, info = route)
		expect_true(all(c("x_dyad", "x.1_dyad") %in% names(coef(fd))), info = route)
		# node covariates
		expect_message(fn <- cn_quiet_but(cn_fit(route, d, d$X, cn_named(d$Z, 2L, c("z", "z")))), class = "lame_covariate_names_unique")
		expect_equal(unname(coef(fn)), unname(coef(ref)), tolerance = 1e-8, info = route)
		expect_true(all(c("z_row", "z.1_row") %in% names(coef(fn))), info = route)
	}
})

test_that("new data that repeats the names is read as the fit read them", {
	d = cn_data(); Xd = cn_named(d$X, 3L, c("x", "x"))
	off = function(p) { diag(p) = NA; p }
	for (route in c("ame_als", "ame")) {
		f = cn_quiet(cn_fit(route, d, Xd, d$Z))
		ref = cn_quiet(cn_fit(route, d, d$X, d$Z))
		expect_equal(off(predict(f, newdata = Xd)), off(predict(f)), tolerance = 1e-8, info = route)
		expect_equal(unname(off(predict(f))), unname(off(predict(ref))), tolerance = 1e-8, info = route)
		# the covariates in the other order under the fit's own names are placed by name
		Xs = cn_named(d$X[, , 2:1], 3L, c("x.1", "x"))
		expect_equal(off(predict(f, newdata = Xs)), off(predict(f)), tolerance = 1e-8, info = route)
	}
	f = cn_quiet(cn_fit("ame_als", d, Xd, d$Z))
	expect_equal(unname(coef(cn_quiet(ame_als_refit(f, X_new = Xd)))), unname(coef(f)), tolerance = 1e-4)
})

# the refusal of a node table with a column that is not numeric names that column only: the text column of
# the actors' names beside it is no fault, and a date is told what a date needs
test_that("a node table is refused for the column at fault, with the cure for its kind", {
	d = cn_data(); n = nrow(d$y)
	tab = data.frame(id = rownames(d$y), z1 = d$Z[, 1], reg = factor(rep(c("a", "b", "c"), length.out = n)))
	e = tryCatch(ame_als(d$y, Xrow = tab, verbose = FALSE), error = identity)
	expect_s3_class(e, "lame_covariate_type")
	expect_match(conditionMessage(e), "reg \\(factor\\)")
	expect_no_match(conditionMessage(e), "id \\(character\\)")
	expect_match(conditionMessage(e), "indicator columns")
	tab = data.frame(id = rownames(d$y), z1 = d$Z[, 1], day = as.Date("2020-01-01") + seq_len(n))
	e = tryCatch(ame(d$y, Xrow = tab, nscan = 50, burn = 10, verbose = FALSE), error = identity)
	expect_s3_class(e, "lame_covariate_type")
	expect_match(conditionMessage(e), "day \\(Date\\)")
	expect_no_match(conditionMessage(e), "indicator columns")
	expect_match(conditionMessage(e), "as.numeric")
	# the id column alone is the row names, as before
	tab = data.frame(id = rev(rownames(d$y)), z1 = rev(d$Z[, 1]))
	expect_equal(unname(coef(cn_quiet(ame_als(d$y, Xrow = tab, verbose = FALSE)))),
		unname(coef(cn_quiet(ame_als(d$y, Xrow = d$Z[, 1, drop = FALSE], verbose = FALSE)))), tolerance = 1e-8)
})
