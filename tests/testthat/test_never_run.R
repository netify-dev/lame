skip_on_cran()

library(lame)

# internal functions no other test reaches, each run on an input it takes and checked against a known result

nr_panel = function(n = 10, Tt = 3, seed = 7, reverse = TRUE) {
	set.seed(seed)
	nm = sprintf("a%02d", seq_len(n))
	if (reverse) nm = rev(nm)
	lapply(seq_len(Tt), function(t) {
		y = matrix(rnorm(n * n), n, n, dimnames = list(nm, nm))
		diag(y) = NA
		y
	})
}

test_that("dynamic_beta = character(0) on the fast route is the static fit, actors sorted", {
	Y = nr_panel()
	quiet = function(expr) suppressWarnings(suppressMessages(expr))
	f0 = quiet(lame(Y, family = "normal", method = "als", R = 1, verbose = FALSE))
	f1 = quiet(lame(Y, family = "normal", method = "als", R = 1, dynamic_beta = character(0), verbose = FALSE))
	expect_identical(class(f1), class(f0))
	expect_equal(f1$coefficients, f0$coefficients, tolerance = 1e-8)
	expect_equal(unname(f1$a), unname(f0$a), tolerance = 1e-8)
	expect_identical(names(f1$a), sort(sprintf("a%02d", 1:10)))
})

test_that("the pilot pass asks every informative parameter for its draws at the full length", {
	gate = data.frame(ess = c(50, NA, 80), ess_needed = c(100, 100, Inf))
	local_mocked_bindings(.lame_gate_table = function(fits) gate)
	# only row 1 has both numbers finite: 50 draws scaled by 2 reach the 100 it needs
	expect_true(lame:::.lame_pilot_pass(list(), 2))
	expect_false(lame:::.lame_pilot_pass(list(), 1.9))
	gate = data.frame(ess = c(NA, 10), ess_needed = c(100, NA))
	expect_false(lame:::.lame_pilot_pass(list(), 100))
})

test_that("a lean pilot round of a dynamic binary fit is judged at the scale of the full schedule", {
	set.seed(3)
	n = 12; Tt = 3; nm = sprintf("a%02d", seq_len(n))
	u = rnorm(n)
	Y = lapply(seq_len(Tt), function(t) {
		y = 1 * (outer(u, u) + matrix(rnorm(n * n), n) > 0)
		diag(y) = NA
		dimnames(y) = list(nm, nm)
		y
	})
	real = lame:::.lame_pilot_pass
	scales = numeric(0)
	local_mocked_bindings(.lame_pilot_pass = function(fits, scale) {
		scales <<- c(scales, scale)
		out = real(fits, scale)
		expect_true(is.logical(out) && length(out) == 1L && !is.na(out))
		out
	})
	fit = suppressWarnings(suppressMessages(lame(
		Y, family = "binary", R = 1, dynamic_uv = TRUE, chains = 2, nscan = 240, burn = 20, odens = 1,
		verbose = FALSE, gof = FALSE, plot = FALSE
	)))
	expect_s3_class(fit, "lame")
	# the pilot runs max(60, 240 / 4) = 60 of the 240 draws
	expect_identical(scales, 4)
})

test_that("a binary dynamic fit kept with its withheld intercept says so in print()", {
	set.seed(31)
	n = 28; Tt = 4; nm = sprintf("a%02d", seq_len(n))
	U = matrix(rnorm(n, 0, 1.1), n, 1); V = matrix(rnorm(n, 0, 1.1), n, 1)
	al = rnorm(n, 0, 0.5); be = rnorm(n, 0, 0.5)
	Y = X = vector("list", Tt)
	for (t in seq_len(Tt)) {
		al = al + rnorm(n, 0, 0.1); be = be + rnorm(n, 0, 0.1)
		x = matrix(rnorm(n * n), n, n)
		y = 1 * (0.3 + outer(al, be, "+") + 0.6 * x + U %*% t(V) + matrix(rnorm(n * n), n, n) > 0)
		diag(y) = NA
		dimnames(y) = list(nm, nm)
		Y[[t]] = y
		X[[t]] = array(x, c(n, n, 1), dimnames = list(nm, nm, "x"))
	}
	withr::local_options(lame.eb_intercept_path_off = TRUE)
	fit = suppressWarnings(suppressMessages(lame(
		Y, Xdyad = X, family = "binary", method = "als", R = 1, dynamic_beta = "dyad", verbose = FALSE
	)))
	iw = fit$eb$intercept_withheld
	expect_true(is.list(iw))
	txt = paste(capture.output(print(fit)), collapse = " ")
	expect_match(txt, "The intercept is withheld", fixed = TRUE)
	expect_match(txt, paste0("at ", signif(iw$per_loading, 2), " units of signal per loading (the threshold is 1.5)"), fixed = TRUE)
})

test_that("the R products of the period recursion give the compiled kernels' numbers", {
	set.seed(5)
	a = matrix(rnorm(12), 4, 3); b = matrix(rnorm(6), 3, 2)
	named = a; dimnames(named) = list(letters[1:4], LETTERS[1:3])
	# a plain matrix runs the compiled product, a named one R's own
	expect_equal(lame:::.lde_mm(a, b, 1L), a %*% b, tolerance = 1e-12)
	expect_identical(lame:::.lde_mm(named, b, 1L), named %*% b)
	expect_equal(lame:::.lde_cp1(a, 1L), crossprod(a), tolerance = 1e-12)
	expect_identical(lame:::.lde_cp1(named, 1L), crossprod(named))
	r = chol(crossprod(a) + diag(3)); x = matrix(rnorm(6), 3, 2)
	expect_equal(lame:::.lde_bs_t(r, x, 1L), backsolve(r, x, transpose = TRUE), tolerance = 1e-12)
	x_na = x; x_na[1, 1] = NA
	expect_identical(lame:::.lde_bs_t(r, x_na, 1L), backsolve(r, x_na, transpose = TRUE))
	# the recursions with the compiled kernel switched off give its numbers
	spd = function(k) { m = matrix(rnorm(k * k), k); crossprod(m) + diag(k) }
	Si = lapply(1:4, function(t) solve(spd(3)))
	C = lapply(1:4, function(t) matrix(rnorm(6), 3, 2))
	xx = lame:::.lde_xx_solve(Si, C, 0.6)
	om = lame:::.lde_omega(list(Si = Si, Tt = 4L, b = 0.6), lag = TRUE)
	local_mocked_bindings(lde_xx_solve_cpp = function(...) NULL, lde_omega_cpp = function(...) NULL)
	expect_equal(lame:::.lde_xx_solve(Si, C, 0.6), xx, tolerance = 1e-10)
	expect_equal(lame:::.lde_omega(list(Si = Si, Tt = 4L, b = 0.6), lag = TRUE), om, tolerance = 1e-10)
})

test_that("a state moved along its tails holds the scalars it was given", {
	ctx = list(fmode = "fac")
	st = list(hyp = list(ve = 2, fac = list(kind = "joint", Suv = matrix(c(1, 0.3, 0.3, 2), 2))))
	v = c(log(3), log(4), log(0.5))
	st1 = lame:::.lde_tail_put(ctx, st, v)
	expect_equal(lame:::.lde_tail_scalars(ctx, st1), v, tolerance = 1e-12)
	# the correlation of the joint prior is kept and its precision is the inverse
	expect_equal(cov2cor(st1$hyp$fac$Suv), cov2cor(st$hyp$fac$Suv), tolerance = 1e-12)
	expect_equal(st1$hyp$fac$Lam %*% st1$hyp$fac$Suv, diag(2), tolerance = 1e-10)
	st_d = list(hyp = list(ve = 1, fac = list(kind = "diag", su = c(1, 2), sv = 3)))
	v_d = log(c(0.7, 1.5, 2.5, 0.2))
	st2 = lame:::.lde_tail_put(ctx, st_d, v_d)
	expect_equal(st2$hyp$fac$su, exp(v_d[2:3])); expect_equal(st2$hyp$fac$sv, exp(v_d[4]))
	expect_equal(lame:::.lde_tail_scalars(ctx, st2), v_d, tolerance = 1e-12)
	# a prior the scalars make invalid is no state
	expect_null(lame:::.lde_tail_put(ctx, st, c(0, Inf, 0)))
})

test_that("procrustes_align() on positions alone undoes a rotation between periods", {
	set.seed(9)
	U1 = matrix(rnorm(20), 10, 2)
	rot = function(th) matrix(c(cos(th), sin(th), -sin(th), cos(th)), 2)
	U = array(0, c(10, 2, 3))
	U[, , 1] = U1; U[, , 2] = U1 %*% rot(0.8); U[, , 3] = U1 %*% rot(-1.9)
	al = procrustes_align(U = U)
	expect_null(al[["V"]])
	for (t in 2:3) expect_equal(al$U[, , t], U1, tolerance = 1e-10)
	# distances within a period are kept
	expect_equal(as.vector(dist(al$U[, , 3])), as.vector(dist(U[, , 3])), tolerance = 1e-10)
})

test_that("a start for the moving effects is used as given or refused, never replaced", {
	set.seed(2)
	n = 8; nm = sprintf("a%02d", seq_len(n))
	Y = lapply(1:3, function(t) {
		y = matrix(rbinom(n * n, 1, 0.4), n, dimnames = list(nm, nm))
		diag(y) = NA
		y
	})
	run = function(a) suppressWarnings(suppressMessages(lame(
		Y, family = "binary", R = 0, dynamic_ab = TRUE, nscan = 20, burn = 5, odens = 1, chains = 1,
		start_vals = list(a = a), verbose = FALSE, gof = FALSE, plot = FALSE
	)))
	expect_error(run(rnorm(3)), class = "lame_start_vals_shape")
	expect_error(run(matrix(0, n, 2)), class = "lame_start_vals_shape")
	# one value per actor, as a vector or a one-column matrix, starts the same chain
	expect_identical(run(matrix(seq_len(n) / 10, n, 1))$BETA, run(seq_len(n) / 10)$BETA)
})
