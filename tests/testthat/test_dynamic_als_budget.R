skip_on_cran()

library(lame)

# a small directed binary panel with moving rank-one structure
bd_panel = function(n = 10, Tt = 4, seed = 3) {
	set.seed(seed)
	rn = sprintf("a%02d", seq_len(n))
	a = rnorm(n, 0, 0.5)
	u = rnorm(n)
	Y = X = vector("list", Tt)
	for (t in seq_len(Tt)) {
		u = 0.8 * u + rnorm(n, 0, 0.4)
		x = matrix(rnorm(n * n), n)
		y = 1 * (-0.5 + 0.4 * x + outer(a, a, "+") + 0.5 * tcrossprod(u) + matrix(rnorm(n * n), n) > 0)
		diag(y) = NA
		dimnames(y) = dimnames(x) = list(rn, rn)
		Y[[t]] = y
		X[[t]] = array(x, c(n, n, 1), dimnames = list(rn, rn, "x"))
	}
	names(Y) = names(X) = paste0("t", seq_len(Tt))
	list(Y = Y, X = X)
}

test_that("the standard errors of the effects by the selected inverse equal those of the full solve", {
	set.seed(4)
	q = 24L
	Tt = 5L
	m = 2L
	W = matrix(runif(q * q, 0, 0.05), q)
	K = crossprod(W) + diag(q)
	b = runif(q, 0.2, 0.6)
	A = lapply(seq_len(Tt), function(t) K + diag(runif(q, 1, 3)))
	C = lapply(seq_len(Tt), function(t) {
		M = matrix(0, q, q + m)
		M[cbind(seq_len(q), seq_len(q))] = -b
		M[, q + seq_len(m)] = rnorm(q * m, 0, 0.1)
		M
	})
	Hzz = diag(q + m) * 40 + crossprod(matrix(rnorm((q + m)^2, 0, 0.05), q + m))
	fac = lame:::.lde_factor(A, b, C, Hzz, q, q, lapply(seq_len(Tt), function(t) -b))
	# margins of 1, 11 and 12 effects, actors present in some periods only
	marg = c(1L, rep(2L, 11L), rep(3L, 12L))
	P = matrix(runif(q * Tt) > 0.4, q, Tt)
	P[, 1] = TRUE
	wts = P / rowSums(P)
	es = lame:::.lde_effect_sd(list(q = q, Tt = Tt), fac, wts, marg)
	# the full solve: one right-hand side per centred functional
	Cm = diag(q)
	for (g in unique(marg)) {
		k = which(marg == g)
		Cm[k, k] = Cm[k, k] - 1 / length(k)
	}
	nf = q * Tt + 2L * q
	RS = lapply(seq_len(Tt), function(t) {
		M = matrix(0, q, nf)
		M[, (t - 1L) * q + seq_len(q)] = Cm
		M[, q * Tt + seq_len(q)] = t(t(Cm) * wts[, t])
		M
	})
	RZ = matrix(0, q + m, nf)
	RZ[seq_len(q), q * Tt + q + seq_len(q)] = Cm
	w = lame:::.lde_solve_mat(fac, RS, RZ)
	v = colSums(RZ * w$z)
	for (t in seq_len(Tt)) v = v + colSums(RS[[t]] * w$s[[t]])
	v = sqrt(pmax(v, 0))
	expect_equal(es$path, matrix(v[seq_len(q * Tt)], q, Tt), tolerance = 1e-12)
	expect_equal(es$bar, v[q * Tt + seq_len(q)], tolerance = 1e-12)
	expect_equal(es$level, v[q * Tt + q + seq_len(q)], tolerance = 1e-12)
	# an effect alone in its margin is centred to zero
	expect_identical(es$path[1, ], rep(0, Tt))
	expect_identical(es$bar[1], 0)
})

test_that("a fit cut by its pass budget is returned with the warning of an unsettled fit and its record", {
	d = bd_panel()
	w = NULL
	fit = withCallingHandlers(
		suppressMessages(lame(
			d$Y,
			Xdyad = d$X,
			family = "binary",
			method = "als",
			R = 1,
			dynamic_uv = TRUE,
			als_max_iter = 2,
			verbose = FALSE
		)),
		lame_als_unsettled = function(cnd) {
			w <<- cnd
			invokeRestart("muffleWarning")
		}
	)
	expect_s3_class(w, "warning")
	expect_s3_class(fit, "lame_dynamic_als")
	un = fit$eb$unsettled
	expect_identical(un$termination, "pass budget")
	expect_identical(un$budget, 40)
	expect_lte(un$passes, 40L)
	expect_gte(un$inner_fits, 2L)
	msg = gsub("\\s+", " ", conditionMessage(w))
	expect_match(msg, "it spent its pass budget", fixed = TRUE)
	expect_match(msg, "20 times `als_max_iter` passes (40 here)", fixed = TRUE)
	expect_true(all(is.finite(coef(fit))))
	expect_identical(fit$eb$passes$budget, 40)
})

test_that("a settled fit records its passes, and verbose = TRUE prints the stages, a line every 25 passes and the total", {
	d = bd_panel()
	out = capture.output(
		fit <- suppressWarnings(lame(
			d$Y,
			Xdyad = d$X,
			family = "binary",
			method = "als",
			dynamic_ab = TRUE,
			R = 0,
			verbose = TRUE
		)),
		type = "message"
	)
	out = paste(out, collapse = "\n")
	expect_null(fit$eb$unsettled)
	expect_gt(fit$eb$passes$passes, 0L)
	expect_identical(fit$eb$passes$inner_fits, 1L)
	expect_identical(fit$eb$passes$budget, 20000)
	expect_match(out, "Fitting the additive effects and coefficients.", fixed = TRUE)
	expect_match(out, paste0("converged: ", fit$eb$passes$passes, " passes over 1 inner fit"), fixed = TRUE)
	if (fit$eb$passes$passes >= 25L) expect_match(out, "pass 25 of at most 20000 (reweighting, inner fit 1)", fixed = TRUE)
})

test_that("a diverged cell predictor ends the loop at its last accepted iterate with the warning of an unsettled fit", {
	d = bd_panel()
	real = lame:::.lde_eval
	calls = 0L
	diverged = structure(class = c("lame_lde_diverged", "error", "condition"), list(message = "the cell predictors diverged", call = NULL))
	testthat::local_mocked_bindings(
		.lde_eval = function(...) {
			calls <<- calls + 1L
			if (calls == 3L) stop(diverged)
			real(...)
		},
		.package = "lame"
	)
	w = NULL
	fit = withCallingHandlers(
		lame(d$Y, Xdyad = d$X, family = "binary", method = "als", dynamic_ab = TRUE, R = 0, verbose = FALSE),
		lame_als_unsettled = function(cnd) {
			w <<- cnd
			invokeRestart("muffleWarning")
		},
		lame_fast_binary_density = function(cnd) invokeRestart("muffleWarning")
	)
	expect_s3_class(w, "warning")
	expect_identical(fit$eb$unsettled$termination, "diverged predictor")
	expect_match(gsub("\\s+", " ", conditionMessage(w)), "the cell predictors diverged", fixed = TRUE)
	expect_identical(fit$iterations, 2L)
	expect_true(all(is.finite(coef(fit))))
})
