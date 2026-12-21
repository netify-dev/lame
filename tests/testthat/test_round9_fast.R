# round 9: fast-route fits that did not return or took minutes on tiny or near-separated networks

# the value of `expr`, or an error once `secs` seconds have elapsed: the limit stays set until the call
# ends, so an error the fit itself catches is raised again at its next check and the test fails instead
# of hanging
r9_within = function(expr, secs) {
	setTimeLimit(elapsed = secs, transient = FALSE)
	on.exit(setTimeLimit(elapsed = Inf), add = TRUE)
	expr
}

r9_hang = function() {
	nm = c("a05", "a03", "a01", "a04", "a02")
	# the exact values: the stall depended on the last digits
	Y = list(t2001 = matrix(c(NA, 1, NA, 1, NA, 0, NA, NA, 1, 1, 1, 1, NA, NA, 1, NA, 1, NA, NA, NA, 1, 1, NA, NA, NA),
		5, 5, dimnames = list(nm, nm)))
	X = list(t2001 = array(c(-0.7680656646734938, 1.3318156970907125, -0.13201283139816236, 0.871045813408373,
		0.30881607571685393, -0.8558196154030278, 0.24888016086992354, -2.031742442328488, 0.6808890384142114,
		1.8621808937895978, 0.23413456175424147, 0.9921656153727478, 1.8372816994871999, 2.672858297482898,
		1.141595843000126, -0.258303008580153, 0.23276034982086297, -0.1276392493194445, -0.09122228938026575,
		1.4745899940754237, -0.12444488324252097, -0.1977396533543183, 1.0075635164481447, -0.18802715166447725,
		-1.3221055942852207, 0.8394899563890996, 0.5966402981531476, 2.069147061309558, 0.3976823743809452,
		0.13101162404605246, -0.21586076640934407, -0.11859049821400708, 0.4173921476971871, -0.4746892133689596,
		1.0588387308979303, 0.13333806628765443, 0.594094732335029, -0.8373501607024899, -1.7125797607231368,
		0.6661542851632792, -0.9627778539297271, 0.9082166664566969, 0.23570414163819628, -0.8263294367227886,
		-0.1325207235994497, -0.12087986070957775, -0.03741042942545931, -0.5923150374078171, 0.24492345385056083,
		0.23834872161696055), c(5, 5, 2), dimnames = list(nm, nm, c("x1", "x2"))))
	list(Y = Y, X = X)
}

test_that("a 5-actor binary panel whose dyadic correlation step cycles returns a fit within a minute", {
	skip_on_cran()
	d = r9_hang()
	for (R in 0:2) {
		fit = r9_within(suppressWarnings(suppressMessages(
			lame(d$Y, Xdyad = d$X, R = R, family = "binary", method = "als", seed = 5656, verbose = FALSE))), 60)
		expect_s3_class(fit, "ame_als")
		expect_true(is.logical(fit$converged) && length(fit$converged) == 1L, info = R)
		expect_true(all(is.finite(coef(fit))), info = R)
	}
})

test_that("a cycling correlation step is relaxed at once and the variational refinement converges", {
	skip_on_cran()
	d = r9_hang()
	fit = r9_within(suppressWarnings(suppressMessages(
		lame(d$Y, Xdyad = d$X, R = 1, family = "binary", method = "als", seed = 5656, verbose = FALSE))), 60)
	expect_true(fit$converged)
	expect_true(is.finite(fit$VC[["rho"]]) && abs(fit$VC[["rho"]]) < 1)
})

test_that("a sparse count network without a finite fast fit is refused in time", {
	skip_on_cran()
	nm = sprintf("a%02d", 1:6)
	Y = matrix(c(NA, NA, NA, NA, NA, 1, 0, NA, NA, 0, NA, 0, NA, 0, NA, 0, 0, NA, NA, NA, 0, NA, NA, NA, NA, 0, 0, NA, NA,
		0, 0, 2, NA, 0, NA, NA), 6, 6, dimnames = list(nm, nm))
	X = array(c(0.0554, 1.5439, 1.6733, 2.0328, 0.8632, -0.4634, -1.4302, -0.7076, -0.2767, 0.9389, 0.1982, 0.7482, 1.3248,
		0.9125, 1.2781, 0.1695, -0.1468, 1.6144, -1.2298, 0.1424, 1.5277, 0.2125, 0.0037, 2.5409, -0.2919, 0.2067, 0.9265,
		0.1639, -1.5501, -0.568, -0.7258, -1.8019, -1.0012, -1.0426, 0.9945, -0.2558), c(6, 6, 1), dimnames = list(nm, nm, "x1"))
	# 13 observed cells of 6 actors, two of them positive: the effect variances have no finite estimate. the
	# last iterate was returned (intercept -50, effect variances 532 and 2112, fitted posterior means from 10
	# to Inf against a data mean of 0.21, simulated counts up to 86456); the fit is refused in words
	fit = r9_within(tryCatch(suppressWarnings(suppressMessages(
		ame_als(Y, Xdyad = X, R = 0, family = "poisson", seed = 3938, verbose = FALSE))), error = function(e) e), 60)
	expect_s3_class(fit, "lame_als_convergence")
	expect_match(conditionMessage(fit), "do not determine a finite fast fit")
})

r9_slow = function() {
	# a 15-actor undirected count panel of four periods (one dyadic, one actor covariate); covariates at one decimal
	nm = c("a08", "a01", "a11", "a14", "a03", "a15", "a13", "a12", "a09", "a05", "a10", "a02", "a07", "a04", "a06")
	y = c(0, 1, 2, 2, 2, 1, 1, 0, 2, 2, 3, 2, 3, 3, 1, 0, 1, 2, 0, 0, 0, 0, 3, 2, 1, 0, 1, 2, 0, 0, 0, 1, 0, 1, 0, 0, 1,
		1, 2, 1, 0, 3, 1, 2, 1, 4, 0, 1, 1, 1, 1, 2, 2, 1, 0, 3, 6, 1, 1, 1, 1, 1, 2, 0, 2, 2, 6, 5, 1, 0, 2, 2, 0, 1,
		1, 0, 2, 3, 3, 3, 6, 2, 1, 3, 1, 1, 0, 4, 1, 2, 7, 3, 1, 2, 4, 1, 5, 0, 2, 1, 0, 0, 0, 0, 4, 2, 1, 1, 1, 2, 1,
		2, 1, 1, 1, 1, 1, 3, 2, 0, 0, 0, 1, 0, 3, 2, 2, 3, 3, 1, 0, 2, 0, 2, 1, 4, 0, 0, 1, 0, 0, 1, 0, 5, 1, 1, 6, 0,
		1, 1, 1, 1, 1, 1, 0, 1, 0, 1, 0, 3, 0, 2, 1, 1, 0, 1, 2, 4, 0, 1, 1, 2, 2, 2, 0, 1, 2, 3, 4, 0, 2, 1, 2, 1, 2,
		8, 3, 2, 4, 1, 2, 2, 3, 3, 5, 3, 1, 2, 2, 1, 1, 7, 0, 2, 0, 1, 3, 0, 3, 4, 5, 4, 1, 0, 0, 1, 1, 1, 1, 0, 4, 1,
		3, 1, 0, 0, 2, 0, 1, 0, 0, 2, 2, 1, 1, 0, 1, 1, 0, 1, 2, 1, 0, 2, 0, 1, 5, 3, 0, 4, 4, 1, 1, 2, 3, 2, 2, 2, 0,
		2, 1, 0, 0, 0, 1, 1, 2, 3, 0, 1, 1, 1, 0, 0, 0, 2, 4, 4, 0, 2, 0, 3, 2, 5, 2, 1, 1, 1, 2, 3, 3, 4, 0, 4, 1, 2,
		0, 1, 1, 1, 3, 3, 1, 2, 3, 2, 4, 0, 2, 1, 8, 2, 0, 0, 4, 4, 3, 5, 3, 3, 2, 0, 1, 0, 0, 5, 1, 4, 2, 1, 3, 0, 0,
		0, 1, 0, 5, 1, 0, 2, 1, 0, 0, 0, 0, 1, 4, 0, 3, 0, 0, 3, 1, 7, 2, 2, 0, 1, 1, 1, 0, 1, 3, 2, 0, 2, 0, 2, 0, 1,
		2, 5, 1, 1, 1, 2, 0, 0, 1, 1, 0, 3, 3, 3, 0, 3, 1, 3, 0, 0, 2, 2, 3, 4, 3, 5, 3, 2, 9, 0, 4, 2, 2, 2, 0, 2, 1,
		0, 1, 2, 0, 5, 0, 1, 0, 1, 3, 1, 0, 2)
	x = c(-0.5, -1.7, 0.1, -0.2, -0.6, -0.7, -1.5, -1.9, 1.2, 1.1, -0.2, 0.3, 0.3, -0.2, -0.5, -1.1, -0.8, 1.0, -0.2,
		-1.6, -3.0, -0.8, 0.3, 0.7, 0.6, -1.2, 0.2, -0.2, -1.6, -0.7, 0.1, -0.1, 1.1, 0.3, -0.7, 0.0, -1.7, -0.3, 1.7,
		-1.7, -1.6, 0.6, 0.9, 0.4, 0.1, 0.8, 0.2, -0.3, -0.6, -1.0, 0.2, 0.6, 2.1, 1.2, -2.6, 1.3, 0.8, -1.0, 0.5, 1.4,
		1.8, 0.3, 0.0, -0.4, -0.3, 0.4, 0.7, 2.5, -0.5, -1.1, 0.0, 2.1, -1.8, -0.4, -0.9, 0.2, 0.1, 0.2, 1.0, 0.8, 1.3,
		0.6, -0.9, 0.4, -1.0, 0.2, -1.8, -1.0, 0.3, 1.8, 0.4, -0.7, 0.1, -0.7, 0.3, 0.7, -1.0, 0.0, 0.3, -0.7, 0.5,
		-0.9, -1.6, -0.1, -1.7, -0.2, 1.6, -1.2, 0.9, 0.1, 2.2, 1.9, -1.2, 0.7, -0.6, -0.1, -1.7, -1.1, -1.2, 0.7, 1.1,
		-1.7, -2.2, -0.6, 1.2, -0.3, -1.0, 0.3, -0.3, -0.8, -1.0, -0.7, 0.9, 2.0, 0.9, 0.7, -0.9, 0.0, 0.8, 0.5, 0.0,
		0.6, -1.0, -0.3, -0.6, -1.3, 1.0, 0.4, -0.6, -1.8, 0.2, -0.7, 0.5, 0.6, -1.7, -0.8, -3.4, 1.4, -1.3, 0.5, -2.2,
		-1.8, -0.5, -0.3, 1.1, 0.3, 0.3, 1.0, 0.9, -1.0, 1.1, -1.0, 0.5, 0.7, -1.1, 0.8, 0.2, -0.5, 0.6, 0.2, -1.0,
		-0.6, 0.0, -1.2, 0.4, 1.1, 0.9, -0.2, 1.1, -0.9, 0.1, -0.3, 1.3, -0.3, -0.4, 0.1, -1.1, 2.1, -0.1, -0.4, 1.3,
		2.2, 1.5, -0.9, -1.2, -1.2, 0.1, -0.8, 0.6, 0.4, 1.7, 0.5, -1.8, 0.2, -2.1, 1.0, -1.1, 1.5, 0.5, -0.6, 0.2,
		-0.5, 0.3, -3.3, 0.5, 0.4, 0.7, -0.6, 0.4, -0.5, -0.7, 0.3, 1.0, -0.2, 2.0, -2.4, -1.1, -0.5, 0.6, -0.6, -0.5,
		-0.8, -0.4, 2.0, 0.0, 0.9, 1.7, 0.2, -0.8, 1.1, 1.8, -0.5, -1.3, -0.3, -0.5, -0.4, 0.3, 0.1, -1.2, 0.6, -0.8,
		1.7, 0.9, 0.0, -0.6, -0.4, -0.6, 1.5, 0.4, 0.7, 0.0, -0.9, -0.2, -1.8, 0.4, 0.4, 0.7, 0.1, -0.4, 1.7, -1.7,
		0.1, 0.5, 0.6, 0.7, 0.3, -1.4, 0.0, -1.5, -0.5, -1.3, 0.3, -0.5, 0.0, -0.4, -0.2, -2.0, -0.8, 0.3, -0.1, -0.7,
		0.5, -0.2, 0.5, 0.9, 0.3, -0.6, -0.7, 0.0, 1.5, 1.5, 1.1, 0.2, -0.6, -0.8, 0.5, -0.3, 0.9, 0.3, -0.2, -0.4,
		-1.5, 0.3, -1.9, 0.3, 0.3, -0.8, -0.2, -0.4, -0.7, 1.3, 0.3, -1.4, -1.3, 1.6, 0.8, 0.7, -0.6, 0.0, 1.2, 0.4,
		-1.5, -0.6, -1.1, -0.2, 1.0, 0.6, 0.2, 0.7, 0.0, -1.3, -0.5, -0.7, 1.4, 0.6, 0.6, -1.7, 0.9, -1.5, -1.3, 0.7,
		-1.2, 0.0, -1.3, -0.6, 0.4, 0.8, 1.6, -0.6, 1.2, -1.4, 0.7, -0.7, -0.4, -1.8, 1.0, -0.5, 0.0, 0.7, 0.1, 0.8,
		-0.5, -0.4, 1.3, -0.2, 1.9, -0.4, -0.7, 0.7, -0.4, 0.1, 0.4, -0.2, 0.8, 0.8, -0.5, 0.9, 0.4, -0.2, -0.3, 1.1,
		1.3, -0.1, 0.3, -0.7, -0.3, -0.9, -0.8, -0.1, -1.6, -1.6, 0.3, 0.4, -0.8, -0.3, -1.7, 0.8, -0.4, 0.1, -1.2)
	r = c(1.0, 0.8, 1.5, -0.2, -0.7, 0.4, -1.5, -1.6, -1.0, 1.4, 0.2, 0.3, -0.8, -0.1, 0.9, 1.1, 0.8, 1.4, -0.2, -0.7,
		0.4, -1.3, -1.6, -1.1, 1.3, 0.2, 0.4, -0.7, 0.1, 0.8, 0.9, 0.8, 1.5, -0.4, -0.8, 0.3, -1.6, -1.5, -1.0, 1.3,
		0.2, 0.3, -0.8, -0.2, 0.7, 1.0, 0.8, 1.5, -0.2, -0.8, 0.4, -1.6, -1.7, -0.9, 1.3, 0.3, 0.4, -0.8, -0.1, 0.8)
	tm = paste0("t", 2001:2004); k = 105L
	sym = function(v, d0) { m = matrix(0, 15, 15, dimnames = list(nm, nm)); m[upper.tri(m)] = v; m = m + t(m); diag(m) = d0; m }
	Y = setNames(lapply(1:4, function(t) sym(y[(t - 1) * k + 1:k], NA)), tm)
	Xd = setNames(lapply(1:4, function(t) array(sym(x[(t - 1) * k + 1:k], 0), c(15, 15, 1), list(nm, nm, "x1"))), tm)
	Xr = setNames(lapply(1:4, function(t) matrix(r[(t - 1) * 15 + 1:15], 15, 1, dimnames = list(nm, "r1"))), tm)
	list(Y = Y, Xd = Xd, Xr = Xr)
}

test_that("a count panel whose full steps circle the fixed point converges at the rank asked for, in seconds", {
	skip_on_cran()
	d = r9_slow()
	fit = r9_within(suppressWarnings(suppressMessages(
		lame(d$Y, Xdyad = d$Xd, Xrow = d$Xr, R = 2, family = "poisson", symmetric = TRUE, method = "als", seed = 6552,
			verbose = FALSE))), 30)
	expect_true(fit$converged)
	expect_true(all(is.finite(coef(fit))))
	# the refinement at rank 2 went .ae_mf_stall_halve iterations without a new low of its residual, took half
	# steps from there and settled (it had ended "stalled", and the fit was the fit of rank 1)
	expect_identical(fit$R, 2L)
	expect_null(fit$eb$unsettled)
	expect_length(fit$eb$retirement$steps, 0L)
	v = fit$eb$variational
	expect_identical(v$termination, "converged")
	expect_gt(v$iterations, lame:::.ae_mf_stall_halve)
	expect_lt(v$iterations, lame:::.ae_mf_stall_halve + lame:::.ae_mf_stall)
})
