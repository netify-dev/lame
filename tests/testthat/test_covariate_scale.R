.scale_panel = function(sc) {
	set.seed(5101); n = 15; nm = sprintf("a%02d", 1:n)
	X = lapply(1:3, function(t) array(rnorm(n * n) * sc, c(n, n, 1), dimnames = list(nm, nm, "x")))
	Y = lapply(1:3, function(t) {
		y = 1 * (-0.5 + 0.8 * X[[t]][, , 1] / sc + matrix(rnorm(n * n), n) > 0)
		diag(y) = NA; dimnames(y) = list(nm, nm); y
	})
	list(Y = Y, X = X)
}

test_that("MCMC coefficient draws do not depend on covariate units", {
	skip_on_cran()
	fits = lapply(c(1e3, 1e5), function(sc) {
		d = .scale_panel(sc)
		f = suppressMessages(lame(
			d$Y,
			Xdyad = d$X,
			family = "binary",
			R = 1,
			burn = 50,
			nscan = 200,
			odens = 5,
			seed = 7,
			verbose = FALSE,
			plot = FALSE,
			gof = FALSE
		))
		list(slope = f$BETA[, 2] * sc, intercept = f$BETA[, 1])
	})
	expect_equal(fits[[1]]$slope, fits[[2]]$slope, tolerance = 1e-6)
	expect_equal(fits[[1]]$intercept, fits[[2]]$intercept, tolerance = 1e-6)
})

test_that("the fast routes fit a covariate in any unit: the slope is the slope per unit", {
	skip_on_cran()
	one = function(sc, fn) {
		d = .scale_panel(sc)
		f = if (fn == "lame") {
			suppressMessages(lame(d$Y, Xdyad = d$X, family = "binary", method = "als", verbose = FALSE))
		} else suppressMessages(ame_als(d$Y[[1]], Xdyad = d$X[[1]], family = "binary", verbose = FALSE))
		list(coef = coef(f), se = f$eb$se, fitted = unlist(fitted(f)))
	}
	for (fn in c("lame", "ame_als")) {
		base = one(1, fn)
		for (sc in c(1e5, 1e10, 1e-8)) {
			big = one(sc, fn)
			expect_equal(unname(big$coef * c(1, sc)), unname(base$coef), tolerance = 1e-6, label = paste(fn, sc, "coefficients"))
			expect_equal(unname(big$se * c(1, sc)), unname(base$se), tolerance = 1e-5, label = paste(fn, sc, "standard errors"))
			expect_equal(big$fitted, base$fitted, tolerance = 1e-6, label = paste(fn, sc, "fitted probabilities"))
		}
	}
})
