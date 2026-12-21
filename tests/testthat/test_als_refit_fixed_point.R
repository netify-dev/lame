# a converged empirical-Bayes fit is a fixed point of ame_als_refit(): the count noise variance
# stays at the value the fit found, and the iterations reported are the refit's own

test_that("a refit of a converged static fit on its own data stays at its estimates", {
	skip_on_cran()
	set.seed(12)
	n = 30; nm = paste0("a", 1:n)
	x = matrix(rnorm(n * n), n); dimnames(x) = list(nm, nm)
	a = rnorm(n, 0, .6); b = rnorm(n, 0, .6)
	eta = -0.5 + 0.6 * x + outer(a, b, "+")
	Yb = 1 * (eta + matrix(rnorm(n * n), n) > 0); diag(Yb) = NA; dimnames(Yb) = list(nm, nm)
	Yp = matrix(rpois(n * n, exp(eta - 0.5 + rnorm(n * n, 0, .3))), n); diag(Yp) = NA; dimnames(Yp) = list(nm, nm)
	for (fam in c("binary", "poisson")) {
		Y = if (fam == "binary") Yb else Yp
		for (R in c(0, 1)) {
			f = suppressWarnings(suppressMessages(ame_als(Y, Xdyad = x, R = R, family = fam, verbose = FALSE)))
			r = suppressWarnings(suppressMessages(ame_als_refit(f)))
			info = paste(fam, "R =", R)
			expect_lt(max(abs(coef(f) - coef(r))), 1e-4, label = info)
			if (fam == "poisson") expect_identical(r$eb$ve, f$eb$ve, label = info)
			# the refit starts at the variational state, so it runs no more iterations than the fit
			expect_lte(r$eb$variational$iterations, f$eb$variational$iterations, label = info)
			# a second refit does not move it either
			r2 = suppressWarnings(suppressMessages(ame_als_refit(r)))
			expect_lt(max(abs(coef(r) - coef(r2))), 1e-4, label = info)
			# the iterations are the refit's own reweighting steps
			if (fam == "binary") expect_identical(r$iterations, 0L, label = info)
		}
	}
})

test_that("a refit on other data searches the noise variance again", {
	skip_on_cran()
	set.seed(31)
	n = 30; nm = paste0("a", 1:n)
	x = matrix(rnorm(n * n), n); dimnames(x) = list(nm, nm)
	a = rnorm(n, 0, .6); b = rnorm(n, 0, .6)
	eta = -0.5 + 0.6 * x + outer(a, b, "+")
	mk = function(sd_e) {
		Y = matrix(rpois(n * n, exp(eta + rnorm(n * n, 0, sd_e))), n); diag(Y) = NA; dimnames(Y) = list(nm, nm); Y
	}
	f = suppressWarnings(suppressMessages(ame_als(mk(.3), Xdyad = x, R = 0, family = "poisson", verbose = FALSE)))
	r = suppressWarnings(suppressMessages(ame_als_refit(f, Y_new = mk(.9))))
	# noisier data pull ve up
	expect_gt(r$eb$ve, f$eb$ve)
})

test_that("a fit returned unsettled is refit to the same end, with the same warning, not refused", {
	skip_on_cran()
	# four actors, one of whom receives no count: the rank-0 fit is returned at its last iterate (fuzz case 34238)
	Y = matrix(c(NA, 2, 1, 2, 1, NA, 1, 0, 0, 0, NA, 0, 1, 2, 1, NA), 4, 4)
	Xd = array(c(-2.54357006834075, -0.494178494969404, -0.374786491125897, 0.541729355632639, -0.247071429259308,
		1.45412567382692, 1.32056755047197, -1.10576803589259, -0.0988671554982871, 0.089356861567067, -0.89152529438709,
		-1.18196818438813, -0.229967107810401, 1.61364900646504, 1.28999539973513, 0.142624089501463), c(4, 4, 1))
	Xr = matrix(c(-0.77289851620166, 0.813954830076462, -0.878269040978641, 0.36690574570913), 4, 1)
	Xc = matrix(c(-0.081838831242401, -1.17049304200053, 0.169044328284575, -1.89015753227342), 4, 1)
	suppressMessages(expect_warning(
		fit <- ame_als(Y, Xdyad = Xd, Xrow = Xr, Xcol = Xc, R = 2, family = "poisson", seed = 9686, verbose = FALSE),
		class = "lame_als_unsettled"
	))
	expect_false(fit$converged)
	expect_false(is.null(fit$eb$unsettled))
	suppressMessages(expect_warning(v <- ame_als_refit(fit), class = "lame_als_unsettled"))
	expect_false(v$converged)
	expect_false(is.null(v$eb$unsettled))
	expect_true(all(is.finite(coef(v))))
	# the iterate moves on (no finite optimum): the dyadic coefficient stays where it was
	expect_equal(unname(coef(v))[4L], unname(coef(fit))[4L], tolerance = 1e-2)
})

test_that("a static fit refit on new data is the direct fit of that data", {
	skip_on_cran()
	mk = function(seed, family) {
		set.seed(seed); n = 11; u = rnorm(n); x = matrix(rnorm(n * n), n); x = (x + t(x)) / 2
		z = 0.5 * x + 1.2 * outer(u, u) + matrix(rnorm(n * n), n)
		z = (z + t(z)) / 2
		y = if (family == "binary") 1 * (z > 0.5) else z
		diag(y) = NA
		list(Y = y, X = x)
	}
	for (family in c("normal", "binary")) {
		d1 = mk(1, family); d2 = mk(2, family)
		f = suppressMessages(suppressWarnings(ame_als(d1$Y, d1$X, R = 1, symmetric = TRUE, family = family, verbose = FALSE)))
		h = suppressMessages(suppressWarnings(ame_als(d2$Y, d2$X, R = 1, symmetric = TRUE, family = family, verbose = FALSE)))
		r = suppressMessages(suppressWarnings(ame_als_refit(f, d2$Y, d2$X)))
		# the rank the direct fit keeps, and its fixed point (to the refit's tolerance)
		expect_equal(r$R, h$R, info = family)
		expect_equal(unname(coef(r)), unname(coef(h)), tolerance = 0.02, info = family)
		expect_equal(sd(r$UVPM, na.rm = TRUE), sd(h$UVPM, na.rm = TRUE), tolerance = 0.05, info = family)
		# on its own data the refit stays where the fit is
		expect_equal(suppressMessages(ame_als_refit(f))$iterations, 0, info = family)
	}
})
