# default prior of the innovation variance of dynamic latent positions: an inverse gamma on the stationary
# variance of a coordinate path (?lame, prior$uv_var_shape and prior$uv_var_scale; R/uv_var_prior.R)

uvp_default = lame:::.lame_uv_var_prior_resolve(list(), 1)
uvp_grid = seq(-0.9895, 0.9895, by = 0.001)

# the posterior of |rho| given known paths x (m x TT) with the variance integrated out in closed form,
# under rho ~ N(0.7, 0.3) and an inverse gamma (a, b) on the stationary variance or on sigma^2
uvp_posterior = function(x, a, b, stationary = TRUE, grid = uvp_grid) {
	TT = ncol(x)
	sxy = sum(x[, -1] * x[, -TT])
	syy = sum(x[, -TT]^2)
	stt = sum(x[, -1]^2)
	s1 = sum(x[, 1]^2)
	n1 = nrow(x)
	ntr = nrow(x) * (TT - 1)
	om = 1 - grid^2
	ss = stt - 2 * grid * sxy + grid^2 * syy
	lp = if (stationary) {
		-(ntr / 2) * log(om) - ((n1 + ntr) / 2 + a) * log((s1 + ss / om + 2 * b) / 2)
	} else {
		-(ntr / 2 + a) * log(om) - ((n1 + ntr) / 2 + a) * log((s1 + (ss + 2 * b) / om) / 2)
	}
	lp = lp + dnorm(grid, 0.7, 0.3, log = TRUE)
	w = exp(lp - max(lp))
	w_fold = w[grid > 0] + rev(w[grid < 0])
	w_fold / sum(w_fold)
}

uvp_calibration = function(rho, w0, m, TT, reps, ...) {
	a = uvp_grid[uvp_grid > 0]
	prior_args = list(...)
	replicate(reps, {
		x = matrix(0, m, TT)
		x[, 1] = rnorm(m, 0, sqrt(w0))
		for (t in 2:TT) x[, t] = rho * x[, t - 1] + sqrt(w0 * (1 - rho^2)) * rnorm(m)
		w = do.call(uvp_posterior, c(list(x), prior_args))
		cw = cumsum(w)
		mu = sum(w * a)
		s = sqrt(sum(w * (a - mu)^2))
		c(cover = a[which(cw >= 0.05)[1]] <= rho && rho <= a[which(cw >= 0.95)[1]], z = (mu - rho) / s)
	})
}

test_that("the default variance prior keeps the persistence calibrated on the latent scale", {
	skip_on_cran()
	# 40 coordinate paths over four periods with the stationary variance of the calibration study's
	# binary and poisson panels; the former inverse gamma on sigma^2 pulls a true 0.9 down
	set.seed(2027)
	for (rho in c(0.3, 0.6, 0.9)) {
		res = uvp_calibration(
			rho,
			w0 = 0.36,
			m = 40,
			TT = 4,
			reps = 300,
			a = uvp_default$uv_var_shape,
			b = uvp_default$uv_var_scale
		)
		# Monte Carlo sd of the coverage is 0.017 at 300 panels
		expect_gt(mean(res["cover", ]), 0.85)
		expect_lt(mean(res["cover", ]), 0.96)
		expect_lt(abs(mean(res["z", ])), 0.5)
	}
	former = uvp_calibration(0.9, w0 = 0.36, m = 40, TT = 4, reps = 300, a = 2, b = 1, stationary = FALSE)
	expect_lt(mean(former["z", ]), -0.6)
})

test_that("the variance prior resolves to its stationary or its innovation form", {
	pr = lame:::.lame_uv_var_prior_resolve(list(), 0.5)
	expect_identical(pr$uv_var_scale, 0.25)
	expect_true(lame:::.lame_uv_var_stationary(lame:::.lame_uv_var_prior_resolve(list(), 1)))
	expect_false(lame:::.lame_uv_var_stationary(
		lame:::.lame_uv_var_prior_resolve(list(sigma_uv_shape = 2), 1)
	))
	expect_true(lame:::.lame_uv_var_stationary(pr))
	expect_null(pr$sigma_uv_shape)
	expect_null(pr$sigma_uv_scale)
	expect_identical(lame:::.lame_uv_ig_shape(pr), pr$uv_var_shape)
	innovation = lame:::.lame_uv_var_prior_resolve(list(sigma_uv_scale = 3), 0.5)
	expect_false(lame:::.lame_uv_var_stationary(innovation))
	expect_identical(innovation$sigma_uv_shape, 2)
	expect_null(innovation$uv_var_shape)
	expect_error(
		lame:::.lame_uv_var_prior_resolve(list(sigma_uv_shape = 2, uv_var_scale = 1), 1),
		class = "lame_uv_var_prior"
	)
	expect_error(lame:::.lame_uv_var_prior_resolve(list(uv_var_shape = -1), 1), class = "lame_uv_var_prior")
	expect_error(lame:::.lame_uv_var_prior_resolve(list(uv_var_scale = NA_real_), 1), class = "lame_uv_var_prior")
})

skip_on_cran()

# a directed panel with persistent positions
uvp_panel = function(family = "normal", n = 8, TT = 4, rho = 0.8, seed = 41) {
	set.seed(seed)
	U = V = array(0, c(n, 2, TT))
	U[, , 1] = rnorm(2 * n)
	V[, , 1] = rnorm(2 * n)
	for (t in 2:TT) {
		U[, , t] = rho * U[, , t - 1] + sqrt(1 - rho^2) * rnorm(2 * n)
		V[, , t] = rho * V[, , t - 1] + sqrt(1 - rho^2) * rnorm(2 * n)
	}
	nm = sprintf("a%02d", 1:n)
	Y = array(0, c(n, n, TT), dimnames = list(nm, nm, paste0("t", 1:TT)))
	for (t in 1:TT) {
		eta = U[, , t] %*% t(V[, , t]) + matrix(rnorm(n * n, 0, 0.5), n, n)
		Y[, , t] = switch(family, normal = eta, binary = 1 * (eta > 0), poisson = rpois(n * n, exp(0.3 * eta)))
		diag(Y[, , t]) = NA
	}
	Y
}

uvp_fit = function(args) suppressWarnings(suppressMessages(do.call(lame, args)))

uvp_args = function(Y, family = "normal", ...) {
	modifyList(
		list(
			Y = Y,
			R = 1,
			family = family,
			dynamic_uv = TRUE,
			burn = 0,
			nscan = 8,
			odens = 1,
			seed = 116,
			gof = FALSE,
			plot = FALSE,
			verbose = FALSE
		),
		list(...)
	)
}

test_that("every dynamic_uv route resolves the stationary-variance prior and keeps explicit settings", {
	Y = uvp_panel()
	Yb = Y[, 1:6, ]
	dimnames(Yb)[[2]] = paste0("c", 1:6)
	fits = list(
		normal = uvp_fit(uvp_args(Y)),
		binary = uvp_fit(uvp_args(uvp_panel("binary"), "binary")),
		poisson = uvp_fit(uvp_args(uvp_panel("poisson"), "poisson")),
		snap = uvp_fit(uvp_args(Y, dynamic_uv_kind = "snap")),
		symmetric = uvp_fit(uvp_args(
			array(apply(Y, 3, function(y) (y + t(y)) / 2), dim(Y), dimnames(Y)),
			symmetric = TRUE
		)),
		bipartite = uvp_fit(uvp_args(Yb, mode = "bipartite")),
		bipartite_binary = uvp_fit(uvp_args(1 * (Yb > 0), "binary", mode = "bipartite"))
	)
	for (nm in names(fits)) {
		pr = fits[[nm]]$prior
		expect_identical(pr$uv_var_shape, uvp_default$uv_var_shape, info = nm)
		expect_true(is.numeric(pr$uv_var_scale) && pr$uv_var_scale > 0, info = nm)
		expect_null(pr$sigma_uv_shape, info = nm)
		expect_null(pr$sigma_uv_scale, info = nm)
		expect_identical(fits[[nm]]$refit_options$prior, list(), info = nm)
	}
	# the scale is half the unit of the positions: the factor scale of a directed normal panel, one otherwise
	expect_equal(fits$normal$prior$uv_var_scale, 0.5 * lame:::.lame_sigma_uv_scale_default(Y, "normal"))
	expect_identical(fits$binary$prior$uv_var_scale, 0.5)
	expect_identical(fits$bipartite$prior$uv_var_scale, 0.5)
	# the "t" kind takes the stationary prior too, and keeps the innovation prior when it is set
	tk = uvp_fit(uvp_args(Y, dynamic_uv_kind = "t"))
	expect_identical(tk$prior$uv_var_shape, uvp_default$uv_var_shape)
	expect_equal(tk$prior$uv_var_scale, 0.5 * lame:::.lame_sigma_uv_scale_default(Y, "normal"))
	expect_null(tk$prior$sigma_uv_shape)
	expect_null(tk$prior$sigma_uv_scale)
	tk_innovation = uvp_fit(uvp_args(Y, dynamic_uv_kind = "t", prior = list(sigma_uv_shape = 2)))
	expect_identical(tk_innovation$prior$sigma_uv_shape, 2)
	expect_equal(tk_innovation$prior$sigma_uv_scale, 2 * tk$prior$uv_var_scale)
	expect_null(tk_innovation$prior$uv_var_shape)
	# an explicit innovation prior is used as given, with the other entry at its former default
	inn = uvp_fit(uvp_args(Y, prior = list(sigma_uv_shape = 3)))
	expect_identical(inn$prior$sigma_uv_shape, 3)
	expect_equal(inn$prior$sigma_uv_scale, lame:::.lame_sigma_uv_scale_default(Y, "normal"))
	expect_null(inn$prior$uv_var_shape)
	sta = uvp_fit(uvp_args(Y, prior = list(uv_var_scale = 2)))
	expect_identical(sta$prior$uv_var_scale, 2)
	expect_identical(sta$prior$uv_var_shape, uvp_default$uv_var_shape)
	expect_error(
		uvp_fit(uvp_args(Y, prior = list(sigma_uv_scale = 1, uv_var_scale = 1))),
		class = "lame_uv_var_prior"
	)
})

test_that("the default fit is the fit that states the default variance prior", {
	for (family in c("normal", "binary")) {
		Y = uvp_panel(family, n = 10, TT = 4)
		implicit = uvp_fit(uvp_args(Y, family, burn = 50, nscan = 100, R = 2))
		stated = uvp_fit(uvp_args(
			Y,
			family,
			burn = 50,
			nscan = 100,
			R = 2,
			prior = implicit$prior[c("uv_var_shape", "uv_var_scale")]
		))
		for (nm in c("BETA", "VC", "rho_uv", "sigma_uv", "UVPM", "U_draws", "EZ")) {
			expect_identical(implicit[[nm]], stated[[nm]], info = paste(family, nm))
		}
	}
})

test_that("checkpoints keep the variance prior they were written with", {
	Y = uvp_panel(n = 8, TT = 4)
	for (pr in list(list(), list(sigma_uv_shape = 2, sigma_uv_scale = 1))) {
		ck = tempfile(fileext = ".rds")
		withr::defer(unlink(ck))
		original = uvp_fit(uvp_args(
			Y,
			prior = pr,
			checkpoint_path = ck,
			max_seconds = 1e-12
		))
		resumed = suppressMessages(lame_resume(ck, nscan_more = 8))
		expect_identical(resumed$prior, original$prior)
		expect_identical(
			lame:::.lame_uv_var_stationary(resumed$prior),
			!length(pr)
		)
	}
})
