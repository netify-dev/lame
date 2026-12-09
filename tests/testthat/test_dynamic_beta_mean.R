# long-run means of ar1 coefficient paths: recovery, forecast reversion, reports, ALS counterpart
skip_on_cran()

# fits

# a directed panel whose dyadic slope moves around 0.8 and whose second slope is constant at 0.5
mean_panel = function(seed, n = 15, nt = 6, family = "normal", rho = 0.7, sd = 0.2) {
	set.seed(seed)
	d = numeric(nt)
	d[1] = rnorm(1, 0, sd / sqrt(1 - rho^2))
	for (t in 2:nt) d[t] = rho * d[t - 1] + rnorm(1, 0, sd)
	slope = 0.8 + d
	a = rnorm(n, 0, 0.3)
	rn = sprintf("a%02d", seq_len(n))
	Y = X = vector("list", nt)
	for (t in seq_len(nt)) {
		x1 = matrix(rnorm(n * n), n, n)
		x2 = matrix(rnorm(n * n), n, n)
		eta = 0.2 + slope[t] * x1 + 0.5 * x2 + outer(a, a, "+")
		y = if (family == "binary") 1 * (eta + rnorm(n * n) > 0) else eta + matrix(rnorm(n * n), n, n)
		diag(y) = NA
		dimnames(y) = list(rn, rn)
		Y[[t]] = y
		X[[t]] = array(c(x1, x2), c(n, n, 2), dimnames = list(rn, rn, c("x1", "x2")))
	}
	names(Y) = names(X) = paste0("t", seq_len(nt))
	list(Y = Y, X = X, slope = slope)
}

mean_fit = function(d, nt = 4, ...) {
	suppressWarnings(suppressMessages(lame(
		d$Y[seq_len(nt)],
		Xdyad = d$X[seq_len(nt)],
		R = 0,
		dynamic_beta = "dyad",
		burn = 200,
		nscan = 1200,
		odens = 5,
		chains = 1,
		verbose = FALSE,
		...
	)))
}

test_that("a slope path is recovered around its long-run mean, which is reported and monitored", {
	d = mean_panel(71)
	fit = mean_fit(d, family = "normal")
	expect_true(is.matrix(fit$MU_BETA))
	expect_identical(colnames(fit$MU_BETA), c("x1_dyad", "x2_dyad"))
	expect_equal(nrow(fit$MU_BETA), nrow(fit$BETA))
	expect_equal(fit$mu_beta, colMeans(fit$MU_BETA))
	# the constant slope's long-run mean sits at its value, the moving slope's path at its truth
	q = quantile(fit$MU_BETA[, "x2_dyad"], c(0.025, 0.975))
	expect_true(q[1] < 0.5 && q[2] > 0.5)
	path = colMeans(fit$BETA[, "x1_dyad", ])
	expect_lt(max(abs(path - d$slope[1:4]) / apply(fit$BETA[, "x1_dyad", ], 2, sd)), 3)
	# reports
	out = paste(capture.output(print(fit)), collapse = "\n")
	expect_match(out, "Long-run mean mu_beta[x1_dyad]", fixed = TRUE)
	sm = summary(fit)
	expect_identical(rownames(sm$mu_beta), c("x1_dyad", "x2_dyad"))
	expect_match(paste(capture.output(print(sm)), collapse = "\n"), "mu_beta = x1_dyad", fixed = TRUE)
	ci = confint(fit, parm = "mu_beta")
	expect_identical(rownames(ci), c("mu_beta[x1_dyad]", "mu_beta[x2_dyad]"))
	expect_equal(unname(ci[2, ]), unname(quantile(fit$MU_BETA[, "x2_dyad"], c(0.025, 0.975))))
	expect_identical(rownames(confint(fit, parm = c("mu_beta[x2_dyad]", "ve"))), c("mu_beta[x2_dyad]", "ve"))
	expect_true(all(c("mu_beta[x1_dyad]", "mu_beta[x2_dyad]") %in% colnames(lame:::.lame_gate_series(fit))))
	expect_true(all(c("mu_beta[x1_dyad]", "mu_beta[x2_dyad]") %in% names(lame:::.lame_chain_series(fit))))
	tp = trace_plot(fit, params = "dynamic")
	tp_data = if (inherits(tp, "patchwork")) tp[[1]]$data else tp$data
	expect_true(any(grepl("long-run mean", unique(as.character(tp_data$parameter)), fixed = TRUE)))
})

test_that("coefficient forecasts revert to the long-run mean", {
	d = mean_panel(72)
	fit = mean_fit(d, family = "normal")
	# with no innovations the forecast is the AR(1) mean recursion around mu
	fit$SIGMA_BETA[] = 0
	n = nrow(d$Y[[1]])
	rn = rownames(d$Y[[1]])
	nd = function(v1) lapply(1:3, function(k) array(c(rep(v1, n * n), rep(0, n * n)), c(n, n, 2), dimnames = list(rn, rn, c("x1", "x2"))))
	p1 = suppressWarnings(predict(fit, h = 3, type = "link", newdata = nd(1), seed = 1))
	p0 = suppressWarnings(predict(fit, h = 3, type = "link", newdata = nd(0), seed = 1))
	fc = sapply(1:3, function(k) mean(p1[[k]] - p0[[k]], na.rm = TRUE))
	mu = fit$MU_BETA[, "x1_dyad"]
	rho = fit$RHO_BETA[, "dyad"]
	last = fit$BETA[, "x1_dyad", 4]
	expect_equal(fc, sapply(1:3, function(h) mean(mu + rho^h * (last - mu))), tolerance = 1e-8)
	# the forecast of a long horizon is the long-run mean, not zero
	p_far = suppressWarnings(predict(fit, h = 40, type = "link", newdata = c(nd(1), rep(nd(1)[1], 37)), seed = 1))
	p_far0 = suppressWarnings(predict(fit, h = 40, type = "link", newdata = c(nd(0), rep(nd(0)[1], 37)), seed = 1))
	expect_equal(mean(p_far[[40]] - p_far0[[40]], na.rm = TRUE), mean(mu + rho^40 * (last - mu)), tolerance = 1e-8)
	expect_gt(mean(p_far[[40]] - p_far0[[40]], na.rm = TRUE), 0.3)
})

test_that("random-walk and static fits carry no long-run means", {
	d = mean_panel(73)
	f_rw = mean_fit(d, family = "normal", dynamic_beta_kind = "rw1")
	expect_null(f_rw$MU_BETA)
	expect_null(f_rw$mu_beta)
	expect_identical(nrow(confint(f_rw, parm = "mu_beta")), 0L)
	f_ab = suppressWarnings(suppressMessages(lame(
		d$Y[1:4], Xdyad = d$X[1:4], R = 0, dynamic_ab = TRUE, burn = 50, nscan = 200, odens = 5, chains = 1, verbose = FALSE
	)))
	expect_identical(unname(f_ab$dynamic_beta_kind_by_block), "rw1")
	expect_null(f_ab$MU_BETA)
	# a fit with a dynamic_ab intercept (rw1) and ar1 slopes centres the slopes only
	f_mix = mean_fit(d, family = "normal", dynamic_ab = TRUE)
	expect_identical(colnames(f_mix$MU_BETA), c("x1_dyad", "x2_dyad"))
	expect_true(all(f_mix$RHO_BETA[, "intercept"] == 1))
})

test_that("long-run means are sampled in every mode and family that offers ar1 paths", {
	run = function(...) suppressWarnings(suppressMessages(lame(
		..., burn = 30, nscan = 120, odens = 5, chains = 1, verbose = FALSE
	)))
	d = mean_panel(74, n = 10, nt = 4)
	f_bin = run(d$Y, Xdyad = d$X, R = 1, family = "binary", dynamic_beta = TRUE)
	expect_identical(colnames(f_bin$MU_BETA), c("intercept", "x1_dyad", "x2_dyad"))
	expect_true(all(is.finite(f_bin$MU_BETA)))
	f_pois = run(lapply(d$Y, function(y) round(exp(pmin(y, 3)))), Xdyad = d$X, R = 0, family = "poisson", dynamic_beta = "dyad")
	expect_true(all(is.finite(f_pois$MU_BETA)))
	f_ord = run(lapply(d$Y, function(y) { z = y; z[] = findInterval(y, c(-1, 0, 1)); z }), Xdyad = d$X, R = 0, family = "ordinal",
		dynamic_beta = "dyad")
	expect_true(all(is.finite(f_ord$MU_BETA)))
	# symmetric binary with a tied nodal covariate
	sim = simulate_test_network(n = 10, n_time = 4, family = "binary", symmetric = TRUE, seed = 75)
	xr = lapply(seq_along(sim$Y), function(t) matrix(rnorm(10), 10, 1, dimnames = list(rownames(sim$Y[[t]]), "xn")))
	names(xr) = names(sim$Y)
	f_sym = run(sim$Y, Xrow = xr, R = 0, family = "binary", symmetric = TRUE, dynamic_beta = "row")
	expect_true(is.matrix(f_sym$MU_BETA) && all(is.finite(f_sym$MU_BETA)))
	# bipartite normal with a row covariate path
	bp = simulate_test_network(n = 8, n_time = 4, family = "normal", mode = "bipartite", nA = 8, nB = 6, seed = 76)
	f_bip = run(bp$Y, Xdyad = bp$Xdyad, mode = "bipartite", R_row = 1, R_col = 1, family = "normal", dynamic_beta = "dyad")
	expect_true(is.matrix(f_bip$MU_BETA) && all(is.finite(f_bip$MU_BETA)))
	# unequal time gaps and a changing actor set
	f_gap = run(d$Y, Xdyad = d$X, R = 0, family = "normal", dynamic_beta = "dyad", time_index = c(1, 2, 4, 5))
	expect_true(all(is.finite(f_gap$MU_BETA)))
	yc = d$Y; xc = d$X
	yc[[2]] = yc[[2]][-1, -1]; xc[[2]] = xc[[2]][-1, -1, , drop = FALSE]
	f_chg = run(yc, Xdyad = xc, R = 0, family = "normal", dynamic_beta = "dyad")
	expect_true(all(is.finite(f_chg$MU_BETA)))
	# pooled persistences across blocks
	f_pool = run(d$Y, Xdyad = d$X, R = 0, family = "normal", dynamic_beta = TRUE, dynamic_beta_pool = "both")
	expect_true(all(is.finite(f_pool$MU_BETA)))
})

test_that("the ALS estimator fits the same long-run means", {
	d = mean_panel(77, n = 20)
	fit = mean_fit(d, family = "normal")
	als = suppressWarnings(suppressMessages(lame(
		d$Y[1:4], Xdyad = d$X[1:4], R = 0, dynamic_beta = "dyad", method = "als", verbose = FALSE
	)))
	expect_identical(names(als$mu_beta), c("x1_dyad", "x2_dyad"))
	expect_true(all(is.finite(als$eb$mu_beta_se)))
	gap = (als$coef_path["x1_dyad", ] - colMeans(fit$BETA[, "x1_dyad", ])) / apply(fit$BETA[, "x1_dyad", ], 2, sd)
	expect_lt(max(abs(gap)), 1)
	expect_lt(abs(als$mu_beta[["x2_dyad"]] - fit$mu_beta[["x2_dyad"]]) / sd(fit$MU_BETA[, "x2_dyad"]), 1)
	# the penalised fit, as the sampler's warm start asks for it, profiles the mean out of the path penalty
	pen = suppressWarnings(suppressMessages(lame(
		d$Y[1:4], Xdyad = d$X[1:4], R = 0, dynamic_beta = "dyad", method = "als",
		prior = structure(list(), lame_als_estimator = "none"), verbose = FALSE
	)))
	expect_identical(names(pen$mu_beta), c("x1_dyad", "x2_dyad"))
	expect_lt(abs(pen$mu_beta[["x2_dyad"]] - 0.5), 0.15)
	K = lame:::.lda_beta_path_penalty(5, 2, "ar1", 0.6)
	expect_equal(drop(K %*% rep(1, 5)), rep(0, 5), tolerance = 1e-12)
})

# forecasts of rw2 and matern32 paths

test_that("rw2 and matern32 forecast maps are the conditionals of their priors", {
	nt = 5L
	h = 3L
	fake = function(kind) list(
		BETA = array(0, c(2, 1, nt), dimnames = list(NULL, "x1_dyad", paste0("t", seq_len(nt)))),
		beta_dynamic_mask = TRUE,
		beta_dynamic_groups = "dyad",
		RHO_BETA = matrix(1, 2, 1, dimnames = list(NULL, "dyad")),
		dynamic_beta_kind = kind,
		prior = list()
	)
	m = lame:::.lame_beta_smooth_forecast_map(fake("rw2"), h)$rw2
	# second differences: the mean extends the last slope, the variance grows as the sum of squares
	expect_equal(unname(m$A[, (nt - 1):nt]), cbind(-(1:h), 2:(h + 1)), tolerance = 1e-10)
	expect_equal(sum(abs(m$A[, 1:(nt - 2)])), 0, tolerance = 1e-10)
	expect_equal(diag(tcrossprod(m$L)), cumsum((1:h)^2), tolerance = 1e-10)
	# matern32: the change since the first period of a Matern 3/2 process, conditioned on the fitted changes
	m = lame:::.lame_beta_smooth_forecast_map(fake("matern32"), h)$matern32
	pos = seq_len(nt + h)
	ls = max(2, nt / 4)
	a = sqrt(3) * abs(outer(pos, pos, "-")) / ls
	S = (1 + a) * exp(-a)
	M = cbind(-1, diag(nt + h - 1))
	Sc = M %*% S %*% t(M)
	p_c = 1:(nt - 1)
	f_c = nt - 1 + 1:h
	Ac = Sc[f_c, p_c] %*% solve(Sc[p_c, p_c])
	# the forecast of beta is beta_1 plus the forecast change; in the path's coordinates
	A = cbind(1 - rowSums(Ac), Ac)
	expect_equal(unname(m$A), unname(A), tolerance = 1e-8)
	expect_equal(unname(tcrossprod(m$L)), unname(Sc[f_c, f_c] - Ac %*% Sc[p_c, f_c]), tolerance = 1e-8)
	# the forecast keeps the level: a constant path forecasts itself
	expect_equal(drop(m$A %*% rep(2.5, nt)), rep(2.5, h), tolerance = 1e-10)
	expect_null(lame:::.lame_beta_smooth_forecast_map(fake("rw1"), h))
})

test_that("rw2 and matern32 fits with dynamic_ab forecast at their conditional mean and spread", {
	d = mean_panel(78, n = 10, nt = 5)
	for (kind in c("rw2", "matern32")) {
		fit = suppressWarnings(suppressMessages(lame(
			d$Y, Xdyad = d$X, R = 0, dynamic_ab = TRUE, dynamic_beta = "dyad", dynamic_beta_kind = kind,
			burn = 30, nscan = 400, odens = 1, chains = 1, verbose = FALSE
		)))
		expect_identical(unname(fit$dynamic_beta_kind_by_block[c("intercept", "dyad")]), c(kind, kind))
		# one fitted path and scale in every draw, so the forecast draws are the conditional law
		fit$BETA[] = rep(fit$BETA[1, , ], each = dim(fit$BETA)[1])
		fit$SIGMA_BETA[] = 0.2
		n = nrow(d$Y[[1]])
		rn = rownames(d$Y[[1]])
		nd = function(v1) lapply(1:2, function(k) array(c(rep(v1, n * n), rep(0, n * n)), c(n, n, 2), dimnames = list(rn, rn, c("x1", "x2"))))
		p1 = suppressWarnings(predict(fit, h = 2, type = "link", newdata = nd(1), seed = 3, by_draw = TRUE))
		p0 = suppressWarnings(predict(fit, h = 2, type = "link", newdata = nd(0), seed = 3, by_draw = TRUE))
		fc = p1[2, 1, , ] - p0[2, 1, , ]
		m = lame:::.lame_beta_smooth_forecast_map(fit, 2)[[kind]]
		sdk = lame:::.lame_beta_transition_scale(fit, c("ar1", "rw1", "rw2", "matern32"))$sd[["x1_dyad"]]
		mean_cf = drop(m$A %*% fit$BETA[1, "x1_dyad", ])
		sd_cf = 0.2 * sdk * sqrt(diag(tcrossprod(m$L)))
		S = ncol(fc)
		expect_lt(max(abs(rowMeans(fc) - mean_cf) / (sd_cf / sqrt(S))), 4)
		expect_lt(max(abs(apply(fc, 1, sd) / sd_cf - 1)), 4 / sqrt(2 * S))
	}
})
