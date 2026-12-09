# two-mode fits with moving positions report the identified intercept, with UVPM and fit$UV_MEAN

library(lame)

test_that("the gate's uv_rms is the rms of the reported term", {
	set.seed(1)
	U = array(rnorm(5 * 2 * 3, 0.5), c(5, 2, 3)); V = array(rnorm(4 * 2 * 3, 0.5), c(4, 2, 3))
	G = matrix(c(1.2, 0.3, -0.2, 0.8), 2)
	sh = c(0.4, -0.1, 0.25)
	v = lame:::.lame_chain_draw(rnorm(5), rnorm(4), U, V, G, uv_shift = sh)
	v0 = lame:::.lame_chain_draw(rnorm(5), rnorm(4), U, V, G)
	for (t in 1:3) {
		P = U[, , t] %*% G %*% t(V[, , t])
		expect_equal(unname(v[paste0("uv_rms[p", t, "]")]), sqrt(mean((P - sh[t])^2)), tolerance = 1e-12)
		expect_equal(unname(v0[paste0("uv_rms[p", t, "]")]), sqrt(mean(P^2)), tolerance = 1e-12)
	}
})

skip_on_cran()

mi_panel = function(fam = "normal", seed = 5, drop_rows = TRUE) {
	set.seed(seed)
	nA = 12; nB = 9; TT = 4
	ra = sprintf("r%02d", 1:nA); cb = sprintf("c%02d", 1:nB)
	U = matrix(rnorm(nA * 2, 0.6), nA); V = matrix(rnorm(nB * 2, 0.6), nB)
	Y = X = vector("list", TT)
	for (t in 1:TT) {
		U = 0.9 * U + 0.3 * matrix(rnorm(nA * 2), nA); V = 0.9 * V + 0.3 * matrix(rnorm(nB * 2), nB)
		x = matrix(rnorm(nA * nB), nA, nB)
		z = 0.3 + 0.4 * x + U %*% t(V) + matrix(rnorm(nA * nB), nA)
		y = switch(fam, normal = z, binary = 1 * (z > 1), poisson = matrix(rpois(nA * nB, exp(z / 3)), nA))
		dimnames(y) = list(ra, cb)
		Y[[t]] = y; X[[t]] = array(x, c(nA, nB, 1), dimnames = list(ra, cb, "x"))
	}
	if (drop_rows) {
		Y[[3]] = Y[[3]][-(1:2), ]; X[[3]] = X[[3]][-(1:2), , , drop = FALSE]
		Y[[2]][3, 4] = NA
	}
	names(Y) = names(X) = paste0("t", 1:TT)
	list(Y = Y, X = X)
}
mi_fit = function(d, fam = "normal", ...) suppressWarnings(suppressMessages(lame(
	d$Y,
	Xdyad = d$X,
	R = 2,
	mode = "bipartite",
	family = fam,
	dynamic_uv = TRUE,
	burn = 60,
	nscan = 240,
	odens = 4,
	chains = 1,
	seed = 7,
	verbose = FALSE,
	posterior_opts = posterior_options(save_UV = TRUE, save_ab = TRUE, thin_UV = 1, thin_ab = 1),
	...
)))
# the average of each stored draw's term over the cells of the actors present in every period
mi_avg = function(fit, Y) {
	Ud = fit$U_draws; Vd = fit$V_draws; Gd = fit$G_samples
	S = dim(Ud)[4]; TT = dim(Ud)[3]
	pr = lapply(1:TT, function(t) which(dimnames(Ud)[[1]] %in% rownames(Y[[t]])))
	pc = lapply(1:TT, function(t) which(dimnames(Vd)[[1]] %in% colnames(Y[[t]])))
	m = t(vapply(seq_len(S), function(s) vapply(1:TT, function(t) {
		U = matrix(Ud[pr[[t]], , t, s], length(pr[[t]])); V = matrix(Vd[pc[[t]], , t, s], length(pc[[t]]))
		sum(colMeans(U) * (matrix(Gd[, , s], ncol(U)) %*% colMeans(V)))
	}, numeric(1)), numeric(TT)))
	w = lengths(pr) * lengths(pc)
	list(m = m, w = w / sum(w))
}
# the same fit in the raw labelling: the intercept without the average, UVPM with it, no record
mi_raw = function(fit) {
	M = fit$UV_MEAN
	if (length(dim(fit$BETA)) == 3L) fit$BETA[, "intercept", ] = fit$BETA[, "intercept", ] - M
	else fit$BETA[, "intercept"] = fit$BETA[, "intercept"] - M[, 1]
	for (t in seq_len(ncol(M))) fit$UVPM[, , t] = fit$UVPM[, , t] + mean(M[, t])
	fit$UV_MEAN = NULL
	fit
}
# reported intercept + covariate + effects + term of draw s in period t, from the stored draws
mi_eta = function(fit, s, t, reported = TRUE) {
	B = fit$BETA
	b = if (length(dim(B)) == 3L) B[s, , t] else B[s, ]
	X = fit$Xlist[[t]]
	eta = b[1] * X[, , 1] + b[2] * X[, , 2]
	a = if (length(dim(fit$a_draws)) == 3L) fit$a_draws[, t, s] else fit$a_samples[, s]
	bb = if (length(dim(fit$b_draws)) == 3L) fit$b_draws[, t, s] else fit$b_samples[, s]
	P = matrix(fit$U_draws[, , t, s], nrow(X)) %*% matrix(fit$G_samples[, , s], 2) %*% t(
		matrix(fit$V_draws[, , t, s], ncol(X))
	)
	eta + outer(a, bb, "+") + P - if (reported) fit$UV_MEAN[s, t] else 0
}

test_that("a static intercept carries the cell-weighted panel average and the record is consistent", {
	d = mi_panel()
	f = mi_fit(d)
	av = mi_avg(f, d$Y)
	expect_equal(dim(f$UV_MEAN), c(nrow(f$BETA), 4L))
	expect_equal(colnames(f$UV_MEAN), names(d$Y))
	expect_equal(unname(f$UV_MEAN[, 1]), drop(av$m %*% av$w), tolerance = 1e-12)
	expect_equal(unname(f$UV_MEAN[, 4]), unname(f$UV_MEAN[, 1]))
	# UVPM is the posterior mean of the reported term
	for (t in 1:4) {
		Pm = Reduce(`+`, lapply(seq_len(nrow(f$BETA)), function(s) {
			matrix(f$U_draws[, , t, s], 12) %*% matrix(f$G_samples[, , s], 2) %*% t(
				matrix(f$V_draws[, , t, s], 9)
			) - f$UV_MEAN[s, t]
		})) / nrow(f$BETA)
		expect_equal(unname(f$UVPM[, , t]), unname(Pm), tolerance = 1e-10)
	}
	# additivity: reported intercept + effects + reported term is the stored predictor
	for (t in 1:4) {
		ez = colMeans(f$BETA)[1] * f$Xlist[[t]][, , 1] + colMeans(f$BETA)[2] * f$Xlist[[t]][, , 2] +
			outer(f$APM, f$BPM, "+") + f$UVPM[, , t]
		expect_equal(unname(ez), unname(f$EZ[[t]]), tolerance = 1e-10)
	}
	# the positions factor the product as drawn
	for (t in 1:4) {
		P = f$U[, , t] %*% f$G %*% t(f[["V"]][, , t])
		s = svd(f$UVPM[, , t] + mean(f$UV_MEAN[, t]))
		expect_equal(unname(P), s$u[, 1:2] %*% diag(s$d[1:2]) %*% t(s$v[, 1:2]), tolerance = 1e-8)
	}
	# the joint predictor of a draw is its reported quantities added up
	st = lame:::.joint_predictive_state(f)
	for (s in c(1, 30, nrow(f$BETA))) for (t in c(1, 3)) {
		expect_equal(unname(lame:::.joint_predictor(f, st, s, t)), unname(mi_eta(f, s, t)), tolerance = 1e-10)
	}
})

test_that("an intercept path carries each period's average", {
	d = mi_panel("binary", seed = 6)
	f = mi_fit(d, "binary", dynamic_ab = TRUE)
	expect_equal(length(dim(f$BETA)), 3L)
	av = mi_avg(f, d$Y)
	expect_equal(unname(f$UV_MEAN), unname(av$m), tolerance = 1e-12)
	expect_gt(max(apply(f$UV_MEAN, 1, function(r) diff(range(r)))), 1e-6)
	# the reported term averages zero over the period's actors in every period
	pr = which(rownames(d$Y[[1]]) %in% rownames(d$Y[[3]]))
	for (t in 1:4) {
		rows = if (t == 3) pr else seq_len(dim(f$UVPM)[1])
		expect_lt(abs(mean(f$UVPM[rows, , t])), 1e-10)
	}
})

test_that("predictions, forecasts and simulations equal those of the raw labelling", {
	for (cfg in list(
		list(fam = "normal", ab = FALSE),
		list(fam = "poisson", ab = FALSE),
		list(fam = "binary", ab = TRUE)
	)) {
		d = mi_panel(cfg$fam, seed = 8)
		f = mi_fit(d, cfg$fam, dynamic_ab = cfg$ab)
		r = mi_raw(f)
		lab = paste(cfg$fam, cfg$ab)
		expect_false(isTRUE(all.equal(f$BETA, r$BETA)), label = lab)
		nd = lapply(d$X, function(x) 2 * x)
		expect_equal(
			predict(f, newdata = nd, type = "link"),
			predict(r, newdata = nd, type = "link"),
			tolerance = 1e-10,
			label = lab
		)
		expect_equal(
			suppressMessages(predict(f, h = 2, by_draw = TRUE, type = "link", seed = 3)),
			suppressMessages(predict(r, h = 2, by_draw = TRUE, type = "link", seed = 3)),
			tolerance = 1e-10,
			label = lab
		)
		sp = suppressMessages(simulate(f, nsim = 3, seed = 4, type = "posterior", return_latent = TRUE))
		sr = suppressMessages(simulate(r, nsim = 3, seed = 4, type = "posterior", return_latent = TRUE))
		expect_equal(sp$Z, sr$Z, tolerance = 1e-10, label = lab)
		if (cfg$fam == "normal") expect_equal(
			sp$Y,
			sr$Y,
			tolerance = 1e-10,
			label = lab
		) else expect_identical(sp$Y, sr$Y, label = lab)
		sa = suppressMessages(simulate(f, nsim = 3, seed = 4, return_latent = TRUE))
		sb = suppressMessages(simulate(r, nsim = 3, seed = 4, return_latent = TRUE))
		expect_equal(sa$Z, sb$Z, tolerance = 1e-10, label = lab)
		if (cfg$fam == "normal") expect_equal(
			sa$Y,
			sb$Y,
			tolerance = 1e-10,
			label = lab
		) else expect_identical(sa$Y, sb$Y, label = lab)
		# the term per draw is the reported one
		uv = suppressMessages(simulate_posterior(f, "UV"))
		uvr = suppressMessages(simulate_posterior(r, "UV"))
		expect_equal(uv, sweep(uvr, c(3, 4), t(f$UV_MEAN)), tolerance = 1e-10, label = lab)
	}
})

test_that("fits without the moving two-mode term keep the raw labelling", {
	d = mi_panel(drop_rows = FALSE)
	f0 = mi_fit(d, intercept = FALSE)
	expect_null(f0$UV_MEAN)
	f1 = suppressWarnings(suppressMessages(lame(
		d$Y,
		Xdyad = d$X,
		R = 2,
		mode = "bipartite",
		burn = 40,
		nscan = 120,
		odens = 4,
		chains = 1,
		verbose = FALSE
	)))
	expect_null(f1$UV_MEAN)
})

test_that("the chain gate monitors the reported intercept", {
	d = mi_panel(seed = 9)
	f = suppressWarnings(suppressMessages(lame(
		d$Y,
		Xdyad = d$X,
		R = 2,
		mode = "bipartite",
		dynamic_uv = TRUE,
		burn = 100,
		nscan = 1600,
		odens = 4,
		chains = 2,
		verbose = FALSE,
		prior = list(chain_extensions = 0)
	)))
	expect_equal(nrow(f$UV_MEAN), nrow(f$BETA))
	ch = split(f$BETA[, "intercept"], f$chain_indicator)
	parts = lame:::.lame_rhat_parts(sapply(ch, identity))
	g = f$rhat[f$rhat$parameter == "intercept", ]
	expect_equal(nrow(g), 1L)
	expect_equal(g$rhat, unname(parts["rhat"]), tolerance = 1e-12)
	# the same series without the average is not what the gate saw
	raw = sapply(split(f$BETA[, "intercept"] - f$UV_MEAN[, 1], f$chain_indicator), identity)
	expect_false(isTRUE(all.equal(g$ess, unname(lame:::.lame_rhat_parts(raw)["ess"]))))
})
