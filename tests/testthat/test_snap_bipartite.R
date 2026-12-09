skip_on_cran()

library(lame)

# bipartite panel whose row and column paths reset with probability pi_true
snap_bip_panel = function(family = "binary", nA = 8L, nB = 10L, N = 4L, seed = 1L, pi_true = 0.15) {
	set.seed(seed)
	paths = function(n) {
		X = array(0, c(n, 1L, N)); D = matrix(0L, n, N)
		X[, 1, 1] = rnorm(n, 0, 0.8)
		for (t in 2:N) {
			D[, t] = as.integer(runif(n) < pi_true)
			X[, 1, t] = ifelse(D[, t] == 1L, rnorm(n, 0, 0.8), 0.9 * X[, 1, t - 1] + rnorm(n, 0, 0.8 * sqrt(0.19)))
		}
		list(X = X, D = D)
	}
	pu = paths(nA); pv = paths(nB)
	Y = lapply(seq_len(N), function(t) {
		eta = -0.3 + tcrossprod(pu$X[, 1, t], pv$X[, 1, t])
		y = switch(
			family,
			binary = 1 * (eta + matrix(rnorm(nA * nB), nA, nB) > 0),
			normal = eta + matrix(rnorm(nA * nB, 0, 0.5), nA, nB),
			poisson = matrix(rpois(nA * nB, exp(eta)), nA, nB)
		)
		dimnames(y) = list(sprintf("r%02d", 1:nA), sprintf("c%02d", 1:nB))
		y
	})
	names(Y) = paste0("t", seq_len(N))
	list(Y = Y, D_u = pu$D, D_v = pv$D)
}

# rank AUC of reset probabilities against the planted resets
snap_auc = function(score, truth) {
	r = rank(score)
	n1 = sum(truth == 1); n0 = sum(truth == 0)
	(sum(r[truth == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

test_that("bipartite snap fits run in every family the kind serves", {
	for (fam in c("binary", "normal", "poisson")) {
		d = snap_bip_panel(fam, seed = 3)
		f = suppressWarnings(suppressMessages(lame(
			d$Y,
			family = fam,
			mode = "bipartite",
			R_row = 1,
			R_col = 1,
			dynamic_uv = TRUE,
			dynamic_uv_kind = "snap",
			burn = 10,
			nscan = 30,
			odens = 5,
			seed = 3,
			chains = 1,
			verbose = FALSE,
			plot = FALSE,
			gof = FALSE
		)))
		expect_true(all(is.finite(f$pi_snap)), info = fam)
		expect_equal(dim(f$snap_prob), c(8L, 4L), info = fam)
		expect_equal(dim(f$snap_prob_v), c(10L, 4L), info = fam)
		expect_true(all(is.na(f$snap_prob[, 1])) && all(is.na(f$snap_prob_v[, 1])), info = fam)
	}
})

test_that("two chains of a bipartite snap fit return a gated fit that recovers the planted resets", {
	d = snap_bip_panel("normal", nA = 10L, nB = 12L, N = 5L, seed = 11L, pi_true = .15)
	f = suppressWarnings(suppressMessages(lame(
		d$Y,
		family = "normal",
		mode = "bipartite",
		R_row = 1,
		R_col = 1,
		dynamic_uv = TRUE,
		dynamic_uv_kind = "snap",
		burn = 300,
		nscan = 1200,
		odens = 10,
		seed = 6886,
		chains = 2,
		cores = 1,
		verbose = FALSE,
		plot = FALSE,
		gof = FALSE
	)))
	expect_s3_class(f, "lame")
	expect_equal(f$chains, 2L)
	expect_true(all(c("rho_uv", "sigma_uv", "pi_snap") %in% f$rhat$parameter))
	score = c(f$snap_prob[, -1], f$snap_prob_v[, -1])
	truth = c(d$D_u[, -1], d$D_v[, -1])
	expect_gt(snap_auc(score, truth), .7)
})

test_that("reporting, forecasts, simulation and resumption work on a bipartite snap fit", {
	d = snap_bip_panel("binary", seed = 5)
	ck = tempfile(fileext = ".rds")
	f = suppressWarnings(suppressMessages(lame(
		d$Y,
		family = "binary",
		mode = "bipartite",
		R_row = 1,
		R_col = 1,
		dynamic_uv = TRUE,
		dynamic_uv_kind = "snap",
		keep_snap_draws = "draws",
		burn = 20,
		nscan = 60,
		odens = 4,
		seed = 2,
		chains = 1,
		checkpoint_path = ck,
		checkpoint_every = 20L,
		verbose = FALSE,
		plot = FALSE,
		gof = FALSE
	)))
	expect_equal(summary(f)$pi_snap, mean(f$pi_snap))
	expect_match(paste(capture.output(print(summary(f))), collapse = " "), "pi_snap =")
	expect_no_error(capture.output(print(f)))
	expect_no_error(latent_positions(f))
	expect_no_error(trace_plot(f, params = "dynamic"))
	fc = predict(f, h = 2)
	expect_true(all(is.finite(unlist(fc))))
	expect_no_error(simulate(f, nsim = 2, seed = 1))
	expect_equal(dim(f$snap_draws), c(15L, 8L, 4L))
	expect_equal(dim(f$snap_draws_v), c(15L, 10L, 4L))
	expect_equal(nrow(snap_index_draws(f, side = "v")), 15L * 4L)
	st = f$start_vals$checkpoint_state$values
	expect_equal(dim(st$delta_uv), c(8L, 4L))
	expect_equal(dim(st$delta_uv_v), c(10L, 4L))
	g = suppressWarnings(suppressMessages(lame_resume(ck, nscan_more = 20L)))
	expect_equal(length(g$pi_snap), 5L)
	expect_equal(dim(g$snap_prob_v), c(10L, 4L))
	unlink(ck)
})
