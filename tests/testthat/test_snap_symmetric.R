skip_on_cran()

library(lame)

# symmetric panel u_i' L u_j whose paths reset with probability pi_true
snap_sym_panel = function(family = "binary", n = 9L, N = 4L, seed = 1L, pi_true = 0.15) {
	set.seed(seed)
	X = array(0, c(n, 1L, N)); D = matrix(0L, n, N)
	X[, 1, 1] = rnorm(n)
	for (t in 2:N) {
		D[, t] = as.integer(runif(n) < pi_true)
		X[, 1, t] = ifelse(D[, t] == 1L, rnorm(n), 0.9 * X[, 1, t - 1] + rnorm(n, 0, sqrt(0.19)))
	}
	nm = sprintf("a%02d", 1:n)
	Y = lapply(seq_len(N), function(t) {
		eta = -0.3 + 0.8 * tcrossprod(X[, 1, t])
		e = matrix(rnorm(n * n), n, n)
		e[lower.tri(e)] = t(e)[lower.tri(e)]
		y = switch(
			family,
			binary = 1 * (eta + e > 0),
			normal = eta + 0.5 * e,
			poisson = matrix(rpois(n * n, exp(eta)), n, n)
		)
		y[lower.tri(y)] = t(y)[lower.tri(y)]
		diag(y) = NA
		dimnames(y) = list(nm, nm)
		y
	})
	names(Y) = paste0("t", seq_len(N))
	list(Y = Y, D = D)
}

# rank AUC of reset probabilities against the planted resets
snap_auc = function(score, truth) {
	r = rank(score)
	n1 = sum(truth == 1); n0 = sum(truth == 0)
	(sum(r[truth == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

test_that("symmetric snap fits run in every family the kind serves", {
	for (fam in c("binary", "normal", "poisson")) {
		d = snap_sym_panel(fam, seed = 3)
		fit_fam = function() suppressWarnings(suppressMessages(lame(
			d$Y,
			family = fam,
			symmetric = TRUE,
			R = 1,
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
		f = fit_fam()
		expect_true(all(is.finite(f$pi_snap)), info = fam)
		expect_equal(dim(f$snap_prob), c(9L, 4L), info = fam)
		expect_null(f$snap_prob_v)
		expect_true(all(is.na(f$snap_prob[, 1])), info = fam)
		expect_true(all(abs(f$sigma_uv - sqrt(1 - f$rho_uv^2)) < 1e-12), info = fam)
	}
})

test_that("two chains of a symmetric snap fit return a gated fit that recovers the planted resets", {
	d = snap_sym_panel("normal", n = 16L, N = 5L, seed = 11L, pi_true = .15)
	f = suppressWarnings(suppressMessages(lame(
		d$Y,
		family = "normal",
		symmetric = TRUE,
		R = 1,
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
	expect_true(all(c("rho_uv", "pi_snap") %in% f$rhat$parameter))
	score = f$snap_prob[, -1]
	truth = d$D[, -1]
	expect_gt(snap_auc(score, truth), .65)
})

test_that("reporting, forecasts, simulation and resumption work on a symmetric snap fit", {
	d = snap_sym_panel("poisson", seed = 5)
	ck = tempfile(fileext = ".rds")
	f = suppressWarnings(suppressMessages(lame(
		d$Y,
		family = "poisson",
		symmetric = TRUE,
		R = 1,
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
	expect_length(fc, 2L)
	expect_true(all(is.finite(unlist(lapply(fc, function(m) m[row(m) != col(m)])))))
	expect_true(isSymmetric(unname(fc[[1]])))
	expect_no_error(simulate(f, nsim = 2, seed = 1))
	expect_equal(dim(f$snap_draws), c(15L, 9L, 4L))
	expect_null(f$snap_draws_v)
	expect_equal(nrow(snap_index_draws(f, side = "u")), 15L * 4L)
	st = f$start_vals$checkpoint_state$values
	expect_equal(dim(st$delta_uv), c(9L, 4L))
	g = suppressWarnings(suppressMessages(lame_resume(ck, nscan_more = 20L)))
	expect_equal(length(g$pi_snap), 5L)
	unlink(ck)
})
