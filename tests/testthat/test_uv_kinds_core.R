# moving positions of kinds "t" and "snap" on the compiled core, with gaps and missing cells

uvk_net = function(n = 9, m = n, periods = 4, family = "normal", symmetric = FALSE, seed = 5) {
	set.seed(seed)
	two = m != n
	rn = paste0("r", seq_len(n))
	cn = if (two) paste0("c", seq_len(m)) else rn
	u = matrix(rnorm(n * 2), n, 2)
	v = if (symmetric) u else matrix(rnorm(m * 2), m, 2)
	one = function(t) {
		u <<- 0.8 * u + matrix(rnorm(n * 2, 0, 0.4), n, 2)
		if (!symmetric) v <<- 0.8 * v + matrix(rnorm(m * 2, 0, 0.4), m, 2)
		x = matrix(rnorm(n * m), n, m, dimnames = list(rn, cn))
		eta = 0.2 + 0.5 * x + (if (symmetric) u %*% t(u) else u %*% t(v)) + matrix(rnorm(n * m), n, m)
		if (symmetric) { eta = (eta + t(eta)) / 2; x = (x + t(x)) / 2 }
		Y = switch(
			family,
			binary = 1 * (eta > 0),
			ordinal = (eta > -0.5) + (eta > 0.5) + (eta > 1.2),
			poisson = matrix(rpois(n * m, exp(eta / 3)), n, m),
			eta
		)
		if (symmetric) Y[lower.tri(Y)] = t(Y)[lower.tri(Y)]
		if (!two) diag(Y) = NA
		dimnames(Y) = list(rn, cn)
		list(Y = Y, X = array(x, c(n, m, 1), dimnames = list(rn, cn, "x")))
	}
	d = lapply(seq_len(periods), one)
	nm = paste0("t", seq_len(periods))
	list(Y = stats::setNames(lapply(d, `[[`, "Y"), nm), X = stats::setNames(lapply(d, `[[`, "X"), nm))
}

# records the kind of every call of the core
uvk_core_spy = function(env) {
	real = lame:::.ame_core_run
	function(dat, prior, init, ctl) {
		env$calls = c(env$calls, if (is.null(dat$uvkind)) NA_integer_ else as.integer(dat$uvkind))
		real(dat, prior, init, ctl)
	}
}

uvk_cases = list(
	dir_nrm_t = list(net = list(), args = list(dynamic_uv_kind = "t")),
	dir_bin_t_ab = list(
		net = list(family = "binary"),
		args = list(family = "binary", dynamic_uv_kind = "t", dynamic_ab = TRUE)
	),
	dir_poi_t_nu = list(
		net = list(family = "poisson"),
		args = list(
			family = "poisson",
			dynamic_uv_kind = "t",
			prior = list(t_nu = 10)
		)
	),
	dir_nrm_t_gaps = list(net = list(), args = list(dynamic_uv_kind = "t", time_index = c(1, 2, 4, 4.5))),
	dir_nrm_snap = list(net = list(), args = list(dynamic_uv_kind = "snap", keep_snap_draws = "draws")),
	dir_ord_snap_beta = list(
		net = list(family = "ordinal"),
		args = list(
			family = "ordinal", dynamic_uv_kind = "snap",
			dynamic_beta = "dyad"
		)
	),
	dir_nrm_snap_kappa = list(
		net = list(),
		args = list(
			dynamic_uv_kind = "snap",
			prior = list(
				snap_kappa = 1, snap_pi_a = 2,
				snap_pi_b = 4
			)
		)
	),
	bip_bin_snap = list(
		net = list(m = 12, family = "binary"),
		args = list(
			mode = "bipartite", family = "binary",
			dynamic_uv_kind = "snap", keep_snap_draws = "draws"
		)
	),
	bip_nrm_snap_ab = list(
		net = list(m = 12),
		args = list(mode = "bipartite", dynamic_uv_kind = "snap", dynamic_ab = TRUE)
	),
	sym_poi_snap = list(
		net = list(family = "poisson", symmetric = TRUE),
		args = list(
			family = "poisson", symmetric = TRUE,
			dynamic_uv_kind = "snap", keep_snap_draws = "summary"
		)
	),
	sym_nrm_snap_kappa = list(
		net = list(symmetric = TRUE),
		args = list(
			symmetric = TRUE,
			dynamic_uv_kind = "snap",
			keep_snap_draws = "draws",
			prior = list(snap_kappa = 2)
		)
	)
)

uvk_fit = function(case, ...) {
	d = do.call(uvk_net, case$net)
	do.call(
		lame,
		c(
			list(
				d$Y,
				Xdyad = d$X,
				R = 2,
				dynamic_uv = TRUE,
				burn = 20,
				nscan = 40,
				odens = 4,
				verbose = FALSE,
				gof = FALSE
			),
			case$args,
			list(...)
		)
	)
}

test_that("moving positions of kinds t and snap run on the core", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	env = new.env()
	local_mocked_bindings(.ame_core_run = uvk_core_spy(env), .package = "lame")
	for (nm in names(uvk_cases)) {
		env$calls = NULL
		args = uvk_cases[[nm]]$args
		fit = uvk_fit(uvk_cases[[nm]])
		expect_identical(env$calls, if (args$dynamic_uv_kind == "t") 1L else 2L, info = nm)
		expect_true(all(is.finite(fit$BETA)), info = nm)
		expect_true(all(is.finite(fit$rho_uv)) && all(is.finite(fit$sigma_uv)), info = nm)
		expect_true(all(fit$rho_uv >= 0 & fit$rho_uv < 1), info = nm)
		st = fit$start_vals$checkpoint_state$values
		if (args$dynamic_uv_kind == "t") {
			expect_null(fit$pi_snap, info = nm)
			expect_true(all(st$lambda_u > 0) && all(st$lambda_v > 0), info = nm)
		} else {
			expect_length(fit$pi_snap, 10L)
			expect_true(all(fit$pi_snap > 0 & fit$pi_snap < 1), info = nm)
			# reset probabilities: none in the first period, every other cell in [0, 1]
			expect_true(all(is.na(fit$snap_prob[, 1])), info = nm)
			expect_true(all(fit$snap_prob[, -1] >= 0 & fit$snap_prob[, -1] <= 1), info = nm)
			expect_true(all(st$delta_uv %in% c(0, 1)) && all(st$delta_uv[, 1] == 0), info = nm)
			if (identical(args$mode, "bipartite")) {
				expect_identical(dim(fit$snap_prob_v), c(12L, 4L), info = nm)
				expect_identical(dim(st$delta_uv_v), c(12L, 4L), info = nm)
			}
			if (identical(args$keep_snap_draws, "draws")) {
				expect_identical(dim(fit$snap_draws)[1], 10L, info = nm)
				# the draws average to the stored probabilities
				expect_equal(
					apply(fit$snap_draws[, , -1, drop = FALSE], c(2, 3), mean),
					fit$snap_prob[, -1],
					ignore_attr = TRUE,
					info = nm
				)
			}
		}
	}
})

test_that("t and snap positions take unequal time gaps on the core", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	env = new.env()
	local_mocked_bindings(.ame_core_run = uvk_core_spy(env), .package = "lame")
	fit = uvk_fit(uvk_cases$dir_nrm_t_gaps)
	expect_identical(lame:::.lame_uv_period_gaps(fit, 4), c(1, 2, 0.5))
	# snap over unequal gaps: resets per unit of time
	env$calls = NULL
	sn = uvk_fit(list(net = list(), args = list(dynamic_uv_kind = "snap", time_index = c(1, 2, 4, 5))))
	expect_identical(env$calls, 2L)
	expect_identical(lame:::.lame_uv_period_gaps(sn, 4), c(1, 2, 1))
	expect_true(all(is.finite(sn$pi_snap)))
	# equal gaps are no gaps
	env$calls = NULL
	sn1 = uvk_fit(list(net = list(), args = list(dynamic_uv_kind = "snap", time_index = c(3, 4, 5, 6))))
	expect_identical(env$calls, 2L)
})

test_that("the refusals of t positions stay", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	expect_error(uvk_fit(list(net = list(m = 12), args = list(mode = "bipartite", dynamic_uv_kind = "t"))), "bipartite")
	expect_error(
		uvk_fit(list(net = list(symmetric = TRUE), args = list(symmetric = TRUE, dynamic_uv_kind = "t"))),
		"symmetric"
	)
	d = uvk_net()
	expect_error(
		lame(
			d$Y,
			Xdyad = d$X,
			R = 0,
			dynamic_uv = TRUE,
			dynamic_uv_kind = "snap",
			burn = 20,
			nscan = 40,
			odens = 4,
			verbose = FALSE,
			gof = FALSE
		),
		"positive multiplicative"
	)
})

test_that("the methods run on t and snap fits from the core", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	for (nm in c("dir_nrm_t_gaps", "bip_bin_snap", "sym_nrm_snap_kappa")) {
		fit = uvk_fit(uvk_cases[[nm]])
		expect_no_error(capture.output(print(summary(fit))))
		expect_no_error(predict(fit))
		expect_no_error(predict(fit, h = 2, seed = 1))
		expect_no_error(simulate(fit, nsim = 2))
		grDevices::pdf(NULL)
		expect_no_error(print(trace_plot(fit, params = "dynamic")))
		expect_no_error(print(uv_plot(fit)))
		grDevices::dev.off()
	}
})

test_that("a rank-two snap chain on the core keeps the handedness of every transition and its reset rate", {
	skip_on_cran()
	withr::local_options(lame.chains = 1)
	# rank-two ar(1) data: tail rotations and reflections keep orientation and pi_snap at the prior
	set.seed(5)
	n = 15; N = 5; R = 2
	rn = sprintf("a%02d", seq_len(n))
	U = matrix(rnorm(n * R, 0, 0.8), n, R); V = matrix(rnorm(n * R, 0, 0.8), n, R)
	Y = lapply(seq_len(N), function(t) {
		if (t > 1) {
			U <<- 0.9 * U + sqrt(0.19) * matrix(rnorm(n * R, 0, 0.8), n, R)
			V <<- 0.9 * V + sqrt(0.19) * matrix(rnorm(n * R, 0, 0.8), n, R)
		}
		y = tcrossprod(U, V) + matrix(rnorm(n * n, 0, 0.5), n, n)
		diag(y) = NA
		dimnames(y) = list(rn, rn)
		y
	})
	names(Y) = paste0("t", seq_len(N))
	f = suppressWarnings(suppressMessages(lame(
		Y,
		R = 2,
		dynamic_uv = TRUE,
		dynamic_uv_kind = "snap",
		burn = 300,
		nscan = 1500,
		odens = 1,
		seed = 10,
		verbose = FALSE,
		gof = FALSE,
		plot = FALSE,
		prior = list(snap_kappa = 4, chain_extensions = 0),
		posterior_opts = posterior_options(save_UV = TRUE, thin_UV = 1)
	)))
	d = dim(f$U_draws)
	reflected = function(t, s) det(crossprod(f$U_draws[, , t - 1, s], f$U_draws[, , t, s])) < 0
	refl = sapply(2:d[3], function(t) mean(sapply(seq_len(d[4]), function(s) reflected(t, s))))
	expect_identical(max(refl), 0)
	expect_lt(mean(f$pi_snap), 0.015)
	x = f$pi_snap - mean(f$pi_snap)
	a = acf(x, lag.max = 300, plot = FALSE)$acf[-1]
	k = which(a < .05)[1]
	if (is.na(k)) k = 300
	expect_gt(length(x) / (1 + 2 * sum(a[seq_len(k - 1L)])), 500)
})
