skip_on_cran()

# rulings R60-R66 of the consolidation round (2026-12-13)

core_net = function(n = 12, seed = 60, fam = "normal") {
	set.seed(seed)
	nm = paste0("a", seq_len(n))
	x = matrix(rnorm(n * n), n, n, dimnames = list(nm, nm))
	y = 0.5 * x + outer(rnorm(n, 0, 0.5), rnorm(n, 0, 0.5), "+") + matrix(rnorm(n * n), n, n)
	if (fam == "binary") y = 1 * (y > 0)
	diag(y) = NA
	dimnames(y) = list(nm, nm)
	list(Y = y, X = x)
}

test_that("R60: every sampler stores floor(nscan / odens) draws counted from the end of burn-in", {
	d = core_net()
	# burn is not a multiple of odens and nscan is not either
	fit = ame(d$Y, Xdyad = d$X, burn = 10, nscan = 40, odens = 25, chains = 1, gof = FALSE, verbose = FALSE)
	expect_equal(nrow(fit$BETA), 1L)
	fit2 = ame(d$Y[, 1:10], Xdyad = d$X[, 1:10], mode = "bipartite", burn = 10, nscan = 40, odens = 25,
		chains = 1, gof = FALSE, verbose = FALSE)
	expect_equal(nrow(fit2$BETA), 1L)
	# the last stored draw is the last sweep: the slope of the final state
	fit3 = ame(d$Y, Xdyad = d$X, burn = 10, nscan = 50, odens = 25, chains = 1, gof = FALSE, verbose = FALSE)
	expect_equal(nrow(fit3$BETA), 2L)
	# the state holds the slope per standard deviation of the covariate (`design_scale`)
	expect_equal(unname(fit3$BETA[2L, 2L]), unname(fit3$start_vals$beta[2L] / fit3$start_vals$design_scale[2L]))
	panel = lapply(1:3, function(t) core_net(seed = 60 + t)$Y)
	names(panel) = paste0("t", 1:3)
	fl = lame(panel, burn = 10, nscan = 50, odens = 25, chains = 1, gof = FALSE, verbose = FALSE)
	expect_equal(nrow(fl$BETA), 2L)
	expect_equal(unname(fl$BETA[2L, 1L]), unname(fl$start_vals$beta[1L]))
})

test_that("R61: a margin that is off is neither summed nor summarised", {
	d = core_net(seed = 61)
	fit = ame(d$Y, Xdyad = d$X, rvar = FALSE, burn = 20, nscan = 100, odens = 5, chains = 1, gof = FALSE, verbose = FALSE)
	expect_true(all(fit$APM == 0))
	expect_true(all(is.finite(fit$BPM)) && any(fit$BPM != 0))
	fit2 = ame(d$Y, rvar = FALSE, cvar = FALSE, burn = 20, nscan = 100, odens = 5, chains = 1, gof = FALSE, verbose = FALSE)
	expect_true(all(fit2$APM == 0) && all(fit2$BPM == 0))
})

test_that("R62: the normal effects prior scale skips missing cells and falls back to the response variance", {
	set.seed(62)
	# one column actor: no column variance, so the row side alone sets the scale
	Y = matrix(rnorm(6), 6, 1)
	Y[2, 1] = NA
	s = lame:::.core_normal_effect_scale(Y, "rowmeans")
	expect_true(is.finite(s) && s > 0)
	# an all-missing column margin is a zero effect, not a missing scale
	Y2 = matrix(rnorm(24), 6, 4)
	Y2[, 2] = NA
	expect_true(is.finite(lame:::.core_normal_effect_scale(Y2, "rowmeans")))
	# a constant response: the variance floor, never NA
	expect_equal(lame:::.core_normal_effect_scale(matrix(1, 4, 4), "rowmeans"), 1e-12)
})

test_that("R65: the family alias note and the fast-route note have one wording on both entry points", {
	d = core_net(seed = 65)
	st = lame:::.lame_state
	note = function(expr) {
		msgs = character(0)
		withCallingHandlers(expr, message = function(m) {
			msgs <<- c(msgs, conditionMessage(m))
			invokeRestart("muffleMessage")
		})
		paste(msgs, collapse = "\n")
	}
	st$family_alias_msg_shown = NULL
	m_ame = note(ame(d$Y, family = "nrm", burn = 5, nscan = 10, odens = 5, gof = FALSE, verbose = FALSE))
	st$family_alias_msg_shown = NULL
	m_lame = note(lame(list(t1 = d$Y, t2 = d$Y), family = "nrm", burn = 5, nscan = 10, odens = 5, gof = FALSE, verbose = FALSE))
	expect_match(m_ame, "to avoid the alias message")
	expect_match(m_lame, "to avoid the alias message")
	a_ame = note(ame(d$Y, family = "normal", method = "als", nscan = 10, verbose = FALSE))
	a_lame = note(lame(list(t1 = d$Y, t2 = d$Y), family = "normal", method = "als", nscan = 10, verbose = FALSE))
	expect_match(a_ame, "is a setting of the sampler and is not used")
	expect_match(a_lame, "is a setting of the sampler and is not used")
})

test_that("R66: a logical rank is refused with the package's class on both entry points", {
	d = core_net(seed = 66)
	for (rr in c("R", "R_row", "R_col")) {
		a = list(d$Y, burn = 5, nscan = 10, odens = 5, gof = FALSE, verbose = FALSE)
		a[[rr]] = TRUE
		expect_error(do.call(ame, a), class = "lame_bad_argument")
		a[[1]] = list(t1 = d$Y, t2 = d$Y)
		expect_error(do.call(lame, a), class = "lame_bad_argument")
	}
	expect_error(lame:::.core_check_rank(TRUE, "R", 5), class = "lame_bad_argument")
	expect_error(lame:::.core_check_rank(1.5, "R", 5), class = "lame_bad_argument")
	expect_null(lame:::.core_check_rank(2L, "R", 5))
})

test_that("R63: one probit-moment prior for every binary sampler", {
	set.seed(63)
	pb = lame:::.lame_binary_probit_scale
	# a square two-mode slice keeps its diagonal, a one-mode network leaves it out
	Ysq = matrix(rbinom(100, 1, 0.3), 10, 10)
	expect_false(isTRUE(all.equal(pb(Ysq, one_mode = FALSE)$vscale, pb(Ysq, one_mode = TRUE)$vscale)))
	expect_identical(pb(Ysq), pb(Ysq, one_mode = TRUE))
	# coded by the most common value, so a dense network and its complement agree
	expect_equal(pb(1 - Ysq, one_mode = FALSE), pb(Ysq, one_mode = FALSE), tolerance = 1e-12)
	# sides of different length are scaled side by side
	Yr = matrix(rbinom(60, 1, 0.3), 6, 10)
	ybar = mean(Yr); E = (Yr - ybar) / dnorm(qnorm(ybar))
	expect_equal(pb(Yr, one_mode = FALSE)$vscale, mean(c(var(rowMeans(E)), var(colMeans(E)))))
	# one value: the unit scale and the base degrees of freedom
	expect_identical(pb(matrix(0, 5, 5), one_mode = FALSE), list(vscale = 1, vdfmlt = 1))

	# ame() two-mode reads it with the diagonal kept, on the most common value
	nm_r = paste0("r", 1:10); nm_c = paste0("c", 1:10)
	Yd = 1 * (matrix(rnorm(100), 10, 10) + outer(rnorm(10), rnorm(10), "+") > -0.8)
	dimnames(Yd) = list(nm_r, nm_c)
	f2 = ame(Yd, mode = "bipartite", family = "binary", burn = 5, nscan = 10, odens = 5, chains = 1, gof = FALSE, verbose = FALSE)
	sc = pb(Yd, one_mode = FALSE)
	expect_equal(f2$prior$Sab0, diag(2) * sc$vscale)
	expect_equal(f2$prior$eta0, round(4 * sc$vdfmlt))

	# lame() reads its first observed period the same way, square two-mode panels included
	Yp = list(t1 = Yd, t2 = Yd[, rev(nm_c)][, nm_c])
	fl = lame(Yp, mode = "bipartite", family = "binary", burn = 5, nscan = 10, odens = 5, chains = 1, gof = FALSE, verbose = FALSE)
	expect_equal(fl$prior$Sab0, diag(2) * sc$vscale)
	expect_equal(fl$prior$eta0, round(4 * sc$vdfmlt))

	# ame() one-mode takes it with or without a design column
	d = core_net(seed = 63, fam = "binary")
	f0 = ame(d$Y, family = "binary", intercept = FALSE, burn = 5, nscan = 10, odens = 5, chains = 1, gof = FALSE, verbose = FALSE)
	expect_equal(f0$prior$Sab0, diag(2) * pb(d$Y, one_mode = TRUE)$vscale)
})
