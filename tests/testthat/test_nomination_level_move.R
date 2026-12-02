# intercept-means ridge of bipartite ame() (.lame_nom_ridge_bip): exactness of the draw, and the fits of the
# families that use it

test_that('the ridge move of bipartite ame() leaves every predictor and the prior of the coefficients and levels unchanged', {
	skip_on_cran()
	set.seed(6603)
	nA = 7; nB = 5; va = 0.7; vb = 0.4
	iV0 = matrix(c(0.6, 0.2, 0.2, 0.9), 2)
	Lb = t(chol(solve(iV0)))
	reps = 15000
	f = function(beta, a, b) c(
		beta,
		beta^2,
		beta[1] * beta[2],
		mean(a),
		mean(a)^2,
		mean(b),
		mean(b)^2,
		a,
		a^2,
		b[1:2],
		beta[1] * mean(a),
		beta[1] * mean(b),
		mean(a) * mean(b),
		sum(a^2),
		sum(b^2)
	)
	d = NULL; worst = 0
	for (r in seq_len(reps)) {
		beta = drop(Lb %*% rnorm(2)); a = rnorm(nA, 0, sqrt(va)); b = rnorm(nB, 0, sqrt(vb))
		o = lame:::.lame_nom_ridge_bip(beta, a, b, iV0, va, vb)
		worst = max(worst, max(abs(outer(o$a, o$b, '+') + o$beta[1] - (outer(a, b, '+') + beta[1]))))
		expect_identical(o$beta[2], beta[2])
		d = rbind(d, f(o$beta, o$a, o$b) - f(beta, a, b))
	}
	expect_lt(worst, 1e-12)
	sdv = apply(d, 2, sd)
	z = colMeans(d) / (sdv / sqrt(reps))
	expect_lt(max(abs(z[sdv > 1e-12])), 4.6)
	# a margin outside the model is left alone
	a0 = rnorm(nA); b0 = rnorm(nB)
	o = lame:::.lame_nom_ridge_bip(c(0.3, -0.2), a0, b0, iV0, va, vb, rvar = FALSE)
	expect_identical(o$a, a0); expect_false(identical(o$b, b0)); expect_identical(o$calls, 1)
	o0 = lame:::.lame_nom_ridge_bip(c(0.3, -0.2), a0, b0, iV0, va, vb, rvar = FALSE, cvar = FALSE)
	expect_identical(o0$calls, 0)
})

test_that('bipartite ame() draws along the intercept-means ridge for the other families and records it', {
	skip_on_cran()
	set.seed(7720)
	nA = 14; nB = 9
	nms = list(sprintf('r%02d', seq_len(nA)), sprintf('c%02d', seq_len(nB)))
	x = array(rnorm(nA * nB), c(nA, nB, 1), dimnames = c(nms, list('x1')))
	eta = 0.4 + 0.4 * x[, , 1] + outer(rnorm(nA, 0, .6), rnorm(nB, 0, .6), '+')
	for (family in c('normal', 'poisson', 'ordinal')) {
		Y = switch(
			family,
			normal = eta + matrix(rnorm(nA * nB), nA),
			poisson = matrix(rpois(nA * nB, exp(eta - 0.3)), nA),
			ordinal = { z = eta + matrix(rnorm(nA * nB), nA); 0 + (z > 0.4) + (z > 1.4) }
		)
		dimnames(Y) = nms
		run = function(prior, ...) suppressMessages(suppressWarnings(ame(
			Y,
			Xdyad = x,
			family = family,
			mode = 'bipartite',
			R = 0,
			burn = 20,
			nscan = 60,
			odens = 5,
			seed = 3,
			verbose = FALSE,
			gof = FALSE,
			prior = prior,
			posterior_opts = list(save_ab = TRUE),
			...
		)))
		# the ordinal family fits without an intercept unless asked
		args = if (family == 'ordinal') list(intercept = TRUE) else list()
		on = do.call(run, c(list(list(actor_move_every = 2)), args))
		# Poisson and ordinal fits also run the level translations with the latent array (R/latent_translation_move.R),
		# recorded first; the ridge draws are the last field
		if (family == 'normal') {
			expect_identical(names(on$actor_move), c('visits', 'ridge_calls'))
			expect_equal(unname(on$actor_move), c(40, 40))
		} else {
			expect_identical(names(on$actor_move)[c(1L, length(on$actor_move))], c('visits', 'ridge_calls'))
			expect_equal(unname(on$actor_move[c('visits', 'ridge_calls')]), c(40, 40))
		}
		expect_true(all(is.finite(on$BETA)) && all(is.finite(on$VC)))
		expect_equal(unname(do.call(run, c(list(list()), args))$actor_move['ridge_calls']), 80)
		off = do.call(run, c(list(list(actor_move = FALSE)), args))
		expect_null(off$actor_move)
		never = do.call(run, c(list(list(actor_move_every = 10^6)), args))
		expect_identical(never$BETA, off$BETA); expect_identical(never$VC, off$VC); expect_identical(
			never$a_samples,
			off$a_samples
		)
	}
	# without an intercept there is no ridge; the ordinal fit runs the location draw of the translations
	expect_false('ridge_calls' %in% names(run(list(), intercept = FALSE)$actor_move))
})
