# binary fits of lame() and ame(): directed and symmetric, complete and absent-actor panels
skip_on_cran()

test_that('lame() runs binary fits on incomplete and symmetric panels', {
	skip_on_cran()
	set.seed(7305); nm = sprintf('a%02d', 1:9)
	# changing composition: the actors present differ across the three periods
	sets = list(1:8, c(2:9), c(1:7, 9))
	mk = function(s, sym) {
		y = matrix(rbinom(length(s)^2, 1, .15), length(s), dimnames = list(nm[s], nm[s]))
		if (sym) y[lower.tri(y)] = t(y)[lower.tri(y)]
		diag(y) = NA; y[nrow(y), ] = ifelse(is.na(y[nrow(y), ]), NA, 0); y[, nrow(y)] = ifelse(is.na(y[, nrow(y)]), NA, 0); y
	}
	for (sym in c(FALSE, TRUE)) {
		Y = lapply(sets, mk, sym = sym)
		# a symmetric fit needs a symmetric covariate
		X = lapply(sets, function(s) {
			x = matrix(rnorm(length(s)^2), length(s))
			if (sym) x = (x + t(x)) / 2
			array(x, c(length(s), length(s), 1), dimnames = list(nm[s], nm[s], 'x'))
		})
		run = function(dyn, R) suppressMessages(suppressWarnings(lame(
			Y,
			Xdyad = X,
			family = 'binary',
			R = R,
			symmetric = sym,
			dynamic_ab = dyn,
			burn = 20,
			nscan = 60,
			odens = 5,
			seed = 3,
			verbose = FALSE,
			plot = FALSE,
			gof = FALSE
		)))
		for (dyn in c(FALSE, TRUE)) for (R in c(0, 1)) {
			on = run(dyn, R)
			expect_true(all(is.finite(on$BETA)) && all(is.finite(on$VC)))
		}
	}
})

test_that('ame() runs binary fits, directed and symmetric, and refuses an unknown prior name', {
	skip_on_cran()
	set.seed(6012); n = 10; nm = sprintf('a%02d', 1:n)
	for (sym in c(FALSE, TRUE)) {
		Y = matrix(rbinom(n * n, 1, .15), n, dimnames = list(nm, nm))
		if (sym) Y[lower.tri(Y)] = t(Y)[lower.tri(Y)]
		diag(Y) = NA; Y[n, ] = ifelse(is.na(Y[n, ]), NA, 0); Y[, n] = ifelse(is.na(Y[, n]), NA, 0)
		Y[3, ] = NA; Y[, 3] = NA; Y[2, 5] = NA; if (sym) Y[5, 2] = NA
		xd = array(rnorm(n * n), c(n, n, 1), dimnames = list(nm, nm, 'x'))
		if (sym) { m = xd[, , 1]; m[lower.tri(m)] = t(m)[lower.tri(m)]; xd[, , 1] = m }
		fit = function(prior, R) suppressMessages(ame(
			Y,
			Xdyad = xd,
			family = 'binary',
			R = R,
			symmetric = sym,
			burn = 20,
			nscan = 60,
			odens = 5,
			seed = 3,
			verbose = FALSE,
			gof = FALSE,
			prior = prior
		))
		run = function(R) suppressWarnings(fit(list(), R))
		for (R in c(0, 2)) {
			on = run(R)
			expect_true(all(is.finite(on$BETA)) && all(is.finite(on$VC)))
		}
	}
	# the prior names are checked
	expect_error(fit(list(actor_moves = TRUE), 0), 'Unknown', class = 'lame_prior_unknown')
})

test_that('a default symmetric fit recovers a heterophilous dimension', {
	skip_on_cran()
	# the panel of test_symmetric_signed_start.R
	set.seed(1005); n = 18L; nt = 9L; nm = sprintf('c%02d', 1:n)
	a = rnorm(n, 0, 0.5); u = matrix(rnorm(n * 2L), n, 2L)
	EZ = -1 + outer(a, a, '+') + u %*% diag(c(1.2, -0.8)) %*% t(u)
	Y = lapply(seq_len(nt), function(t) {
		e = matrix(rnorm(n * n), n, n); e[lower.tri(e)] = t(e)[lower.tri(e)]
		y = 1 * (EZ + e > 0); diag(y) = NA; dimnames(y) = list(nm, nm); y
	})
	fit = lame(
		Y,
		family = 'binary',
		symmetric = TRUE,
		R = 2L,
		burn = 200L,
		nscan = 1000L,
		odens = 10L,
		seed = 12L,
		verbose = FALSE,
		plot = FALSE,
		gof = FALSE
	)
	expect_equal(sort(sign(diag(fit$L))), c(-1, 1))
	expect_gt(cor(EZ[upper.tri(EZ)], fit$EZ[[1]][upper.tri(EZ)]), 0.80)
})
