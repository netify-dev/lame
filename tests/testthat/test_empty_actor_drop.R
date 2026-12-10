# ame() and lame() leave out an actor with no observed cell and fit the reduced data

empty_panel = function(n = 8, Tn = 3, bip = FALSE, seed = 41) {
	set.seed(seed)
	rn = if (bip) sprintf('r%02d', 1:n) else sprintf('a%02d', 1:n)
	cn = if (bip) sprintf('c%02d', 1:(n - 2)) else rn
	Y = lapply(1:Tn, function(t) {
		y = matrix(rnorm(length(rn) * length(cn)), length(rn), dimnames = list(rn, cn))
		if (!bip) diag(y) = NA
		y
	})
	X = lapply(1:Tn, function(t) array(rnorm(length(rn) * length(cn)), c(length(rn), length(cn), 1), dimnames = list(rn, cn, 'x')))
	W = lapply(1:Tn, function(t) matrix(rnorm(length(rn)), ncol = 1, dimnames = list(rn, 'w')))
	list(Y = Y, X = X, W = W)
}

short_lame = function(Y, X, W = NULL, ...) suppressWarnings(lame(
	Y,
	Xdyad = X,
	Xrow = W,
	Xcol = W,
	burn = 10,
	nscan = 40,
	odens = 2,
	seed = 5,
	chains = 1,
	gof = FALSE,
	verbose = FALSE,
	plot = FALSE,
	...
))

test_that('lame() leaves out an actor with no observed cell and fits the reduced panel exactly', {
	d = empty_panel()
	for (t in 1:3) { d$Y[[t]][3, ] = NA; d$Y[[t]][, 3] = NA }
	keep = function(l) lapply(l, function(x) if (length(dim(x)) == 3L) x[-3, -3, , drop = FALSE] else x[-3, -3, drop = FALSE])
	expect_message(
		{ with_empty = short_lame(d$Y, d$X, family = 'normal') },
		'1 actor with no observed cell in any period left out of the fit'
	)
	reduced = suppressMessages(short_lame(keep(d$Y), keep(d$X), family = 'normal'))
	expect_identical(with_empty$dropped_actors, 'a03')
	expect_identical(with_empty$BETA, reduced$BETA)
	expect_identical(with_empty$VC, reduced$VC)
	expect_null(reduced$dropped_actors)
	expect_false('a03' %in% names(with_empty$APM))
	expect_output(print(with_empty), 'Left out \\(no observed cell\\): a03')
	expect_output(print(summary(with_empty)), 'Left out \\(no observed cell\\): a03')
})

test_that('a node covariate missing for an actor in every period, as sender and receiver, leaves the actor out', {
	d = empty_panel()
	for (t in 1:3) d$W[[t]][5, 1] = NA
	expect_message(
		{ fit = short_lame(d$Y, d$X, d$W, family = 'normal') },
		'left out of the fit'
	)
	expect_identical(fit$dropped_actors, 'a05')
	# a sender never observed but a receiver observed stays in the fit
	d = empty_panel()
	for (t in 1:3) d$Y[[t]][4, ] = NA
	fit = suppressMessages(short_lame(d$Y, d$X, family = 'normal'))
	expect_null(fit$dropped_actors)
	expect_true('a04' %in% names(fit$APM))
})

test_that('ame() leaves out empty actors, bipartite binary included, and matches the reduced network', {
	d = empty_panel(bip = TRUE)
	Y = 1 * (d$Y[[1]] > 0)
	X = d$X[[1]]
	Y[2, ] = NA
	Y[, 4] = NA
	fit_ame = function(Y, X) suppressWarnings(ame(
		Y,
		Xdyad = X,
		family = 'binary',
		mode = 'bipartite',
		burn = 10,
		nscan = 40,
		odens = 2,
		seed = 5,
		chains = 1,
		gof = FALSE,
		verbose = FALSE
	))
	expect_message({ with_empty = fit_ame(Y, X) }, '2 actors with no observed cell left out')
	reduced = suppressMessages(fit_ame(Y[-2, -4], X[-2, -4, , drop = FALSE]))
	expect_identical(with_empty$dropped_actors, list(row = 'r02', col = 'c04'))
	expect_identical(with_empty$BETA, reduced$BETA)
	expect_identical(with_empty$VC, reduced$VC)
	expect_output(print(with_empty), '1 row actor and 1 column actor')
})
