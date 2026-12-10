# actors seen on one side only, actors absent in some periods, empty periods, the fast route's drop

side_panel = function(n = 8, Tn = 3, bip = FALSE, seed = 43) {
	set.seed(seed)
	rn = if (bip) sprintf('r%02d', 1:n) else sprintf('a%02d', 1:n)
	cn = if (bip) sprintf('c%02d', 1:(n - 2)) else rn
	Y = lapply(1:Tn, function(t) {
		y = matrix(rnorm(length(rn) * length(cn)), length(rn), dimnames = list(rn, cn))
		if (!bip) diag(y) = NA
		y
	})
	X = lapply(1:Tn, function(t) array(rnorm(length(rn) * length(cn)), c(length(rn), length(cn), 1), dimnames = list(rn, cn, 'x')))
	list(Y = Y, X = X)
}

quick_lame = function(Y, X, ...) lame(
	Y,
	Xdyad = X,
	burn = 10,
	nscan = 40,
	odens = 2,
	seed = 5,
	chains = 1,
	gof = FALSE,
	verbose = FALSE,
	plot = FALSE,
	...
)

test_that('an actor observed only as receiver stays in the fit with one plain message', {
	d = side_panel()
	for (t in 1:3) d$Y[[t]][4, ] = NA
	expect_message(
		{ fit = quick_lame(d$Y, d$X, R = 1, family = 'normal') },
		'1 actor observed only as receiver in every period: a04'
	)
	expect_null(fit$dropped_actors)
	expect_true(all(is.finite(fit$APM)))
	expect_true('a04' %in% names(fit$APM))
	expect_message(
		ame(d$Y[[1]], Xdyad = d$X[[1]], burn = 10, nscan = 40, odens = 2, seed = 5, chains = 1, gof = FALSE, verbose = FALSE),
		'1 actor observed only as receiver: a04'
	)
})

test_that('the draw of an unobserved side matches the joint distribution', {
	skip_on_cran()
	z = jd_z(list(side = 'one', family = 'normal', R = 1, pattern = 'sender'), 9301L, 200L, 100L, 5L)
	expect_lt(max(abs(z)), jd_bound, label = names(z)[which.max(abs(z))])
})

# the messages and warnings of a call, and its value
conditions_of = function(expr) {
	said = character(0)
	value = withCallingHandlers(
		expr,
		message = function(m) { said <<- c(said, conditionMessage(m)); invokeRestart('muffleMessage') },
		warning = function(w) { said <<- c(said, conditionMessage(w)); invokeRestart('muffleWarning') }
	)
	list(value = value, said = said)
}

test_that('absent periods, an empty period and two-mode absences fit with nothing said about them', {
	about = 'no non-missing|fully-unobserved|pooled with the prior|cannot proceed|observed only|left out'
	d = side_panel(Tn = 4)
	for (t in 1:2) { d$Y[[t]][3, ] = NA; d$Y[[t]][, 3] = NA }
	d$Y[[4]][] = NA
	yb = lapply(d$Y, function(y) 1 * (y > 0))
	one = conditions_of(quick_lame(yb, d$X, R = 1, family = 'binary'))
	expect_false(any(grepl(about, one$said)))
	b = side_panel(bip = TRUE)
	for (t in 1:2) b$Y[[t]][2, ] = NA
	yb = lapply(b$Y, function(y) 1 * (y > 0))
	two = conditions_of(quick_lame(yb, b$X, R = 1, family = 'binary', mode = 'bipartite'))
	expect_false(any(grepl(about, two$said)))
	expect_true(all(is.finite(two$value$BETA)))
})

test_that('the fast route leaves out an actor with no observed cell and fits the reduced data exactly', {
	d = side_panel()
	for (t in 1:3) { d$Y[[t]][3, ] = NA; d$Y[[t]][, 3] = NA }
	keep = function(l) lapply(l, function(x) if (length(dim(x)) == 3L) x[-3, -3, , drop = FALSE] else x[-3, -3, drop = FALSE])
	# the panel is noise, so the rank-1 column carries no product and is retired with a warning
	expect_warning(
		expect_message(
			{ with_empty = lame_als(d$Y, Xdyad = d$X, R = 1, verbose = FALSE) },
			'1 actor with no observed cell in any period left out of the fit'
		),
		class = 'lame_als_retirement'
	)
	expect_warning(
		{ reduced = lame_als(keep(d$Y), Xdyad = keep(d$X), R = 1, verbose = FALSE) },
		class = 'lame_als_retirement'
	)
	expect_identical(with_empty$dropped_actors, 'a03')
	expect_identical(coef(with_empty), coef(reduced))
	expect_identical(vcov(with_empty), vcov(reduced))
	expect_false('a03' %in% names(with_empty$a))
	expect_output(print(with_empty), 'Left out \\(no observed cell\\): a03')
	expect_warning(
		expect_message(
			{ one = ame_als(d$Y[[1]], Xdyad = d$X[[1]], R = 1, verbose = FALSE) },
			'left out of the fit: a03'
		),
		class = 'lame_als_retirement'
	)
	expect_identical(one$dropped_actors, 'a03')
})

test_that("a two-mode period with no observed cell starts without a warning", {
	skip_on_cran()
	set.seed(31)
	nr = 8; nc = 6
	Y = lapply(1:3, function(t) matrix(rpois(nr * nc, 2), nr, nc, dimnames = list(sprintf("r%02d", 1:nr), sprintf("c%02d", 1:nc))))
	Y[[2]][] = NA
	for (fam in c("ordinal", "poisson")) {
		w = character()
		fit = withCallingHandlers(
			suppressMessages(lame(Y, family = fam, mode = "bipartite", R = 0, burn = 20, nscan = 40, odens = 5,
				seed = 1, verbose = FALSE, gof = FALSE, plot = FALSE)),
			warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") }
		)
		expect_identical(w, character(), info = fam)
		expect_true(all(is.finite(fit$BETA)), info = fam)
	}
})
