skip_on_cran()

.capture_sampler_health_messages = function(expr) {
	warnings = messages = character()
	value = withCallingHandlers(
		expr,
		warning = function(e) { warnings <<- c(warnings, conditionMessage(e)); invokeRestart('muffleWarning') },
		message = function(e) { messages <<- c(messages, conditionMessage(e)); invokeRestart('muffleMessage') }
	)
	list(value = value, warnings = warnings, messages = messages)
}

test_that('a few numerical errors cannot be hidden by many valid bound rejections', {
	h = .lame_sampler_health(list(UV = 101L, G = 200L, beta = 1L), 100L, 199L)
	expect_identical(h$numerical_failures, c(1, 1, 1))
	expect_identical(h$prior_bound_rejections, c(100, 199, 0))
	e = expect_error(.lame_report_sampler_health(h, 100000L), class = 'lame_sampler_failure')
	expect_true(
		all(vapply(c('UV', 'G', 'beta'), function(nm) grepl(nm, conditionMessage(e), fixed = TRUE), logical(1)))
	)
	expect_identical(e$health, h)
	expect_error(.lame_sampler_health(list(UV = 1L), 2L), 'Invalid sampler')
})

test_that('valid prior-bound rejections and zero counts are not failures and say nothing while fitting', {
	h = .lame_sampler_health(list(UV = 3L, G = 7L, beta = 0L), 3L, 7L)
	a = .capture_sampler_health_messages(.lame_report_sampler_health(h, 10L))
	expect_length(a$warnings, 0L); expect_length(a$messages, 0L); expect_true(all(h$numerical_failures == 0))
	z = .capture_sampler_health_messages(.lame_report_sampler_health(
		.lame_sampler_health(list(UV = 0L, G = 0L, beta = 0L)),
		10L
	))
	expect_length(z$warnings, 0L); expect_length(z$messages, 0L)
	# the summary states the rejections as a property when they are on one percent or more of the sweeps
	line = lame:::.lame_bound_share_line(list(sampler_health = h, sampler_health_iterations = 10L))
	expect_match(line, 'prior\\$uv_max_abs'); expect_match(line, 'prior\\$G_max'); expect_match(line, '30%')
	expect_match(line, 'Metropolis rejection')
	expect_null(lame:::.lame_bound_share_line(list(sampler_health = h, sampler_health_iterations = 10000L)))
	expect_null(lame:::.lame_bound_share_line(list()))
})

.health_fit_data = function() {
	set.seed(316924)
	lapply(
		1:2,
		function(t) matrix(
			rnorm(30),
			6L,
			5L,
			dimnames = list(paste0('r', 1:6), paste0('c', 1:5))
		)
	)
}

# compiled sampler of moving bipartite positions: errors and non-finite states stop the fit
test_that('a caught native sampler error aborts the fit and carries its counts', {
	real = lame:::.ame_core_run
	local_mocked_bindings(.ame_core_run = function(...) stop('injected native failure'), .package = 'lame')
	expect_error(
		lame(
			Y = .health_fit_data(),
			mode = 'bipartite',
			R = 1L,
			family = 'normal',
			dynamic_uv = TRUE,
			burn = 0L,
			nscan = 10L,
			odens = 1L,
			verbose = FALSE,
			gof = FALSE,
			seed = 29164L,
			chains = 1L
		),
		'injected native failure'
	)
	local_mocked_bindings(.ame_core_run = function(dat, prior, init, ctl) {
		out = real(dat, prior, init, ctl)
		out$health[['nonfinite_state']] = 2
		out
	}, .package = 'lame')
	e = expect_error(
		lame(
			Y = .health_fit_data(),
			mode = 'bipartite',
			R = 1L,
			family = 'normal',
			dynamic_uv = TRUE,
			burn = 0L,
			nscan = 10L,
			odens = 1L,
			verbose = FALSE,
			gof = FALSE,
			seed = 29164L,
			chains = 1L
		),
		class = 'lame_sampler_failure'
	)
	expect_match(gsub('[[:space:]]+', ' ', conditionMessage(e)), 'non-finite in 2 of 10 sweeps')
	expect_identical(e$health[['nonfinite_state']], 2)
})

# sweeps whose position path leaves prior$uv_max_abs are counted and reported
test_that('actual bounded Gaussian proposals have exact separate fit counts', {
	real = lame:::.ame_core_run
	visits = 0
	local_mocked_bindings(.ame_core_run = function(dat, prior, init, ctl) {
		out = real(dat, prior, init, ctl)
		visits <<- out$moves[['uv_rail']]
		out
	}, .package = 'lame')
	a = .capture_sampler_health_messages(lame(
		Y = .health_fit_data(),
		mode = 'bipartite',
		R = 1L,
		family = 'normal',
		dynamic_uv = TRUE,
		burn = 0L,
		nscan = 20L,
		odens = 1L,
		prior = list(uv_max_abs = .05),
		verbose = FALSE,
		gof = FALSE,
		seed = 29164L,
		chains = 1L
	))
	f = a$value; h = f$sampler_health
	expect_gt(visits, 0)
	expect_equal(h$prior_bound_rejections[h$step == 'UV'], visits)
	expect_equal(f$tryErrorChecks$UV, visits)
	expect_equal(h$numerical_failures[h$step == 'UV'], 0)
	expect_false(any(grepl('Numerical sampling failures', a$warnings, fixed = TRUE)))
})

test_that('pooled fits retain a failure from a later chain and sum bound counts', {
	make = function(uv, g, uv_bound, g_bound, iters) structure(list(
		BETA = matrix(1:8, ncol = 1),
		VC = matrix(1:8, ncol = 1),
		tryErrorChecks = list(UV = uv, G = g),
		sampler_health = .lame_sampler_health(list(UV = uv, G = g), uv_bound, g_bound),
		sampler_health_iterations = iters,
		uv_split_move = c(visits = 10, moved = 5)
	), class = "ame")
	a = make(2L, 0L, 2L, 0L, 20L); b = make(3L, 4L, 2L, 4L, 40L)
	# two chains, not one chain twice
	b$BETA = b$BETA + 1L; b$VC = b$VC + 1L
	f = combine_ame_chains(list(a, b), diagnostics = FALSE)
	expect_equal(f$sampler_health$numerical_failures, c(1, 0))
	expect_equal(f$sampler_health$prior_bound_rejections, c(4, 4))
	expect_equal(f$tryErrorChecks, list(UV = 5, G = 4))
	expect_equal(f$refusal_share, c(UV = 5 / 60, G = 4 / 60))
	expect_equal(f$sampler_health_iterations, 60)
	# the counts of a move add up over the chains (R250); each chain keeps its own in the records
	expect_identical(f$uv_split_move, a$uv_split_move + b$uv_split_move)
	expect_identical(f$sampler_diagnostics_by_chain[[2L]]$uv_split_move, b$uv_split_move)
	b$sampler_health = NULL
	legacy = combine_ame_chains(list(a, b), diagnostics = FALSE)
	expect_null(legacy$sampler_health)
	expect_identical(legacy$sampler_diagnostics_by_chain[[1L]]$sampler_health, a$sampler_health)
	expect_equal(legacy$tryErrorChecks, list(UV = 5, G = 4))
})

.separation_fit = function(eta, family = 'binary', R = 2L) {
	n = 6L; nt = 2L; nm = as.character(1:n)
	EZ = lapply(seq_len(nt), function(t) {
		m = matrix(eta[t], n, n, dimnames = list(nm, nm)); diag(m) = NA; m })
	Y = array(1, c(n, n, nt), dimnames = list(nm, nm, NULL))
	for (t in seq_len(nt)) diag(Y[, , t]) = NA
	list(family = family, R = R, EZ = EZ, YPM = EZ, Y = Y)
}

test_that('a binary fit with a saturated linear predictor warns of separation', {
	a = .capture_sampler_health_messages(.lame_separation_check(.separation_fit(c(0.5, 12))))
	expect_equal(a$value, 0.5)
	expect_length(a$warnings, 1L)
	expect_match(a$warnings, 'separated')
	expect_match(a$warnings, 'smaller', fixed = TRUE)
	r0 = .capture_sampler_health_messages(.lame_separation_check(.separation_fit(c(-12, -12), R = 0L)))
	expect_match(r0$warnings, 'all present or all absent', fixed = TRUE)
})

test_that('ordinary binary and non-binary fits do not warn of separation', {
	a = .capture_sampler_health_messages(.lame_separation_check(.separation_fit(c(-3, 4))))
	expect_equal(a$value, 0); expect_length(a$warnings, 0L)
	b = .capture_sampler_health_messages(.lame_separation_check(.separation_fit(c(20, 20), family = 'normal')))
	expect_length(b$warnings, 0L)
	# unobserved cells do not count toward the share
	f = .separation_fit(c(0.5, 12)); f$Y[, , 2] = NA
	expect_length(.capture_sampler_health_messages(.lame_separation_check(f))$warnings, 0L)
})

# a fit that stores its design and coefficient draws, as lame() does: predictor = 0.1 + slope * x + extra
.separation_design_fit = function(slope, x_fun, extra = 0, n = 30L, nt = 2L) {
	set.seed(5)
	nm = sprintf('a%02d', seq_len(n))
	Xlist = lapply(seq_len(nt), function(t) {
		x = array(1, c(n, n, 2L), dimnames = list(nm, nm, c('intercept', 'x_dyad')))
		x[, , 2] = x_fun(n)
		x
	})
	EZ = lapply(Xlist, function(x) { m = 0.1 + slope * x[, , 2] + extra; diag(m) = NA; m })
	Y = array(1, c(n, n, nt), dimnames = list(nm, nm, NULL))
	for (t in seq_len(nt)) diag(Y[, , t]) = NA
	BETA = matrix(c(0.1, slope), 4L, 2L, byrow = TRUE, dimnames = list(NULL, c('intercept', 'x_dyad')))
	list(family = 'binary', R = 0L, symmetric = FALSE, EZ = EZ, YPM = EZ, Y = Y, Xlist = Xlist, BETA = BETA)
}

test_that('a predictor that covariates with determined slopes carry beyond the cut is not separation', {
	wide = function(n) matrix(rnorm(n * n, 0, 3), n, n)
	f = .separation_design_fit(1.5, wide)
	expect_gt(mean(abs(unlist(f$EZ)) > 8, na.rm = TRUE), 0.05)
	a = .capture_sampler_health_messages(.lame_separation_check(f))
	expect_equal(a$value, 0); expect_length(a$warnings, 0L)
	# without the stored design the same predictor is flagged
	f$Xlist = NULL
	expect_length(.capture_sampler_health_messages(.lame_separation_check(f))$warnings, 1L)
	# a saturated block the covariates do not account for is still separation
	block = matrix(0, 30L, 30L); block[1:12, 1:12] = 12
	b = .capture_sampler_health_messages(.lame_separation_check(.separation_design_fit(1.5, wide, extra = block)))
	expect_gte(b$value, 0.05)
	expect_match(b$warnings, 'beyond what the covariates account for', fixed = TRUE)
	# an indicator met only on saturated dyads has no determined slope
	dummy = function(n) { m = matrix(0, n, n); m[1:12, 1:12] = 1; m }
	d = .capture_sampler_health_messages(.lame_separation_check(.separation_design_fit(12, dummy)))
	expect_gte(d$value, 0.05); expect_match(d$warnings, 'separated')
})

test_that('the shipped binary panel fits without a separation warning', {
	skip_on_cran()
	data(YX_bin_list, package = 'lame', envir = environment())
	Yb = lapply(YX_bin_list$Y, function(y) 1 * (y > 0))
	expect_no_warning(
		suppressMessages(lame(
			Yb,
			Xdyad = YX_bin_list$X,
			family = 'binary',
			R = 0,
			burn = 15,
			nscan = 60,
			odens = 5,
			chains = 1,
			verbose = FALSE,
			plot = FALSE,
			gof = FALSE
		)),
		class = 'lame_separation'
	)
})

test_that('separation share matches actors by name when the actor set changes', {
	nm = as.character(1:6)
	Y = array(1, c(6L, 6L, 2L), dimnames = list(nm, nm, NULL))
	for (t in 1:2) diag(Y[, , t]) = NA
	Y[6, , 2] = NA; Y[, 6, 2] = NA # actor 6 absent in period 2
	Y[1, 2, 2] = NA # one missing cell among present actors
	e1 = matrix(0, 6L, 6L, dimnames = list(nm, nm)); diag(e1) = NA
	e2 = matrix(0, 5L, 5L, dimnames = list(nm[1:5], nm[1:5])); diag(e2) = NA
	e2['1', '2'] = 20 # saturated only at the missing cell
	f = list(family = 'binary', R = 2L, EZ = list(e1, e2), YPM = list(e1, e2), Y = Y)
	a = .capture_sampler_health_messages(.lame_separation_check(f))
	expect_equal(a$value, 0)
	expect_length(a$warnings, 0L)
})
