library(lame)

# each numerical failure or fallback is computed exactly, counted, or surfaced with its message;
# every test forces its path

rr_panel = function(n = 8, Tt = 3, binary = FALSE, seed = 1) {
	set.seed(seed)
	nm = paste0('a', seq_len(n))
	lapply(seq_len(Tt), function(t) {
		y = matrix(rnorm(n * n), n, n, dimnames = list(nm, nm))
		if (binary) y = 1 * (y > 0)
		diag(y) = NA
		y
	})
}

test_that('pooled diagnostics that cannot be computed warn with the error', {
	skip_on_cran()
	local_mocked_bindings(.lame_chains_diagnose = function(...) stop('injected diagnostics failure'), .package = 'lame')
	Y = rr_panel()[[1]]
	w = expect_warning(
		fit <- ame(Y, R = 0, family = 'normal', burn = 10, nscan = 20, odens = 2, verbose = FALSE, gof = FALSE, chains = 2),
		class = 'lame_diagnostics_unavailable'
	)
	expect_match(conditionMessage(w), 'injected diagnostics failure')
	expect_null(fit$diagnostics)
})

test_that('a separation check that cannot run says so', {
	local_mocked_bindings(reconstruct_EZ = function(...) stop('injected predictor failure'), .package = 'lame')
	w = expect_warning(
		lame:::.lame_separation_check(list(family = 'binary')),
		class = 'lame_separation_unchecked'
	)
	expect_match(conditionMessage(w), 'injected predictor failure')
})

test_that('a bipartite linear predictor that cannot be formed warns instead of vanishing', {
	local_mocked_bindings(get_EZ_bip_cpp = function(...) stop('injected assembly failure'), .package = 'lame')
	nA = 3L; nB = 2L; Tt = 2L
	rn = paste0('r', 1:nA); cn = paste0('c', 1:nB)
	X = lapply(1:Tt, function(t) array(1, c(nA, nB, 1), dimnames = list(rn, cn, 'intercept')))
	args = list(
		APS = setNames(numeric(nA), rn), BPS = setNames(numeric(nB), cn),
		UVPS = matrix(NA_real_, nA, nB), YPS = array(0, c(nA, nB, Tt)),
		BETA = matrix(0.1, 4, 1, dimnames = list(NULL, 'intercept')),
		VC = matrix(1, 4, 3, dimnames = list(NULL, c('va', 'vb', 've'))), GOF = NULL, Xlist = X,
		actorByYr = rep(list(rn), Tt), colActorByYr = rep(list(cn), Tt), start_vals = NULL,
		symmetric = FALSE, tryErrorChecks = list(), bip = TRUE, family = 'normal',
		nA = nA, nB = nB, n_time = Tt, G = diag(1)
	)
	w = expect_warning(fit <- do.call(lame:::get_fit_object, args), class = 'lame_ez_unavailable')
	expect_match(conditionMessage(w), 'injected assembly failure')
	expect_null(fit$EZ)
})

# a non-finite state stops the fit with the count of such sweeps (lame_sampler_failure)
core_nonfinite = function(k) {
	real = lame:::.ame_core_run
	function(dat, prior, init, ctl) {
		out = real(dat, prior, init, ctl)
		out$health[["nonfinite_state"]] = k
		out
	}
}

test_that('a bipartite dynamic position state that is not finite aborts with the count of sweeps', {
	local_mocked_bindings(.ame_core_run = core_nonfinite(3), .package = 'lame')
	set.seed(3)
	Y = lapply(1:3, function(t) matrix(rnorm(6 * 5), 6, 5, dimnames = list(paste0('r', 1:6), paste0('c', 1:5))))
	e = expect_error(
		suppressWarnings(lame(
			Y, family = 'normal', mode = 'bipartite', R_row = 1, R_col = 1, dynamic_uv = TRUE,
			burn = 5, nscan = 10, odens = 1, verbose = FALSE, gof = FALSE, chains = 1
		)),
		class = 'lame_sampler_failure'
	)
	msg = gsub('[[:space:]]+', ' ', conditionMessage(e))
	expect_match(msg, 'non-finite in 3 of 15 sweeps')
	expect_match(msg, 'No fit is returned')
})

test_that('a non-finite additive level draw is a counted failure, never a silent zero', {
	skip_on_cran()
	# moving effects on the compiled sampler: a non-finite path stops the fit
	local_mocked_bindings(.ame_core_run = core_nonfinite(1), .package = 'lame')
	e = expect_error(
		suppressWarnings(lame(rr_panel(), R = 0, family = 'normal', dynamic_ab = TRUE, burn = 5, nscan = 10, odens = 1, verbose = FALSE, gof = FALSE, chains = 1)),
		class = 'lame_sampler_failure'
	)
	expect_match(gsub('[[:space:]]+', ' ', conditionMessage(e)), 'non-finite in 1 of 15 sweeps')
})

test_that('the binary latent draw is exact far in the tails, in ame() and lame(), with nothing to fall back on', {
	skip_on_cran()
	# a covariate that separates the ties puts latent cells far in the tails
	Yb = rr_panel(binary = TRUE)
	X = lapply(Yb, function(y) { x = 40 * (2 * y - 1); x[is.na(x)] = 0; array(x, c(dim(y), 1), dimnames = c(dimnames(y), list('sep'))) })
	fa = suppressWarnings(ame(Yb[[1]], Xdyad = X[[1]], R = 0, family = 'binary', burn = 5, nscan = 10, odens = 1, verbose = FALSE, gof = FALSE, chains = 1))
	expect_true(all(is.finite(fa$BETA)) && all(is.finite(fa$YPM[!is.na(Yb[[1]])])))
	fl = suppressWarnings(lame(Yb, Xdyad = X, R = 0, family = 'binary', burn = 5, nscan = 10, odens = 1, verbose = FALSE, gof = FALSE, chains = 1))
	expect_true(all(is.finite(fl$BETA)))
	expect_true(all(fl$sampler_health$numerical_failures == 0))
})

test_that('lame_multi issues each panel\'s warnings once, under the panel name', {
	real_lame = lame
	local_mocked_bindings(lame = function(...) {
		warning('panel issue {braces}')
		warning('panel issue {braces}')
		suppressWarnings(real_lame(...))
	}, .package = 'lame')
	Y = rr_panel(n = 6, Tt = 2)
	X = lapply(Y, function(y) array(rnorm(length(y)), c(dim(y), 1), dimnames = c(dimnames(y), list('x'))))
	ws = list()
	withCallingHandlers(
		lame_multi(list(east = Y, west = Y), list(X, X), R = 0, family = 'normal', burn = 5, nscan = 10, odens = 1, verbose = FALSE, gof = FALSE, chains = 1),
		warning = function(w) {
			ws[[length(ws) + 1L]] <<- w
			invokeRestart('muffleWarning')
		}
	)
	panel_ws = Filter(function(w) inherits(w, 'lame_multi_panel_warning'), ws)
	expect_length(panel_ws, 2L)
	expect_match(conditionMessage(panel_ws[[1]]), 'east')
	expect_match(conditionMessage(panel_ws[[2]]), 'west')
	expect_match(conditionMessage(panel_ws[[1]]), 'panel issue {braces}', fixed = TRUE)
	expect_length(panel_ws[[1]]$warnings, 2L)
})

test_that('a constant covariate is the intercept\'s and indicators of every period take its place', {
	set.seed(11); n = 8; Tt = 3; rn = paste0('a', 1:n)
	x1 = lapply(1:Tt, function(t) matrix(rnorm(n * n), n, n))
	X = lapply(1:Tt, function(t) array(c(x1[[t]], rep(1, n * n)), c(n, n, 2), dimnames = list(rn, rn, c('x1', 'const'))))
	Y = lapply(1:Tt, function(t) { y = 0.5 * x1[[t]] + matrix(rnorm(n * n), n, n); diag(y) = NA; dimnames(y) = list(rn, rn); y })
	# the constant covariate is the intercept's (dropped, its effect reported as `intercept`): the fit without it
	one = function(x) suppressMessages(suppressWarnings(lame(Y, Xdyad = x, family = 'normal', R = 0, dynamic_ab = TRUE, burn = 5, nscan = 10, odens = 1, verbose = FALSE, gof = FALSE, chains = 1)))
	fit = one(X); fit0 = one(lapply(X, function(x) x[, , 'x1', drop = FALSE]))
	expect_s3_class(fit, 'lame')
	expect_identical(colnames(fit$BETA), c('intercept', 'x1_dyad'))
	expect_identical(fit$BETA, fit0$BETA)
	expect_identical(fit$dynamic_intercept_from_ab, fit0$dynamic_intercept_from_ab)
	# indicators of every period span the constant and take the intercept's place, with the message
	Xp = lapply(1:Tt, function(t) array(c(x1[[t]], sapply(1:Tt, function(k) rep(as.numeric(k == t), n * n))), c(n, n, 1 + Tt), dimnames = list(rn, rn, c('x1', paste0('p', 1:Tt)))))
	expect_message(fp <- suppressWarnings(lame(Y, Xdyad = Xp, family = 'normal', R = 0, burn = 5, nscan = 10, odens = 1, verbose = FALSE, gof = FALSE, chains = 1)), class = 'lame_intercept_collinear')
	expect_identical(colnames(fp$BETA), c('x1_dyad', paste0('p', 1:Tt, '_dyad')))
})

test_that('a design collinear beyond what the cross products resolve is refused, a nearly collinear one is fitted', {
	check = lame:::.lame_check_design_rank
	set.seed(2); n = 10
	x1 = matrix(rnorm(n * n), n, n); y = matrix(rnorm(n * n), n, n); diag(y) = NA
	arr = function(e) array(c(x1, x1 + e * matrix(rnorm(n * n), n, n)), c(n, n, 2), dimnames = list(NULL, NULL, c('a', 'b')))
	e = expect_error(check(arr(1e-8), y), class = 'lame_design_rank')
	expect_match(conditionMessage(e), 'numerically rank-deficient')
	expect_identical(e$aliased, 'b')
	e = expect_error(check(arr(0), y), class = 'lame_design_rank')
	expect_match(conditionMessage(e), 'exactly rank-deficient')
	expect_null(check(arr(1e-5), y))
})

test_that('the ALS solvers abort on a system they cannot decompose, with the error', {
	e = expect_error(lame:::.ae_safe_solve(matrix(NaN, 2, 2), c(1, 1)), class = 'lame_als_numerical')
	e = expect_error(lame:::.lda_safe_pinv(matrix(NaN, 2, 2)), class = 'lame_als_numerical')
	# an empty system has the empty solution
	expect_identical(lame:::.ae_safe_solve(matrix(0, 0, 0), numeric(0)), numeric(0))
	expect_identical(dim(lame:::.lda_safe_pinv(matrix(0, 0, 0))), c(0L, 0L))
})

test_that('a part of an ALS fit that cannot be computed is named in a warning and on the fit', {
	local_mocked_bindings(.ae_eb_evidence_core = function(...) stop('injected evidence failure'), .package = 'lame')
	Y = rr_panel(n = 12, Tt = 1)[[1]]
	w = expect_warning(fit <- ame_als(Y, R = 0, family = 'normal', verbose = FALSE), class = 'lame_als_numerical_fallback')
	expect_match(conditionMessage(w), 'injected evidence failure')
	expect_true('eb_evidence' %in% names(fit$numerical_failures))
	# an exact fallback is counted on the fit of the outermost call
	expect_true(lame:::.ae_notes_open())
	lame:::.ae_note_fallback('pair_rho_start')
	inner = lame:::.ae_notes_isolated({
		top = lame:::.ae_notes_open()
		lame:::.ae_note_fallback('inner_site')
		lame:::.ae_notes_attach(list(), top)
	})
	expect_equal(inner$exact_fallbacks, c(inner_site = 1))
	out = lame:::.ae_notes_attach(list(), TRUE)
	expect_equal(out$exact_fallbacks, c(pair_rho_start = 1))
})

test_that('a moving ALS intercept takes each period\'s mean of the effects, as the samplers do', {
	skip_on_cran()
	set.seed(5); n = 12; Tt = 4; rn = sprintf('r%02d', 1:n)
	al = rnorm(n, 0, 0.5)
	Y = lapply(1:Tt, function(t) {
		al <<- 0.8 * al + rnorm(n, 0, 0.3)
		y = -0.3 + outer(al, al, '+') + matrix(rnorm(n * n), n, n); diag(y) = NA; dimnames(y) = list(rn, rn); y
	})
	fit = suppressWarnings(lame(Y, family = 'normal', R = 0, dynamic_ab = TRUE, method = 'als', verbose = FALSE))
	expect_lt(max(abs(colMeans(fit$a_dynamic))), 1e-10)
	expect_lt(max(abs(colMeans(fit$b_dynamic))), 1e-10)
	expect_equal(dim(fit$eb$centre_path), c(2L, Tt))
	expect_true(all(is.finite(fit$eb$se_path['intercept', ])))
	expect_equal(predict(fit, type = 'link'), fit$EZ)
})

test_that('a static lame_als intercept is that of the centred effects, an ame_als one the population intercept', {
	set.seed(6); n = 15
	a = rnorm(n, 0, 0.7); b = rnorm(n, 0, 0.7)
	Y = lapply(1:3, function(t) { y = 0.2 + outer(a, b, '+') + matrix(rnorm(n * n), n, n); diag(y) = NA; y })
	fl = suppressWarnings(lame_als(Y, R = 0, family = 'normal', verbose = FALSE))
	expect_lt(abs(mean(fl$a)), 1e-10)
	expect_lt(abs(mean(fl$b)), 1e-10)
	fa = suppressWarnings(ame_als(Y[[1]], R = 0, family = 'normal', verbose = FALSE))
	# the population intercept carries the variance of the mean actor effects, the centred one does not
	pop = sqrt((fa$VC[['va']] + fa$VC[['vb']]) / n)
	expect_gt(fa$eb$se[['intercept']], 0.7 * pop)
	expect_lt(fl$eb$se[['intercept']], 0.5 * pop)
	# the predictor is unchanged by the centring
	ez = fl$coefficients[['intercept']] + outer(fl$a, fl$b, '+')
	expect_equal(unname(ez[row(ez) != col(ez)]), unname(fl$EZ[[1]][row(ez) != col(ez)]), tolerance = 1e-8)
})
