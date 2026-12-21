library(lame)

# conditions that end a call (time limits, interrupts) inside the compiled loops and the package's
# callbacks, the reading of optional packages, simulate()'s newdata periods and the files a run writes

r20_limit = function() gettext("reached elapsed time limit", domain = "R")

# the condition that ends `expr` under an elapsed limit of `secs`, and what was printed to the console
# (both streams) while it ran
r20_limited = function(expr, secs) {
	# a limit is armed only while R's elapsed clock is above zero (helper-clock.R)
	elapsed_clock_ready()
	out = character()
	con = textConnection("out", "w", local = TRUE)
	sink(con); sink(con, type = "message")
	on.exit({ sink(type = "message"); sink(); close(con) }, add = TRUE)
	cnd = tryCatch({
		setTimeLimit(elapsed = secs, transient = TRUE)
		skip_if_limit_unarmed(secs)
		expr
		setTimeLimit()
		NULL
	}, error = function(e) { setTimeLimit(); e }, interrupt = function(e) { setTimeLimit(); e })
	list(cnd = cnd, printed = out)
}

# as r20_limited(), the limit of `secs` set as the sampler starts (its thread count is read just
# before it starts), a limit of minutes until then
r20_limited_in_sampler = function(expr, secs) {
	threads = lame:::.ame_core_threads
	armed = FALSE
	local_mocked_bindings(.ame_core_threads = function(...) {
		if (!armed) { armed <<- TRUE; setTimeLimit(elapsed = secs, transient = TRUE); skip_if_limit_unarmed(secs) }
		threads(...)
	}, .package = "lame")
	res = r20_limited(expr, 600)
	expect_true(armed)
	res
}

r20_expect_limit = function(res) {
	expect_s3_class(res$cnd, "simpleError")
	expect_identical(conditionMessage(res$cnd), r20_limit())
	expect_false(inherits(res$cnd, c("lame_interrupted", "interrupt", "lame_error")))
	expect_identical(res$printed, character(0))
}

r20_net = function(n = 24, seed = 11) {
	set.seed(seed); a = paste0("a", 1:n)
	y = 0.3 + tcrossprod(matrix(rnorm(n * 2), n, 2), matrix(rnorm(n * 2), n, 2)) + matrix(rnorm(n * n), n, n)
	diag(y) = NA; dimnames(y) = list(a, a)
	y
}

# a SIGINT to this process after `secs` seconds, from a forked process
r20_sigint_after = function(secs) {
	pid = Sys.getpid()
	invisible(parallel::mcparallel({ Sys.sleep(secs); tools::pskill(pid, tools::SIGINT) }, detached = TRUE))
}

test_that("a time limit inside the sampler ends ame() and lame() with R's error, nothing printed", {
	skip_on_cran(); skip_on_os("windows")
	y = r20_net()
	# runs of minutes, stopped a second after their sampler starts
	r20_expect_limit(r20_limited_in_sampler(ame(y, R = 2, nscan = 2e6, burn = 500, odens = 100, verbose = FALSE, plot = FALSE, seed = 1,
		chains = 1), 1))
	r20_expect_limit(r20_limited_in_sampler(lame(list(t1 = y, t2 = y), R = 1, nscan = 2e6, burn = 50, odens = 100, verbose = FALSE,
		plot = FALSE, seed = 1, chains = 1), 1))
	r20_expect_limit(r20_limited_in_sampler(ame(y, R = 2, nscan = 2e6, burn = 500, odens = 100, verbose = FALSE, plot = FALSE, seed = 1,
		chains = 2, cores = 1), 1))
	# forked chains: the limit strikes in the parent while they run
	r20_expect_limit(r20_limited(ame(y, R = 2, nscan = 2e6, burn = 500, odens = 100, verbose = FALSE, plot = FALSE, seed = 1,
		chains = 2, cores = 2), 3))
})

test_that("a time limit inside the fast route's compiled loop ends it with R's error", {
	skip_on_cran()
	set.seed(5); n = 400
	y = matrix(rnorm(n * n), n, n); w = matrix(1, n, n)
	u = matrix(rnorm(n * 3), n, 3); v = matrix(rnorm(n * 3), n, 3)
	# never settles (tol < 0): only the interrupt check between sweeps stops it
	r20_expect_limit(r20_limited(lame:::als_factor_update_cpp(y, w, u, v, rep(1, 3), rep(1, 3), 1, 3, maxit = 1e8L, tol = -1), 1))
	r20_expect_limit(r20_limited(lame:::als_factor_balanced_cpp(y, w, u, v, rep(1, 3), rep(1, 3), 1, 3, maxit = 1e8L, tol = -1), 1))
})

test_that("a CPU limit and an elapsed limit set together end a sampler with R's own error", {
	# withTimeout() of the R.utils package sets both limits and knows its time-out by R's message
	skip_on_cran(); skip_on_os("windows")
	y = r20_net()
	elapsed_clock_ready()
	e = tryCatch({
		setTimeLimit(cpu = 1.5, elapsed = 1.5, transient = TRUE)
		skip_if_limit_unarmed(1.5)
		ame(y, R = 2, nscan = 2e6, burn = 500, odens = 100, verbose = FALSE, plot = FALSE, seed = 1, chains = 1)
	}, error = function(e) { setTimeLimit(); e })
	setTimeLimit()
	expect_s3_class(e, "simpleError")
	expect_false(inherits(e, c("lame_interrupted", "interrupt", "lame_error")))
	# either limit may strike first
	limits = vapply(c("reached elapsed time limit", "reached CPU time limit"), gettext, "", domain = "R")
	expect_true(any(vapply(limits, identical, logical(1), conditionMessage(e))))
})

test_that("a user interrupt in the sampler, its callbacks and the fast route keeps its condition", {
	skip_on_cran(); skip_on_os("windows")
	y = r20_net()
	# a real SIGINT a second after the sampler starts (its thread count is read just before it starts)
	threads = lame:::.ame_core_threads
	sent = FALSE
	local({
		local_mocked_bindings(.ame_core_threads = function(...) {
			if (!sent) { sent <<- TRUE; r20_sigint_after(1) }
			threads(...)
		}, .package = "lame")
		e = tryCatch(ame(y, R = 2, nscan = 2e6, burn = 500, odens = 100, verbose = FALSE, plot = FALSE, seed = 1, chains = 1),
			error = function(e) e, interrupt = function(e) e)
		expect_true(sent)
		expect_s3_class(e, "lame_interrupted")
	})
	# an interrupt that strikes inside the periodic save is the sampler's interrupt too
	local_mocked_bindings(.lame_save_fit = function(fit, path, warned) {
		tools::pskill(Sys.getpid(), tools::SIGINT)
		for (i in 1:2e6) NULL
		warned
	}, .package = "lame")
	e = tryCatch(ame(y, R = 1, nscan = 400, burn = 20, odens = 10, verbose = FALSE, plot = FALSE, seed = 1, chains = 1,
		periodic_save = TRUE, out_file = tempfile(fileext = ".rda")), error = function(e) e, interrupt = function(e) e)
	expect_s3_class(e, "lame_interrupted")
	# the fast route's loop raises R's interrupt, as before
	set.seed(5); n = 400
	m = matrix(rnorm(n * n), n, n)
	r20_sigint_after(1)
	e = tryCatch(lame:::als_factor_update_cpp(m, matrix(1, n, n), matrix(rnorm(n * 3), n, 3), matrix(rnorm(n * 3), n, 3),
		rep(1, 3), rep(1, 3), 1, 3, maxit = 1e8L, tol = -1), error = function(e) e, interrupt = function(e) e)
	expect_s3_class(e, "interrupt")
})

test_that("an interrupt of chains run side by side ends as one chain's does, and leaves no chunk file open", {
	skip_on_cran(); skip_on_os("windows")
	# the session is interrupted while it waits for the forked chains
	r20_sigint_after(1)
	t0 = proc.time()[["elapsed"]]
	e = tryCatch(lame:::.lame_chains_map(2L, function(j) { Sys.sleep(30); j }, 2L), error = function(e) e, interrupt = function(e) e)
	expect_s3_class(e, "lame_interrupted")
	expect_match(conditionMessage(e), "Sampling interrupted by the user")
	expect_lt(proc.time()[["elapsed"]] - t0, 20)
	# a run with chunked log-likelihood files, interrupted a second after its sampler starts
	y = r20_net()
	threads = lame:::.ame_core_threads
	sent = FALSE
	local({
		local_mocked_bindings(.ame_core_threads = function(...) {
			if (!sent) { sent <<- TRUE; r20_sigint_after(1) }
			threads(...)
		}, .package = "lame")
		e = tryCatch(lame(list(t1 = y, t2 = y), R = 1, nscan = 2e6, burn = 50, odens = 100, verbose = FALSE, plot = FALSE, seed = 1,
			chains = 1, save_log_lik = "chunked", log_lik_path = tempfile("r20_ll_")), error = function(e) e, interrupt = function(e) e)
		expect_true(sent)
		expect_s3_class(e, "lame_interrupted")
	})
	expect_false(any(grepl("loglik_chunk", showConnections()[, "description"])))
	# the helper closes what is still open and nothing else: R hands a closed connection's number on
	f = tempfile(); g = tempfile()
	a = file(f, open = "wb"); close(a)
	b = file(g, open = "wb")
	lame:::.lame_close_open(list(a))
	expect_true(isOpen(b))
	lame:::.lame_close_open(list(a, b))
	expect_error(isOpen(b), "invalid connection")
})

test_that("an error or a time limit inside the sampler's callbacks reaches the caller as R raised it", {
	skip_on_cran()
	y = r20_net()
	local_mocked_bindings(.lame_save_fit = function(fit, path, warned) stop("the save failed here"), .package = "lame")
	e = tryCatch(ame(y, R = 1, nscan = 400, burn = 20, odens = 10, verbose = FALSE, plot = FALSE, seed = 1, chains = 1,
		periodic_save = TRUE, out_file = tempfile(fileext = ".rda")), error = function(e) e)
	expect_s3_class(e, "simpleError")
	expect_identical(conditionMessage(e), "the save failed here")
	local_mocked_bindings(.lame_save_fit = function(fit, path, warned) { Sys.sleep(60); warned }, .package = "lame")
	r20_expect_limit(r20_limited(ame(y, R = 1, nscan = 400, burn = 20, odens = 10, verbose = FALSE, plot = FALSE, seed = 1,
		chains = 1, periodic_save = TRUE, out_file = tempfile(fileext = ".rda")), 3))
})

test_that("a stop wrapped by another package's error is still a stop", {
	limit = simpleError(r20_limit())
	wrap = function(parent, msg = "Problem while setting up geom aesthetics.")
		structure(class = c("wrapped_error", "error", "condition"), list(message = msg, call = NULL, parent = parent))
	intr = structure(class = c("interrupt", "condition"), list())
	expect_true(lame:::.lame_halts(wrap(limit)))
	expect_true(lame:::.lame_halts(wrap(wrap(limit))))
	expect_true(lame:::.lame_halts(wrap(intr)))
	expect_false(lame:::.lame_halts(wrap(simpleError("something else"))))
	expect_false(lame:::.lame_halts(wrap(NULL)))
	# a handler that lets halts through raises the wrapped stop again
	e = tryCatch(tryCatch(stop(wrap(limit)), error = lame:::.lame_halt_through(function(e) "handled")), error = function(e) e)
	expect_s3_class(e, "wrapped_error")
	# a stop of cli carries the limit as its parent
	chained = tryCatch(cli::cli_abort("Problem while drawing.", parent = limit), error = function(e) e)
	expect_s3_class(chained, "rlang_error")
	expect_true(lame:::.lame_halts(chained))
})

test_that("an optional package is read by one helper that lets a stop through", {
	expect_true(lame:::.lame_has_pkg("stats"))
	w = character()
	got = withCallingHandlers(lame:::.lame_has_pkg("lame.no.such.package"), warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") },
		message = function(m) { w <<- c(w, conditionMessage(m)); invokeRestart("muffleMessage") })
	expect_false(got)
	expect_identical(w, character(0))
	# a stop that strikes while the namespace loads ends the call, also when R hands it on inside the
	# error of the failed load (a limit reached in the package's .onLoad); any other failure reads as not
	# available
	for (case in list(
		list(cnd = quote(if (identical(package, "lame.no.such.package")) stop(simpleError(gettext("reached elapsed time limit", domain = "R")))), halts = TRUE),
		list(cnd = quote(if (identical(package, "lame.no.such.package")) stop(simpleError(paste0(".onLoad failed in loadNamespace() for 'lame.no.such.package', details:\n  call: f()\n  error: ",
			gettext("reached elapsed time limit", domain = "R"))))), halts = TRUE),
		list(cnd = quote(if (identical(package, "lame.no.such.package")) stop("cannot read the package")), halts = FALSE)
	)) {
		suppressMessages(trace("loadNamespace", case$cnd, where = baseenv(), print = FALSE))
		res = tryCatch(lame:::.lame_has_pkg("lame.no.such.package"), error = function(e) e)
		suppressMessages(untrace("loadNamespace", where = baseenv()))
		if (case$halts) {
			expect_s3_class(res, "error")
			expect_match(conditionMessage(res), r20_limit(), fixed = TRUE)
		} else expect_false(res)
	}
	# R can report a limit that stops the loading as a failure of the load, without the limit's message:
	# a failure of a package that loads at the second attempt ends the call as R raised it
	if (isNamespaceLoaded("stats4")) try(unloadNamespace("stats4"), silent = TRUE)
	if (!isNamespaceLoaded("stats4")) {
		old = options(lame.r20.once = NULL)
		suppressMessages(trace("loadNamespace", quote(if (identical(package, "stats4") && is.null(getOption("lame.r20.once"))) {
			options(lame.r20.once = TRUE)
			stop("unable to load R code in package 'grid'")
		}), where = baseenv(), print = FALSE))
		res = tryCatch(lame:::.lame_has_pkg("stats4"), error = function(e) e)
		suppressMessages(untrace("loadNamespace", where = baseenv()))
		options(old)
		expect_s3_class(res, "error")
		expect_match(conditionMessage(res), "unable to load R code", fixed = TRUE)
		expect_true(lame:::.lame_has_pkg("stats4"))
	}
	# the limit's message inside another error's is a stop; an error that does not carry it is not
	expect_true(lame:::.lame_halts(simpleError(paste0("package or namespace load failed:\n ", gettext("reached CPU time limit", domain = "R")))))
	expect_false(lame:::.lame_halts(simpleError("the time ran out")))
	# no function of the package asks requireNamespace() itself
	ns = asNamespace("lame")
	uses = Filter(function(nm) {
		f = get(nm, envir = ns)
		is.function(f) && any(grepl("requireNamespace(", deparse(f), fixed = TRUE))
	}, ls(ns, all.names = TRUE))
	expect_identical(uses, character(0))
})

# simulate() on a panel fit: T = 3 fitted periods, the dyadic covariate of period k coded 10 k
r20_sim_fit = local({
	fit = NULL
	function() {
		if (!is.null(fit)) return(fit)
		set.seed(2); n = 8; a = paste0("a", 1:n); pn = paste0("t", 1:3)
		xd = lapply(1:3, function(t) array(rnorm(n * n), c(n, n, 1), dimnames = list(a, a, "x1")))
		yl = lapply(1:3, function(t) { y = 1 + 2 * xd[[t]][, , 1] + matrix(rnorm(n * n), n, n); diag(y) = NA; y })
		names(yl) = names(xd) = pn
		fit <<- suppressWarnings(suppressMessages(lame(yl, Xdyad = xd, R = 0, nscan = 100, burn = 20, odens = 5, verbose = FALSE,
			plot = FALSE, seed = 1, chains = 1)))
		fit
	}
})
r20_codes = function(k, nm = NULL) {
	a = paste0("a", 1:8)
	x = lapply(k, function(v) array(v, c(8, 8, 1), dimnames = list(a, a, "x1")))
	if (!is.null(nm)) names(x) = nm
	x
}
# the dyadic covariate code of each period of the approximation's designs
r20_sim_codes = function(fit, newdata, n_time) {
	got = NULL
	real = lame:::.sim_lame_designs
	local_mocked_bindings(.sim_lame_designs = function(...) { got <<- real(...); got }, .env = environment(), .package = "lame")
	s = simulate(fit, nsim = 1, seed = 1, type = "approximate", n_time = n_time, newdata = newdata)
	vapply(got, function(x) x[1L, 2L, grep("x1", dimnames(x)[[3L]])], numeric(1))
}

test_that("simulate() reads newdata periods by one rule at every n_time", {
	skip_on_cran()
	f = r20_sim_fit(); pn = paste0("t", 1:3)
	own = r20_sim_codes(f, NULL, 5)
	# the fit's own covariates past the fitted periods repeat the fitted periods in turn
	expect_identical(own[4:5], own[1:2])
	for (nt in c(2, 3, 5)) {
		rep_fit = ((seq_len(nt) - 1L) %% 3L + 1L) * 10
		# a single array: every period
		expect_identical(r20_sim_codes(f, list(Xdyad = r20_codes(70)[[1]]), nt), rep(70, nt))
		# one per simulated period, by position
		expect_identical(r20_sim_codes(f, list(Xdyad = r20_codes(seq_len(nt) + 100)), nt), seq_len(nt) + 100)
		# one per fitted period, by position or by name (in any order)
		expect_identical(r20_sim_codes(f, list(Xdyad = r20_codes(c(10, 20, 30))), nt), rep_fit)
		expect_identical(r20_sim_codes(f, list(Xdyad = r20_codes(c(30, 10, 20), pn[c(3, 1, 2)])), nt), rep_fit)
		# a 4-d array is the list of its periods
		arr = array(rep(c(10, 20, 30), each = 64), c(8, 8, 1, 3), dimnames = list(paste0("a", 1:8), paste0("a", 1:8), "x1", pn))
		expect_identical(r20_sim_codes(f, list(Xdyad = arr), nt), rep_fit)
		# a named list without a fitted period that is simulated, and lists of other lengths, are refused
		expect_error(simulate(f, nsim = 1, type = "approximate", n_time = nt, newdata = list(Xdyad = r20_codes(c(20, 30), pn[2:3]))),
			class = "lame_bad_argument")
		bad = setdiff(c(1, 2, 4, 6), c(3, nt))
		for (k in bad) expect_error(simulate(f, nsim = 1, type = "approximate", n_time = nt, newdata = list(Xdyad = r20_codes(seq_len(k)))),
			class = "lame_bad_argument")
		expect_error(simulate(f, nsim = 1, type = "approximate", n_time = nt, newdata = list(Xdyad = r20_codes(1:3, c("t1", "t2", "t9")))),
			class = "lame_newdata_periods")
		expect_error(simulate(f, nsim = 1, type = "approximate", n_time = nt, newdata = list(Xdyad = list())), class = "lame_bad_argument")
		expect_error(simulate(f, nsim = 1, type = "approximate", n_time = nt, newdata = list(Xdyad = "x1")), class = "lame_bad_argument")
	}
	# a named list that holds the simulated periods suffices for a shorter n_time
	expect_identical(r20_sim_codes(f, list(Xdyad = r20_codes(c(10, 20), pn[1:2])), 2), c(10, 20))
	# the posterior route reads them the same way
	expect_error(simulate(f, nsim = 1, n_time = 2, newdata = list(Xdyad = r20_codes(1:4))), class = "lame_bad_argument")
})

test_that("a save target's missing directory is created, one that cannot be written is refused before sampling; a later failed write warns once", {
	skip_on_cran()
	y = r20_net(n = 10)
	yl = list(t1 = y, t2 = y)
	run_ame = function(...) ame(y, R = 1, nscan = 60, burn = 10, odens = 5, verbose = FALSE, plot = FALSE, seed = 1, chains = 1, ...)
	run_lame = function(...) lame(yl, R = 1, nscan = 60, burn = 10, odens = 5, verbose = FALSE, plot = FALSE, seed = 1, ...)
	# a directory that does not exist is created (two levels here) and the file written in it
	for (call in list(
		quote(run_ame(periodic_save = TRUE, out_file = target)),
		quote(run_lame(periodic_save = TRUE, out_file = target, chains = 1)),
		quote(run_lame(checkpoint_path = target, chains = 1)),
		quote(run_lame(checkpoint_path = target, chains = 2, cores = 1))
	)) {
		target = file.path(tempfile("r20_new_"), "sub", "fit.rda")
		w = character()
		fit = withCallingHandlers(eval(call), warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
		expect_true(inherits(fit, c("ame", "lame")))
		expect_identical(w, character(0))
		expect_gt(length(list.files(dirname(target))), 0L)
		unlink(dirname(dirname(target)), recursive = TRUE)
	}
	# a directory that cannot be written to, and one that cannot be created
	ro = tempfile("r20_ro_"); dir.create(ro); Sys.chmod(ro, "0555")
	on.exit({ Sys.chmod(ro, "0755"); unlink(ro, recursive = TRUE) }, add = TRUE)
	if (file.access(ro, 2L) != 0L) {
		for (target in c(file.path(ro, "fit.rda"), file.path(ro, "sub", "fit.rda"))) {
			for (call in list(
				quote(run_ame(periodic_save = TRUE, out_file = target)),
				quote(run_lame(periodic_save = TRUE, out_file = target, chains = 1)),
				quote(run_lame(checkpoint_path = target, chains = 1)),
				quote(run_lame(checkpoint_path = target, chains = 2, cores = 1))
			)) {
				e = expect_error(eval(call), class = "lame_bad_argument")
				expect_match(conditionMessage(e), if (grepl("checkpoint", deparse(call))) "checkpoint_path" else "out_file")
				expect_match(conditionMessage(e), basename(ro), fixed = TRUE)
			}
		}
		expect_identical(list.files(ro), character(0))
	}
	# not a target: no periodic save, so nothing is created
	nodir = file.path(tempfile("r20_none_"), "fit.rda")
	expect_s3_class(run_ame(out_file = nodir), "ame")
	expect_false(dir.exists(dirname(nodir)))
	# a path that names a directory is refused before sampling
	d = tempfile("r20_dir_"); dir.create(d)
	for (call in list(
		quote(run_ame(periodic_save = TRUE, out_file = d)),
		quote(run_lame(periodic_save = TRUE, out_file = d, chains = 1)),
		quote(run_lame(checkpoint_path = d, chains = 2, cores = 1)),
		quote(run_lame(checkpoint_path = paste0(tempfile("r20_slash_"), "/"), chains = 1))
	)) expect_error(eval(call), class = "lame_bad_argument")
	expect_identical(list.files(d), character(0))
	expect_identical(list.files(dirname(d), pattern = "^r20_slash_"), character(0))
	# a write that fails during the run warns once and the fit is returned
	local_mocked_bindings(.lame_write_whole = function(path, write) FALSE, .package = "lame")
	for (call in list(quote(run_ame(periodic_save = TRUE, out_file = tempfile(fileext = ".rda"), save_interval = 0.25)),
		quote(run_lame(periodic_save = TRUE, out_file = tempfile(fileext = ".rda"), save_interval = 0.25, chains = 1)))) {
		w = character()
		fit = withCallingHandlers(eval(call), warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
		expect_true(inherits(fit, c("ame", "lame")))
		expect_length(w, 1L)
		expect_match(w, "periodic save could not be written", fixed = TRUE)
	}
})

test_that("the tempered sampler creates a missing checkpoint directory, refuses one it cannot write and warns once when a write fails", {
	skip_on_cran()
	actors = c("f", "a", "d", "b", "e", "c")
	yl = lapply(1:3, function(t) {
		y = outer(1:6, 1:6, function(i, j) as.numeric((i + 2 * j + t) %% 4 == 0))
		y[lower.tri(y)] = t(y)[lower.tri(y)]; diag(y) = NA_real_; dimnames(y) = list(actors, actors)
		y
	})
	names(yl) = paste0("t", 1:3)
	run = function(path) lame(yl, R = 1L, family = "binary", symmetric = TRUE, dynamic_ab = TRUE, sampler = "tempered", seed = 3L, chains = 1L,
		burn = 20L, nscan = 40L, odens = 4L, gof = FALSE, verbose = FALSE, checkpoint_path = path, checkpoint_every = 10L,
		prior = list(uv_prior = "unit", Sab0 = diag(.3, 2), etaab = 6, rho_ab_mean = .5, rho_ab_sd = .2, sigma_ab_shape = 3, sigma_ab_scale = .2))
	# a directory that does not exist is created; one that cannot be is refused
	new_ck = file.path(tempfile("r20_new_"), "ck.rds")
	expect_s3_class(run(new_ck), "lame")
	expect_true(file.exists(new_ck))
	unlink(dirname(new_ck), recursive = TRUE)
	ro = tempfile("r20_ro_"); dir.create(ro); Sys.chmod(ro, "0555")
	on.exit({ Sys.chmod(ro, "0755"); unlink(ro, recursive = TRUE) }, add = TRUE)
	if (file.access(ro, 2L) != 0L) expect_error(run(file.path(ro, "sub", "ck.rds")), class = "lame_bad_argument")
	local_mocked_bindings(.lame_write_whole = function(path, write) FALSE, .package = "lame")
	w = character()
	fit = withCallingHandlers(run(tempfile(fileext = ".rds")), warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
	expect_s3_class(fit, "lame")
	expect_length(grep("checkpoint could not be written", w, fixed = TRUE), 1L)
})

test_that("checkpoints and periodic saves are written whole, and a file that is not a checkpoint is refused by name", {
	skip_on_cran()
	d = tempfile("r20_whole_"); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
	# a write that is cut off leaves the previous file and no temporary file
	p = file.path(d, "kept.txt"); writeLines("old", p)
	ok = lame:::.lame_try_write(lame:::.lame_write_whole(p, function(tmp) { writeLines("partial", tmp); stop("cut off") }))
	expect_false(ok)
	expect_identical(readLines(p), "old")
	expect_true(lame:::.lame_try_write(lame:::.lame_write_whole(p, function(tmp) writeLines("new", tmp))))
	expect_identical(readLines(p), "new")
	expect_identical(list.files(d, all.files = TRUE, no.. = TRUE), "kept.txt")
	# a run leaves its checkpoint and its periodic save complete, with nothing beside them
	y = r20_net(n = 10); yl = list(t1 = y, t2 = y)
	ck = file.path(d, "ck.rds"); out = file.path(d, "fit.rda")
	fit = lame(yl, R = 1, nscan = 80, burn = 20, odens = 5, verbose = FALSE, plot = FALSE, seed = 1, chains = 1,
		checkpoint_path = ck, checkpoint_every = 20, periodic_save = TRUE, save_interval = 0.25, out_file = out)
	expect_setequal(list.files(d, all.files = TRUE, no.. = TRUE), c("kept.txt", "ck.rds", "fit.rda"))
	expect_false(is.null(readRDS(ck)$call_args))
	e = new.env(); expect_identical(load(out, envir = e), "fit")
	# a truncated file and a file of another format are refused by name, in the package's class
	raw = readBin(ck, "raw", file.size(ck))
	bad = file.path(d, "cut.rds"); writeBin(raw[seq_len(length(raw) %/% 2L)], bad)
	txt = file.path(d, "text.rds"); writeLines("not a checkpoint", txt)
	for (f in c(bad, txt)) {
		err = expect_error(lame_resume(f, nscan_more = 20), class = "lame_resume_not_checkpoint")
		expect_match(conditionMessage(err), basename(f), fixed = TRUE)
		expect_error(lame(yl, R = 1, nscan = 80, burn = 20, odens = 5, verbose = FALSE, plot = FALSE, seed = 1, chains = 1, resume_from = f),
			class = "lame_resume_not_checkpoint")
	}
})

test_that("each plot works as the first call of a fresh session", {
	skip_on_cran()
	# a plot must not lean on another call having loaded a package before it (patchwork's operators)
	for (call in c("trace_plot(f)", "gof_plot(f)", "plot(f)")) {
		code = paste0(".libPaths(", paste(deparse(.libPaths()), collapse = ""), "); suppressMessages(library(lame)); set.seed(1); n = 10; ",
			"Y = matrix(rnorm(n * n), n, n); diag(Y) = NA; ",
			"f = suppressWarnings(ame(Y, R = 1, nscan = 60, burn = 10, odens = 5, verbose = FALSE, plot = FALSE, seed = 1, chains = 1)); ",
			"grDevices::pdf(NULL); p = ", call, "; cat('first call gave:', class(p)[1], '\n')")
		out = suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", "-e", shQuote(code)), stdout = TRUE, stderr = TRUE))
		expect_true(any(grepl("first call gave: patchwork", out, fixed = TRUE)), info = paste(c(call, utils::tail(out, 3)), collapse = " | "))
	}
})

test_that("a time limit ends the sampler at its next check, not several checks later", {
	skip_on_cran()
	# R reads the clock at every sixth interrupt check only; the sampler checks once per 0.25 s block
	y = r20_net(n = 24)
	elapsed_clock_ready()
	late = vapply(c(0.3, 0.6, 0.9), function(lim) {
		t0 = proc.time()[["elapsed"]]
		res = tryCatch({
			setTimeLimit(elapsed = lim, transient = TRUE)
			skip_if_limit_unarmed(lim)
			ame(y, R = 2, nscan = 2000000, burn = 500, odens = 100, verbose = FALSE, plot = FALSE, seed = 1, chains = 1)
			setTimeLimit()
			NA_real_
		}, error = function(e) { setTimeLimit(); proc.time()[["elapsed"]] - t0 - lim })
		res
	}, numeric(1))
	expect_false(anyNA(late))
	# the smallest delay of the three is the clean measure on a loaded machine
	expect_lt(min(late), 0.75)
})
