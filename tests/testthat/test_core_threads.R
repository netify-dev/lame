# threads inside a sweep do not change the draws, for ame() and lame() with moving positions

thread_net = function(n, TT, seed) {
	set.seed(seed)
	ids = sprintf("a%03d", seq_len(n))
	u = matrix(rnorm(n * 2, sd = 0.7), n, 2)
	lapply(seq_len(TT), function(t) {
		y = 1 * ((-1 + tcrossprod(u) + matrix(rnorm(n * n), n, n)) > 0)
		diag(y) = NA
		dimnames(y) = list(ids, ids)
		y
	})
}

with_cores = function(k, expr) {
	old = options(lame.cores = k)
	on.exit(options(old))
	force(expr)
}

test_that("the thread count follows the network size and the cores left to each chain", {
	expect_equal(with_cores(8, lame:::.ame_core_threads(99 * 99)), 1L)
	expect_equal(with_cores(1, lame:::.ame_core_threads(100 * 100)), 1L)
	expect_equal(with_cores(2, lame:::.ame_core_threads(100 * 100)), 2L)
	env = lame:::.ame_core_env
	was = env$chains_running
	on.exit(assign("chains_running", was, envir = env))
	assign("chains_running", 4L, envir = env)
	expect_equal(with_cores(4, lame:::.ame_core_threads(100 * 100)), 1L)
})

test_that("ame() draws are the same with one and two threads", {
	Y = thread_net(100, 1, 11)[[1]]
	fit = function(k) with_cores(
		k,
		ame(
			Y,
			family = "binary",
			R = 2,
			burn = 10,
			nscan = 40,
			odens = 2,
			gof = FALSE,
			verbose = FALSE,
			seed = 5
		)
	)
	f1 = fit(1)
	f2 = fit(2)
	expect_identical(f1$BETA, f2$BETA)
	expect_identical(f1$VC, f2$VC)
	expect_identical(f1$UVPM, f2$UVPM)
	expect_identical(f1$YPM, f2$YPM)
})

test_that("lame() draws with moving positions are the same with one and two threads", {
	Y = thread_net(100, 3, 12)
	fit = function(k) with_cores(
		k,
		lame(
			Y,
			family = "binary",
			R = 2,
			dynamic_uv = TRUE,
			burn = 10,
			nscan = 40,
			odens = 2,
			gof = FALSE,
			verbose = FALSE,
			seed = 5
		)
	)
	f1 = fit(1)
	f2 = fit(2)
	expect_identical(f1$BETA, f2$BETA)
	expect_identical(f1$VC, f2$VC)
	expect_identical(f1$U, f2$U)
	expect_identical(f1$YPM, f2$YPM)
})

test_that("a panel switches the threads on by its cells over all periods, with the same draws", {
	Y = thread_net(40, 8, 13)
	fit = function(k) with_cores(
		k,
		lame(
			Y,
			family = "binary",
			R = 2,
			burn = 10,
			nscan = 40,
			odens = 2,
			gof = FALSE,
			verbose = FALSE,
			seed = 5
		)
	)
	f1 = fit(1)
	f2 = fit(2)
	expect_identical(f1$BETA, f2$BETA)
	expect_identical(f1$VC, f2$VC)
	expect_identical(f1$YPM, f2$YPM)
	expect_identical(f1$UVPM, f2$UVPM)
})

test_that("the default count prior is the same at any thread count of the fast route", {
	set.seed(13)
	Y = matrix(rpois(30 * 30, 1.5), 30, 30)
	diag(Y) = NA
	pr = function(k) {
		old = options(lame.als_threads = k)
		on.exit(options(old))
		lame:::.ame_pois_effects_prior(NULL, Y, NULL, NULL, NULL, 1, "unipartite", FALSE, FALSE)$Sab0
	}
	expect_identical(pr(1L), pr(2L))
})

test_that("forked chains run after threaded work in the same session", {
	skip_on_os("windows")
	# a one-chain fit whose sweep runs on threads, then two forked chains; a stall fails the test
	Y = thread_net(40, 8, 13)
	first = with_cores(
		2,
		lame(
			Y,
			family = "binary",
			R = 2,
			burn = 5,
			nscan = 10,
			odens = 1,
			chains = 1L,
			verbose = FALSE,
			seed = 3
		)
	)
	expect_s3_class(first, "lame")
	job = parallel::mcparallel(with_cores(
		4,
		lame(
			Y,
			family = "binary",
			R = 2,
			burn = 5,
			nscan = 10,
			odens = 1,
			chains = 2L,
			verbose = FALSE,
			seed = 3
		)
	))
	res = parallel::mccollect(job, wait = FALSE, timeout = 120)
	if (is.null(res)) {
		# a stalled run: its chains first, then the run
		if (nzchar(Sys.which("pkill"))) try(system2("pkill", c("-P", job$pid)), silent = TRUE)
		tools::pskill(job$pid)
		parallel::mccollect(job, wait = FALSE)
	}
	expect_false(is.null(res))
	expect_s3_class(res[[1L]], "lame")
	expect_equal(res[[1L]]$chains, 2L)
})

test_that("forked count chains run their fast-route prior after an OpenMP team in the same session", {
	skip_on_os("windows")
	# an OpenMP team of the fast-route kernels, then forked chains; a stall fails the test
	set.seed(13)
	Y = lapply(
		1:3,
		function(t) { y = matrix(rpois(30 * 30, 1.5), 30, 30); diag(y) = NA; dimnames(y) = list(
			sprintf("a%02d", 1:30),
			sprintf("a%02d", 1:30)
		); y }
	)
	old = options(lame.als_threads = 2L)
	pr = lame:::.ame_pois_effects_prior(NULL, Y[[1]], NULL, NULL, NULL, 1, "unipartite", FALSE, FALSE)$Sab0
	options(old)
	expect_true(all(is.finite(pr)))
	job = parallel::mcparallel(with_cores(
		4,
		lame(
			Y,
			family = "poisson",
			R = 1,
			burn = 5,
			nscan = 10,
			odens = 1,
			chains = 2L,
			verbose = FALSE,
			seed = 3
		)
	))
	res = parallel::mccollect(job, wait = FALSE, timeout = 120)
	if (is.null(res)) {
		if (nzchar(Sys.which("pkill"))) try(system2("pkill", c("-P", job$pid)), silent = TRUE)
		tools::pskill(job$pid)
		parallel::mccollect(job, wait = FALSE)
	}
	expect_false(is.null(res))
	expect_s3_class(res[[1L]], "lame")
	expect_equal(res[[1L]]$chains, 2L)
})
