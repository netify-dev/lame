# the core budget under R CMD check and OMP_THREAD_LIMIT, a chain worker that dies, and fits inside
# a user's forked worker

no_limits = c("_R_CHECK_LIMIT_CORES_" = NA, "_R_CHECK_PACKAGE_NAME_" = NA, OMP_THREAD_LIMIT = NA)

core_counts = function() c(
	cores = lame:::.ame_core_cores_free(),
	chains = lame:::.lame_chains_cores(8L, 4L),
	workers = lame:::.ame_core_workers(8L),
	threads = lame:::.ame_core_threads_free(),
	kernels = lame:::.ae_threads(),
	kernels_asked = withr::with_options(list(lame.als_threads = 6), lame:::.ae_threads())
)

test_that("every count stays within 2 under R CMD check and within OMP_THREAD_LIMIT", {
	skip_on_os("windows")
	withr::local_envvar(no_limits)
	withr::local_options(list(lame.cores = 6, lame.als_threads = NULL))
	expect_identical(lame:::.ame_core_cores_cap(), Inf)
	expect_equal(unname(core_counts()), c(6, 4, 6, 4, 6, 6))
	for (env in list(
		c("_R_CHECK_LIMIT_CORES_" = "TRUE"),
		c("_R_CHECK_PACKAGE_NAME_" = "lame"),
		c(OMP_THREAD_LIMIT = "2")
	)) {
		withr::with_envvar(env, expect_equal(unname(core_counts()), rep(2, 6), info = names(env)))
	}
	withr::with_envvar(c(OMP_THREAD_LIMIT = "3"), expect_equal(unname(core_counts()), rep(3, 6)))
	# a limit that is not a positive whole number, and a core limit switched off, leave the counts
	for (env in list(c(OMP_THREAD_LIMIT = "2.5"), c(OMP_THREAD_LIMIT = "0"), c("_R_CHECK_LIMIT_CORES_" = "false"))) {
		withr::with_envvar(env, expect_equal(unname(core_counts()), c(6, 4, 6, 4, 6, 6), info = names(env)))
	}
	# the user's settings decide inside the cap
	withr::with_envvar(c("_R_CHECK_PACKAGE_NAME_" = "lame"), withr::with_options(list(lame.cores = 1), {
		expect_equal(unname(core_counts()), c(1, 2, 1, 1, 1, 2))
		expect_identical(lame:::.lame_chains_cores(1L, 4L), 1L)
	}))
})

test_that("a chain whose worker dies runs in the parent and returns the same value", {
	skip_on_cran()
	skip_on_os("windows")
	parent = Sys.getpid()
	Y = matrix(rbinom(15 * 15, 1, 0.3), 15, 15, dimnames = list(paste0("a", 1:15), paste0("a", 1:15)))
	diag(Y) = NA
	chain = function(j) {
		if (j == 2L && Sys.getpid() != parent) tools::pskill(Sys.getpid(), tools::SIGKILL)
		fit = ame(Y, family = "binary", R = 1, burn = 20, nscan = 60, odens = 5, chains = 1, gof = FALSE, verbose = FALSE, seed = j)
		list(BETA = fit$BETA, VC = fit$VC, UVPM = fit$UVPM)
	}
	expect_warning(
		{
			got = lame:::.lame_chains_map(3L, chain, 3L)
		},
		"did not deliver"
	)
	expect_identical(got, lapply(1:3, chain))
	expect_identical(lame:::.ame_core_env$chains_running, 1L)
})

test_that("fits inside a user's forked worker run their chains in that process on one thread", {
	skip_on_cran()
	skip_on_os("windows")
	Y = matrix(rbinom(20 * 20, 1, 0.3), 20, 20, dimnames = list(paste0("a", 1:20), paste0("a", 1:20)))
	diag(Y) = NA
	one = function(k) {
		fit = ame(Y, family = "binary", R = 1, burn = 20, nscan = 60, odens = 5, chains = 2, gof = FALSE, verbose = FALSE, seed = k)
		list(
			counts = c(lame:::.lame_chains_cores(NULL, 2L), lame:::.ame_core_threads_free()),
			forked = lame:::ae_forked_child_cpp(),
			BETA = fit$BETA,
			VC = fit$VC,
			UVPM = fit$UVPM
		)
	}
	inside = parallel::mclapply(1:2, one, mc.cores = 2)
	direct = lapply(1:2, one)
	for (k in 1:2) {
		expect_true(inside[[k]]$forked)
		expect_equal(inside[[k]]$counts, c(1, 1))
		expect_identical(inside[[k]][c("BETA", "VC", "UVPM")], direct[[k]][c("BETA", "VC", "UVPM")])
	}
})

test_that("the pair cross sums are compiled code only, reached through ae_pair_cross_sums_cpp()", {
	expect_false(exists("ae_pair_cross_cpp", envir = asNamespace("lame"), inherits = FALSE))
	expect_true(exists("ae_pair_cross_sums_cpp", envir = asNamespace("lame"), inherits = FALSE))
})

test_that("a condition relayed from a forked chain carries its whole text in its message", {
	skip_on_cran()
	skip_on_os("windows")
	stops = function() cli::cli_abort(c("A head line.", "i" = "A body line."), class = "lame_test_relay")
	warns = function() {
		cli::cli_warn(c("A warning.", "i" = "Its body."))
		1
	}
	out = lame:::.lame_chains_map(2L, function(j) lame:::.lame_chain_worker(if (j == 1L) stops else warns, list()), 2L)
	e = out[[1]]$res
	expect_s3_class(e, "lame_test_relay")
	expect_match(unclass(e)$message, "A head line.\n.*A body line.")
	expect_identical(conditionMessage(e), unclass(e)$message)
	w = out[[2]]$conds[[1]]
	expect_match(unclass(w)$message, "A warning.\n.*Its body.")
	expect_identical(conditionMessage(w), unclass(w)$message)
})

test_that("forked chains stop within seconds once the R process that started them is killed", {
	skip_on_cran()
	skip_on_os("windows")
	skip_if_not(file.exists("/proc/self/stat"), "needs /proc to see the chains")
	# a child R process runs a long two-chain fit on two cores; it is killed (kill -9) while the chains sample
	lib = dirname(find.package("lame"))
	pid_file = tempfile()
	script = tempfile(fileext = ".R")
	writeLines(c(
		"suppressMessages(library(lame))",
		sprintf("writeLines(as.character(Sys.getpid()), %s)", deparse(pid_file)),
		"set.seed(1); ids = paste0('a', 1:30)",
		"Y = lapply(1:4, function(t) { y = 1 * (matrix(rnorm(900), 30) > 0); diag(y) = NA; dimnames(y) = list(ids, ids); y })",
		"fit = lame(Y, family = 'binary', R = 2, nscan = 1e8, burn = 10, odens = 100, chains = 2, cores = 2, gof = FALSE)"
	), script)
	env = c(
		R_PROFILE_USER = "/dev/null",
		R_LIBS = paste(c(lib, .libPaths()), collapse = .Platform$path.sep),
		OMP_NUM_THREADS = "1"
	)
	system2(file.path(R.home("bin"), "Rscript"), script, env = paste0(names(env), "=", env), wait = FALSE, stdout = FALSE, stderr = FALSE)
	for (i in 1:300) {
		Sys.sleep(.1)
		if (file.exists(pid_file) && length(readLines(pid_file, warn = FALSE)) == 1L) break
	}
	pid = as.integer(readLines(pid_file, warn = FALSE))
	# the chain processes, read from /proc by their parent's pid
	children = function() {
		stats = list.files("/proc", pattern = "^[0-9]+$")
		ppid = vapply(stats, function(p) {
			s = tryCatch(suppressWarnings(readLines(file.path("/proc", p, "stat"), warn = FALSE)), error = function(e) "")
			as.integer(strsplit(sub(".*\\) ", "", s), " ")[[1L]][2L])
		}, integer(1))
		as.integer(stats[!is.na(ppid) & ppid == pid])
	}
	running = function(k) vapply(k, function(p) {
		s = tryCatch(suppressWarnings(readLines(file.path("/proc", p, "stat"), warn = FALSE)), error = function(e) "")
		nzchar(s) && !startsWith(sub(".*\\) ", "", s), "Z")
	}, logical(1))
	chains = integer(0)
	for (i in 1:600) {
		Sys.sleep(.1)
		chains = children()
		if (length(chains) >= 2L) break
	}
	expect_length(chains, 2L)
	Sys.sleep(2)
	expect_true(all(running(chains)))
	tools::pskill(pid, tools::SIGKILL)
	t0 = steady_seconds()
	while (any(running(chains)) && steady_seconds() - t0 < 30) Sys.sleep(.1)
	left = chains[running(chains)]
	if (length(left)) tools::pskill(left, tools::SIGKILL)
	expect_length(left, 0L)
	expect_lt(steady_seconds() - t0, 5)
})
