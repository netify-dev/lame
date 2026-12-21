# round 21: the value of a custom statistic on every draw, its own random-number stream, save targets
# that keep what the file is, the files of lame_multi()'s panels, and a package that cannot be loaded

r21_net = function(n = 14, seed = 5) {
	set.seed(seed)
	y = matrix(rnorm(n * n), n, n, dimnames = list(paste0("n", seq_len(n)), paste0("n", seq_len(n))))
	diag(y) = NA
	y
}
r21_ame = function(y, ...) ame(y, R = 0, nscan = 100, burn = 20, odens = 5, verbose = FALSE, plot = FALSE, seed = 4, chains = 1, ...)
r21_panel = function(shift = 0) lapply(c(t1 = 1, t2 = 2, t3 = 3), function(t) r21_net(10, seed = t) + shift)
r21_lame = function(yl, ...) lame(yl, R = 1, nscan = 60, burn = 10, odens = 5, verbose = FALSE, plot = FALSE, seed = 1, ...)
r21_warnings = function(expr) {
	w = character()
	v = withCallingHandlers(expr, warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
	list(value = v, warnings = w)
}

test_that("a custom statistic that stops returning numbers leaves its draws NA and the fit whole", {
	skip_on_cran()
	y = r21_net()
	# numbers on the observed network (two calls), then the given value on every draw
	later = function(bad) { k = 0; function(Y) { k <<- k + 1; if (k <= 2) c(s = 1) else bad } }
	for (bad in list("a", list(1), factor("a"), 1i, TRUE, c(1, 2), numeric(0), matrix(1, 1, 1), NULL)) {
		res = r21_warnings(r21_ame(y, custom_gof = later(bad)))
		expect_s3_class(res$value, "ame")
		expect_length(res$warnings, 1L)
		expect_match(res$warnings, "custom_gof.* failed on .*20")
		expect_match(res$warnings, "instead of one number", fixed = TRUE)
		g = res$value$GOF
		expect_identical(unname(g[1, "s"]), 1)
		expect_true(all(is.na(g[-1, "s"])))
		expect_true(all(is.finite(g[, 1:5])))
	}
	# a list of functions: the one that fails is NA, the other is kept
	res = r21_warnings(r21_ame(y, custom_gof = list(good = function(Y) mean(Y, na.rm = TRUE), bad = later("a"))))
	g = res$value$GOF
	expect_true(all(is.finite(g[, "good"])))
	expect_true(all(is.na(g[-1, "bad"])))
	expect_match(res$warnings, "failed on", fixed = TRUE)
	# the same value is the same failure in gof_stats() and gof()
	expect_error(gof_stats(y, custom_gof = function(Y) "a"), class = "lame_bad_argument")
	fit = r21_ame(y)
	res = r21_warnings(gof(fit, custom_gof = later("a"), nsim = 10, verbose = FALSE))
	expect_match(res$warnings, "failed on", fixed = TRUE)
})

test_that("a custom statistic draws from a stream of its own: the fit and the replicates are the same whatever it draws", {
	skip_on_cran()
	y = r21_net()
	drawn = numeric(0)
	plain = function(Y) c(s = mean(Y, na.rm = TRUE))
	draws = function(Y) { u = runif(3); drawn <<- c(drawn, u[1]); rnorm(2); sample(5); c(s = mean(Y, na.rm = TRUE)) }
	reseeds = function(Y) { set.seed(1); c(s = mean(Y, na.rm = TRUE)) }
	set.seed(99); before = .Random.seed
	f0 = r21_ame(y)
	f1 = r21_ame(y, custom_gof = plain)
	f2 = r21_ame(y, custom_gof = draws); first = drawn; drawn = numeric(0)
	f3 = r21_ame(y, custom_gof = draws); second = drawn
	f4 = r21_ame(y, custom_gof = reseeds)
	f5 = r21_ame(y, custom_gof = list(a = draws, b = plain))
	expect_identical(.Random.seed, before)
	for (f in list(f1, f2, f3, f4, f5)) {
		expect_identical(f$BETA, f0$BETA)
		expect_identical(f$VC, f0$VC)
		expect_identical(f$GOF[, 1:5], f0$GOF[, 1:5])
	}
	expect_identical(f2$GOF, f1$GOF)
	expect_identical(f5$GOF[, "a"], f1$GOF[, "s"])
	# the statistic's own draws go on from call to call and are the same in a second run
	expect_identical(first, second)
	expect_identical(anyDuplicated(first), 0L)
	# two chains: each chain's statistic starts its own stream
	g1 = ame(y, R = 0, nscan = 100, burn = 20, odens = 5, verbose = FALSE, plot = FALSE, seed = 4, chains = 2, cores = 1, custom_gof = draws)
	g0 = ame(y, R = 0, nscan = 100, burn = 20, odens = 5, verbose = FALSE, plot = FALSE, seed = 4, chains = 2, cores = 1, custom_gof = plain)
	expect_identical(g1$BETA, g0$BETA)
	expect_identical(g1$GOF, g0$GOF)
	# gof(): the replicates do not move with what the statistic draws
	set.seed(7); r1 = gof(f0, custom_gof = plain, nsim = 15, verbose = FALSE)
	set.seed(7); r2 = gof(f0, custom_gof = draws, nsim = 15, verbose = FALSE)
	expect_identical(r1, r2)
	# no seed in the session: none is left behind by the statistic's stream
	own = lame:::.custom_gof_own_stream(function(Y) runif(1))
	rm(".Random.seed", envir = globalenv())
	a = own(y); b = own(y)
	expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
	expect_false(identical(a, b))
	set.seed(99)
})

test_that("a save target keeps what the file is: a read-only file is refused, permissions and links stay", {
	skip_on_cran()
	skip_on_os("windows")
	yl = r21_panel()
	y = yl[[1]]
	d = tempfile("r21_t_"); dir.create(d)
	on.exit(unlink(d, recursive = TRUE), add = TRUE)
	# a file that may not be written to is refused before sampling and stays as it was
	ro = file.path(d, "ro.rds"); writeLines("precious", ro); Sys.chmod(ro, "0444")
	if (file.access(ro, 2L) != 0L) {
		expect_error(r21_lame(yl, chains = 1, checkpoint_path = ro), class = "lame_bad_argument")
		expect_error(r21_lame(yl, chains = 1, periodic_save = TRUE, out_file = ro), class = "lame_bad_argument")
		expect_error(r21_ame(y, periodic_save = TRUE, out_file = ro), class = "lame_bad_argument")
		expect_identical(readLines(ro), "precious")
		expect_identical(as.character(file.mode(ro)), "444")
		# the file of one chain
		ro2 = file.path(d, "two_chain2.rds"); writeLines("precious", ro2); Sys.chmod(ro2, "0444")
		expect_error(r21_lame(yl, chains = 2, cores = 1, checkpoint_path = file.path(d, "two.rds")), class = "lame_bad_argument")
		expect_identical(readLines(ro2), "precious")
		expect_false(file.exists(file.path(d, "two_chain1.rds")))
		# a file that turns read-only during the run is left alone: FALSE from the writer
		expect_false(lame:::.lame_write_whole(ro, function(tmp) saveRDS(1, tmp)))
		expect_identical(readLines(ro), "precious")
	}
	# the permissions of the file that is there are kept
	priv = file.path(d, "priv.rds"); saveRDS(1, priv); Sys.chmod(priv, "0600")
	fit = r21_lame(yl, chains = 1, checkpoint_path = priv, checkpoint_every = 10)
	expect_identical(as.character(file.mode(priv)), "600")
	expect_true(is.list(readRDS(priv)))
	# a symbolic link stays a link and the file it names is written, also through a second link and a relative one
	dir.create(file.path(d, "real"))
	target = file.path(d, "real", "target.rds"); saveRDS("old", target)
	link1 = file.path(d, "link1.rds"); link2 = file.path(d, "link2.rds")
	if (isTRUE(file.symlink(file.path("real", "target.rds"), link1)) && isTRUE(file.symlink(link1, link2))) {
		fit = r21_lame(yl, chains = 1, checkpoint_path = link2, checkpoint_every = 10)
		expect_true(nzchar(Sys.readlink(link1)) && nzchar(Sys.readlink(link2)))
		expect_true(is.list(readRDS(target)))
		expect_identical(readRDS(link2), readRDS(target))
		expect_s3_class(lame_resume(link2, nscan_more = 10), "lame")
		# a link to a file that is not there yet: the file it names is created
		link3 = file.path(d, "link3.rds"); file.symlink(file.path(d, "real", "later.rds"), link3)
		fit = r21_lame(yl, chains = 1, checkpoint_path = link3, checkpoint_every = 10)
		expect_true(nzchar(Sys.readlink(link3)))
		expect_true(file.exists(file.path(d, "real", "later.rds")))
	}
	# nothing but the targets is left in the directories
	expect_identical(grep("lame-write", list.files(d, all.files = TRUE, recursive = TRUE), value = TRUE), character(0))
})

test_that("a file beside a save target is never removed, and long names are written", {
	skip_on_cran()
	yl = r21_panel()
	d = tempfile("r21_left_"); dir.create(d)
	on.exit(unlink(d, recursive = TRUE), add = TRUE)
	# files named as the temporary files of a write are those of another run, which may be alive
	beside = file.path(d, c(".lame-write-ck.rds-1a2b3c4d", ".lame-write-ck_chain1.rds-00ff", ".lame-write-ck_chain2.rds-9e", ".lame-write-other.rds-1a2b", "ck.rds-1a2b"))
	for (f in beside) writeLines("x", f)
	fit = r21_lame(yl, chains = 1, checkpoint_path = file.path(d, "ck.rds"), checkpoint_every = 10)
	fit = r21_lame(yl, chains = 2, cores = 1, checkpoint_path = file.path(d, "ck.rds"), checkpoint_every = 10)
	expect_s3_class(lame_resume(file.path(d, "ck.rds"), nscan_more = 10), "lame")
	expect_true(all(file.exists(beside)))
	expect_identical(sort(grep("lame-write", list.files(d, all.files = TRUE), value = TRUE)), sort(basename(beside[1:4])))
	# a directory read as a checkpoint is refused without R's own warning
	res = r21_warnings(tryCatch(lame_resume(d), error = function(e) e))
	expect_s3_class(res$value, "lame_resume_not_checkpoint")
	expect_identical(res$warnings, character(0))
	# a file name too long to carry the stem is written all the same
	long = file.path(d, paste0(strrep("k", 215), ".rds"))
	expect_true(lame:::.lame_write_whole(long, function(tmp) saveRDS(1, tmp)))
	expect_identical(readRDS(long), 1)
})

test_that("the panels of lame_multi() write their own files", {
	skip_on_cran()
	panels = list(p1 = r21_panel(), p2 = r21_panel(3), p3 = r21_panel(-2))
	d = tempfile("r21_multi_"); dir.create(d)
	on.exit(unlink(d, recursive = TRUE), add = TRUE)
	multi = function(...) suppressWarnings(lame_multi(panels, R = 1, nscan = 60, burn = 10, odens = 5, verbose = FALSE, plot = FALSE, seed = 1, ...))
	# checkpoints: one per panel, each continued with the panel's data
	m = multi(chains = 1, checkpoint_path = file.path(d, "ck.rds"), checkpoint_every = 10)
	expect_setequal(list.files(d), paste0("ck_panel", 1:3, ".rds"))
	for (k in 1:3) {
		more = suppressWarnings(lame_resume(file.path(d, paste0("ck_panel", k, ".rds")), nscan_more = 20, Y = panels[[k]], Xdyad = NULL))
		expect_s3_class(more, "lame")
		expect_identical(more$data_print, m$fits[[k]]$data_print)
	}
	expect_error(suppressWarnings(lame_resume(file.path(d, "ck_panel1.rds"), nscan_more = 20)), class = "lame_resume_missing_object")
	# a shortened argument name is read as lame() reads it
	unlink(list.files(d, full.names = TRUE))
	m = multi(chains = 1, checkpoint_pa = file.path(d, "short.rds"), checkpoint_every = 10)
	expect_setequal(list.files(d), paste0("short_panel", 1:3, ".rds"))
	# periodic saves: one per panel and chain
	unlink(list.files(d, full.names = TRUE))
	m = multi(chains = 2, cores = 1, periodic_save = TRUE, out_file = file.path(d, "of.RData"), save_interval = 0.5)
	expect_setequal(list.files(d), paste0("of_panel", rep(1:3, each = 2), "_chain", 1:2, ".RData"))
	# the chunked log-likelihood of every panel is its own
	unlink(list.files(d, full.names = TRUE))
	m = multi(chains = 1, save_log_lik = "chunked", log_lik_path = file.path(d, "ll"))
	expect_setequal(list.files(d), paste0("ll_panel", 1:3))
	for (k in 1:3) {
		solo = suppressWarnings(r21_lame(panels[[k]], chains = 1, save_log_lik = TRUE))
		expect_equal(unname(read_log_lik(m$fits[[k]])), unname(solo$log_lik))
	}
	# the draws are those of a run that writes nothing
	plain = multi(chains = 1)
	expect_identical(m$beta_shared, plain$beta_shared)
	expect_identical(lapply(m$fits, `[[`, "BETA"), lapply(plain$fits, `[[`, "BETA"))
	# refused: a continuation, and a path that names a directory
	expect_error(multi(chains = 1, resume_from = file.path(d, "ck_panel1.rds")), class = "lame_bad_argument")
	expect_error(multi(chains = 1, checkpoint_path = d), class = "lame_bad_argument")
	expect_error(multi(chains = 1, periodic_save = TRUE, out_file = paste0(d, "/")), class = "lame_bad_argument")
	expect_error(multi(chains = 1, checkpoint_path = 5), class = "lame_bad_argument")
	# one panel: the names as given
	one = suppressMessages(suppressWarnings(lame_multi(panels[1], R = 1, nscan = 60, burn = 10, odens = 5, verbose = FALSE, plot = FALSE, seed = 1,
		chains = 1, checkpoint_path = file.path(d, "one.rds"), checkpoint_every = 10)))
	expect_true(file.exists(file.path(d, "one.rds")))
})

test_that("a step that needs a package that cannot be loaded says so", {
	skip_on_cran()
	local_mocked_bindings(.lame_has_pkg = function(pkg) FALSE, .package = "lame")
	e = expect_error(lame:::.lame_need_pkg("loo", "for loo() and waic()"), class = "lame_package_needed")
	expect_match(conditionMessage(e), "could not be loaded", fixed = TRUE)
	expect_match(conditionMessage(e), "library(loo)", fixed = TRUE)
	y = r21_net(8)
	fit = suppressWarnings(r21_ame(y, save_log_lik = TRUE, dcor = FALSE))
	for (call in list(quote(loo::loo(fit)), quote(loo::waic(fit)))) {
		skip_if_not_installed("loo")
		expect_error(eval(call), class = "lame_package_needed")
	}
})
