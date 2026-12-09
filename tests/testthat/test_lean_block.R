skip_on_cran()

# lean-first ladder: which calls start with a pilot on the lean schedule

lean_panel = function(family = "binary", n = 8L, nt = 3L, seed = 5) {
	set.seed(seed)
	nm = paste0("a", seq_len(n))
	Y = lapply(seq_len(nt), function(t) {
		m = matrix(rnorm(n * n), n, n, dimnames = list(nm, nm))
		if (family == "binary") m = 1 * (m > 0.3)
		diag(m) = NA
		m
	})
	names(Y) = paste0("t", seq_len(nt))
	Y
}

# every call of the compiled sampler: requested and run schedule
lean_log = new.env()
lean_core = local({
	orig = lame:::.ame_core_call
	function(dat, prior, init, burn, nscan, store_at, store, progress, progress_state = FALSE, ctl_extra = NULL) {
		out = orig(dat, prior, init, burn, nscan, store_at, store, progress, progress_state, ctl_extra)
		lean_log$calls = rbind(
			lean_log$calls,
			data.frame(asked = isTRUE(ctl_extra$lean), ran = isTRUE(out$lean), burn = burn, nscan = nscan)
		)
		out
	}
})
quiet_lean = function(expr) suppressMessages(suppressWarnings(expr))
# the gate flags nothing on R-hat; drift is flagged on the chain-moving calls listed in `drift`
lean_mocks = function(drift = integer(0), pass = NULL, env = parent.frame()) {
	k = 0L
	local_mocked_bindings(.ame_core_call = lean_core, .package = "lame", .env = env)
	local_mocked_bindings(.lame_gate_flagged = function(tab, ...) tab[0, , drop = FALSE], .package = "lame", .env = env)
	local_mocked_bindings(.lame_chain_moving = function(fit, ...) {
		k <<- k + 1L
		if (k %in% drift) data.frame(
			parameter = "rho_uv", mean_first = 0, mean_last = 1, z = 9, shift = 3, text = "rho_uv",
			stringsAsFactors = FALSE
		)
		else data.frame(parameter = character(0), text = character(0))
	}, .package = "lame", .env = env)
	if (!is.null(pass)) local_mocked_bindings(
		.lame_pilot_pass = function(fits, scale) pass,
		.package = "lame",
		.env = env
	)
}

test_that("a pilot that passes runs the first block lean; the extension after it runs every draw after a burn-in", {
	withr::local_options(lame.cores = 1L)
	# chain-moving calls 1-2 are the pilot's, 3-4 the first block's
	lean_mocks(drift = 3:4, pass = TRUE)
	lean_log$calls = NULL
	Y = lean_panel()
	f = quiet_lean(lame(
		Y,
		R = 1,
		family = "binary",
		dynamic_uv = TRUE,
		burn = 20,
		nscan = 240,
		odens = 1,
		seed = 3,
		verbose = FALSE,
		chains = 2
	))
	cl = lean_log$calls
	expect_identical(nrow(cl), 6L)
	# pilot: lean, the call's burn-in, a quarter of nscan (at least 60 kept draws)
	expect_true(all(cl$asked[1:2] & cl$ran[1:2]))
	expect_equal(cl$burn[1:2], c(20, 20))
	expect_equal(cl$nscan[1:2], c(60, 60))
	# first block: lean from the pilot's end
	expect_true(all(cl$asked[3:4] & cl$ran[3:4]))
	expect_equal(cl$burn[3:4], c(0, 0))
	expect_equal(cl$nscan[3:4], c(240, 240))
	# extension: every draw, after the call's burn-in; the pilot is not an extension
	expect_false(any(cl$asked[5:6] | cl$ran[5:6]))
	expect_equal(cl$burn[5:6], c(20, 20))
	expect_identical(f$auto_extend$extensions, 1L)
	expect_null(f$lean_block)
	# a continuation runs every draw
	lean_log$calls = NULL
	g = quiet_lean(lame_resume(f, nscan_more = 240))
	expect_gt(nrow(lean_log$calls), 0L)
	expect_false(any(lean_log$calls$asked | lean_log$calls$ran))
})

test_that("a pilot that does not pass is followed by every draw after a burn-in", {
	withr::local_options(lame.cores = 1L)
	lean_mocks(pass = FALSE)
	lean_log$calls = NULL
	f = quiet_lean(lame(
		lean_panel(),
		R = 1,
		family = "binary",
		dynamic_uv = TRUE,
		burn = 20,
		nscan = 240,
		odens = 1,
		seed = 3,
		verbose = FALSE,
		chains = 2
	))
	cl = lean_log$calls
	expect_identical(nrow(cl), 4L)
	expect_true(all(cl$ran[1:2]))
	expect_false(any(cl$asked[3:4] | cl$ran[3:4]))
	expect_equal(cl$burn[3:4], c(20, 20))
	expect_identical(f$auto_extend$extensions, 0L)
})

test_that("single chains, calls without extensions and other classes run every draw", {
	withr::local_options(lame.cores = 1L)
	lean_mocks()
	run = function(...) {
		lean_log$calls = NULL
		quiet_lean(lame(R = 1, dynamic_uv = TRUE, burn = 20, nscan = 240, odens = 1, seed = 3, verbose = FALSE, ...))
		lean_log$calls
	}
	Y = lean_panel()
	for (cl in list(
		run(Y, family = "binary", chains = 1),
		run(Y, family = "binary", chains = 2, prior = list(chain_extensions = 0)),
		run(lean_panel("normal"), family = "normal", chains = 2)
	)) {
		expect_gt(nrow(cl), 0L)
		expect_false(any(cl$asked | cl$ran))
	}
})
