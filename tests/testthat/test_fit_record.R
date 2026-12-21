library(lame)

# the fit record (R/fit_record.R): what a fit is a fit of, written the same way on every route, and
# read by the functions that compare, pool, continue or refit fits

fr_quiet = function(expr) suppressWarnings(suppressMessages(expr))
fr_check = function(fit) lame:::.lame_record_check(fit)
fr_panel = function(n = 9, periods = 3, seed = 1, count = FALSE) {
	set.seed(seed)
	nm = letters[seq_len(n)]
	Y = lapply(seq_len(periods), function(t) {
		m = matrix(if (count) rpois(n * n, 2) else rnorm(n * n), n, n, dimnames = list(nm, nm))
		diag(m) = NA
		m
	})
	names(Y) = paste0("t", seq_len(periods))
	X = lapply(seq_len(periods), function(t) array(rnorm(n * n), c(n, n, 1), dimnames = list(nm, nm, "x")))
	names(X) = names(Y)
	list(Y = Y, X = X)
}
fr_lame = function(d, ..., seed = 1, chains = 1) {
	fr_quiet(lame(d$Y, d$X, R = 1, nscan = 60, burn = 20, odens = 1, verbose = FALSE, gof = FALSE, seed = seed, chains = chains, ...))
}
fr_ame = function(d, ..., seed = 1, chains = 1) {
	fr_quiet(ame(d$Y[[1]], d$X[[1]], R = 1, nscan = 60, burn = 20, odens = 1, verbose = FALSE, gof = FALSE, seed = seed, chains = chains, ...))
}
fr_class = function(expr) tryCatch({ force(expr); "ran" }, error = function(e) class(e)[1])

test_that("every fit function writes a well-formed record", {
	d = fr_panel()
	fits = list(
		lame_one = fr_lame(d), lame_two = fr_lame(d, chains = 2), ame_one = fr_ame(d), ame_two = fr_ame(d, chains = 2),
		lame_dyn = fr_lame(d, dynamic_ab = TRUE, dynamic_beta = TRUE),
		ame_als = fr_quiet(ame_als(d$Y[[1]], d$X[[1]], R = 1)), lame_als = fr_quiet(lame_als(d$Y, d$X, R = 1)),
		ame_fast = fr_quiet(ame(d$Y[[1]], d$X[[1]], R = 1, method = "als")),
		lame_fast = fr_quiet(lame(d$Y, d$X, R = 1, method = "als", dynamic_ab = TRUE))
	)
	for (nm in names(fits)) expect_identical(fr_check(fits[[nm]]), character(0), info = nm)
	rec = lapply(fits, function(f) f$record)
	expect_identical(unname(vapply(rec, `[[`, "", "fit_fn")),
		c("lame", "lame", "ame", "ame", "lame", "ame_als", "lame_als", "ame_als", "lame_als"))
	expect_identical(unname(vapply(rec, `[[`, "", "method")), rep(c("mcmc", "als"), c(5, 4)))
	# the same fields of the model on every route, the chains of a sampler fit only
	for (nm in names(fits)) expect_identical(names(rec[[nm]]$model), lame:::.lame_record_model_fields, info = nm)
	expect_identical(vapply(rec[1:5], function(r) nrow(r$chains), 1L), c(lame_one = 1L, lame_two = 2L, ame_one = 1L, ame_two = 2L, lame_dyn = 1L))
	expect_true(all(vapply(rec[6:9], function(r) is.null(r$chains), TRUE)))
	# the model as resolved
	m = rec$lame_one$model
	expect_identical(m[c("family", "mode", "symmetric", "intercept", "rvar", "cvar", "dcor", "sampler")],
		list(family = "normal", mode = "unipartite", symmetric = FALSE, intercept = TRUE, rvar = TRUE, cvar = TRUE, dcor = TRUE, sampler = "gibbs"))
	expect_identical(m$coefficients, colnames(fits$lame_one$BETA))
	expect_identical(m$n_time, 3L)
	expect_null(m$dynamic_beta_kind)
	expect_false(is.null(rec$lame_dyn$model$dynamic_beta_kind))
	expect_true(rec$lame_dyn$model$dynamic_ab)
	# the panels of lame_multi() are fits of lame(), each with its record
	mm = fr_quiet(lame_multi(list(p1 = d$Y, p2 = d$Y), R = 1, nscan = 40, burn = 10, odens = 1, verbose = FALSE, gof = FALSE, seed = 1, chains = 1))
	for (f in mm$fits) expect_identical(fr_check(f), character(0))
})

test_that("the record of a model does not depend on how its call is written", {
	d = fr_panel()
	a = fr_lame(d)
	# defaults written out, the network as an array, a whole-number rank
	arr = array(unlist(d$Y), c(9, 9, 3), dimnames = list(letters[1:9], letters[1:9], names(d$Y)))
	b = fr_quiet(lame(arr, d$X, R = 1L, nscan = 60, burn = 20, odens = 1, verbose = FALSE, gof = FALSE, seed = 2, chains = 1,
		family = "normal", mode = "unipartite", symmetric = FALSE, dynamic_uv_kind = "ar1", dynamic_beta_kind = "ar1",
		sampler = "gibbs", prior = list(), rvar = TRUE, cvar = TRUE, dcor = TRUE, intercept = TRUE))
	expect_identical(lame:::.lame_record_differs(a$record, b$record), character(0))
	expect_identical(fr_class(combine_ame_chains(list(a, b), diagnostics = FALSE)), "ran")
	# what a chain is run with is no part of the model
	cc = fr_quiet(lame(d$Y, d$X, R = 1, nscan = 80, burn = 10, odens = 2, verbose = FALSE, gof = TRUE, seed = 3, chains = 1))
	expect_identical(lame:::.lame_record_differs(a$record, cc$record), character(0))
})

test_that("fits that differ in any field of the model, or in the data, are not chains of one model", {
	d = fr_panel(); dp = fr_panel(count = TRUE)
	differs = function(a, b) {
		e = tryCatch(combine_ame_chains(list(a, b), diagnostics = FALSE), error = function(e) e)
		if (!inherits(e, "lame_chains_differ")) return("pooled")
		sub("\\.$", "", sub(".*differs from the first in ", "", grep("differs from the first", strsplit(cli::ansi_strip(conditionMessage(e)), "\n")[[1]], value = TRUE)))
	}
	base = fr_lame(d)
	expect_identical(differs(base, fr_lame(d, seed = 2)), "pooled")
	expect_match(differs(base, fr_quiet(lame(d$Y, d$X, R = 2, nscan = 60, burn = 20, odens = 1, verbose = FALSE, gof = FALSE, seed = 2, chains = 1))), "R")
	expect_match(differs(base, fr_lame(d, seed = 2, rvar = FALSE)), "rvar")
	expect_match(differs(base, fr_lame(d, seed = 2, prior = list(Sab0 = diag(2) * 5))), "prior")
	expect_match(differs(base, fr_lame(d, seed = 2, g = 3)), "g")
	other = d; other$Y[[2]][1, 2] = other$Y[[2]][1, 2] + 1
	expect_match(differs(base, fr_lame(other, seed = 2)), "data")
	# options whose default is NULL or a set of choices (holes of the first version of the check)
	pois = function(...) fr_quiet(lame(dp$Y, R = 1, family = "poisson", nscan = 60, burn = 20, odens = 1, verbose = FALSE, gof = FALSE, chains = 1, ...))
	expect_match(differs(pois(seed = 1), pois(seed = 2, period_exposure = c(1, 2, 3))), "period_exposure")
	expect_match(differs(fr_lame(d, dynamic_ab = TRUE), fr_lame(d, dynamic_ab = TRUE, seed = 2, time_index = c(1, 2, 4))), "time_index")
	set.seed(4)
	Yo = lapply(d$Y, function(y) { z = matrix(sample(1:3, 81, TRUE), 9, 9, dimnames = dimnames(y)); diag(z) = NA; z })
	ord = function(...) fr_quiet(lame(Yo, R = 0, family = "ordinal", nscan = 60, burn = 20, odens = 1, verbose = FALSE, gof = FALSE, chains = 1, ...))
	expect_match(differs(ord(seed = 1), ord(seed = 2, ordinal_cutpoints = "explicit")), "ordinal_cutpoints")
	aord = function(...) fr_quiet(ame(Yo[[1]], R = 0, family = "ordinal", nscan = 60, burn = 20, odens = 1, verbose = FALSE, gof = FALSE, chains = 1, ...))
	expect_match(differs(aord(seed = 1), aord(seed = 2, ordinal_cutpoints = "explicit")), "ordinal_cutpoints")
	# fits of different functions
	expect_match(differs(fr_ame(d), base), "class")
})

test_that("a pooled fit says which chains it holds, however it was pooled", {
	d = fr_panel()
	one = fr_lame(d, seed = 1); two = fr_lame(d, seed = 2)
	drv = fr_lame(d, chains = 2, seed = 1); drv2 = fr_lame(d, chains = 2, seed = 5)
	# the fit function and combine_ame_chains() write the same fields
	by_hand = fr_quiet(combine_ame_chains(list(one, two), diagnostics = FALSE))
	for (f in list(drv, by_hand)) {
		ch = f$record$chains
		expect_identical(fr_check(f), character(0))
		expect_identical(f$chains, 2L); expect_identical(f$n_chains, 2L); expect_true(f$is_combined)
		expect_equal(f$chain_seeds, ch$seed)
		expect_identical(f$chain_indicator, rep(1:2, ch$draws))
		expect_identical(sum(ch$draws), nrow(f$BETA))
		expect_length(f$chain_start_vals, 2L)
	}
	expect_equal(by_hand$chain_seeds, c(1, 2))
	expect_equal(drv$record$chains$next_seed, drv$auto_extend$next_seeds)
	# fits that already pool chains bring every chain: four chains, compared as four
	four = fr_quiet(combine_ame_chains(list(drv, drv2)))
	expect_identical(fr_check(four), character(0))
	expect_identical(four$chains, 4L)
	expect_equal(four$chain_seeds, c(drv$chain_seeds, drv2$chain_seeds))
	expect_identical(four$diagnostics$n_chains, 4L)
	expect_identical(four$diagnostics$n_samples, as.integer(c(drv$record$chains$draws, drv2$record$chains$draws)))
	expect_identical(tabulate(four$chain_indicator), four$diagnostics$n_samples)
	expect_length(four$chain_start_vals, 4L)
	expect_null(four$rhat); expect_null(four$auto_extend)
	# a pooled fit and one chain
	three = fr_quiet(combine_ame_chains(list(drv, two), diagnostics = FALSE))
	expect_identical(three$chains, 3L)
	expect_identical(fr_quiet(compute_mcmc_diagnostics(list(drv, two)))$n_chains, 3L)
	# the pooled draws are the draws of the fits, in their order
	expect_identical(unname(four$BETA), unname(rbind(drv$BETA, drv2$BETA)))
})

test_that("lame_resume() continues every chain a fit holds, from the seed its record names", {
	d = fr_panel()
	one = fr_lame(d, seed = 1); two = fr_lame(d, seed = 2); drv = fr_lame(d, chains = 2, seed = 1)
	r1 = fr_quiet(lame_resume(one, nscan_more = 30))
	expect_identical(fr_check(r1), character(0))
	expect_equal(r1$record$chains$seed, one$record$chains$next_seed)
	expect_equal(r1$record$chains$draws, 30)
	rd = fr_quiet(lame_resume(drv, nscan_more = 30))
	expect_identical(fr_check(rd), character(0))
	# several chains start beyond every seed the fit has used (its chains are 1000 apart)
	expect_equal(rd$chain_seeds, drv$record$chains$next_seed + 1000)
	# a fit pooled by hand: every chain is continued, as for the fit of a call with chains = 2
	by_hand = fr_quiet(combine_ame_chains(list(one, two), diagnostics = FALSE))
	rh = fr_quiet(lame_resume(by_hand, nscan_more = 30))
	expect_identical(rh$chains, 2L)
	nx = c(one$record$chains$next_seed, two$record$chains$next_seed)
	expect_equal(rh$chain_seeds, nx + diff(range(nx)))
	expect_equal(unname(rh$BETA[rh$chain_indicator == 1, ]), unname(fr_quiet(lame_resume(one, nscan_more = 30, seed = rh$chain_seeds[1]))$BETA))
	# no continued chain is handed a seed another chain has used: the chains are 1000 apart, and two continuations of
	# 1000 sweeps each once gave chain 1 the seed chain 2 had just run
	c1 = fr_quiet(lame_resume(drv, nscan_more = 1000)); c2 = fr_quiet(lame_resume(c1, nscan_more = 1000))
	used = c(drv$chain_seeds, c1$chain_seeds, c2$chain_seeds)
	expect_identical(anyDuplicated(used), 0L)
	expect_true(min(c1$chain_seeds) >= max(drv$record$chains$next_seed))
	expect_true(min(c2$chain_seeds) >= max(c1$record$chains$next_seed))
	expect_lt(abs(cor(c2$BETA[c2$chain_indicator == 1, 1], c1$BETA[c1$chain_indicator == 2, 1])), 0.5)
	# chains pooled from one seed are copies: continued, each copy gets a seed of its own and they part
	twins = fr_quiet(combine_ame_chains(list(one, one), diagnostics = FALSE))
	said = character(0)
	rt = withCallingHandlers(suppressWarnings(lame_resume(twins, nscan_more = 30)), message = function(m) {
		if (inherits(m, "lame_resume_copies")) said <<- c(said, conditionMessage(m))
		invokeRestart("muffleMessage")
	})
	expect_match(said, "Chain 2 had the seed of an earlier chain")
	expect_identical(anyDuplicated(rt$chain_seeds), 0L)
	expect_false(identical(rt$BETA[rt$chain_indicator == 1, ], rt$BETA[rt$chain_indicator == 2, ]))
	# a seed given anew is used as a fit uses it
	expect_equal(fr_quiet(lame_resume(drv, nscan_more = 30, seed = 99))$chain_seeds, c(99, 1099))
	expect_error(fr_quiet(lame_resume(drv, nscan_more = 30, seed = "a")), class = "lame_error")
	# a pooled fit that does not hold the state of its chains is not continued as if it were one chain
	bare = by_hand; bare$chain_start_vals = NULL
	expect_error(lame_resume(bare, nscan_more = 30), class = "lame_resume_no_state")
	# a chain is continued on its own data
	Y = d$Y
	expect_error(lame_resume(one, nscan_more = 30, Y = lapply(Y, function(y) y + 50)), class = "lame_resume_other_data")
	expect_error(lame_resume(drv, nscan_more = 30, Xdyad = lapply(d$X, function(x) 2 * x)), class = "lame_resume_other_data")
	same = fr_quiet(lame_resume(one, nscan_more = 30, Y = Y))
	expect_identical(same$BETA, r1$BETA)
	ck = file.path(tempfile("fr_ck"), "ck.rds"); dir.create(dirname(ck))
	cut = fr_quiet(lame(d$Y, d$X, R = 1, nscan = 60, burn = 20, odens = 1, verbose = FALSE, gof = FALSE, seed = 1, chains = 1,
		checkpoint_path = ck, checkpoint_every = 20))
	expect_error(lame_resume(ck, nscan_more = 30, Y = lapply(Y, function(y) y + 50)), class = "lame_resume_other_data")
	expect_identical(fr_class(fr_quiet(lame_resume(ck, nscan_more = 30, Y = Y, Xdyad = d$X))), "ran")
})

test_that("update() writes its likelihood chunks beside those of the fit it is made from", {
	d = fr_panel()
	dir_a = tempfile("fr_upd"); dir.create(dir_a)
	old = setwd(dir_a); on.exit(setwd(old), add = TRUE)
	reads = function(f) fr_class(read_log_lik(f))
	ll = function(path, ...) fr_quiet(lame(d$Y, R = 1, nscan = 40, burn = 10, odens = 2, verbose = FALSE, gof = FALSE, seed = 1,
		save_log_lik = "chunked", log_lik_path = path, ...))
	f = ll("ll", chains = 1)
	expect_identical(basename(f$record$files$log_lik_path), "ll")
	u = fr_quiet(update(f, seed = 2)); u2 = fr_quiet(update(u, seed = 3)); u3 = fr_quiet(update(f, seed = 4))
	expect_identical(basename(c(u$record$files$log_lik_path, u2$record$files$log_lik_path, u3$record$files$log_lik_path)),
		c("ll_update1", "ll_update2", "ll_update3"))
	expect_identical(vapply(list(f, u, u2, u3), reads, ""), rep("ran", 4))
	expect_identical(basename(as.character(u$call$log_lik_path)), "ll_update1")
	# a path given anew is the user's
	expect_identical(basename(fr_quiet(update(f, seed = 5, log_lik_path = "mine"))$record$files$log_lik_path), "mine")
	# two chains, and the panels of lame_multi()
	g = ll("two", chains = 2); ug = fr_quiet(update(g, seed = 2))
	expect_setequal(basename(ug$record$files$log_lik_path), c("two_update1_chain1", "two_update1_chain2"))
	expect_identical(c(reads(g), reads(ug)), c("ran", "ran"))
	m = fr_quiet(lame_multi(list(p1 = d$Y, p2 = d$Y), R = 1, nscan = 40, burn = 10, odens = 2, seed = 1, verbose = FALSE, gof = FALSE,
		chains = 1, save_log_lik = "chunked", log_lik_path = "mm"))
	um = fr_quiet(update(m, seed = 2))
	expect_true(all(c("mm_panel1", "mm_panel2", "mm_update1_panel1", "mm_update1_panel2") %in% list.files(dir_a)))
	expect_identical(vapply(c(m$fits, um$fits), reads, ""), c(p1 = "ran", p2 = "ran", p1 = "ran", p2 = "ran"))
	# when the files of the original are gone there is nothing to keep, and the call's own path is used
	unlink(file.path(dir_a, "ll"), recursive = TRUE)
	expect_identical(basename(fr_quiet(update(f, seed = 6))$record$files$log_lik_path), "ll")
})

test_that("a fit saved by an earlier build is read through the same record", {
	d = fr_panel()
	one = fr_lame(d, seed = 1); two = fr_lame(d, seed = 2); drv = fr_lame(d, chains = 2, seed = 1); a = fr_ame(d, chains = 2)
	strip = function(f) { f$record = NULL; f }
	for (f in list(one, drv, a)) {
		rec = lame:::.lame_record(strip(f))
		expect_true(rec$derived)
		expect_identical(lame:::.lame_record_differs(rec, f$record), character(0))
		expect_equal(rec$chains$draws, f$record$chains$draws)
		expect_equal(rec$chains$seed, f$record$chains$seed)
		expect_equal(rec$chains$next_seed, f$record$chains$next_seed)
	}
	# pooled, continued and compared as fits of this build are
	old_pool = fr_quiet(combine_ame_chains(list(strip(one), strip(two)), diagnostics = FALSE))
	new_pool = fr_quiet(combine_ame_chains(list(one, two), diagnostics = FALSE))
	expect_identical(old_pool$BETA, new_pool$BETA)
	expect_equal(old_pool$chain_seeds, new_pool$chain_seeds)
	expect_identical(fr_quiet(lame_resume(strip(drv), nscan_more = 30))$BETA, fr_quiet(lame_resume(drv, nscan_more = 30))$BETA)
	other = d; other$Y[[1]][2, 3] = 9
	expect_error(combine_ame_chains(list(strip(one), strip(fr_lame(other, seed = 2))), diagnostics = FALSE), class = "lame_chains_differ")
})

test_that("a warm-start refit of a fast fit carries the record of the same model, on the data it was refitted to", {
	d = fr_panel()
	f1 = fr_quiet(ame_als(d$Y[[1]], d$X[[1]], R = 1)); f2 = fr_quiet(lame_als(d$Y, d$X, R = 1))
	f3 = fr_quiet(lame(d$Y, d$X, R = 1, method = "als", dynamic_ab = TRUE))
	for (f in list(f1, f2, f3)) {
		r = fr_quiet(ame_als_refit(f))
		expect_identical(fr_check(r), character(0))
		expect_identical(r$record$model, f$record$model)
		expect_identical(r$record$data, f$record$data)
		expect_identical(r$record$fit_fn, f$record$fit_fn)
	}
	r2 = fr_quiet(ame_als_refit(f1, Y_new = d$Y[[1]] + 1))
	expect_identical(fr_check(r2), character(0))
	expect_identical(r2$record$model, f1$record$model)
	expect_false(identical(r2$record$data, f1$record$data))
})

test_that("a chain pooled twice is named, and the chains of one fit are not taken for copies", {
	d = fr_panel()
	one = fr_lame(d, seed = 1); drv = fr_lame(d, chains = 2, seed = 1); late = fr_lame(d, chains = 2, seed = 1001)
	copies = function(expr) {
		got = character(0)
		withCallingHandlers(suppressMessages(expr), warning = function(w) {
			if (inherits(w, "lame_chains_copies")) got <<- c(got, conditionMessage(w))
			invokeRestart("muffleWarning")
		})
		got
	}
	# one fit of two chains, alone in a list: its two chains are compared with each other
	expect_identical(copies(dg <- compute_mcmc_diagnostics(list(drv))), character(0))
	expect_equal(dg$n_chains %||% 2L, 2L)
	expect_identical(copies(compute_mcmc_diagnostics(list(drv, fr_lame(d, chains = 2, seed = 5)))), character(0))
	# the same fit twice
	expect_match(copies(compute_mcmc_diagnostics(list(one, one))), "All chains are identical")
	expect_match(copies(combine_ame_chains(list(one, one))), "All chains are identical")
	expect_match(copies(combine_ame_chains(list(one, one), diagnostics = FALSE)), "All chains are identical")
	# two fits of two chains whose seeds meet: chain 1 of the second is chain 2 of the first
	expect_equal(c(drv$chain_seeds, late$chain_seeds), c(1, 1001, 1001, 2001))
	expect_match(copies(four <- combine_ame_chains(list(drv, late))), "Chain 3 holds the draws of an earlier chain")
	# the diagnostics leave the copy out; the pooled fit holds what it was given
	expect_identical(four$diagnostics$n_chains, 3L)
	# the same fit of two chains twice: its two chains are compared, the two copies are named
	expect_match(copies(twice <- compute_mcmc_diagnostics(list(drv, drv))), "Chains 3 and 4 hold the draws of an earlier chain")
	expect_identical(twice$n_chains, 2L)
	expect_equal(twice$rhat, suppressMessages(compute_mcmc_diagnostics(list(drv)))$rhat)
	expect_match(copies(combine_ame_chains(list(drv, late), diagnostics = FALSE)), "Chain 3")
	expect_identical(four$chains, 4L)
})

test_that("both ways into a fast fit write the same record", {
	d = fr_panel()
	same = function(a, b) {
		ra = a$record; rb = b$record
		ra$fit_fn = rb$fit_fn = NULL
		expect_identical(ra, rb)
		expect_true(is.list(a$record$model$prior))
	}
	same(fr_quiet(ame_als(d$Y[[1]], d$X[[1]], R = 1, family = "normal")), fr_quiet(ame(d$Y[[1]], d$X[[1]], R = 1, family = "normal", method = "als")))
	same(fr_quiet(lame_als(d$Y, d$X, R = 1, family = "normal")), fr_quiet(lame(d$Y, d$X, R = 1, family = "normal", method = "als")))
})
