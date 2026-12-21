# round 24: update() of an argument the fit function does not take, given as NULL;
# combine_ame_chains() of fits that are not chains of one model; unknown
# arguments of latent_positions(); messages of a required argument left out; the files of a fit after
# the working directory changed

r24_net = function(n = 10, seed = 5) {
	set.seed(seed)
	y = matrix(rnorm(n * n), n, n, dimnames = list(paste0("n", seq_len(n)), paste0("n", seq_len(n))))
	diag(y) = NA
	y
}
r24_panel = function(n = 10) lapply(c(t1 = 1, t2 = 2, t3 = 3), function(t) r24_net(n, seed = t))
r24_quiet = function(expr) suppressWarnings(suppressMessages(expr))
r24_ame = function(y = r24_net(), ..., seed = 1) r24_quiet(ame(y, ..., nscan = 60, burn = 20, odens = 2, seed = seed, chains = 1, verbose = FALSE, plot = FALSE))
r24_lame = function(y = r24_panel(), ...) r24_quiet(lame(y, ..., nscan = 60, burn = 20, odens = 2, chains = 1, verbose = FALSE, plot = FALSE))

test_that("update() refuses an argument the fit function does not take, also when it is given as NULL", {
	skip_on_cran()
	y = r24_net(); yl = r24_panel()
	fits = list(
		ame = r24_ame(y, R = 0),
		lame = r24_lame(yl, R = 0),
		ame_als = r24_quiet(ame_als(y, R = 1, verbose = FALSE)),
		lame_als = r24_quiet(lame_als(yl, R = 1, verbose = FALSE)),
		lame_fast = r24_quiet(lame(yl, R = 1, method = "als", verbose = FALSE)),
		multi = r24_quiet(lame_multi(list(p1 = yl, p2 = yl), R = 0, nscan = 40, burn = 10, odens = 2, chains = 1, verbose = FALSE, plot = FALSE))
	)
	fits$boot = r24_quiet(ame_als_bootstrap(fits$ame_als, R = 40, seed = 1, verbose = FALSE))
	for (k in names(fits)) {
		expect_error(update(fits[[k]], no_such_argument = NULL), class = "lame_unused_argument", info = k)
		expect_error(update(fits[[k]], no_such_argument = NULL, evaluate = FALSE), class = "lame_unused_argument", info = k)
		expect_error(r24_quiet(update(fits[[k]], no_such_argument = 1)), class = "lame_unused_argument", info = k)
	}
	# NULL for an argument the function takes still means its default
	cl = update(fits$ame, R = NULL, evaluate = FALSE)
	expect_false("R" %in% names(cl))
	expect_s3_class(r24_quiet(update(fits$ame, seed = NULL)), "ame")
	# lame_multi() takes the arguments of lame()
	expect_false("R" %in% names(update(fits$multi, R = NULL, evaluate = FALSE)))
})

test_that("combine_ame_chains() pools chains of one model and refuses fits of different models or data", {
	skip_on_cran()
	y = r24_net()
	x = array(rnorm(100), c(10, 10, 1), dimnames = list(rownames(y), rownames(y), "x1"))
	x2 = x; dimnames(x2)[[3]] = "z9"
	a = r24_ame(y, R = 0)
	differs = function(other, field) {
		e = tryCatch(combine_ame_chains(list(a, other), diagnostics = FALSE), error = function(e) e)
		expect_s3_class(e, "lame_chains_differ")
		expect_s3_class(e, "lame_bad_argument")
		expect_match(conditionMessage(e), field, fixed = TRUE)
	}
	differs(r24_ame(1 * (y > 0), R = 0, family = "binary", seed = 2), "family")
	differs(r24_ame(10 * y + 50, R = 0, seed = 2), "data")
	differs(r24_ame(y, R = 1, seed = 2), "R")
	differs(r24_ame(y, R = 0, seed = 2, prior = list(Sab0 = diag(2) * 9)), "prior")
	differs(r24_ame(y, R = 0, seed = 2, Xdyad = x), "coefficients")
	differs(r24_ame((y + t(y)) / 2, R = 0, symmetric = TRUE, seed = 2), "symmetric")
	differs(r24_lame(R = 0), "class")
	e = tryCatch(combine_ame_chains(list(r24_ame(y, R = 0, Xdyad = x), r24_ame(y, R = 0, Xdyad = x2, seed = 2)), diagnostics = FALSE), error = function(e) e)
	expect_s3_class(e, "lame_chains_differ")
	# chains: another seed, length or thinning, with or without the fit statistics
	b = r24_quiet(ame(y, R = 0, nscan = 90, burn = 10, odens = 3, seed = 2, chains = 1, gof = FALSE, verbose = FALSE, plot = FALSE))
	pooled = r24_quiet(combine_ame_chains(list(a, b), diagnostics = FALSE))
	expect_identical(nrow(pooled$BETA), nrow(a$BETA) + nrow(b$BETA))
	# the chains a fit function runs are chains of one model
	pr = list(); attr(pr, "lame_chain_list") = TRUE
	chains = r24_quiet(lame(r24_panel(), R = 1, nscan = 60, burn = 20, odens = 2, chains = 2, cores = 1, prior = pr, verbose = FALSE, plot = FALSE))
	expect_true(is.list(chains) && length(chains) == 2L)
	expect_true(lame:::.lame_chains_one_model(chains))
	expect_s3_class(r24_quiet(combine_ame_chains(chains, diagnostics = FALSE)), "lame")
})

test_that("latent_positions() refuses an argument it does not take, for every kind of fit", {
	skip_on_cran()
	y = r24_net(); yl = r24_panel()
	fits = list(r24_ame(y, R = 1), r24_lame(yl, R = 1), r24_quiet(ame_als(y, R = 1, verbose = FALSE)), r24_quiet(lame_als(yl, R = 1, verbose = FALSE)))
	for (f in fits) {
		expect_s3_class(latent_positions(f), "data.frame")
		expect_error(latent_positions(f, no_such_argument = 1), class = "lame_unused_argument")
		expect_error(latent_positions(f, "zz"), class = "lame_unused_argument")
	}
})

test_that("a required argument left out is named in a message without raw markup", {
	skip_on_cran()
	fit = r24_lame(R = 1)
	e = tryCatch(latent_similarity(fit), error = function(e) e)
	expect_s3_class(e, "lame_bad_argument")
	expect_match(conditionMessage(e), "nodes", fixed = TRUE)
	expect_false(grepl("{.", conditionMessage(e), fixed = TRUE))
	# every exported function called with nothing: its own classed refusal or R's "argument is missing"
	pdf(NULL); on.exit(dev.off(), add = TRUE)
	for (f in getNamespaceExports("lame")) {
		g = get(f, asNamespace("lame"))
		if (!is.function(g)) next
		e = tryCatch({ utils::capture.output(r24_quiet(g())); NULL }, error = function(e) e)
		if (is.null(e)) next
		msg = conditionMessage(e)
		expect_false(grepl("\\{\\.?[a-z_]+[ }]", msg), info = paste(f, msg))
		expect_true(inherits(e, "lame_error") || grepl("is missing, with no default", msg, fixed = TRUE), info = paste(f, msg))
	}
	e = tryCatch(lame(r24_net(), R = 0, nscan = 20, burn = 5, verbose = FALSE), error = function(e) e)
	expect_s3_class(e, "lame_bad_argument")
	expect_match(conditionMessage(e), "ame()", fixed = TRUE)
})

test_that("the files of a fit are recorded in full and found after the working directory changed", {
	skip_on_cran()
	yl = r24_panel()
	first = file.path(tempfile("r24_a")); second = file.path(tempfile("r24_b"))
	dir.create(first); dir.create(second)
	old = setwd(first); on.exit(setwd(old), add = TRUE)
	first = getwd()
	for (ch in 1:2) {
		ll = paste0("ll", ch); ck = paste0("ck", ch, ".rds")
		setwd(first)
		fit = r24_quiet(lame(yl, R = 0, nscan = 60, burn = 20, odens = 2, chains = ch, cores = 1, verbose = FALSE, plot = FALSE,
			save_log_lik = "chunked", log_lik_path = ll, checkpoint_path = ck, checkpoint_every = 20))
		expect_identical(fit$call_values$log_lik_path, file.path(first, ll))
		expect_identical(fit$call_values$checkpoint_path, file.path(first, ck))
		before = dim(read_log_lik(fit))
		setwd(second)
		expect_identical(dim(read_log_lik(fit)), before)
		more = r24_quiet(lame_resume(fit, nscan = 40))
		expect_identical(ncol(read_log_lik(more)), before[2L])
		ck_file = list.files(first, pattern = paste0("^ck", ch, ".*rds$"), full.names = TRUE)[1L]
		from_file = r24_quiet(lame_resume(ck_file, nscan = 40))
		expect_identical(ncol(read_log_lik(from_file)), before[2L])
		# nothing of the fit or of its continuations was written to the directory the session moved to
		expect_identical(list.files(second), character(0))
	}
	# a path that is full already is kept as given; ame() records its periodic save the same way
	setwd(first)
	full = file.path(second, "kept")
	fit = r24_quiet(lame(yl, R = 0, nscan = 40, burn = 10, odens = 2, chains = 1, verbose = FALSE, plot = FALSE, save_log_lik = "chunked", log_lik_path = full))
	expect_identical(fit$call_values$log_lik_path, full)
	a = r24_quiet(ame(r24_net(), R = 0, nscan = 40, burn = 10, odens = 2, chains = 1, verbose = FALSE, plot = FALSE, periodic_save = TRUE, out_file = "saved.rds"))
	expect_identical(a$call_values$out_file, file.path(first, "saved.rds"))
	# a chunk file that is gone is named, with what to do
	unlink(file.path(full, list.files(full)))
	expect_error(read_log_lik(fit), class = "lame_log_lik_missing")
})

test_that("the chain diagnostics refuse fits that are not chains of one model", {
	skip_on_cran()
	y = r24_net(); yl = r24_panel()
	a = r24_ame(y, R = 0); b = r24_ame(y, R = 0, seed = 2)
	expect_true(is.list(r24_quiet(compute_mcmc_diagnostics(list(a, b)))))
	expect_error(r24_quiet(compute_mcmc_diagnostics(list(a, r24_ame(10 * y + 50, R = 0, seed = 2)))), class = "lame_chains_differ")
	expect_error(r24_quiet(compute_mcmc_diagnostics(list(a, r24_ame(y, R = 1, seed = 2)))), class = "lame_chains_differ")
	x = lapply(yl, function(m) array(rnorm(length(m)), c(dim(m), 1), dimnames = c(dimnames(m), list("d"))))
	dyn = function(y, seed) r24_quiet(lame(y, Xdyad = x, R = 0, dynamic_beta = TRUE, nscan = 60, burn = 20, odens = 2, seed = seed, chains = 1, verbose = FALSE, plot = FALSE))
	# chains of moving coefficients, of equal and of unequal length
	d1 = dyn(yl, 1); d2 = dyn(yl, 2)
	expect_true(is.list(r24_quiet(compute_mcmc_diagnostics(list(d1, d2)))))
	d3 = r24_quiet(lame(yl, Xdyad = x, R = 0, dynamic_beta = TRUE, nscan = 80, burn = 20, odens = 2, seed = 3, chains = 1, verbose = FALSE, plot = FALSE))
	dg = r24_quiet(compute_mcmc_diagnostics(list(d1, d3)))
	expect_identical(as.integer(dg$n_chains), 2L)
	e = tryCatch(r24_quiet(compute_mcmc_diagnostics(list(d1, dyn(lapply(yl, function(m) m * 3 + 1), 2)))), error = function(e) e)
	expect_s3_class(e, "lame_chains_differ")
	expect_match(conditionMessage(e), "chain_list", fixed = TRUE)
})

test_that("lame_multi() refuses an argument that neither it nor lame() takes", {
	skip_on_cran()
	yl = r24_panel()
	expect_error(r24_quiet(lame_multi(list(p1 = yl, p2 = yl), R = 0, no_such_argument = 1, nscan = 40, burn = 10, chains = 1, verbose = FALSE, plot = FALSE)),
		class = "lame_unused_argument")
})

test_that("forecast_pit() refuses held-out networks that share no cell with the fit", {
	skip_on_cran()
	yl = r24_panel()
	fit = r24_lame(yl, R = 0)
	other = r24_net(seed = 9); dimnames(other) = list(paste0("z", 1:10), paste0("z", 1:10))
	expect_error(r24_quiet(forecast_pit(fit, y_future = list(other))), class = "lame_pit_no_cells")
	expect_error(r24_quiet(forecast_pit(fit, y_future = list(other))), class = "lame_bad_argument")
	# the same actors are scored
	pit = r24_quiet(forecast_pit(fit, y_future = list(r24_net(seed = 9))))
	expect_gt(pit$n_obs, 0)
})

test_that("evaluate_heldout() pairs named predictions with the observed network by actor name", {
	y = r24_net(); n = nrow(y)
	set.seed(3)
	yp = y + matrix(rnorm(n * n), n, n)
	mask = matrix(FALSE, n, n, dimnames = dimnames(y)); mask[sample(which(!is.na(y)), 30)] = TRUE
	o = rev(seq_len(n))
	ref = evaluate_heldout(y, yp, mask, family = "normal")
	expect_equal(evaluate_heldout(y, yp[o, o], mask, family = "normal")$rmse, ref$rmse)
	expect_equal(evaluate_heldout(y, yp, mask[o, o], family = "normal")$rmse, ref$rmse)
	expect_equal(evaluate_heldout(list(y, y), list(yp[o, o], yp), list(mask, mask[o, o]), family = "normal")$rmse, ref$rmse)
	# without names, or with other names, cells are paired by position
	bare = function(z) { dimnames(z) = NULL; z }
	expect_equal(evaluate_heldout(y, bare(yp), bare(mask), family = "normal")$rmse, ref$rmse)
	expect_false(isTRUE(all.equal(evaluate_heldout(y, bare(yp[o, o]), mask, family = "normal")$rmse, ref$rmse)))
})

test_that("a unipartite fast fit of a network that is not square says what a unipartite network is", {
	set.seed(4)
	y = matrix(rnorm(60), 5, 12, dimnames = list(paste0("r", 1:5), paste0("c", 1:12)))
	expect_error(r24_quiet(ame_als(y, mode = "unipartite", verbose = FALSE)), "same actors in its rows and its columns")
	expect_error(r24_quiet(lame_als(list(y, y), mode = "unipartite", verbose = FALSE)), "same actors in its rows and its columns")
	expect_error(r24_quiet(ame_als(y, mode = "unipartite", verbose = FALSE)), class = "lame_error")
	# without actor names the refusal names the shape, and no actor is listed as NA
	bare = matrix(rnorm(60), 5, 12)
	msgs = character()
	expect_error(suppressWarnings(withCallingHandlers(lame_als(list(bare, bare), mode = "unipartite", verbose = FALSE),
		message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })), "rectangular")
	expect_false(any(grepl("NA", msgs, fixed = TRUE)))
})

test_that("reconstruct_EZ() rebuilds the linear predictor from the design the fit holds", {
	skip_on_cran()
	y = r24_net()
	x = array(rnorm(100), c(10, 10, 1), dimnames = list(rownames(y), rownames(y), "x1"))
	fit = r24_ame(y, R = 0, Xdyad = x)
	# the fit's own design is the only one: there is no argument for another
	expect_identical(names(formals(reconstruct_EZ)), "fit")
	ez = reconstruct_EZ(fit)
	b = colMeans(fit$BETA)
	ref = apply(sweep(fit$X, 3, b, "*"), 1:2, sum) + outer(fit$APM, fit$BPM, "+")
	off = row(ez) != col(ez)
	expect_equal(unname(ez[off]), unname(ref[off]), tolerance = 1e-8)
})
