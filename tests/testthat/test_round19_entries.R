library(lame)

# the fast entry functions without Y, and interrupts and time limits inside chains, replicates and starts

time_limit_error = function() simpleError(gettext("reached elapsed time limit", domain = "R"))
interrupt_error = function() tryCatch(
	lame:::.lame_abort("Sampling interrupted by the user.", class = "lame_interrupted"),
	error = function(e) e
)

test_that("ame_als() and lame_als() without Y stop once, naming their own call, with no warning", {
	for (ex in list(quote(ame_als(R = 1)), quote(lame_als(R = 1)))) {
		w = character(0)
		e = tryCatch(
			withCallingHandlers(eval(ex), warning = function(c) {
				w <<- c(w, conditionMessage(c))
				invokeRestart("muffleWarning")
			}),
			error = function(e) e
		)
		expect_s3_class(e, "error")
		expect_match(conditionMessage(e), "argument \"Y\" is missing")
		expect_identical(conditionCall(e), ex)
		expect_identical(w, character(0))
	}
})

test_that("a condition that ends the call is told from other errors", {
	expect_true(lame:::.lame_halts(time_limit_error()))
	expect_true(lame:::.lame_halts(simpleError(gettext("reached CPU time limit", domain = "R"))))
	expect_true(lame:::.lame_halts(interrupt_error()))
	expect_true(lame:::.lame_halts(structure(class = c("interrupt", "condition"), list())))
	# the limit's message carried inside another error's (R's loader hands it on so) is a stop too
	expect_true(lame:::.lame_halts(simpleError(paste0(".onLoad failed in loadNamespace() for 'x', details:\n  call: f()\n  error: ",
		gettext("reached elapsed time limit", domain = "R")))))
	expect_false(lame:::.lame_halts(simpleError("the limit of the elapsed time was nearly reached")))
	expect_false(lame:::.lame_halts(simpleWarning(gettext("reached elapsed time limit", domain = "R"))))
	h = lame:::.lame_halt_through(function(e) "handled")
	expect_identical(tryCatch(stop("other"), error = h), "handled")
	expect_error(tryCatch(stop(time_limit_error()), error = h), "reached elapsed time limit")
	expect_error(tryCatch(stop(interrupt_error()), error = h), class = "lame_interrupted")
})

test_that("an interrupt or a time limit in one chain ends the run: no further chain starts", {
	set.seed(1)
	Y = matrix(rnorm(100), 10, 10)
	diag(Y) = NA
	for (cnd in list(interrupt_error(), time_limit_error())) {
		started = 0L
		local_mocked_bindings(.lame_chain_worker = function(fun, args) {
			started <<- started + 1L
			list(res = cnd, conds = list())
		}, .package = "lame")
		e = tryCatch(ame(Y, R = 0, nscan = 40, burn = 10, odens = 10, chains = 3, cores = 1, verbose = FALSE, seed = 1), error = function(e) e)
		expect_identical(conditionMessage(e), conditionMessage(cnd))
		expect_identical(class(e), class(cnd))
		expect_identical(started, 1L)
	}
})

test_that("a time limit or an interrupt in a bootstrap replicate ends ame_als(bootstrap = ), not retried", {
	withr::local_options(lame.cores = 1L)
	set.seed(2)
	Y = matrix(rnorm(144), 12, 12)
	diag(Y) = NA
	for (cnd in list(time_limit_error(), interrupt_error())) {
		calls = 0L
		local_mocked_bindings(ame_als_refit = function(...) {
			calls <<- calls + 1L
			stop(cnd)
		}, .package = "lame")
		e = tryCatch(ame_als(Y, R = 0, bootstrap = 40, verbose = FALSE, seed = 1), error = function(e) e)
		expect_identical(conditionMessage(e), conditionMessage(cnd))
		expect_true(inherits(e, class(cnd)[1L]))
		expect_identical(calls, 1L)
	}
})

test_that("the forked map runs no further piece after one ends in a time limit, and raises it", {
	ran = integer(0)
	fn = function(j) {
		ran <<- c(ran, j)
		if (j == 2L) stop(time_limit_error())
		j
	}
	recs = lame:::.ae_fork_map(4L, fn, 1L)
	expect_identical(ran, 1:2)
	expect_identical(lame:::.ae_fork_take(recs[[1L]], fn, 1L), 1L)
	expect_error(lame:::.ae_fork_take(recs[[2L]], fn, 2L), "reached elapsed time limit")
	expect_error(lame:::.ae_fork_take(recs[[3L]], fn, 3L), "reached elapsed time limit")
	expect_identical(ran, 1:2)
})
