library(lame)

# three steps that had no test: the header of a verbose bootstrap, the header of a verbose penalised
# dynamic fit, and the fast route's own refusal of a rank-deficient regression design

messages_of = function(expr) {
	msgs = character(0)
	value = withCallingHandlers(
		expr,
		message = function(m) {
			msgs <<- c(msgs, cli::ansi_strip(conditionMessage(m)))
			invokeRestart("muffleMessage")
		}
	)
	list(value = value, msgs = msgs)
}

test_that("a verbose bootstrap of a fast fit prints its header", {
	set.seed(11); n = 12
	Y = matrix(rnorm(n * n), n, n); diag(Y) = NA
	out = messages_of(ame_als(Y, R = 1, bootstrap = 40, verbose = TRUE, seed = 1))
	expect_s3_class(out$value, "ame_als")
	expect_true(any(grepl("Bootstrap for fast AME fit", out$msgs, fixed = TRUE)))
	expect_true(any(grepl("Replicates: 40", out$msgs, fixed = TRUE)))
	expect_true(any(grepl("Network: 12 x 12, 1 time slice, R = 1", out$msgs, fixed = TRUE)))
})

test_that("a verbose penalised dynamic fit prints its header", {
	set.seed(12); n = 12
	Yl = lapply(1:4, function(t) {
		y = matrix(rnorm(n * n), n, n); diag(y) = NA
		dimnames(y) = list(paste0("a", 1:n), paste0("a", 1:n))
		y
	})
	names(Yl) = paste0("t", 1:4)
	out = messages_of(suppressWarnings(lame(
		Yl, R = 1, dynamic_ab = TRUE, method = "als", verbose = TRUE,
		prior = structure(list(), lame_als_estimator = "none")
	)))
	expect_identical(out$value$bias_correct$method, "none")
	expect_true(any(grepl("Dynamic ALS / MAP point fit", out$msgs, fixed = TRUE)))
	expect_true(any(grepl("Network: 12 x 12, 4 time slices, R = 1", out$msgs, fixed = TRUE)))
	expect_true(any(grepl("Dynamic UV: FALSE | Dynamic additive effects: TRUE", out$msgs, fixed = TRUE)))
})

test_that("the fast route's own refusal of a rank-deficient design names the aliased column", {
	set.seed(13); nr = 7; nc = 7; p = 2; Tt = 2
	X = array(rnorm(nr * nc * p * Tt), c(nr, nc, p, Tt), dimnames = list(NULL, NULL, c("x1", "x2"), NULL))
	Z = array(rnorm(nr * nc * Tt), c(nr, nc, Tt))
	mask = array(TRUE, c(nr, nc, Tt))
	design = function(X) cbind(1, c(X[, , 1, ]), c(X[, , 2, ]))
	# an aliased column: the refusal shared with ame() and lame()
	Xa = X; Xa[, , 2, ] = 2 * Xa[, , 1, ]
	e1 = tryCatch(lame:::.ae_bcd_refuse_rank(Xa, Z, mask, crossprod(design(Xa)), p, nr, nc, Tt), error = function(e) e)
	expect_s3_class(e1, "lame_design_rank")
	expect_match(conditionMessage(e1), "x2")
	# a cross-product that is rank-deficient where the shared check passes: the refusal of this route
	e2 = tryCatch(lame:::.ae_bcd_refuse_rank(X, Z, mask, crossprod(design(Xa)), p, nr, nc, Tt), error = function(e) e)
	expect_s3_class(e2, "lame_design_rank")
	expect_match(conditionMessage(e2), "exactly\\s+rank-deficient")
	expect_match(conditionMessage(e2), "x2")
})
