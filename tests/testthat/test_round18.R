library(lame)

# start values, custom statistics, coefficient names, cell matching and the notes of the fast route

test_that("a workspace object named Sab does not reach the cold start of ame()", {
	set.seed(1)
	Y = matrix(rnorm(100), 10, 10)
	diag(Y) = NA
	fit_ame = function() suppressWarnings(ame(Y, R = 0, nscan = 40, burn = 10, odens = 10, chains = 1, verbose = FALSE, seed = 1))
	f0 = fit_ame()
	assign("Sab", diag(2) * 100, envir = globalenv())
	on.exit(rm("Sab", envir = globalenv()))
	f1 = fit_ame()
	expect_identical(f1$start_vals$Sab, f0$start_vals$Sab)
	expect_identical(f1$BETA, f0$BETA)
})

test_that("gof() refuses a custom statistic that fails or changes shape on any observed period, naming it", {
	set.seed(2)
	Y = lapply(1:3, function(t) {
		m = matrix(rnorm(64), 8, 8, dimnames = list(letters[1:8], letters[1:8]))
		diag(m) = NA
		m
	})
	names(Y) = paste0("t", 1:3)
	Y$t2[1, 2] = NA
	fit = suppressWarnings(lame(Y, R = 0, nscan = 40, burn = 10, odens = 10, chains = 1, verbose = FALSE, seed = 1))
	late = function(y) if (sum(is.na(y)) > nrow(y)) stop("extra NA") else c(m = mean(y, na.rm = TRUE))
	expect_error(gof(fit, custom_gof = late, nsim = 5, verbose = FALSE), "period t2", class = "lame_bad_argument")
	grow = function(y) if (sum(is.na(y)) > nrow(y)) c(a = 1, b = 2) else c(a = 1)
	expect_error(gof(fit, custom_gof = grow, nsim = 5, verbose = FALSE), "Period t2", class = "lame_bad_argument")
	listed = list(fine = function(y) 1, late = function(y) if (sum(is.na(y)) > nrow(y)) stop("extra NA") else 1)
	expect_error(gof(fit, custom_gof = listed, nsim = 5, verbose = FALSE), "period t2", class = "lame_bad_argument")
})

test_that("every reader of dynamic coefficient draws falls back on each missing name on its own", {
	set.seed(3)
	Y = lapply(1:3, function(t) {
		m = matrix(rnorm(64), 8, 8)
		diag(m) = NA
		m
	})
	X = lapply(1:3, function(t) array(rnorm(64), c(8, 8, 1)))
	fit = suppressWarnings(lame(Y, Xdyad = X, R = 0, dynamic_beta = TRUE, nscan = 40, burn = 10, odens = 10, chains = 1,
		verbose = FALSE, seed = 1))
	cn = dimnames(fit$BETA)[[2]]
	dimnames(fit$BETA) = list(NULL, cn, NULL)
	wide = as.vector(outer(cn, paste0("t", 1:3), function(p, t) paste0(p, "[", t, "]")))
	expect_identical(rownames(vcov(fit)), wide)
	expect_identical(rownames(confint(fit)), wide)
	dr = lame:::as_draws.ame(fit)
	expect_identical(dimnames(dr)[[length(dim(dr))]][seq_along(wide)], wide)
	dimnames(fit$BETA) = list(NULL, NULL, paste0("p", 1:3))
	expect_identical(rownames(vcov(fit))[1], "v1[p1]")
})

test_that("observed cells are matched to fitted ones by name, by position when unnamed, else refused", {
	e = matrix(1, 3, 3, dimnames = list(c("a", "b", "c"), c("a", "b", "c")))
	y = matrix(1:9, 3, 3, dimnames = list(c("c", "b", "a"), c("c", "b", "a")))
	expect_identical(lame:::.lame_match_cells(y, e), y[c("a", "b", "c"), c("a", "b", "c")])
	big = matrix(1:16, 4, 4, dimnames = list(c("d", "c", "b", "a"), c("d", "c", "b", "a")))
	expect_identical(lame:::.lame_match_cells(big, e), big[c("a", "b", "c"), c("a", "b", "c")])
	expect_identical(lame:::.lame_match_cells(unname(y), e), unname(y))
	expect_error(lame:::.lame_match_cells(unname(big), e), class = "lame_bad_argument")
	expect_error(lame:::.lame_match_cells(big, unname(e)), class = "lame_bad_argument")
	expect_null(lame:::.lame_match_cells(NULL, e))
})

test_that("a note recorded while the fit is computed reaches the fit", {
	ns = asNamespace("lame")
	make = function() {
		ns$.ae_note_failure("site_x", "a test part", simpleError("boom"))
		list(a = 1)
	}
	top = ns$.ae_notes_open()
	on.exit(ns$.ae_notes_close())
	expect_true(top)
	expect_warning(out <- ns$.ae_notes_attach(make(), top), class = "lame_als_numerical_fallback")
	expect_named(out$numerical_failures, "site_x")
})

test_that("a normal panel in small units carries no note: rejected extrapolations are not part of the fit", {
	skip_on_cran()
	set.seed(7)
	n = 14
	u = matrix(rnorm(n), n, 1)
	v = matrix(rnorm(n), n, 1)
	rn = paste0("a", sprintf("%02d", seq_len(n)))
	Y = lapply(1:3, function(t) {
		y = 0.2 + 1.2 * tcrossprod(u, v) + matrix(rnorm(n * n, 0, 0.5), n)
		dimnames(y) = list(rn, rn)
		diag(y) = NA
		y * 1e-6
	})
	expect_no_warning(g <- lame:::lame_dynamic_als(Y, NULL, family = "normal", dynamic_ab = TRUE, R = 1, verbose = FALSE))
	expect_null(g$numerical_failures)
})

test_that("detect_change_point() refuses a zero innovation scale of the blocks it divides by, and only those", {
	set.seed(3)
	Y = lapply(1:4, function(t) {
		m = matrix(rnorm(64), 8, 8)
		diag(m) = NA
		m
	})
	X = lapply(1:4, function(t) array(rnorm(64), c(8, 8, 1)))
	fit = suppressWarnings(lame(Y, Xdyad = X, R = 0, dynamic_beta = TRUE, nscan = 40, burn = 10, odens = 10, chains = 1,
		verbose = FALSE, seed = 1))
	zero = fit
	zero$SIGMA_BETA[1, "dyad"] = 0
	expect_error(detect_change_point(zero, n_prior_sims = 20, seed = 1), "divide each coefficient step", class = "lame_beta_transition")
	out = detect_change_point(zero, coefs = "intercept", n_prior_sims = 20, seed = 1)
	expect_identical(out, detect_change_point(fit, coefs = "intercept", n_prior_sims = 20, seed = 1))
	neg = fit
	neg$SIGMA_BETA[1, "intercept"] = -1
	expect_error(detect_change_point(neg, n_prior_sims = 20, seed = 1), "nonnegative-scaled", class = "lame_beta_transition")
})
