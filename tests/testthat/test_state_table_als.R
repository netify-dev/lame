library(lame)

# the state-by-method table of the static fast fits: ame_als(), lame_als(), ame() and lame() with
# method = "als" and no moving term, and their bootstraps (helper-state-table.R, helper-state-table-als.R)

test_that("the table holds every method registered for ame_als, lame_als, boot_ame and their summaries", {
	# the S3 methods NAMESPACE registers for these classes, against the names of the table
	reg = getNamespaceInfo(asNamespace("lame"), "S3methods")
	generic_of = function(cls) sub("^.*::", "", unique(reg[reg[, 2] == cls, 1]))
	fit_generics = unique(c(generic_of("ame_als"), generic_of("lame_als")))
	boot_generics = generic_of("boot_ame")
	expect_setequal(generic_of("summary.ame_als"), c("$", "print"))
	expect_setequal(generic_of("summary.boot_ame"), c("$", "print"))
	tab = vapply(stt_methods_als(), `[[`, "", "name")
	covered = function(g, prefix = "") any(tab == paste0(prefix, g) | startsWith(tab, paste0(prefix, g, " ")))
	missing = c(
		fit_generics[!vapply(fit_generics, covered, logical(1))],
		boot_generics[!vapply(boot_generics, covered, logical(1), prefix = "boot ")],
		if (!"summary printed" %in% tab) "print.summary.ame_als",
		if (!"boot summary printed" %in% tab) "print.summary.boot_ame"
	)
	expect_identical(missing, character(0))
})

# states a release has broken, through every method (runs on CRAN; the states with missing cells run
# off CRAN below, as the budget holds two states)
test_that("als fits that dropped factor columns or are two-mode pass every method", {
	keep = c("binary directed, every factor column dropped", "normal two-mode R1")
	st = Filter(function(s) s$name %in% keep, stt_states_als())
	expect_length(st, length(keep))
	bad = stt_failures(stt_run(st, stt_methods_als(), stt_refusals_als()))
	expect_identical(bad, character(0), info = paste(bad, collapse = "\n"))
})

for (st in stt_states_als()) {
	test_that(paste0("als fit, ", st$name), {
		skip_on_cran()
		bad = stt_failures(stt_run(list(st), stt_methods_als(), stt_refusals_als()))
		expect_identical(bad, character(0), info = paste(bad, collapse = "\n"))
	})
}

test_that("update() of a fast fit refits the data of the function it is called from", {
	run = function() {
		set.seed(1)
		n = 10; nm = sprintf("a%02d", 1:n)
		# a local Y, which must win over the package dataset of that name
		Y = lapply(1:3, function(t) { y = matrix(rnorm(n * n), n, n, dimnames = list(nm, nm)); diag(y) = NA; y })
		names(Y) = paste0("t", 1:3)
		f = lame_als(Y, R = 0, verbose = FALSE)
		g = lame(Y, R = 0, method = "als", verbose = FALSE)
		y1 = Y[[1]]
		list(f = f, uf = update(f, R = 1), ug = update(g, R = 1), ur = update(ame_als_refit(ame_als(y1, R = 0, verbose = FALSE)), R = 1))
	}
	r = run()
	expect_identical(dimnames(r$uf$Y), dimnames(r$f$Y))
	expect_identical(dimnames(r$ug$Y), dimnames(r$f$Y))
	expect_identical(as.integer(r$uf$R), 1L)
	expect_identical(dim(r$ur$Y), c(10L, 10L, 1L))
})

test_that("a refit and the start values of a fit that dropped factor columns keep the rank it fitted", {
	skip_on_cran()
	set.seed(702); n = 15; u = rnorm(n); a = rnorm(n, 0, .5)
	x = matrix(rnorm(n * n), n, n); x = (x + t(x)) / sqrt(2); e = matrix(rnorm(n * n), n, n); e = (e + t(e)) / sqrt(2)
	y = 1 * (-0.5 + 0.5 * x + outer(a, a, "+") + 0.4 * outer(u, u) + e > 0); y[lower.tri(y)] = t(y)[lower.tri(y)]
	diag(y) = diag(x) = NA; dimnames(y) = dimnames(x) = list(sprintf("r%02d", 1:n), sprintf("r%02d", 1:n))
	f = suppressMessages(suppressWarnings(ame_als(y, Xdyad = x, R = 3, family = "binary", symmetric = TRUE, verbose = FALSE)))
	expect_lt(f$R, f$R_requested)
	r = ame_als_refit(f)
	expect_identical(r$R, f$R)
	expect_identical(r$R_requested, f$R_requested)
	expect_false(is.null(r$eb$retirement))
	sv = als_start_vals(f)
	expect_identical(ncol(sv$U), as.integer(f$R))
	expect_identical(ncol(sv$V), as.integer(f$R))
})

test_that("predict(newdata) of a panel whose actors enter and leave takes the slices by name", {
	set.seed(36); n = 12; nm = sprintf("a%02d", 1:n)
	mk = function(keep) { m = matrix(rnorm(n * n), n, n, dimnames = list(nm, nm)); diag(m) = NA; m[keep, keep] }
	xs = list(t1 = mk(setdiff(nm, c("a11", "a12"))), t2 = mk(nm), t3 = mk(setdiff(nm, "a11")))
	ys = lapply(xs, function(x) 0.5 * x + matrix(rnorm(length(x)), nrow(x), dimnames = dimnames(x)))
	f = suppressMessages(lame_als(ys, Xdyad = xs, R = 1, verbose = FALSE))
	expect_equal(predict(f, newdata = xs, type = "link"), predict(f, type = "link"), tolerance = 1e-12)
	bad = xs; rownames(bad$t1)[1] = "zz"; colnames(bad$t1)[1] = "zz"
	expect_error(predict(f, newdata = bad), class = "lame_covariate_actors")
})
