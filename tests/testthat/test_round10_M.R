# round 10, lane M: methods, plots, goodness of fit

test_that("vcov() of a fit with one stored draw keeps the coefficient names", {
	skip_on_cran()
	set.seed(1); n = 12
	Y = matrix(rnorm(n * n), n); diag(Y) = NA
	X = array(rnorm(n * n), c(n, n, 1), dimnames = list(NULL, NULL, "x1"))
	f1 = ame(Y, Xdyad = X, R = 0, nscan = 10, burn = 0, odens = 10, verbose = FALSE, chains = 1, seed = 1)
	f5 = ame(Y, Xdyad = X, R = 0, nscan = 50, burn = 0, odens = 10, verbose = FALSE, chains = 1, seed = 1)
	expect_equal(nrow(f1$BETA), 1L)
	v1 = vcov(f1); v5 = vcov(f5)
	expect_identical(dimnames(v1), dimnames(v5))
	expect_true(all(is.na(v1)))
	expect_identical(rownames(confint(f1)), rownames(confint(f5)))
	expect_identical(rownames(summary(f1)$beta), rownames(summary(f5)$beta))
	expect_identical(generics::tidy(f1)$term, generics::tidy(f5)$term)
	Yl = replicate(3, { y = matrix(rnorm(n * n), n); diag(y) = NA; y }, simplify = FALSE)
	g1 = lame(Yl, R = 0, nscan = 10, burn = 0, odens = 10, verbose = FALSE, chains = 1, seed = 1, dynamic_beta = TRUE)
	g5 = lame(Yl, R = 0, nscan = 50, burn = 0, odens = 10, verbose = FALSE, chains = 1, seed = 1, dynamic_beta = TRUE)
	expect_identical(dimnames(vcov(g1)), dimnames(vcov(g5)))
	expect_true(all(is.na(vcov(g1))))
})

test_that("gof_plot() draws a statistic the fit holds and refuses one it does not by name", {
	skip_on_cran()
	set.seed(2)
	Yb = replicate(2, matrix(rbinom(8 * 6, 1, 0.4), 8, 6), simplify = FALSE)
	f = ame(Yb[[1]], R = 0, mode = "bipartite", family = "binary", nscan = 60, burn = 10, odens = 5, verbose = FALSE, chains = 1, seed = 1)
	g = lame(Yb, R = 0, mode = "bipartite", family = "binary", nscan = 60, burn = 10, odens = 5, verbose = FALSE, chains = 1, seed = 1)
	for (x in list(f, g)) {
		expect_error(gof_plot(x, statistics = c("sd.row", "four.cycle.dep")), "four.cycle.dep", class = "lame_bad_argument")
		expect_error(gof_plot(x, statistics = "four.cycle.dep"), "Statistics this fit has", class = "lame_bad_argument")
		expect_s3_class(gof_plot(x, statistics = "four.cycles"), "ggplot")
		expect_error(gof_plot(x, statistics = "bogus"), "Unknown gof statistic", class = "lame_bad_argument")
	}
	p = gof_plot(g, statistics = "four.cycles")
	expect_identical(unique(as.character(p$data$statistic)), unname(gof_label("four.cycles", TRUE)))
	# the fast route takes the same names
	set.seed(3); n = 10
	Y = matrix(rnorm(n * n), n); diag(Y) = NA
	a = ame_als(Y, R = 0, family = "normal", verbose = FALSE)
	q = gof_plot(a, statistics = c("sd.row", "triad.dep"), nsim = 5, seed = 1)
	expect_setequal(unique(q$data$statistic), c("sd.rowmean", "cycle.dep"))
	expect_error(gof_plot(a, statistics = "four.cycles", nsim = 5, seed = 1), "Unknown gof statistic", class = "lame_bad_argument")
	expect_equal(length(unique(gof_plot(a, nsim = 5, seed = 1)$data$statistic)), 5L)
})

test_that("gof statistics of an outcome that is not numbers get the package's refusal", {
	skip_on_cran()
	ch = matrix(letters[1:16], 4)
	expect_error(gof_stats_unipartite(ch), "must be numeric", class = "lame_bad_argument")
	expect_error(gof_stats(ch, mode = "unipartite"), "must be numeric", class = "lame_bad_argument")
	expect_error(gof_stats_bipartite(matrix(letters[1:12], 4), warn_square = FALSE), "must be numeric", class = "lame_bad_argument")
	expect_error(gof_stats_unipartite(matrix(complex(real = 1:16, imaginary = 1), 4)), "must be numeric", class = "lame_bad_argument")
	# numbers, logical and a numeric data frame keep their statistics; the compiled values against an R calculation
	set.seed(1); Y = matrix(rnorm(100), 10); diag(Y) = NA
	g = gof_stats_unipartite(Y)
	expect_equal(unname(g[1:3]), c(sd(rowMeans(Y, na.rm = TRUE)), sd(colMeans(Y, na.rm = TRUE)), cor(c(Y), c(t(Y)), use = "complete.obs")), tolerance = 1e-10)
	expect_equal(gof_stats_unipartite(as.data.frame(Y)), g)
	L = matrix(runif(100) > 0.5, 10)
	expect_equal(gof_stats_unipartite(L), gof_stats_unipartite(1 * L))
})

test_that("gof_stats() checks custom_gof as the fits do", {
	skip_on_cran()
	set.seed(1); Y = matrix(rnorm(64), 8); diag(Y) = NA
	expect_error(gof_stats(Y, mode = "unipartite", custom_gof = 3), "custom_gof", class = "lame_bad_argument")
	expect_error(gof_stats(Y, mode = "unipartite", custom_gof = "density"), "custom_gof", class = "lame_bad_argument")
	expect_error(gof_stats(Y, mode = "unipartite", custom_gof = list(d = function(y) "a")), "custom_gof", class = "lame_bad_argument")
	g = gof_stats(Y, mode = "unipartite", custom_gof = list(dens = function(y) mean(y, na.rm = TRUE), function(y) 1))
	expect_equal(unname(g[c("dens", "custom2")]), c(mean(Y, na.rm = TRUE), 1))
	expect_equal(unname(gof_stats(Y, mode = "unipartite", custom_gof = function(y) c(m = 2))["m"]), 2)
})

test_that("procrustes_align() aligns a period with an absent actor on the actors present", {
	skip_on_cran()
	set.seed(6); n = 10
	U1 = matrix(rnorm(n * 2), n)
	rot = function(a) matrix(c(cos(a), sin(a), -sin(a), cos(a)), 2)
	U = array(c(U1, U1 %*% rot(pi / 2), U1 %*% rot(1)), c(n, 2, 3), dimnames = list(paste0("a", 1:n), NULL, paste0("p", 1:3)))
	U[3, , 2] = NA
	a = procrustes_align(U = U)
	for (t in 2:3) expect_equal(a$U[-3, , t], U1[-3, ], tolerance = 1e-10, ignore_attr = TRUE)
	expect_equal(a$U[3, , 3], U1[3, ], tolerance = 1e-10, ignore_attr = TRUE)
	expect_true(all(is.na(a$U[3, , 2])))
	# the U, V pair: one rotation per period for both, so U V' is unchanged
	V1 = matrix(rnorm(n * 2), n)
	V = array(c(V1, V1 %*% rot(pi / 2), V1 %*% rot(1)), c(n, 2, 3))
	V[5, , 3] = NA
	b = procrustes_align(U = U, V = V)
	for (t in 2:3) {
		expect_equal(b$U[-3, , t], U1[-3, ], tolerance = 1e-10, ignore_attr = TRUE)
		expect_equal(b$V[-5, , t], V1[-5, ], tolerance = 1e-10, ignore_attr = TRUE)
		expect_equal(b$U[, , t] %*% t(b$V[, , t]), U[, , t] %*% t(V[, , t]), tolerance = 1e-10, ignore_attr = TRUE)
	}
})

test_that("uv_plot() labels the nodes with the longest position vectors, with or without Y", {
	skip_on_cran()
	labels_of = function(p) {
		b = ggplot2::ggplot_build(p)$data
		unique(unlist(lapply(b, function(d) if (!is.null(d$label)) d$label[nzchar(d$label)])))
	}
	set.seed(2); n = 30
	U = matrix(rnorm(n * 2), n); V = matrix(rnorm(n * 2), n); rownames(U) = rownames(V) = paste0("x", 1:n)
	s = c(sqrt(rowSums(U^2)), sqrt(rowSums(V^2))); nm = rep(paste0("x", 1:n), 2)
	top5 = unique(nm[order(s, decreasing = TRUE)[1:5]])
	for (lay in c("biplot", "circle")) expect_setequal(labels_of(uv_plot(U = U, V = V, layout = lay, show.usernames = 5)), top5)
	Y = matrix(rbinom(n * n, 1, 0.3), n); diag(Y) = NA
	expect_setequal(labels_of(uv_plot(Y = Y, U = U, V = V, layout = "biplot", show.usernames = 5)), top5)
	# 60 nodes in all, no side over 50: the tenth with the longest vectors, with and without Y
	top = unique(nm[s >= quantile(s, 0.9)])
	expect_setequal(labels_of(uv_plot(U = U, V = V, label.nodes = TRUE)), top)
	expect_setequal(labels_of(uv_plot(Y = Y, U = U, V = V, label.nodes = TRUE)), top)
})

test_that("plot(which = 'effects') of a symmetric rank > 0 fit draws the positions once per actor", {
	skip_on_cran()
	set.seed(4); n = 10
	Yl = replicate(3, { y = matrix(rnorm(n * n), n); y = (y + t(y)) / 2; diag(y) = NA; dimnames(y) = list(paste0("a", 1:n), paste0("a", 1:n)); y }, simplify = FALSE)
	g = lame(Yl, R = 2, symmetric = TRUE, nscan = 60, burn = 10, odens = 5, verbose = FALSE, chains = 1, seed = 1)
	grDevices::pdf(NULL); on.exit(grDevices::dev.off())
	# the positions panel is uv_plot() of the fit: one set of positions, one point per actor
	q = suppressMessages(plot(g, which = "effects"))
	expect_true(all(c("effects", "positions") %in% names(q)))
	expect_s3_class(q$positions, "ggplot")
	built = function(p) ggplot2::ggplot_build(p)$data
	expect_equal(built(q$positions), built(suppressMessages(uv_plot(g))))
	U = .lame_positions(g)$U
	expect_null(.lame_positions(g)[["V"]])
	expect_equal(nrow(U), n)
	# ame(): the positions panel of a symmetric fit
	f = ame(Yl[[1]], R = 2, symmetric = TRUE, nscan = 60, burn = 10, odens = 5, verbose = FALSE, chains = 1, seed = 1)
	q = plot(f, which = "effects")
	expect_true(all(c("effects", "positions") %in% names(q)))
})

test_that("glance() reads elpd_loo from loo(fit) on a fit whose scores factor; the default directed fit is refused by class", {
	skip_on_cran()
	skip_if_not_installed("loo")
	set.seed(5); n = 10
	Y = matrix(rnorm(n * n), n); diag(Y) = NA
	f = ame(Y, R = 0, save_log_lik = TRUE, nscan = 100, burn = 20, odens = 5, verbose = FALSE, chains = 1, seed = 1)
	expect_error(loo::loo(f), class = "lame_loo_factorization_unsupported")
	g = ame(Y, R = 0, dcor = FALSE, save_log_lik = TRUE, nscan = 100, burn = 20, odens = 5, verbose = FALSE, chains = 1, seed = 1)
	l = suppressWarnings(loo::loo(g))
	g$loo = l
	expect_equal(generics::glance(g)$elpd_loo, l$estimates["elpd_loo", "Estimate"])
})

test_that("summary() and plot() hand a fit made by amen to amen's methods", {
	skip_on_cran()
	skip_if_not_installed("amen")
	set.seed(7); n = 10
	Y = matrix(rnorm(n * n), n); diag(Y) = NA
	invisible(utils::capture.output(fa <- amen::ame(Y, family = "nrm", nscan = 20, burn = 5, odens = 1, print = FALSE, plot = FALSE)))
	expect_null(fa[["family"]])
	expect_identical(.lame_amen_method("summary", fa), get("summary.ame", envir = asNamespace("amen")))
	expect_identical(utils::capture.output(summary(fa)), utils::capture.output(get("summary.ame", envir = asNamespace("amen"))(fa)))
	grDevices::pdf(NULL); on.exit(grDevices::dev.off())
	expect_no_error(plot(fa))
	# a lame fit keeps lame's methods
	fl = ame(Y, R = 0, nscan = 20, burn = 5, odens = 1, verbose = FALSE, chains = 1, seed = 1)
	expect_null(.lame_amen_method("summary", fl))
	expect_s3_class(summary(fl), "summary.ame")
})
