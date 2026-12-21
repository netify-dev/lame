# simulate() reads the periods of newdata as predict() does; the two-mode four-cycle count of an ordinal
# response counts the cells above its lowest category; the help states the centred law of the moving
# effects' innovations

sim_panel = function(T = 4, n = 7) {
	set.seed(11)
	act = sprintf("a%02d", 1:n)
	Y = Xd = Xr = list()
	for (t in 1:T) {
		x = matrix(rnorm(n * n), n, n, dimnames = list(act, act))
		y = 0.5 * x + matrix(rnorm(n * n), n, n, dimnames = list(act, act)); diag(y) = NA
		Y[[t]] = y; Xd[[t]] = array(x, c(n, n, 1), dimnames = list(act, act, "x1"))
		Xr[[t]] = cbind(r1 = rnorm(n)); rownames(Xr[[t]]) = act
	}
	names(Y) = names(Xd) = names(Xr) = paste0("t", 1:T)
	list(Y = Y, Xd = Xd, Xr = Xr)
}

test_that("simulate() refuses newdata with fewer periods than the fit as predict() does", {
	skip_on_cran()
	d = sim_panel()
	f = suppressWarnings(lame(d$Y, Xdyad = d$Xd, Xrow = d$Xr, R = 1, seed = 1, nscan = 60, burn = 10, odens = 5,
		verbose = FALSE, plot = FALSE))
	for (nd in list(d$Xd["t4"], unname(d$Xd[3:4]), d$Xd[c("t2", "t3", "t4")])) {
		ep = tryCatch(predict(f, newdata = nd), error = function(e) e)
		for (type in c("posterior", "approximate")) {
			es = tryCatch(simulate(f, nsim = 2, seed = 1, type = type, newdata = list(Xdyad = nd)), error = function(e) e)
			expect_s3_class(es, "lame_bad_argument")
			expect_identical(class(es), class(ep))
			expect_identical(sub("newdata$Xdyad", "newdata", conditionMessage(es), fixed = TRUE), conditionMessage(ep))
		}
	}
	expect_error(simulate(f, nsim = 2, seed = 1, newdata = list(Xrow = d$Xr[4])), class = "lame_bad_argument")
	expect_error(simulate(f, nsim = 2, seed = 1, newdata = list(Xdyad = list(t9 = d$Xd[[1]]))), class = "lame_newdata_periods")
	# n_time: a named list gives the periods simulated by name, an unnamed one by position
	expect_error(simulate(f, nsim = 2, seed = 1, n_time = 2, newdata = list(Xdyad = d$Xd[c("t3", "t4")])), class = "lame_bad_argument")
	expect_error(simulate(f, nsim = 2, seed = 1, n_time = 2, newdata = list(Xdyad = unname(d$Xd[1]))), class = "lame_bad_argument")
	full = simulate(f, nsim = 2, seed = 1, n_time = 2, newdata = list(Xdyad = d$Xd))
	expect_identical(simulate(f, nsim = 2, seed = 1, n_time = 2, newdata = list(Xdyad = d$Xd[c("t2", "t1")]))$Y, full$Y)
	expect_identical(simulate(f, nsim = 2, seed = 1, n_time = 2, newdata = list(Xdyad = unname(d$Xd[1:2])))$Y, full$Y)
})

# the four-cycle count of the cells above `lowest`, by its definition
four_cycles_above = function(Y, lowest) {
	B = 1 * (!is.na(Y) & Y > lowest)
	C = tcrossprod(B)
	sum((C * (C - 1) / 2)[upper.tri(C)])
}

ordinal_two_mode = function(n = 12, m = 10, seed = 7) {
	set.seed(seed)
	e = 0.2 + outer(rnorm(n, 0, 0.7), rep(1, m)) + matrix(rnorm(n * m), n, m)
	Y = matrix(1 + findInterval(e, c(-0.5, 0.5, 1.2)), n, m, dimnames = list(paste0("r", 1:n), paste0("c", 1:m)))
	Y[sample(n * m, 10)] = NA
	Y
}

test_that("the two-mode four-cycle count of an ordinal response does not depend on the coding of its categories", {
	Y = ordinal_two_mode()
	g1 = gof_stats_bipartite(Y, warn_square = FALSE, family = "ordinal")
	expect_equal(unname(g1["four.cycles"]), four_cycles_above(Y, 1))
	expect_identical(gof_stats_bipartite(Y - 1, warn_square = FALSE, family = "ordinal")["four.cycles"], g1["four.cycles"])
	Y2 = Y; Y2[] = c(-3, 0.5, 2, 10)[Y]
	expect_identical(gof_stats_bipartite(Y2, warn_square = FALSE, family = "ordinal")["four.cycles"], g1["four.cycles"])
	expect_identical(gof_stats(Y2, mode = "bipartite", family = "ordinal")["four.cycles"], g1["four.cycles"])
	# binary and count responses keep the count of nonzero cells
	expect_equal(unname(gof_stats_bipartite(Y - 1, warn_square = FALSE, family = "poisson")["four.cycles"]), four_cycles_above(Y - 1, 0))
})

test_that("the two-mode four-cycle count of an ordinal fit varies over the replicates and follows its definition", {
	skip_on_cran()
	Y = ordinal_two_mode()
	cg = function(Yr) c(own = four_cycles_above(Yr, 1))
	fit = suppressWarnings(suppressMessages(ame(Y, R = 1, family = "ordinal", mode = "bipartite", nscan = 200, burn = 20,
		odens = 5, verbose = FALSE, seed = 1, custom_gof = cg, chains = 1)))
	G = fit$GOF
	expect_gt(stats::sd(G[-1, "four.cycles"]), 0)
	expect_equal(unname(G[, "four.cycles"]), unname(G[, "own"]))
	expect_equal(unname(G[1, "four.cycles"]), four_cycles_above(Y, 1))
	g = suppressWarnings(suppressMessages(gof(fit, nsim = 20, verbose = FALSE)))
	expect_gt(stats::sd(g[-1, "four.cycles"]), 0)
})

test_that("a panel period counts the ties above the lowest category observed in that period", {
	skip_on_cran()
	# period t2 lacks the lowest category of the whole response
	Yp = list(t1 = ordinal_two_mode(), t2 = ordinal_two_mode(seed = 8))
	Yp$t2[Yp$t2 == 1] = 2
	fp = suppressWarnings(suppressMessages(lame(Yp, R = 1, family = "ordinal", mode = "bipartite", nscan = 300, burn = 30,
		odens = 3, verbose = FALSE, plot = FALSE, seed = 1)))
	Gp = fp$GOF[["four.cycles"]]
	expect_equal(unname(Gp[, 1]), c(four_cycles_above(Yp$t1, 1), four_cycles_above(Yp$t2, 2)))
	expect_gt(stats::sd(Gp[1, -1]), 0)
	expect_gt(stats::sd(Gp[2, -1]), 0)
	# every replicate of t2 holds only its categories 2 to 4: the count lies below the one of all its observed cells
	expect_true(all(Gp[2, -1] <= four_cycles_above(Yp$t2, -Inf)))
	# gof() reads each period at its own lowest category, in the data and in the replicates; the averages
	# over periods of the sampler's rows and of gof() agree
	g = suppressWarnings(suppressMessages(gof(fp, nsim = 100, verbose = FALSE)))
	expect_equal(unname(g[1, "four.cycles"]), mean(Gp[, 1]))
	expect_gt(stats::sd(g[-1, "four.cycles"]), 0)
	s_rows = colMeans(Gp[, -1])
	expect_lt(abs(mean(s_rows) - mean(g[-1, "four.cycles"])), 4 * (stats::sd(s_rows) + stats::sd(g[-1, "four.cycles"])) / sqrt(10))
})

test_that("the help states that the moving effects' innovations are centred over the actors", {
	skip_on_cran()
	rd = tryCatch(tools::Rd_db("lame"), error = function(e) NULL)
	skip_if(!length(rd), "the help of the installed package is not available")
	txt = function(fn) gsub("\\s+", " ", paste(as.character(rd[[paste0(fn, ".Rd")]]), collapse = ""))
	expect_match(txt("lame"), "\\(1 - 1/n\\) / \\(1 - \\\\rho_\\{ab\\}\\^2\\)")
	expect_match(txt("predict.lame"), "deviations are centred over the actors in each future period")
})
