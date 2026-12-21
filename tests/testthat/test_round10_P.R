# Round 10, lane P: predictions and newdata

# P1: a binary fit without stored effect draws predicts its fitted values at the fitted design
test_that("binary fits without effect draws predict their fitted values at the fitted design", {
	skip_on_cran()
	set.seed(31)
	n = 10; an = paste0("a", 1:n)
	mk = function() array(rnorm(n * n), c(n, n, 1), dimnames = list(an, an, "x"))
	X = lapply(1:2, function(t) mk()); names(X) = c("t1", "t2")
	Y = lapply(X, function(x) { y = 1 * (0.3 + x[, , 1] + matrix(rnorm(n * n), n) > 0); diag(y) = NA; dimnames(y) = list(an, an); y })
	po = list(save_ab = FALSE, save_UV_draws = FALSE)
	fit = lame(Y, Xdyad = X, R = 1, family = "binary", posterior_opts = po, nscan = 200, burn = 50, odens = 10, verbose = FALSE, chains = 1)
	p = predict(fit, newdata = X, type = "response")
	l = predict(fit, newdata = X, type = "link")
	for (t in 1:2) {
		expect_equal(p[[t]], fitted(fit)[[t]], tolerance = 1e-8, ignore_attr = TRUE)
		expect_equal(l[[t]], predict(fit, type = "link")[[t]], tolerance = 1e-8, ignore_attr = TRUE)
	}
	# a shifted design moves every probability the way its coefficient says
	p2 = predict(fit, newdata = lapply(X, function(x) x + 0.5), type = "response")
	expect_true(all((p2[[1]] - p[[1]]) * sign(mean(fit$BETA[, 2])) > 0, na.rm = TRUE))
	# the one-network sampler, same rule
	f1 = ame(Y[[1]], Xdyad = X[[1]], R = 1, family = "binary", posterior_opts = po, nscan = 200, burn = 50, odens = 10, verbose = FALSE, gof = FALSE)
	expect_equal(predict(f1, newdata = X[[1]], type = "response"), fitted(f1), tolerance = 1e-8, ignore_attr = TRUE)
	expect_equal(predict(f1, newdata = X[[1]], type = "link"), predict(f1, type = "link"), tolerance = 1e-8, ignore_attr = TRUE)
})

# P2: predict() places newdata actors by name, whatever the form of the newdata
test_that("predict() places newdata actors by name, whatever the form of the newdata", {
	skip_on_cran()
	set.seed(32)
	n = 12; an = paste0("a", 1:n)
	X = lapply(1:3, function(t) matrix(rnorm(n * n), n, n, dimnames = list(an, an)))
	Y = lapply(X, function(x) { y = 0.5 + x + matrix(rnorm(n * n), n); diag(y) = NA; dimnames(y) = list(an, an); y })
	fit = lame(Y, Xdyad = X, R = 1, family = "normal", nscan = 200, burn = 50, odens = 10, verbose = FALSE, chains = 1)
	Xn = X[[3]] + 1; b = colMeans(fit$BETA)
	o = rownames(fit$UVPM)
	# the independent predictor at the posterior means, in the fit's actor order
	e = b[1] + b[2] * Xn[o, o] + outer(fit$APM[o], fit$BPM[o], "+") + fit$UVPM; diag(e) = NA
	near = function(p) for (m in p) expect_lt(max(abs(m[o, o] - e), na.rm = TRUE), 1e-8)
	for (nd in list(Xn, Xn[o, o], array(Xn, c(n, n, 1), dimnames = list(an, an, "Xdyad1"))))
		near(predict(fit, newdata = rep(list(nd), 3), type = "link"))
	# one array for every period
	near(predict(fit, newdata = Xn, type = "link"))
})

# P4: an actors x actors x covariates x periods newdata is read as the list of its periods
test_that("the sampler route of lame() reads a 4-d newdata array as the fast route does", {
	skip_on_cran()
	set.seed(34)
	n = 10; an = paste0("a", 1:n); tn = c("t1", "t2", "t3")
	Xl = lapply(tn, function(t) array(rnorm(n * n * 2), c(n, n, 2), dimnames = list(an, an, c("x1", "x2")))); names(Xl) = tn
	Yl = lapply(Xl, function(x) { y = 0.5 + x[, , 1] - x[, , 2] + matrix(rnorm(n * n), n); diag(y) = NA; dimnames(y) = list(an, an); y })
	X4 = array(unlist(Xl), c(n, n, 2, 3), dimnames = list(an, an, c("x1", "x2"), tn))
	for (route in c("mcmc", "als")) {
		fit = if (route == "als") lame(Yl, Xdyad = Xl, R = 0, method = "als", verbose = FALSE) else
			lame(Yl, Xdyad = Xl, R = 0, nscan = 200, burn = 50, odens = 10, verbose = FALSE, chains = 1, gof = FALSE)
		ref = predict(fit, newdata = Xl)
		expect_equal(predict(fit, newdata = X4), ref)
		# periods named in another order are placed by name
		expect_equal(predict(fit, newdata = X4[, , , 3:1, drop = FALSE]), ref)
		expect_equal(predict(fit, newdata = X4, type = "link"), predict(fit, newdata = Xl, type = "link"))
	}
})

# P3: named newdata listing actors, covariates or periods in another order gives the same results,
# and the predictor equals an independent X beta + effects on each route
test_that("newdata order does not change predict, simulate, draws or forecasts on any route", {
	skip_on_cran()
	set.seed(33)
	n = 8; an = paste0("a", 1:n); tn = c("t1", "t2", "t3"); perm = c(4:n, 3:1)
	mk = function() array(rnorm(n * n * 2), c(n, n, 2), dimnames = list(an, an, c("x1", "x2")))
	pX = function(x) x[perm, perm, , drop = FALSE]; cX = function(x) x[, , 2:1, drop = FALSE]
	alg = function(m) if (is.matrix(m) && !is.null(rownames(m))) m[an, an] else m
	num = function(p) unlist(rapply(list(p), function(m) as.numeric(alg(m)), how = "list"))
	same = function(a, b) expect_equal(unname(num(b)), unname(num(a)), tolerance = 1e-10)
	sims = function(s) if (is.list(s) && !is.null(s$Y)) s$Y else s
	for (fam in c("normal", "binary")) {
		gen = function(x) { e = 0.3 + x[, , 1] - x[, , 2]; y = if (fam == "normal") e + matrix(rnorm(n * n), n) else 1 * (e + matrix(rnorm(n * n), n) > 0); diag(y) = NA; dimnames(y) = list(an, an); y }
		X = mk(); Y = gen(X); Xn = X + 0.3
		Xl = lapply(tn, function(t) mk()); names(Xl) = tn; Yl = lapply(Xl, gen); Xnl = lapply(Xl, function(x) x + 0.3)
		X4 = array(unlist(Xnl), c(n, n, 2, 3), dimnames = list(an, an, c("x1", "x2"), tn))[perm, perm, , 3:1, drop = FALSE]
		for (route in c("mcmc", "als")) {
			f = suppressMessages(suppressWarnings(if (route == "als") ame(Y, Xdyad = X, R = 1, family = fam, method = "als", verbose = FALSE) else
				ame(Y, Xdyad = X, R = 1, family = fam, nscan = 150, burn = 50, odens = 5, verbose = FALSE, gof = FALSE)))
			for (ty in c("response", "link")) {
				same(predict(f, newdata = Xn, type = ty), predict(f, newdata = pX(Xn), type = ty))
				same(predict(f, newdata = Xn, type = ty), predict(f, newdata = cX(Xn), type = ty))
			}
			if (route == "mcmc") same(sims(simulate(f, nsim = 2, seed = 2, newdata = list(Xdyad = Xn))), sims(simulate(f, nsim = 2, seed = 2, newdata = list(Xdyad = cX(pX(Xn))))))
			if (fam == "normal") {
				# the independent predictor, from the posterior means or the fast-route estimates
				e = if (route == "mcmc") { b = colMeans(f$BETA); b[1] + b[2] * Xn[, , 1] + b[3] * Xn[, , 2] + outer(f$APM[an], f$BPM[an], "+") + f$UVPM[an, an] } else {
					uv = f$U %*% t(f$V); dimnames(uv) = list(names(f$a), names(f$a))
					f$mu + f$beta[1] * Xn[, , 1] + f$beta[2] * Xn[, , 2] + outer(f$a[an], f$b[an], "+") + uv[an, an] }
				diag(e) = NA
				same(e, predict(f, newdata = pX(Xn), type = "link"))
			}
			g = suppressMessages(suppressWarnings(if (route == "als") lame(Yl, Xdyad = Xl, R = 1, family = fam, method = "als", verbose = FALSE) else
				lame(Yl, Xdyad = Xl, R = 1, family = fam, nscan = 150, burn = 50, odens = 5, verbose = FALSE, gof = FALSE, chains = 1)))
			for (ty in c("response", "link")) {
				ref = predict(g, newdata = Xnl, type = ty)
				same(ref, predict(g, newdata = lapply(Xnl, function(x) cX(pX(x)))[3:1], type = ty))
				same(ref, predict(g, newdata = X4, type = ty))
			}
			if (route == "mcmc") {
				ref = sims(simulate(g, nsim = 2, seed = 2, newdata = list(Xdyad = Xnl)))
				same(ref, sims(simulate(g, nsim = 2, seed = 2, newdata = list(Xdyad = lapply(Xnl, function(x) cX(pX(x)))[3:1]))))
				same(ref, sims(simulate(g, nsim = 2, seed = 2, newdata = list(Xdyad = X4))))
				Fh = Xnl[1:2]; names(Fh) = NULL
				for (ty in c("response", "link"))
					same(predict(g, h = 2, newdata = Fh, type = ty, seed = 5, n_draws = 10), predict(g, h = 2, newdata = lapply(Fh, function(x) cX(pX(x))), type = ty, seed = 5, n_draws = 10))
				if (fam == "normal") {
					b = colMeans(g$BETA)
					e = lapply(1:3, function(t) { z = b[1] + b[2] * Xnl[[t]][, , 1] + b[3] * Xnl[[t]][, , 2] + outer(g$APM[an], g$BPM[an], "+") + g$UVPM[an, an]; diag(z) = NA; z })
					same(e, predict(g, newdata = X4, type = "link"))
				}
			} else if (fam == "normal") {
				uv = g$U %*% t(g$V); dimnames(uv) = list(names(g$a), names(g$a))
				e = lapply(1:3, function(t) { z = g$mu + g$beta[1] * Xnl[[t]][, , 1] + g$beta[2] * Xnl[[t]][, , 2] + outer(g$a[an], g$b[an], "+") + uv[an, an]; diag(z) = NA; z })
				same(e, predict(g, newdata = X4, type = "link"))
			}
		}
	}
})
